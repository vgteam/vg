#include "flat_record_planner.hpp"

#include <algorithm>
#include <functional>
#include <limits>
#include <numeric>
#include <optional>
#include <string>

#include "limit_counts.hpp"
#include "vcf_record.hpp"

/** \file
 * Implements the planner of the flat records.
 */

namespace vg::multipass {

FlatRecordPlanner::FlatRecordPlanner(const Parts& parts) :
    graph(parts.graph),
    sites(parts.sites),
    splicer(parts.splicer),
    linker(parts.linker),
    phase_table(parts.phase_table),
    read_strands(parts.read_strands),
    rendered_sites(parts.rendered_sites),
    block_records(parts.block_records),
    output(parts.output) {
    // Nothing to do
}

bool FlatRecordPlanner::can_flatten(const StagedSite& site) const {
    // The strands are those of the site's phase, which must carry the chosen genotype.
    const vector<int> genotype = linker.chosen_genotype(site);
    const LinkageCollector::PhaseCall* phase = phase_table.rendered(site.record_key);
    if (genotype.empty() || phase == nullptr) {
        block_records.count_flat_refusal(genotype.empty() ? FlatRefusal::NoGenotype
                                                          : FlatRefusal::NoPhase);
        return false;
    }
    vector<int> carried;
    if (phase->ploidy == genotype.size()) {
        for (int strand = 0; strand < (int)genotype.size(); ++strand) {
            const optional<int> trav = splicer.strand_traversal(site, strand);
            if (!trav) {
                break;
            }
            carried.push_back(*trav);
        }
    }
    vector<int> chosen = genotype;
    std::ranges::sort(chosen);
    std::ranges::sort(carried);
    if (carried != chosen) {
        block_records.count_flat_refusal(FlatRefusal::PhaseDiffers);
        return false;
    }
    // A record is placed by its offset from the first base of the site's reference allele, so
    // the resolved reference must be that allele.
    const optional<string> reference = splicer.reference_sequence(site);
    if (!reference || *reference != site.alleles.sequence(graph, site.alleles.ref_allele)) {
        block_records.count_flat_refusal(FlatRefusal::ReferenceDiffers);
        return false;
    }
    return true;
}

bool orders_strands(const LinkageCollector::PhaseCall& phase, const ReadStrandTable& read_strands,
                    const AlleleSplicer& splicer) {
    // Where neither the panel nor the reads order the pair, the record claims no phase. A site
    // with sites staged under it keeps its phase, since its one-copy children's `a|.` GTs name
    // its strands; so does a one-copy chain, whose GT shape says which strand it is on.
    return !(phase.ploidy == 2 && phase.order_arbitrary
             && !read_strands.read_ordered().count(phase.record_key)
             && !splicer.has_children(phase.record_key));
}

vector<FlatRecordPlanner::FlatRunPlan> FlatRecordPlanner::flat_runs(
    const vector<StagedSite*>& roots, const vector<char>& can) const {
    const size_t none = std::numeric_limits<size_t>::max();
    auto phase_of = [&](size_t i) { return phase_table.rendered(roots[i]->record_key); };
    auto reference_walk = [&](size_t i) -> const Traversal& {
        return roots[i]->alleles.walks[roots[i]->alleles.ref_allele];
    };
    auto bases_of = [&](const Traversal& walk) {
        size_t bases = 0;
        for (const handle_t& step : walk) {
            bases += graph.get_length(step);
        }
        return bases;
    };
    // A site can share a run where its record claims the phase its strands are spelled by.
    auto shares = [&](size_t i) {
        return can[i] && (phase_of(i)->trav_first == phase_of(i)->trav_second
                          || orders_strands(*phase_of(i), read_strands, splicer));
    };
    auto same_phase = [&](size_t a, size_t b) {
        const LinkageCollector::PhaseCall& first = *phase_of(a);
        const LinkageCollector::PhaseCall& second = *phase_of(b);
        return first.contig == second.contig && first.phase_set == second.phase_set
               && first.ploidy == second.ploidy;
    };
    // The reference path reads site `b` right after the nodes `nodes` that follow site `a`, so
    // that an offset along the run is an offset along the path.
    auto path_follows = [&](size_t a, size_t b, const vector<handle_t>& nodes) {
        const ReferencePlacement& first = roots[a]->reference;
        const ReferencePlacement& second = roots[b]->reference;
        if (first.no_reference || second.no_reference || first.path_name != second.path_name
            || first.offset != second.offset) {
            return false;
        }
        const auto here = get_ref_interval(graph, sites.get_site_start(roots[a]->net),
                                           sites.get_site_end(roots[a]->net), first.path_name);
        const auto there = get_ref_interval(graph, sites.get_site_start(roots[b]->net),
                                            sites.get_site_end(roots[b]->net), first.path_name);
        return get<0>(here) >= 0 && get<0>(there) >= 0 && !get<2>(here) && !get<2>(there)
               && get<0>(there) + (int64_t)graph.get_length(nodes.back())
                      == get<0>(here) + (int64_t)bases_of(reference_walk(a))
                             - (int64_t)graph.get_length(nodes.front())
                             + (int64_t)bases_of(nodes);
    };

    unordered_map<handle_t, size_t> by_start;
    unordered_map<nid_t, vector<size_t>> edits_on;
    for (size_t i = 0; i < roots.size(); ++i) {
        if (!sites.is_edit(roots[i]->net)) {
            by_start[sites.get_site_start(roots[i]->net)] = i;
            continue;
        }
        for (const handle_t& step : roots[i]->alleles.walks.front()) {
            edits_on[graph.get_id(step)].push_back(i);
        }
    }
    // The snarl after each snarl in its run, with the nodes and the edit sites between them.
    // Find each snarl's candidate next snarl, `next_found`, on all threads. A snarl follows at most
    // one other: the first in `roots` order that found it and passed every check. So, on one
    // thread and in that order, each snarl takes its candidate unless an earlier one took it.
    vector<size_t> next(roots.size(), none);
    vector<size_t> next_found(roots.size(), none);
    vector<vector<handle_t>> nodes_after(roots.size());
    vector<vector<size_t>> edits_after(roots.size());
#pragma omp parallel for schedule(dynamic, 1024)
    for (size_t i = 0; i < roots.size(); ++i) {
        if (sites.is_edit(roots[i]->net) || !shares(i)) {
            continue;
        }
        vector<handle_t> nodes;
        size_t bases = 0;
        size_t found = none;
        if (!walk_to_next_site(
                graph, sites.get_site_end(roots[i]->net), flat_run_join_bases,
                [&](const handle_t& at) {
                    const auto starting = by_start.find(at);
                    if (starting == by_start.end() || starting->second == i) {
                        return false;
                    }
                    found = starting->second;
                    return true;
                },
                nodes, bases)
            || !shares(found) || !same_phase(i, found) || !path_follows(i, found, nodes)) {
            continue;
        }
        // Every edit site in the nodes between the two has to be in the run, with all its nodes
        // there, or its changes would lie where the run's records are.
        unordered_set<nid_t> between;
        for (const handle_t& node : nodes) {
            between.insert(graph.get_id(node));
        }
        vector<size_t> edits;
        bool all_in = true;
        for (const handle_t& node : nodes) {
            const auto on_node = edits_on.find(graph.get_id(node));
            for (size_t e = 0; on_node != edits_on.end() && e < on_node->second.size(); ++e) {
                const size_t edit = on_node->second[e];
                all_in = all_in && can[edit] && shares(edit) && same_phase(i, edit)
                         && std::ranges::all_of(roots[edit]->alleles.walks.front(),
                                                [&](const handle_t& step) {
                                                    return between.contains(graph.get_id(step));
                                                });
                if (std::ranges::find(edits, edit) == edits.end()) {
                    edits.push_back(edit);
                }
            }
        }
        if (!all_in) {
            continue;
        }
        next_found[i] = found;
        nodes_after[i] = std::move(nodes);
        edits_after[i] = std::move(edits);
    }
    vector<char> follows(roots.size(), 0);
    for (size_t i = 0; i < roots.size(); ++i) {
        if (next_found[i] == none) {
            continue;
        }
        if (follows[next_found[i]]) {
            vector<handle_t>().swap(nodes_after[i]);
            vector<size_t>().swap(edits_after[i]);
            continue;
        }
        next[i] = next_found[i];
        follows[next_found[i]] = 1;
    }

    vector<FlatRunPlan> runs;
    vector<char> in_run(roots.size(), 0);
    for (size_t i = 0; i < roots.size(); ++i) {
        if (!can[i] || follows[i] || sites.is_edit(roots[i]->net)) {
            continue;
        }
        FlatRunPlan run;
        size_t bases = 0;
        for (size_t at = i, before = none; at != none; before = at, at = next[at]) {
            // The bases the site adds to the run's reference, after the node it starts at.
            const size_t own = bases_of(reference_walk(at));
            if (!run.sites.empty()) {
                const size_t more = bases_of(nodes_after[before]) + own
                                    - graph.get_length(nodes_after[before].front())
                                    - graph.get_length(nodes_after[before].back());
                if (bases + more > flat_run_max_bases) {
                    // The site would make the run too long, so it starts the next run.
                    count_limit(Limit::flat_run_bases, 0, bases + more, flat_run_max_bases);
                    runs.push_back(std::move(run));
                    run = FlatRunPlan();
                    bases = 0;
                } else {
                    run.junctions.push_back(nodes_after[before]);
                    for (const size_t edit : edits_after[before]) {
                        run.between.push_back(roots[edit]);
                        in_run[edit] = 1;
                    }
                    bases += more;
                }
            }
            if (run.sites.empty()) {
                bases = own;
            }
            run.sites.push_back(roots[at]);
        }
        runs.push_back(std::move(run));
    }
    for (size_t i = 0; i < roots.size(); ++i) {
        if (can[i] && !in_run[i] && sites.is_edit(roots[i]->net)) {
            runs.push_back(FlatRunPlan{{roots[i]}, {}, {}});
        }
    }
    return runs;
}

size_t FlatRecordPlanner::flat_run_bases(const FlatRunPlan& plan) const {
    size_t bases = 0;
    for (size_t m = 0; m < plan.sites.size(); ++m) {
        if (m > 0) {
            for (const handle_t& step : plan.junctions[m - 1]) {
                bases += graph.get_length(step);
            }
        }
        const CandidateAlleles& alleles = plan.sites[m]->alleles;
        size_t longest = 0;
        for (size_t a = 0; a < alleles.walks.size(); ++a) {
            size_t length = 0;
            for (const handle_t& step : alleles.walks[a]) {
                length += graph.get_length(step);
            }
            if (a < alleles.edits.size()) {
                size_t added = 0;
                size_t removed = 0;
                for (const AlleleEdit& edit : alleles.edits[a]) {
                    added += edit.added.size();
                    removed += edit.removed;
                }
                length = length - std::min(length, removed) + added;
            }
            longest = std::max(longest, length);
        }
        bases += longest;
    }
    return bases;
}

bool FlatRecordPlanner::align_flat_run(const FlatRunPlan& plan, FlatRefusal& refused) const {
    // The walk the run's reference spells, and the offset in it of each site's first base.
    Traversal along;
    vector<size_t> origins;
    size_t bases = 0;
    auto append = [&](const Traversal& walk, size_t from) {
        for (size_t k = from; k < walk.size(); ++k) {
            along.push_back(walk[k]);
            bases += graph.get_length(walk[k]);
        }
    };
    for (size_t m = 0; m < plan.sites.size(); ++m) {
        if (m > 0) {
            append(plan.junctions[m - 1], 1);
        }
        const CandidateAlleles& alleles = plan.sites[m]->alleles;
        // A site after the first starts at the last node so far.
        origins.push_back(m > 0 ? bases - graph.get_length(along.back()) : 0);
        append(alleles.walks[alleles.ref_allele], m > 0 ? 1 : 0);
    }
    string reference;
    for (const handle_t& step : along) {
        reference += graph.get_sequence(step);
    }
    vector<const StagedSite*> on_walk(plan.sites.begin(), plan.sites.end());
    on_walk.insert(on_walk.end(), plan.between.begin(), plan.between.end());
    const LinkageCollector::PhaseCall& phase = *phase_table.rendered(plan.sites.front()->record_key);
    const size_t ploidy = phase.ploidy;
    // Where each step of a walk starts, from the bases each step spells.
    auto starts_of = [](const vector<size_t>& lengths) {
        vector<size_t> starts(1, 0);
        for (const size_t length : lengths) {
            starts.push_back(starts.back() + length);
        }
        return starts;
    };
    vector<string> strands;
    vector<SpelledWalk> walks(ploidy);
    for (int strand = 0; strand < (int)ploidy; ++strand) {
        vector<size_t> lengths;
        optional<string> sequence = splicer.sequence_along(along, on_walk, strand, ploidy == 1,
                                                           &walks[strand].steps, &lengths);
        if (!sequence) {
            refused = FlatRefusal::Unspelled;
            return false;
        }
        walks[strand].starts = starts_of(lengths);
        strands.push_back(std::move(*sequence));
    }
    vector<size_t> step_start(along.size(), 0);
    for (size_t k = 1; k < along.size(); ++k) {
        step_start[k] = step_start[k - 1] + graph.get_length(along[k - 1]);
    }
    // Guide each strand's alignment by where its walk crosses each site's bound nodes.
    vector<GuideSite> guide_sites;
    for (size_t m = 0; m < plan.sites.size(); ++m) {
        const Traversal& bounds = plan.sites[m]->alleles.walks[plan.sites[m]->alleles.ref_allele];
        size_t length = 0;
        for (const handle_t& step : bounds) {
            length += graph.get_length(step);
        }
        guide_sites.push_back(GuideSite{origins[m] + graph.get_length(bounds.front()),
                                        origins[m] + length - graph.get_length(bounds.back()),
                                        bounds.front(), bounds.back()});
    }
    vector<vector<pair<size_t, size_t>>> guides;
    for (int strand = 0; strand < (int)ploidy; ++strand) {
        guides.push_back(flat_guide(walks[strand], guide_sites));
    }
    vector<size_t> reference_lengths;
    for (const handle_t& step : along) {
        reference_lengths.push_back(graph.get_length(step));
    }
    // The steps of a strand's walk that spell their nodes' bases and follow the reference walk
    // in order: the longest chain of such steps whose nodes the reference walk visits in that
    // order, found as a longest increasing run of reference steps.
    auto anchors_of = [&](size_t strand, const string& on_reference, const string& sequence) {
        const SpelledWalk& walk = walks[strand];
        unordered_map<handle_t, vector<size_t>> visits;
        for (size_t r = 0; r < along.size(); ++r) {
            visits[along[r]].push_back(r);
        }
        // Each step and a reference step of its node, later reference steps first, so that a
        // chain takes one pair of a step.
        vector<pair<size_t, size_t>> pairs;
        for (size_t k = 0; k < walk.steps.size(); ++k) {
            const auto found = visits.find(walk.steps[k]);
            const size_t length = walk.starts[k + 1] - walk.starts[k];
            for (size_t v = found == visits.end() ? 0 : found->second.size(); v-- > 0;) {
                const size_t r = found->second[v];
                if (length == graph.get_length(along[r])
                    && sequence.compare(walk.starts[k], length, on_reference, step_start[r],
                                        length) == 0) {
                    pairs.emplace_back(k, r);
                }
            }
        }
        // The pair that ends the longest chain of each length so far, and the pair before each.
        vector<size_t> ends;
        vector<size_t> before(pairs.size());
        for (size_t p = 0; p < pairs.size(); ++p) {
            const auto at = std::ranges::lower_bound(ends, pairs[p].second, {}, [&](size_t e) {
                return pairs[e].second;
            });
            before[p] = at == ends.begin() ? pairs.size() : *(at - 1);
            if (at == ends.end()) {
                ends.push_back(p);
            } else {
                *at = p;
            }
        }
        vector<FlatAnchor> anchors;
        for (size_t p = ends.empty() ? pairs.size() : ends.back(); p < pairs.size(); p = before[p]) {
            const auto [k, r] = pairs[p];
            anchors.push_back(FlatAnchor{step_start[r], walk.starts[k], graph.get_length(along[r])});
        }
        std::ranges::reverse(anchors);
        return anchors;
    };
    const shared_ptr<FlatRun> run = block_records.align_flat(
        std::move(reference), std::move(strands), refused, guides, anchors_of);
    if (!run) {
        return false;
    }
    run->id = plan.sites.size() == 1
                  ? plan.sites.front()->id
                  : site_name(graph, sites.get_site_start(plan.sites.front()->net),
                              sites.get_site_end(plan.sites.back()->net), output.translation());
    run->reference_walk = SpelledWalk{along, starts_of(reference_lengths)};
    for (size_t strand = 0; strand < ploidy; ++strand) {
        run->strands[strand].walk = std::move(walks[strand]);
    }
    // The records are phased as the record of the run's first site is.
    run->phase_set = emit_phasing && orders_strands(phase, read_strands, splicer)
                         ? (int64_t)phase.phase_set
                         : -1;
    block_records.route_flat(graph, *run);
    // Each record is written by the site that owns it. Every site of the run gets a part, so
    // that its own lines are left out, even where it owns no record.
    vector<pair<StagedSite*, size_t>> owners = flat_owners(plan, *run, ploidy);
    map<StagedSite*, FlatSite> parts;
    for (size_t m = 0; m < plan.sites.size(); ++m) {
        parts.try_emplace(plan.sites[m], FlatSite{run, origins[m], {}, {}});
    }
    for (size_t cut = 0; cut < run->cuts.size(); ++cut) {
        const auto& [owner, origin] = owners[cut];
        parts.try_emplace(owner, FlatSite{run, origin, {}, {}}).first->second.cuts.push_back(cut);
    }
    for (auto& [site, flat] : parts) {
        for (int strand = 0; strand < (int)ploidy; ++strand) {
            flat.travs.push_back(*splicer.strand_traversal(*site, strand));
        }
        site->flat = std::move(flat);
    }
    block_records.count_flat_run(*run, plan.sites.size());
    return true;
}

vector<pair<StagedSite*, size_t>> FlatRecordPlanner::flat_owners(const FlatRunPlan& plan,
                                                                const FlatRun& run,
                                                                size_t ploidy) const {
    StagedSite& first = *plan.sites.front();
    const string& path = first.reference.path_name;
    // Where the first base of a site's reference allele is on the path.
    auto start_on_path = [&](const StagedSite& site) -> optional<int64_t> {
        if (site.reference.no_reference || site.reference.path_name != path) {
            return std::nullopt;
        }
        const auto interval = get_ref_interval(graph, sites.get_site_start(site.net),
                                               sites.get_site_end(site.net), path);
        if (get<0>(interval) < 0 || get<2>(interval)) {
            return std::nullopt;
        }
        return get<0>(interval) + site.reference.offset;
    };
    // A site and the offsets in the run's reference where its reference allele starts and ends.
    struct Span {
        StagedSite* site;
        size_t begin;
        size_t end;
    };
    const optional<int64_t> zero = start_on_path(first);
    // The span of a site that can own a record: one that is rendered, with a genotype, and that
    // each strand crosses, so that its record gives each strand an allele.
    auto span_of = [&](const StagedSite& site) -> optional<Span> {
        const auto rendered = rendered_sites.find(site.record_key);
        const optional<int64_t> at = start_on_path(site);
        if (rendered == rendered_sites.end() || !zero || !at || *at < *zero
            || site.alleles.ref_allele < 0 || linker.chosen_genotype(site).empty()) {
            return std::nullopt;
        }
        for (int strand = 0; strand < (int)ploidy; ++strand) {
            if (!splicer.strand_traversal(site, strand)) {
                return std::nullopt;
            }
        }
        const auto begin = (size_t)(*at - *zero);
        return Span{rendered->second, begin,
                    begin + site.alleles.sequence(graph, site.alleles.ref_allele).size()};
    };
    // The spans of the top-level sites of the run, and of the sites under each site.
    vector<Span> top;
    unordered_map<size_t, vector<Span>> under;
    for (const vector<StagedSite*>* level : {&plan.sites, &plan.between}) {
        for (const StagedSite* site : *level) {
            if (optional<Span> span = span_of(*site)) {
                top.push_back(*span);
            }
            splicer.for_each_under(site->record_key, [&](const StagedSite& nested) {
                if (optional<Span> span = span_of(nested)) {
                    under[nested.placement.parent_record_key].push_back(*span);
                }
            });
        }
    }
    vector<pair<StagedSite*, size_t>> owners;
    for (const FlatCut& cut : run.cuts) {
        // The reference bases the record changes, or for an insertion the bases on either side
        // of it. The base before a deletion is left out, since it can be the last base of a
        // boundary node that the site before shares.
        const FlatDifference& difference = cut.difference;
        const bool insertion = difference.ref_begin == difference.ref_end;
        const size_t begin = difference.ref_begin - (insertion ? 1 : 0);
        const size_t end = insertion ? difference.ref_begin + 1 : difference.ref_end;
        auto holds = [&](const Span& span) { return span.begin <= begin && end <= span.end; };
        // The smallest top-level site that holds the record, if it lies in every other that does.
        const Span* at = nullptr;
        for (const Span& span : top) {
            if (holds(span) && (at == nullptr || span.end - span.begin < at->end - at->begin)) {
                at = &span;
            }
        }
        if (at == nullptr || !std::ranges::all_of(top, [&](const Span& span) {
                return !holds(span) || (span.begin <= at->begin && at->end <= span.end);
            })) {
            owners.emplace_back(&first, 0);
            continue;
        }
        // Go down while exactly one site under the site holds the record. A merged site has no
        // child chains, so the sites under it do not spell its strands.
        while (!sites.is_merged_site(at->site->net)) {
            const auto found = under.find(at->site->record_key);
            if (found == under.end() || std::ranges::count_if(found->second, holds) != 1) {
                break;
            }
            at = &*std::ranges::find_if(found->second, holds);
        }
        owners.emplace_back(at->site, at->begin);
    }
    return owners;
}

void FlatRecordPlanner::plan(StagedSiteTable& staged_sites) {
    withheld.clear();
    vector<StagedSite*> roots;
    for (size_t q = 0; q < staged_sites.queue_count(); ++q) {
        for (StagedSite& site : staged_sites.queue(q)) {
            if (site.placement.parent_record_key == 0) {
                roots.push_back(&site);
            }
        }
    }
    vector<char> can(roots.size(), 0);
#pragma omp parallel for schedule(dynamic, 64)
    for (size_t i = 0; i < roots.size(); ++i) {
        can[i] = can_flatten(*roots[i]);
    }
    const vector<FlatRunPlan> runs = flat_runs(roots, can);
    // Align the runs longest first, so that a long run does not start last and keep one thread
    // busy after the others have finished.
    vector<size_t> run_bases(runs.size());
#pragma omp parallel for schedule(dynamic, 1024)
    for (size_t r = 0; r < runs.size(); ++r) {
        run_bases[r] = flat_run_bases(runs[r]);
    }
    vector<size_t> longest_first(runs.size());
    std::iota(longest_first.begin(), longest_first.end(), 0);
    std::ranges::stable_sort(longest_first, std::greater<>(),
                             [&run_bases](size_t r) { return run_bases[r]; });
    // The sites under the sites of each run that is written, and the edit sites between them.
    vector<vector<size_t>> under(runs.size());
    vector<vector<size_t>> between(runs.size());
#pragma omp parallel for schedule(dynamic, 1)
    for (size_t k = 0; k < longest_first.size(); ++k) {
        const size_t r = longest_first[k];
        auto write = [&](const FlatRunPlan& plan) {
            FlatRefusal refused{};
            if (!align_flat_run(plan, refused)) {
                if (plan.sites.size() > 1) {
                    block_records.count_flat_run_refusal(refused);
                } else {
                    block_records.count_flat_refusal(refused);
                }
                return false;
            }
            for (const StagedSite* site : plan.sites) {
                splicer.for_each_under(site->record_key, [&](const StagedSite& nested) {
                    // A site with no genotype keeps its no-call line, which changes no strand.
                    if (!linker.chosen_genotype(nested).empty()) {
                        under[r].push_back(nested.record_key);
                    }
                });
            }
            for (const StagedSite* site : plan.between) {
                between[r].push_back(site->record_key);
            }
            return true;
        };
        if (!write(runs[r]) && runs[r].sites.size() > 1) {
            // Each site of the run, and each edit site between them, is a run of its own.
            for (StagedSite* site : runs[r].sites) {
                write(FlatRunPlan{{site}, {}, {}});
            }
            for (StagedSite* site : runs[r].between) {
                write(FlatRunPlan{{site}, {}, {}});
            }
        }
    }
    size_t nested = 0;
    size_t edits = 0;
    for (size_t r = 0; r < runs.size(); ++r) {
        for (const size_t key : under[r]) {
            // Only a site in a render queue has a line to leave out.
            if (rendered_sites.contains(key)) {
                nested += (size_t)withheld.insert(key).second;
            }
        }
        for (const size_t key : between[r]) {
            edits += (size_t)withheld.insert(key).second;
        }
    }
    block_records.count_flat_withheld(nested, edits);
}

}
