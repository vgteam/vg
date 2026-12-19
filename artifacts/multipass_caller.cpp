#include <atomic>
#include <chrono>
#include <cstdlib>
#include <fstream>
#include <limits>
#include <numeric>

#include <omp.h>

#include "multipass_caller.hpp"
#include "symbolic_allele.hpp"
#include "../src/utility.hpp"

namespace vg::multipass {

MultiPassCaller::MultiPassCaller(const PathPositionHandleGraph& graph,
                                 ReadLikelihoodSnarlCaller& genotyper,
                                 const SnarlDecomposition& decomposition,
                                 SortedVCFWriter& output, const string& sample_name,
                                 SiteTraversalFinder& traversal_finder,
                                 ReferencePathTable ref_paths, bool genotype_snarls,
                                 const pair<size_t, size_t>& allele_length_range) :
    graph(graph),
    snarl_caller(genotyper),
    sites(decomposition, graph),
    walker(sites, graph),
    output(output),
    site_emitter(*this, output),
    sample_name(sample_name),
    ref_paths(std::move(ref_paths)),
    genotype_snarls(genotype_snarls),
    splicer(graph, sites, phase_table),
    candidates(graph, traversal_finder, this->ref_paths, allele_length_range),
    record_renderer(phase_table, read_strands, linker, anchor_collector, fill_anchors)
{
    site_emitter.genotype_snarls = genotype_snarls;
    // Every call info this caller writes is the read-likelihood genotyper's, which writes GL in
    // colexicographic order.
    site_emitter.gl_layout = GLLayout::Colexicographic;
    install_widgets();
}

void MultiPassCaller::call(GraphCaller::RecurseType recurse_type,
                           const function<void()>& release_reads_now) {
    release_reads = release_reads_now;
    // Sized here rather than inside the parallel region that writes it.
    staged_sites.start(max((size_t)get_thread_count(), (size_t)omp_get_max_threads()));
    if (off_panel.is_enabled()) {
        off_panel.open(max((size_t)get_thread_count(), (size_t)omp_get_max_threads()));
    }
    // Configured here, once call_main has set nested calling and off-reference descent.
    tree_genotyper.configure(
        TreeGenotyper::Parts{
            .graph = &graph,
            .candidates = &candidates,
            .genotyper = &snarl_caller,
            .linker = &linker,
            .staged_sites = &staged_sites,
            .descent_policy = &descent_policy,
            .descent_counters = &descent_counters,
            .ploidy_regions = &ploidy_regions,
            .ref_paths = &ref_paths,
            .site_id = [this](const handle_t& start, const handle_t& end) {
                return site_name(graph, start, end, output.translation());
            },
            .edit_source = off_panel.source(),
            .read_source = read_source,
            .edit_outcomes = off_panel.outcomes(),
            .sites = &sites,
        },
        TreeGenotyper::Options{
            .nested_calling = nested_calling,
            .off_reference = off_reference_nesting,
            .group_candidates = group_candidates,
            .edit_bar = off_panel.bar(),
        });

    // Place the fill points before the direct pass, and have the read source pass each window it
    // fetches whole to the fill anchors, which place the reads crossing that window's points while
    // the window is in memory. The fill windows must be the source's windows, or
    // `resolve_window_reads` takes none of them; `snarl_batch_window` is the source's window (see
    // `set_snarl_batching`). The observer adds nothing to the source's tallies of read starts or to
    // its off-panel candidates, so it cannot change a genotype.
    const size_t fill_window = snarl_batch_window > 0 ? snarl_batch_window : FILL_READ_WINDOW;
    const bool fill_reads = fill_anchors.is_enabled() && read_source != nullptr;
    if (fill_reads) {
        fill_anchors.place_points(graph, fill_window);
        read_source->set_window_observer(
            [this](nid_t first, nid_t last, const SiteReadSource::WindowReads& reads) {
                fill_anchors.resolve_window_reads(first, last, reads);
            });
    }

    // The direct pass.
    walker.walk(recurse_type, snarl_batch_window, show_progress,
                [&](const net_handle_t& site) { return tree_genotyper.genotype(site); });
    if (off_panel.is_enabled()) {
        // The edit sites no site holds. A windowed source has counted only the windows the sites
        // fetched, so first it counts every window of the called reference paths: then it has the
        // candidates the in-memory source counts from all its reads.
        count_reference_windows();
        tree_genotyper.genotype_top_level_edits(off_panel.source()->counted_edit_candidates());
    }
    if (const auto* windowed = dynamic_cast<const WindowedSiteReadSource*>(read_source)) {
        // The stretches of the reference whose reads no site's fetch examined.
        graph.for_each_path_handle([&](const path_handle_t& path) {
            if (ref_paths.contains(graph.get_path_name(path))) {
                add_limit_count(Limit::unexamined_reference,
                                unexamined_stretches(graph, path, [&](nid_t id) {
                                    return windowed->examined(id);
                                }));
            }
        });
    }
    if (show_progress) {
        report_descent_instrumentation();
    }
    if (fill_reads) {
        // No fetch is running between the passes, so the observer can be removed. Then place the
        // reads at the fill points of the windows the direct pass never fetched whole, while the
        // read source is open. No pass after the direct pass reads reads, and this query adds
        // nothing to the source's tallies of read starts or to its off-panel candidates, so it
        // cannot change a genotype.
        read_source->set_window_observer(nullptr);
        fill_anchors.place(sites);
        fill_anchors.resolve_reads(*read_source);
    }
    release_reads();

    // Round 1's linkage pass, then read phasing and any further rounds, then the render.
    run_linkage_pass();
    phase_and_regenotype();
    render_retained_records();
    // Anchors are collected while records are built, so they are written afterwards. Does nothing
    // unless anchors are on. The render marked the called walks across the fill points, so the
    // fill anchors are made now.
    if (fill_anchors.is_enabled()) {
        fill_anchors.add_anchors(anchor_collector);
    }
    anchor_collector.write(sample_name);
    if (fill_anchors.is_enabled() && anchor_collector.is_enabled()) {
        fill_anchors.report(cerr);
    }

    // The reports, and the mosaic, need to know which sites have a line, so they come last.
    finalise_linkage_outputs();
    off_panel.report(tree_genotyper.edit_nodes_after_pass());
    if (phase_declined.load() > 0 || quality_declined.load() > 0) {
        cerr << "[vg call] linkage: " << phase_declined.load()
             << " phases refused by the record they were rendered onto, and "
             << quality_declined.load() << " quality rewrites refused" << endl;
    }
    write_no_panel_blocks();
    write_marks();
    block_records.report();
}

void MultiPassCaller::count_reference_windows() const {
    const SiteReadSource* source = off_panel.source();
    if (dynamic_cast<const WindowedSiteReadSource*>(source) == nullptr) {
        // The in-memory source counted every read when it loaded them.
        return;
    }
    vector<nid_t> nodes;
    graph.for_each_path_handle([&](const path_handle_t& path) {
        if (ref_paths.contains(graph.get_path_name(path))) {
            graph.for_each_step_in_path(path, [&](const step_handle_t& step) {
                nodes.push_back(graph.get_id(graph.get_handle_of_step(step)));
            });
        }
    });
    std::ranges::sort(nodes);
    auto repeats = std::ranges::unique(nodes);
    nodes.erase(repeats.begin(), repeats.end());
    // Looking up a window's candidates fetches and counts the window if no site did. The nodes
    // are sorted, so each window's are consecutive, and the windows are looked up in parallel.
    vector<size_t> window_starts;
    for (size_t i = 0; i < nodes.size(); ++i) {
        if (i == 0 || !source->fetched_together(nodes[window_starts.back()], nodes[i])) {
            window_starts.push_back(i);
        }
    }
    const size_t windows = window_starts.size();
    window_starts.push_back(nodes.size());
#pragma omp parallel for schedule(dynamic, 1)
    for (size_t w = 0; w < windows; ++w) {
        const vector<nid_t> in_window(nodes.begin() + window_starts[w],
                                      nodes.begin() + window_starts[w + 1]);
        source->for_each_edit_candidate(in_window, [](const EditCandidate&) {});
    }
}

LimitCount unexamined_stretches(const PathHandleGraph& graph, const path_handle_t& path,
                                const function<bool(nid_t)>& examined) {
    LimitCount found;
    size_t open = 0;
    bool in_stretch = false;
    auto close = [&]() {
        if (in_stretch) {
            found.note(open, open, 0);
        }
        in_stretch = false;
        open = 0;
    };
    graph.for_each_step_in_path(path, [&](const step_handle_t& step) {
        const handle_t handle = graph.get_handle_of_step(step);
        if (examined(graph.get_id(handle))) {
            close();
        } else {
            in_stretch = true;
            open += graph.get_length(handle);
        }
    });
    close();
    return found;
}

string MultiPassCaller::record_id_of_site(const net_handle_t& site) const {
    if (sites.is_edit(site)) {
        auto found = edit_record_ids.find(sites.canonical(site));
        return found != edit_record_ids.end() ? found->second : string();
    }
    return site_name(graph, sites.get_site_start(site), sites.get_site_end(site),
                     output.translation());
}

void MultiPassCaller::report_descent_instrumentation() const {
    size_t total = 0;
    for (int d = 0; d < 16; ++d) {
        total += descent_counters.depth_hist[d].load();
    }
    if (total == 0) {
        // Nested descent did not run.
        return;
    }
    cerr << "[vg call] descent depth:";
    for (int d = 1; d < 16; ++d) {
        size_t n = descent_counters.depth_hist[d].load();
        if (n > 0) {
            cerr << " " << d << "=" << n;
        }
    }
    cerr << " (" << total << " child calls)" << endl;
    if (descent_counters.child_multi_crossing.load() > 0) {
        cerr << "[vg call] descent: " << descent_counters.child_multi_crossing.load()
             << " children a called traversal enters more than once; visits after the first are"
             << " masked, so each contributes one copy and its first crossing's distance" << endl;
    }
    cerr << "[vg call] descent skipped: " << descent_counters.skipped_no_copy.load()
         << " children no called allele reaches, " << descent_counters.skipped_no_ref.load()
         << " with no reference path through them" << endl;
    if (descent_counters.off_reference.load() > 0 || descent_counters.no_ref_recorded.load() > 0) {
        cerr << "[vg call] off-reference nested: " << descent_counters.off_reference.load()
             << " chains the reference does not cross were descended into, "
             << descent_counters.no_ref_recorded.load() << " recorded into the linkage layer with no line;"
             << " copies 0/1/2 = " << descent_counters.no_ref_copies[0].load() << "/"
             << descent_counters.no_ref_copies[1].load() << "/" << descent_counters.no_ref_copies[2].load() << endl;
    }
}

MultiPassCaller::StagedSiteEmitter::StagedSiteEmitter(MultiPassCaller& caller,
                                                      SortedVCFWriter& output) :
    SiteEmitter(output), caller(caller) {
    // Nothing to do
}

bool MultiPassCaller::StagedSiteEmitter::same_as_reference(const CalledSite& site, int trav) {
    return caller.nested_calling
           && caller.is_symbolically_reference(caller.rendered_site(site), trav,
                                               site.ref_trav_idx);
}

int64_t MultiPassCaller::StagedSiteEmitter::phase(const CalledSite& site,
                                                  const vector<int>& genotype,
                                                  const map<int, int>& trav_to_allele,
                                                  string& gt) {
    return caller.phase_record_genotype(caller.rendered_site(site).record_key, genotype,
                                        trav_to_allele, gt);
}

int MultiPassCaller::StagedSiteEmitter::write_blocks(const PathPositionHandleGraph& graph,
                                                     const CalledSite& site,
                                                     const SiteRecord& record) {
    const StagedSite& staged = caller.rendered_site(site);
    if (staged.flat) {
        // The fill on the run's strands, which a run with none has on no strand.
        static const StrandFill no_fill;
        const StrandFill* fill = nullptr;
        if (caller.assembly.enabled()) {
            const auto found = caller.flat_fill.find(staged.flat->run.get());
            fill = found == caller.flat_fill.end() ? &no_fill : &found->second;
        }
        // The flat records stand in for the site's record.
        caller.block_records.write_flat(
            graph, *staged.flat, output.sample_name(), output.translation(), record, gl_layout,
            [this, &staged](vcflib::Variant& line, size_t cut) {
                caller.finish_moved_record(line);
                // The records at one POS are ordered by the run's ID and their index among the
                // run's records, whichever sites own them.
                const string order = staged.flat->run->id + "_" + std::to_string(cut);
                const bool added = output.add_variant(line, cut, false, &order);
                if (!added) {
                    // The writer refuses a line longer than it holds.
                    stringstream text;
                    text << line;
                    count_limit(Limit::vcf_line, 0, text.str().size(),
                                (size_t)SortedVCFWriter::max_vcf_line_length);
                    cerr << "Warning [vg call]: Skipping variant at " << line.sequenceName << ":"
                         << line.position << " with ID=" << line.id
                         << " because its line length of " << text.str().length()
                         << " exceeds vg's limit of " << SortedVCFWriter::max_vcf_line_length
                         << endl;
                }
                return added;
            },
            fill);
    }
    if (caller.flatten_records && caller.withholds_lines(staged)) {
        // Under flat records a site whose lines are kept out has a line where its record has an
        // ALT, which is where some strand differs from the reference. A record with no ALT goes
        // to the writer hidden, as the site record of any other site does, so that the records
        // nested in it can name it.
        return record.variant.alt.empty() ? -1 : 1;
    }
    return -1;
}

bool MultiPassCaller::StagedSiteEmitter::withholds_record(const CalledSite& site) {
    return caller.withholds_lines(caller.rendered_site(site));
}

void MultiPassCaller::StagedSiteEmitter::finish_record(const CalledSite& site, SiteRecord& record) {
    caller.finish_moved_record(record.variant);
    caller.add_fill_field(caller.rendered_site(site), record);
}

void MultiPassCaller::StagedSiteEmitter::on_site_done(const CalledSite& site,
                                                      const map<int, int>& trav_to_allele,
                                                      bool has_line) {
    // The linkage model gets the site whether or not it has a line. A parent written as the
    // reference still has two alleles, which differ only inside its children, and the children
    // need them to know which strand carries the chain. In VCF allele numbering such a parent is
    // 0/0; only in traversal space is it heterozygous.
    if (!caller.linker.enabled()) {
        return;
    }
    // The site was recorded when it was genotyped. What remains is the traversal-to-VCF-allele
    // map, which depends on the alleles the record chose, and whether a line was written. A
    // site written as blocks gives an empty map, since each block numbers its own alleles, and
    // the linkage model then gets an empty map too.
    vector trav_to_allele_vec(trav_to_allele.empty() ? 0 : site.traversal_count, -1);
    for (const auto& [trav, allele] : trav_to_allele) {
        if (trav >= 0 && (size_t)trav < trav_to_allele_vec.size()) {
            trav_to_allele_vec[trav] = allele;
        }
    }
    caller.linker.collector()->set_allele_map(caller.rendered_site(site).record_key,
                                              trav_to_allele_vec, has_line);
}

const StagedSite& MultiPassCaller::rendered_site(const CalledSite& site) const {
    return *rendered_sites.at(record_key_of(*site.id));
}

bool MultiPassCaller::can_flatten(const StagedSite& site) const {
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

bool MultiPassCaller::orders_strands(const LinkageCollector::PhaseCall& phase) const {
    // Where neither the panel nor the reads order the pair, the record claims no phase. A site
    // with sites staged under it keeps its phase, since its one-copy children's `a|.` GTs name
    // its strands; so does a one-copy chain, whose GT shape says which strand it is on.
    return !(phase.ploidy == 2 && phase.order_arbitrary
             && !read_strands.read_ordered().count(phase.record_key)
             && !splicer.has_children(phase.record_key));
}

vector<MultiPassCaller::FlatRunPlan> MultiPassCaller::flat_runs(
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
                          || orders_strands(*phase_of(i)));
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

size_t MultiPassCaller::flat_run_bases(const FlatRunPlan& plan) const {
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

bool MultiPassCaller::align_flat_run(const FlatRunPlan& plan, FlatRefusal& refused) const {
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
    run->phase_set = emit_phasing && orders_strands(phase) ? (int64_t)phase.phase_set : -1;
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

vector<pair<StagedSite*, size_t>> MultiPassCaller::flat_owners(const FlatRunPlan& plan,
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

void MultiPassCaller::plan_flat_records() {
    flat_withheld.clear();
    if (!flatten_records) {
        return;
    }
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
                nested += (size_t)flat_withheld.insert(key).second;
            }
        }
        for (const size_t key : between[r]) {
            edits += (size_t)flat_withheld.insert(key).second;
        }
    }
    block_records.count_flat_withheld(nested, edits);
}

RecordRenderer::WrittenAlleles MultiPassCaller::write_site(StagedSite& site,
                                                           const vector<int>& genotype) {
    // A parent spells its children's chosen alleles.
    if (AlleleSplicer::SplicedAlleles spliced; splicer.splice(site, spliced)) {
        site.spliced = std::move(spliced);
    }
    // The alleles the record spells, and their step sequences.
    const vector<Traversal>& spelled = site.spliced ? site.spliced->travs : site.alleles.walks;
    AlleleSequences own_steps;
    if (!site.spliced) {
        own_steps = site.alleles.all_step_sequences(graph);
    }
    const AlleleSequences& steps = site.spliced ? site.spliced->sequences : own_steps;
    // Whether the called genotype has an allele built from the reads, or assembled from the reads
    // of a strand: here, or, for a site written as flat records, at a site nested in it.
    bool consensus_called = false;
    bool assembled_called = false;
    auto note = [&](const StagedSite& at, const vector<int>& called) {
        for (const int allele : called) {
            consensus_called = consensus_called || at.is_consensus_allele(allele);
            assembled_called = assembled_called || at.is_assembled_allele(allele);
        }
    };
    note(site, genotype);
    if (site.flat) {
        splicer.for_each_under(site.record_key, [&](const StagedSite& at) {
            note(at, linker.chosen_genotype(at));
        });
    }
    consensus_called = consensus_called && read_consensus.enabled();
    assembled_called = assembled_called && assembly.enabled();
    RecordRenderer::WrittenAlleles written;
    const SiteEmitter::Outcome outcome = site_emitter.emit(
        graph,
        CalledSite{
            .start = sites.get_site_start(site.net),
            .end = sites.get_site_end(site.net),
            .ref_path_name = site.reference.path_name,
            .ref_offset = site.reference.offset,
            .genotype = genotype,
            .ref_trav_idx = site.alleles.ref_allele,
            .traversal_count = site.alleles.walks.size(),
            .ploidy = site.ploidy,
            .id = &site.id,
        },
        [&](size_t allele) {
            return make_pair(allele_sequence(graph, spelled[allele], own_sequences(&steps, allele)),
                             visits_of(graph, site.alleles.walks[allele]));
        },
        // A written allele's scored allele is its traversal, since the site's walks are the ones
        // it was scored with, in order. Two alleles can share a walk when one has step sequences,
        // so they are told apart by index rather than by walk.
        [&](const vector<int>& allele_traversals, const vector<int>& vcf_genotype,
            vcflib::Variant& record) {
            written = {allele_traversals, vcf_genotype};
            snarl_caller.write_vcf_fields(allele_traversals, vcf_genotype, site.call_info.get(),
                                          sample_name, record);
            if (sites.is_edit(site.net)) {
                record.infoFlags["OP"] = true;
            }
            if (consensus_called) {
                record.infoFlags["CR"] = true;
            }
            if (assembled_called) {
                record.infoFlags["AS"] = true;
            }
        });
    site.spliced.reset();
    site.flat.reset();
    return outcome == SiteEmitter::Outcome::Written ? written : RecordRenderer::WrittenAlleles();
}

void MultiPassCaller::finish_moved_record(vcflib::Variant& record) {
    if (!linker.enabled()) {
        return;
    }
    // The record already carries the chosen genotype, since it was built from it.
    const auto& quality = linker.collector()->moved_quality();
    if (quality.empty()) {
        return;
    }
    // Keyed by the site's record key: the hash of the record's ID, or of the site's ID for a block
    // record.
    auto found = quality.find(record_key_of(block_site_name(record.id)));
    if (found != quality.end()
        && !ReadLikelihoodSnarlCaller::rewrite_quality_for_chosen_genotype(
               record, sample_name, found->second, linkage_min_confidence)) {
        ++quality_declined;
    }
}

/// The header line of INFO/OP.
static const char* const OP_HEADER_LINE =
    "##INFO=<ID=OP,Number=0,Type=Flag,Description=\"Off-panel variant (--off-panel): "
    "the ALT is a change recurring in the reads that no walk of the graph spells, "
    "called at an edit site. Its ID starts with op\">";

/// The header line of INFO/AS.
static const char* const AS_HEADER_LINE =
    "##INFO=<ID=AS,Number=0,Type=Flag,Description=\"Assembled allele (--assemble-alleles): the "
    "called genotype of the record's snarl, or of a snarl in its run of flat records, has an "
    "allele assembled from the reads of one called haplotype. Its AT is the walk the strand is "
    "called as, whose bases the allele changes.\">";

/// The header line of INFO/FB.
static const char* const FB_HEADER_LINE =
    "##INFO=<ID=FB,Number=A,Type=Integer,Description=\"Fill bases (--assemble-alleles), on a "
    "record with AS: for each ALT, the number of the bases of the ALT allele string, its anchor "
    "base included for an indel, that are kept bases: bases a rebuilt allele keeps from what the "
    "strand was called as before, where no assembled contig is placed. The largest over the "
    "strands that carry the ALT; 0 where none are, and . where the ALT's bases cannot be placed "
    "on the rebuilt allele. The exact stretches are in the --marks-out file\">";

/// The header line of INFO/CR.
static const char* const CR_HEADER_LINE =
    "##INFO=<ID=CR,Number=0,Type=Flag,Description=\"Read consensus (--read-consensus): the "
    "called genotype of the record's snarl has an allele that is the consensus of the reads "
    "spanning the snarl. Its AT is the walk the strand is called as, whose bases the allele "
    "changes, or the snarl's two bound nodes alone where the allele is given as its bases. The "
    "record's site can be a run of neighbouring snarls of one chain made one site, which is "
    "named by the run's two outer bound nodes. On a flat record (INFO/FL), the called "
    "genotype of a top-level snarl of the record's run, or of a snarl nested in one, has such "
    "an allele\">";

/// The header line of INFO/SB.
static const char* const SB_HEADER_LINE =
    "##INFO=<ID=SB,Number=2,Type=Integer,Description=\"Index and count of this "
    "flat record among the flat records of its top-level snarl, or of its run of "
    "snarls; the count can be 1. A flat record's ID is the snarl's ID with _ and the "
    "index appended. DOUBLE COUNTING: the per-sample evidence is the SNARL's, repeated "
    "on every flat record, not apportioned between them -- AD, GL, GQ, GQI, GP and QUAL "
    "are identical across the set, because the genotype likelihood was computed over "
    "whole-snarl traversals. DP, DR and BL are per-site read counts. So any consumer "
    "that sums, averages or otherwise aggregates evidence across records must group by "
    "the snarl's ID first and count each snarl once. Records without SB are site "
    "records: the only record their snarl emitted.\">";

/// The header line of INFO/FL.
static const char* const FL_HEADER_LINE =
    "##INFO=<ID=FL,Number=0,Type=Flag,Description=\"Flat record: a "
    "base-level difference between the strands and the reference over a run of neighbouring "
    "top-level sites of one chain, or over one top-level site, where each strand is spelled "
    "with the called alleles of the sites of the run, of the sites nested in them and of the "
    "edit sites between them, which have no other records. Each strand is aligned to the "
    "reference by itself. A run of mismatches is one record, and so is a gap, with the "
    "reference base before it. The differences of the strands that cover the same reference "
    "bases are one record, with GT 1|1, 1|2, 1|0 or 0|1. A strand with no difference there is "
    "0, or * where another of its records covers some of those bases. The record belongs to the innermost of those sites whose reference "
    "allele holds the bases it replaces, or those on either side of an insertion, and whose "
    "genotype gives each strand an allele; to the site they "
    "are nested in where several side by side hold it; and to the run's first site where "
    "none does. The ID is that site's ID with _ and the record's index among its records "
    "(INFO/SB) appended. QUAL and the FORMAT fields other than GT and PS are those of that "
    "site, with AD and GL taken through its allele each strand carries. AT is the walk of "
    "the reference, or of a strand with the allele, that spells exactly the allele's bases, "
    "or . where no walk of whole nodes does\">";

/// The header line of INFO/RT.
static const char* const RT_HEADER_LINE =
    "##INFO=<ID=RT,Number=A,Type=String,Description=\"Route of a parent flat record through "
    "selected gRef fragments, per ALT, or . for an ALT with none. Pieces are joined by |, in ALT "
    "order, each F:start-end@offset: the ALT has the bases start to end of contig F (1-based, "
    "inclusive, in the fragment's unclipped coordinates) from its 0-based offset. A record is "
    "a parent where its strand follows at least 50 bases of F inside it, and some strand's "
    "record differs from F on that stretch of F. It keeps the reference bases it has without "
    "routes; its ALT is the strand's bases with each such piece given F's own bases, and the "
    "records on contig F inside start-end, those of the strands that carry the ALT, give each "
    "strand's own bases there. Overlapping parents are one, so two strands that differ only "
    "inside a piece share an ALT. A parent's alleles keep their common first and last bases. Its AT "
    "is . for an ALT with a route\">";

void MultiPassCaller::index_route_fragments() {
    route_fragments = vg::multipass::index_route_fragments(
        graph, [&](const string& name) { return ref_paths.contains(name); },
        [&](const string& name) { return (int64_t)ref_paths.offset_of(name); });
    block_records.set_route_fragments(&route_fragments);
}

void MultiPassCaller::add_header_lines() {
    if (no_panel.has_value()) {
        output.add_info_line(
            "##INFO=<ID=END,Number=1,Type=Integer,Description=\"The last base of the stretch a "
            "block record covers\">");
        output.add_filter_line(
            "##FILTER=<ID=nopanel,Description=\"The sampled graph carries only reference sequence "
            "over this stretch and no panel haplotype has that sequence across it, so the panel "
            "gives no support here and calls rest on the reads alone. The stretch's block record "
            "has a missing genotype\">");
        output.add_alt_line(
            "##ALT=<ID=*,Description=\"Any allele: the block record of a stretch over which the "
            "sampled graph carries only reference sequence and no panel haplotype has that "
            "sequence across it\">");
    }
    if (emit_phasing) {
        // FORMAT/PS is the VCF phase set, which phasing tools read. It is unrelated to INFO/PS,
        // vg's parent-snarl field; the two are in different namespaces, so both are legal, and
        // their descriptions say which is which.
        output.add_format_line(
            "##FORMAT=<ID=PS,Number=1,Type=Integer,Description=\"Phase set: the phase of a "
            "genotype is comparable only with others carrying the same PS. One phase set per "
            "chain, so blocks are chromosome-scale -- much longer than a read-based phaser "
            "gives, because the phase comes from the haplotype panel rather than from reads "
            "spanning consecutive sites. Not the INFO/PS emitted under -A, which is a parent "
            "snarl pointer\">");
    }
    if (off_panel.is_enabled()) {
        output.add_info_line(OP_HEADER_LINE);
    }
    if (read_consensus.enabled()) {
        output.add_info_line(CR_HEADER_LINE);
    }
    if (assembly.enabled()) {
        output.add_info_line(AS_HEADER_LINE);
        output.add_info_line(FB_HEADER_LINE);
    }
    if (flatten_records) {
        output.add_info_line(SB_HEADER_LINE);
        output.add_info_line(FL_HEADER_LINE);
    }
    if (block_records.has_route_fragments()) {
        output.add_info_line(RT_HEADER_LINE);
    }
}




void MultiPassCaller::install_widgets() {
    const SiteReader reader{
        .graph = &graph,
        .sites = &sites,
        .genotyper = &snarl_caller,
    };
    linker.set_site_reader(reader);
    rescorer.set_site_reader(reader);
    descent_policy.configure(&graph, &sites, &descent_counters);
}

void MultiPassCaller::rerun_linkage_pass() {
    if (!linker.enabled()) {
        return;
    }
    // Give the linkage model the corrected likelihoods, then run the linkage pass again in full, so that
    // every child is reassessed against its parent's new chosen pair, as on the first pass.
    linker.resync(staged_sites);
    run_linkage_pass();
}

void MultiPassCaller::phase_reads() {
    // Read phasing changes the linkage model's phase, so it does not run without it.
    if (linker.enabled()) {
        read_phaser.phase(staged_sites, phase_table, read_strands,
                          [this](const string& contig, size_t phase_set) {
                              return phase_set_id(contig, phase_set);
                          });
    }
}

bool MultiPassCaller::rescore() {
    // Re-genotyping changes the likelihoods the linkage model chooses from, so it does not run
    // without it.
    return linker.enabled()
           && rescorer.rescore(staged_sites, phase_table, read_strands, temper_fit,
                               [this](const string& contig, size_t phase_set) {
                                   return phase_set_id(contig, phase_set);
                               },
                               show_progress);
}

bool MultiPassCaller::run_regenotyping_round(size_t round, RoundHistory& history) {
    const RoundHistory::State before = RoundHistory::state(staged_sites, linker.collector());
    if (round == 2) {
        // Remember round 1's genotypes.
        history.remember(before);
    }
    const bool calls_moved = rescore();
    // Choose the genotypes even when the correction moved no direct call. It has already changed
    // every site's likelihoods in place, and GL is written from them.
    rerun_linkage_pass();
    phase_reads();
    const RoundHistory::State after = RoundHistory::state(staged_sites, linker.collector());
    const size_t moved = RoundHistory::changed(before, after);
    cerr << "[vg call] re-genotyping round " << round << ": " << moved
         << " chosen genotypes moved" << endl;
    if (!calls_moved) {
        cerr << "[vg call] re-genotyping: the correction moved no site's direct call;"
             << " stopping after round " << round << endl;
        return false;
    }
    if (moved == 0) {
        cerr << "[vg call] re-genotyping: converged after " << round << " rounds" << endl;
        return false;
    }
    if (const size_t entered = history.first_round_with(after); entered != 0) {
        cerr << "[vg call] re-genotyping: LIMIT CYCLE of period "
             << (history.rounds() - entered + 1) << ", entered at round " << entered
             << ". The iteration does not converge and no round of a cycle is more"
             << " the answer than another; stopping here and reporting it rather than"
             << " presenting round " << round << " as a fixed point" << endl;
        return false;
    }
    history.remember(after);
    if (round == rescorer.passes()) {
        if (rescorer.passes() == 2) {
            // This is the default number of passes.
            cerr << "[vg call] re-genotyping: one correction round applied; the iteration"
                 << " was not run further (--regeno-passes)" << endl;
        } else {
            cerr << "[vg call] re-genotyping: NOT CONVERGED and no repeated state seen --"
                 << " still moving " << moved << " genotypes at the round cap of "
                 << rescorer.passes() << ". A cycle longer than the rounds run"
                 << " cannot be detected, so raise the cap before concluding there is"
                 << " none" << endl;
        }
    }
    return true;
}

ReadConsensusStep::Parts MultiPassCaller::read_consensus_parts() {
    return ReadConsensusStep::Parts{
        .graph = &graph,
        .sites = &sites,
        .genotyper = &snarl_caller,
        .tree_genotyper = &tree_genotyper,
        .linker = &linker,
        .staged_sites = &staged_sites,
        .phase_table = &phase_table,
        .read_strands = &read_strands,
        .read_source = read_source,
    };
}

void MultiPassCaller::add_read_consensus_alleles() {
    if ((!read_consensus.enabled() && !assembly.enabled()) || !linker.enabled()) {
        return;
    }
    // The step asks which strand each read is on, so the read strand table needs its sums, as
    // the render builds them. No round of re-genotyping has run, so the calibration is the
    // temper re-genotyping was given, or else one fitted here.
    const RegenotypeParams& regenotyping = rescorer.params();
    read_strands.build_lambda(
        phase_table.calls(),
        [&](const string& contig, size_t phase_set) { return phase_set_id(contig, phase_set); },
        StrandCalibration{std::max(regenotyping.temper, 0.0),
                          regenotyping.ceiling < 0.0 ? 1.0 : regenotyping.ceiling},
        regenotyping);
    // The reads realigned to the assembled alleles are written again only with the GAF.
    proposal_step.set_keep_realigned(!graph_out.gaf_path.empty());
    const size_t changed = proposal_step.run(read_consensus, assembly, read_consensus_parts());
    // The step fetched reads, which no later pass does.
    release_reads();
    if (changed > 0) {
        // The sites that gained an allele have new calls, so choose the genotypes and phase the
        // reads again, as a re-genotyping round does after its correction.
        rerun_linkage_pass();
        phase_reads();
    }
}

void MultiPassCaller::phase_and_regenotype() {
    // Round 1 ends with read phasing. Its linkage pass has already run.
    phase_reads();
    add_read_consensus_alleles();
    if (rescorer.enabled() && rescorer.passes() >= 2) {
        // Remember every state the rounds reach, so that a cycle is recognised.
        RoundHistory history;
        for (size_t round = 2; round <= rescorer.passes(); ++round) {
            if (!run_regenotyping_round(round, history)) {
                break;
            }
        }
    } else {
        // With one pass, compute and report the correction, and keep nothing.
        rescore();
    }
    // The junctions of the assembled sites, reported once the phase is final.
    AssembledJunctions junctions;
    if (assembly.enabled() && linker.enabled()) {
        junctions = report_assembled_junctions(staged_sites, phase_table, read_strands, cerr);
    }
    if (read_consensus.enabled() || assembly.enabled()) {
        proposal_step.count_called(read_consensus_parts());
    }
    if (read_consensus.enabled()) {
        const ReadConsensusCounts& consensus = read_consensus.counts();
        proposal_step.report(cerr, consensus);
        LimitCount left_alone;
        left_alone.times = consensus.over_cap;
        add_limit_count(Limit::consensus_cap, left_alone);
        add_limit_count(Limit::consensus_read_bases, consensus.long_reads);
    }
    if (assembly.enabled()) {
        const AssemblyCounts& assembled = assembly.counts();
        proposal_step.report_assembly(cerr, assembled);
        add_limit_count(Limit::asm_read_window, assembled.short_reads);
        add_limit_count(Limit::scaffold_no_anchor, assembled.scaffolder.no_anchor);
        add_limit_count(Limit::scaffold_min_anchors, assembled.scaffolder.min_anchors);
        add_limit_count(Limit::scaffold_jump, assembled.scaffolder.jump);
        add_limit_count(Limit::scaffold_flank_edge, assembled.scaffolder.flank_edge);
        add_limit_count(Limit::scaffold_band, assembled.scaffolder.band);
        cerr << "[vg call] assembly: " << junctions.linked + junctions.unlinked
             << " junctions of assembled sites: " << junctions.linked << " linked by reads, "
             << junctions.unlinked << " with no read linking them, whose phase is not from reads"
             << endl;
    }
}

void MultiPassCaller::render_retained_records() {
    // Each read's strand log-odds, for the anchors collected during the render and the hand-off.
    // Read phasing is done, so `read_strands` is final here.
    read_strands.build_lambda(
        phase_table.calls(),
        [&](const string& contig, size_t phase_set) { return phase_set_id(contig, phase_set); },
        rescorer.last_counters().calibration,
        rescorer.params());
    // The phase, before any record is built, so that each record is phased as it is rendered. Also
    // before the hand-off, which collects anchors for the records that get no line
    // (`no_reference`) and reads the frozen phase to order them. If read
    // phasing ran, the phase table already carries its swaps.
    phase_table.freeze_for_render(emit_phasing);
    optional<NestedRecordCheck> nested_check;
    const bool check_paths = graph_out.enabled() && graph_out.check;
    if (nested_calling && check_output) {
        nested_check.emplace();
    }
    record_renderer.render(
        staged_sites,
        [&](StagedSite& site, const vector<int>& genotype) { return write_site(site, genotype); },
        show_progress,
        [&]() {
            splicer.index(staged_sites, emit_phasing);
            rendered_sites = staged_sites.by_key();
            plan_flat_records();
            collect_assembly_marks();
            if (nested_check || check_paths) {
                // Each strand at each top-level site, as the splicer spells it, before the sites
                // are freed as they are rendered.
                // A run of flat records is one region, from its first site; its strands are
                // unordered where its records are unphased.
                staged_sites.for_each([&](const StagedSite& site) {
                    if (site.placement.parent_record_key != 0 || site.alleles.ref_allele < 0
                        || (site.flat && site.flat->origin > 0)
                        || flat_withheld.contains(site.record_key)) {
                        return;
                    }
                    if (check_paths && !sites.is_edit(site.net)) {
                        strands_across.push_back(strand_across(site));
                    }
                    if (!nested_check) {
                        return;
                    }
                    // The site is placed as its record is, for its contig and position.
                    SiteRecord placed{};
                    place_record(graph, CalledSite{sites.get_site_start(site.net), sites.get_site_end(site.net),
                                                   site.reference.path_name, site.reference.offset, site.genotype, 0, 0, 0},
                                 nullptr, placed);
                    StrandRegion region{site.id, placed.variant.sequenceName, placed.variant.position,
                                        site.alleles.sequence(graph, site.alleles.ref_allele),
                                        {splicer.strand_sequence(site, 0), splicer.strand_sequence(site, 1)}};
                    if (site.flat) {
                        const FlatRun& run = *site.flat->run;
                        region.ref = run.reference;
                        for (size_t strand = 0; strand < 2; ++strand) {
                            region.strands[strand].reset();
                            if (strand < run.strands.size() && run.phase_set >= 0) {
                                region.strands[strand] = run.strands[strand].sequence;
                            }
                        }
                    }
                    (sites.is_edit(site.net) ? nested_check->edit_sites : nested_check->regions)
                        .push_back(std::move(region));
                });
            }
            if (mosaic_writer.is_enabled()) {
                // The mosaic needs each strand as the records spell it at every top-level
                // site, and the sites are freed as they are rendered. The phase is final here.
                StrandAlleles& kept = mosaic_writer.strand_alleles();
                staged_sites.for_each([&](const StagedSite& site) {
                    if (site.placement.parent_record_key != 0) {
                        return;
                    }
                    const bool edit_site = sites.is_edit(site.net);
                    kept.unphased_parents += (size_t)(splicer.has_children(site.record_key)
                                                      && !phase_table.rendered(site.record_key));
                    for (int strand = 0; strand < 2; ++strand) {
                        Traversal walk;
                        StepSequences steps;
                        const optional<int> trav = splicer.strand_traversal(site, strand);
                        if (!trav) {
                            continue;
                        }
                        if (!edit_site) {
                            splicer.strand_walk(site, strand, walk, steps);
                            kept.add_site(graph, site.record_key, strand, walk, steps);
                            if (graph_out.enabled() && !walk.empty()
                                && *trav < (int)site.alleles.realigned.size()
                                && site.alleles.realigned[*trav] != nullptr) {
                                rebuilt_reads.push_back(RebuiltSiteReads{
                                    strand,
                                    gbwt::Node::encode(graph.get_id(walk.front()), graph.get_is_reverse(walk.front())),
                                    gbwt::Node::encode(graph.get_id(walk.back()), graph.get_is_reverse(walk.back())),
                                    site.alleles.realigned[*trav]});
                            }
                        } else if (!site.alleles.spelled_by_walk(*trav)) {
                            kept.add_edit_site(graph, site.record_key, strand,
                                               site.alleles.walks[*trav],
                                               site.alleles.edits[*trav]);
                        }
                    }
                });
            }
        });
    if (nested_check) {
        check_nested_records(*nested_check);
    }
    rendered_sites.clear();
    flat_withheld.clear();
    // The runs are freed with their sites, so their fill is let go too.
    flat_fill.clear();
    fill_marks_of.clear();
    staged_sites.for_each([&](StagedSite& site) {
        if (sites.is_edit(site.net)) {
            edit_record_ids.emplace(sites.canonical(site.net), site.id);
        }
    });
    splicer.clear();
    staged_sites.release_unrendered();
}

StrandAcross MultiPassCaller::strand_across(const StagedSite& site) const {
    StrandAcross across;
    if (site.flat) {
        const FlatRun& run = *site.flat->run;
        across.start = gbwt::Node::encode(graph.get_id(run.reference_walk.steps.front()),
                                          graph.get_is_reverse(run.reference_walk.steps.front()));
        across.end = gbwt::Node::encode(graph.get_id(run.reference_walk.steps.back()),
                                        graph.get_is_reverse(run.reference_walk.steps.back()));
        for (size_t strand = 0; strand < 2 && strand < run.strands.size() && run.phase_set >= 0; ++strand) {
            const SpelledWalk& walk = run.strands[strand].walk;
            vector<string> steps;
            for (size_t k = 0; k + 1 < walk.starts.size(); ++k) {
                steps.push_back(run.strands[strand].sequence.substr(walk.starts[k], walk.starts[k + 1] - walk.starts[k]));
            }
            if (steps.size() >= 2) {
                across.strands[strand] = bases_between_bounds(steps, graph.get_sequence(walk.steps.front()),
                                                              graph.get_sequence(walk.steps.back()));
            }
        }
        return across;
    }
    const handle_t start = sites.get_site_start(site.net);
    const handle_t end = sites.get_site_end(site.net);
    across.start = gbwt::Node::encode(graph.get_id(start), graph.get_is_reverse(start));
    across.end = gbwt::Node::encode(graph.get_id(end), graph.get_is_reverse(end));
    for (int strand = 0; strand < 2; ++strand) {
        Traversal walk;
        StepSequences steps;
        if (splicer.strand_traversal(site, strand) && splicer.strand_walk(site, strand, walk, steps)
            && walk.size() >= 2) {
            vector<string> bases;
            for (size_t k = 0; k < walk.size(); ++k) {
                bases.push_back(steps.empty() ? graph.get_sequence(walk[k]) : steps[k]);
            }
            across.strands[strand] = bases_between_bounds(bases, graph.get_sequence(walk.front()),
                                                          graph.get_sequence(walk.back()));
        }
    }
    return across;
}

void MultiPassCaller::check_nested_records(NestedRecordCheck& regions) const {
    output.for_each_line([&](const string& text) {
        if (optional<WrittenLine> line = parse_written_line(text)) {
            regions.lines.push_back(std::move(*line));
        }
    });
    size_t unphased = 0;
    const vector<string> failures = regions.check(unphased);
    cerr << "[vg call] nested check: " << regions.lines.size() << " lines, " << failures.size() << " FAILED; "
         << unphased << " regions with no phase not checked" << endl;
    for (const string& failure : failures) {
        cerr << "[vg call] nested check FAILED: " << failure << endl;
    }
}

/// Count the bytes of a map of genotype likelihoods, with an estimate of 48 bytes per map node.
static size_t gl_bytes(const map<vector<int>, double>& gl) {
    size_t n = 0;
    for (const auto& kv : gl) {
        n += 48 + kv.first.capacity() * sizeof(int) + sizeof(double);
    }
    return n;
}

/// Add the memory that the read-likelihood score of a staged site keeps to the totals.
static void measure_score(const SiteScore& rl, size_t& bytes, size_t& gls) {
    for (const auto& kv : rl.genotype_lls) {
        ++gls;
        bytes += 48 + kv.first.capacity() * sizeof(int) + sizeof(double);
    }
    if (rl.anchor_evidence != nullptr) {
        bytes += rl.anchor_evidence->bytes();
    }
    if (rl.phase_evidence != nullptr) {
        bytes += rl.phase_evidence->bytes();
    }
    if (rl.uncorrected_lls != nullptr) {
        bytes += gl_bytes(*rl.uncorrected_lls);
    }
    bytes += rl.scored_traversals.capacity() * sizeof(Traversal)
             + rl.allele_support.capacity() * sizeof(double);
    if (rl.alt_ploidy_info != nullptr) {
        const auto& alt = *rl.alt_ploidy_info;
        bytes += alt.scored_traversals.capacity() * sizeof(Traversal)
                 + alt.allele_support.capacity() * sizeof(double);
        if (alt.uncorrected_lls != nullptr) {
            bytes += gl_bytes(*alt.uncorrected_lls);
        }
        for (const auto& kv : alt.genotype_lls) {
            ++gls;
            bytes += 48 + kv.first.capacity() * sizeof(int) + sizeof(double);
        }
    }
}

/// Add the memory that a staged site keeps to the totals.
static void measure_staged(const StagedSite& rec, size_t& bytes, size_t& visits, size_t& gls) {
    bytes += sizeof(StagedSite) + rec.reference.path_name.capacity()
             + rec.genotype.capacity() * sizeof(int)
             + (rec.panel_cache ? rec.panel_cache->capacity() * sizeof(int) : 0);
    bytes += rec.alleles.walks.capacity() * sizeof(Traversal);
    for (const Traversal& t : rec.alleles.walks) {
        visits += t.size();
        bytes += t.capacity() * sizeof(handle_t);
    }
    bytes += rec.children.chains.capacity() * sizeof(ChildChain)
             + rec.children.entries.capacity() * sizeof(rec.children.entries[0]);
    if (rec.score != nullptr) {
        measure_score(*rec.score, bytes, gls);
    }
}

void MultiPassCaller::report_linkage_pass(const GenotypeLinker::PassCounts& counts) {
    const vector<StagedSite>& pending = staged_sites.nested();
    // Walk the objects in parallel. The totals are sums, so they do not depend on how the walk is
    // split.
    size_t retained_bytes = 0;
    size_t retained_visits = 0;
    size_t retained_gls = 0;
#pragma omp parallel reduction(+ : retained_bytes, retained_visits, retained_gls)
    {
        for (size_t q = 0; q < staged_sites.queue_count(); ++q) {
            const vector<StagedSite>& queue = staged_sites.queue(q);
#pragma omp for schedule(dynamic, 4096) nowait
            for (size_t r = 0; r < queue.size(); ++r) {
                measure_staged(queue[r], retained_bytes, retained_visits, retained_gls);
            }
        }
#pragma omp for schedule(dynamic, 4096) nowait
        for (size_t r = 0; r < pending.size(); ++r) {
            measure_staged(pending[r], retained_bytes, retained_visits, retained_gls);
        }
    }
    // Add the read-phasing evidence.
    for (const PhaseSite& ps : read_strands.sites()) {
        retained_bytes += sizeof(PhaseSite) + ps.read_key.capacity() * sizeof(uint64_t)
                          + ps.q0.capacity() * sizeof(float) + ps.c.capacity() * sizeof(float);
    }
    retained_bytes += read_strands.flips().size() * (sizeof(size_t) + 16);
    // The sites the linkage pass will not revise are the top-level ones, and the children that
    // RecurseOnFail reaches without a ploidy override.
    cerr << "[vg call] retained for rendering: " << staged_sites.queued_count()
         << " snarls the linkage pass will not revise, plus " << pending.size()
         << " nested chains; " << (retained_bytes / (1024.0 * 1024.0)) << " MB over "
         << retained_visits << " traversal visits and " << retained_gls
         << " genotype likelihoods" << endl;
    cerr << "[vg call] linkage pass exits: " << counts.no_crossing
         << " dropped because no parent candidate crosses them, " << counts.no_chosen
         << " whose parent's chosen pair could not be read, " << counts.unrenderable
         << " unrenderable so left unrevised, " << counts.ploidy_unscored
         << " stranded at a ploidy the direct pass never scored" << endl;
    cerr << "[vg call] single direct pass: " << pending.size() << " nested chains retained over "
         << (counts.levels + 1) << " levels; " << counts.revised << " revised, "
         << counts.gained << " reachable only under the chosen parent, " << counts.retracted
         << " retracted";
    if (counts.unspecifiable > 0) {
        cerr << ", " << counts.unspecifiable << " dropped from the layer because the site's "
             << "compact allele space could not be built";
    }
    cerr << endl;
}

void MultiPassCaller::run_linkage_pass() {
    const auto started = std::chrono::steady_clock::now();
    const GenotypeLinker::PassCounts counts = linker.link(staged_sites, phase_table, emit_phasing);
    if (stage_times_enabled()) {
        const double linkage =
            std::chrono::duration<double>(std::chrono::steady_clock::now() - started).count();
        cerr << "[vg call] stage times: linkage " << linkage << " s wall, panel lookup "
             << panel_lookup_seconds() << " s summed over threads" << endl;
    }
    if (const string audit = link_topk_audit_summary(); !audit.empty()) {
        cerr << audit << endl;
    }
    if (show_progress) {
        report_linkage_pass(counts);
    }
}

void MultiPassCaller::set_linkage(LinkageCollector* collector, const gbwt::GBWT* gbwt,
                                  const vector<size_t>* sequence_to_haplotype) {
    this->panel_lookup = PanelLookup(&graph, gbwt, sequence_to_haplotype,
                                     collector != nullptr ? collector->panel_size() : 0);
    linker.configure(collector, &panel_lookup);
}

size_t MultiPassCaller::phase_set_id(const string& contig, size_t phase_set) {
    return phase_set_ids.emplace(make_pair(contig, phase_set), phase_set_ids.size()).first->second;
}

void MultiPassCaller::finalise_linkage_outputs() {
    // Built after every record has been rendered, since the mosaic needs to know which sites have
    // a line, which is not known while genotypes are being resolved.
    if (!linker.enabled()) {
        return;
    }
    // Read from the collector, since each PhaseCall's `emitted` was copied before any line was
    // written.
    const std::unordered_set<size_t> emitted_records = linker.collector()->emitted_records();
    size_t unexplained = 0;
    size_t order_arbitrary = 0;
    // Count the phased sites, separating those that became records from those that did not.
    size_t phased_unwritten = 0;
    for (const LinkageCollector::PhaseCall& pc : phase_table.calls()) {
        if (emitted_records.count(pc.record_key) == 0) {
            // Phased, since its children take their strand from it, but not a record, so it is kept
            // out of the mosaic and the record counts.
            ++phased_unwritten;
            continue;
        }
        // Count only the strands a site has. A haploid site has one strand and an empty slot, and
        // the empty slot can be either: a haploid contig fills the first slot, while a nested site
        // on its parent's second strand fills the second.
        const bool first_unexplained = pc.hap_first == LinkageModel::NO_HAPLOTYPE;
        const bool second_unexplained = pc.hap_second == LinkageModel::NO_HAPLOTYPE;
        if (pc.ploidy == 1 ? (first_unexplained && second_unexplained)
                           : (first_unexplained || second_unexplained)) {
            ++unexplained;
        }
        if (pc.order_arbitrary) {
            ++order_arbitrary;
        }
    }
    linker.report();
    if (emit_phasing) {
        // At sites where a strand names no panel haplotype, the phase across them rests on the
        // transitions alone.
        cerr << "[vg call] phasing: " << (phase_table.calls().size() - phased_unwritten)
             << " sites phased, " << unexplained
             << " with a strand the panel does not explain" << endl;
        if (phased_unwritten > 0) {
            // Sites that wrote no VCF line but are phased. A parent whose alleles differ only inside
            // its children is written as the reference and has no line, and its children still need
            // to know which of its strands carries the chain.
            cerr << "[vg call] phasing: " << phased_unwritten
                 << " collapsed sites phased with no line of their own, so their children can"
                 << " inherit a strand" << endl;
        }
        if (order_arbitrary > 0) {
            // Heterozygous sites where no panel haplotype on either strand carries either called
            // allele. The record is still phased and in the phase set, but its order came from
            // sorting the pair, so it is arbitrary.
            cerr << "[vg call] phasing: " << order_arbitrary
                 << " heterozygous sites carry an allele order the panel does not determine"
                 << endl;
        }
    }
    if (mosaic_writer.is_enabled()) {
        // Records only: the mosaic's segments are runs over sites of the call set, and it accounts
        // for exactly the written records.
        vector<LinkageCollector::PhaseCall> written;
        written.reserve(phase_table.calls().size());
        for (const LinkageCollector::PhaseCall& pc : phase_table.calls()) {
            if (emitted_records.count(pc.record_key) != 0) {
                written.push_back(pc);
            }
        }
        // An exact mosaic also covers the genotyped sites with no record, since a strand's
        // haplotype can take another allele than the called one there too.
        mosaic_writer.unphased_records() = std::move(unphased_records);
        mosaic_writer.write(written, panel_lookup, sample_name, &phase_table.calls(), &graph);
        if (graph_out.enabled()) {
            write_graph_out();
        }
    }
}

void MultiPassCaller::write_graph_out() {
    // The mosaic runs from the first top-level site to the last; the strands are the reference
    // beyond them.
    vector<CalledPath>& paths = mosaic_writer.called_paths();
    const size_t not_extended = run_to_reference_ends(graph, ref_paths, paths);
    OutputGraph out(graph, paths, graph_out.split);
    cerr << "[vg call] graph-out: " << paths.size() << " called paths, " << out.new_nodes()
         << " new nodes, " << out.split_nodes() << " nodes split" << endl;
    if (not_extended > 0) {
        // A strand's first or last path ends on a node the reference path does not visit once,
        // forward, or its contig has no single reference path, so it stops short of the end.
        cerr << "[vg call] graph-out: " << not_extended
             << " called path ends not run to the end of the reference path" << endl;
    }
    const bool check = graph_out.check;
    size_t compared = 0;
    const vector<string> failures =
        check ? check_graph_out(out, paths, graph, strands_across, compared) : vector<string>();
    strands_across.clear();
    for (const string& failure : failures) {
        cerr << "[vg call] graph-out check FAILED: " << failure << endl;
    }
    GafCounts counts;
    if (!graph_out.graph_path.empty()) {
        write_maybe_compressed(graph_out.graph_path, graph_out.compress, [&](ostream& file) {
            out.write_gfa(file, *panel_lookup.gbwt(), paths, sample_name + ".vgcall");
        });
        if (graph_out.split) {
            ofstream table(graph_out.graph_path + ".translation");
            out.write_translation(table);
        }
    }
    if (!graph_out.gaf_path.empty()) {
        // A read's PS is the VCF's, which names its phase set within the contig.
        vector<size_t> phase_set_of(phase_set_ids.size());
        for (const auto& [contig_and_ps, id] : phase_set_ids) {
            phase_set_of[id] = contig_and_ps.second;
        }
        counts = write_gaf(
            graph_out.reads_gaf, graph_out.gaf_path, out, paths, rebuilt_reads,
            [&](string_view name) -> optional<pair<int, size_t>> {
                optional<pair<int, size_t>> found = read_strands.read_strand_of(name);
                if (found && found->second < phase_set_of.size()) {
                    found->second = phase_set_of[found->second];
                    return found;
                }
                return std::nullopt;
            },
            graph_out.split, graph_out.check);
        cerr << "[vg call] gaf-out: " << counts.records << " records, " << counts.tagged
             << " with a strand; " << counts.moved_reads << " reads moved to a rebuilt allele as "
             << counts.moved_records << " records, " << counts.not_moved << " left as they were"
             << endl;
    }
    if (check) {
        cerr << "[vg call] graph-out check: " << paths.size() << " paths, " << compared
             << " site strands compared, " << counts.moved_records << " moved records checked; "
             << failures.size() + counts.check_failed << " FAILED" << endl;
    }
    rebuilt_reads.clear();
}

bool MultiPassCaller::is_symbolically_reference(const StagedSite& site, int trav_idx,
                                                int ref_trav_idx) const {
    // Only with nested calling.
    if (!nested_calling || ref_trav_idx < 0 || trav_idx < 0 ||
        ref_trav_idx >= (int)site.alleles.walks.size()
        || trav_idx >= (int)site.alleles.walks.size()) {
        return false;
    }
    // An allele that changes the sequences of its walk spells something the walk does not, so
    // sharing the reference's route does not make it the reference.
    if (!site.alleles.spelled_by_walk(trav_idx) || !site.alleles.spelled_by_walk(ref_trav_idx)) {
        return false;
    }
    return symbolically_equal(graph, site.alleles.walks[trav_idx], site.alleles.walks[ref_trav_idx],
                              site.children);
}

void MultiPassCaller::configure(const Settings& settings) {
    if (configured) {
        throw std::logic_error("MultiPassCaller::configure called twice");
    }
    configured = true;
    set_max_snarl_edges(settings.max_snarl_edges);
    if (settings.ploidy_regions.has_value()) {
        set_ploidy_regions(*settings.ploidy_regions);
    }
    set_linkage_min_confidence(settings.linkage_min_confidence);
    if (settings.flatten_records) {
        set_flatten_records(true);
    }
    if (settings.read_consensus.enabled) {
        set_read_consensus(settings.read_consensus);
    }
    if (settings.assembly.enabled) {
        set_assembly(settings.assembly);
    }
    if (settings.nested_calling) {
        set_nested_calling(true);
    }
    set_off_reference_nesting(settings.off_reference_nesting);
    if (flatten_records && off_reference_nesting) {
        index_route_fragments();
    }
    if (settings.linkage != nullptr) {
        set_linkage(settings.linkage, settings.gbwt, settings.sequence_to_haplotype);
        set_emit_phasing(settings.emit_phasing);
        set_mosaic_out(settings.mosaic);
        graph_out = settings.graph_out;
        graph_out.check = settings.check_output;
    }
    if (!settings.anchors_path.empty()) {
        set_anchors_out(settings.anchors_path, settings.anchor_params, settings.anchors_graph_name,
                        settings.anchors_reads_source, settings.anchors_mismap_min,
                        settings.fill_scores);
    }
    check_output = settings.check_output;
    set_read_phasing(settings.read_phasing, settings.read_phasing_params);
    if (settings.off_panel_reads != nullptr) {
        set_off_panel(settings.off_panel_reads, settings.off_panel_bar);
    }
    set_read_source(settings.read_source);
    set_regenotype(settings.regenotype, settings.regenotype_params, settings.regenotype_passes);
    set_group_candidates(settings.group_candidates);
    set_show_progress(settings.show_progress);
    set_snarl_batching(settings.snarl_batch_window);
    if (settings.reference_only.has_value()) {
        set_reference_only(*settings.reference_only);
    }
    set_marks_out(settings.marks_path);
}

void MultiPassCaller::set_reference_only(const vector<ReferenceOnlyStretch>& stretches) {
    no_panel.emplace(stretches, graph, ref_paths);
    const NoPanelMarks* marks = &*no_panel;
    output.set_record_edit([marks](vcflib::Variant& record) { marks->mark(record); });
}

void MultiPassCaller::write_no_panel_blocks() {
    if (!no_panel.has_value()) {
        return;
    }
    for (const NoPanelMarks::Block& block : no_panel->blocks()) {
        const string name = graph.get_path_name(block.path);
        const int fallback = ref_paths.ploidy_of(name);
        // Split the stretch into one block record per run of constant ploidy, each with the
        // genotype of its run. The runs are taken in 0-based positions along the contig, as the
        // ploidy BED has them; block.first - 1 is the stretch's first base.
        const size_t stretch_begin = (size_t)(block.first - 1);
        const size_t stretch_end = (size_t)block.last;
        size_t begin = stretch_begin;
        while (begin < stretch_end) {
            const int ploidy = ploidy_regions.region_ploidy(name, begin, fallback);
            size_t end = std::min(ploidy_regions.next_boundary(name, begin), stretch_end);
            while (end < stretch_end && ploidy_regions.region_ploidy(name, end, fallback) == ploidy) {
                end = std::min(ploidy_regions.next_boundary(name, end), stretch_end);
            }
            // A run of ploidy 0 is a run of which the sample has no copy, so it has no genotype
            // to be missing.
            if (ploidy != 0) {
                const size_t along = block.along + (begin - stretch_begin);
                const step_handle_t step = graph.get_step_at_position(block.path, along);
                const handle_t handle = graph.get_handle_of_step(step);
                const size_t into = along - graph.get_position_of_step(step);
                const char ref = graph.get_base(handle, into);
                const string line = block.contig + "\t" + std::to_string(begin + 1) + "\t.\t"
                                    + string(1, ref) + "\t<*>\t.\t" + NO_PANEL_FILTER + "\tEND="
                                    + std::to_string(end) + "\tGT\t" + no_call_gt_text(ploidy);
                output.add_line(block.contig, begin + 1, ".", line);
            }
            begin = end;
        }
    }
}

void MultiPassCaller::collect_assembly_marks() {
    marks.clear();
    fill_marks_of.clear();
    flat_fill.clear();
    if (!assembly.enabled()) {
        return;
    }
    staged_sites.for_each([&](const StagedSite& site) {
        if (!site.has_assembled_alleles() || site.reference.no_reference || sites.is_edit(site.net)) {
            return;
        }
        const optional<ReferenceSpan> span =
            reference_span(graph, sites.get_site_start(site.net), sites.get_site_end(site.net),
                           site.reference.path_name, site.reference.offset);
        if (!span) {
            return;
        }
        // The strands are those the render writes, from the phase it writes them in.
        bool carried = false;
        for (int strand = 0; strand < 2; ++strand) {
            const optional<int> trav = splicer.strand_traversal(site, strand);
            if (!trav || !site.is_assembled_allele(*trav)) {
                continue;
            }
            carried = true;
            const AlleleFill* fill = site.fill_of(*trav);
            if (fill == nullptr || fill->stretches.empty()) {
                continue;
            }
            fill_marks_of[site.record_key].push_back(marks.size());
            marks.push_back(RegionMark{.path = span->contig, .start = span->start, .end = span->end,
                                       .kind = MarkKind::fill, .strand = strand, .fill = *fill});
        }
        if (!carried) {
            // The words of the proposer's report: filed again, but not called with an assembled
            // allele.
            marks.push_back(RegionMark{.path = span->contig, .start = span->start,
                                       .end = span->end, .kind = MarkKind::assembly_dropped,
                                       .reason = "not_called"});
        }
    });
    // Each fill mark of a site in a run of flat records, placed on the run's strand: where the
    // strand's walk across the site lies in the strand's walk along the run.
    staged_sites.for_each([&](const StagedSite& site) {
        const auto found = fill_marks_of.find(site.record_key);
        if (found == fill_marks_of.end() || !site.flat) {
            return;
        }
        const FlatRun& run = *site.flat->run;
        StrandFill& on_run =
            flat_fill.try_emplace(&run, run.strands.size(), Stretches()).first->second;
        for (const size_t index : found->second) {
            const RegionMark& mark = marks[index];
            const auto strand = (size_t)mark.strand;
            if (strand >= on_run.size() || !on_run[strand]) {
                continue;
            }
            Traversal walk;
            StepSequences steps;
            optional<size_t> at;
            if (splicer.strand_walk(site, mark.strand, walk, steps)) {
                string interior;
                for (size_t k = 1; k + 1 < walk.size(); ++k) {
                    interior += steps.empty() ? graph.get_sequence(walk[k]) : steps[k];
                }
                if (interior.size() == mark.fill.length) {
                    at = interior_offset(run.strands[strand].walk, run.strands[strand].sequence,
                                         walk, interior);
                }
            }
            if (!at) {
                on_run[strand].reset();
                continue;
            }
            for (const auto& [from, to] : mark.fill.stretches) {
                on_run[strand]->emplace_back(*at + from, *at + to);
            }
            std::ranges::sort(*on_run[strand]);
        }
    });
}

void MultiPassCaller::add_fill_field(const StagedSite& site, SiteRecord& record) const {
    vcflib::Variant& variant = record.variant;
    if (!assembly.enabled() || !variant.infoFlags.contains("AS")) {
        return;
    }
    vector<string> values(variant.alt.size(), record.alleles_merged ? "." : "0");
    const auto found = fill_marks_of.find(site.record_key);
    if (record.alleles_merged || found == fill_marks_of.end()) {
        variant.info[FILL_BASES_INFO] = values;
        return;
    }
    // The bases the alleles lost from their start when they were trimmed.
    const int64_t trimmed = variant.position - record.unflattened_position;
    for (const size_t index : found->second) {
        const RegionMark& mark = marks[index];
        const optional<int> trav = splicer.strand_traversal(site, mark.strand);
        const auto allele = trav ? record.trav_to_allele.find(*trav) : record.trav_to_allele.end();
        if (allele == record.trav_to_allele.end() || allele->second <= 0
            || allele->second > (int)variant.alt.size()) {
            continue;
        }
        string& value = values[allele->second - 1];
        if (value == ".") {
            continue;
        }
        Traversal walk;
        StepSequences steps;
        const optional<size_t> bases =
            splicer.strand_walk(site, mark.strand, walk, steps)
                ? walk_fill_bases(graph, walk, steps, mark.fill, trimmed,
                                  variant.alt[allele->second - 1])
                : std::nullopt;
        value = bases ? std::to_string(std::max<size_t>(std::stoull(value), *bases)) : ".";
    }
    variant.info[FILL_BASES_INFO] = values;
}

void MultiPassCaller::write_marks() const {
    if (marks_path.empty()) {
        return;
    }
    vector<RegionMark> table = marks;
    if (no_panel.has_value()) {
        for (const NoPanelMarks::Block& block : no_panel->blocks()) {
            table.push_back(RegionMark{.path = block.contig, .start = block.first - 1,
                                       .end = block.last, .kind = MarkKind::nopanel});
        }
    }
    if (assembly.enabled()) {
        const vector<RegionMark>& unused = assembly.counts().unused;
        table.insert(table.end(), unused.begin(), unused.end());
    }
    ofstream out(marks_path);
    if (!out) {
        throw std::runtime_error("cannot write the marks to " + marks_path);
    }
    vg::multipass::write_marks(out, table);
}

void MultiPassCaller::set_nested_calling(bool on) {
    nested_calling = on;
}

int64_t MultiPassCaller::phase_record_genotype(size_t record_key,
                                               const vector<int>& site_genotype,
                                               const map<int, int>& trav_to_allele,
                                               string& gt) const {
    if (!emit_phasing || !phase_table.has_rendered()) {
        return -1;
    }
    const LinkageCollector::PhaseCall* found = phase_table.rendered(record_key);
    if (found == nullptr) {
        return -1;
    }
    const LinkageCollector::PhaseCall& phase = *found;
    // The output graph's paths break where a record has no phase.
    auto unphased = [&]() {
        if (graph_out.enabled()) {
            std::lock_guard<std::mutex> lock(unphased_mutex);
            unphased_records.insert(record_key);
        }
        return -1;
    };
    if (!orders_strands(phase)) {
        return unphased();
    }
    if (!phased_gt(phase, site_genotype, trav_to_allele, gt)) {
        ++phase_declined;
        return unphased();
    }
    return (int64_t)phase.phase_set;
}

}
