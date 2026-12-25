#include <algorithm>
#include <memory>
#include <numeric>
#include <unordered_map>
#include <unordered_set>

#include <omp.h>

#include "allele_likelihood.hpp"
#include "parallel_sort.hpp"
#include "proposal_step.hpp"
#include "site_values.hpp"

namespace vg::multipass {

using namespace std;

optional<string> bases_between(const string& sequence, size_t before, size_t after) {
    if (sequence.size() < before + after) {
        return std::nullopt;
    }
    return sequence.substr(before, sequence.size() - before - after);
}

/// Return the bases `walk` has between its first node and its last, or nothing if it has fewer
/// bases than those two nodes.
static optional<string> walk_interior(const HandleGraph& graph, const Traversal& walk) {
    string spelled;
    for (const handle_t& node : walk) {
        spelled += graph.get_sequence(node);
    }
    return bases_between(spelled, graph.get_length(walk.front()), graph.get_length(walk.back()));
}

/// Return the walk across `run` that takes the walk `pick` names at each member, of `sites`, or
/// nothing if it names none at one of them.
optional<Traversal> join_walks(const vector<StagedSite*>& sites, const SiteRun& run,
                               const function<optional<int>(const StagedSite&)>& pick) {
    optional<Traversal> walk(std::in_place);
    for (size_t m = 0; m < run.members.size(); ++m) {
        const StagedSite& member = *sites[run.members[m]];
        const optional<int> allele = pick(member);
        if (!allele || *allele < 0 || (size_t)*allele >= member.alleles.walks.size()) {
            walk.reset();
            return walk;
        }
        const Traversal& part = member.alleles.walks[*allele];
        if (m > 0) {
            walk->insert(walk->end(), run.junctions[m - 1].begin() + 1, run.junctions[m - 1].end());
        }
        walk->insert(walk->end(), part.begin() + (m > 0 ? 1 : 0), part.end());
    }
    return walk;
}

/// Give `allele` the walk `walk` where that spells its bases between its first and last node,
/// and `walk` with changes to its steps where it does not. Leave it with no walk where there is
/// no `walk`, or the bases cannot be aligned to it with `aligner`.
void place_on_walk(const HandleGraph& graph, const optional<Traversal>& walk,
                   const StringAlignerParams& aligner, AlleleProposal& allele) {
    if (!walk) {
        return;
    }
    if (walk_interior(graph, *walk) == allele.allele) {
        allele.walk = walk;
        return;
    }
    CandidateAlleles placed;
    if (add_walk_allele(graph, placed, *walk, allele.allele, aligner)) {
        allele.walk = std::move(placed.walks.back());
        allele.edits = std::move(placed.edits.back());
    }
}

bool same_phase(const PhaseTable& phases, const StagedSite& a, const StagedSite& b) {
    const LinkageCollector::PhaseCall* first = phases.rendered(a.record_key);
    const LinkageCollector::PhaseCall* second = phases.rendered(b.record_key);
    return first->contig == second->contig && first->phase_set == second->phase_set
           && first->ploidy == second->ploidy && first->nested_strand == second->nested_strand;
}

bool placed_alike(const vector<StagedSite*>& sites, const SiteRun& run) {
    const StagedSite& first = *sites[run.members.front()];
    return std::ranges::all_of(run.members, [&](size_t i) {
        const StagedSite& member = *sites[i];
        return member.reference.path_name == first.reference.path_name
               && member.reference.offset == first.reference.offset
               && member.reference.no_reference == first.reference.no_reference
               && member.placement.level == first.placement.level
               && member.placement.parent_record_key == first.placement.parent_record_key
               && member.ploidy == first.ploidy
               && (member.alleles.ref_allele >= 0 || member.reference.no_reference);
    });
}

bool edits_between(const HandleGraph& graph, const PhaseTable& phases,
                   const unordered_map<nid_t, vector<const StagedSite*>>& edits_on,
                   const SiteRun& run, vector<size_t>& found, size_t* unphased) {
    bool changed = false;
    for (const vector<handle_t>& junction : run.junctions) {
        for (const handle_t& node : junction) {
            const auto on_node = edits_on.find(graph.get_id(node));
            if (on_node == edits_on.end()) {
                continue;
            }
            for (const StagedSite* edit : on_node->second) {
                vector<int> carried = edit->genotype;
                if (const LinkageCollector::PhaseCall* phase = phases.rendered(edit->record_key)) {
                    carried = {phase->trav_first};
                    if (phase->ploidy != 1) {
                        carried.push_back(phase->trav_second);
                    }
                }
                const bool called = std::ranges::any_of(carried, [&](int allele) {
                    return allele != edit->alleles.ref_allele;
                });
                changed = changed || called;
                if (std::ranges::find(found, edit->record_key) == found.end()) {
                    found.push_back(edit->record_key);
                    if (unphased != nullptr && called
                        && phases.rendered(edit->record_key) == nullptr) {
                        ++*unphased;
                    }
                }
            }
        }
    }
    return changed;
}

void ProposalStep::build_site(const Parts& parts, const AlleleSplicer& splicer,
                              const vector<StagedSite*>& sites,
                              const StringAlignerParams& aligner, SiteProposals& proposed,
                              bool pin) {
    const HandleGraph& graph = *parts.graph;
    const SiteRun& run = proposed.run;
    const StagedSite& first = *sites[run.members.front()];
    const StagedSite& last = *sites[run.members.back()];
    // The first allele is the reference where every member has one, and each member's first
    // walk otherwise.
    CandidateAlleles across;
    vector<string> interiors;
    bool all_reference = true;
    const optional<Traversal> base = join_walks(sites, run, [&](const StagedSite& member) {
        all_reference = all_reference && member.alleles.ref_allele >= 0;
        return optional<int>(std::max(member.alleles.ref_allele, 0));
    });
    const optional<string> base_bases = base ? walk_interior(graph, *base) : std::nullopt;
    if (!base_bases) {
        return;
    }
    across.walks.push_back(*base);
    across.ref_allele = all_reference ? 0 : -1;
    interiors.push_back(*base_bases);
    // The allele index of each of `interiors`, or -1 where it could not be added.
    vector<int> allele_of{0};
    // The bases each strand is called as, and then those of its proposal.
    optional<string> strand_bases[2];
    // Add `allele` unless an allele spells its bases: as its walk with its changes, and as a
    // sequence allele where it has no walk. Count how each proposal is entered.
    // The fill of each proposal entered, in the order of their alleles.
    vector<AlleleFill> fills;
    auto enter = [&](const AlleleProposal& allele, bool proposal) {
        if (allele.strand >= 0 && allele.strand < 2) {
            strand_bases[allele.strand] = allele.allele;
        }
        if (std::ranges::find(interiors, allele.allele) != interiors.end()) {
            return;
        }
        if (proposal) {
            fills.push_back(allele.fill);
        }
        allele_of.push_back((int)across.walks.size());
        if (allele.walk) {
            const size_t index = across.walks.size();
            across.walks.push_back(*allele.walk);
            if (!allele.edits.empty()) {
                across.edits.resize(index + 1);
                across.edits[index] = allele.edits;
            }
            if (allele.realigned) {
                across.realigned.resize(index + 1);
                across.realigned[index] = allele.realigned;
            }
        } else if (!add_sequence_allele(graph, across, allele.allele)) {
            allele_of.back() = -1;
        }
        if (proposal) {
            ++(allele.walk ? proposed.threaded : proposed.unspelled);
        }
        interiors.push_back(allele.allele);
    };
    // What each strand is called as, on the walk it takes across the run at the members' level:
    // the sites nested in the members can make what the strand is called as differ from what
    // that walk spells.
    const bool assembled = !proposed.proposals.empty() && proposed.proposals.front().assembled;
    for (const AlleleProposal& called : proposed.called) {
        enter(called, false);
    }
    if (assembled && proposed.called.empty()) {
        // An assembled site of its own is a top-level site, and each strand is called as the
        // walk it takes across it, with the bases of its steps.
        for (int strand = 0; strand < 2; ++strand) {
            AlleleProposal called{.record_key = first.record_key, .strand = strand};
            StepSequences steps;
            called.walk.emplace();
            if (!splicer.strand_walk(first, strand, *called.walk, steps)
                || called.walk->size() < 2) {
                continue;
            }
            string spelled;
            for (size_t i = 0; i < called.walk->size(); ++i) {
                const string node = graph.get_sequence((*called.walk)[i]);
                const string& step = steps.empty() ? node : steps[i];
                if (step != node) {
                    called.edits.push_back(AlleleEdit{.step = i, .at = 0,
                                                      .removed = node.size(), .added = step});
                }
                spelled += step;
            }
            const size_t before = steps.empty() ? graph.get_length(called.walk->front())
                                                : steps.front().size();
            const size_t after = steps.empty() ? graph.get_length(called.walk->back())
                                               : steps.back().size();
            if (const optional<string> interior = bases_between(spelled, before, after)) {
                called.allele = *interior;
                enter(called, false);
            }
        }
    }
    string called_bases[2];
    bool crosses[2] = {true, true};
    if (!assembled) {
        spell_called(parts, splicer, sites, run, called_bases, crosses);
    }
    for (int strand = 0; strand < 2 && !assembled; ++strand) {
        if (crosses[strand]) {
            AlleleProposal called{.record_key = first.record_key, .strand = strand,
                                  .allele = called_bases[strand]};
            place_on_walk(graph, join_walks(sites, run, [&](const StagedSite& member) {
                              return splicer.strand_traversal(member, strand);
                          }), aligner, called);
            enter(called, false);
        }
    }
    // The alleles so far spell what was called at the member sites.
    const size_t first_proposal = across.walks.size();
    for (const AlleleProposal& proposal : proposed.proposals) {
        enter(proposal, true);
    }
    if (across.walks.size() == first_proposal) {
        // Each proposal is what a strand is called as, or the reference.
        return;
    }
    proposed.site = parts.tree_genotyper->merged_site(first, last, std::move(across),
                                                      first_proposal);
    if (proposed.site) {
        // The proposals of one site come from one proposer.
        (assembled ? proposed.site->first_assembled_allele
                   : proposed.site->first_consensus_allele) = first_proposal;
        if (assembled) {
            proposed.site->assembled_fill = std::move(fills);
        }
    }
    if (proposed.site && assembled && pin && proposed.site->score != nullptr) {
        // Each strand is called as the allele that spells its bases. Where a strand's cannot be
        // found, the site keeps the genotype its reads chose.
        vector<int> genotype;
        for (int strand = 0; strand < proposed.site->ploidy && strand < 2; ++strand) {
            const auto found = strand_bases[strand]
                                   ? std::ranges::find(interiors, *strand_bases[strand])
                                   : interiors.end();
            if (found == interiors.end() || allele_of[found - interiors.begin()] < 0) {
                return;
            }
            genotype.push_back(allele_of[found - interiors.begin()]);
        }
        if (genotype.size() != (size_t)proposed.site->ploidy) {
            return;
        }
        // The score keeps that genotype alone, at the likelihood the reads gave it, so that the
        // linkage model chooses it; its qualities are not written.
        SiteScore& score = *proposed.site->score;
        vector<int> sorted = genotype;
        std::ranges::sort(sorted);
        const auto had = score.genotype_lls.find(sorted);
        const double ll = had != score.genotype_lls.end() ? had->second : 0.0;
        score.genotype_lls = {{sorted, ll}};
        score.alt_ploidy_info.reset();
        score.alt_ploidy_best.clear();
        score.pinned = true;
        proposed.site->genotype = std::move(genotype);
    }
}

void ProposalStep::spell_called(const Parts& parts, const AlleleSplicer& splicer,
                                const vector<StagedSite*>& sites, const SiteRun& run,
                                string (&called)[2], bool (&crosses)[2]) {
    const HandleGraph& graph = *parts.graph;
    const size_t count = run.members.size();
    for (size_t m = 0; m < count; ++m) {
        const StagedSite& site = *sites[run.members[m]];
        const size_t before = graph.get_length(parts.sites->get_site_start(site.net));
        const size_t after = graph.get_length(parts.sites->get_site_end(site.net));
        string junction;
        if (m > 0) {
            for (const handle_t& node : run.junctions[m - 1]) {
                junction += graph.get_sequence(node);
            }
        }
        for (int strand = 0; strand < 2; ++strand) {
            optional<string> interior;
            if (const optional<string> spelled = splicer.strand_sequence(site, strand)) {
                interior = bases_between(*spelled, before, after);
            }
            if (!interior) {
                crosses[strand] = false;
            }
            if (crosses[strand]) {
                called[strand] += junction + *interior;
            }
        }
    }
}


/// The place of a staged site among those the proposers are given: whether it is nested, the
/// lower and the higher of the IDs of its two boundary nodes, and its record key.
using DispatchPlace = tuple<bool, nid_t, nid_t, size_t>;

/// Get the place of `site` among the sites the proposers are given.
static DispatchPlace dispatch_place(const ProposalParts& parts, const StagedSite& site) {
    const nid_t start = parts.graph->get_id(parts.sites->get_site_start(site.net));
    const nid_t end = parts.graph->get_id(parts.sites->get_site_end(site.net));
    return {site.placement.level != 0, std::min(start, end), std::max(start, end),
            site.record_key};
}

ProposalStep::Dispatched ProposalStep::dispatch(const Parts& parts, const AlleleSplicer& splicer,
                                                ReadConsensusStep& consensus,
                                                const AssemblyProposer& assembly) {
    // The snarls with a phase and a call.
    Dispatched dispatched;
    parts.staged_sites->for_each([&](StagedSite& site) {
        if (!site.dropped && site.score != nullptr && !site.genotype.empty()
            && !parts.sites->is_edit(site.net) && site.alleles.walks.size() > 0
            && parts.phase_table->rendered(site.record_key) != nullptr) {
            dispatched.phased.push_back(&site);
        }
    });
    // The staged sites list them in the order the threads of the direct pass filed them, which
    // is not the same from run to run. The proposers take the sites in the order they are given
    // them: an assembly unit is named by the first of its sites, and makes its sites in their
    // order. So put them in the order of their places, which no run changes.
    vector<pair<DispatchPlace, StagedSite*>> placed(dispatched.phased.size());
#pragma omp parallel for schedule(static)
    for (size_t i = 0; i < placed.size(); ++i) {
        placed[i] = {dispatch_place(parts, *dispatched.phased[i]), dispatched.phased[i]};
    }
    parallel_sort(placed.begin(), placed.end(),
                  [](const pair<DispatchPlace, StagedSite*>& a,
                     const pair<DispatchPlace, StagedSite*>& b) { return a.first < b.first; });
    for (size_t i = 0; i < placed.size(); ++i) {
        dispatched.phased[i] = placed[i].second;
    }
    for (size_t i = 0; i < dispatched.phased.size(); ++i) {
        dispatched.order[dispatched.phased[i]] = i;
    }
    if (!assembly.enabled()) {
        return dispatched;
    }
    for (StagedSite* site : dispatched.phased) {
        if (site->placement.level != 0) {
            continue;
        }
        dispatched.top_level.push_back(site);
        if (!consensus.spanned(parts, splicer, *site)) {
            dispatched.candidates.push_back(site);
        }
    }
    return dispatched;
}

/// Return the snarls of `phased` that read consensus is given: all but the members, of
/// `top_level`, of the runs of `assembled` that were made again with their assembled alleles,
/// and the sites under them.
static vector<StagedSite*> consensus_sites(const vector<StagedSite*>& phased,
                                           const vector<StagedSite*>& top_level,
                                           const vector<SiteProposals>& assembled,
                                           const AlleleSplicer& splicer) {
    unordered_set<size_t> taken;
    for (const SiteProposals& run : assembled) {
        if (!run.site) {
            continue;
        }
        for (const size_t member : run.run.members) {
            const StagedSite& site = *top_level[member];
            taken.insert(site.record_key);
            splicer.for_each_under(site.record_key, [&](const StagedSite& under) {
                taken.insert(under.record_key);
            });
        }
    }
    vector<StagedSite*> sites;
    for (StagedSite* site : phased) {
        if (!taken.contains(site->record_key)) {
            sites.push_back(site);
        }
    }
    return sites;
}

ProposalStep::Selection ProposalStep::select(const Parts& parts, const AlleleSplicer& splicer,
                                             ReadConsensusStep& consensus,
                                             AssemblyProposer& assembly,
                                             const vector<StagedSite*>* consensus_sites,
                                             const Dispatched* dispatched) {
    Selection selected;
    if (consensus_sites != nullptr) {
        selected.consensus = consensus.select(parts, splicer, *consensus_sites);
    }
    if (dispatched != nullptr) {
        selected.assembly = assembly.select(parts, splicer, dispatched->top_level,
                                            dispatched->candidates);
    }
    return selected;
}

size_t ProposalStep::run(ReadConsensusStep& consensus, AssemblyProposer& assembly,
                         const Parts& parts) {
    counted = CommitCounts();
    changed.clear();
    changed_assembled.clear();
    if ((!consensus.enabled() && !assembly.enabled()) || parts.linker == nullptr
        || !parts.linker->enabled()) {
        return 0;
    }
    // The strands are those of the phase as it is now. The splicer reads the render phases.
    parts.phase_table->freeze_for_render(true);
    AlleleSplicer splicer(*parts.graph, *parts.sites, *parts.phase_table);
    splicer.index_before_hand_off(*parts.staged_sites);

    const Dispatched dispatched = dispatch(parts, splicer, consensus, assembly);
    // Assembly first, so that the sites that keep no assembled allele go to read consensus.
    vector<SiteProposals> assembled;
    if (assembly.enabled()) {
        // Each assembled site is made and genotyped from its reads, fetched again, as its unit is
        // finished and before read consensus is given the rest, so that a site that is not made
        // goes to read consensus. A run is made as it is proposed, so that its sites are proposed
        // one by one where it is not.
        AlleleLikelihoodCalculator& calculator = parts.genotyper->calculator();
        const StringAlignerParams& aligner = consensus.get_options().consensus.aligner;
        // Once a site is genotyped, each read of its region is held whole for each allele it was
        // realigned to: they are let go, unless the GAF of the reads moved onto the rebuilt
        // alleles is written, which needs them.
        auto let_go = [&](SiteProposals& one) {
            if (keep_realigned) {
                return;
            }
            for (AlleleProposal& proposal : one.proposals) {
                proposal.realigned.reset();
            }
            if (one.site) {
                one.site->alleles.realigned.clear();
            }
        };
        auto build = [&](SiteProposals& one) {
            build_site(parts, splicer, dispatched.top_level, aligner, one, !assembly.realigns());
            let_go(one);
        };
        Selection selected = select(parts, splicer, consensus, assembly, nullptr, &dispatched);
        // The units are finished on several threads at once, each making its sites, so the
        // fetches count nothing for the whole of the proposer's work. The proposer fetches through
        // the calculator only to make its sites.
        calculator.set_counted_fetches(false);
        assembled = assembly.propose(parts, dispatched.candidates, std::move(selected.assembly),
                                     build);
        calculator.set_counted_fetches(true);
        std::erase_if(assembled, [](const SiteProposals& one) { return !one.site; });
    }
    const vector<StagedSite*> sites =
        assembly.enabled()
            ? consensus_sites(dispatched.phased, dispatched.top_level, assembled, splicer)
            : dispatched.phased;
    vector<SiteProposals> proposed;
    if (consensus.enabled()) {
        const StringAlignerParams& aligner = consensus.get_options().consensus.aligner;
        const Selection selected = select(parts, splicer, consensus, assembly, &sites, nullptr);
        proposed = consensus.propose(parts, splicer, sites, *selected.consensus,
                                     [&](SiteProposals& run) {
            build_site(parts, splicer, sites, aligner, run);
        });
    }
    // One commit takes both proposers' sites, in the order of the snarls dispatch visited, so
    // the members are renumbered as indices of both lists together.
    vector<StagedSite*> both = sites;
    for (const SiteProposals& one : assembled) {
        for (const size_t member : one.run.members) {
            both.push_back(dispatched.top_level[member]);
        }
    }
    std::ranges::sort(both, {}, [&](StagedSite* site) { return dispatched.order.at(site); });
    unordered_map<const StagedSite*, size_t> index_of;
    for (size_t i = 0; i < both.size(); ++i) {
        index_of[both[i]] = i;
    }
    auto renumber = [&](vector<SiteProposals>& runs, const vector<StagedSite*>& from) {
        for (SiteProposals& run : runs) {
            for (size_t& member : run.run.members) {
                member = index_of.at(from[member]);
            }
        }
    };
    renumber(proposed, sites);
    renumber(assembled, dispatched.top_level);
    proposed.insert(proposed.end(), std::make_move_iterator(assembled.begin()),
                    std::make_move_iterator(assembled.end()));
    const size_t filed = commit(parts, both, proposed);

    // The phase is frozen again before the render, once it is final.
    parts.phase_table->freeze_for_render(false);
    return filed;
}

void ProposalStep::count_called(const Parts& parts) {
    counted.sites_called = 0;
    counted.assembled_called = 0;
    if (changed.empty() && changed_assembled.empty()) {
        return;
    }
    const unordered_map<size_t, StagedSite*> by_key = parts.staged_sites->by_key();
    for (const bool assembled : {true, false}) {
        for (const size_t key : assembled ? changed_assembled : changed) {
            const auto found = by_key.find(key);
            if (found == by_key.end() || found->second->dropped) {
                continue;
            }
            const StagedSite& site = *found->second;
            const vector<int> genotype = parts.linker->chosen_genotype(site);
            (assembled ? counted.assembled_called : counted.sites_called) +=
                std::ranges::any_of(genotype, [&](int allele) {
                    return assembled ? site.is_assembled_allele(allele)
                                     : site.is_consensus_allele(allele);
                }) ? 1 : 0;
        }
    }
}

void ProposalStep::report_assembly(ostream& out, const AssemblyCounts& proposed) const {
    out << "[vg call] assembly: " << proposed.sites << " top-level sites consensus cannot take, "
        << proposed.selected << " selected, " << proposed.units << " units, "
        << proposed.assemblies << " assemblies run, " << proposed.contigs
        << " haplotype contigs, " << proposed.alleles
        << " site strands placed, " << proposed.kept << " kept, " << proposed.dropped
        << " dropped (no strand with a large indel, or the called bases), " << proposed.refused
        << " refused, " << proposed.realign_failed
        << " sites whose reads could not be aligned, " << counted.assembled_filed
        << " sites filed again, " << counted.assembled_called
        << " of them called with an assembled allele" << endl;
    if (proposed.several > 0) {
        auto apart = [&](SpanRefusal why) { return proposed.apart[(size_t)why]; };
        out << "[vg call] assembly: " << proposed.several << " units of several snarls, "
            << proposed.merged << " made one site across their run, holding "
            << proposed.run_sites << " top-level snarls, " << proposed.between
            << " of them unselected snarls between selected ones; left to their snarls: " << apart(SpanRefusal::chain)
            << " not one chain, " << apart(SpanRefusal::uncalled)
            << " an uncalled snarl between, " << apart(SpanRefusal::phase)
            << " phase set, ploidy or placement differ, " << apart(SpanRefusal::walk)
            << " a strand without a called walk across, " << apart(SpanRefusal::none_kept)
            << " no allele kept, " << apart(SpanRefusal::not_made) << " not made; "
            << proposed.unphased_edits
            << " edit sites with an unphased change called between snarls made one site, removed"
            << " with them and written only where an assembled allele carries the change" << endl;
    }
    // The scaffolder's counts and the bound moves, each only where it is not zero.
    auto items = [](const vector<pair<size_t, const char*>>& counts) {
        string listed;
        for (const auto& [count, what] : counts) {
            if (count > 0) {
                listed += (listed.empty() ? "" : ", ") + std::to_string(count) + " " + what;
            }
        }
        return listed;
    };
    const ScaffoldCounters& scaffolder = proposed.scaffolder;
    const string scaffolded = items({
        {scaffolder.bridges, "bridges"},
        {scaffolder.bound_moves, "bound moves"},
        {scaffolder.far_moves, "moves from the farthest point"},
        {scaffolder.refused_moves, "moves no candidate took"},
        {scaffolder.outvoted_bridges, "bridges outvoted"},
        {scaffolder.contained, "contained contigs"},
        {scaffolder.stray_landings, "stray landings"},
        {scaffolder.misplaced_flank_landings, "flank landings out of order"},
        {scaffolder.other_orientation_flank_landings, "flank landings in the other orientation"},
        {scaffolder.fold_backs, "fold-backs"},
        {scaffolder.skipped_bridges, "bridges the walk took no bases from, left out"},
        {scaffolder.skipped_bridge_bases, "site bases those bridges covered"},
        {scaffolder.flankless_contigs, "contigs landing in no flank, left out"},
        {scaffolder.flankless_bases, "bases of those contigs"},
        {scaffolder.end_flank_stops, "walks ended at a contig's own end flank cut"}});
    if (!scaffolded.empty()) {
        out << "[vg call] assembly: scaffolder: " << scaffolded << endl;
    }
    auto refused = [&](SpanRefusal why) { return proposed.growth_refused[(size_t)why]; };
    const string moved = items({
        {proposed.grown, "sites or runs made one site across the run grown to their moved bounds"},
        {proposed.grown_sites, "top-level snarls in those runs"},
        {refused(SpanRefusal::chain), "growths not one chain"},
        {refused(SpanRefusal::uncalled), "growths over an uncalled snarl"},
        {refused(SpanRefusal::phase), "growths whose phase set, ploidy or placement differ"},
        {refused(SpanRefusal::walk), "growths a strand does not cross"},
        {refused(SpanRefusal::spelled), "growths whose called bases are not the guide's"},
        {refused(SpanRefusal::claimed), "growths into a site already made"},
        {refused(SpanRefusal::none_kept), "growths keeping no allele"},
        {refused(SpanRefusal::not_made), "growths not made"},
        {proposed.candidates_stopped, "candidate lists stopped at another assembled site"}});
    if (!moved.empty()) {
        out << "[vg call] assembly: bound moves: " << moved
            << " (a growth not made is scaffolded again with its bounds where they were)" << endl;
    }
    for (const string& line : proposed.unit_lines) {
        out << "[vg call] assembly unit " << line << endl;
    }
    if (proposed.units_assembled > 0) {
        out << join_summary(proposed) << endl;
    }
}

void ProposalStep::report(ostream& out, const ReadConsensusCounts& proposed) const {
    out << "[vg call] read consensus: " << proposed.sites << " phased snarls, " << proposed.tested
        << " tested, " << proposed.candidate_strands << " candidate strands, "
        << counted.runs_treated << " runs treated, " << counted.runs_merged
        << " of them made one site, " << counted.sites_changed
        << " sites gained an allele or were made of a run, " << counted.sites_called
        << " of them called with a consensus allele; consensus alleles: " << counted.threaded
        << " as a walk with changes, " << counted.unspelled
        << " as bases where a strand has no walk across the site; left alone: " << proposed.over_cap
        << " snarls and " << proposed.runs_over_cap
        << " runs of several over a limit of the scorer" << endl;
}

size_t ProposalStep::commit(const Parts& parts, const vector<StagedSite*>& sites,
                            vector<SiteProposals>& proposed) {
    // Every treated run takes the place of its members, whatever is treated under it: the
    // sites nested in it are removed with its members. The runs are filed in the order of
    // their first members.
    vector<size_t> tasks(proposed.size());
    std::iota(tasks.begin(), tasks.end(), 0);
    std::ranges::sort(tasks, {}, [&](size_t r) { return proposed[r].run.members.front(); });

    // File each site again, one at a time, in the order of the sites.
    LinkageCollector* model = parts.linker->collector();
    size_t filed = 0;
    // The record keys of the sites that a run made one site takes the place of.
    unordered_set<size_t> absorbed;
    for (size_t t = 0; t < tasks.size(); ++t) {
        SiteProposals& treated = proposed[tasks[t]];
        const SiteRun& run = treated.run;
        // The runs of read consensus are counted; an assembled run is counted by its proposer.
        const bool assembled = !treated.proposals.empty() && treated.proposals.front().assembled;
        counted.runs_treated += run.members.size() > 1 && !assembled ? 1 : 0;
        StagedSite& site = *sites[run.members.front()];
        if (!treated.site) {
            continue;
        }
        ++filed;
        if (assembled) {
            ++counted.assembled_filed;
        } else {
            counted.threaded += treated.threaded;
            counted.unspelled += treated.unspelled;
        }
        // The one site takes the place of the run's first member. The other members, the sites
        // under any member and the edit sites between them are removed below. A run of one
        // keeps its member's key, so only the sites under it are named.
        if (run.members.size() > 1) {
            counted.runs_merged += assembled ? 0 : 1;
            for (const size_t i : run.members) {
                absorbed.insert(sites[i]->record_key);
            }
        } else if (const vector<size_t>* kids = parts.staged_sites->children_of(site.record_key)) {
            for (const size_t kid : *kids) {
                absorbed.insert(parts.staged_sites->nested()[kid].record_key);
            }
        }
        absorbed.insert(treated.edits_between.begin(), treated.edits_between.end());
        model->retract(site.record_key);
        site = std::move(*treated.site);
        (assembled ? changed_assembled : changed).push_back(site.record_key);
        parts.linker->file(site, site.placement.level > 0 ? site.ploidy == 1
                                                          : site.placement.one_copy);
    }

    // Remove what the merged sites take the place of, which can be a site that gained an allele
    // or was made of a run itself. This moves the staged sites, so nothing above is read after
    // it.
    if (!absorbed.empty()) {
        unordered_set<size_t> removed;
        parts.staged_sites->remove_with_nested(absorbed, [&](const StagedSite& gone) {
            model->retract(gone.record_key);
            removed.insert(gone.record_key);
        });
        std::erase_if(changed, [&](size_t key) { return removed.contains(key); });
        std::erase_if(changed_assembled, [&](size_t key) { return removed.contains(key); });
    }
    counted.sites_changed = changed.size();
    return filed;
}

}
