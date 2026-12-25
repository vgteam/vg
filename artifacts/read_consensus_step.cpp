#include <algorithm>
#include <cmath>
#include <limits>
#include <memory>
#include <tuple>

#include "proposal_step.hpp"
#include "read_consensus_step.hpp"
#include "site_values.hpp"

namespace vg::multipass {

using namespace std;

struct ReadConsensusStep::RunFinding {
    /// What the step found on one strand.
    struct Strand {
        /// The strand's spanning reads.
        size_t reads = 0;
        /// Whether the consensus of the strand's reads differs from what the strand is called
        /// as.
        bool candidate = false;
        /// The bases the consensus puts between the run's two outer bounds, where the run is
        /// treated for it: it is to become an allele of the snarl, or of the one site that a
        /// run of several becomes.
        optional<string> consensus;
    };
    Strand strands[2];
    /// The record keys of the edit sites inside the nodes between the members.
    vector<size_t> edits_between;
    /// Whether the run's reads were fetched and compared with the called sequences.
    bool fetched = false;
    /// Whether a called sequence or a consensus has more bases between the bounds than the
    /// scorer aligns of a read, or the reads and alleles need more alignments than it makes.
    bool over_cap = false;
    /// Spanning reads left out of a strand's consensus for having more bases between the bounds
    /// than the scorer aligns.
    LimitCount long_reads;

    /// Return whether any strand has a consensus that the run is treated for.
    bool treats() const { return strands[0].consensus || strands[1].consensus; }
};

ReadConsensusStep::Alone ReadConsensusStep::measure(const Parts& parts,
                                                    const AlleleSplicer& splicer,
                                                    const StagedSite& site) const {
    Alone alone;
    const HandleGraph& graph = *parts.graph;
    const AlleleReadLikelihoods::SpanSummary& spans = site.score->spans;
    if (spans.reads < options.reads_needed(clamp)) {
        // Too few reads span the site to gain `min_gain` nats from any allele.
        return alone;
    }
    const handle_t start = parts.sites->get_site_start(site.net);
    const handle_t end = parts.sites->get_site_end(site.net);
    if (graph.get_id(start) == graph.get_id(end)) {
        return alone;
    }
    size_t shortest = std::numeric_limits<size_t>::max();
    for (int strand = 0; strand < 2; ++strand) {
        optional<string> called;
        if (const optional<string> spelled = splicer.strand_sequence(site, strand)) {
            called = bases_between(*spelled, graph.get_length(start), graph.get_length(end));
        }
        if (called) {
            alone.longest = std::max(alone.longest, called->size());
            shortest = std::min(shortest, called->size());
        }
    }
    if (shortest == std::numeric_limits<size_t>::max()) {
        // No strand has a called sequence.
        return alone;
    }
    alone.measured = true;
    alone.start_gap = spans.start_gap;
    alone.end_gap = spans.end_gap;
    alone.run_start_gap = spans.run_start_gap;
    alone.run_end_gap = spans.run_end_gap;
    // Each read can gain a new allele what it loses under the call, up to one read's say, as
    // the acceptance counts it.
    alone.signal = spans.loss;
    alone.can_disagree = alone.signal >= options.min_gain;
    return alone;
}

ReadConsensusStep::RunFinding ReadConsensusStep::treat_run(const Parts& parts,
                                                           const AlleleSplicer& splicer,
                                                           const vector<StagedSite*>& snarls,
                                                           const Run& run,
                                                           optional<SiteProposals>& proposed,
                                                           const BuildSite& build) const {
    // Hold this thread's first fetch until the end of the scope, whatever leaves it.
    struct Holding {
        const AlleleLikelihoodCalculator& calculator;
        explicit Holding(const AlleleLikelihoodCalculator& calculator) : calculator(calculator) {
            calculator.hold_first_fetch(true);
        }
        ~Holding() { calculator.hold_first_fetch(false); }
    } holding(parts.genotyper->calculator());
    RunFinding found = examine_run(parts, splicer, snarls, run);
    if (found.treats()) {
        proposed = proposals_of(parts, splicer, snarls, run, found);
        build(*proposed);
    }
    return found;
}

SiteProposals ReadConsensusStep::proposals_of(const Parts& parts, const AlleleSplicer& splicer,
                                              const vector<StagedSite*>& snarls, const Run& run,
                                              const RunFinding& found) const {
    SiteProposals proposed{.run = run, .edits_between = found.edits_between};
    for (int strand = 0; strand < 2; ++strand) {
        const optional<string>& consensus = found.strands[strand].consensus;
        if (!consensus) {
            continue;
        }
        AlleleProposal proposal{.record_key = snarls[run.members.front()]->record_key,
                                .strand = strand, .allele = *consensus};
        place_on_walk(*parts.graph, join_walks(snarls, run, [&](const StagedSite& member) {
                          return splicer.strand_traversal(member, strand);
                      }), options.consensus.aligner, proposal);
        proposed.proposals.push_back(std::move(proposal));
    }
    return proposed;
}

vector<ReadConsensusStep::Run> ReadConsensusStep::find_runs(const Parts& parts,
                                                            const vector<StagedSite*>& snarls,
                                                            const vector<Alone>& alone) const {
    const HandleGraph& graph = *parts.graph;
    const size_t none = std::numeric_limits<size_t>::max();
    // A site can be in a run where enough reads span it and it has a called sequence of no
    // more bases than the scorer aligns of a read.
    auto can_join = [&](size_t i) {
        return alone[i].measured && alone[i].longest <= max_bases;
    };
    // Two sites can be in one run where one phase orders the strands of both.
    auto phased_alike = [&](size_t a, size_t b) {
        return same_phase(*parts.phase_table, *snarls[a], *snarls[b]);
    };
    unordered_map<handle_t, size_t> by_start;
    for (size_t i = 0; i < snarls.size(); ++i) {
        if (can_join(i)) {
            by_start[parts.sites->get_site_start(snarls[i]->net)] = i;
        }
    }
    const AlleleLikelihoodCalculator& calculator = parts.genotyper->calculator();
    // The site after each site in its chain, where the two are neighbours, and the nodes from
    // the one's end bound to the other's start bound.
    vector<size_t> next(snarls.size(), none);
    vector<char> follows(snarls.size(), 0);
    vector<vector<handle_t>> nodes_after(snarls.size());
    vector<size_t> bases_after(snarls.size(), 0);
    for (size_t i = 0; i < snarls.size(); ++i) {
        if (!can_join(i)) {
            continue;
        }
        vector<handle_t> nodes;
        size_t bases = 0;
        size_t found = none;
        const bool reached = walk_to_next_site(
            graph, parts.sites->get_site_end(snarls[i]->net), options.run_max_junction,
            [&](const handle_t& at) {
                const auto starting = by_start.find(at);
                if (starting == by_start.end() || starting->second == i) {
                    return false;
                }
                found = starting->second;
                return true;
            },
            nodes, bases);
        if (reached && phased_alike(i, found) && !follows[found]) {
            next[i] = found;
            follows[found] = 1;
            nodes_after[i] = nodes;
            bases_after[i] = bases;
        }
    }
    // Collect runs seeded at `threshold`, skipping sites already in `blocked` and treating them
    // as hard barriers so a second pass cannot cross or absorb primary runs.
    auto collect_runs = [&](double threshold, bool use_run_gaps, const vector<char>& blocked,
                            vector<Run>& out) {
        // Return whether a gap of `bases` bases leaves a read unexplained: it costs the read
        // `threshold` nats.
        auto unexplained_gap = [&](size_t bases) {
            const string gap(bases, 'A');
            const optional<double> spelled = calculator.sequence_nats(gap, gap);
            const optional<double> lacking = calculator.sequence_nats(gap, "");
            return bases > 0 && spelled && lacking && *spelled - *lacking >= threshold;
        };
        // The nats of a gap that enough reads to gain `threshold` have.
        const double gap_signal = clamp * (double)options.reads_needed_for(threshold, clamp);
        vector<double> sig(snarls.size());
        for (size_t i = 0; i < snarls.size(); ++i) {
            sig[i] = alone[i].signal;
        }
        for (size_t i = 0; i < snarls.size(); ++i) {
            if (next[i] == none || blocked[i] || blocked[next[i]]) {
                continue;
            }
            // A gap that the reads have on the side of a bound that faces the other site is a
            // signal of both.
            const size_t gap = use_run_gaps
                                   ? std::max(alone[i].run_end_gap, alone[next[i]].run_start_gap)
                                   : std::max(alone[i].end_gap, alone[next[i]].start_gap);
            if (unexplained_gap(gap)) {
                sig[i] = std::max(sig[i], gap_signal);
                sig[next[i]] = std::max(sig[next[i]], gap_signal);
            }
        }
        // A seed is an unclaimed site whose reads have `threshold` nats that nothing called
        // explains.
        auto is_seed = [&](size_t i) { return !blocked[i] && sig[i] >= threshold; };

        // A run begins and ends at a seed, and holds every site between two of its seeds. Two
        // seeds that follow each other are in one run where at most `run_max_junction` bases lie
        // between them, in the nodes of the junctions and in the sites that are no seeds, and the
        // run has no more bases between its outer bounds than the scorer aligns of a read. The
        // bases of a site are those of its longest called sequence. A run is tested where it has
        // two or more members.
        for (size_t i = 0; i < snarls.size(); ++i) {
            if (!can_join(i) || follows[i]) {
                continue;
            }
            Run run;
            size_t bases = 0;
            // The sites after the run's last seed, which are no seeds, and the bases after that
            // seed: theirs, and those of the junctions.
            vector<size_t> skipped;
            size_t between = 0;
            auto close = [&]() {
                if (run.members.size() > 1) {
                    out.push_back(std::move(run));
                }
                run = Run();
                bases = 0;
                skipped.clear();
                between = 0;
            };
            size_t before = none;
            for (size_t at = i; at != none; before = at, at = next[at]) {
                if (blocked[at]) {
                    close();
                    continue;
                }
                if (!run.members.empty()) {
                    between += bases_after[before];
                }
                if (!is_seed(at)) {
                    if (!run.members.empty()) {
                        skipped.push_back(at);
                        between += alone[at].longest;
                    }
                    continue;
                }
                if (!run.members.empty()
                    && (between > options.run_max_junction
                        || bases + between + alone[at].longest > max_bases)) {
                    close();
                }
                if (!run.members.empty()) {
                    skipped.push_back(at);
                    for (const size_t member : skipped) {
                        run.junctions.push_back(nodes_after[run.members.back()]);
                        run.members.push_back(member);
                    }
                    bases += between;
                    skipped.clear();
                    between = 0;
                } else {
                    run.members.push_back(at);
                }
                bases += alone[at].longest;
            }
            close();
        }
    };
    const double seed_gain = options.effective_run_min_gain();
    vector<Run> tested;
    vector<char> claimed(snarls.size(), 0);
    collect_runs(seed_gain, true, claimed, tested);
    if (seed_gain > options.min_gain) {
        for (const Run& run : tested) {
            for (const size_t member : run.members) {
                claimed[member] = 1;
            }
        }
        collect_runs(options.min_gain, false, claimed, tested);
    }
    return tested;
}

vector<AlleleLikelihoodCalculator::SpanningRead> ReadConsensusStep::fetch_spanning(
        const Parts& parts, const vector<StagedSite*>& snarls, const Run& run) const {
    const HandleGraph& graph = *parts.graph;
    const size_t count = run.members.size();
    // The reads that span the run are those that span a snarl with the run's two outer bounds.
    // Its walks say which way the run reads each node: they are the members' walks, joined.
    CandidateAlleles across;
    size_t most_walks = 0;
    for (const size_t i : run.members) {
        most_walks = std::max(most_walks, snarls[i]->alleles.walks.size());
    }
    for (size_t w = 0; w < most_walks; ++w) {
        Traversal walk;
        for (size_t m = 0; m < count; ++m) {
            const vector<Traversal>& walks = snarls[run.members[m]]->alleles.walks;
            const Traversal& part = walks[std::min(w, walks.size() - 1)];
            if (m == 0) {
                walk = part;
                continue;
            }
            walk.insert(walk.end(), run.junctions[m - 1].begin() + 1, run.junctions[m - 1].end());
            walk.insert(walk.end(), part.begin() + 1, part.end());
        }
        across.walks.push_back(std::move(walk));
    }
    const handle_t start = parts.sites->get_site_start(snarls[run.members.front()]->net);
    const handle_t end = parts.sites->get_site_end(snarls[run.members.back()]->net);
    const MaterializedSite view{start, graph.get_length(start), end, 0, across};
    return parts.genotyper->calculator().spanning_reads(view);
}

vector<int> ReadConsensusStep::strands_of(
        const Parts& parts, const vector<StagedSite*>& snarls, const Run& run,
        const vector<AlleleLikelihoodCalculator::SpanningRead>& reads,
        const bool (&crosses)[2]) const {
    // Put each read on the strand that its strand log-odds at the members, summed, favour.
    const bool one_strand = !crosses[0] || !crosses[1];
    vector<int> strand_of(reads.size(), one_strand ? (crosses[0] ? 0 : 1) : -1);
    if (!one_strand) {
        vector<double> favour(reads.size(), 0.0);
        for (const size_t i : run.members) {
            const size_t key = snarls[i]->record_key;
            unordered_map<uint64_t, double> own;
            const bool have_own = parts.read_strands->site_own_strand_log_odds(key, own);
            for (size_t r = 0; r < reads.size(); ++r) {
                const double log_odds = parts.read_strands->read_strand_log_odds(
                    key, reads[r].name, have_own ? &own : nullptr);
                favour[r] += std::isfinite(log_odds) ? log_odds : 0.0;
            }
        }
        size_t told = 0;
        for (size_t r = 0; r < reads.size(); ++r) {
            if (favour[r] != 0.0) {
                strand_of[r] = favour[r] > 0.0 ? 0 : 1;
                ++told;
            }
        }
        if (2 * told < reads.size()) {
            std::ranges::fill(strand_of, 0);
        }
    }
    return strand_of;
}

void ReadConsensusStep::test_strand(const Parts& parts,
                                    const vector<AlleleLikelihoodCalculator::SpanningRead>& reads,
                                    const vector<int>& strand_of, int strand,
                                    const string& called, const string& before,
                                    const string& after, RunFinding& found) const {
    const AlleleLikelihoodCalculator& calculator = parts.genotyper->calculator();
    RunFinding::Strand& on = found.strands[strand];
    // The strand's reads. Each gains one read's say at most.
    vector<string> bases;
    vector<bool> is_reverse;
    for (size_t r = 0; r < reads.size(); ++r) {
        if (strand_of[r] != strand) {
            continue;
        }
        if (reads[r].length > max_bases) {
            found.long_reads.note(0, reads[r].length, max_bases);
            continue;
        }
        bases.push_back(reads[r].bases);
        is_reverse.push_back(reads[r].is_reverse);
    }
    on.reads = bases.size();
    if (clamp * (double)on.reads < options.min_gain) {
        return;
    }
    optional<string> consensus = read_consensus(bases, called, options.consensus, before, after,
                                                is_reverse);
    if (!consensus || *consensus == called) {
        return;
    }
    on.candidate = true;
    // The consensus becomes an allele where the reads gain `min_gain` nats by it. A read
    // is scored first against the one of the two whose length is nearer its own, and
    // against the other only as far as that can be within one read's say of the first:
    // below that, the difference is one read's say whatever the score.
    double gain = 0.0;
    for (const string& read : bases) {
        auto apart = [&](const string& sequence) {
            return read.size() > sequence.size() ? read.size() - sequence.size()
                                                 : sequence.size() - read.size();
        };
        const bool consensus_first = apart(*consensus) <= apart(called);
        const string& first = consensus_first ? *consensus : called;
        const string& second = consensus_first ? called : *consensus;
        const optional<double> near = calculator.sequence_nats(read, first);
        const optional<double> far =
            near ? calculator.sequence_nats(read, second, *near - clamp) : std::nullopt;
        if (near && far) {
            const double more = std::clamp(*near - *far, -clamp, clamp);
            gain += consensus_first ? more : -more;
        }
    }
    if (gain >= options.min_gain) {
        on.consensus = std::move(consensus);
    }
}

void ReadConsensusStep::drop_spelled(const Parts& parts, const StagedSite& site,
                                     RunFinding& found) const {
    const HandleGraph& graph = *parts.graph;
    const handle_t start = parts.sites->get_site_start(site.net);
    const handle_t end = parts.sites->get_site_end(site.net);
    const CandidateAlleles& own = site.alleles;
    for (size_t a = 0; a < own.walks.size(); ++a) {
        const optional<string> spelled = bases_between(own.sequence(graph, a),
                                                 graph.get_length(start),
                                                 graph.get_length(end));
        for (RunFinding::Strand& on : found.strands) {
            if (on.consensus && on.consensus == spelled) {
                on.consensus.reset();
            }
        }
    }
}

ReadConsensusStep::RunFinding ReadConsensusStep::examine_run(const Parts& parts,
                                                             const AlleleSplicer& splicer,
                                                             const vector<StagedSite*>& snarls,
                                                             const Run& run) const {
    RunFinding found;
    // What each strand is called as across the run: its called sequence at each member, with
    // the junctions between them.
    string called[2];
    bool crosses[2] = {true, true};
    ProposalStep::spell_called(parts, splicer, snarls, run, called, crosses);
    if (!crosses[0] && !crosses[1]) {
        return found;
    }
    for (int strand = 0; strand < 2; ++strand) {
        if (crosses[strand] && called[strand].size() > max_bases) {
            found.over_cap = true;
            return found;
        }
    }
    const vector<AlleleLikelihoodCalculator::SpanningRead> reads =
        fetch_spanning(parts, snarls, run);
    found.fetched = true;
    const vector<int> strand_of = strands_of(parts, snarls, run, reads, crosses);
    // Every sequence across the run passes through the two nodes it lies between.
    const string before = parts.graph->get_sequence(
        parts.sites->get_site_start(snarls[run.members.front()]->net));
    const string after = parts.graph->get_sequence(
        parts.sites->get_site_end(snarls[run.members.back()]->net));
    for (int strand = 0; strand < 2; ++strand) {
        if (crosses[strand]) {
            test_strand(parts, reads, strand_of, strand, called[strand], before, after, found);
        }
    }
    auto leave_alone = [&]() {
        for (RunFinding::Strand& on : found.strands) {
            on.consensus.reset();
        }
    };
    if (!found.treats()) {
        return found;
    }

    if (run.members.size() == 1) {
        // A snarl on its own gains no consensus that one of its alleles spells.
        drop_spelled(parts, *snarls[run.members.front()], found);
    }
    if (!found.treats() || !can_merge(parts, snarls, run, found)) {
        leave_alone();
        return found;
    }
    for (RunFinding::Strand& on : found.strands) {
        if (on.consensus && on.consensus->size() > max_bases) {
            on.consensus.reset();
            found.over_cap = true;
        }
    }
    const RunFinding::Strand* strands = found.strands;
    const size_t added = (strands[0].consensus ? 1 : 0)
                         + (strands[1].consensus && strands[1].consensus != strands[0].consensus
                                ? 1 : 0);
    if (added > 0 && reads.size() * scored_alleles(parts, snarls, run, called, crosses, found)
                         > max_alignments) {
        found.over_cap = true;
        leave_alone();
    }
    return found;
}

size_t ReadConsensusStep::scored_alleles(const Parts& parts, const vector<StagedSite*>& snarls,
                                         const Run& run, const string called[2],
                                         const bool crosses[2], const RunFinding& found) {
    // The site `ProposalStep::build_site` makes of the run has the reference, what each strand
    // is called as, and each consensus, each spelled once, and the scorer aligns each spanning
    // read to every one of them.
    const HandleGraph& graph = *parts.graph;
    vector<string> spelled;
    auto add = [&](const string& bases) {
        if (std::ranges::find(spelled, bases) == spelled.end()) {
            spelled.push_back(bases);
        }
    };
    const optional<Traversal> base = join_walks(snarls, run, [](const StagedSite& member) {
        return optional<int>(std::max(member.alleles.ref_allele, 0));
    });
    if (base && !base->empty()) {
        string bases;
        for (const handle_t& node : *base) {
            bases += graph.get_sequence(node);
        }
        if (const optional<string> interior = bases_between(bases, graph.get_length(base->front()),
                                                            graph.get_length(base->back()))) {
            add(*interior);
        }
    }
    for (int strand = 0; strand < 2; ++strand) {
        if (crosses[strand]) {
            add(called[strand]);
        }
    }
    for (const RunFinding::Strand& on : found.strands) {
        if (on.consensus) {
            add(*on.consensus);
        }
    }
    return spelled.size();
}

bool ReadConsensusStep::can_merge(const Parts& parts, const vector<StagedSite*>& snarls,
                                  const Run& run, RunFinding& found) const {
    // The one site is placed on the reference as its first member is, and has a reference
    // allele where every member has one. An edit site inside a node between two members is no
    // member, and what is called at it is not in the strands' called sequences. The run is left
    // as it is where one has a change called.
    return placed_alike(snarls, run)
           && !edits_between(*parts.graph, *parts.phase_table, edit_sites_on, run,
                             found.edits_between);
}

void ReadConsensusStep::index_edit_sites(const Parts& parts) {
    edit_sites_on.clear();
    parts.staged_sites->for_each([&](StagedSite& site) {
        if (!site.dropped && parts.sites->is_edit(site.net) && !site.alleles.walks.empty()) {
            for (const handle_t& node : site.alleles.walks.front()) {
                edit_sites_on[parts.graph->get_id(node)].push_back(&site);
            }
        }
    });
}

vector<ReadConsensusStep::Work> ReadConsensusStep::order_work(
        const Parts& parts, const vector<StagedSite*>& snarls, const vector<Alone>& alone,
        const vector<Run>& tested, const vector<size_t>& run_of) const {
    const size_t none = std::numeric_limits<size_t>::max();
    vector<Work> work;
    for (size_t r = 0; r < tested.size(); ++r) {
        nid_t at = std::numeric_limits<nid_t>::max();
        for (const size_t i : tested[r].members) {
            at = std::min(at, parts.graph->get_id(parts.sites->get_site_start(snarls[i]->net)));
        }
        work.push_back(Work{at, false, r});
    }
    for (size_t i = 0; i < snarls.size(); ++i) {
        if (alone[i].can_disagree && run_of[i] == none) {
            work.push_back(
                Work{parts.graph->get_id(parts.sites->get_site_start(snarls[i]->net)), true, i});
        }
    }
    std::ranges::sort(work, {}, [](const Work& w) { return std::tie(w.at, w.alone, w.index); });
    return work;
}

vector<SiteProposals> ReadConsensusStep::treat_all(const Parts& parts,
                                                   const AlleleSplicer& splicer,
                                                   const vector<StagedSite*>& snarls,
                                                   const vector<Alone>& alone,
                                                   const vector<Run>& tested,
                                                   const vector<Work>& work,
                                                   const BuildSite& build) {
    vector<RunFinding> found_run(tested.size());
    vector<optional<SiteProposals>> proposed_run(tested.size());
    vector<RunFinding> found_alone(snarls.size());
    vector<optional<SiteProposals>> proposed_alone(snarls.size());
    // Test the site `i` on its own.
    auto treat_alone = [&](size_t i) {
        found_alone[i] = treat_run(parts, splicer, snarls, Run{{i}, {}}, proposed_alone[i], build);
    };
    // Do the work numbered `w`.
    auto treat = [&](size_t w) {
        const size_t index = work[w].index;
        if (work[w].alone) {
            treat_alone(index);
            return;
        }
        found_run[index] = treat_run(parts, splicer, snarls, tested[index], proposed_run[index],
                                     build);
        if (!found_run[index].treats()) {
            for (const size_t i : tested[index].members) {
                if (alone[i].can_disagree) {
                    treat_alone(i);
                }
            }
        }
    };
    // The work is in the order of its node IDs, so the work whose reads one fetch brings follows
    // one another. A source that fetches reads a window at a time fetches a window on one thread
    // while every thread that asks for it waits. Handed out one at a time in order, the work
    // would leave every thread waiting for the same window, one window after another. So it is
    // handed out a window at a time: one thread takes the first work of a window, which fetches
    // the window, and the rest of the window's work then goes to any thread. As many windows are
    // fetched at once as there are threads. What is found is filed by its index, as before.
    vector<size_t> starts;
    for (size_t w = 0; w < work.size(); ++w) {
        if (w == 0 || (parts.read_source != nullptr
                       && !parts.read_source->fetched_together(work[starts.back()].at, work[w].at))) {
            starts.push_back(w);
        }
    }
    starts.push_back(work.size());
    if (starts.size() <= 2) {
        // One fetch brings the reads of all the work, or the reads are in memory.
#pragma omp parallel for schedule(dynamic, 1)
        for (size_t w = 0; w < work.size(); ++w) {
            treat(w);
        }
    } else {
#pragma omp parallel
#pragma omp single
        for (size_t b = 0; b + 1 < starts.size(); ++b) {
#pragma omp task firstprivate(b) default(shared)
            {
                treat(starts[b]);
#pragma omp taskgroup
                for (size_t w = starts[b] + 1; w < starts[b + 1]; ++w) {
#pragma omp task firstprivate(w) default(shared)
                    treat(w);
                }
            }
        }
    }
    // The runs that are treated: the runs of several sites with a consensus, and then each
    // site in none of those that has a consensus of its own, as a run of one.
    vector<SiteProposals> proposed;
    for (size_t r = 0; r < tested.size(); ++r) {
        counted.long_reads += found_run[r].long_reads;
        counted.runs_over_cap += found_run[r].over_cap ? 1 : 0;
        if (found_run[r].treats()) {
            proposed.push_back(std::move(*proposed_run[r]));
        }
    }
    for (size_t i = 0; i < snarls.size(); ++i) {
        const RunFinding& found = found_alone[i];
        counted.tested += found.fetched ? 1 : 0;
        counted.over_cap += found.over_cap ? 1 : 0;
        counted.long_reads += found.long_reads;
        counted.candidate_strands += (found.strands[0].candidate ? 1 : 0)
                                     + (found.strands[1].candidate ? 1 : 0);
        if (found.treats()) {
            proposed.push_back(std::move(*proposed_alone[i]));
        }
    }
    return proposed;
}

void ReadConsensusStep::set_limits(const Parts& parts) {
    const AlleleLikelihoodCalculator& calculator = parts.genotyper->calculator();
    const AlleleLikelihoodCalculator::SequenceAlleleLimits limits =
        calculator.sequence_allele_limits();
    max_bases = limits.max_bases;
    max_alignments = limits.max_alignments;
    clamp = calculator.read_clamp();
}

bool ReadConsensusStep::spanned(const Parts& parts, const AlleleSplicer& splicer,
                                const StagedSite& site) {
    set_limits(parts);
    const Alone alone = measure(parts, splicer, site);
    return alone.measured && alone.longest <= max_bases;
}

ReadConsensusStep::Selection ReadConsensusStep::select(const Parts& parts,
                                                      const AlleleSplicer& splicer,
                                                      const vector<StagedSite*>& snarls) {
    set_limits(parts);
    AlleleLikelihoodCalculator& calculator = parts.genotyper->calculator();
    calculator.set_counted_fetches(false);
    Selection selected;
    // What each site's span summary says of it on its own.
    selected.alone.resize(snarls.size());
#pragma omp parallel for schedule(dynamic, 64)
    for (size_t i = 0; i < snarls.size(); ++i) {
        selected.alone[i] = measure(parts, splicer, *snarls[i]);
    }
    calculator.set_counted_fetches(true);

    // The runs of several sites that are tested. Each site is in at most one.
    selected.tested = find_runs(parts, snarls, selected.alone);
    const size_t none = std::numeric_limits<size_t>::max();
    vector<size_t> run_of(snarls.size(), none);
    for (size_t r = 0; r < selected.tested.size(); ++r) {
        for (const size_t i : selected.tested[r].members) {
            run_of[i] = r;
        }
    }
    // The work: each tested run, then, where it is not treated, its members that can disagree
    // on their own, one after another; and each site in no tested run that can disagree on its
    // own. They are taken in the order of the lowest node ID of a run's first bound, and of a
    // site's start bound, so that work on neighbouring sites is done together and finds their
    // reads cached.
    selected.work = order_work(parts, snarls, selected.alone, selected.tested, run_of);
    return selected;
}

vector<SiteProposals> ReadConsensusStep::propose(const Parts& parts, const AlleleSplicer& splicer,
                                                 const vector<StagedSite*>& snarls,
                                                 const Selection& selected,
                                                 const BuildSite& build) {
    counted = ReadConsensusCounts();
    counted.sites = snarls.size();
    // The edit sites inside each node, which a run is not made one site across where a change
    // is called at one.
    index_edit_sites(parts);
    set_limits(parts);
    AlleleLikelihoodCalculator& calculator = parts.genotyper->calculator();
    calculator.set_counted_fetches(false);
    vector<SiteProposals> proposed = treat_all(parts, splicer, snarls, selected.alone,
                                               selected.tested, selected.work, build);
    calculator.set_counted_fetches(true);
    edit_sites_on.clear();
    return proposed;
}

}
