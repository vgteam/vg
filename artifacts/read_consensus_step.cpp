#include <algorithm>
#include <cmath>
#include <limits>
#include <memory>
#include <numeric>
#include <tuple>
#include <unordered_set>

#include "read_consensus_step.hpp"
#include "site_values.hpp"

namespace vg::multipass {

using namespace std;

/// Return the bases `sequence` has between its first `before` and its last `after`, or nothing
/// if it has fewer bases than those.
static optional<string> between(const string& sequence, size_t before, size_t after) {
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
    return between(spelled, graph.get_length(walk.front()), graph.get_length(walk.back()));
}

/// Return the walk across `run` that takes the walk `pick` names at each member, of `sites`, or
/// nothing if it names none at one of them.
static optional<Traversal> join_walks(const vector<StagedSite*>& sites, const SiteRun& run,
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
static void place_on_walk(const HandleGraph& graph, const optional<Traversal>& walk,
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

/// Make the one site that `proposed.run` becomes, with what each strand is called as across the
/// run and each proposal as its alleles, and genotype it, into `proposed.site`. Count how each
/// proposal is entered. Leave it without a site if no proposal is a new allele, or the site
/// could not be genotyped.
static void build_site(const ReadConsensusStep::Parts& parts, const AlleleSplicer& splicer,
                       const vector<StagedSite*>& snarls, const StringAlignerParams& aligner,
                       SiteProposals& proposed) {
    const HandleGraph& graph = *parts.graph;
    const SiteRun& run = proposed.run;
    const StagedSite& first = *snarls[run.members.front()];
    const StagedSite& last = *snarls[run.members.back()];
    // The first allele is the reference where every member has one, and each member's first
    // walk otherwise.
    CandidateAlleles across;
    vector<string> interiors;
    bool all_reference = true;
    const optional<Traversal> base = join_walks(snarls, run, [&](const StagedSite& member) {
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
    // Add `allele` unless an allele spells its bases: as its walk with its changes, and as a
    // sequence allele where it has no walk. Count how each proposal is entered.
    auto enter = [&](const AlleleProposal& allele, bool proposal) {
        if (std::ranges::find(interiors, allele.allele) != interiors.end()) {
            return;
        }
        if (allele.walk) {
            const size_t index = across.walks.size();
            across.walks.push_back(*allele.walk);
            if (!allele.edits.empty()) {
                across.edits.resize(index + 1);
                across.edits[index] = allele.edits;
            }
        } else {
            add_sequence_allele(graph, across, allele.allele);
        }
        if (proposal) {
            ++(allele.walk ? proposed.threaded : proposed.unspelled);
        }
        interiors.push_back(allele.allele);
    };
    // What each strand is called as, on the walk it takes across the run at the members' level:
    // the sites nested in the members can make what the strand is called as differ from what
    // that walk spells.
    for (int strand = 0; strand < 2; ++strand) {
        if (proposed.called[strand]) {
            AlleleProposal called{.record_key = first.record_key, .strand = strand,
                                  .allele = *proposed.called[strand]};
            place_on_walk(graph, join_walks(snarls, run, [&](const StagedSite& member) {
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
        proposed.site->first_consensus_allele = first_proposal;
    }
}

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
    /// The bases each strand is called as between the two outer bounds of a run that is
    /// treated, where the strand crosses every member: at a run of one, where no allele of the
    /// snarl spells them.
    optional<string> called[2];
    /// The record keys of the edit sites inside the nodes between the members.
    vector<size_t> edits_between;
    /// Whether the run's reads were fetched and compared with the called sequences.
    bool fetched = false;
    /// Whether a called sequence or a consensus has more bases between the bounds than the
    /// scorer aligns of a read, or the reads and alleles need more alignments than it makes.
    bool over_cap = false;

    /// Return whether any strand has a consensus that the run is treated for.
    bool treats() const { return strands[0].consensus || strands[1].consensus; }
};

struct ReadConsensusStep::Alone {
    /// Whether the site has a called sequence and enough spanning reads to be in a run.
    bool measured = false;
    /// Whether the span summary says the site's reads can gain `min_gain` nats by an allele.
    bool can_disagree = false;
    /// The most bases a called sequence has between the bounds.
    size_t longest = 0;
    /// One read's say for each spanning read that no allele explains.
    double signal = 0.0;
    /// The longest gap that enough reads to gain `min_gain` nats have inside the node of the
    /// start bound or in the nodes before it, and inside that of the end bound or in the nodes
    /// after it (`SpanSummary::start_gap`, `end_gap`).
    size_t start_gap = 0;
    size_t end_gap = 0;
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
            called = between(*spelled, graph.get_length(start), graph.get_length(end));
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
    SiteProposals proposed{.run = run, .called = {found.called[0], found.called[1]},
                           .edits_between = found.edits_between};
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
    auto same_phase = [&](size_t a, size_t b) {
        const LinkageCollector::PhaseCall* first = parts.phase_table->rendered(
            snarls[a]->record_key);
        const LinkageCollector::PhaseCall* second = parts.phase_table->rendered(
            snarls[b]->record_key);
        return first->contig == second->contig && first->phase_set == second->phase_set
               && first->ploidy == second->ploidy
               && first->nested_strand == second->nested_strand;
    };
    unordered_map<handle_t, size_t> by_start;
    for (size_t i = 0; i < snarls.size(); ++i) {
        if (can_join(i)) {
            by_start[parts.sites->get_site_start(snarls[i]->net)] = i;
        }
    }
    // The signal of each site: the nats its spanning reads lose, from its own span summary, or
    // those of the gap its reads have in a node between it and a neighbour, if that is more.
    vector<double> signal(snarls.size());
    const AlleleLikelihoodCalculator& calculator = parts.genotyper->calculator();
    // Return whether a gap of `bases` bases leaves a read unexplained: it costs the read
    // `min_gain` nats.
    auto unexplained_gap = [&](size_t bases) {
        const string gap(bases, 'A');
        const optional<double> spelled = calculator.sequence_nats(gap, gap);
        const optional<double> lacking = calculator.sequence_nats(gap, "");
        return bases > 0 && spelled && lacking && *spelled - *lacking >= options.min_gain;
    };
    // The nats of a gap that enough reads to gain `min_gain` have.
    const double gap_signal = clamp * (double)options.reads_needed(clamp);
    for (size_t i = 0; i < snarls.size(); ++i) {
        signal[i] = alone[i].signal;
    }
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
        if (reached && same_phase(i, found) && !follows[found]) {
            next[i] = found;
            follows[found] = 1;
            nodes_after[i] = nodes;
            bases_after[i] = bases;
            // A gap that the reads have on the side of a bound that faces the other site is a
            // signal of both.
            if (unexplained_gap(std::max(alone[i].end_gap, alone[found].start_gap))) {
                signal[i] = std::max(signal[i], gap_signal);
                signal[found] = std::max(signal[found], gap_signal);
            }
        }
    }
    // A seed is a site whose reads have `min_gain` nats that nothing called explains.
    auto is_seed = [&](size_t i) { return signal[i] >= options.min_gain; };

    // A run begins and ends at a seed, and holds every site between two of its seeds. Two
    // seeds that follow each other are in one run where at most `run_max_junction` bases lie
    // between them, in the nodes of the junctions and in the sites that are no seeds, and the
    // run has no more bases between its outer bounds than the scorer aligns of a read. The
    // bases of a site are those of its longest called sequence. A run is tested where it has
    // two or more members.
    vector<Run> tested;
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
                tested.push_back(std::move(run));
            }
            run = Run();
            bases = 0;
            skipped.clear();
            between = 0;
        };
        size_t before = none;
        for (size_t at = i; at != none; before = at, at = next[at]) {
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
    return tested;
}

void ReadConsensusStep::spell_called(const Parts& parts, const AlleleSplicer& splicer,
                                     const vector<StagedSite*>& snarls, const Run& run,
                                     string (&called)[2], bool (&crosses)[2]) const {
    const HandleGraph& graph = *parts.graph;
    const size_t count = run.members.size();
    for (size_t m = 0; m < count; ++m) {
        const StagedSite& site = *snarls[run.members[m]];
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
                interior = between(*spelled, before, after);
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
                                    const string& called, RunFinding& found) const {
    const AlleleLikelihoodCalculator& calculator = parts.genotyper->calculator();
    RunFinding::Strand& on = found.strands[strand];
    // The strand's reads. Each gains one read's say at most.
    vector<string> bases;
    for (size_t r = 0; r < reads.size(); ++r) {
        if (strand_of[r] != strand || reads[r].length > max_bases) {
            continue;
        }
        bases.push_back(reads[r].bases);
    }
    on.reads = bases.size();
    if (clamp * (double)on.reads < options.min_gain) {
        return;
    }
    optional<string> consensus = read_consensus(bases, called, options.consensus);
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
        const optional<string> spelled = between(own.sequence(graph, a),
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
    spell_called(parts, splicer, snarls, run, called, crosses);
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
    for (int strand = 0; strand < 2; ++strand) {
        if (crosses[strand]) {
            test_strand(parts, reads, strand_of, strand, called[strand], found);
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
    // The run becomes one site, whose alleles are the reference across the run, what each
    // strand is called as, and each consensus.
    for (int strand = 0; strand < 2; ++strand) {
        if (crosses[strand]) {
            found.called[strand] = called[strand];
        }
    }
    // The alleles the scorer aligns the spanning reads to, besides the consensuses.
    const size_t alleles = 3;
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
    if (added > 0 && reads.size() * (alleles + added) > max_alignments) {
        found.over_cap = true;
        leave_alone();
    }
    return found;
}

bool ReadConsensusStep::can_merge(const Parts& parts, const vector<StagedSite*>& snarls,
                                  const Run& run, RunFinding& found) const {
    const StagedSite& first = *snarls[run.members.front()];
    for (const size_t i : run.members) {
        const StagedSite& member = *snarls[i];
        // The one site is placed on the reference as its first member is, and has a reference
        // allele where every member has one.
        if (member.reference.path_name != first.reference.path_name
            || member.reference.offset != first.reference.offset
            || member.reference.no_reference != first.reference.no_reference
            || member.placement.level != first.placement.level
            || member.placement.parent_record_key != first.placement.parent_record_key
            || member.ploidy != first.ploidy
            || (member.alleles.ref_allele < 0 && !member.reference.no_reference)) {
            return false;
        }
    }
    // An edit site inside a node between two members is no member, and what is called at it is
    // not in the strands' called sequences. The run is left as it is where one has a change
    // called.
    for (const vector<handle_t>& junction : run.junctions) {
        for (const handle_t& node : junction) {
            const auto on_node = edit_sites_on.find(parts.graph->get_id(node));
            if (on_node == edit_sites_on.end()) {
                continue;
            }
            for (const StagedSite* edit : on_node->second) {
                vector<int> carried = edit->genotype;
                if (const LinkageCollector::PhaseCall* phase =
                        parts.phase_table->rendered(edit->record_key)) {
                    carried = {phase->trav_first};
                    if (phase->ploidy != 1) {
                        carried.push_back(phase->trav_second);
                    }
                }
                if (std::ranges::any_of(carried, [&](int allele) {
                        return allele != edit->alleles.ref_allele;
                    })) {
                    return false;
                }
                if (std::ranges::find(found.edits_between, edit->record_key)
                    == found.edits_between.end()) {
                    found.edits_between.push_back(edit->record_key);
                }
            }
        }
    }
    return true;
}

vector<StagedSite*> ReadConsensusStep::phased_snarls(const Parts& parts) const {
    vector<StagedSite*> snarls;
    parts.staged_sites->for_each([&](StagedSite& site) {
        if (!site.dropped && site.score != nullptr && !site.genotype.empty()
            && !parts.sites->is_edit(site.net) && site.alleles.walks.size() > 0
            && parts.phase_table->rendered(site.record_key) != nullptr) {
            snarls.push_back(&site);
        }
    });
    return snarls;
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
#pragma omp parallel for schedule(dynamic, 1)
    for (size_t w = 0; w < work.size(); ++w) {
        const size_t index = work[w].index;
        if (work[w].alone) {
            treat_alone(index);
            continue;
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
    }
    // The runs that are treated: the runs of several sites with a consensus, and then each
    // site in none of those that has a consensus of its own, as a run of one.
    vector<SiteProposals> proposed;
    for (size_t r = 0; r < tested.size(); ++r) {
        if (found_run[r].treats()) {
            proposed.push_back(std::move(*proposed_run[r]));
        }
    }
    for (size_t i = 0; i < snarls.size(); ++i) {
        const RunFinding& found = found_alone[i];
        counted.tested += found.fetched ? 1 : 0;
        counted.over_cap += found.over_cap ? 1 : 0;
        counted.candidate_strands += (found.strands[0].candidate ? 1 : 0)
                                     + (found.strands[1].candidate ? 1 : 0);
        if (found.treats()) {
            proposed.push_back(std::move(*proposed_alone[i]));
        }
    }
    return proposed;
}

size_t ReadConsensusStep::file_runs(const Parts& parts, const vector<StagedSite*>& snarls,
                                    vector<SiteProposals>& proposed,
                                    unordered_set<size_t>& absorbed) {
    // Every treated run takes the place of its members, whatever is treated under it: the
    // sites nested in it are removed with its members. The runs are filed in the order of
    // their first members.
    vector<size_t> tasks(proposed.size());
    std::iota(tasks.begin(), tasks.end(), 0);
    std::ranges::sort(tasks, {}, [&](size_t r) { return proposed[r].run.members.front(); });

    // File each site again, one at a time, in the order of the sites.
    LinkageCollector* model = parts.linker->collector();
    size_t filed = 0;
    for (size_t t = 0; t < tasks.size(); ++t) {
        SiteProposals& treated = proposed[tasks[t]];
        const Run& run = treated.run;
        counted.runs_treated += run.members.size() > 1 ? 1 : 0;
        StagedSite& site = *snarls[run.members.front()];
        if (!treated.site) {
            continue;
        }
        ++filed;
        counted.threaded += treated.threaded;
        counted.unspelled += treated.unspelled;
        // The one site takes the place of the run's first member. The other members, the sites
        // under any member and the edit sites between them are removed below. A run of one
        // keeps its member's key, so only the sites under it are named.
        if (run.members.size() > 1) {
            ++counted.runs_merged;
            for (const size_t i : run.members) {
                absorbed.insert(snarls[i]->record_key);
            }
        } else if (const vector<size_t>* kids = parts.staged_sites->children_of(site.record_key)) {
            for (const size_t kid : *kids) {
                absorbed.insert(parts.staged_sites->nested()[kid].record_key);
            }
        }
        absorbed.insert(treated.edits_between.begin(), treated.edits_between.end());
        model->retract(site.record_key);
        site = std::move(*treated.site);
        changed.push_back(site.record_key);
        parts.linker->file(site, site.placement.level > 0 ? site.ploidy == 1
                                                          : site.placement.one_copy);
    }
    return filed;
}

void ReadConsensusStep::remove_absorbed(const Parts& parts,
                                        const unordered_set<size_t>& absorbed) {
    if (!absorbed.empty()) {
        LinkageCollector* model = parts.linker->collector();
        unordered_set<size_t> removed;
        parts.staged_sites->remove_with_nested(absorbed, [&](const StagedSite& gone) {
            model->retract(gone.record_key);
            removed.insert(gone.record_key);
        });
        std::erase_if(changed, [&](size_t key) { return removed.contains(key); });
    }
}

vector<SiteProposals> ReadConsensusStep::propose(const Parts& parts, const AlleleSplicer& splicer,
                                                 const vector<StagedSite*>& snarls,
                                                 const BuildSite& build) {
    counted.sites = snarls.size();
    // The edit sites inside each node, which a run is not made one site across where a change
    // is called at one.
    index_edit_sites(parts);

    AlleleLikelihoodCalculator& calculator = parts.genotyper->calculator();
    const AlleleLikelihoodCalculator::SequenceAlleleLimits limits =
        calculator.sequence_allele_limits();
    max_bases = limits.max_bases;
    max_alignments = limits.max_alignments;
    clamp = calculator.read_clamp();
    calculator.set_counted_fetches(false);
    // What each site's span summary says of it on its own.
    vector<Alone> alone(snarls.size());
#pragma omp parallel for schedule(dynamic, 64)
    for (size_t i = 0; i < snarls.size(); ++i) {
        alone[i] = measure(parts, splicer, *snarls[i]);
    }

    // The runs of several sites that are tested. Each site is in at most one.
    const vector<Run> tested = find_runs(parts, snarls, alone);
    const size_t none = std::numeric_limits<size_t>::max();
    vector<size_t> run_of(snarls.size(), none);
    for (size_t r = 0; r < tested.size(); ++r) {
        for (const size_t i : tested[r].members) {
            run_of[i] = r;
        }
    }
    // The work: each tested run, then, where it is not treated, its members that can disagree
    // on their own, one after another; and each site in no tested run that can disagree on its
    // own. They are taken in the order of the lowest node ID of a run's first bound, and of a
    // site's start bound, so that work on neighbouring sites is done together and finds their
    // reads cached.
    const vector<Work> work = order_work(parts, snarls, alone, tested, run_of);
    vector<SiteProposals> proposed = treat_all(parts, splicer, snarls, alone, tested, work, build);
    calculator.set_counted_fetches(true);
    edit_sites_on.clear();
    return proposed;
}

size_t ReadConsensusStep::run(const Parts& parts) {
    counted = ReadConsensusCounts();
    changed.clear();
    if (!options.enabled || parts.linker == nullptr || !parts.linker->enabled()) {
        return 0;
    }
    // The strands are those of the phase as it is now. The splicer reads the render phases.
    parts.phase_table->freeze_for_render(true);
    AlleleSplicer splicer(*parts.graph, *parts.sites, *parts.phase_table);
    splicer.index_before_hand_off(*parts.staged_sites);

    const vector<StagedSite*> snarls = phased_snarls(parts);
    vector<SiteProposals> proposed = propose(parts, splicer, snarls, [&](SiteProposals& run) {
        build_site(parts, splicer, snarls, options.consensus.aligner, run);
    });

    // The record keys of the sites that a run made one site takes the place of.
    unordered_set<size_t> absorbed;
    const size_t filed = file_runs(parts, snarls, proposed, absorbed);

    // Remove what the merged sites take the place of, which can be a site that gained an allele
    // or was made of a run itself. This moves the staged sites, so nothing above is read after
    // it.
    remove_absorbed(parts, absorbed);
    counted.sites_changed = changed.size();

    // The phase is frozen again before the render, once it is final.
    parts.phase_table->freeze_for_render(false);
    return filed;
}

void ReadConsensusStep::count_called(const Parts& parts) {
    counted.sites_called = 0;
    if (changed.empty()) {
        return;
    }
    const unordered_map<size_t, StagedSite*> by_key = parts.staged_sites->by_key();
    for (const size_t key : changed) {
        const auto found = by_key.find(key);
        if (found == by_key.end() || found->second->dropped) {
            continue;
        }
        const StagedSite& site = *found->second;
        const vector<int> genotype = parts.linker->chosen_genotype(site);
        counted.sites_called += std::ranges::any_of(genotype, [&](int allele) {
            return site.is_consensus_allele(allele);
        }) ? 1 : 0;
    }
}

void ReadConsensusStep::report(ostream& out) const {
    out << "[vg call] read consensus: " << counted.sites << " phased snarls, " << counted.tested
        << " tested, " << counted.candidate_strands << " candidate strands, "
        << counted.runs_treated << " runs treated, " << counted.runs_merged
        << " of them made one site, " << counted.sites_changed
        << " sites gained an allele or were made of a run, " << counted.sites_called
        << " of them called with a consensus allele; consensus alleles: " << counted.threaded
        << " as a walk with changes, " << counted.unspelled
        << " as bases where a strand has no walk across the site; left alone: " << counted.over_cap
        << " snarls over a limit of the scorer" << endl;
}

}
