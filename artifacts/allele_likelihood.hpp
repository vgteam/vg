#ifndef VG_ALLELE_LIKELIHOOD_HPP_INCLUDED
#define VG_ALLELE_LIKELIHOOD_HPP_INCLUDED

/** \file allele_likelihood.hpp
 *
 * The read-by-allele likelihood matrix of one site, and the code that builds it
 * from the reads' existing alignments to the graph.
 *
 * Each entry says how well one read fits one candidate allele. The read-likelihood
 * genotyper combines these entries into a likelihood for each genotype. The model
 * is described in artifacts/doc/read-likelihood-direct-genotyping.md.
 */

#include <atomic>
#include <cmath>
#include <cstdint>
#include <functional>
#include <mutex>
#include <optional>
#include <string>
#include <unordered_map>
#include <unordered_set>
#include <utility>
#include <vector>

#include <vg/vg.pb.h>

#include "allele_read_likelihoods.hpp"
#include "materialized_site.hpp"
#include "site_read_source.hpp"
#include "site_values.hpp"
#include "anchor_pins.hpp"
#include "read_phasing.hpp"
#include "../src/alignment_scorer.hpp"
#include "../src/handle.hpp"
#include "../src/snarls.hpp"

namespace vg {

using namespace std;

/**
 * The tuning of a `GraphAlignedAlleleLikelihoodCalculator`.
 *
 * It is at namespace scope rather than nested in the calculator, so that its default member
 * initializers can be used in a defaulted argument.
 */
struct AlleleLikelihoodParams {
    /**
     * The nats added to a read's log-likelihood for each gap in which the read has bases the
     * allele lacks.
     *
     * A positive value makes extra read bases count against an allele less than missing ones. It
     * is applied after the integer alignment score is converted to nats, so it can be fractional.
     */
    double insertion_gap_nats = 0.0;

    /**
     * The rate at which a read shows an insertion that the sequence it was read from lacks, per
     * base of the repeat tract it shows it in.
     *
     * An allele whose step sequences differ from its walk by one indel, as an off-panel indel's do,
     * is scored with this rate and `indel_deletion_rate`. A read covering the indel's tract and a
     * base on each side counts for or against the allele by these rates, and any other read for
     * neither (see `observe_indel`). The rates are those of short reads. A long read's evidence is
     * bounded by the mismapping floor before it is by them, except in long homopolymers.
     */
    double indel_insertion_rate = 2.8e-5;
    /// The rate at which a read shows a deletion that the sequence it was read from lacks, per
    /// base of the repeat tract it shows it in (see `indel_insertion_rate`).
    double indel_deletion_rate = 1.3e-5;

    /// Choose each read's pairing with an allele by optimal pairing rather than greedy pairing
    /// (see `GraphAlignedAlleleLikelihoodCalculator`).
    bool optimal_pairing = false;

    /**
     * The floor on the mismapping probability e_r.
     *
     * A read that fits allele A perfectly and allele B not at all lowers the likelihood of B by
     * at most -ln(e_r), so the floor limits how strongly one read can count against an allele.
     * MAPQ measures whether the read is at the right locus, and not whether its path through this
     * site is right, so the floor also stands for a well-mapped read that is misaligned locally.
     */
    double min_mismap_prob = 0.02;

    /**
     * The ceiling on e_r.
     *
     * It applies to reads with MAPQ 0 or close to it, and decides how much such a read still
     * counts. It must stay below 1, since at e_r = 1 the read's term is 0 under every genotype.
     */
    double max_mismap_prob = 0.95;

    /// Use the mismapping term.
    ///
    /// When false, every e_r is the floor, the closest the model can come to trusting every read
    /// fully while keeping the log finite.
    bool use_mismap_term = true;

    /// Weight each haplotype of a genotype by its share of the reads that can tell the genotype's
    /// alleles apart, from the sequence unique to its allele, rather than by a flat 1/|G| (see
    /// `AlleleReadLikelihoods::set_length_weights`).
    bool length_weighted_mixture = true;

    /// The weight of the depth term, ln P(N | G), or 0 to turn the term off.
    ///
    /// DR is computed either way.
    double depth_weight = 0.1;

    /// Count each read towards depth as 1 - e_r, the probability that it came from this locus,
    /// rather than as 1. The local rate is counted the same way.
    bool depth_effective_reads = true;

    /// The ploidy used for the depth rate when `compute` gets a region ploidy of 0 or less.
    ///
    /// If this is 0 or less too, the rate window is not measured.
    int depth_ploidy = 2;

    /// Collect the anchor evidence of each read, resolving its position while its alignment is
    /// available.
    bool collect_anchors = false;
    /// Where to count the position resolutions of this calculator, or null to not count them.
    ///
    /// It is not owned (see `AnchorParams::counters`).
    AnchorCounters* anchor_counters = nullptr;

    /// Keep each read's row of relative likelihoods for read phasing.
    ///
    /// Phasing needs only the rows, not the positions that `collect_anchors` also resolves.
    bool collect_read_phasing = false;

    /**
     * The most bases of a read that are aligned at a snarl with a sequence allele, an allele
     * that is given as a sequence between the snarl's bounds (see `add_sequence_allele`).
     *
     * A read that spans such a snarl is scored by aligning its bases between the bounds to each
     * allele's. A read with more bases than this between the bounds is scored as a read that
     * does not span the snarl. An allele can have any number of bases.
     */
    size_t sequence_allele_max_bases = 10000;

    /// The most alignments of a read to an allele that are made at one snarl with a sequence
    /// allele. Where the reads that span the snarl need more, its sequence alleles are not
    /// offered.
    size_t sequence_allele_max_alignments = 2000;

    /**
     * If not 0, the matrix of a snarl keeps a summary of the reads that span the snarl, and
     * the gaps the read with the `span_rank`-th longest has around each bound (see
     * `AlleleReadLikelihoods::SpanSummary`).
     */
    size_t span_rank = 0;

    /**
     * Optional second rank for primary multi-snarl run seeding (`run_start_gap`, `run_end_gap`).
     * When 0, `run_start_gap` and `run_end_gap` copy `start_gap` and `end_gap`.
     */
    size_t run_span_rank = 0;

    /// The most nats that one spanning read adds to `AlleleReadLikelihoods::SpanSummary::loss`:
    /// what its score between a snarl's bounds, under its best allele, is below that of a read
    /// an allele spells. 0 sums nothing.
    double span_loss_cap = 0.0;

    /// The most bases of the nodes that every walk takes before a snarl's start bound, and
    /// after its end bound, in which a spanning read's gaps count towards
    /// `AlleleReadLikelihoods::SpanSummary::start_gap` and `end_gap`.
    size_t span_gap_reach = 0;
};

/**
 * The reads of a first fetch, kept to answer later fetches inside its node ranges.
 *
 * The first fetch reads the source and keeps a copy of every read it delivers. A later fetch
 * whose node ranges all lie inside the first fetch's is answered from the copies, in the order
 * the first fetch delivered them, with the reads that touch its ranges, as the source would
 * answer it. Any other fetch reads the source again, and keeps nothing. So does every fetch
 * where the first fetch left out a read for having the name and start of an earlier one, since a
 * fetch of fewer nodes can then deliver a read the first one did not.
 */
class FirstFetchHold {
public:
    /// How the source is read: the node ranges, and what to do with each read. It returns
    /// whether it left out a read for having the name and start of an earlier one (see
    /// `SiteReadSource::for_each_read_uncounted`).
    using Fetch = function<bool(const vector<pair<nid_t, nid_t>>&,
                                const function<void(const SiteRead&)>&)>;

    /// Visit the reads touching `ranges`, from the kept reads or by `fetch`.
    void visit(const vector<pair<nid_t, nid_t>>& ranges, const Fetch& fetch,
               const function<void(const SiteRead&)>& iteratee);

private:
    bool filled = false;
    /// Whether the first fetch left out a repeated read.
    bool dropped = false;
    /// The merged node ranges of the first fetch.
    vector<pair<nid_t, nid_t>> held_ranges;
    vector<Alignment> reads;
};

/**
 * A calculator that makes the matrix of reads by alleles for a site.
 */
class AlleleLikelihoodCalculator {
public:
    virtual ~AlleleLikelihoodCalculator() = default;

    /**
     * Make the matrix for one site.
     *
     * Nothing in the matrix depends on the ploidy the site is then genotyped at. An allele with
     * step sequences is scored against them rather than against the nodes of its walk.
     *
     * At a snarl with a sequence allele, a read that spans the snarl from bound to bound is
     * scored on every allele by aligning its bases between the bounds to the allele's. A read
     * that does not span the snarl is scored on the other alleles as at any snarl, and fits each
     * sequence allele as well as the allele it fits best, so that it says nothing about the
     * sequence allele. Where the alignments would pass the limits of the parameters, no read can
     * be placed on a sequence allele, and the others are scored as at any snarl.
     *
     * @param site The site, whose alleles are in the order the caller will genotype them.
     * @param fallback_nodes Nodes to place the site's depth-rate window by, most preferred
     * first, when neither bound of the site is on a reference path.
     * @param region_ploidy The number of the sample's haplotypes in the region around the site.
     * The depth term divides the local read rate by it to get a rate per haplotype. It is the
     * site's own ploidy at a top-level site. At a nested site that only some of its parent's
     * alleles cross, it is more, since the reads counted near the site come from all of them.
     */
    virtual AlleleReadLikelihoods compute(const MaterializedSite& site,
                                          const vector<nid_t>& fallback_nodes,
                                          int region_ploidy) = 0;

    /// A read that spans a snarl from bound to bound.
    struct SpanningRead {
        /// The name of the read.
        string name;
        /// The number of bases the read has between the bounds.
        size_t length = 0;
        /// Whether the read was reverse-complemented to run the way the snarl's alleles do.
        bool is_reverse = false;
        /// Those bases, in upper case, read the way the snarl's alleles are. Empty where the read
        /// has more of them than `AlleleLikelihoodParams::sequence_allele_max_bases`.
        string bases;
    };

    /**
     * Return the reads that span the snarl `site` from bound to bound, sorted by name and then
     * by bases.
     *
     * A read spans the snarl as `compute` takes it to at a snarl with a sequence allele, and its
     * bases between the bounds are the ones `compute` aligns there. The reads are fetched as
     * `set_counted_fetches(false)` fetches them. The default returns none.
     */
    virtual vector<SpanningRead> spanning_reads(const MaterializedSite& /*site*/) const {
        return {};
    }

    /**
     * Set whether `compute` fetches a site's reads with `SiteReadSource::for_each_read`, as it
     * does at first, or with `for_each_read_uncounted`, which adds nothing to the source's
     * tallies of read starts or to its off-panel candidates.
     *
     * Not safe to call while a site is computed. The default does nothing.
     */
    virtual void set_counted_fetches(bool /*counted*/) {
        // A calculator that fetches no reads has nothing to set.
    }

    /**
     * Set whether this thread holds the reads of its first fetch (see `FirstFetchHold`). While
     * it does, a later fetch of node ranges inside the first fetch's is answered from them, and
     * any other fetch reads the source again. Turning it off lets them go. Unlike
     * `SiteReadSource::hold_reads`, which keeps the reads of a wide site's counted fetch for the
     * sites below it, this keeps the reads of any first fetch, and works with every source. It
     * is only for fetches that count nothing (`set_counted_fetches(false)`), since an answer
     * from it adds nothing to the source's tallies. Turn it off however the work ends, as a
     * scoped guard does. The default does nothing.
     */
    virtual void hold_first_fetch(bool /*on*/) const {
        // A calculator that fetches no reads holds none.
    }

    /// The limits of `compute` at a snarl with a sequence allele.
    struct SequenceAlleleLimits {
        /// The most bases between the bounds that are aligned
        /// (`AlleleLikelihoodParams::sequence_allele_max_bases`).
        size_t max_bases = 0;
        /// The most alignments of a read to an allele that are made at one snarl
        /// (`AlleleLikelihoodParams::sequence_allele_max_alignments`).
        size_t max_alignments = 0;
    };

    /// Get the limits of `compute` at a snarl with a sequence allele. The default, for a
    /// calculator that aligns no read to a sequence allele, is 0 for both.
    virtual SequenceAlleleLimits sequence_allele_limits() const { return {}; }

    /**
     * Return the ln-likelihood score of a read that has `bases` between the bounds of a snarl
     * against an allele that has `sequence` there, as `compute` scores a spanning read at a
     * snarl with a sequence allele, without the read's score on the bound nodes. The default,
     * for a calculator that aligns no read to a sequence, is nothing.
     *
     * @param at_least If given, the score need not be found where it is below this.
     * @return Nothing if the two cannot be aligned within the aligner's limits, and -inf if
     * the score is known to be below `at_least`.
     */
    virtual optional<double> sequence_nats(const string& /*bases*/, const string& /*sequence*/,
                                           optional<double> /*at_least*/ = std::nullopt) const {
        return std::nullopt;
    }

    /// Return the most nats by which one read can favour one allele over another: the least
    /// chance that a read is mismapped bounds its say. The default is 0.
    virtual double read_clamp() const { return 0.0; }
};

/**
 * A calculator that scores each read against each allele from the read's existing alignment to
 * the graph, rather than by aligning the read to each allele again.
 *
 * ## Pairings
 *
 * A read's placement and an allele are both sequences of node visits. A read is scored against
 * an allele through a *pairing* of the two sequences, in order. Each read visit inside the site
 * is either paired with an allele visit or left unpaired. The pairing's score is the sum of these
 * parts:
 *
 *   - A read visit paired with the same allele visit scores the read's own edits in that node.
 *   - A read visit that the allele never makes, paired with an allele visit that the read never
 *     makes, is a substitution. The read's bases in its node are compared one by one with the
 *     allele node's sequence, from the first base of each, plus a gap for the difference in
 *     length.
 *   - A run of read visits left unpaired is an insertion, and a run of allele visits skipped
 *     between two pairs is a deletion, each scored as one gap. A read visit with no bases, where
 *     the read deletes its whole node, adds nothing when left unpaired and does not break a run.
 *
 * Allele visits before the read's first same-visit pair, or after its last pair, lie outside the
 * read and score nothing. Before that first same-visit pair, each unpaired read visit is a gap of
 * its own, since there is no pair yet for an insertion to extend from.
 *
 * Every read base inside the site is scored under every allele. So all alleles are scored over
 * the same read bases, the read's *scoring window*, and differ only in how well they explain
 * them.
 *
 * ## Two ways to choose the pairing
 *
 *   - *Greedy pairing* (`score_by_greedy_pairing`, the default) makes one pass along the read's
 *     visits. Each is paired with the next occurrence of the same visit in the allele after the
 *     last pair, and a pair is never revised.
 *   - *Optimal pairing* (`score_by_optimal_pairing`) finds the highest-scoring pairing that the
 *     rules above allow, by dynamic programming over the two sequences. At large sites the search
 *     is restricted to a band.
 *
 * Both score the pairing they find by the rules above. Inside a node that the read and the allele
 * share, both use the mapper's edits and neither aligns bases again.
 */
class GraphAlignedAlleleLikelihoodCalculator : public AlleleLikelihoodCalculator {
public:

    using Params = AlleleLikelihoodParams;

    /**
     * Make a calculator that scores the reads of `read_source` on `graph`.
     *
     * The two scorers have different log bases. That does not matter, because each row is divided
     * by its own maximum, and a row is scored by one scorer only.
     *
     * @param qual_scorer Scores reads that have base qualities, charging each mismatch at its
     * base quality.
     * @param plain_scorer Scores reads without base qualities, such as reads from a GAF file with
     * no quality column.
     */
    GraphAlignedAlleleLikelihoodCalculator(const PathHandleGraph& graph,
                                           const SiteReadSource& read_source,
                                           const EditAlignmentScorer& qual_scorer,
                                           const EditAlignmentScorer& plain_scorer,
                                           const Params& params = Params());

    AlleleReadLikelihoods compute(const MaterializedSite& site,
                                  const vector<nid_t>& fallback_nodes,
                                  int region_ploidy) override;

    vector<SpanningRead> spanning_reads(const MaterializedSite& site) const override;

    void set_counted_fetches(bool counted) override { counted_fetches = counted; }

    void hold_first_fetch(bool on) const override;

    optional<double> sequence_nats(const string& bases, const string& sequence,
                                   optional<double> at_least = std::nullopt) const override;

    double read_clamp() const override { return -std::log(params.min_mismap_prob); }

    SequenceAlleleLimits sequence_allele_limits() const override {
        return {params.sequence_allele_max_bases, params.sequence_allele_max_alignments};
    }

    /**
     * Place rate windows on reference paths.
     *
     * Until this is called, windows are blocks of node IDs (see `local_read_stats`).
     *
     * @param position_graph The graph the calculator was built on, or a view of it with the same
     * nodes.
     * @param reference_paths The reference paths of `position_graph` to place windows on.
     */
    void set_rate_reference(const PathPositionHandleGraph* position_graph,
                            const vector<path_handle_t>& reference_paths);

    /// Get the number of sites whose rate window fell back to a block of node IDs.
    size_t rate_id_fallbacks() const {
        return id_fallbacks.load();
    }

    /// The width, in bp of reference, of a rate-window bucket. A window is three buckets.
    static const int64_t RATE_BUCKET = 16384;

    /// The width, in node IDs, of the fallback rate window.
    static const nid_t RATE_ID_WINDOW = 4096;

protected:

    /// One visit of an allele to a node, with its sequence.
    struct AlleleStep {
        nid_t node_id;
        bool backward;
        string sequence;
        /// Whether `sequence` is the allele's own step sequence and differs from the node's (see
        /// `StepSequences`).
        ///
        /// A read's visit to the node is then scored against it, and not against the node through
        /// the read's alignment (see `score_shared_node`).
        bool own_sequence = false;
    };

    /// One visit of a read to a node inside the site, tied back to its mapping.
    struct ReadStep {
        nid_t node_id;
        bool backward;
        /// The offset in the read sequence at which this mapping's bases start.
        size_t read_offset;
        /// The number of read bases this mapping consumes.
        size_t read_length;
        const Mapping* mapping;
        /// The index of `mapping` in the path of the alignment the step was taken from.
        int64_t mapping_index;
    };

    /// A record of how the alleles of a site inside nodes change the one walk they all take.
    struct WalkChanges;

    /// The two pins of a site, where the anchors place each read in the site's bounds.
    struct SitePins;

    /// A table of the alleles of one site, as node visits with sequences, ready for scoring reads.
    struct SiteAlleles;

    /// The two boundary nodes of a snarl, as its alleles read them.
    struct SnarlBounds;

    /// The bases of each allele between the bounds of a snarl that has a sequence allele.
    struct SequenceAlleles;

    /// Visit the reads on the nodes of `ranges`, counted or not as `set_counted_fetches` set.
    void visit_reads(const vector<pair<nid_t, nid_t>>& ranges,
                     const function<void(const SiteRead&)>& iteratee) const;

    /// A dynamic-programming grid that finds the optimal pairing of the visits of one read with
    /// those of one allele.
    class PairingGrid;

    /// Return the node visits of an allele with their sequences, which are its step sequences
    /// `own` when not null, or else its nodes'.
    vector<AlleleStep> get_allele_steps(const Traversal& walk,
                                        const StepSequences* own = nullptr) const;

    /// Return the number of bases spelled by the steps [from, to) of an allele.
    static size_t spelled_length(const vector<AlleleStep>& steps, size_t from, size_t to);

    /**
     * Find the visits of a read inside the site, in read order.
     *
     * A read that fails to place on some allele is kept, since that is evidence against the
     * allele.
     *
     * @return False if the read cannot tell the alleles apart, because it lies within one
     * boundary node, which every allele shares.
     */
    bool get_read_steps(const SiteRead& read, const unordered_set<nid_t>& site_nodes,
                        const unordered_set<nid_t>& boundary_nodes,
                        vector<ReadStep>& steps_out) const;

    /**
     * Return whether the read traverses the site against the direction the alleles read in.
     *
     * Such a read must be reverse-complemented before being compared to the alleles. We decide by
     * a vote over the nodes in `allele_orientations`, the nodes every allele visits in the same
     * orientation. A tie leaves the read as it is.
     */
    bool read_is_reverse_of_alleles(const vector<ReadStep>& read_steps,
                                    const unordered_map<nid_t, bool>& allele_orientations) const;

    /**
     * Return the alignment of a read in the direction the alleles read in, or null if the read
     * cannot tell the alleles apart.
     *
     * @param read_steps Gets the read's visits inside the site, in that direction.
     * @param flipped Holds the flipped alignment of a read that needs flipping.
     * @param own_steps If given, gets the read's visits in its own alignment when the read is
     * flipped, and is left alone otherwise.
     */
    const Alignment* orient_read(const SiteRead& read, const unordered_set<nid_t>& site_nodes,
                                 const unordered_set<nid_t>& boundary_nodes,
                                 const SiteAlleles& alleles, vector<ReadStep>& read_steps,
                                 Alignment& flipped,
                                 vector<ReadStep>* own_steps = nullptr) const;

    /**
     * Score the read's own edits on a node the read and the allele share.
     *
     * Where `allele_step` has its own sequence, the read's bases are compared with that sequence
     * instead of with the node's. Each aligned base of the read is compared with the base of the
     * step sequence at the same offset in the node, and each gap of the alignment is charged as
     * it is. The offsets are the node's, so a step sequence that changes the node's length is
     * compared correctly only up to the change.
     *
     * @param nat_adjust Gets real-valued corrections added to it, which the integer score cannot
     * carry. The caller adds it after converting the score to nats.
     */
    int32_t score_shared_node(const Alignment& aln, const ReadStep& step,
                              const EditAlignmentScorer& read_scorer, double& nat_adjust,
                              const AlleleStep* allele_step = nullptr) const;

    /// Score `length` of the read's own bases, from `read_offset`, against as many allele bases,
    /// from `allele_offset`, base by base, charging each mismatch at its own base quality.
    int32_t score_substitution(const Alignment& aln, size_t read_offset, size_t length,
                               const string& allele_bases, size_t allele_offset,
                               const EditAlignmentScorer& read_scorer) const;

    /**
     * Score pairing a read visit with a different allele visit, as a substitution.
     *
     * @param nat_adjust Gets `insertion_gap_nats` added to it if the read has more bases.
     */
    int32_t score_node_substitution(const Alignment& aln, const ReadStep& read_step,
                                    const AlleleStep& allele_step,
                                    const EditAlignmentScorer& read_scorer,
                                    double& nat_adjust) const;

    /// The parts of scoring a read against an allele that depend on the read alone.
    struct ReadScratch {
        /// The score of the read's own edits on the node of each read step.
        vector<int32_t> own;
        /// The real-valued nats of each read step that its score in `own` cannot carry.
        vector<double> own_nats;
        /// The read's visits as step keys, sorted for binary search.
        vector<int64_t> keys;
    };

    /// Fill `scratch` for one read.
    void prepare_read_scratch(const Alignment& aln, const vector<ReadStep>& read_steps,
                              const EditAlignmentScorer& read_scorer,
                              ReadScratch& scratch) const;

    /// Return the allele's visits as step keys, sorted for binary search.
    static vector<int64_t> sorted_allele_keys(const vector<AlleleStep>& allele_steps);

    /// The positions at which each step key occurs in an allele, in ascending order.
    using AlleleStepPositions = unordered_map<int64_t, vector<uint32_t>>;

    /// Return where each step key occurs in the allele, for greedy pairing.
    static AlleleStepPositions index_allele_steps(const vector<AlleleStep>& allele_steps);

    /**
     * Score one read against one allele by greedy pairing.
     *
     * @pre The allele has at least one step.
     * @param nat_adjust Gets real-valued corrections added to it (see `score_shared_node`).
     */
    int32_t score_by_greedy_pairing(const Alignment& aln,
                                    const vector<ReadStep>& read_steps,
                                    const vector<AlleleStep>& allele_steps,
                                    const AlleleStepPositions& allele_positions,
                                    const EditAlignmentScorer& read_scorer,
                                    double& nat_adjust) const;

    /**
     * Score one read against one allele by optimal pairing.
     *
     * @pre The allele has at least one step.
     * @param nat_adjust Gets real-valued corrections added to it (see `score_shared_node`).
     */
    int32_t score_by_optimal_pairing(const Alignment& aln, const vector<ReadStep>& read_steps,
                                     const vector<AlleleStep>& allele_steps,
                                     const ReadScratch& scratch,
                                     const vector<int64_t>& allele_keys,
                                     const EditAlignmentScorer& read_scorer,
                                     double& nat_adjust) const;

    /// The bases of each allele that a read placed through one of the site's bounds is compared
    /// on, in the read's direction (see `shift_equivalent_classes`).
    struct EndPieces;

    /**
     * Group the alleles that the read cannot tell apart by its bases past a bound.
     *
     * A read that enters the site through one bound places all its bases before that bound
     * the same way under every allele. Its bases after it are the allele's bases past the
     * bound followed by the graph sequence along the read's own path beyond the site, with the
     * read's end free. Two alleles whose such sequences agree over as many bases as the read has
     * there, or as its alignment covers there if that is more, explain the read's bases
     * identically, so they belong to one class. The same holds
     * for the bases before the bound a read leaves through. A read with bases outside the shared
     * region on both sides, as one spanning a repeat tract, joins no two alleles that differ.
     * An allele that spells a bound node differently from the graph joins no other on that side.
     *
     * Where a read's alignment ends in a soft clip on the side of the comparison, the clip could
     * start elsewhere under another allele, so two alleles that first differ at base i of the
     * comparison are still joined if the read's aligned bases there, counted in graph bases, end
     * no more than the alleles' length difference d after i, the graph bases the alignment
     * covers there spell one of the two alleles followed by the read's path, and each covered
     * base from i on repeats the covered base d before it. Two alleles neither of which the read
     * follows are not joined this way, but may meet through the allele it follows. A difference
     * inside the clip tells no alleles apart. The clip is read from the end of the read's whole
     * alignment, beyond the site or not: a terminal edit that adds read bases without covering
     * graph bases is a clip, so a terminal insertion counts as one, since vg writes the two
     * alike.
     *
     * @param aln The read's own alignment, in its own direction.
     * @param steps The read's visits to the site in that alignment.
     * @param flipped Whether the read runs against the alleles' direction.
     * @param pieces Each allele's bases past the site's bounds.
     * @return For each allele, the index of one allele of its class, the same for every allele
     * of the class.
     */
    vector<size_t> shift_equivalent_classes(const Alignment& aln, const vector<ReadStep>& steps,
                                            bool flipped, const EndPieces& pieces) const;

    /// Return the mismapping probability e_r of a read, before clamping.
    double mismap_probability(const Alignment& aln) const;

    /**
     * Score the read whose record is `aln` against each allele of `alleles` that the read is
     * aligned to (`CandidateAlleles::realigned`), by that alignment, in place of its entry of
     * `row`, and against every other allele by its record, as `row` has it.
     *
     * Every entry then covers the same bases of the read: those from the first to the last that
     * the record puts on `site_nodes` or an alignment puts on the site with its bound nodes. An
     * entry is scored on the bases it did not cover by the record's own edits, or by the
     * alignment's. Bases an alignment leaves unaligned at an end are charged as the insertion
     * the alignment writes them as. A read with more than one record, or one alignment, uses
     * none.
     *
     * @return The lowest mapping quality of the alignments used, or nothing where none was.
     */
    optional<int32_t> score_realigned(const Alignment& aln, const unordered_set<nid_t>& site_nodes,
                                      const CandidateAlleles& alleles,
                                      const EditAlignmentScorer& read_scorer,
                                      vector<double>& row) const;

    /// Fill `row` with the ln-likelihood of a read under each allele, or -inf for an allele that
    /// cannot place it.
    void score_row(const Alignment& aln, const vector<ReadStep>& read_steps,
                   const EditAlignmentScorer& read_scorer, const SiteAlleles& alleles,
                   ReadScratch& scratch, vector<double>& row) const;

    /// What a read that spans a snarl has between its bounds: the part of its score that needs no
    /// alignment, and the bases that do.
    struct SpannedBases {
        /// The read's bases between the bounds, in upper case.
        string bases;
        /// The read's score on the two boundary nodes, in nats.
        double boundary = 0.0;
    };

    /// Return what a read that spans a snarl with a sequence allele has between the bounds, or
    /// nothing if it has more bases there than `sequence_allele_max_bases`.
    optional<SpannedBases> spanned_bases(const Alignment& aln, const vector<ReadStep>& read_steps,
                                         const EditAlignmentScorer& read_scorer) const;

    /**
     * Fill `row` with the ln-likelihood under each allele of a read that spans a snarl with a
     * sequence allele, by aligning the read's bases between the snarl's bounds to each allele's.
     *
     * The read's bases between the bounds are those after its last base on the start bound's
     * node and before its first base on the end bound's, with any bases it inserts there. Each
     * allele's entry is the read's score on the two boundary nodes, from its own alignment, plus
     * the score of the best global alignment of the read's bases between the bounds to the
     * allele's, in nats, plus `insertion_gap_nats` for each gap of read bases in that alignment.
     *
     * The alignment is scored as `plain_scorer` scores a read's alignment to a walk: a matched
     * base scores `match`, a mismatched one `-mismatch`, and a gap of n bases
     * `-(gap_open + (n - 1) * gap_extension)`. With m matched bases, x mismatched, and the gaps
     * G, between a read of r bases and an allele of a, 2m + 2x + (bases in gaps) = r + a, so the
     * score is `(match * (r + a) - cost) / 2`, where the cost is `2 * (match + mismatch)` for
     * each mismatch and `2 * (gap_open - gap_extension) + (2 * gap_extension + match) * n` for
     * each gap. The string aligner finds the alignment of least such cost, which is the one of
     * the highest score.
     *
     * The work is in two parts, so that the alignments can be made after the reads are
     * fetched: `spanned_bases` takes what the read has between the bounds, and `score_spanned`
     * aligns it.
     *
     * @param spanned The read's bases between the bounds.
     * @param sequences The alleles.
     * @param row Set to the ln-likelihood of the read under each allele.
     * @return False, leaving `row` as it was, if an alignment is not found within the aligner's
     * limits.
     */
    bool score_spanned(const SpannedBases& spanned, const SequenceAlleles& sequences,
                       vector<double>& row) const;

    /// The statistics of the reads that begin in a rate window.
    struct WindowReadStats {
        /// The number of reads that begin on a reference node in the window, per base of
        /// reference in the window.
        ///
        /// Each read counts as 1 - e_r when `depth_effective_reads` is set. The rate is per base,
        /// not per haplotype. It is 0 if no read begins in the window, which turns the depth term
        /// off.
        double start_rate = 0.0;
        /// The mean length of the reads that begin in the window.
        double mean_read_length = 0.0;
    };

    /**
     * Return the statistics of the reads in the rate window of a site.
     *
     * The window is placed on reference coordinates, so that renumbering the graph's nodes does
     * not change it. The reference path is cut into buckets of RATE_BUCKET bp. A site falls in the
     * bucket holding the reference position of its start bound, or of its end bound, or failing
     * both of the nearest ancestor with a bound on a reference path. Its window is that bucket and
     * one bucket on each side. Only reference nodes count, in the numerator and the denominator
     * alike. An off-reference node has no position to place it in a window, and counting its
     * length without its reads, or its reads without its length, would bias the rate.
     *
     * Without reference positions (see `set_rate_reference`), or for a site with no reference
     * bound in its ancestry, the window is the block of RATE_ID_WINDOW consecutive node IDs
     * holding the site's lowest node ID. That does depend on the numbering, and such sites are
     * counted in `rate_id_fallbacks`.
     *
     * The depth term's lambda = rate * (L + R - 1) counts the reads whose start position places
     * them over an interval of length L, so the rate must count read starts, and not reads that
     * overlap the window. R should be the mean length of all reads, and not of the reads at a
     * site, because a long read overlaps more sites. Counting only the reads that begin in the
     * window gives both.
     *
     * The window is fixed, rather than taken from the read source's fetch window, so that DR and
     * the depth term do not depend on how the reads were supplied. It is computed once and shared
     * by the sites in it.
     */
    WindowReadStats local_read_stats(const MaterializedSite& site,
                                     const vector<nid_t>& fallback_nodes,
                                     const vector<pair<nid_t, nid_t>>& site_ranges) const;

    /// Return the statistics of the reads in the node-ID fallback window of a site (see
    /// `local_read_stats`).
    WindowReadStats id_window_read_stats(const vector<pair<nid_t, nid_t>>& site_ranges) const;

    /// The counts of the reads that begin on a set of nodes, and the nodes' total length.
    ///
    /// Windows add up the counts of their buckets before dividing.
    struct StartCounts {
        /// The number of reads, each counted as 1 - e_r when `depth_effective_reads` is set, and
        /// as 1 otherwise.
        double reads = 0.0;
        /// The total length of the reads.
        double length_total = 0.0;
        /// The number of reads whose length is in `length_total`.
        size_t length_count = 0;
        /// The total length of the nodes.
        size_t bp = 0;
        /// Add another set of counts to these.
        void add(const StartCounts& other) {
            reads += other.reads;
            length_total += other.length_total;
            length_count += other.length_count;
            bp += other.bp;
        }
        /// Return the statistics of a window with these counts.
        WindowReadStats stats() const;
    };

    /// Count the reads that begin on the given nodes, whose total length is `bp`.
    StartCounts count_starts(const vector<nid_t>& nodes, size_t bp) const;

    /// Return the counts for one reference bucket, computing them only once.
    StartCounts bucket_counts(size_t path_index, int64_t bucket) const;

    /**
     * Find the reference path index and position that place `site` in a rate window.
     *
     * The position is that of one of the site's bounds on a reference path, or else of the first
     * of `fallback_nodes` on one.
     *
     * @return False if there is no such position.
     */
    bool rate_position(const MaterializedSite& site, const vector<nid_t>& fallback_nodes,
                       size_t& path_index, int64_t& position) const;

    const PathHandleGraph& graph;

private:
    const SiteReadSource& read_source;
    /// Whether `compute` fetches reads with `SiteReadSource::for_each_read`.
    bool counted_fetches = true;
    /// The statistics of each node-ID fallback window, by window index.
    mutable unordered_map<size_t, WindowReadStats> window_rate;
    /// The counts of each reference bucket, by reference path index and bucket.
    ///
    /// Each bucket is counted once, although three windows use it.
    mutable unordered_map<pair<size_t, int64_t>, StartCounts> ref_bucket_counts;
    /// The statistics of the rate window centred on each reference bucket, by reference path
    /// index and bucket.
    mutable unordered_map<pair<size_t, int64_t>, WindowReadStats> ref_window_rate;
    /// Guards `window_rate`, `ref_bucket_counts` and `ref_window_rate`.
    mutable std::mutex window_bp_mutex;
    const PathPositionHandleGraph* rate_graph = nullptr;
    vector<path_handle_t> rate_paths;
    mutable std::atomic<size_t> id_fallbacks{0};
    const EditAlignmentScorer& qual_scorer;
    const EditAlignmentScorer& plain_scorer;
    Params params;
};

}

#endif
