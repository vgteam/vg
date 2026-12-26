#ifndef VG_ALLELE_READ_LIKELIHOODS_HPP_INCLUDED
#define VG_ALLELE_READ_LIKELIHOODS_HPP_INCLUDED

/** \file allele_read_likelihoods.hpp
 *
 * The read-by-allele matrix of one site, its builder, and the likelihood of a genotype computed
 * from it. Nothing here looks at the graph.
 */

#include <cstdint>
#include <memory>
#include <string>
#include <tuple>
#include <utility>
#include <vector>

#include <vg/vg.pb.h>

#include "anchor_pins.hpp"
#include "read_phasing.hpp"

namespace vg {

using namespace std;

/**
 * A record of the reads seen at a site and of how many reads each of its genotypes predicts.
 *
 * A genotype G predicts lambda_G = rate * sum_{h in G} (T_h + R - 1) reads, where T_h is the
 * length of allele h without the site's two boundary nodes and R is the read length. A copy kept
 * after the matrix is gone can still give DR for a genotype other than the call.
 */
struct DepthContext {
    /// T_h for each allele, in matrix column order.
    ///
    /// An allele past the end, or a negative marker, has T_h = 0.
    vector<size_t> lengths;
    /// The read starts per base per haplotype near the site.
    double rate = 0.0;
    /// The read length R.
    double read_length = 0.0;
    /// The read count N seen at the site, which need not be a whole number.
    double observed = 0.0;

    /// Return lambda_G, the number of reads the genotype predicts.
    double expected_reads(const vector<int>& genotype) const;

    /// Return N / lambda_G, or -1 where lambda_G is 0.
    double ratio(const vector<int>& genotype) const;
};

/**
 * A matrix of the relative likelihood of each read of one site under each of its alleles.
 *
 * Each row belongs to a read and is divided by its own maximum, so every entry is in [0, 1] and
 * the read's best allele scores 1. The alignment score gives ln P(read | allele) only up to a
 * constant that differs between reads, and dividing by the row maximum removes that constant. It
 * also puts every row on the scale of the mismapping term, whose background likelihood is then 1,
 * and lets rows from scorers with different log bases share one matrix.
 *
 * The values can be used to compare genotypes, to choose one, to compute GQ, or to form a
 * posterior. They are not calibrated absolute probabilities.
 */
class AlleleReadLikelihoods {
public:

    AlleleReadLikelihoods() = default;

    /// Get the number of reads, which is the number of rows.
    size_t num_reads() const { return n_reads; }
    /// Get the number of alleles, which is the number of columns.
    size_t num_alleles() const { return n_alleles; }

    /**
     * Get the likelihood of read r under allele a, relative to the best allele of read r.
     *
     * It is 0 where allele a fits the read so much worse than the best that the ratio
     * underflows. It is also 0 where allele a has no node visits, and so cannot place the read.
     */
    double rel(size_t r, size_t a) const;

    /// Get the mismapping probability e_r of read r, from its MAPQ, clamped inside (0, 1).
    double mismap_prob(size_t r) const;

    /**
     * Get the best ln-likelihood of read r at this site, in nats, which its row was divided by.
     *
     * The genotype likelihood does not use it. It is written as the BL output field.
     */
    double best_ln_likelihood(size_t r) const;

    /**
     * Weight the mixture by length in place of a flat 1/|G|, and set R.
     *
     * Each haplotype of a genotype is weighted by the number of start positions from which a read
     * of length R overlaps a stretch of length X:
     *
     *     w_h = (X_h + R - 1) / sum_{h' in G} (X_h' + R - 1)
     *
     * X_h is the unique length U_h from `set_unique_lengths`, which the calculator gives every
     * matrix. Without unique lengths it is the full length L_h of the allele, from `lengths`.
     *
     * R should be the mean length of reads in the neighbourhood rather than of the reads at this
     * site, since a long read overlaps more sites and so is over-represented at each. An empty
     * `lengths` or a zero R gives the flat 1/|G|.
     *
     * @param lengths The length L_h of each allele.
     * @param read_length The mean read length R.
     */
    void set_length_weights(vector<size_t> lengths, double read_length) {
        this->allele_lengths = std::move(lengths);
        this->mean_read_length = read_length;
    }

    /**
     * Weight the mixture by the sequence unique to each allele (see `set_length_weights`).
     *
     * Reads that lie in sequence both alleles share fit both equally and cannot change a genotype
     * comparison. So the weight uses U_h, the total length of the nodes that the allele of
     * haplotype h visits and the other allele of the genotype does not, in either orientation.
     *
     * @param lengths U_h for each allele against each other allele, as `lengths[a][b]`.
     */
    void set_unique_lengths(vector<vector<size_t>> lengths) {
        this->unique_lengths = std::move(lengths);
    }

    /**
     * Set up the depth term, which asks whether genotype G predicts the number of reads seen, N.
     *
     * The term is w * ln Poisson(N ; lambda_G) - ln Z_w(lambda_G), where Z_w(lambda) normalises
     * Poisson(n ; lambda)^w over n >= 0 (see `genotype_likelihood`), and
     *
     *     lambda_G = rate * sum_{h in G} (T_h + R - 1)
     *
     * The term is off unless `weight` is positive.
     *
     * @param lengths T_h for each allele, its length without the site's two boundary nodes, since
     * a read inside a boundary node is not a row of this matrix.
     * @param rate Read starts per base per haplotype near the site.
     * @param read_length R.
     * @param effective_count Whether N counts each read as 1 - e_r. `rate` must count reads the
     * same way.
     */
    void set_depth_context(vector<size_t> lengths, double rate, double read_length,
                           double weight, bool effective_count = true) {
        this->depth.lengths = std::move(lengths);
        this->depth.rate = rate;
        this->depth.read_length = read_length;
        this->depth_weight = weight;
        this->depth_effective = effective_count;
        count_observed();
    }

    /// Return whether the depth term is on.
    bool uses_depth_term() const {
        return depth_weight > 0.0 && depth.rate > 0.0 && !depth.lengths.empty();
    }

    /// Return the expected number of reads at this site under the genotype, lambda_G.
    double expected_reads(const vector<int>& genotype) const {
        return depth.expected_reads(genotype);
    }

    /// Return the depth term of `genotype` in `genotype_likelihood`, or 0 when the term is off.
    double depth_term(const vector<int>& genotype) const;

    /// Return whether `set_depth_context` has supplied traversal lengths.
    bool has_depth_context() const { return !depth.lengths.empty(); }

    /// Get the depth context, with N as `observed_reads` gives it.
    const DepthContext& depth_context() const { return depth; }

    /**
     * Return the read count N that the depth term compares with lambda_G.
     *
     * N is sum_r (1 - e_r) with `effective_count`, and the number of rows otherwise. Since N need
     * not be a whole number, the depth term treats it with a continuous analogue of the Poisson
     * distribution over read counts n >= 0, using lgamma in place of ln n!.
     */
    double observed_reads() const { return depth.observed; }

    /// Get the length T_h of an allele without the site's boundary nodes, or 0 if the depth
    /// context was not set or the index is out of range.
    size_t traversal_length(size_t allele) const {
        return allele < depth.lengths.size() ? depth.lengths[allele] : 0;
    }

    /**
     * Return the observed over the expected read count, N / lambda_G, for the given genotype.
     *
     * It is -1 where lambda_G is 0, as it is when no read begins in the rate window. It is written
     * as the DR output field whether or not the depth term is on.
     */
    double depth_ratio(const vector<int>& genotype) const { return depth.ratio(genotype); }

    /// Get the mean read length R of the mixture weights, which is also copied into the
    /// evidence kept for read phasing and anchors.
    double mean_read_length_estimate() const { return mean_read_length; }

    /// Set R for the mixture weights, and for the evidence copied from this matrix, without
    /// turning on length weighting.
    ///
    /// The depth term takes its own R from `set_depth_context`.
    void set_mean_read_length(double read_length) {
        this->mean_read_length = read_length;
    }

    /// Return whether `set_length_weights` supplied usable data.
    bool uses_length_weights() const {
        return !allele_lengths.empty() && mean_read_length > 0.0;
    }

    /**
     * Return ln P(reads | G), where G is a multiset of allele indices of size ploidy.
     *
     *   ln P(reads | G) =  sum_r ln [ (1 - e_r) * sum_{h in G} w_h * rel(r,h) + e_r ]
     *                    + w_d * ln Poisson( N ; lambda_G ) - ln Z_{w_d}(lambda_G)
     *
     * r runs over the site's reads and h over the haplotypes of G, so a homozygote counts its
     * allele twice. e_r is the read's mismapping probability and w_h the mixture weight. The rest
     * is the depth term (see `set_depth_context`). It is the log of the density
     * Poisson(n ; lambda)^w_d / Z_{w_d}(lambda) over n >= 0 at the observed count, with Z_{w_d}
     * taken from its normal approximation, ((1 - w_d) / 2) ln(2 pi lambda) - (1/2) ln w_d.
     *
     * Since rel(r,h) lies in [0, 1], the term of each read lies between ln(e_r) and 0, so the floor
     * on e_r limits how much one read can count against a genotype. Reads are treated as
     * independent, so GL and GQ grow over-confident with depth.
     */
    double genotype_likelihood(const vector<int>& genotype) const;

    /**
     * Return the largest difference the read term could give between the called genotype and the
     * runner-up at this site, which is the denominator of GQN.
     *
     * It is the difference for ideal reads. Each haplotype of `called` contributes the share of
     * the reads its mixture weight gives it. Each read fits the allele of its own haplotype with
     * rel 1 and every other allele with 0, and has e_r at the mismapping floor. Dividing the
     * observed difference by this one gives a value in [0, 1] that does not depend on depth or on
     * ploidy.
     *
     * The depth term is left out, since a perfect set of reads does not maximise it.
     *
     * @return The difference, or 0 when there are no reads or the two genotypes are equal, so
     * callers must check before dividing.
     */
    double achievable_gap(const vector<int>& called, const vector<int>& runner_up) const;

    /**
     * Return every genotype of the given ploidy over `num_alleles` alleles.
     *
     * Each genotype is a non-decreasing list of allele indices. They are in VCF genotype order,
     * which is colexicographic, so the position of a genotype in the result is its GL field index.
     */
    static vector<vector<int>> enumerate_genotypes(size_t num_alleles, int ploidy);

    /// Return `genotype_likelihood` for every genotype of this ploidy, in VCF GL order.
    vector<pair<vector<int>, double>> score_genotypes(int ploidy) const;

    /// Return `genotype_likelihood` for each of `genotypes`, in their order. With `group_of`, the
    /// relative likelihood of each read for an allele is its best over the allele's group. With
    /// `with_depth` false, each score leaves out the depth term.
    vector<pair<vector<int>, double>> score_genotypes(const vector<vector<int>>& genotypes,
                                                      const vector<int>* group_of = nullptr,
                                                      bool with_depth = true) const;

    /**
     * Keep the anchor evidence of the site, and fill its rows from this matrix.
     *
     * The calculator attaches it only when anchors are being written.
     *
     * @pre `evidence` has one read for each row, in row order.
     */
    void attach_anchor_evidence(unique_ptr<AnchorSiteEvidence> evidence);

    /**
     * Keep the read-phasing evidence of the site, and fill its rows from this matrix.
     *
     * The calculator attaches it only when read phasing is on and anchors are not being written,
     * since the anchor evidence holds the same rows.
     *
     * @pre `evidence` has one read key for each row, in row order.
     */
    void attach_phase_evidence(unique_ptr<PhaseReadEvidence> evidence);

    /// What the reads that span a snarl from bound to bound have between its bounds.
    struct SpanSummary {
        /// The number of reads that span the snarl.
        uint32_t reads = 0;
        /// The nats those reads lose, in all: what each scores between the bounds under its
        /// best allele below a read that an allele spells base for base there, each read
        /// counting at most `AlleleLikelihoodParams::span_loss_cap`.
        double loss = 0.0;
        /// The longest gap that the read with the `AlleleLikelihoodParams::span_rank`-th
        /// longest has inside the node of
        /// the start bound or in the nodes that every walk takes before that node, for up to
        /// `AlleleLikelihoodParams::span_gap_reach` bases of them, in bases, or 0 where fewer
        /// reads than that span the snarl.
        /// A read's gap is a run of bases it inserts in a node or beside it, or a run of a
        /// node's bases it lacks. The bases a read inserts between the bounds are no gap.
        uint32_t start_gap = 0;
        /// The same inside the node of the end bound and in the nodes after it.
        uint32_t end_gap = 0;
        /// The same at `AlleleLikelihoodParams::run_span_rank` (equal to `start_gap`/`end_gap`
        /// when `run_span_rank` is 0 or matches `span_rank`).
        uint32_t run_start_gap = 0;
        uint32_t run_end_gap = 0;
    };

    /// Get the summary of the reads that span the site, which is empty unless the calculator
    /// kept one.
    const SpanSummary& span_summary() const { return spans; }

    /// Set the summary of the reads that span the site.
    void set_span_summary(const SpanSummary& summary) { spans = summary; }

    /// Give up the anchor evidence, or null if none was attached.
    unique_ptr<AnchorSiteEvidence> take_anchor_evidence() { return std::move(anchor_evidence); }

    /// Give up the read-phasing evidence, or null if none was attached.
    unique_ptr<PhaseReadEvidence> take_phase_evidence() { return std::move(phase_evidence); }

    /// Fill the matrix, for `AlleleReadLikelihoodsBuilder`.
    void set_contents(size_t reads, size_t alleles, vector<double>&& rows,
                      vector<double>&& mismap, vector<double>&& best_ln);

    /// Set the floor on e_r, which `achievable_gap` gives its ideal reads.
    void set_mismap_floor(double floor) { this->mismap_floor = floor; }

private:
    /**
     * Return the mixture weight of each haplotype of the genotype (see `set_length_weights`).
     *
     * The weights are a flat 1/|G| unless lengths were supplied. `genotype_likelihood` and
     * `achievable_gap` must use the same weights.
     */
    vector<double> mixture_weights(const vector<int>& genotype) const;

    /// Return the length X_h that weights haplotype `i` of the genotype in the mixture.
    double weighted_length(const vector<int>& genotype, size_t i) const;

    /// Set N in `depth` from the reads and from whether they count as 1 - e_r.
    void count_observed();

    /// Return `genotype_likelihood` with `rows` in place of the relative likelihoods. `rows` is
    /// row major, n_reads * n_alleles. Leave out the depth term when `with_depth` is false.
    double genotype_likelihood(const vector<int>& genotype, const vector<double>& rows,
                               bool with_depth = true) const;

    /// The anchor evidence of the site, or null.
    unique_ptr<AnchorSiteEvidence> anchor_evidence;
    /// The read-phasing evidence of the site, or null.
    unique_ptr<PhaseReadEvidence> phase_evidence;
    /// The summary of the reads that span the site.
    SpanSummary spans;

    /// The relative likelihoods, row major, n_reads * n_alleles, with a maximum of 1 in each row.
    vector<double> matrix;
    /// The mismapping probability e_r of each read.
    vector<double> read_mismap_prob;
    /// The floor on e_r, used by `achievable_gap` only.
    double mismap_floor = 0.02;
    /// The expected number of the reads that came from this locus, sum_r (1 - e_r).
    double effective_read_total = 0.0;
    vector<size_t> allele_lengths;
    vector<vector<size_t>> unique_lengths;
    double mean_read_length = 0.0;
    /// The depth context.
    ///
    /// Its N is `effective_read_total` under `depth_effective`, and `n_reads` otherwise.
    DepthContext depth;
    bool depth_effective = true;
    double depth_weight = 0.0;
    vector<double> read_best_ln;
    size_t n_reads = 0;
    size_t n_alleles = 0;
};

/**
 * A builder that collects the raw scores of each read and makes an `AlleleReadLikelihoods`.
 *
 * Reads are added one at a time, each with its raw ln-likelihood under every allele. A read whose
 * entries are all -inf placed on no allele and has no row maximum to divide by, so it is dropped
 * and counted.
 */
class AlleleReadLikelihoodsBuilder {
public:
    /**
     * Make a builder for a site with `num_alleles` alleles.
     *
     * Mismapping probabilities are clamped into [min_mismap, max_mismap]. The upper clamp matters
     * because many mappers give MAPQ 0 to a read with several equally good placements. Its
     * unclamped e_r of 1 would make the read's term 0 under every genotype, so the read would
     * count for nothing.
     */
    explicit AlleleReadLikelihoodsBuilder(size_t num_alleles, double min_mismap = 0.02,
                                          double max_mismap = 0.95);

    /**
     * Add a read.
     *
     * @param raw_ln_likelihood The ln-likelihood of the read under each allele, or -inf for an
     * allele that cannot place the read.
     * @param read_length The length of the read, for the mean R of the length-weighted mixture,
     * or 0 if it is unknown. If every read's length is unknown, the mixture stays flat.
     * @param start Where the read's alignment begins. With the name it identifies the alignment,
     * since paired mates share a name, and `build` orders the rows by the two.
     * @return False when the read placed on no allele and was dropped, so that a caller keeping
     * anything alongside the rows can stay in step with them.
     */
    bool add_read(const vector<double>& raw_ln_likelihood, double mismap_prob,
                  const string& name = "", size_t read_length = 0,
                  const Position* start = nullptr);

    /// Set the length of each allele for the length-weighted mixture.
    ///
    /// The mean read length comes from the reads themselves.
    void set_allele_lengths(vector<size_t> lengths) {
        allele_lengths = std::move(lengths);
    }

    /// Set the unique lengths for the mixture (see `AlleleReadLikelihoods::set_unique_lengths`).
    void set_unique_lengths(vector<vector<size_t>> lengths) {
        unique_lengths = std::move(lengths);
    }

    /**
     * Divide every row by its own maximum and make the matrix.
     *
     * The rows are put in a canonical order, by read name, then by where the alignment begins,
     * then by the row's own values. Then the matrix, and every sum over its reads, does not depend
     * on the order the reads were added in, which can change with the fetch window of the read
     * source.
     */
    AlleleReadLikelihoods build();

    /**
     * Get, for each row of the built matrix, the index of its read among the reads `add_read` kept.
     *
     * A caller that kept something per read alongside the rows reorders it by this.
     */
    const vector<size_t>& row_order() const {
        return order;
    }

private:
    size_t n_alleles;
    double min_mismap;
    double max_mismap;
    vector<size_t> allele_lengths;
    vector<vector<size_t>> unique_lengths;
    double read_length_total = 0.0;
    size_t read_length_count = 0;
    vector<vector<double>> rows;
    vector<double> mismap_probs;
    vector<string> names;
    vector<double> best_lns;
    /// Where the alignment of each kept read begins, as node, offset and strand.
    vector<tuple<nid_t, int64_t, bool>> starts;
    vector<size_t> order;
};

}

#endif
