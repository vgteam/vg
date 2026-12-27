#ifndef VG_READ_STRANDS_HPP_INCLUDED
#define VG_READ_STRANDS_HPP_INCLUDED

/** \file read_strands.hpp
 *
 * Which strand of its phase set each read came from, summed over the heterozygous sites it spans,
 * and how far that is to be believed.
 */

#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <functional>
#include <limits>
#include <map>
#include <optional>
#include <string>
#include <string_view>
#include <unordered_map>
#include <unordered_set>
#include <vector>

#include "phase_call.hpp"
#include "read_phasing.hpp"

namespace vg {

using std::map;
using std::pair;
using std::size_t;
using std::uint64_t;
using std::unordered_map;
using std::unordered_set;
using std::vector;

/**
 * One read's accumulated evidence about which strand of its phase set it came from.
 *
 * A read normally lies in one phase set, so this is kept per read. Each phase set labels its
 * strands independently, so a read's strand is usable only at a site of the phase set it was found
 * in (see `read_strand_usable`).
 */
struct ReadLambda {
    /// Lambda, the natural-log odds of strand 0 against strand 1.
    ///
    /// Each site's contribution is signed by its chosen order.
    double lambda = 0.0;
    /// How many sites contributed.
    size_t sites = 0;
    /// The phase set the read was found in, as an ID unique across contigs.
    size_t phase_set = 0;
    /// Whether the read was seen in more than one phase set.
    ///
    /// Then `lambda` mixes unrelated strand labellings, and the read's strand is usable nowhere.
    bool multi_phase_set = false;
    /// The part of `lambda` from the sites of one run (see `PhaseSite::run`).
    struct RunPart {
        /// The run, or `NO_RUN` for a part not yet used.
        size_t run = NO_RUN;
        /// How many of the read's sites lie in the run.
        size_t sites = 0;
        /// Their sum of the read's log-odds.
        double lambda = 0.0;
    };
    /// The parts of the first two runs the read's sites lie in. Sites with no run are not counted.
    ///
    /// Only the panel relates one run's strands to another's, so the read's strand is comparable
    /// only with those of the run its other sites lie in (see `read_strand`).
    std::array<RunPart, 2> run_parts;
    /// Whether the read's sites lie in more than two runs.
    bool many_runs = false;
};

/// Each read's `ReadLambda`, by read key.
using LambdaTable = unordered_map<uint64_t, ReadLambda>;

/// The phase set of a site that has none, because the linkage model did not phase it.
constexpr size_t NO_PHASE_SET = std::numeric_limits<size_t>::max();

/// A run of read phasing: its phase set, and its number there (see `PhaseSite::run`).
struct RunKey {
    size_t phase_set = NO_PHASE_SET;
    size_t run = NO_RUN;
    auto operator<=>(const RunKey&) const = default;
};

/// A read's strand log-odds at one site, and the run they come from.
struct ReadStrand {
    /// The log-odds, leaving the site's own contribution out.
    double log_odds = 0.0;
    /// The run they come from, with `NO_RUN` for none.
    RunKey run;
};

/// Return a read's strand log-odds at a site of run `site_run`, leaving out the site's own
/// contribution, `own_log_odds`, which `read` holds if `has_own`.
///
/// Only the panel relates one run's strands to another's, so the parts of a read's log-odds from
/// different runs do not add up. A read whose other sites lie in two runs keeps the part from
/// `site_run` if it is one of them, and otherwise the larger part. A read whose sites, this one
/// included, lie in more than two runs has no strand.
ReadStrand read_strand(const ReadLambda& read, size_t site_run, bool has_own, double own_log_odds);

/// Return log-odds `y` of a read's strand in its own run's frame, as seen from a run that the
/// panel orients against its own as reads would with probability `agreement`, at least 1/2.
///
/// They shrink towards 0 as `agreement` falls to 1/2, where they are exactly 0.
double reoriented_log_odds(double y, double agreement);

/**
 * A table of each run's correlation with the run before it, which gives how likely read phasing
 * orients one run against another as reads would.
 *
 * Reads fix the orientation of a run's sites against each other. Read phasing orients each run
 * against the one before it rightly with a probability p, and gives the run's correlation as
 * 2p - 1 (see `PhaseSite::run_correlation`). The table treats the errors at different breaks as
 * independent, so between two runs the correlations multiply. They are not independent where one
 * site the panel orders is the nearest to two breaks: its flip then counts twice, which understates
 * the agreement.
 */
class RunCorrelationTable {
public:
    /// Orient no run against another.
    RunCorrelationTable() = default;

    /// Take the correlation of each run of `sites`.
    explicit RunCorrelationTable(const vector<PhaseSite>& sites);

    /// Return the probability that read phasing orients run `b` against run `a` as reads would:
    /// (1 + the product of the correlations of the runs after the earlier one, up to the later)
    /// / 2. It is 1/2 for runs of different phase sets, and where either is in no run.
    double agreement(const RunKey& a, const RunKey& b) const;

private:
    /// The correlation of each run with the run before it.
    map<RunKey, double> correlation;
};

/// Return whether a read's strand can be used at a site of phase set `phase_set`.
///
/// It can when the read was found in one phase set, and that is `phase_set`. At a site with no
/// phase set (`NO_PHASE_SET`), any read found in one phase set is usable. An unusable read is given
/// the site's own weights, as if it spanned no other site.
bool read_strand_usable(const ReadLambda& read, size_t phase_set);

/// The settings of re-genotyping from the phase.
struct RegenotypeParams {
    /// The temper tau, or a negative value to fit it (see `fit_calibration`).
    ///
    /// Reads are not independent, so the summed strand log-odds overstate how sure the strand is,
    /// and tau scales them down. At 0 the likelihoods do not change.
    double temper = -1.0;
    /// The ceiling c on a read's strand probability, in (0, 1].
    ///
    /// `P(on strand 0) = c * sigmoid(tau * Lambda) + (1 - c) / 2`. A value below 1 keeps either
    /// strand's probability further from 1, and 1 turns the ceiling off.
    double ceiling = 1.0;
    /// Whether to correct nested chains at ploidy 1 (see `haploid_inclusion_correction`).
    ///
    /// The chain has one strand, so the mixture correction does nothing there.
    bool haploid_include = true;
    /// The number of bins for the calibration fit, over |Lambda|.
    size_t fit_bins = 12;
    /// The fewest observations the fit needs, and the fewest per bin.
    ///
    /// Each bin holds the larger of this and a `fit_bins`-th of the observations, except the last,
    /// which holds the remainder.
    size_t fit_min_per_bin = 200;
};

/**
 * A StrandCalibration is the fitted curve that turns a read's summed strand log-odds into the
 * log-odds it is believed at.
 *
 * The curve is `logit(c * sigmoid(tau * Lambda) + (1 - c) / 2)`, for temper tau and ceiling c.
 * Reads are not independent, so the summed strand log-odds overstate how sure the strand is. The
 * temper scales them down, and the ceiling keeps either strand's probability away from 1.
 */
struct StrandCalibration {
    /// The temper tau. At 0 every read's log-odds are 0, so the strand of no read is known.
    double temper = 0.0;
    /// The ceiling c on a read's strand probability, in (0, 1]. At 1 there is no ceiling.
    double ceiling = 1.0;

    /// Return the log-odds a read with summed strand log-odds `lambda` is believed at.
    ///
    /// This is exactly 0 at temper 0, for every ceiling. The probability is kept away from 0 and 1,
    /// where the logit is infinite.
    double log_odds(double lambda) const;
};

/// A report of what re-genotyping did.
struct RegenotypeCounters {
    /// Reads with a Lambda.
    size_t reads_with_lambda = 0;
    /// Reads seen in more than one phase set.
    size_t reads_multi_phase_set = 0;
    /// Reads seen at only one site, which the correction does nothing for.
    size_t reads_singleton = 0;
    /// Sites with reads and genotype likelihoods.
    size_t sites_considered = 0;
    /// Sites whose likelihoods were corrected.
    size_t sites_corrected = 0;
    /// Sites whose corrected argmax names a different unordered genotype than the direct pass's.
    size_t sites_would_move = 0;
    /// Of those, the moves from a homozygous to a heterozygous genotype.
    size_t moved_hom_to_het = 0;
    /// Of those, the moves from a heterozygous to a homozygous genotype.
    size_t moved_het_to_hom = 0;
    /// Of those, the moves from one heterozygous genotype to another.
    size_t moved_het_to_het = 0;
    /// Sites where the reads prefer the reversed order at the called genotype, so they disagree
    /// with the chain about this site's phase. Counted only at the called pair, since at a site
    /// with several alleles most candidate pairs are carried by no haplotype.
    size_t order_reversed = 0;
    /// Corrected sites whose reads were scored in more than one group, because some of their
    /// strands come from a run other than the frame group's (see `phase_aware_correction`).
    size_t sites_split_runs = 0;
    /// Nested chains at ploidy 1 whose reads were scored in more than one group, because some of
    /// their strands come from a run other than the frame group's (see
    /// `haploid_inclusion_correction`).
    size_t haploid_split_runs = 0;
    /// The calibration the round used, which `fit_calibration` fills when it fits one.
    StrandCalibration calibration;
    /// Nested chains at ploidy 1 where some read's strand log-odds are nonzero.
    size_t haploid_sites = 0;
    /// Of those, the chains whose best genotype the correction changed.
    size_t haploid_would_move = 0;
    /// The mean |Lambda| of each bin of the calibration fit.
    vector<double> fit_abs_lambda;
    /// The agreement with the phase chain the fit predicts for each bin.
    vector<double> fit_predicted;
    /// The agreement with the phase chain observed in each bin.
    vector<double> fit_observed;
    /// The number of observations in each bin.
    vector<size_t> fit_count;
};

/// Add one thread's counters into another's.
///
/// The fit's results are filled once, before the threads start, so they are not added.
void merge_counters(const RegenotypeCounters& from, RegenotypeCounters& into);

/// Return one site's contribution to a read's strand log-odds, from its `q0` and `c` (see
/// `PhaseSite`).
///
/// A probably mismapped read contributes little.
double site_read_log_odds(double q0, double c);

/// Accumulate each read's Lambda over every site, into `out`.
///
/// `flipped` holds the record keys of the sites read phasing flipped, whose contributions enter
/// with the opposite sign. Each site contributes once per read key, so paired mates count once.
void accumulate_lambda(const vector<PhaseSite>& sites, const unordered_set<size_t>& flipped,
                       LambdaTable& out, RegenotypeCounters& counters);

/// Fit the temper from the run's own data, against the ceiling in `params`.
///
/// Reads are grouped into bins by |Lambda|, and in each bin we measure how often the strand that
/// Lambda points to agrees with the one the read's own allele points to. The temper is chosen so
/// that the predicted agreement matches. The phase chain was built from these same reads, so the
/// fit is somewhat optimistic.
///
/// With too few observations, the temper is 0 and the ceiling 1.
///
/// The fitted calibration is returned and also stored in `counters.calibration`, next to the
/// calibration table of the fit.
StrandCalibration fit_calibration(const vector<PhaseSite>& sites,
                                  const unordered_set<size_t>& flipped, const LambdaTable& lambda,
                                  const RegenotypeParams& params, RegenotypeCounters& counters);

/// Fill `out` with a site's contribution to each read's Lambda, for subtracting from each read's
/// total. Negate the contribution if `flipped`, which says that read phasing flipped the site.
void site_own_log_odds(const PhaseSite& site, bool flipped, unordered_map<uint64_t, double>& out);

/// Return whether strand log-odds `x` say anything about a read's strand.
inline bool has_strand(double x) {
    return std::fabs(x) > 1e-9;
}

namespace multipass {

using namespace std;

/**
 * A record of the temper that the first re-genotyping round fitted, kept for the later rounds.
 *
 * The temper describes how reliable the summed strand log-odds of the reads are, which does not
 * depend on the genotypes called, so it is fitted once. The record also holds the ceiling the
 * temper was fitted against, and the calibration table of the fit.
 */
struct TemperFit {
    /// The calibration the first round used.
    StrandCalibration calibration;
    /// The |Lambda| of each bin of the calibration table.
    vector<double> abs_lambda;
    /// The observed agreement with the chain in each bin.
    vector<double> observed;
    /// The predicted agreement with the chain in each bin.
    vector<double> predicted;
    /// The number of reads in each bin.
    vector<size_t> count;

    /// Keep the fit that a round's counters hold.
    void keep(const RegenotypeCounters& counters);

    /// Put the kept fit into a round's counters.
    void restore(RegenotypeCounters& counters) const;
};

/**
 * A table of which strand each read came from, as read phasing last decided the sites.
 *
 * Read phasing fills `sites()` with the evidence of each read at each diploid heterozygous site,
 * reduced to the site's chosen pair of alleles, and fills `flips()` with the sites whose pair it
 * reversed. Re-genotyping reads both. For the anchors, `build_lambda` then sums the strand
 * log-odds of each read over the sites, and `read_strand_log_odds` answers for one read at one
 * site.
 */
class ReadStrandTable {
public:
    /// Get the evidence of each diploid heterozygous site, reduced to its chosen pair.
    vector<PhaseSite>& sites() { return phase_sites; }
    /// Get the evidence of each diploid heterozygous site, reduced to its chosen pair.
    const vector<PhaseSite>& sites() const { return phase_sites; }

    /// Get the record keys of the sites whose chosen pair read phasing reversed.
    ///
    /// The contribution of such a site to the strand log-odds of a read has the opposite sign.
    unordered_set<size_t>& flips() { return phase_flips; }
    /// Get the record keys of the sites whose chosen pair read phasing reversed.
    const unordered_set<size_t>& flips() const { return phase_flips; }

    /// Get the sites that the reads ordered where the panel did not (see
    /// `PhaseSite::panel_ordered`).
    unordered_set<size_t>& read_ordered() { return ordered_by_reads; }
    /// Get the sites that the reads ordered where the panel did not (see
    /// `PhaseSite::panel_ordered`).
    const unordered_set<size_t>& read_ordered() const { return ordered_by_reads; }
    /// Get the correlations between the runs of `sites()`.
    RunCorrelationTable& run_correlations() { return correlations; }
    /// Get the correlations between the runs of `sites()`.
    const RunCorrelationTable& run_correlations() const { return correlations; }

    /**
     * Sum the strand log-odds of each read over `sites()`, for the anchors.
     *
     * Call this once `sites()` and `flips()` are final. The table is built here, and not taken
     * from re-genotyping, because re-genotyping may not have run, and builds its table before the
     * sites are final.
     *
     * @param calls The phase set of each site, as `PhaseCall`s, of which the last one for a
     * record wins.
     * @param phase_set_id Numbers a phase set, by its contig and its phase set in that contig.
     * @param fitted The calibration re-genotyping used, or one with a temper of 0 or less to fit
     * one here under `params`.
     */
    void build_lambda(const vector<PhaseCall>& calls,
                      const function<size_t(const string& contig, size_t phase_set)>& phase_set_id,
                      const StrandCalibration& fitted, const RegenotypeParams& params);

    /**
     * Return the tempered strand log-odds of a read, leaving out the site `record_key`.
     *
     * Leaving out the site keeps a site from judging its own reads. A positive value favors anchor
     * slot 0. It is NaN when the read has a strand that is not usable in the phase set of the site
     * (see `read_strand_usable`); a split homozygous site drops such a read, but places a read
     * with no strand by a coin.
     *
     * At a site with a run (`PhaseSite::run`), the read's strand is the one `read_strand` gives,
     * and a strand from another run is shrunk towards 0 by how likely read phasing orients that
     * run against the site's as reads would (see `reoriented_log_odds`). At a site in no run, such
     * as a homozygous one, it is the read's whole sum over its other sites, whatever their runs.
     *
     * The value is 0 when there is no table, no fitted temper, or no other site the read
     * contributed to; and, at a site with a run, when the read's sites lie in more than two runs,
     * or its strand comes from a run that nothing orients against the site's.
     *
     * @param site_own The log-odds of each read at this site alone, from
     * `site_own_strand_log_odds` for the same `record_key`, or null to compute them here. A caller
     * looking up many reads at one site can build them once.
     */
    double read_strand_log_odds(size_t record_key, std::string_view read_name,
                                const unordered_map<uint64_t, double>* site_own = nullptr) const;

    /**
     * Return the strand a read came from, 0 or 1, and its phase set, by the sign of its strand
     * log-odds over all its sites (see `read_strand`).
     *
     * @return Nothing where the read has no strand: it lies on no phased site, its sites are in
     * more than one phase set, or its log-odds are 0, as they all are with no fitted temper.
     */
    optional<pair<int, size_t>> read_strand_of(std::string_view read_name) const;

    /// Return the phase set of the site `record_key`, as `read_strand_of` numbers them, or
    /// `NO_PHASE_SET` where it has none.
    size_t phase_set_of(size_t record_key) const;

    /**
     * Fill `out` with the log-odds of each read at the site `record_key` alone.
     *
     * These are what `read_strand_log_odds` leaves out.
     *
     * @return False, leaving `out` alone, when there is no table, no fitted temper, or the site
     * contributed nothing.
     */
    bool site_own_strand_log_odds(size_t record_key, unordered_map<uint64_t, double>& out) const;

private:
    /// The evidence of each diploid heterozygous site, reduced to its chosen pair.
    vector<PhaseSite> phase_sites;
    /// The record keys of the sites whose chosen pair read phasing reversed.
    unordered_set<size_t> phase_flips;
    /// The record keys of the sites that the reads ordered where the panel did not.
    unordered_set<size_t> ordered_by_reads;
    /// The correlations between the runs of `phase_sites`.
    RunCorrelationTable correlations;

    /// The strand log-odds of each read, from `build_lambda`, by hash of the read name.
    ///
    /// Positive means strand 0 of the phase set of the read, which is GT field 0 and anchor slot
    /// 0. The key is the read alone, because a homozygous site, which has no PhaseSite, looks up
    /// reads in it too.
    LambdaTable lambda;
    /// The entry of `phase_sites` for each record key.
    ///
    /// These point into `phase_sites`, which must not change after `build_lambda`.
    unordered_map<size_t, const PhaseSite*> lambda_site;
    /// The phase set of each site, by record key.
    ///
    /// The strand of a read is usable only at sites of the phase set it was found in (see
    /// `read_strand_usable`).
    unordered_map<size_t, size_t> lambda_phase_set;
    /// The calibration of the strand log-odds, with temper 0 when no fit was possible.
    ///
    /// At temper 0, the tempered strand log-odds of every read are 0, so no read counts as placed.
    StrandCalibration calibration;
};

}

}

#endif
