#ifndef VG_REGENOTYPE_HPP_INCLUDED
#define VG_REGENOTYPE_HPP_INCLUDED

/** \file regenotype.hpp
 *
 * Re-genotyping from the phase: correct each site's genotype likelihoods with the strand each read
 * came from.
 *
 * Once read phasing has ordered the heterozygous sites, a read that spans other heterozygous sites
 * shows which strand it came from. One site alone cannot tell, so the site likelihood weights every
 * read's haplotypes by the same mixture weights. Here each read at a heterozygous genotype gets its
 * own weights instead, from the allele-length weights `v` (`allele_length_weights`):
 *
 *     pi_r^0 = v_0 e^{y_r} / (v_0 e^{y_r} + v_1),   pi_r^1 = 1 - pi_r^0
 *
 * where `y_r` is the read's tempered strand log-odds (see `StrandCalibration`), computed from
 * the other sites the read spans in its phase set. Where those sites lie in more than one run of
 * read phasing, `y_r` comes from one run's sites (see `read_strand`), and a site's reads are scored
 * in groups by run, which the run correlations relate (see `phase_aware_correction`). At temper
 * 0, and for a read that spans no other site, `pi_r = v` and the read's correction is zero. A
 * homozygous genotype's read term does not depend on the weights, so its likelihood does not
 * change.
 *
 * The correction is the read term with `pi` minus the read term with `v`, and it is added to the
 * likelihood the direct pass computed. The rest of that likelihood, such as the depth term, stays
 * as it was, so only `PhaseReadEvidence` has to be kept. The direct pass's own read term used the
 * mixture weights, which equal `v` when the two alleles have the same length. The method is
 * described in artifacts/doc/read-likelihood-read-phasing.md, under "Re-genotyping from the phase".
 */

#include <array>
#include <cstdint>
#include <functional>
#include <map>
#include <string>
#include <unordered_map>
#include <utility>
#include <vector>

#include "genotype_linker.hpp"
#include "phase_table.hpp"
#include "read_strands.hpp"
#include "staged_site.hpp"

namespace vg {

/**
 * What one round of re-genotyping knows about the strand each read came from, which every site it
 * corrects shares.
 */
struct StrandModel {
    /// Each read's summed strand log-odds.
    const LambdaTable& lambda;
    /// How far each read's log-odds are believed.
    StrandCalibration calibration;
    /// How likely read phasing orients each run against another as reads would.
    const RunCorrelationTable& correlations;
    const RegenotypeParams& params;
};

/// Add the correction at a nested chain at ploidy 1 to its genotype likelihoods, in place.
///
/// The chain sits on one of its parent's two strands, and reads from the other strand can reach
/// it only as mismapped reads. `strand_sign` is +1 when the chain is on strand 0 of its phase set
/// and -1 on strand 1, so that a read's log-odds are for or against this chain. A read whose
/// strand is not usable in the chain's phase set (see `read_strand_usable`) is left unchanged:
///
///     incl  = min(1, exp(x))          x = strand_sign * calibration.log_odds(...)
///     e_r'  = e_r + (1 - e_r)(1 - incl)
///     term  = (1 - e_r) * incl * rel(r, a) + e_r'
///
/// We cap `incl` at 1 so that the term is unchanged at tau = 0, where the read's probability of
/// this strand would be 1/2. A read that points to the other strand counts less for or against the
/// allele.
///
/// `chain` is the chain's phase set and the run its strand is named in, the run of the parent's
/// order, or `NO_RUN` if that is not known. The reads are grouped by the run their strands come
/// from. The frame group, which keeps `strand_sign`, is that of the chain's run, or, where that is
/// not known, of the run most of the reads' strands come from, and holds the reads with no strand.
/// Each other group takes `strand_sign` with the probability `strands.correlations` gives for its
/// run against the frame group's, and the opposite sign otherwise.
///
/// Returns true if the corrected best genotype differs from the called one.
bool haploid_inclusion_correction(const PhaseReadEvidence& evidence, const StrandModel& strands,
                                  const RunKey& chain, int strand_sign,
                                  const unordered_map<uint64_t, double>& own,
                                  map<vector<int>, double>& gl, RegenotypeCounters& counters);

/// Add the phase-aware correction to one site's genotype likelihoods, in place.
///
/// `gl` is keyed by the sorted allele multiset, as `ReadLikelihoodCallInfo::genotype_lls` is.
/// Both assignments of a heterozygote's alleles to the strands are scored, and the larger
/// correction is kept, so the phase information is not averaged away.
///
/// Reads fix the strands of one run's sites relative to each other but not to another run's (see
/// `PhaseSite::run`), so the reads are scored in groups by the run their strands come from (see
/// `read_strand`). Reads with no strand join the frame group: the group of the site's own run if a
/// read with a strand comes from it, and otherwise the largest group.
///
/// Each assignment of the frame group is scored with the other groups: each takes the same
/// assignment with the probability `strands.correlations` gives for its run against the frame
/// group's, and the other otherwise. The larger of the two totals is kept. A site whose reads with
/// a strand come from one run is scored as one group, as if there were no runs.
///
/// `site` is the site's phase set, or `NO_PHASE_SET`, and its own run. A read whose strand is not
/// usable in the phase set (see `read_strand_usable`) gets the site's own weights.
///
/// `own` is this site's own per-read contribution to Lambda, negated where read phasing flipped
/// the site. It is subtracted so that a site does not confirm its own genotype. Empty for a site
/// with no `PhaseSite`, such as a homozygote.
///
/// `strand0_allele` is the allele the chain puts on strand 0 at this site, or -1 where the chain
/// gives it no order. `order_reversed` counts the site when the reads prefer the other order, if
/// the site has no run or the frame group is its own run.
///
/// Returns true if the corrected best genotype differs from the called one.
bool phase_aware_correction(const PhaseReadEvidence& evidence, const StrandModel& strands,
                            const RunKey& site, int strand0_allele,
                            const unordered_map<uint64_t, double>& own,
                            map<vector<int>, double>& gl, RegenotypeCounters& counters);

namespace multipass {

using namespace std;

/**
 * A rescorer that corrects each staged site's genotype likelihoods with the phase of its reads.
 *
 * Read phasing gives each read a strand log-odds. The rescorer rewrites each site's likelihoods
 * from them (see `phase_aware_correction`), so that the linkage pass can choose the genotypes again.
 */
class GenotypeRescorer {
public:
    /**
     * Turn re-genotyping on or off, and set its parameters.
     *
     * @param passes The most linkage passes. With 1, the correction is computed and reported
     * but not applied.
     */
    void configure(bool enable, const RegenotypeParams& settings, size_t passes);

    /// Set where to find the genotyper, which recomputes GQ. Call this before `rescore()`.
    void set_site_reader(SiteReader site_reader);

    /// Return whether re-genotyping is on.
    bool enabled() const { return on; }
    /// Return the most linkage passes.
    size_t passes() const { return max_passes; }
    /// Return the parameters of re-genotyping.
    const RegenotypeParams& params() const { return regenotype_params; }

    /// Return the counters of the last `rescore()`, which hold the calibration it used.
    const RegenotypeCounters& last_counters() const { return counters; }

    /**
     * Correct every staged site's genotype likelihoods with the phase of its reads, and report
     * the correction.
     *
     * With more than one pass, the corrected likelihoods replace each site's own. Each round
     * corrects the direct pass's likelihoods, and recomputes GQ where the best genotype changed.
     * The answer at the other ploidy is corrected the same way. With one pass, the correction is
     * thrown away.
     *
     * Re-genotyping that is off, or an empty `phases`, makes no correction.
     *
     * @param phases The phase, as read phasing last left it.
     * @param strands The read evidence and strand swaps of read phasing.
     * @param fit The temper, its ceiling and its calibration table, fitted on the first round
     *     and reused by the later ones.
     * @param phase_set_id Returns the run-wide ID of a phase set of a contig.
     * @param show_calibration Whether to report the calibration table of the temper fit.
     * @return Whether any site's corrected best genotype differs from its called one.
     */
    bool rescore(StagedSiteTable& staged, const PhaseTable& phases, const ReadStrandTable& strands,
                 TemperFit& fit,
                 const function<size_t(const string& contig, size_t phase_set)>& phase_set_id,
                 bool show_calibration);

private:
    /// Return the calibration for this round, from the parameters, the earlier fit, or a new fit.
    ///
    /// The calibration is also stored in `counters`.
    StrandCalibration choose_calibration(const vector<PhaseSite>& phase_sites,
                                         const unordered_set<size_t>& phase_flips,
                                         const LambdaTable& lambda);

    /// Write what the last `rescore()` did, under `calibration`, to standard error.
    void report(const StrandCalibration& calibration, bool show_calibration) const;

    /// Whether re-genotyping is on.
    bool on = false;
    /// The parameters of re-genotyping.
    RegenotypeParams regenotype_params;
    /// The most linkage passes.
    size_t max_passes = 2;
    /// Finds the genotyper that recomputes GQ.
    SiteReader reader;
    /// What the last `rescore()` did.
    RegenotypeCounters counters;
};

/**
 * A log of the states that the re-genotyping rounds reach, for spotting convergence or a cycle.
 *
 * A state is the genotype chosen at every staged site. Rounds can cycle without converging,
 * because dropping and reinstating a subtree is a discrete change and the phase between sites
 * changes with the genotypes, so no single score has to improve each round.
 */
class RoundHistory {
public:
    /// Each staged site's chosen pair and ploidy, `{trav_first, trav_second, ploidy}`, keyed by
    /// record key. A site the model chose nothing for is left out.
    using State = unordered_map<size_t, std::array<int, 3>>;

    /// Return the state `linker` has chosen for `sites`, which is empty without a linkage model.
    static State state(StagedSiteTable& sites, const GenotypeLinker& linker);

    /// Count the sites whose chosen pair or ploidy differs between `before` and `after`.
    ///
    /// A site chosen in only one of the two states counts as changed.
    static size_t changed(const State& before, const State& after);

    /// Remember `state` as the next round's.
    void remember(const State& state);

    /// Return the first remembered round that reached `state`, counting from 1, or 0 if none did.
    size_t first_round_with(const State& state) const;

    /// Return how many rounds are remembered.
    size_t rounds() const { return remembered.size(); }

private:
    /// A state as its (record key, choice) entries sorted by record key, so that equal states
    /// compare equal entry by entry and take less memory than a hash map.
    using SortedState = vector<pair<size_t, std::array<int, 3>>>;

    /// Return `state` as a `SortedState`.
    static SortedState sorted(const State& state);

    /// Each remembered round's state, in order.
    vector<SortedState> remembered;
};

}

}

#endif
