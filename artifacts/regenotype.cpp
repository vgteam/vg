#include "regenotype.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <limits>
#include <unordered_map>

#include <omp.h>

#include "read_likelihood_caller.hpp"

namespace vg {

using std::exp;
using std::fabs;
using std::log;
using std::max;
using std::min;
using std::pair;

/// Return the mixture of the two alleles' relative likelihoods under a pair of unnormalised slot
/// weights.
///
/// Both sides of the correction use this function, so at tau = 0, where `(s0, s1)` is
/// `(w_0, w_1)`, the two sides are the same arithmetic on the same values and cancel exactly.
/// The ratio is normalised here because the weights need not sum to exactly 1.
static inline double mixture_of(double s0, double s1, double rel0, double rel1) {
    const double z = s0 + s1;
    if (!(z > 0.0)) {
        return 0.0;
    }
    return (s0 * rel0 + s1 * rel1) / z;
}

/// The weighting a read's strand log-odds apply, as one factor and the side it applies to.
///
/// Lambda can reach the hundreds, where `exp(tau * Lambda)` would overflow. Scaling by
/// `e^-max(x, 0)` keeps every value finite and gives the same normalised weights, and both signs
/// then need only `exp(-|x|)`.
struct ReadTilt {
    double factor = 1.0;   ///< e^-|x|
    bool positive = true;  ///< whether x >= 0, so which slot the factor multiplies
};

/// Return the weighting that strand log-odds `x` apply.
///
/// It depends on the read and not on the candidate genotype, so it is computed once per read.
static inline ReadTilt read_tilt(double x) {
    ReadTilt t;
    // `-0.0 >= 0.0` is true and `fabs(-0.0)` is `0.0`, so a zero takes the same branch and factor
    // whatever its sign. At tau = 0 every read is this case.
    t.positive = x >= 0.0;
    t.factor = exp(-fabs(x));
    return t;
}

/// Apply a read's weighting to the slot weights `w0` and `w1`, giving unnormalised weights `s0` and
/// `s1`.
static inline void tilted_weights(double w0, double w1, const ReadTilt& t, double& s0, double& s1) {
    if (t.positive) {
        s0 = w0;
        s1 = w1 * t.factor;
    } else {
        s0 = w0 * t.factor;
        s1 = w1;
    }
}

namespace {

/// A table of each read's strand at one site, leaving the site out.
struct SiteStrandTable {
    /// Each read's strand, with log-odds 0 for a read whose strand is not usable at the site.
    vector<ReadStrand> of_read;
    /// Whether any read has a strand.
    bool any = false;
};

/// Return each read's strand at a site of run `site` (see `read_strand`), leaving out the site's
/// own contribution, `own`.
SiteStrandTable site_strands(const PhaseReadEvidence& ev, const StrandModel& strands,
                             const RunKey& site, const unordered_map<uint64_t, double>& own) {
    SiteStrandTable reads;
    reads.of_read.assign(ev.num_reads(), ReadStrand {});
    for (size_t r = 0; r < ev.num_reads(); ++r) {
        const auto found = strands.lambda.find(ev.read_key[r]);
        if (found == strands.lambda.end() || !read_strand_usable(found->second, site.phase_set)) {
            continue;
        }
        const auto mine = own.find(ev.read_key[r]);
        const bool has_own = mine != own.end();
        ReadStrand& strand = reads.of_read[r];
        strand = read_strand(found->second, site.run, has_own, has_own ? mine->second : 0.0);
        reads.any = reads.any || has_strand(strand.log_odds);
    }
    return reads;
}

/// Return the run whose frame a site's heterozygotes are scored in: the site's own run if a read
/// with a strand comes from it, and otherwise the run that most such reads come from.
RunKey frame_run(const SiteStrandTable& reads, const RunKey& site) {
    map<RunKey, size_t> count;
    for (const ReadStrand& strand : reads.of_read) {
        if (has_strand(strand.log_odds)) {
            ++count[strand.run];
        }
    }
    if (count.empty() || count.contains(site)) {
        return site;
    }
    return std::ranges::max_element(count, [](const auto& x, const auto& y) {
               return x.second < y.second;
           })->first;
}

/// A division of a site's reads into groups by the run their strands come from.
struct ReadGrouping {
    /// Each read's group. Group 0, the frame group, holds the reads of the frame's run and the
    /// reads with no strand.
    vector<size_t> of_read;
    /// For each group, the probability that the panel orients its run against the frame's as
    /// reads would.
    vector<double> agreement {1.0};
};

/// Group a site's reads by the run their strands come from, in the frame of run `frame`.
ReadGrouping group_reads(const SiteStrandTable& reads, const RunKey& frame,
                          const RunCorrelationTable& correlations) {
    ReadGrouping grouping;
    grouping.of_read.assign(reads.of_read.size(), 0);
    vector<RunKey> group_run {frame};
    for (size_t r = 0; r < reads.of_read.size(); ++r) {
        const ReadStrand& strand = reads.of_read[r];
        if (!has_strand(strand.log_odds) || strand.run == frame) {
            continue;
        }
        const auto known = std::ranges::find(group_run, strand.run);
        grouping.of_read[r] = known - group_run.begin();
        if (known == group_run.end()) {
            group_run.push_back(strand.run);
            grouping.agreement.push_back(correlations.agreement(frame, strand.run));
        }
    }
    return grouping;
}

/// Return ln(p e^same + (1 - p) e^opposite), the term of a group of reads whose strands are
/// oriented as the frame group's are with probability `p`, at least 1/2, and the other way
/// otherwise.
///
/// Equal terms, as at temper 0, give `same` exactly, since p + (1 - p) is exactly 1 for p in
/// [1/2, 1].
double oriented_sum(double same, double opposite, double p) {
    const double larger = same >= opposite ? p : 1.0 - p;
    const double smaller = same >= opposite ? 1.0 - p : p;
    if (larger == 0.0) {
        // At p = 1 only `same` is possible, and `exp` might underflow.
        return min(same, opposite) + log(smaller);
    }
    return max(same, opposite) + log(larger + smaller * exp(-fabs(same - opposite)));
}

/// Return the frame group's term in `same` plus each other group's `oriented_sum`, where `same` and
/// `opposite` hold each group's term with its strands oriented as the frame group's and the other
/// way.
double grouped_sum(const vector<double>& same, const vector<double>& opposite,
                   const ReadGrouping& grouping) {
    double total = same[0];
    for (size_t k = 1; k < grouping.agreement.size(); ++k) {
        total += oriented_sum(same[k], opposite[k], grouping.agreement[k]);
    }
    return total;
}

/// Return the sum of a term over the groups, in group order.
double over_groups(const vector<double>& term) {
    double total = term[0];
    for (size_t k = 1; k < term.size(); ++k) {
        total += term[k];
    }
    return total;
}

/// Return the genotype with the highest likelihood in `gl`, the first of any tie, or null if
/// none is above negative infinity.
const vector<int>* best_genotype(const map<vector<int>, double>& gl) {
    const vector<int>* best = nullptr;
    double best_ll = -std::numeric_limits<double>::infinity();
    for (const auto& [genotype, ll] : gl) {
        if (ll > best_ll) {
            best_ll = ll;
            best = &genotype;
        }
    }
    return best;
}

/// Return the correction to allele `a` of a nested chain at ploidy 1, given how much of each read
/// belongs to the chain's strand, `incl`, and how much would if its group were oriented the other
/// way, `incl_reversed`.
double haploid_allele_correction(const PhaseReadEvidence& ev, int a, const vector<double>& incl,
                                 const vector<double>& incl_reversed,
                                 const ReadGrouping& grouping) {
    const size_t groups = grouping.agreement.size();
    vector kept(groups, 0.0);
    vector reversed(groups, 0.0);
    vector base(groups, 0.0);
    for (size_t r = 0; r < ev.num_reads(); ++r) {
        const double e = ev.mismap[r];
        const double ra = ev.rel_at(r, (size_t)a);
        const size_t k = grouping.of_read[r];
        // `(1 - e) * incl * rel + e + (1 - e) * (1 - incl)`, written so that at incl == 1 it is the
        // same expression as the baseline term below, and the two cancel exactly.
        kept[k] += log((1.0 - e) * (incl[r] * ra + 1.0 - incl[r]) + e);
        if (k > 0) {
            const double other = incl_reversed[r];
            reversed[k] += log((1.0 - e) * (other * ra + 1.0 - other) + e);
        }
        base[k] += log((1.0 - e) * (1.0 * ra + 1.0 - 1.0) + e);
    }
    return grouped_sum(kept, reversed, grouping) - over_groups(base);
}

/// The read terms of one heterozygous genotype, summed over each group of a site's reads, under
/// three weightings.
struct PairReadTerms {
    /// With strand weights for allele `a` on strand 0.
    vector<double> forward;
    /// With strand weights for allele `b` on strand 0.
    vector<double> reverse;
    /// With the allele-length weights alone.
    vector<double> unphased;
};

/// Sum the read terms of heterozygous genotype {a, b} under each weighting.
///
/// `w` holds the allele-length weights of `a` and `b`, and `tilt` each read's weighting.
PairReadTerms pair_read_terms(const PhaseReadEvidence& ev, const vector<ReadTilt>& tilt, int a,
                              int b, const vector<double>& w, const ReadGrouping& grouping) {
    PairReadTerms terms;
    const size_t groups = grouping.agreement.size();
    terms.forward.assign(groups, 0.0);
    terms.reverse.assign(groups, 0.0);
    terms.unphased.assign(groups, 0.0);
    for (size_t r = 0; r < ev.num_reads(); ++r) {
        const double e = ev.mismap[r];
        const double ra = ev.rel_at(r, (size_t)a);
        const double rb = ev.rel_at(r, (size_t)b);
        const size_t k = grouping.of_read[r];

        // All three mixtures take `ra` first and `rb` second, so they differ only in the weight
        // each allele gets. At tau = 0 the three weight pairs are the same, so the same
        // expression gives the same result and the correction is exactly zero.
        //
        // The reverse order puts allele `b` on strand 0, so its slot weights come back swapped
        // and are passed swapped, which keeps `ra` first.
        double s0;
        double s1;
        tilted_weights(w[0], w[1], tilt[r], s0, s1);
        terms.forward[k] += log((1.0 - e) * mixture_of(s0, s1, ra, rb) + e);
        tilted_weights(w[1], w[0], tilt[r], s0, s1);
        terms.reverse[k] += log((1.0 - e) * mixture_of(s1, s0, ra, rb) + e);
        terms.unphased[k] += log((1.0 - e) * mixture_of(w[0], w[1], ra, rb) + e);
    }
    return terms;
}

/// Return whether every allele of `g` is the same.
bool is_homozygous(const vector<int>& g) {
    for (size_t i = 1; i < g.size(); ++i) {
        if (g[i] != g[0]) {
            return false;
        }
    }
    return true;
}

/// Count, in `counters`, the kind of move from best genotype `before` to `after`.
void count_move(const vector<int>& before, const vector<int>& after,
                RegenotypeCounters& counters) {
    const bool hom_before = is_homozygous(before);
    const bool hom_after = is_homozygous(after);
    if (hom_before && !hom_after) {
        ++counters.moved_hom_to_het;
    } else if (!hom_before && hom_after) {
        ++counters.moved_het_to_hom;
    } else if (!hom_before && !hom_after) {
        ++counters.moved_het_to_het;
    }
}

/// Return whether the reads prefer the other order of a site's two alleles `a` and `b` to the one
/// that puts `strand0_allele` on strand 0, where `forward` scores `a` on strand 0 and `reverse`
/// scores `b` there. A site whose strand-0 allele is neither prefers no other order.
bool prefers_other_order(int strand0_allele, int a, int b, double forward, double reverse) {
    if (strand0_allele == a) {
        return reverse > forward;
    }
    if (strand0_allele == b) {
        return forward > reverse;
    }
    return false;
}
}

bool haploid_inclusion_correction(const PhaseReadEvidence& ev, const StrandModel& strands,
                                  const RunKey& chain, int strand_sign,
                                  const unordered_map<uint64_t, double>& own,
                                  map<vector<int>, double>& gl, RegenotypeCounters& counters) {
    if (gl.empty() || ev.n_alleles == 0 || ev.num_reads() == 0 || strand_sign == 0) {
        return false;
    }
    const SiteStrandTable reads = site_strands(ev, strands, chain, own);
    if (!reads.any) {
        return false;
    }
    ++counters.haploid_sites;
    // The chain's strand is named in its run, so that run's reads keep `strand_sign`, whether or
    // not any has a strand.
    const bool run_known = chain.phase_set != NO_PHASE_SET && chain.run != NO_RUN;
    const RunKey frame = run_known ? chain : frame_run(reads, chain);
    const ReadGrouping grouping = group_reads(reads, frame, strands.correlations);
    counters.haploid_split_runs += grouping.agreement.size() > 1 ? 1 : 0;

    // Per read: how much of it belongs to this chain's strand, and how much would if its group
    // were oriented the other way. Capped at 1, so a read the phase places here is whole and one
    // placed on the other strand is discounted by its odds.
    vector incl(ev.num_reads(), 1.0);
    vector incl_reversed(ev.num_reads(), 1.0);
    for (size_t r = 0; r < ev.num_reads(); ++r) {
        const double x = strand_sign * strands.calibration.log_odds(reads.of_read[r].log_odds);
        incl[r] = x >= 0.0 ? 1.0 : exp(x);
        incl_reversed[r] = x <= 0.0 ? 1.0 : exp(-x);
    }

    const vector<int>* before = best_genotype(gl);
    size_t corrected = 0;
    for (auto& [g, ll] : gl) {
        // The inclusion correction applies only at ploidy 1.
        if (g.size() == 1 && g[0] >= 0 && (size_t)g[0] < ev.n_alleles) {
            ll += haploid_allele_correction(ev, g[0], incl, incl_reversed, grouping);
            ++corrected;
        }
    }
    if (corrected == 0) {
        return false;
    }
    if (const vector<int>* after = best_genotype(gl);
        before == nullptr || after == nullptr || *before == *after) {
        return false;
    }
    ++counters.haploid_would_move;
    return true;
}

bool phase_aware_correction(const PhaseReadEvidence& ev, const StrandModel& strands,
                            const RunKey& site, int strand0_allele,
                            const unordered_map<uint64_t, double>& own,
                            map<vector<int>, double>& gl, RegenotypeCounters& counters) {
    if (gl.empty() || ev.n_alleles == 0 || ev.num_reads() == 0) {
        return false;
    }
    ++counters.sites_considered;

    // Compute each read's log-odds leaving this site out, and the weighting they imply, once
    // rather than once per candidate genotype.
    const SiteStrandTable reads = site_strands(ev, strands, site, own);
    if (!reads.any) {
        // No read here spans another site of its phase set, so the correction is zero.
        return false;
    }
    vector<ReadTilt> tilt(ev.num_reads());
    for (size_t r = 0; r < ev.num_reads(); ++r) {
        tilt[r] = read_tilt(strands.calibration.log_odds(reads.of_read[r].log_odds));
    }
    const RunKey frame = frame_run(reads, site);
    const ReadGrouping grouping = group_reads(reads, frame, strands.correlations);
    // The site's order is in its own run's frame, so only reads scored in that frame say whether
    // they prefer the other order.
    const bool frame_is_own = site.run == NO_RUN || frame == site;

    const vector<int>* before = best_genotype(gl);
    bool reversed_called = false;
    size_t corrected = 0;
    for (auto& [g, ll] : gl) {
        // Ploidy 1 has one slot, so `pi` is 1 and the correction is identically zero. So is a
        // homozygote's, whose mixture is rel(r, a) whatever the weights are.
        if (g.size() != 2 || g[0] == g[1] || g[0] < 0 || g[1] < 0
            || (size_t)g[0] >= ev.n_alleles || (size_t)g[1] >= ev.n_alleles) {
            continue;
        }
        const int a = g[0];
        const int b = g[1];
        // Weights follow the allele, not the slot, so the unphased mixture does not change when
        // the pair is reordered. Otherwise taking the larger of the two orders would favour one
        // for a reason unrelated to phase.
        const vector<double> w = allele_length_weights(ev.allele_length, ev.n_alleles,
                                                       ev.mean_read_length, ev.length_weighted,
                                                       vector<int>{a, b});
        if (w.size() != 2) {
            continue;
        }
        const PairReadTerms terms = pair_read_terms(ev, tilt, a, b, w, grouping);
        // Under each assignment of the frame group, every other group takes the same assignment
        // with the probability that read phasing orients its run as reads would, and the other
        // otherwise.
        const double forward = grouped_sum(terms.forward, terms.reverse, grouping);
        const double reverse = grouped_sum(terms.reverse, terms.forward, grouping);
        // Compare orders only at the called genotype. At a site with several alleles most pairs
        // are carried by no haplotype, and which order fits such a pair better means nothing.
        if (before != nullptr && g == *before && frame_is_own) {
            reversed_called = prefers_other_order(strand0_allele, a, b, forward, reverse);
        }
        ll += max(forward, reverse) - over_groups(terms.unphased);
        ++corrected;
    }
    if (corrected == 0) {
        return false;
    }
    ++counters.sites_corrected;
    counters.sites_split_runs += grouping.agreement.size() > 1 ? 1 : 0;
    counters.order_reversed += reversed_called ? 1 : 0;

    const vector<int>* after = best_genotype(gl);
    if (before == nullptr || after == nullptr || *before == *after) {
        return false;
    }
    ++counters.sites_would_move;
    count_move(*before, *after, counters);
    return true;
}

namespace multipass {

namespace {

/// What the phase says about one staged site, for correcting its likelihoods.
struct SitePhase {
    /// The run-wide ID of the phase set of the site, or `NO_PHASE_SET`.
    ///
    /// A read's strand is usable only at sites of the phase set it was found in.
    size_t phase_set = NO_PHASE_SET;
    /// The run of read phasing (see `PhaseSite::run`) that the site's order is in, or, for a nested
    /// chain at ploidy 1, that its strand is named in, or `NO_RUN`.
    size_t run = NO_RUN;
    /// The traversal on strand 0 at a diploid site, or -1 where the phase gives no order.
    int strand0_allele = -1;
    /// For a nested chain at ploidy 1, +1 if it is on strand 0 of its phase set and -1 if it is on
    /// strand 1. 0 for other sites, which take the diploid correction.
    int haploid_strand = 0;
    /// The read evidence read phasing used at the site, or null if it used none, as at a
    /// homozygote.
    const PhaseSite* phase_site = nullptr;
};

/**
 * Collect what the phase says about each site, keyed by record key.
 *
 * Where a site has several phase calls, the last one is its phase, as in `PhaseTable::index()`.
 * A nested chain's `nested_strand` is in the frame of its phase set, because read phasing swapped
 * it along with its parent's pair.
 *
 * @param haploid_include Whether to give nested ploidy-1 chains their strand, so that they take
 * the haploid correction.
 */
unordered_map<size_t, SitePhase> collect_site_phases(
    const vector<PhaseCall>& calls, const vector<PhaseSite>& phase_sites,
    const function<size_t(const string& contig, size_t phase_set)>& phase_set_id,
    bool haploid_include) {
    unordered_map<size_t, SitePhase> phases;
    phases.reserve(calls.size() * 2);
    for (const PhaseCall& pc : calls) {
        SitePhase& phase = phases[pc.record_key];
        phase.phase_set = phase_set_id(pc.contig, pc.phase_set);
        phase.strand0_allele = pc.ploidy == 2 ? pc.trav_first : -1;
        if (haploid_include && pc.ploidy == 1 && pc.nested_strand >= 0) {
            phase.haploid_strand = pc.nested_strand == 0 ? 1 : -1;
        }
    }
    for (const PhaseSite& ps : phase_sites) {
        phases[ps.record_key].phase_site = &ps;
        phases[ps.record_key].run = ps.run;
    }
    return phases;
}

/**
 * Give each nested chain at ploidy 1 in `phases` the run its strand is named in.
 *
 * Its strand is one of its parent's two, so it is named in the run of the parent's order. A
 * parent at ploidy 1 has the strand of its own parent, so we go up through such parents to the
 * first site that is not one, and take its run, which is `NO_RUN` if it has no read evidence.
 */
void set_haploid_runs(unordered_map<size_t, SitePhase>& phases, StagedSiteTable& staged) {
    unordered_map<size_t, size_t> parent_of;
    staged.for_each([&parent_of](const StagedSite& rec) {
        if (rec.placement.level > 0) {
            parent_of[rec.record_key] = rec.placement.parent_record_key;
        }
    });
    // The run of the first site enclosing `key` that is not a haploid chain, which names the
    // chain's strand.
    auto enclosing_run = [&parent_of, &phases](size_t key) {
        for (auto parent = parent_of.find(key); parent != parent_of.end();
             parent = parent_of.find(parent->second)) {
            const auto above = phases.find(parent->second);
            if (above == phases.end()) {
                return NO_RUN;
            }
            if (above->second.haploid_strand == 0) {
                return above->second.run;
            }
        }
        return NO_RUN;
    };
    for (auto& [key, phase] : phases) {
        if (phase.haploid_strand != 0) {
            phase.run = enclosing_run(key);
        }
    }
}

/**
 * Put the direct pass's likelihoods back into `score` before it is corrected again.
 *
 * Each round corrects the direct pass's likelihoods, not the previous round's. The first round
 * saves them in `uncorrected_lls`, and later rounds restore them. GQ is restored with them, so
 * that a GQ recomputed in an earlier round does not outlive the correction it came from.
 */
void restore_direct_pass(SiteScore& score, const ReadLikelihoodSnarlCaller& genotyper) {
    if (score.uncorrected_lls == nullptr) {
        score.uncorrected_lls.reset(new map<vector<int>, double>(score.genotype_lls));
    } else {
        score.genotype_lls = *score.uncorrected_lls;
        genotyper.recompute_gq(score);
    }
}

/// The inputs of one round of correction, shared by every site.
struct CorrectionRound {
    /// What the round knows about each read's strand.
    const StrandModel& strands;
    /// What the phase says about each site.
    const unordered_map<size_t, SitePhase>& site_phases;
    /// The record keys of the sites whose strands read phasing swapped.
    const unordered_set<size_t>& phase_flips;
    /// The genotyper that recomputes GQ.
    const ReadLikelihoodSnarlCaller& genotyper;
    /// Whether the corrected likelihoods replace each site's own.
    ///
    /// When false, they are computed and counted, and then thrown away. `genotype_lls` is what
    /// GL and QUAL are written from, so correcting it in place would change them while the
    /// genotypes stood still.
    bool keep;
};

/**
 * A worker that corrects sites' genotype likelihoods for one round, on one thread.
 *
 * It tallies the sites it corrects in its own counters, and the sites whose best genotype
 * changed, for merging once every worker is done.
 */
class SiteCorrector {
public:
    explicit SiteCorrector(const CorrectionRound& round) : round(round) {}

    /// Correct one staged site's likelihoods from its reads' strands, and tally the result.
    void correct(StagedSite& rec);

    /// The counters of the corrections made.
    RegenotypeCounters counters;
    /// The number of sites whose best genotype the correction changed.
    size_t moved = 0;

private:
    /// Correct the likelihoods at the other ploidy too, since the linkage pass can move a chain
    /// from ploidy 1 to 2.
    ///
    /// It takes the diploid correction, which is zero at ploidy 1. Its counts are not kept.
    void correct_other_ploidy(SiteScore& alt, const PhaseReadEvidence& evidence,
                              const SitePhase& phase);

    const CorrectionRound& round;
    /// The contribution of the current site to each read's log-odds.
    unordered_map<uint64_t, double> own;
};

void SiteCorrector::correct(StagedSite& rec) {
    SiteScore* score = rec.score.get();
    if (score == nullptr) {
        return;
    }
    // `converted` must outlive `pe`.
    PhaseReadEvidence converted;
    const PhaseReadEvidence* pe = score->read_phasing_evidence(converted);
    if (pe == nullptr) {
        return;
    }
    SitePhase phase;
    if (const auto found = round.site_phases.find(rec.record_key);
        found != round.site_phases.end()) {
        phase = found->second;
    }
    // Subtract the site's own term from its reads' log-odds, so that the site does not confirm
    // its own genotype. A site with no `PhaseSite` added nothing to the log-odds.
    own.clear();
    if (phase.phase_site != nullptr) {
        site_own_log_odds(*phase.phase_site, round.phase_flips.contains(rec.record_key), own);
    }

    map<vector<int>, double> scratch;
    if (round.keep) {
        restore_direct_pass(*score, round.genotyper);
    } else {
        scratch = score->genotype_lls;
    }
    map<vector<int>, double>& target = round.keep ? score->genotype_lls : scratch;
    const bool site_moved =
        phase.haploid_strand != 0
            ? haploid_inclusion_correction(*pe, round.strands, RunKey {phase.phase_set, phase.run},
                                           phase.haploid_strand, own, target, counters)
            : phase_aware_correction(*pe, round.strands, RunKey {phase.phase_set, phase.run},
                                     phase.strand0_allele, own, target, counters);
    if (round.keep && site_moved) {
        // Recompute GQ from the corrected likelihoods. GQI and GQN stay, because the achievable
        // gap of GQN assumes the site's own mixture weights, not per-read ones.
        round.genotyper.recompute_gq(*score);
    }
    if (round.keep && score->alt_ploidy_info != nullptr) {
        correct_other_ploidy(*score->alt_ploidy_info, *pe, phase);
    }
    if (site_moved) {
        ++moved;
    }
}

void SiteCorrector::correct_other_ploidy(SiteScore& alt, const PhaseReadEvidence& evidence,
                                         const SitePhase& phase) {
    restore_direct_pass(alt, round.genotyper);
    RegenotypeCounters ignored;
    if (phase_aware_correction(evidence, round.strands, RunKey {phase.phase_set, phase.run},
                               phase.strand0_allele, own, alt.genotype_lls, ignored)) {
        round.genotyper.recompute_gq(alt);
    }
}

}

void GenotypeRescorer::configure(bool enable, const RegenotypeParams& settings, size_t passes) {
    on = enable;
    regenotype_params = settings;
    max_passes = passes;
}

void GenotypeRescorer::set_site_reader(SiteReader site_reader) {
    reader = std::move(site_reader);
}

StrandCalibration GenotypeRescorer::choose_calibration(const vector<PhaseSite>& phase_sites,
                                                       const unordered_set<size_t>& phase_flips,
                                                       const LambdaTable& lambda) {
    const StrandCalibration given {
        regenotype_params.temper,
        regenotype_params.ceiling < 0.0 ? 1.0 : regenotype_params.ceiling};
    if (given.temper < 0.0) {
        // A negative temper asks for a fit. Fit on the first round only, because fitting again
        // each round would feed each round's genotypes into the next fit.
        if (counters.calibration.temper > 0.0) {
            return counters.calibration;
        }
        return fit_calibration(phase_sites, phase_flips, lambda, regenotype_params, counters);
    }
    counters.calibration = given;
    return given;
}

bool GenotypeRescorer::rescore(
    StagedSiteTable& staged, const PhaseTable& phases, const ReadStrandTable& strands,
    TemperFit& fit, const function<size_t(const string& contig, size_t phase_set)>& phase_set_id,
    bool show_calibration) {
    const vector<PhaseCall>& calls = phases.calls();
    if (!on || calls.empty()) {
        return false;
    }
    const vector<PhaseSite>& phase_sites = strands.sites();
    const unordered_set<size_t>& phase_flips = strands.flips();
    // Reset the counters before `accumulate_lambda` counts reads into them, so that the report
    // describes this round. Bring back the calibration fitted on the first round.
    counters = RegenotypeCounters();
    fit.restore(counters);

    LambdaTable lambda;
    accumulate_lambda(phase_sites, phase_flips, lambda, counters);

    unordered_map<size_t, SitePhase> site_phases = collect_site_phases(
        calls, phase_sites, phase_set_id, regenotype_params.haploid_include);
    set_haploid_runs(site_phases, staged);

    const StrandCalibration calibration = choose_calibration(phase_sites, phase_flips, lambda);
    fit.keep(counters);

    size_t moved = 0;
    const StrandModel model {lambda, calibration, strands.run_correlations(),
                             regenotype_params};
    const CorrectionRound round {model, site_phases, phase_flips, *reader.genotyper,
                                 max_passes >= 2};
    // Stride the records across one worker per queue, and merge the workers in queue order.
    const vector<StagedSite*> all_records = staged.in_order();
    const size_t n_queues = max<size_t>(1, staged.queue_count());
    vector<SiteCorrector> workers(n_queues, SiteCorrector(round));
#pragma omp parallel for schedule(dynamic, 1)
    for (size_t qi = 0; qi < n_queues; ++qi) {
        for (size_t ri = qi; ri < all_records.size(); ri += n_queues) {
            workers[qi].correct(*all_records[ri]);
        }
    }
    for (const SiteCorrector& worker : workers) {
        merge_counters(worker.counters, counters);
        moved += worker.moved;
    }

    report(calibration, show_calibration);
    return moved > 0;
}

void GenotypeRescorer::report(const StrandCalibration& calibration, bool show_calibration) const {
    const RegenotypeCounters& c = counters;
    cerr << "[vg call] re-genotyping: temper " << calibration.temper << ", ceiling "
         << calibration.ceiling << ", "
         << c.reads_with_lambda
         << " reads carry a strand log-odds (" << c.reads_singleton
         << " span one site, so are inert; " << c.reads_multi_phase_set << " span two blocks), "
         << c.sites_corrected << " of " << c.sites_considered << " sites corrected, "
         << c.sites_would_move << " would move (" << c.moved_hom_to_het << " hom->het, "
         << c.moved_het_to_hom << " het->hom, " << c.moved_het_to_het << " het->het), "
         << c.order_reversed << " where the reads prefer the other order, "
         << c.sites_split_runs << " whose reads were scored in more than one group by run" << endl;
    if (regenotype_params.haploid_include) {
        cerr << "[vg call] re-genotyping: " << c.haploid_sites
             << " nested haploid chains weighted by whether the reads belong to their strand, "
             << c.haploid_would_move << " would move, " << c.haploid_split_runs
             << " whose reads were scored in more than one group by run" << endl;
    }
    if (show_calibration && !c.fit_count.empty()) {
        cerr << "[vg call] re-genotyping calibration, |Lambda| / observed / predicted / n:";
        for (size_t i = 0; i < c.fit_count.size(); ++i) {
            cerr << "  " << c.fit_abs_lambda[i] << " " << c.fit_observed[i] << " "
                 << c.fit_predicted[i] << " " << c.fit_count[i];
        }
        cerr << endl;
    }
}

RoundHistory::State RoundHistory::state(StagedSiteTable& sites, const GenotypeLinker& linker) {
    State out;
    if (!linker.enabled()) {
        return out;
    }
    // Look up the choices on several threads, then file them.
    const vector<StagedSite*> records = sites.in_order();
    vector<size_t> keys(records.size());
    for (size_t i = 0; i < records.size(); ++i) {
        keys[i] = records[i]->record_key;
    }
    vector<array<int, 3>> chosen;
    vector<char> found;
    linker.chosen_traversals_for(keys, chosen, found);
    for (size_t i = 0; i < keys.size(); ++i) {
        if (found[i]) {
            out[keys[i]] = chosen[i];
        }
    }
    return out;
}

RoundHistory::SortedState RoundHistory::sorted(const State& state) {
    SortedState out(state.begin(), state.end());
    std::ranges::sort(out, {}, &SortedState::value_type::first);
    return out;
}

size_t RoundHistory::changed(const State& before, const State& after) {
    size_t moved = 0;
    for (const auto& [key, choice] : after) {
        auto found = before.find(key);
        if (found == before.end() || found->second != choice) {
            ++moved;
        }
    }
    for (const auto& [key, choice] : before) {
        if (!after.contains(key)) {
            ++moved;
        }
    }
    return moved;
}

void RoundHistory::remember(const State& state) {
    remembered.push_back(sorted(state));
}

size_t RoundHistory::first_round_with(const State& state) const {
    const SortedState wanted = sorted(state);
    for (size_t i = 0; i < remembered.size(); ++i) {
        if (remembered[i] == wanted) {
            return i + 1;
        }
    }
    return 0;
}

}

}
