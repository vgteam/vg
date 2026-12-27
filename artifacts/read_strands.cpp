#include "read_strands.hpp"

#include <algorithm>
#include <cmath>
#include <limits>

#include <omp.h>

#include "limit_counts.hpp"
#include "parallel_sort.hpp"

namespace vg {

using std::exp;
using std::fabs;
using std::log;
using std::max;
using std::min;
using std::pair;

/// Return the logistic function of `x`, computed so that it does not overflow.
///
/// At |x| in the hundreds, `exp(-x)` is infinite for negative x.
static inline double stable_sigmoid(double x) {
    return x >= 0.0 ? 1.0 / (1.0 + exp(-x)) : exp(x) / (1.0 + exp(x));
}

void merge_counters(const RegenotypeCounters& from, RegenotypeCounters& into) {
    into.reads_with_lambda += from.reads_with_lambda;
    into.reads_multi_phase_set += from.reads_multi_phase_set;
    into.reads_singleton += from.reads_singleton;
    into.sites_considered += from.sites_considered;
    into.sites_corrected += from.sites_corrected;
    into.sites_would_move += from.sites_would_move;
    into.moved_hom_to_het += from.moved_hom_to_het;
    into.moved_het_to_hom += from.moved_het_to_hom;
    into.moved_het_to_het += from.moved_het_to_het;
    into.order_reversed += from.order_reversed;
    into.sites_split_runs += from.sites_split_runs;
    into.haploid_split_runs += from.haploid_split_runs;
    into.haploid_sites += from.haploid_sites;
    into.haploid_would_move += from.haploid_would_move;
    // `calibration` and the calibration table describe the one fit done before the parallel
    // region, so they are not added up.
}

double StrandCalibration::log_odds(double lambda) const {
    const double x = temper * lambda;
    if (!(x != 0.0)) {
        // Return exactly 0 at tau = 0, whatever the sign of Lambda (including -0.0).
        return 0.0;
    }
    double c = ceiling;
    if (c >= 1.0) {
        c = 1.0;
    } else if (c <= 0.0) {
        c = 0.0;
    }
    const double sig = stable_sigmoid(x);
    double p = c * sig + 0.5 * (1.0 - c);
    // Keep `p` away from 0 and 1. With c == 1 and tau * Lambda around 60, `p` rounds to 1 and the
    // logit would be infinite.
    const double eps = 1e-12;
    p = min(1.0 - eps, max(eps, p));
    return log(p / (1.0 - p));
}

double site_read_log_odds(double q0, double c) {
    // The read reports the true slot with probability c and a coin flip otherwise, so neither side
    // reaches 0 while c < 1, and a mismapped read contributes little.
    const double half = 0.5 * (1.0 - c);
    const double a = c * q0 + half;
    const double b = c * (1.0 - q0) + half;
    if (!(a > 0.0) || !(b > 0.0)) {
        return 0.0;
    }
    return log(a / b);
}

void site_own_log_odds(const PhaseSite& site, bool flipped, unordered_map<uint64_t, double>& out) {
    out.clear();
    if (!site.gives_strands) {
        return;
    }
    out.reserve(site.read_key.size() * 2);
    const double sign = flipped ? -1.0 : 1.0;
    for (size_t i = 0; i < site.read_key.size(); ++i) {
        const double l = sign * site_read_log_odds((double)site.q0[i], (double)site.c[i]);
        // The site's rows hold one per read key (see `merge_mates`). If a key were repeated, we
        // would keep its first row, which is also the one `accumulate_lambda` adds, so the
        // subtraction would still cancel.
        out.emplace(site.read_key[i], l);
    }
}

void accumulate_lambda(const vector<PhaseSite>& sites, const unordered_set<size_t>& flipped,
                       LambdaTable& out, RegenotypeCounters& counters) {
    unordered_map<uint64_t, double> own;
    for (const PhaseSite& site : sites) {
        site_own_log_odds(site, flipped.contains(site.record_key), own);
        for (const auto& [read, log_odds] : own) {
            ReadLambda& rl = out[read];
            if (rl.sites == 0) {
                rl.phase_set = site.phase_set;
            } else if (rl.phase_set != site.phase_set) {
                // Two phase sets label their strands independently, so there is no sum to take.
                rl.multi_phase_set = true;
            }
            rl.lambda += log_odds;
            ++rl.sites;
            if (site.run == NO_RUN || rl.many_runs) {
                continue;
            }
            const auto part = std::ranges::find_if(rl.run_parts, [&site](const auto& p) {
                return p.run == NO_RUN || p.run == site.run;
            });
            if (part == rl.run_parts.end()) {
                rl.many_runs = true;
                continue;
            }
            part->run = site.run;
            ++part->sites;
            part->lambda += log_odds;
        }
    }
    for (const auto& [read, rl] : out) {
        ++counters.reads_with_lambda;
        counters.reads_multi_phase_set += rl.multi_phase_set ? 1 : 0;
        counters.reads_singleton += rl.sites <= 1 ? 1 : 0;
    }
}

namespace {

/// One read at one site, where the read's other sites give it a strand and its allele here can
/// check that strand.
struct StrandCheck {
    /// |Lambda| without this site, which predicts the strand.
    double abs_loo;
    /// Whether the allele here points to the strand Lambda points to.
    bool agree;
};

/// Return every strand check from `sites`, sorted by `abs_loo` and then `agree`.
///
/// A whole genome has over 10^8 of them, so they are collected and sorted on several threads.
/// Sorting on every field makes the result independent of the order they were collected in.
vector<StrandCheck> collect_strand_checks(const vector<PhaseSite>& sites,
                                          const unordered_set<size_t>& flipped,
                                          const LambdaTable& lambda) {
    vector<vector<StrandCheck>> collected(max(1, omp_get_max_threads()));
#pragma omp parallel
    {
        vector<StrandCheck>& mine = collected[omp_get_thread_num()];
        unordered_map<uint64_t, double> own;
#pragma omp for schedule(dynamic, 1024)
        for (const PhaseSite& site : sites) {
            site_own_log_odds(site, flipped.contains(site.record_key), own);
            for (const auto& [read, own_log_odds] : own) {
                auto found = lambda.find(read);
                if (found == lambda.end() || !read_strand_usable(found->second, site.phase_set)) {
                    continue;
                }
                const double loo = found->second.lambda - own_log_odds;
                if (!has_strand(loo) || !has_strand(own_log_odds)) {
                    continue;
                }
                mine.push_back({fabs(loo), (loo > 0.0) == (own_log_odds > 0.0)});
            }
        }
    }
    size_t total = 0;
    for (const vector<StrandCheck>& part : collected) {
        total += part.size();
    }
    vector<StrandCheck> checks;
    checks.reserve(total);
    for (vector<StrandCheck>& part : collected) {
        checks.insert(checks.end(), part.begin(), part.end());
        vector<StrandCheck>().swap(part);
    }
    parallel_sort(checks.begin(), checks.end(), [](const StrandCheck& a, const StrandCheck& b) {
        if (a.abs_loo != b.abs_loo) {
            return a.abs_loo < b.abs_loo;
        }
        return (int)a.agree < (int)b.agree;
    });
    return checks;
}

/// A range of |Lambda| in the calibration table.
struct CalibrationBin {
    /// Mean |Lambda| of the bin's strand checks.
    double mean_abs;
    /// The fraction of the bin's strand checks that agree.
    double observed;
    /// The number of strand checks in the bin.
    size_t n;
};

/// Group sorted strand checks into bins of equal count, so a long tail does not get one bin to
/// itself.
vector<CalibrationBin> bin_strand_checks(const vector<StrandCheck>& checks,
                                         const RegenotypeParams& params) {
    const size_t n_bins = max<size_t>(1, params.fit_bins);
    const size_t per_bin = max<size_t>(params.fit_min_per_bin, checks.size() / n_bins);
    vector<CalibrationBin> bins;
    for (size_t start = 0; start < checks.size(); start += per_bin) {
        const size_t stop = min(checks.size(), start + per_bin);
        double sum = 0.0;
        size_t agree = 0;
        for (size_t i = start; i < stop; ++i) {
            sum += checks[i].abs_loo;
            agree += checks[i].agree ? 1 : 0;
        }
        const size_t n = stop - start;
        bins.emplace_back(sum / (double)n, (double)agree / (double)n, n);
    }
    return bins;
}

/// Return the agreement a bin's mean |Lambda| predicts at temper `tau` and ceiling `ceil`.
double predicted_agreement(const CalibrationBin& bin, double tau, double ceil) {
    const double sig = stable_sigmoid(tau * bin.mean_abs);
    return ceil * sig + 0.5 * (1.0 - ceil);
}

/// Return the squared difference between predicted and observed agreement, weighted by bin size
/// and summed over the bins.
double calibration_cost(const vector<CalibrationBin>& bins, double tau, double ceil) {
    double acc = 0.0;
    for (const CalibrationBin& b : bins) {
        const double d = predicted_agreement(b, tau, ceil) - b.observed;
        acc += (double)b.n * d * d;
    }
    return acc;
}

}

StrandCalibration fit_calibration(const vector<PhaseSite>& sites,
                                  const unordered_set<size_t>& flipped, const LambdaTable& lambda,
                                  const RegenotypeParams& params, RegenotypeCounters& counters) {
    const vector<StrandCheck> checks = collect_strand_checks(sites, flipped, lambda);
    if (checks.size() < params.fit_min_per_bin) {
        count_limit(Limit::temper_checks, 0, checks.size(), params.fit_min_per_bin);
        counters.calibration = StrandCalibration{0.0, 1.0};
        return counters.calibration;
    }
    const vector<CalibrationBin> bins = bin_strand_checks(checks, params);
    // Search a grid over the temper alone, in steps of 0.01. `RegenotypeParams::ceiling` sets the
    // ceiling.
    const double best_ceiling = min(1.0, params.ceiling);
    double best = 0.0;
    double best_cost = calibration_cost(bins, 0.0, best_ceiling);
    int best_step = 0;
    for (int i = 1; i <= 200; ++i) {
        const double tau = i * 0.01;
        if (calibration_cost(bins, tau, best_ceiling) < best_cost) {
            best_cost = calibration_cost(bins, tau, best_ceiling);
            best = tau;
            best_step = i;
        }
    }
    if (best_step == 200) {
        // The temper is at the top of the grid searched, in hundredths.
        count_limit(Limit::temper_cap, 0, 200, 200);
    }
    counters.fit_abs_lambda.clear();
    counters.fit_observed.clear();
    counters.fit_predicted.clear();
    counters.fit_count.clear();
    for (const CalibrationBin& b : bins) {
        counters.fit_abs_lambda.push_back(b.mean_abs);
        counters.fit_observed.push_back(b.observed);
        counters.fit_predicted.push_back(predicted_agreement(b, best, best_ceiling));
        counters.fit_count.push_back(b.n);
    }
    counters.calibration = StrandCalibration{best, best_ceiling};
    return counters.calibration;
}

RunCorrelationTable::RunCorrelationTable(const vector<PhaseSite>& sites) {
    for (const PhaseSite& site : sites) {
        if (site.run != NO_RUN) {
            correlation.try_emplace(RunKey {site.phase_set, site.run}, site.run_correlation);
        }
    }
}

double RunCorrelationTable::agreement(const RunKey& a, const RunKey& b) const {
    if (a.phase_set != b.phase_set || a.run == NO_RUN || b.run == NO_RUN) {
        // Nothing orients a run against a run of another phase set, or a site in no run.
        return 0.5;
    }
    double product = 1.0;
    const size_t last = max(a.run, b.run);
    for (size_t run = min(a.run, b.run) + 1; run <= last; ++run) {
        const auto found = correlation.find(RunKey {a.phase_set, run});
        product *= found == correlation.end() ? 0.0 : found->second;
        if (product <= 1e-12) {
            // Every correlation is in [0, 1], so the product can only shrink, and stopping here
            // moves the agreement by at most 5e-13.
            break;
        }
    }
    return (1.0 + product) / 2.0;
}

ReadStrand read_strand(const ReadLambda& read, size_t site_run, bool has_own, double own_log_odds) {
    ReadStrand strand;
    strand.run.phase_set = read.phase_set;
    if (read.many_runs) {
        // The read's sites lie in more than two runs, and `run_parts` holds only two of them, so it
        // has no strand.
        return strand;
    }
    const size_t own_run = has_own ? site_run : NO_RUN;
    size_t kept = 0;
    for (const ReadLambda::RunPart& part : read.run_parts) {
        const bool own_here = own_run != NO_RUN && part.run == own_run;
        if (part.sites - (own_here ? 1 : 0) == 0) {
            continue;
        }
        ++kept;
        const double log_odds = part.lambda - (own_here ? own_log_odds : 0.0);
        const size_t kept_run = strand.run.run;
        if (kept_run == NO_RUN || part.run == site_run
            || (kept_run != site_run && fabs(log_odds) > fabs(strand.log_odds))) {
            strand.log_odds = log_odds;
            strand.run.run = part.run;
        }
    }
    if (kept < 2) {
        // The read's other sites lie in one run, or none, so its whole sum is in one frame.
        strand.log_odds = read.lambda - (has_own ? own_log_odds : 0.0);
    }
    return strand;
}

double reoriented_log_odds(double y, double agreement) {
    // logit(p sigma(y) + (1 - p) sigma(-y)), written with e^-|y| so that it cannot overflow, and so
    // that at p = 1/2 the two sides are the same arithmetic and the result is exactly 0.
    const double z = exp(-fabs(y));
    const double toward = agreement + (1.0 - agreement) * z;
    const double away = (1.0 - agreement) + agreement * z;
    const double shrunk = log(toward / away);
    return y >= 0.0 ? shrunk : -shrunk;
}

bool read_strand_usable(const ReadLambda& read, size_t phase_set) {
    if (read.multi_phase_set) {
        return false;
    }
    return phase_set == NO_PHASE_SET || read.phase_set == phase_set;
}

namespace multipass {

void TemperFit::keep(const RegenotypeCounters& counters) {
    calibration = counters.calibration;
    abs_lambda = counters.fit_abs_lambda;
    observed = counters.fit_observed;
    predicted = counters.fit_predicted;
    count = counters.fit_count;
}

void TemperFit::restore(RegenotypeCounters& counters) const {
    counters.calibration = calibration;
    counters.fit_abs_lambda = abs_lambda;
    counters.fit_observed = observed;
    counters.fit_predicted = predicted;
    counters.fit_count = count;
}

void ReadStrandTable::build_lambda(
    const vector<PhaseCall>& calls,
    const function<size_t(const string& contig, size_t phase_set)>& phase_set_id,
    const StrandCalibration& fitted, const RegenotypeParams& params) {
    lambda.clear();
    lambda_site.clear();
    lambda_phase_set.clear();
    calibration = StrandCalibration();
    if (phase_sites.empty()) {
        return;
    }
    RegenotypeCounters scratch;
    accumulate_lambda(phase_sites, phase_flips, lambda, scratch);
    for (const PhaseSite& site : phase_sites) {
        lambda_site[site.record_key] = &site;
    }
    // Let the last PhaseCall for a record win, as `PhaseTable::freeze_for_render` does.
    for (const PhaseCall& pc : calls) {
        lambda_phase_set[pc.record_key] = phase_set_id(pc.contig, pc.phase_set);
    }
    // The summed strand log-odds overstate how sure the strand is, so we temper them. Use the
    // calibration that re-genotyping used, if it ran, or else fit one here.
    if (fitted.temper > 0.0) {
        calibration = fitted;
    } else {
        RegenotypeCounters fit_scratch;
        const StrandCalibration fit =
            fit_calibration(phase_sites, phase_flips, lambda, params, fit_scratch);
        if (fit.temper > 0.0) {
            calibration = fit;
        }
    }
}

bool ReadStrandTable::site_own_strand_log_odds(size_t record_key,
                                               unordered_map<uint64_t, double>& out) const {
    if (lambda.empty() || calibration.temper <= 0.0) {
        return false;
    }
    const auto site = lambda_site.find(record_key);
    if (site == lambda_site.end()) {
        return false;
    }
    site_own_log_odds(*site->second, phase_flips.contains(record_key), out);
    return true;
}

optional<pair<int, size_t>> ReadStrandTable::read_strand_of(std::string_view read_name) const {
    if (lambda.empty() || calibration.temper <= 0.0) {
        return std::nullopt;
    }
    const auto found = lambda.find((uint64_t)std::hash<std::string_view>{}(read_name));
    if (found == lambda.end() || found->second.multi_phase_set) {
        return std::nullopt;
    }
    const double log_odds = read_strand(found->second, NO_RUN, false, 0.0).log_odds;
    if (log_odds == 0.0 || std::isnan(log_odds)) {
        return std::nullopt;
    }
    return make_pair(log_odds > 0.0 ? 0 : 1, found->second.phase_set);
}

size_t ReadStrandTable::phase_set_of(size_t record_key) const {
    const auto found = lambda_phase_set.find(record_key);
    return found != lambda_phase_set.end() ? found->second : NO_PHASE_SET;
}

double ReadStrandTable::read_strand_log_odds(size_t record_key, std::string_view read_name,
                                             const unordered_map<uint64_t, double>* site_own) const {
    if (lambda.empty() || calibration.temper <= 0.0) {
        return 0.0;
    }
    const auto key = (uint64_t)std::hash<std::string_view>{}(read_name);
    const auto found = lambda.find(key);
    const auto ps = lambda_phase_set.find(record_key);
    const size_t phase_set = ps != lambda_phase_set.end() ? ps->second : NO_PHASE_SET;
    if (found == lambda.end()) {
        // The read lies on no phased site.
        return 0.0;
    }
    if (!read_strand_usable(found->second, phase_set)) {
        // The strand of the read belongs to another phase set, which labels its strands
        // independently of this site's phase set. Return NaN, because a split homozygous site
        // drops such a read, but places a read with no strand by a coin (see
        // `build_site_anchors`).
        return std::numeric_limits<double>::quiet_NaN();
    }
    const ReadLambda& rl = found->second;
    size_t sites = rl.sites;
    // Subtract the contribution of this site, so that a site is not judged by its own evidence.
    // Keep `built` in this scope, because `site_own` can point to it.
    unordered_map<uint64_t, double> built;
    if (site_own == nullptr && site_own_strand_log_odds(record_key, built)) {
        site_own = &built;
    }
    double own_log_odds = 0.0;
    bool has_own = false;
    if (site_own != nullptr) {
        const auto mine = site_own->find(key);
        if (mine != site_own->end()) {
            own_log_odds = mine->second;
            has_own = true;
            if (sites > 0) {
                --sites;
            }
        }
    }
    if (sites == 0) {
        return 0.0;
    }
    const auto site = lambda_site.find(record_key);
    const size_t site_run = site != lambda_site.end() ? site->second->run : NO_RUN;
    if (site_run == NO_RUN) {
        // A site in no run, such as a homozygous one, has no frame to keep, so the read's whole
        // sum over its other sites counts.
        return calibration.log_odds(rl.lambda - own_log_odds);
    }
    // The site's order is in the frame of its run, so a strand from another run counts only as far
    // as read phasing orients that run as reads would.
    const ReadStrand strand = read_strand(rl, site_run, has_own, own_log_odds);
    const double y = calibration.log_odds(strand.log_odds);
    if (strand.run.run == NO_RUN || strand.run.run == site_run) {
        return y;
    }
    return reoriented_log_odds(y, correlations.agreement(RunKey {phase_set, site_run}, strand.run));
}

}

}
