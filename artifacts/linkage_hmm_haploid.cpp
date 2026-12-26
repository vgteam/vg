/** \file linkage_hmm_haploid.cpp
 *
 * The decoder of LinkageModel for a chain with a single strand: a haploid region, or a child
 * that lies on one strand of its parent.
 * The states are single panel haplotypes, so a genotype is one allele.
 */

#include "linkage_hmm_internal.hpp"

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <limits>
#include <utility>
#include <vector>

namespace vg {

using namespace std;

void LinkageModel::haploid_emission(const Site& site, size_t n_hap, vector<double>& e,
                                    vector<double>& per_allele) const {
    size_t m = n_hap;
    size_t n = site.num_alleles;

    // Shift so the best allele is exp(0) = 1, as build_emission does for genotypes. This keeps
    // the numbers in range without changing any ratio.
    double best = -numeric_limits<double>::infinity();
    for (double v : site.genotype_ln_likelihood) {
        if (std::isfinite(v)) {
            best = max(best, v);
        }
    }
    per_allele.assign(n, 0.0);
    for (size_t a = 0; a < n && a < site.genotype_ln_likelihood.size(); ++a) {
        double v = site.genotype_ln_likelihood[a];
        per_allele[a] = std::isfinite(v) && std::isfinite(best) ? exp(v - best) : 0.0;
    }

    double sum = 0.0;
    for (double v : per_allele) {
        sum += v;
    }

    // Sum over the allele the strand carries, as the diploid emission does. That gives
    // base * (sum of the likelihoods) + keep * (the likelihood of the haplotype's own allele).
    e.assign(m, 0.0);
    for (size_t a = 0; a < m; ++a) {
        const int ai = allele_at(site, a, n_hap);
        const StrandEmission s = strand_emission(ai, n, params.mutation, params.escape);
        e[a] = s.base * sum + (ai >= 0 ? s.keep * per_allele[(size_t)ai] : 0.0);
    }
}

/// Return the forward messages over single haplotypes for the sites from `from` on, one per entry
/// of `emissions`, each rescaled to sum to 1.
///
/// The first site starts from `alpha_in` where it has `m` entries, and from the uniform
/// distribution otherwise. Where a given message and the first site's reads disagree outright,
/// so that every state the message allows has zero emission, the first site starts from its reads
/// alone, as `single_viterbi` does.
static vector<vector<double>> single_forward(const LinkageModel& model,
                                             const vector<LinkageModel::Site>& sites, size_t from,
                                             const vector<vector<double>>& emissions, size_t m,
                                             const vector<double>* alpha_in) {
    const size_t n = emissions.size();
    vector<vector<double>> alpha(n);
    vector a(m, 1.0 / (double)m);
    if (alpha_in != nullptr && alpha_in->size() == m) {
        a = *alpha_in;
    }
    double sum = 0.0;
    for (size_t k = 0; k < m; ++k) {
        a[k] *= emissions[0][k];
        sum += a[k];
    }
    if (sum <= 0.0 && alpha_in != nullptr) {
        for (size_t k = 0; k < m; ++k) {
            a[k] = emissions[0][k] / (double)m;
        }
    }
    rescale(a);
    alpha[0] = a;
    for (size_t t = 1; t < n; ++t) {
        const double rho =
            model.switch_probability(site_gap(sites[from + t - 1], sites[from + t]));
        const double stay = 1.0 - rho;
        const double jump = rho / (double)m;
        double total = 0.0;
        for (double v : alpha[t - 1]) {
            total += v;
        }
        vector next(m, 0.0);
        for (size_t k = 0; k < m; ++k) {
            next[k] = (stay * alpha[t - 1][k] + jump * total) * emissions[t][k];
        }
        rescale(next);
        alpha[t] = std::move(next);
    }
    return alpha;
}

/// Return the backward message over single haplotypes at the site before `site`, from the message
/// `beta` and the `emission` at `site`, rescaled to sum to 1.
static vector<double> single_backward_step(const LinkageModel& model,
                                           const vector<LinkageModel::Site>& sites, size_t site,
                                           const vector<double>& beta,
                                           const vector<double>& emission, size_t m) {
    const double rho = model.switch_probability(site_gap(sites[site - 1], sites[site]));
    const double stay = 1.0 - rho;
    const double jump = rho / (double)m;
    vector<double> weighted(m);
    double total_w = 0.0;
    for (size_t k = 0; k < m; ++k) {
        weighted[k] = beta[k] * emission[k];
        total_w += weighted[k];
    }
    vector prev(m, 0.0);
    for (size_t k = 0; k < m; ++k) {
        prev[k] = stay * weighted[k] + jump * total_w;
    }
    rescale(prev);
    return prev;
}

/// Write a haploid site's posterior over alleles to `post`, from the mass `state_mass[a]` =
/// alpha * beta of each haplotype, or leave `post` empty where no state explains the site.
///
/// A state's mass is split by how its strand got its allele, as in `DiploidSiteMass`. The share
/// where the strand keeps its haplotype's allele goes to that allele, multiplied by the allele's
/// number of carriers to the power `freq_prior` - 1, so that `freq_prior` 0 means what it says.
/// The uniform share is spread over the alleles by likelihood.
static void single_site_posterior(const LinkageModel::Site& site, const vector<double>& emission,
                                  const vector<double>& per_allele,
                                  const vector<double>& state_mass, size_t n_hap,
                                  const LinkageModel::Params& params, vector<double>& post) {
    const size_t m = n_hap;
    const double freq_prior = site.freq_prior >= 0.0 ? site.freq_prior : params.freq_prior;
    post.assign(site.num_alleles, 0.0);
    const vector<size_t> carriers = allele_carriers(site, n_hap);
    vector known(site.num_alleles, 0.0);
    vector wild(site.num_alleles, 0.0);
    for (size_t a = 0; a < m; ++a) {
        const double g = state_mass[a];
        if (g <= 0.0 || !(emission[a] > 0.0)) {
            continue;
        }
        const int ai = allele_at(site, a, n_hap);
        const StrandEmission st =
            strand_emission(ai, site.num_alleles, params.mutation, params.escape);
        const double w = g / emission[a];
        if (ai >= 0) {
            known[(size_t)ai] += w * st.keep * per_allele[(size_t)ai];
        }
        for (size_t k = 0; k < site.num_alleles; ++k) {
            wild[k] += w * st.base * per_allele[k];
        }
    }
    double total = 0.0;
    for (size_t k = 0; k < site.num_alleles; ++k) {
        double v = known[k];
        if (carriers[k] > 1) {
            v /= pow((double)carriers[k], 1.0 - freq_prior);
        }
        post[k] = v + wild[k];
        total += post[k];
    }
    if (total > 0.0) {
        for (double& v : post) {
            v /= total;
        }
    } else {
        // The caller keeps the site's own call, as in the diploid pass.
        post.clear();
    }
}

void LinkageModel::window_haploid_posteriors(const vector<Site>& sites, size_t from, size_t to,
                                             vector<vector<double>>& out,
                                             const vector<double>* alpha_in,
                                             size_t out_base) const {
    const size_t n = to - from;
    if (n == 0) {
        return;
    }
    const size_t n_hap = panel_width(sites, from, to);
    const size_t m = n_hap;

    vector<vector<double>> emissions(n);
    vector<vector<double>> per_allele(n);
    for (size_t t = 0; t < n; ++t) {
        haploid_emission(sites[from + t], n_hap, emissions[t], per_allele[t]);
    }

    const vector<vector<double>> alpha =
        single_forward(*this, sites, from, emissions, m, alpha_in);

    // Backward, combined as we go so only one beta is held.
    vector beta(m, 1.0);
    for (size_t t = n; t-- > 0;) {
        vector<double> state_mass(m);
        for (size_t a = 0; a < m; ++a) {
            state_mass[a] = alpha[t][a] * beta[a];
        }
        single_site_posterior(sites[from + t], emissions[t], per_allele[t], state_mass, n_hap,
                              params, out[from + t - out_base]);
        if (t == 0) {
            break;
        }
        beta = single_backward_step(*this, sites, from + t, beta, emissions[t], m);
    }
}

/// Return the log scores of a haploid max-product decode at its first site, from the site's
/// `emission` and the entering message `alpha_in`.
///
/// The message multiplies the emission, as a prior over the first state, where it has `m`
/// entries. Where every state the message allows has zero emission, the message and the reads
/// disagree outright. Then the scores come from the reads alone. A decode with no live state
/// would name no haplotype anywhere, which would say the panel cannot explain a strand that it
/// explains once the parent's claim is dropped.
static vector<double> single_viterbi_start(const vector<double>& emission, size_t m,
                                           const vector<double>* alpha_in) {
    vector delta(m, NEG_INF);
    const bool have_alpha = alpha_in != nullptr && alpha_in->size() == m;
    for (size_t k = 0; k < m; ++k) {
        if (emission[k] <= 0.0) {
            continue;
        }
        const double prior = have_alpha ? (*alpha_in)[k] : 1.0 / (double)m;
        if (prior > 0.0) {
            delta[k] = log(prior) + log(emission[k]);
        }
    }
    if (have_alpha && std::ranges::none_of(delta, [](double v) { return v > NEG_INF; })) {
        for (size_t k = 0; k < m; ++k) {
            if (emission[k] > 0.0) {
                delta[k] = -log((double)m) + log(emission[k]);
            }
        }
    }
    return delta;
}

/// Return the log scores of a haploid max-product decode at the next site, from the scores
/// `delta` at the previous one, a switch probability `rho` and the next site's `emission`. Set
/// `back[k]` to the best predecessor of each state k.
///
/// With one strand, a state either stays on the same haplotype or jumps from whichever was best.
/// The diploid step needs leave-one-out maxima only because its two strands share one delta.
static vector<double> single_max_product_step(const vector<double>& delta, double rho,
                                              const vector<double>& emission,
                                              vector<uint32_t>& back) {
    const size_t m = delta.size();
    rho = min(max(rho, 1e-12), 1.0 - 1e-12);
    const double S = log(1.0 - rho + rho / (double)m);
    const double J = log(rho / (double)m);

    size_t arg_best = 0;
    double best_any = NEG_INF;
    for (size_t k = 0; k < m; ++k) {
        if (delta[k] > best_any) {
            best_any = delta[k];
            arg_best = k;
        }
    }
    vector next(m, NEG_INF);
    back.assign(m, 0);
    for (size_t k = 0; k < m; ++k) {
        if (!(emission[k] > 0.0)) {
            continue;
        }
        const double stay = delta[k] > NEG_INF ? delta[k] + S : NEG_INF;
        const double jump = best_any > NEG_INF ? best_any + J : NEG_INF;
        if (stay >= jump && stay > NEG_INF) {
            next[k] = stay + log(emission[k]);
            back[k] = (uint32_t)k;
        } else if (jump > NEG_INF) {
            next[k] = jump + log(emission[k]);
            back[k] = (uint32_t)arg_best;
        }
    }
    if (std::ranges::none_of(next, [](double v) { return v > NEG_INF; })) {
        // No state survives. Restart here, as in the diploid pass.
        for (size_t k = 0; k < m; ++k) {
            next[k] = emission[k] > 0.0 ? log(emission[k]) : NEG_INF;
            back[k] = (uint32_t)k;
        }
    }
    return next;
}

/// Return the most probable path of single haplotypes through a window, by max-product decoding,
/// starting from the entering message `alpha_in` as `single_viterbi_start` describes.
///
/// `emissions[t]` is the emission of site `from + t` over `m` haplotypes. Every site gets
/// `NO_HAPLOTYPE` where no state is possible at the window's end.
static vector<size_t> single_viterbi(const LinkageModel& model,
                                     const vector<LinkageModel::Site>& sites, size_t from,
                                     const vector<vector<double>>& emissions, size_t m,
                                     const vector<double>* alpha_in) {
    const size_t n = emissions.size();
    vector out(n, LinkageModel::NO_HAPLOTYPE);
    vector<double> delta = single_viterbi_start(emissions[0], m, alpha_in);
    vector<vector<uint32_t>> back(n);
    for (size_t t = 1; t < n; ++t) {
        const double rho =
            model.switch_probability(site_gap(sites[from + t - 1], sites[from + t]));
        delta = single_max_product_step(delta, rho, emissions[t], back[t]);
    }

    size_t best = m;
    double best_v = NEG_INF;
    for (size_t k = 0; k < m; ++k) {
        if (delta[k] > best_v) {
            best_v = delta[k];
            best = k;
        }
    }
    if (best == m) {
        return out;
    }
    // Trace the backpointers from the best final state.
    size_t cur = best;
    for (size_t t = n; t-- > 0;) {
        out[t] = cur;
        if (t > 0) {
            cur = back[t][cur];
        }
    }
    return out;
}

vector<size_t> LinkageModel::window_haploid_phasing(const vector<Site>& sites, size_t from,
                                                    size_t to, const vector<size_t>& constraint,
                                                    size_t pin_index, size_t pin,
                                                    const vector<double>* alpha_in) const {
    const size_t n = to - from;
    if (n == 0) {
        return {};
    }
    const size_t n_hap = panel_width(sites, from, to);
    const size_t m = n_hap;

    vector<vector<double>> emissions(n);
    vector<vector<double>> per_allele(n);
    for (size_t t = 0; t < n; ++t) {
        const Site& site = sites[from + t];
        haploid_emission(site, n_hap, emissions[t], per_allele[t]);
        const size_t want = (from + t) < constraint.size() ? constraint[from + t] : NO_CONSTRAINT;
        if (want == NO_CONSTRAINT) {
            continue;
        }
        // As in the diploid case, any state can carry the called allele, by keeping or mutating
        // its own. So each takes the probability that it does times the allele's likelihood.
        const double e = want < per_allele[t].size() ? per_allele[t][want] : 0.0;
        for (size_t a = 0; a < m; ++a) {
            const int ai = allele_at(site, a, n_hap);
            emissions[t][a] =
                strand_emission(ai, site.num_alleles, params.mutation, params.escape).p(want) * e;
        }
    }
    if (pin_index != (size_t)-1 && pin_index >= from && pin_index < to) {
        pin_to_state(emissions[pin_index - from], pin < m ? pin : m);
    }

    return single_viterbi(*this, sites, from, emissions, m, alpha_in);
}

}
