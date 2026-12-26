#include "linkage_hmm.hpp"
#include "linkage_hmm_internal.hpp"

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <functional>
#include <limits>
#include <numeric>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

namespace vg {

using namespace std;

double LinkageModel::switch_probability(size_t gap) const {
    if (gap < 1) {
        gap = 1;
    }
    double rho = params.rho_min
                 + (1.0 - params.rho_min) * (1.0 - exp(-(double)gap / params.scale));
    rho = min(max(rho, 0.0), 1.0);
    if (params.weight == 1.0) {
        return rho;
    }
    if (params.weight <= 0.0) {
        // Transitions are uniform, so each site's posterior is its emission.
        return 1.0;
    }
    return min(max(pow(rho, params.weight), 1e-12), 1.0);
}

StrandEmission strand_emission(int allele, size_t n, double mutation, double escape) {
    StrandEmission s;
    if (n == 0) {
        return s;
    }
    if (allele < 0) {
        s.base = escape / (double)n;
        return s;
    }
    s.allele = allele;
    if (n == 1) {
        // No other allele to mutate to.
        s.keep = 1.0;
        return s;
    }
    s.base = mutation / (double)(n - 1);
    s.keep = 1.0 - mutation - s.base;
    return s;
}

/// The per-class terms of a diploid site's emission under mutation.
///
/// Strands are classed by their haplotype's allele, with class 0 for a haplotype that does not
/// pass through the site and class x + 1 for allele x. A pair's emission depends only on its two
/// classes.
struct MutationTerms {
    /// The site's number of alleles.
    size_t n = 0;
    /// The allele distribution of a strand of each class.
    vector<StrandEmission> strand;
    /// At x, the sum over j of the likelihood of genotype (x, j). The sum is over ordered pairs,
    /// since each strand picks its allele separately.
    vector<double> row;
    /// The sum of `row`.
    double total = 0.0;
    /// P(reads | the pair of classes (cx, cy)), at cx * (n + 1) + cy.
    vector<double> table;

    /// Return the emission of a pair of strands whose haplotypes carry alleles `ai` and `bi`, or
    /// -1 for none.
    double emission(int ai, int bi) const {
        return table[(size_t)(ai + 1) * (n + 1) + (size_t)(bi + 1)];
    }
};

/// Return the terms for one diploid site with `n` alleles, from its genotype likelihoods
/// `per_genotype`, scaled so that the best is 1.
static MutationTerms mutation_terms(size_t n, const vector<double>& per_genotype,
                                    double mutation, double escape) {
    MutationTerms mt;
    mt.n = n;
    mt.strand.resize(n + 1);
    mt.strand[0] = strand_emission(-1, n, mutation, escape);
    for (size_t x = 0; x < n; ++x) {
        mt.strand[x + 1] = strand_emission((int)x, n, mutation, escape);
    }
    mt.row.assign(n, 0.0);
    for (size_t i = 0; i < n; ++i) {
        for (size_t j = 0; j < n; ++j) {
            mt.row[i] += per_genotype[LinkageModel::genotype_index(i, j)];
        }
        mt.total += mt.row[i];
    }
    // Summing P(i | x) P(j | y) L(i, j) over ordered (i, j), with
    // P(i | x) = base_x + keep_x [i == x], gives four terms. They are base_x base_y total,
    // base_x keep_y row[y], keep_x base_y row[x], and keep_x keep_y L(x, y). A strand with no
    // allele has keep 0.
    mt.table.assign((n + 1) * (n + 1), 0.0);
    for (size_t cx = 0; cx <= n; ++cx) {
        const StrandEmission& sx = mt.strand[cx];
        for (size_t cy = 0; cy <= n; ++cy) {
            const StrandEmission& sy = mt.strand[cy];
            double v = sx.base * sy.base * mt.total;
            if (sy.allele >= 0) {
                v += sx.base * sy.keep * mt.row[(size_t)sy.allele];
            }
            if (sx.allele >= 0) {
                v += sx.keep * sy.base * mt.row[(size_t)sx.allele];
            }
            if (sx.allele >= 0 && sy.allele >= 0) {
                v += sx.keep * sy.keep
                     * per_genotype[LinkageModel::genotype_index((size_t)sx.allele,
                                                                 (size_t)sy.allele)];
            }
            mt.table[cx * (n + 1) + cy] = v;
        }
    }
    return mt;
}

void genotype_alleles(size_t genotype, size_t& i, size_t& j) {
    j = 0;
    while (LinkageModel::genotype_index(0, j + 1) <= genotype) {
        ++j;
    }
    i = genotype - (j * (j + 1) / 2);
}

size_t genotype_of(size_t ploidy, size_t i, size_t j) {
    return ploidy == 1 ? i : LinkageModel::genotype_index(i, j);
}

void rescale(vector<double>& v) {
    double sum = 0.0;
    for (double x : v) {
        sum += x;
    }
    if (sum <= 0.0) {
        sum = 1.0;
    }
    for (double& x : v) {
        x /= sum;
    }
}

/// Fill `per_genotype` with a site's genotype likelihoods, shifted so the best is exp(0) = 1.
static void build_emission_scale(const LinkageModel::Site& site, vector<double>& per_genotype) {
    double best = -numeric_limits<double>::infinity();
    for (double v : site.genotype_ln_likelihood) {
        if (std::isfinite(v)) {
            best = max(best, v);
        }
    }
    per_genotype.assign(site.genotype_ln_likelihood.size(), 0.0);
    if (std::isfinite(best)) {
        for (size_t g = 0; g < site.genotype_ln_likelihood.size(); ++g) {
            double v = site.genotype_ln_likelihood[g];
            per_genotype[g] = std::isfinite(v) ? exp(v - best) : 0.0;
        }
    }
}

/// Return the index of each haplotype in `act` within `where`, a scratch vector of m entries of -1
/// that the caller resets with `unmark`.
static void mark(const vector<uint32_t>& act, vector<int>& where) {
    for (size_t i = 0; i < act.size(); ++i) {
        where[act[i]] = (int)i;
    }
}
static void unmark(const vector<uint32_t>& act, vector<int>& where) {
    for (uint32_t h : act) {
        where[h] = -1;
    }
}

/// Apply the pair transition from `in`, over the ordered pairs of the haplotypes `prev` at
/// i * p + j, to `out`, over the ordered pairs of `next` at i * q + j, for a panel of `m`
/// haplotypes. `where` is a scratch vector of m entries of -1, left as it was found.
///
/// Each strand's transition is T = (1-rho) I + (rho/m) 1. So the sum over previous ordered pairs
/// collapses to four terms, and the step is O(p^2 + q^2) rather than O(p^2 q^2). Probability that
/// would move to a haplotype `next` does not hold is dropped. `in` may be a forward message or,
/// run backward, a backward message times the emission.
static void kept_transition(const vector<double>& in, const vector<uint32_t>& prev,
                            const vector<uint32_t>& next, size_t m, double rho,
                            vector<int>& where, vector<double>& out) {
    const double stay = 1.0 - rho;
    const double jump = rho / (double)m;
    const size_t p = prev.size();
    const size_t q = next.size();
    vector row(p, 0.0);
    vector col(p, 0.0);
    double total = 0.0;
    for (size_t i = 0; i < p; ++i) {
        for (size_t j = 0; j < p; ++j) {
            double v = in[i * p + j];
            row[i] += v;
            col[j] += v;
            total += v;
        }
    }
    mark(prev, where);
    out.assign(q * q, 0.0);
    for (size_t i = 0; i < q; ++i) {
        const int ia = where[next[i]];
        const double row_a = ia >= 0 ? row[(size_t)ia] : 0.0;
        for (size_t j = 0; j < q; ++j) {
            const int jb = where[next[j]];
            const double col_b = jb >= 0 ? col[(size_t)jb] : 0.0;
            const double kept = ia >= 0 && jb >= 0 ? in[(size_t)ia * p + (size_t)jb] : 0.0;
            out[i * q + j] = stay * stay * kept
                             + stay * jump * row_a
                             + jump * stay * col_b
                             + jump * jump * total;
        }
    }
    unmark(prev, where);
}

/// Return the haplotypes 0 to m - 1.
static vector<uint32_t> every_haplotype(size_t m) {
    vector<uint32_t> all(m);
    std::iota(all.begin(), all.end(), 0);
    return all;
}

void transition_apply(const vector<double>& in, size_t m,
                      double rho, vector<double>& out) {
    const vector<uint32_t> all = every_haplotype(m);
    vector<int> where(m, -1);
    kept_transition(in, all, all, m, rho, where, out);
}

namespace {

/// The best two values along one axis of a table, with their indices.
///
/// The leave-one-out maximum of the axis at index i is `second` where i is `arg`, and `best`
/// elsewhere.
struct Top2 {
    double best = NEG_INF;
    double second = NEG_INF;
    size_t arg = 0;
    size_t arg2 = 0;
};

/// Return the best two of the `n` values at `v`, `stride` apart. A stride of 1 walks a row of a
/// table, and a stride of the row length walks a column.
Top2 top2_of(const double* v, size_t n, size_t stride) {
    Top2 t;
    for (size_t i = 0; i < n; ++i) {
        double x = v[i * stride];
        if (x > t.best) {
            t.second = t.best;
            t.arg2 = t.arg;
            t.best = x;
            t.arg = i;
        } else if (x > t.second) {
            t.second = x;
            t.arg2 = i;
        }
    }
    return t;
}

} // namespace

size_t panel_width(const vector<LinkageModel::Site>& sites, size_t from, size_t to) {
    size_t n_hap = 0;
    for (size_t t = from; t < to; ++t) {
        n_hap = max(n_hap, sites[t].haplotype_allele.size());
    }
    return n_hap;
}

vector<size_t> allele_carriers(const LinkageModel::Site& site, size_t n_hap) {
    vector<size_t> carriers(site.num_alleles, 0);
    for (size_t h = 0; h < n_hap && h < site.haplotype_allele.size(); ++h) {
        const int allele = site.haplotype_allele[h];
        if (allele >= 0 && (size_t)allele < site.num_alleles) {
            carriers[(size_t)allele] += 1;
        }
    }
    return carriers;
}

/// A ledger of one diploid site's posterior mass per genotype, from which the site's posterior is
/// read once every state's mass is added.
///
/// Each state's mass g = alpha * beta is shared among the genotypes its strands could carry, in
/// proportion to P(i | a) P(j | b) L(i, j). The four terms of that product (see `mutation_terms`)
/// are kept apart, because the frequency prior treats them differently:
/// - Both strands keep their haplotypes' alleles. The mass goes to the genotype the pair spells,
///   and counts towards its multiplicity.
/// - One strand keeps allele k and the other takes any allele. The mass is spread over (k, j) by
///   likelihood, and rescaled by the number of k's carriers.
/// - Both take any allele. The mass is spread over every genotype by likelihood, unrescaled.
///
/// The uniform part of a strand's distribution includes its own allele, so a little of the mass
/// of a pair that spells the genotype is counted in the second or third term rather than the first.
/// That is at most mutation / (n - 1) of it.
class DiploidSiteMass {
public:
    /// Start an empty ledger for a site with genotype likelihoods `per_genotype`, scaled so that
    /// the best is 1, decoded over `n_hap` haplotypes per strand.
    DiploidSiteMass(const LinkageModel::Site& site, const vector<double>& per_genotype,
                    size_t n_hap, double mutation, double escape)
        : site(site), per_genotype(per_genotype), n_hap(n_hap),
          mt(mutation_terms(site.num_alleles, per_genotype, mutation, escape)),
          known(site.genotype_ln_likelihood.size(), 0.0),
          multiplicity(site.genotype_ln_likelihood.size(), 0),
          kept(site.num_alleles, 0.0) {}

    /// Add the mass alpha * beta of the ordered pairs of the haplotypes in `active`, at i * k + j
    /// for k haplotypes.
    ///
    /// Where `pruned`, `active` may leave out some of the panel, and the frequency prior's
    /// multiplicity is set as the whole panel would count it, from the carriers over the panel:
    /// the whole panel counts every pair with positive mass, which is every pair whose emission is
    /// positive.
    void add_states(const vector<uint32_t>& active, const vector<double>& alpha,
                    const vector<double>& beta, bool pruned) {
        const size_t n = site.num_alleles;
        if (n == 0) {
            return;
        }
        const size_t k = active.size();
        for (size_t i = 0; i < k; ++i) {
            const int ai = allele_at(site, active[i], n_hap);
            for (size_t j = 0; j < k; ++j) {
                const double g = alpha[i * k + j] * beta[i * k + j];
                if (g > 0.0) {
                    add_state(ai, allele_at(site, active[j], n_hap), g);
                }
            }
        }
        if (!pruned) {
            return;
        }
        const vector<size_t> carriers = allele_carriers(site, n_hap);
        std::fill(multiplicity.begin(), multiplicity.end(), 0);
        for (size_t x = 0; x < n; ++x) {
            for (size_t y = 0; y < n; ++y) {
                if (mt.emission((int)x, (int)y) > 0.0) {
                    multiplicity[LinkageModel::genotype_index(x, y)] += carriers[x] * carriers[y];
                }
            }
        }
    }

    /// Write the site's posterior over genotypes to `post`, with the frequency exponent
    /// `freq_prior` applied, or leave `post` empty where the site has no mass.
    void posterior(double freq_prior, vector<double>& post) const {
        const vector<double> wild = spread_wild_mass(freq_prior);
        post.assign(site.genotype_ln_likelihood.size(), 0.0);
        // Rescale the known-known mass by multiplicity^(freq_prior - 1), the allele-frequency
        // prior.
        double total = 0.0;
        for (size_t idx = 0; idx < post.size(); ++idx) {
            double k = known[idx];
            if (multiplicity[idx] > 1) {
                k /= pow((double)multiplicity[idx], 1.0 - freq_prior);
            }
            post[idx] = k + wild[idx];
            total += post[idx];
        }
        if (total > 0.0) {
            for (double& v : post) {
                v /= total;
            }
        } else {
            post.clear();
        }
    }

private:
    /// Add mass `g` of one state whose strands' haplotypes carry alleles `ai` and `bi`, or -1 for
    /// none.
    void add_state(int ai, int bi, double g) {
        const StrandEmission& sa = mt.strand[(size_t)(ai + 1)];
        const StrandEmission& sb = mt.strand[(size_t)(bi + 1)];
        const double e = mt.emission(ai, bi);
        if (!(e > 0.0)) {
            return;
        }
        // g / e is the mass per unit of P(i | a) P(j | b) L(i, j).
        const double w = g / e;
        if (ai >= 0 && bi >= 0) {
            const size_t idx = LinkageModel::genotype_index((size_t)ai, (size_t)bi);
            known[idx] += w * sa.keep * sb.keep * per_genotype[idx];
            multiplicity[idx] += 1;
            kept[(size_t)ai] += w * sa.keep * sb.base;
            kept[(size_t)bi] += w * sa.base * sb.keep;
        } else if (ai >= 0) {
            kept[(size_t)ai] += w * sa.keep * sb.base;
        } else if (bi >= 0) {
            kept[(size_t)bi] += w * sa.base * sb.keep;
        }
        free_mass += w * sa.base * sb.base;
    }

    /// Return the mass of each genotype in which at least one strand took any allele, spread by
    /// likelihood.
    vector<double> spread_wild_mass(double freq_prior) const {
        const size_t n = site.num_alleles;
        vector wild(site.genotype_ln_likelihood.size(), 0.0);
        if (n == 0) {
            return wild;
        }
        // Mass where one strand keeps its haplotype's allele k and the other takes any allele
        // arises once for each haplotype that carries k. So the number of k's carriers acts as a
        // frequency prior on it, and the mass is rescaled by carriers^(freq_prior - 1).
        const vector<size_t> carriers = allele_carriers(site, n_hap);
        for (size_t k = 0; k < n; ++k) {
            if (kept[k] <= 0.0) {
                continue;
            }
            double share = kept[k];
            if (carriers[k] > 1) {
                // At freq_prior 1 this changes nothing; above 1 it strengthens the prior.
                share /= pow((double)carriers[k], 1.0 - freq_prior);
            }
            for (size_t j = 0; j < n; ++j) {
                const size_t idx = LinkageModel::genotype_index(k, j);
                wild[idx] += share * per_genotype[idx];
            }
        }
        if (free_mass > 0.0) {
            for (size_t j = 0; j < n; ++j) {
                for (size_t i = 0; i <= j; ++i) {
                    // Over ordered pairs, so a heterozygote is reached twice.
                    const size_t idx = LinkageModel::genotype_index(i, j);
                    wild[idx] += free_mass * per_genotype[idx] * (i == j ? 1.0 : 2.0);
                }
            }
        }
        return wild;
    }

    const LinkageModel::Site& site;
    /// The site's genotype likelihoods, scaled so the best is 1.
    const vector<double>& per_genotype;
    size_t n_hap;
    /// The site's emission terms, which give each strand's allele distribution.
    MutationTerms mt;
    /// Per genotype, the mass from states whose two strands keep their haplotypes' alleles.
    vector<double> known;
    /// Per genotype, how many ordered pairs of haplotypes spell it.
    vector<size_t> multiplicity;
    /// Per allele k, the mass from states where one strand keeps k and the other takes any allele.
    vector<double> kept;
    /// The mass from states where both strands take any allele.
    double free_mass = 0.0;
};

void pin_to_state(vector<double>& emission, size_t state) {
    const double keep = state < emission.size() ? emission[state] : 0.0;
    if (keep > 0.0) {
        const size_t states = emission.size();
        emission.assign(states, 0.0);
        emission[state] = keep;
    }
}

/// Return the frequency-prior exponent of a diploid site on `n_hap` haplotypes.
///
/// A site's own exponent is bounded so that mass * multiplicity^(f - 1), with mass <= 1 and
/// multiplicity <= n_hap^2, stays under e^690 and sums over genotypes cannot overflow.
static double diploid_freq_prior(const LinkageModel::Site& site, size_t n_hap,
                                 const LinkageModel::Params& params) {
    return site.freq_prior >= 0.0
               ? std::min(site.freq_prior,
                          1.0 + 690.0 / std::log(std::max(4.0, (double)n_hap * (double)n_hap)))
               : params.freq_prior;
}

//------------------------------------------------------------------------------
// The diploid pair model
//
// The states of a site are the ordered pairs of the panel haplotypes it keeps. With
// `Params::haplotypes` k below the panel width m, a site keeps the k haplotypes most likely on a
// single strand, plus a carrier of each plausible allele and any haplotype a pin names, so it
// costs O(m + k^2) rather than O(m^2); otherwise it keeps the whole panel. The pair transition
// keeps its factorised form over the kept pairs; mass that would move to a haplotype the next
// site does not keep is dropped.

/// A site's emission by pair of strand classes, at cx * (n + 1) + cy, with class 0 for a haplotype
/// that does not pass through the site and x + 1 for allele x. With `want` a genotype, each class
/// pair takes the probability that its strands carry the genotype's alleles, in either order,
/// times the genotype's likelihood; every pair can, by keeping or mutating each strand's allele.
static void class_emission(const LinkageModel::Site& site, const vector<double>& per_genotype,
                           size_t want, const LinkageModel::Params& params, vector<double>& table) {
    const size_t n = site.num_alleles;
    if (want == LinkageModel::NO_CONSTRAINT) {
        table = mutation_terms(n, per_genotype, params.mutation, params.escape).table;
        return;
    }
    size_t wi = 0;
    size_t wj = 0;
    genotype_alleles(want, wi, wj);
    vector<StrandEmission> strand(n + 1);
    for (size_t c = 0; c <= n; ++c) {
        strand[c] = strand_emission((int)c - 1, n, params.mutation, params.escape);
    }
    const double l = want < per_genotype.size() ? per_genotype[want] : 0.0;
    table.assign((n + 1) * (n + 1), 0.0);
    for (size_t cx = 0; cx <= n; ++cx) {
        for (size_t cy = 0; cy <= n; ++cy) {
            double p = strand[cx].p(wi) * strand[cy].p(wj);
            if (wi != wj) {
                p += strand[cx].p(wj) * strand[cy].p(wi);
            }
            table[cx * (n + 1) + cy] = p * l;
        }
    }
}

/// The most haplotypes a site can keep for `pair_viterbi`, since its backpointers are 16 bits.
static constexpr size_t MAX_PAIR_PANEL = (size_t)numeric_limits<uint16_t>::max() + 1;

/// One window of the pair model: per site, its class table, genotype likelihoods scaled so the best
/// is 1, kept haplotypes, and the emission of their ordered pairs at i * k + j.
struct PairWindow {
    vector<vector<double>> table;
    vector<vector<double>> per_genotype;
    vector<vector<uint32_t>> active;
    vector<vector<double>> emission;
};

/// Return the class of haplotype `h` at a site.
static inline size_t strand_class(const LinkageModel::Site& site, size_t h, size_t m) {
    return (size_t)(allele_at(site, h, m) + 1);
}

/// The ln-likelihood margin under the site's best genotype within which a genotype's alleles are
/// kept covered when a site keeps fewer than the whole panel.
static constexpr double PLAUSIBLE_LN_MARGIN = 6.9;
/// The most alleles a site keeps covered, taken from its genotypes in order of likelihood.
static constexpr size_t PLAUSIBLE_ALLELE_CAP = 8;

/// Return the alleles of the genotypes within `PLAUSIBLE_LN_MARGIN` of a site's best, most likely
/// first and at most `PLAUSIBLE_ALLELE_CAP`, or the alleles of its constrained genotype.
static vector<size_t> plausible_alleles(const LinkageModel::Site& site, size_t index,
                                        const vector<size_t>* constraint) {
    vector<size_t> out;
    auto add = [&](size_t g) {
        size_t x = 0;
        size_t y = 0;
        genotype_alleles(g, x, y);
        for (size_t a : {x, y}) {
            if (a < site.num_alleles && std::find(out.begin(), out.end(), a) == out.end()
                && out.size() < PLAUSIBLE_ALLELE_CAP) {
                out.push_back(a);
            }
        }
    };
    if (constraint != nullptr && index < constraint->size()
        && (*constraint)[index] != LinkageModel::NO_CONSTRAINT) {
        add((*constraint)[index]);
        return out;
    }
    const vector<double>& ll = site.genotype_ln_likelihood;
    double best = -numeric_limits<double>::infinity();
    for (double v : ll) {
        if (std::isfinite(v)) {
            best = max(best, v);
        }
    }
    if (!std::isfinite(best)) {
        return out;
    }
    vector<size_t> order;
    for (size_t g = 0; g < ll.size(); ++g) {
        if (std::isfinite(ll[g]) && ll[g] >= best - PLAUSIBLE_LN_MARGIN) {
            order.push_back(g);
        }
    }
    std::stable_sort(order.begin(), order.end(), [&](size_t x, size_t y) { return ll[x] > ll[y]; });
    for (size_t g : order) {
        add(g);
    }
    return out;
}

/// Choose each site's active haplotypes: the `k` with the highest single-strand posterior (ties
/// to the lower index), plus those in `forced[t]`.
///
/// The ranking is three single-strand forward-backward passes, each with the per-strand
/// transition: both strands against the panel's allele frequencies, then strand B given strand A
/// copies pass 1's best haplotype, then strand A given B's posterior alleles. A haplotype's
/// emission given the other strand's class distribution q is e(h) = sum_c q(c) E(class(h), c).
/// The k are taken from the A and B rankings in turn. A site where every state is impossible
/// restarts the messages from uniform, so one impossible site does not blank the rest.
static void choose_active(const LinkageModel& model, const vector<LinkageModel::Site>& sites,
                          size_t from, size_t m, size_t k, const vector<double>* single_in,
                          const vector<vector<uint32_t>>& forced, PairWindow& w,
                          const vector<size_t>* constraint = nullptr) {
    const size_t n = w.table.size();
    // Each haplotype's single-strand emission, with the other strand's class drawn from
    // `other[t]`, a distribution over the site's classes.
    auto emissions_given = [&](const vector<vector<double>>& other) {
        vector<vector<double>> e(n, vector<double>(m, 0.0));
        for (size_t t = 0; t < n; ++t) {
            const LinkageModel::Site& site = sites[from + t];
            const size_t classes = site.num_alleles + 1;
            vector<double> by_class(classes, 0.0);
            for (size_t cx = 0; cx < classes; ++cx) {
                for (size_t cy = 0; cy < classes; ++cy) {
                    by_class[cx] += other[t][cy] * w.table[t][cx * classes + cy];
                }
            }
            for (size_t h = 0; h < m; ++h) {
                e[t][h] = by_class[strand_class(sites[from + t], h, m)];
            }
        }
        return e;
    };
    // The class distribution of a per-haplotype distribution at each site.
    auto classes_of = [&](const vector<vector<double>>& per_hap) {
        vector<vector<double>> c(n);
        for (size_t t = 0; t < n; ++t) {
            c[t].assign(sites[from + t].num_alleles + 1, 0.0);
            double s = 0.0;
            for (size_t h = 0; h < m; ++h) {
                c[t][strand_class(sites[from + t], h, m)] += per_hap[t][h];
                s += per_hap[t][h];
            }
            for (double& x : c[t]) {
                x = s > 0.0 ? x / s : 0.0;
            }
        }
        return c;
    };
    auto normalise = [&](vector<double>& v) {
        double s = 0.0;
        for (double x : v) {
            s += x;
        }
        if (s > 0.0) {
            for (double& x : v) {
                x /= s;
            }
        } else {
            std::fill(v.begin(), v.end(), 1.0 / (double)m);
        }
    };
    // Single-strand forward-backward posteriors under emissions `e`.
    auto posterior_of = [&](const vector<vector<double>>& e) {
        vector<vector<double>> alpha(n);
        vector<double> a(m, 1.0 / (double)m);
        if (single_in != nullptr && single_in->size() == m) {
            a = *single_in;
        }
        for (size_t t = 0; t < n; ++t) {
            if (t > 0) {
                const double rho = model.switch_probability(
                    site_gap(sites[from + t - 1], sites[from + t]));
                double total = 0.0;
                for (double x : a) {
                    total += x;
                }
                for (double& x : a) {
                    x = (1.0 - rho) * x + rho / (double)m * total;
                }
            }
            for (size_t h = 0; h < m; ++h) {
                a[h] *= e[t][h];
            }
            normalise(a);
            alpha[t] = a;
        }
        vector<double> beta(m, 1.0 / (double)m);
        for (size_t t = n; t-- > 0;) {
            for (size_t h = 0; h < m; ++h) {
                alpha[t][h] *= beta[h];
            }
            normalise(alpha[t]);
            if (t == 0) {
                break;
            }
            const double rho =
                model.switch_probability(site_gap(sites[from + t - 1], sites[from + t]));
            double total = 0.0;
            for (size_t h = 0; h < m; ++h) {
                beta[h] *= e[t][h];
                total += beta[h];
            }
            for (double& x : beta) {
                x = (1.0 - rho) * x + rho / (double)m * total;
            }
            normalise(beta);
        }
        return alpha;
    };

    // Pass 1: each strand alone, the other strand drawn from the panel's allele frequencies.
    vector<vector<double>> panel(n);
    for (size_t t = 0; t < n; ++t) {
        panel[t].assign(sites[from + t].num_alleles + 1, 0.0);
        for (size_t h = 0; h < m; ++h) {
            panel[t][strand_class(sites[from + t], h, m)] += 1.0 / (double)m;
        }
    }
    vector<vector<double>> first = posterior_of(emissions_given(panel));
    // Pass 2: strand B given strand A copies pass 1's best haplotype at each site. Conditioning
    // on that hard choice breaks the symmetry between the strands, so B ranks the complement.
    vector<vector<double>> a_top(n);
    for (size_t t = 0; t < n; ++t) {
        const size_t best = (size_t)(std::max_element(first[t].begin(), first[t].end())
                                     - first[t].begin());
        a_top[t].assign(sites[from + t].num_alleles + 1, 0.0);
        a_top[t][strand_class(sites[from + t], best, m)] = 1.0;
        vector<double>().swap(first[t]);
    }
    const vector<vector<double>> post_b = posterior_of(emissions_given(a_top));
    // Pass 3: strand A again, given B's posterior alleles.
    const vector<vector<double>> post_a = posterior_of(emissions_given(classes_of(post_b)));

    vector<uint32_t> order_a(m);
    vector<uint32_t> order_b(m);
    const size_t half = std::min(k, m);
    w.active.assign(n, {});
    for (size_t t = 0; t < n; ++t) {
        const vector<double>& pa = post_a[t];
        const vector<double>& pb = post_b[t];
        auto rank = [&](vector<uint32_t>& order, const vector<double>& post) {
            std::iota(order.begin(), order.end(), 0);
            std::partial_sort(order.begin(), order.begin() + (ptrdiff_t)half, order.end(),
                              [&](uint32_t x, uint32_t y) {
                                  return post[x] > post[y] || (post[x] == post[y] && x < y);
                              });
        };
        rank(order_a, pa);
        rank(order_b, pb);
        // Take the two rankings in turn until k haplotypes are chosen.
        vector<uint32_t>& act = w.active[t];
        vector<char> taken(m, 0);
        for (size_t r = 0; r < half && act.size() < k; ++r) {
            for (uint32_t h : {order_a[r], order_b[r]}) {
                if (!taken[h] && act.size() < k) {
                    taken[h] = 1;
                    act.push_back(h);
                }
            }
        }
        act.insert(act.end(), forced[t].begin(), forced[t].end());
        // Coverage: every allele the site's reads could plausibly call keeps its best-ranked
        // carrier, so a rare allele is not lost behind k common haplotypes.
        for (size_t allele : plausible_alleles(sites[from + t], from + t, constraint)) {
            size_t best_h = m;
            for (size_t h = 0; h < m; ++h) {
                if (allele_at(sites[from + t], h, m) == (int)allele
                    && (best_h == m || pa[h] + pb[h] > pa[best_h] + pb[best_h])) {
                    best_h = h;
                }
            }
            if (best_h < m) {
                act.push_back((uint32_t)best_h);
            }
        }
        std::sort(act.begin(), act.end());
        act.erase(std::unique(act.begin(), act.end()), act.end());
    }
}

/// Fill `e` with a site's emission over the ordered pairs of the haplotypes `act`, at i * k + j,
/// from its class table (see `class_emission`).
static void pair_emission(const LinkageModel::Site& site, const vector<double>& table,
                          const vector<uint32_t>& act, size_t m, vector<double>& e) {
    const size_t classes = site.num_alleles + 1;
    const size_t k = act.size();
    vector<size_t> cls(k);
    for (size_t i = 0; i < k; ++i) {
        cls[i] = strand_class(site, act[i], m);
    }
    e.resize(k * k);
    for (size_t i = 0; i < k; ++i) {
        for (size_t j = 0; j < k; ++j) {
            e[i * k + j] = table[cls[i] * classes + cls[j]];
        }
    }
}

/// Fill each site's emission over its active pairs from its class table.
static void fill_active_emissions(const vector<LinkageModel::Site>& sites, size_t from, size_t m,
                                  PairWindow& w) {
    const size_t n = w.table.size();
    w.emission.assign(n, {});
    for (size_t t = 0; t < n; ++t) {
        pair_emission(sites[from + t], w.table[t], w.active[t], m, w.emission[t]);
    }
}

/// Return the pair each site's pin fixes, or (m, m) where the site has no pin or its pin is
/// declined, and count the pins applied and declined. A pin is declined where it names no
/// haplotype on a strand, or the pinned pair cannot carry the site's constrained genotype; the
/// site is then only constrained. In a group whose only pinned site is its parent, a declined pin
/// leaves the group free to swap its strands relative to the parent.
///
/// The pinned sites are those an earlier level already chose. A chosen site's phase is already in
/// the VCF, so letting the path re-orient it would decode this level's sites in a frame nothing
/// else uses. `tables[t]`, the class table of `class_emission`, belongs to site `from + t`.
static vector<pair<size_t, size_t>> site_pins(const vector<LinkageModel::Site>& sites,
                                              size_t from, size_t m,
                                              const vector<vector<double>>& tables,
                                              LinkageCounters& counters) {
    vector<pair<size_t, size_t>> pins(tables.size(), {m, m});
    for (size_t t = 0; t < tables.size(); ++t) {
        const LinkageModel::Site& site = sites[from + t];
        if (!site.pinned) {
            continue;
        }
        const size_t pa = site.pin_first;
        const size_t pb = site.pin_second;
        const size_t classes = site.num_alleles + 1;
        if (pa >= m || pb >= m
            || tables[t][strand_class(site, pa, m) * classes + strand_class(site, pb, m)] <= 0.0) {
            ++counters.pin_declined;
            continue;
        }
        ++counters.pin_applied;
        pins[t] = {pa, pb};
    }
    return pins;
}

/// Return a pair message over m * m states marginalised to one strand, for choosing active
/// haplotypes, or empty if `pair` is not over m * m states.
static vector<double> single_strand_marginal(const vector<double>* pair, size_t m) {
    vector<double> out;
    if (pair == nullptr || pair->size() != m * m) {
        return out;
    }
    out.assign(m, 0.0);
    for (size_t a = 0; a < m; ++a) {
        for (size_t b = 0; b < m; ++b) {
            out[a] += (*pair)[a * m + b];
            out[b] += (*pair)[a * m + b];
        }
    }
    return out;
}

/// Add the haplotypes of the largest entry of a pair message over m * m states to `forced`.
static void force_message_argmax(const vector<double>* pair, size_t m, vector<uint32_t>& forced) {
    if (pair == nullptr || pair->size() != m * m) {
        return;
    }
    const size_t best = (size_t)(std::max_element(pair->begin(), pair->end()) - pair->begin());
    forced.push_back((uint32_t)(best / m));
    forced.push_back((uint32_t)(best % m));
}

/// Posteriors over one window of diploid sites, keeping `k` haplotypes per site, or all `m` where
/// k is 0 or at least m; see `window_posteriors`.
static void pair_window_posteriors(const LinkageModel& model,
                                     const LinkageModel::Params& params,
                                     const vector<LinkageModel::Site>& sites, size_t from,
                                     size_t to, size_t m, size_t k,
                                     vector<vector<double>>& out, const vector<double>* alpha_in,
                                     size_t out_base) {
    const size_t n = to - from;
    PairWindow w;
    w.table.resize(n);
    w.per_genotype.resize(n);
    for (size_t t = 0; t < n; ++t) {
        build_emission_scale(sites[from + t], w.per_genotype[t]);
        class_emission(sites[from + t], w.per_genotype[t], LinkageModel::NO_CONSTRAINT, params,
                       w.table[t]);
    }
    const bool pruned = k > 0 && k < m;
    if (pruned) {
        vector<vector<uint32_t>> forced(n);
        force_message_argmax(alpha_in, m, forced[0]);
        const vector<double> single_in = single_strand_marginal(alpha_in, m);
        choose_active(model, sites, from, m, k, single_in.empty() ? nullptr : &single_in, forced,
                      w);
    } else {
        w.active.assign(n, every_haplotype(m));
    }
    fill_active_emissions(sites, from, m, w);

    vector<int> where(m, -1);
    // Forward.
    vector<vector<double>> alpha(n);
    {
        const vector<uint32_t>& act = w.active[0];
        const size_t q = act.size();
        vector<double> a(q * q, 1.0 / (double)(m * m));
        if (alpha_in != nullptr && alpha_in->size() == m * m) {
            for (size_t i = 0; i < q; ++i) {
                for (size_t j = 0; j < q; ++j) {
                    a[i * q + j] = (*alpha_in)[(size_t)act[i] * m + act[j]];
                }
            }
        }
        for (size_t s = 0; s < q * q; ++s) {
            a[s] *= w.emission[0][s];
        }
        rescale(a);
        alpha[0] = std::move(a);
    }
    for (size_t t = 1; t < n; ++t) {
        const double rho =
            model.switch_probability(site_gap(sites[from + t - 1], sites[from + t]));
        vector<double> moved;
        kept_transition(alpha[t - 1], w.active[t - 1], w.active[t], m, rho, where, moved);
        for (size_t s = 0; s < moved.size(); ++s) {
            moved[s] *= w.emission[t][s];
        }
        rescale(moved);
        alpha[t] = std::move(moved);
    }
    // Backward, combined as we go.
    vector<double> beta(w.active[n - 1].size() * w.active[n - 1].size(), 1.0);
    for (size_t t = n; t-- > 0;) {
        const LinkageModel::Site& site = sites[from + t];
        const double freq_prior = diploid_freq_prior(site, m, params);
        DiploidSiteMass mass(site, w.per_genotype[t], m, params.mutation, params.escape);
        mass.add_states(w.active[t], alpha[t], beta, pruned);
        mass.posterior(freq_prior, out[from + t - out_base]);
        if (t == 0) {
            break;
        }
        const double rho =
            model.switch_probability(site_gap(sites[from + t - 1], sites[from + t]));
        vector<double> weighted(beta.size());
        for (size_t s = 0; s < beta.size(); ++s) {
            weighted[s] = beta[s] * w.emission[t][s];
        }
        vector<double> prev;
        kept_transition(weighted, w.active[t], w.active[t - 1], m, rho, where, prev);
        rescale(prev);
        beta = std::move(prev);
    }
}

/// Return the most probable path of ordered pairs through a window, by max-product decoding over
/// each site's kept pairs. Every site gets `NO_HAPLOTYPE` on both strands where no state is
/// possible at the window's end.
///
/// The best predecessor of a state is the best of four moves: both strands stay, one stays and
/// the other moves to any haplotype but its own, or both move. The best two scores of each row and
/// column of the previous site give each move's best in O(1), so a step is O(p^2 + q^2) rather
/// than O(p^2 q^2).
static vector<LinkageModel::Phase> pair_viterbi(const LinkageModel& model,
                                                  const vector<LinkageModel::Site>& sites,
                                                  size_t from, const PairWindow& w, size_t m) {
    const size_t n = w.emission.size();
    vector<LinkageModel::Phase> out(n);
    vector<double> delta(w.emission[0].size(), NEG_INF);
    for (size_t s = 0; s < delta.size(); ++s) {
        if (w.emission[0][s] > 0.0) {
            delta[s] = -log((double)(m * m)) + log(w.emission[0][s]);
        }
    }
    // Per state, the index of each strand's haplotype among the previous site's kept haplotypes.
    vector<vector<uint16_t>> back_a(n);
    vector<vector<uint16_t>> back_b(n);
    vector<int> where(m, -1);
    for (size_t t = 1; t < n; ++t) {
        const vector<uint32_t>& prev = w.active[t - 1];
        const vector<uint32_t>& next = w.active[t];
        const size_t p = prev.size();
        const size_t q = next.size();
        const double rho =
            model.switch_probability(site_gap(sites[from + t - 1], sites[from + t]));
        const double stay = 1.0 - rho + rho / (double)m;
        const double ln_stay = stay > 0.0 ? log(stay) : NEG_INF;
        const double ln_jump = rho > 0.0 ? log(rho / (double)m) : NEG_INF;
        vector<Top2> rows(p);
        vector<Top2> cols(p);
        for (size_t i = 0; i < p; ++i) {
            rows[i] = top2_of(&delta[i * p], p, 1);
            cols[i] = top2_of(&delta[i], p, p);
        }
        mark(prev, where);
        vector<double> next_delta(q * q, NEG_INF);
        back_a[t].assign(q * q, 0);
        back_b[t].assign(q * q, 0);
        vector<double> row_excl(p);
        vector<uint32_t> row_excl_arg(p);
        for (size_t j = 0; j < q; ++j) {
            const uint32_t bp = next[j];
            for (size_t i = 0; i < p; ++i) {
                const bool hit = prev[rows[i].arg] == bp;
                row_excl[i] = hit ? rows[i].second : rows[i].best;
                row_excl_arg[i] = prev[hit ? rows[i].arg2 : rows[i].arg];
            }
            const Top2 both = top2_of(row_excl.data(), p, 1);
            const int jb = where[bp];
            for (size_t i = 0; i < q; ++i) {
                const uint32_t ap = next[i];
                const double e = w.emission[t][i * q + j];
                if (!(e > 0.0)) {
                    continue;
                }
                double best = NEG_INF;
                uint32_t ba = 0;
                uint32_t bb = 0;
                auto consider = [&](double score, double s0, double s1, uint32_t a, uint32_t b) {
                    if (score > NEG_INF) {
                        const double v = score + s0 + s1;
                        if (v > best) {
                            best = v;
                            ba = a;
                            bb = b;
                        }
                    }
                };
                const int ia = where[ap];
                if (ia >= 0 && jb >= 0) {
                    consider(delta[(size_t)ia * p + (size_t)jb], ln_stay, ln_stay, ap, bp);
                }
                if (ia >= 0) {
                    consider(row_excl[(size_t)ia], ln_stay, ln_jump, ap,
                             row_excl_arg[(size_t)ia]);
                }
                if (jb >= 0) {
                    const Top2& c = cols[(size_t)jb];
                    const bool col_hit = prev[c.arg] == ap;
                    consider(col_hit ? c.second : c.best, ln_jump, ln_stay,
                             prev[col_hit ? c.arg2 : c.arg], bp);
                }
                const bool both_hit = prev[both.arg] == ap;
                const size_t moved = both_hit ? both.arg2 : both.arg;
                consider(both_hit ? both.second : both.best, ln_jump, ln_jump, prev[moved],
                         row_excl_arg[moved]);
                if (best > NEG_INF) {
                    next_delta[i * q + j] = best + log(e);
                    back_a[t][i * q + j] = (uint16_t)where[ba];
                    back_b[t][i * q + j] = (uint16_t)where[bb];
                }
            }
        }
        if (std::ranges::none_of(next_delta, [](double v) { return v > NEG_INF; })) {
            // No state survives, which happens only where the chosen genotype has no likelihood.
            // Restart the path here, so the rest of the window is still phased. The restart
            // shows as a switch on both strands. A backpointer names the same haplotype where the
            // previous site keeps it, and otherwise the strand's haplotype in the previous site's
            // best state.
            const size_t prev_best =
                (size_t)(std::max_element(delta.begin(), delta.end()) - delta.begin());
            for (size_t s = 0; s < q * q; ++s) {
                next_delta[s] = w.emission[t][s] > 0.0 ? log(w.emission[t][s]) : NEG_INF;
                const int ia = where[next[s / q]];
                const int jb = where[next[s % q]];
                back_a[t][s] = (uint16_t)(ia >= 0 ? (size_t)ia : prev_best / p);
                back_b[t][s] = (uint16_t)(jb >= 0 ? (size_t)jb : prev_best % p);
            }
        }
        unmark(prev, where);
        delta = std::move(next_delta);
    }
    size_t best = delta.size();
    double best_v = NEG_INF;
    for (size_t s = 0; s < delta.size(); ++s) {
        if (delta[s] > best_v) {
            best_v = delta[s];
            best = s;
        }
    }
    if (best == delta.size()) {
        return out;
    }
    // Trace the backpointers from the best final state.
    size_t state = best;
    for (size_t t = n; t-- > 0;) {
        const vector<uint32_t>& act = w.active[t];
        const size_t q = act.size();
        out[t].first = act[state / q];
        out[t].second = act[state % q];
        if (t > 0) {
            state = (size_t)back_a[t][state] * w.active[t - 1].size() + back_b[t][state];
        }
    }
    return out;
}

/// One window of `phasing`, keeping `k` haplotypes per site, or all `m` where k is 0 or at least
/// m; see `window_phasing`.
static void pair_window_phasing(const LinkageModel& model, const LinkageModel::Params& params,
                                  LinkageCounters& counters,
                                  const vector<LinkageModel::Site>& sites, size_t from, size_t to,
                                  size_t m, size_t k, const vector<size_t>& constraint,
                                  size_t pin_index, const LinkageModel::Phase& pin,
                                  vector<LinkageModel::Phase>& out) {
    const size_t n = to - from;
    PairWindow w;
    w.table.resize(n);
    w.per_genotype.resize(n);
    for (size_t t = 0; t < n; ++t) {
        const LinkageModel::Site& site = sites[from + t];
        build_emission_scale(site, w.per_genotype[t]);
        const size_t want =
            (from + t) < constraint.size() ? constraint[from + t] : LinkageModel::NO_CONSTRAINT;
        class_emission(site, w.per_genotype[t], want, params, w.table[t]);
    }
    const vector<pair<size_t, size_t>> pinned = site_pins(sites, from, m, w.table, counters);
    vector<vector<uint32_t>> forced(n);
    for (size_t t = 0; t < n; ++t) {
        if (pinned[t].first < m) {
            forced[t].push_back((uint32_t)pinned[t].first);
            forced[t].push_back((uint32_t)pinned[t].second);
        }
    }
    const bool seam = pin_index != (size_t)-1 && pin_index >= from && pin_index < to;
    if (seam && pin.first < m && pin.second < m) {
        forced[pin_index - from].push_back((uint32_t)pin.first);
        forced[pin_index - from].push_back((uint32_t)pin.second);
    }
    if (k > 0 && k < m) {
        choose_active(model, sites, from, m, k, nullptr, forced, w, &constraint);
    } else {
        w.active.assign(n, every_haplotype(m));
    }
    for (const vector<uint32_t>& act : w.active) {
        if (act.size() > MAX_PAIR_PANEL) {
            // More would need at least 2^32 states per site, and their indices would not fit in
            // the backpointers of `pair_viterbi`.
            throw runtime_error("vg call: the diploid linkage model can phase against at most "
                                + to_string(MAX_PAIR_PANEL) + " haplotypes per site, but a site "
                                + "keeps " + to_string(act.size()));
        }
    }
    fill_active_emissions(sites, from, m, w);

    vector<int> where(m, -1);
    // Pin a site to the state of pair (pa, pb), or leave it alone where that pair is impossible
    // or absent, as `pin_to_state` does.
    auto pin_site = [&](size_t t, size_t pa, size_t pb) {
        const vector<uint32_t>& act = w.active[t];
        const size_t q = act.size();
        size_t state = q * q;
        if (pa < m && pb < m) {
            mark(act, where);
            if (where[pa] >= 0 && where[pb] >= 0) {
                state = (size_t)where[pa] * q + (size_t)where[pb];
            }
            unmark(act, where);
        }
        pin_to_state(w.emission[t], state);
    };
    for (size_t t = 0; t < n; ++t) {
        if (pinned[t].first < m) {
            pin_site(t, pinned[t].first, pinned[t].second);
        }
    }
    if (seam) {
        pin_site(pin_index - from, pin.first, pin.second);
    }
    out = pair_viterbi(model, sites, from, w, m);
}

void LinkageModel::window_posteriors(const vector<Site>& sites, size_t from, size_t to,
                                     vector<vector<double>>& out,
                                     const vector<double>* alpha_in,
                                     size_t out_base) const {
    if (to == from) {
        return;
    }
    pair_window_posteriors(*this, params, sites, from, to, panel_width(sites, from, to),
                           params.haplotypes, out, alpha_in, out_base);
}

/// Fill `out` with a per-site quantity over `n` sites, decoded in overlapping windows whose
/// interiors are pasted together.
///
/// A site's posterior hardly depends on where a window edge fell, so windows can be decoded
/// independently and their interiors kept. `window(lo, hi, local)` fills `local` for `[lo, hi)`,
/// indexed from `lo`.
///
/// Each window is a task, decoded into a buffer of its own by whichever thread of the team is
/// free, and keeps only its interior, which no other window writes. Outside a parallel region the
/// tasks run one after another on the calling thread.
template <typename T, typename Window>
static void windowed_marginals(size_t n, size_t step, size_t margin, vector<T>& out,
                               Window window) {
    if (n <= step) {
        window(0, n, out);
        return;
    }
    const size_t windows = (n + step - 1) / step;
#pragma omp taskloop default(shared) grainsize(1)
    for (size_t w = 0; w < windows; ++w) {
        const size_t start = w * step;
        size_t lo = start > margin ? start - margin : 0;
        size_t hi = min(start + step + margin, n);
        vector<T> local(hi - lo);
        window(lo, hi, local);
        size_t keep_to = min(start + step, n);
        for (size_t t = start; t < keep_to; ++t) {
            out[t] = std::move(local[t - lo]);
        }
    }
}

/// Fill `out` with a path over `n` sites, decoded in overlapping windows chained by a pin.
///
/// Two windows decoded independently could choose different states where they meet, which would
/// put a spurious switch at every window boundary. So in each window after the first, the state
/// at one index inside its leading margin is pinned to what the previous window chose there. The
/// previous window chose that state with context on both sides.
///
/// `window(lo, hi, pin_index, pin, local)` fills `local` for `[lo, hi)`, indexed from `lo`.
/// `pin_index` is `(size_t)-1` for the first window.
template <typename T, typename Window>
static void windowed_path(size_t n, size_t step, size_t margin, vector<T>& out, Window window) {
    bool have_pin = false;
    size_t pin_index = 0;
    T pin{};
    for (size_t start = 0; start < n; start += step) {
        size_t lo = start > margin ? start - margin : 0;
        size_t hi = min(start + step + margin, n);
        vector<T> local;
        window(lo, hi, have_pin ? pin_index : (size_t)-1, pin, local);
        size_t keep_to = min(start + step, n);
        for (size_t t = start; t < keep_to && t - lo < local.size(); ++t) {
            out[t] = local[t - lo];
        }
        if (keep_to == n) {
            break;
        }
        pin_index = keep_to - 1;
        pin = out[pin_index];
        have_pin = true;
    }
}

vector<vector<double>> LinkageModel::posteriors(const vector<Site>& sites, size_t ploidy,
                                                const vector<double>* alpha_in) const {
    vector<vector<double>> out(sites.size());
    if (sites.empty()) {
        return out;
    }
    windowed_marginals(sites.size(), max<size_t>(params.window, 1), params.margin, out,
                       [&](size_t lo, size_t hi, vector<vector<double>>& local) {
                           // Only the window that begins the chain gets the entering message. A
                           // later window's left end is inside the chain, and its margin carries
                           // the chain across.
                           const vector<double>* enter = lo == 0 ? alpha_in : nullptr;
                           if (ploidy == 1) {
                               window_haploid_posteriors(sites, lo, hi, local, enter, lo);
                           } else {
                               window_posteriors(sites, lo, hi, local, enter, lo);
                           }
                       });
    return out;
}

vector<LinkageModel::Phase> LinkageModel::phasing(const vector<Site>& sites,
                                                  const vector<size_t>& constraint, size_t ploidy,
                                                  const vector<double>* alpha_in) const {
    vector<Phase> out(sites.size());
    if (sites.empty()) {
        return out;
    }
    const size_t n = sites.size();
    if (ploidy == 1) {
        // One strand, so the path is over single haplotypes and `second` names none. Decode it
        // into its own vector, since the pin here is one haplotype rather than a pair.
        vector single(n, NO_HAPLOTYPE);
        windowed_path(n, max<size_t>(params.window, 1), params.margin, single,
                      [&](size_t lo, size_t hi, size_t pin_index, const size_t& pin,
                          vector<size_t>& local) {
                          // Only the window that begins the chain gets the entering message, as
                          // in `posteriors`.
                          local = window_haploid_phasing(sites, lo, hi, constraint, pin_index,
                                                         pin, lo == 0 ? alpha_in : nullptr);
                      });
        for (size_t t = 0; t < n; ++t) {
            out[t].first = single[t];
        }
        return out;
    }
    if (panel_width(sites, 0, n) == 0) {
        return out;
    }

    windowed_path(n, max<size_t>(params.window, 1), params.margin, out,
                  [&](size_t lo, size_t hi, size_t pin_index, const Phase& pin,
                      vector<Phase>& local) {
                      window_phasing(sites, lo, hi, constraint, pin_index, pin, local);
                  });
    return out;
}

void LinkageModel::window_phasing(const vector<Site>& sites, size_t from, size_t to,
                                  const vector<size_t>& constraint,
                                  size_t pin_index, const Phase& pin,
                                  vector<Phase>& out) const {
    out.assign(to - from, Phase{});
    if (to == from) {
        return;
    }
    pair_window_phasing(*this, params, counter_set, sites, from, to,
                        panel_width(sites, from, to), params.haplotypes, constraint, pin_index,
                        pin, out);
}

/// Return whether the allele `a` is the shorter allele `b` with 1-49 extra copies of one base
/// inserted into a run of that base, where the run in `a` is at least `min_run` long or reaches
/// an end of `a`.
///
/// A run that reaches an end of the allele continues into a boundary node made of this base,
/// where the graph cut it. Its length is unknown, so it counts as long.
static bool homopolymer_run_change(const string& a, const string& b, size_t min_run) {
    if (a.size() <= b.size() || a.size() - b.size() > 49) {
        return false;
    }
    size_t pre = 0;
    while (pre < b.size() && a[pre] == b[pre]) {
        ++pre;
    }
    size_t suf = 0;
    while (suf < b.size() - pre && a[a.size() - 1 - suf] == b[b.size() - 1 - suf]) {
        ++suf;
    }
    if (pre + suf != b.size()) {
        // The alleles differ by more than an insertion.
        return false;
    }
    // What `a` has and `b` lacks, once the shared flanks are gone.
    const size_t lo = pre;
    const size_t hi = a.size() - suf;
    const char base = a[lo];
    if (!std::all_of(a.begin() + lo, a.begin() + hi, [base](char c) { return c == base; })) {
        return false;
    }
    // Measure the run the extra bases sit in, in the longer allele.
    size_t start = lo;
    while (start > 0 && a[start - 1] == base) {
        --start;
    }
    size_t end = hi;
    while (end < a.size() && a[end] == base) {
        ++end;
    }
    return end - start >= min_run || start == 0 || end == a.size();
}

bool LinkageModel::sv_site(const vector<size_t>& lengths) {
    if (lengths.empty()) {
        return false;
    }
    const auto [shortest, longest] = std::minmax_element(lengths.begin(), lengths.end());
    return *longest - *shortest >= SV_PRIOR_MIN_SPREAD;
}

double LinkageModel::site_freq_prior(const Params& params, const vector<size_t>& lengths,
                                     const std::function<vector<string>()>& spell, size_t ref) {
    if (params.sv_prior > 0.0 && sv_site(lengths)) {
        return params.sv_prior;
    }
    if (params.hp_prior > 0.0 && run_length_site(spell(), params.hp_prior_run, ref)) {
        return params.hp_prior;
    }
    return -1.0;
}

bool LinkageModel::run_length_site(const vector<string>& alleles, size_t min_run, size_t ref) {
    for (size_t x = 0; x < alleles.size(); ++x) {
        for (size_t y = 0; y < alleles.size(); ++y) {
            if (ref < alleles.size() && x != ref && y != ref) {
                continue;
            }
            // Test with `x` as the longer allele. The other ordering is tested when y comes
            // round as x.
            if (homopolymer_run_change(alleles[x], alleles[y], min_run)) {
                return true;
            }
        }
    }
    return false;
}

}
