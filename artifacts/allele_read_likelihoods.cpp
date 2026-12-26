#include "allele_read_likelihoods.hpp"
#include "../src/statistics.hpp"

#include <algorithm>
#include <cassert>
#include <cmath>
#include <functional>
#include <limits>
#include <memory>
#include <string>
#include <utility>
#include <vector>

namespace vg {

using namespace std;

double DepthContext::expected_reads(const vector<int>& genotype) const {
    double total = 0.0;
    for (int allele : genotype) {
        double len = (allele >= 0 && (size_t)allele < lengths.size())
                         ? (double)lengths[allele] : 0.0;
        total += len + read_length - 1.0;
    }
    return rate * total;
}

double DepthContext::ratio(const vector<int>& genotype) const {
    double expected = expected_reads(genotype);
    return expected > 0.0 ? observed / expected : -1.0;
}

void AlleleReadLikelihoods::set_contents(size_t reads, size_t alleles, vector<double>&& rows,
                                         vector<double>&& mismap, vector<double>&& best_ln) {
    this->n_reads = reads;
    this->n_alleles = alleles;
    this->matrix = std::move(rows);
    this->read_mismap_prob = std::move(mismap);
    this->read_best_ln = std::move(best_ln);
    this->effective_read_total = 0.0;
    for (double e : this->read_mismap_prob) {
        this->effective_read_total += 1.0 - e;
    }
    count_observed();
}

void AlleleReadLikelihoods::count_observed() {
    depth.observed = depth_effective ? effective_read_total : (double)n_reads;
}

double AlleleReadLikelihoods::rel(size_t r, size_t a) const {
    return matrix.at(r * n_alleles + a);
}

double AlleleReadLikelihoods::mismap_prob(size_t r) const {
    return read_mismap_prob.at(r);
}

double AlleleReadLikelihoods::best_ln_likelihood(size_t r) const {
    return read_best_ln.at(r);
}

/// Return n ln(lambda) - lambda - ln Gamma(n + 1), the log likelihood of lambda expected reads
/// when n reads are seen.
///
/// The observation n is `sum_r (1 - e_r)` rather than a row count, so it is usually not a whole
/// number, and ln Gamma(n + 1) stands in for ln n!. As a function of n >= 0 this is, up to a
/// normalising constant, the log density of a continuous analogue of the Poisson distribution.
/// The ln Gamma(n + 1) term does not depend on lambda, so it is the same for every genotype at a
/// site.
static double ln_poisson_pmf(double n, double lambda) {
    if (lambda <= 0.0) {
        return -numeric_limits<double>::infinity();
    }
    if (n <= 0.0) {
        return -lambda;
    }
    return n * log(lambda) - lambda - lgamma(n + 1.0);
}

/// Return ln Z_beta(lambda) by the normal approximation, where Z_beta(lambda) is the integral over
/// n >= 0 of f(n; lambda)^beta, and f is the density of `ln_poisson_pmf`.
///
/// For large lambda, f is close to a normal density with mean and variance lambda. So f^beta is
/// (2 pi lambda)^(-beta/2) times a normal density with variance lambda / beta, scaled by
/// sqrt(2 pi lambda / beta), and
///
///     ln Z_beta(lambda) ~= ((1 - beta) / 2) ln(2 pi lambda) - (1/2) ln beta.
///
/// Below lambda = 2 the approximation falls away from the integral, so we hold lambda at 2 there.
static double ln_tempered_poisson_normaliser(double lambda, double beta) {
    const double held = max(lambda, 2.0);
    return 0.5 * (1.0 - beta) * log(2.0 * M_PI * held) - 0.5 * log(beta);
}

double AlleleReadLikelihoods::weighted_length(const vector<int>& genotype, size_t i) const {
    const int allele = genotype[i];
    if (!unique_lengths.empty() && allele >= 0 && (size_t)allele < unique_lengths.size()) {
        // Take the sequence of this allele that no other member of the genotype carries, since
        // reads outside it cannot tell the two apart.
        size_t u = numeric_limits<size_t>::max();
        for (size_t j = 0; j < genotype.size(); ++j) {
            const int other = genotype[j];
            if (j == i || other < 0 || (size_t)other >= unique_lengths[allele].size()) {
                continue;
            }
            u = min(u, unique_lengths[allele][other]);
        }
        return (u == numeric_limits<size_t>::max()) ? 0.0 : (double)u;
    }
    if (allele >= 0 && (size_t)allele < allele_lengths.size()) {
        return (double)allele_lengths[allele];
    }
    return 0.0;
}

vector<double> AlleleReadLikelihoods::mixture_weights(const vector<int>& genotype) const {
    if (genotype.empty()) {
        return {};
    }
    double flat = 1.0 / (double)genotype.size();

    vector weights(genotype.size(), flat);
    if (uses_length_weights()) {
        double sum = 0.0;
        for (size_t i = 0; i < genotype.size(); ++i) {
            weights[i] = weighted_length(genotype, i) + mean_read_length - 1.0;
            sum += weights[i];
        }
        if (sum > 0.0) {
            for (double& w : weights) {
                w /= sum;
            }
        } else {
            weights.assign(genotype.size(), flat);
        }
    }
    return weights;
}

double AlleleReadLikelihoods::genotype_likelihood(const vector<int>& genotype) const {
    return genotype_likelihood(genotype, matrix);
}

double AlleleReadLikelihoods::genotype_likelihood(const vector<int>& genotype,
                                                  const vector<double>& rows,
                                                  bool with_depth) const {
    if (genotype.empty()) {
        return 0.0;
    }

    double total = 0.0;
    vector<double> weights = mixture_weights(genotype);

    for (size_t r = 0; r < n_reads; ++r) {
        // Marginalise over which haplotype of the genotype produced this read.
        double mixture = 0.0;
        for (size_t i = 0; i < genotype.size(); ++i) {
            int allele = genotype[i];
            // Skip the negative markers that the VCF layer uses for star and missing alleles.
            if (allele < 0 || (size_t)allele >= n_alleles) {
                continue;
            }
            mixture += weights[i] * rows.at(r * n_alleles + (size_t)allele);
        }

        // Mix in the chance that the read is mismapped, in which case its likelihood is the row
        // maximum, 1. The result lies in [e_r, 1], so its log is finite.
        double e_r = read_mismap_prob[r];
        total += log((1.0 - e_r) * mixture + e_r);
    }

    return with_depth ? total + depth_term(genotype) : total;
}

double AlleleReadLikelihoods::depth_term(const vector<int>& genotype) const {
    if (!uses_depth_term()) {
        return 0.0;
    }
    // Take ln of the tempered density f^beta / Z_beta at the observed count, with beta the depth
    // weight. Z_beta grows with lambda when beta < 1, so without it we would favour the genotypes
    // that expect more reads.
    double lambda = expected_reads(genotype);
    return depth_weight * ln_poisson_pmf(observed_reads(), lambda)
           - ln_tempered_poisson_normaliser(lambda, depth_weight);
}

double AlleleReadLikelihoods::achievable_gap(const vector<int>& called,
                                              const vector<int>& runner_up) const {
    if (called.empty() || runner_up.empty() || n_reads == 0) {
        return 0.0;
    }

    vector<double> w_called = mixture_weights(called);
    vector<double> w_runner = mixture_weights(runner_up);

    // An ideal read from allele a has rel 1 for a and 0 elsewhere, so the mixture of a genotype
    // for it is the total weight the genotype places on a. A homozygote sees 1, and a
    // heterozygote sees the weight of the read's own haplotype.
    //
    // Each haplotype of `called` gets a slot, with its share of the ideal reads and the mixture
    // each genotype shows for a read from it.
    struct Slot {
        double share;
        double mix_called;
        double mix_runner;
    };
    vector<Slot> slots;
    slots.reserve(called.size());
    for (size_t i = 0; i < called.size(); ++i) {
        int a = called[i];
        if (a < 0 || (size_t)a >= n_alleles) {
            // Star and missing alleles carry no sequence to tell apart.
            continue;
        }
        double mix_called = 0.0;
        double mix_runner = 0.0;
        for (size_t j = 0; j < called.size(); ++j) {
            if (called[j] == a) {
                mix_called += w_called[j];
            }
        }
        for (size_t j = 0; j < runner_up.size(); ++j) {
            if (runner_up[j] == a) {
                mix_runner += w_runner[j];
            }
        }
        slots.push_back({w_called[i], mix_called, mix_runner});
    }
    if (slots.empty()) {
        return 0.0;
    }

    // Give every ideal read e_r at the floor, whatever e_r the site's own reads have. With their
    // own e_r, a poorly mapped site would get a small denominator, and a weak call there would
    // look strong.
    double e = mismap_floor;
    double per_read = 0.0;
    for (const Slot& s : slots) {
        per_read += s.share * (log((1.0 - e) * s.mix_called + e)
                               - log((1.0 - e) * s.mix_runner + e));
    }
    double total = per_read * (double)n_reads;

    // Identical genotypes give 0, and rounding can put the sum a hair below it.
    return max(total, 0.0);
}

vector<vector<int>> AlleleReadLikelihoods::enumerate_genotypes(size_t num_alleles, int ploidy) {
    vector<vector<int>> genotypes;
    if (num_alleles == 0 || ploidy <= 0) {
        return genotypes;
    }

    // VCF puts a genotype with alleles a_1 <= ... <= a_P at an index given by a recursion over
    // its largest allele. Generating non-decreasing tuples in colexicographic order gives the
    // same order. For diploid this is (0,0), (0,1), (1,1), (0,2), (1,2), (2,2), ...
    vector current(ploidy, 0);

    function<void(int, int)> recurse = [&](int depth, int max_allele) {
        if (depth < 0) {
            genotypes.push_back(current);
            return;
        }
        for (int allele = 0; allele <= max_allele; ++allele) {
            current[depth] = allele;
            recurse(depth - 1, allele);
        }
    };

    for (int top = 0; top < (int)num_alleles; ++top) {
        current[ploidy - 1] = top;
        recurse(ploidy - 2, top);
    }

    return genotypes;
}

vector<pair<vector<int>, double>> AlleleReadLikelihoods::score_genotypes(int ploidy) const {
    return score_genotypes(enumerate_genotypes(n_alleles, ploidy));
}

vector<pair<vector<int>, double>> AlleleReadLikelihoods::score_genotypes(
    const vector<vector<int>>& genotypes, const vector<int>* group_of, bool with_depth) const {
    assert(group_of == nullptr || group_of->size() == n_alleles);
    // With groups, give each read's entry for an allele the read's best entry in the allele's
    // group.
    vector<double> shared;
    if (group_of != nullptr && n_alleles > 0) {
        shared.resize(matrix.size());
        vector<double> best(*std::ranges::max_element(*group_of) + 1);
        for (size_t r = 0; r < n_reads; ++r) {
            std::ranges::fill(best, 0.0);
            for (size_t a = 0; a < n_alleles; ++a) {
                best[(*group_of)[a]] = max(best[(*group_of)[a]], rel(r, a));
            }
            for (size_t a = 0; a < n_alleles; ++a) {
                shared[r * n_alleles + a] = best[(*group_of)[a]];
            }
        }
    }
    const vector<double>& rows = group_of != nullptr ? shared : matrix;
    vector<pair<vector<int>, double>> scored;
    for (auto& genotype : genotypes) {
        double ll = genotype_likelihood(genotype, rows, with_depth);
        scored.emplace_back(genotype, ll);
    }
    return scored;
}

AlleleReadLikelihoodsBuilder::AlleleReadLikelihoodsBuilder(size_t num_alleles, double min_mismap,
                                                           double max_mismap)
    : n_alleles(num_alleles), min_mismap(min_mismap), max_mismap(max_mismap) {
}

bool AlleleReadLikelihoodsBuilder::add_read(const vector<double>& raw_ln_likelihood,
                                            double mismap_prob, const string& name,
                                            size_t read_length, const Position* start) {
    assert(raw_ln_likelihood.size() == n_alleles);

    // Divide the row by the best fit of the read over all alleles at the site. The divisor does
    // not depend on the genotype, so it cancels from every genotype comparison.
    double best = -numeric_limits<double>::infinity();
    for (double ll : raw_ln_likelihood) {
        best = max(best, ll);
    }

    if (!(best > -numeric_limits<double>::infinity())) {
        // The read placed on no allele, so there is no row maximum to divide by. Drop it.
        return false;
    }

    rows.emplace_back();
    rows.back().reserve(n_alleles);
    for (double ll : raw_ln_likelihood) {
        // Get a value in [0, 1], with exactly 0 for -inf.
        rows.back().push_back(exp(ll - best));
    }

    if (read_length > 0) {
        read_length_total += (double)read_length;
        ++read_length_count;
    }
    mismap_probs.push_back(min(max(mismap_prob, min_mismap), max_mismap));
    best_lns.push_back(best);
    names.push_back(name);
    if (start != nullptr) {
        starts.emplace_back(start->node_id(), start->offset(), start->is_reverse());
    } else {
        starts.emplace_back(0, 0, false);
    }
    return true;
}

AlleleReadLikelihoods AlleleReadLikelihoodsBuilder::build() {
    size_t n_reads = rows.size();

    // Put the rows in a canonical order, so that a floating-point sum over the reads gives the
    // same answer whatever order they arrived in. The name and the start identify an alignment.
    // The values of the row break any remaining tie, between rows that are then interchangeable.
    order.resize(n_reads);
    for (size_t i = 0; i < n_reads; ++i) {
        order[i] = i;
    }
    std::sort(order.begin(), order.end(), [&](size_t a, size_t b) {
        if (names[a] != names[b]) {
            return names[a] < names[b];
        }
        if (starts[a] != starts[b]) {
            return starts[a] < starts[b];
        }
        if (best_lns[a] != best_lns[b]) {
            return best_lns[a] < best_lns[b];
        }
        if (mismap_probs[a] != mismap_probs[b]) {
            return mismap_probs[a] < mismap_probs[b];
        }
        return rows[a] < rows[b];
    });

    vector<double> matrix;
    matrix.reserve(n_reads * n_alleles);
    vector<double> sorted_mismap;
    vector<double> sorted_best;
    sorted_mismap.reserve(n_reads);
    sorted_best.reserve(n_reads);
    for (size_t i : order) {
        matrix.insert(matrix.end(), rows[i].begin(), rows[i].end());
        sorted_mismap.push_back(mismap_probs[i]);
        sorted_best.push_back(best_lns[i]);
    }

    AlleleReadLikelihoods result;
    result.set_contents(n_reads, n_alleles, std::move(matrix), std::move(sorted_mismap),
                        std::move(sorted_best));
    result.set_mismap_floor(min_mismap);
    if (read_length_count > 0) {
        // Set R whichever mixture is in use, since the depth term's lambda = rate * (L + R - 1)
        // needs it too.
        result.set_mean_read_length(read_length_total / (double)read_length_count);
    }
    if (!allele_lengths.empty() && read_length_count > 0) {
        result.set_length_weights(allele_lengths, read_length_total / (double)read_length_count);
        result.set_unique_lengths(std::move(unique_lengths));
    }
    return result;
}

/// Copy the rows of `matrix` into the anchor evidence of its site, whose reads are in row order.
static void copy_rows(const AlleleReadLikelihoods& matrix, AnchorSiteEvidence& evidence) {
    evidence.mean_read_length = (float)matrix.mean_read_length_estimate();
    evidence.rel.resize(matrix.num_reads() * matrix.num_alleles());
    for (size_t r = 0; r < matrix.num_reads(); ++r) {
        evidence.reads[r].mismap = (float)matrix.mismap_prob(r);
        for (size_t a = 0; a < matrix.num_alleles(); ++a) {
            evidence.rel[r * matrix.num_alleles() + a] = (float)matrix.rel(r, a);
        }
    }
}

/// Copy the rows of `matrix` into the phasing evidence of its site, whose keys are in row order.
static void copy_rows(const AlleleReadLikelihoods& matrix, PhaseReadEvidence& evidence) {
    evidence.mean_read_length = (float)matrix.mean_read_length_estimate();
    evidence.mismap.resize(matrix.num_reads());
    evidence.rel.resize(matrix.num_reads() * matrix.num_alleles());
    for (size_t r = 0; r < matrix.num_reads(); ++r) {
        evidence.mismap[r] = (float)matrix.mismap_prob(r);
        for (size_t a = 0; a < matrix.num_alleles(); ++a) {
            evidence.rel[r * matrix.num_alleles() + a] = (float)matrix.rel(r, a);
        }
    }
}

void AlleleReadLikelihoods::attach_anchor_evidence(unique_ptr<AnchorSiteEvidence> evidence) {
    copy_rows(*this, *evidence);
    anchor_evidence = std::move(evidence);
}

void AlleleReadLikelihoods::attach_phase_evidence(unique_ptr<PhaseReadEvidence> evidence) {
    copy_rows(*this, *evidence);
    phase_evidence = std::move(evidence);
}

}
