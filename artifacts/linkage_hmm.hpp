#ifndef VG_LINKAGE_HMM_HPP_INCLUDED
#define VG_LINKAGE_HMM_HPP_INCLUDED

/** \file linkage_hmm.hpp
 *
 * The hidden Markov model over the panel haplotypes, LinkageModel: sites as emissions,
 * transitions between them, and the posteriors and most probable phasing of a chain of sites.
 */

#include <atomic>
#include <functional>
#include <string>
#include <vector>

namespace vg {

using namespace std;

/// Counters for the linkage pass, reported with the progress messages.
///
/// Below the top level, the model decodes one *group* at a time: the sites of one child chain at
/// one ploidy under one parent (see `LinkageCollector`). Several counters describe groups.
///
/// Each LinkageModel holds its own counters, so that each run counts separately. They are atomic
/// because several threads count at once.
struct LinkageCounters {
    /// Pinned sites that `window_phasing` fixed to their pinned pair.
    std::atomic<size_t> pin_applied{0};
    /// Pinned sites that `window_phasing` left free, because their pinned pair cannot spell the
    /// genotype the site is constrained to.
    std::atomic<size_t> pin_declined{0};

    /// Groups whose parent had no PhaseCall to pin it to.
    std::atomic<size_t> group_parent_unpinned{0};
    /// Groups whose parent had a PhaseCall to pin it to.
    std::atomic<size_t> group_parent_pinned{0};

    /// Sites decoded alone because they have no parent key.
    std::atomic<size_t> grp_no_parent{0};
    /// Sites decoded alone because their parent has no live entry.
    std::atomic<size_t> grp_no_entry{0};
    /// All sites decoded alone rather than in a group.
    std::atomic<size_t> grp_vetoed{0};

    /// Nested chains at ploidy 1 that were given a strand of their diploid parent.
    std::atomic<size_t> nest_strand{0};
    /// Nested chains at ploidy 1 whose parent is haploid, so that there is only one strand.
    std::atomic<size_t> nest_one_hap{0};

    /// Nested chains at ploidy 1 under a diploid parent that both of the parent's chosen alleles
    /// cross, so that they get no strand. This happens where the linkage pass could not revise the
    /// chain's ploidy.
    std::atomic<size_t> nest_both{0};
    /// Nested chains at ploidy 1 under a diploid parent whose chosen pair could not be read, so
    /// that they get no strand.
    std::atomic<size_t> nest_unreadable{0};

    /// Phased strands whose panel haplotype carries an allele other than the strand's own, which
    /// the model explains as a mutation (`Params::mutation`).
    std::atomic<size_t> mutated_strands{0};
};

/// A Li-Stephens hidden Markov model over the haplotype panel, which decodes one chain of sites at
/// a time.
///
/// A state names the panel haplotype each strand copies: one haplotype at ploidy 1, an ordered
/// pair at ploidy 2. A strand switches haplotype between sites with a probability that grows with
/// their distance, and emits the reads through the genotype its haplotypes' alleles spell, allowing
/// for mutation. The model gives each site a posterior over genotypes, and the chain a phasing.
class LinkageModel {
public:

    /// The model's tuning parameters.
    struct Params {
        /// Exponent on the switch probability, rho^weight. Zero turns the model off, and larger
        /// values make switches rarer. Only the switch probability is raised to the power, and the
        /// probability of staying is 1 minus the result, so the transitions still sum to 1.
        double weight = 2.0;

        /// Distance over which linkage decays, in bp.
        double scale = 10000.0;

        /// Floor on the switch probability, so that a switch is never impossible.
        double rho_min = 1e-3;

        /// Escape probability for each strand whose allele is unknown, because it copies a panel
        /// haplotype that does not pass through the site. Such a strand carries each candidate
        /// allele with probability escape / (alleles).
        double escape = 1e-2;

        /// Li-Stephens mutation probability.
        ///
        /// A strand that copies a panel haplotype carries that haplotype's allele with
        /// probability 1 - mutation, and each of the site's other alleles with probability
        /// mutation / (alleles - 1). So an allele that no panel haplotype carries is explained by
        /// a mutation on the haplotype the strand copies, and the strand keeps copying it.
        ///
        /// Must be above 0 and at most 0.5. At 0 a genotype that no panel pair spells could not
        /// be called.
        double mutation = 3e-3;

        /// Exponent F on the allele-frequency prior that the states imply.
        ///
        /// The probability collected for a genotype that c ordered panel pairs spell is multiplied
        /// by c^(F-1). 1 keeps the prior as the states imply it, 0 removes it, and larger values
        /// strengthen it.
        double freq_prior = 5.0;

        /// Exponent used instead of `freq_prior` at a site whose alleles differ in the length of
        /// a homopolymer run (see `run_length_site`), or 0 for none.
        ///
        /// Sequencing errors in a long run tend to recur in many reads at the same site, which
        /// the per-site likelihood counts as independent evidence, so its margin grows with
        /// depth. A larger exponent there keeps the panel's share of the decision.
        double hp_prior = 0.0;
        /// Shortest run, measured in the alleles' own sequence, to which `hp_prior` applies.
        size_t hp_prior_run = 11;

        /// Exponent used instead of `freq_prior`, and instead of `hp_prior`, at a site whose
        /// candidate alleles make it an SV site (see `sv_site`), or 0 for none.
        double sv_prior = 0.0;

        /// Sites per window of exact inference.
        ///
        /// A long linkage chain is decoded as overlapping windows, each on its own, and only the
        /// posteriors away from a window's edges are kept. Linkage decays over a few sites, so a
        /// posterior with a margin of sites on each side is close to the whole chain's.
        size_t window = 2000;
        /// Sites added to each end of a window, whose posteriors are discarded.
        size_t margin = 250;

        /// Panel haplotypes a diploid site keeps by rank in the pair model, or 0 to keep all.
        ///
        /// A site keeps this many haplotypes most likely on either strand, plus a carrier of each
        /// allele its reads could plausibly call, plus the haplotypes its window starts or ends
        /// from and any pin names; its pair states are the ordered pairs of those.
        size_t haplotypes = 40;
    };

    /// One site's input to the model.
    ///
    /// It holds no graph or GBWT types, so the model can be tested on numbers alone.
    struct Site {
        /// Where the site starts on the reference, at the first base of its first boundary node.
        /// Distances between sites are differences of these.
        size_t position = 0;

        /// Number of alleles, so genotype indices can be decoded.
        size_t num_alleles = 0;

        /// The frequency exponent this site decodes with; negative means `Params::freq_prior`.
        double freq_prior = -1.0;

        /// ln P(reads | genotype).
        ///
        /// At `ploidy` 2 this is in VCF genotype order, by `genotype_index`. At `ploidy` 1 a
        /// genotype is an allele, so it is indexed by allele and has `num_alleles` entries.
        vector<double> genotype_ln_likelihood;

        /// Whether the site is in a chain that no reference path visits.
        ///
        /// Then `position` is its parent's reference start plus the chain's offset along the
        /// parent's allele. Two such sites of one chain are separated by the difference of their
        /// positions, and so are such a site and its positioned parent (`group_parent`). Between
        /// such a site and any other positioned site, no distance is known.
        bool unpositioned = false;

        /// Whether this site is the parent its group is decoded under, held as the group's first
        /// site.
        ///
        /// The next site is then the parent's child, and lies the child's offset along the
        /// parent's allele from it, whether or not the child is positioned.
        bool group_parent = false;

        /// Allele carried by each panel haplotype, or -1 where the haplotype does not pass
        /// through this site and so carries no allele here.
        vector<int> haplotype_allele;

        /// Whether to fix this site's haplotype pair in `phasing()` to (pin_first, pin_second).
        ///
        /// A group is phased with its parent as its first site, and the parent's phase is already
        /// chosen. Pinning the parent keeps the path from swapping its strands, which would phase
        /// the group against the wrong strands. A pin that names `NO_HAPLOTYPE` is not applied.
        bool pinned = false;
        /// The haplotype strand 0 is pinned to, or `NO_HAPLOTYPE` (declared below).
        size_t pin_first = (size_t)-1;
        /// The haplotype strand 1 is pinned to, or `NO_HAPLOTYPE`.
        size_t pin_second = (size_t)-1;
    };

    explicit LinkageModel(const Params& params) : params(params) {}

    /// Return whether the model is on, which it is when its weight is positive.
    ///
    /// The caller checks this rather than running the model at weight 0.
    bool active() const { return params.weight > 0.0; }

    /// Return the posterior over genotypes at each site of a chain.
    ///
    /// `sites` must be one chain in reference order. Each posterior is in the order of
    /// `genotype_ln_likelihood`, or empty where no posterior could be formed.
    ///
    /// `ploidy` selects the states: single panel haplotypes at 1, ordered pairs at 2. The two
    /// ploidies share this entry point, so that an argument cannot be added to one and forgotten
    /// on the other.
    ///
    /// `alpha_in`, when given, replaces the uniform distribution over states at the chain's first
    /// site. The linkage pass builds it from the parent's chosen state. Where the chain's first
    /// site is the parent itself, it is a point mass there, which fixes that site's state, though
    /// later sites can switch away from it. A ploidy-1 chain under a diploid parent does not hold
    /// the parent. Its message is the haplotype that the parent's strand carrying the chain
    /// copies, carried through one transition to the chain's first site.
    vector<vector<double>> posteriors(const vector<Site>& sites, size_t ploidy = 2,
                                      const vector<double>* alpha_in = nullptr) const;

    /// The panel haplotype each strand copies at one site.
    struct Phase {
        /// The haplotype strand 0 copies, or `NO_HAPLOTYPE`.
        size_t first = NO_HAPLOTYPE;
        /// The haplotype strand 1 copies, or `NO_HAPLOTYPE`.
        size_t second = NO_HAPLOTYPE;
    };

    /// The haplotype of a strand for which no panel haplotype is named, such as the second strand
    /// of a ploidy-1 site, or a nested strand that could not be placed.
    static constexpr size_t NO_HAPLOTYPE = (size_t)-1;

    /// Return whether the reference allele `ref` and another allele differ only in the length of
    /// one homopolymer run.
    ///
    /// They must differ by 1-49 copies of the run's base, in a run that is at least `min_run`
    /// long in the longer of the two or that reaches either end of that allele. Any pair of
    /// alleles counts when `ref` is out of range, as it is for a chain that no reference path
    /// visits.
    ///
    /// A run that reaches an end of the allele continues into the neighbouring site, where the
    /// graph cut it, so its length is unknown and it counts as long.
    static bool run_length_site(const vector<string>& alleles, size_t min_run,
                                size_t ref = (size_t)-1);

    /// Smallest difference in length, in bp, between a site's longest and shortest candidate
    /// alleles that makes it an SV site.
    static constexpr size_t SV_PRIOR_MIN_SPREAD = 50;

    /// Return whether a site whose candidate alleles have lengths `lengths` is an SV site: its
    /// longest and shortest candidate alleles differ in length by `SV_PRIOR_MIN_SPREAD` bp or more.
    static bool sv_site(const vector<size_t>& lengths);

    /// Return the frequency exponent a site decodes with, or -1 for `params.freq_prior`.
    ///
    /// `lengths` are the lengths of the site's candidate alleles. An SV site (`sv_site`) takes
    /// `params.sv_prior` when that is on; otherwise a run-length site (`run_length_site`, over the
    /// candidates `spell` returns, with reference allele `ref`) takes `params.hp_prior` when that
    /// is on. `spell` is called only when the run-length test is needed.
    static double site_freq_prior(const Params& params, const vector<size_t>& lengths,
                                  const std::function<vector<string>()>& spell,
                                  size_t ref = (size_t)-1);

    /// Return the most probable path of haplotype pairs through the chain, which is its phasing.
    ///
    /// The path is found by max-product (Viterbi) decoding. `posteriors()` instead decides each
    /// site on its own, and its per-site answers need not form a path that one pair of haplotypes
    /// can spell.
    ///
    /// `constraint[t]` is the genotype index the path must spell at site `t`, or `NO_CONSTRAINT`
    /// to leave the site free. Constraining every site to its chosen genotype makes the
    /// phasing agree with the VCF. A constrained path always exists, because a mutation can
    /// carry any allele.
    ///
    /// At `ploidy` 1 there is one strand, so the result gives only the panel haplotype it
    /// copies at each site, with `second` `NO_HAPLOTYPE`. As for `posteriors()`, the two
    /// ploidies share this entry point.
    ///
    /// A group's parent fixes the group's starting state in one of two ways. A ploidy-2 group
    /// holds its parent as its first site, pinned to the parent's pair. A ploidy-1 group under a
    /// diploid parent cannot hold the parent, which has another ploidy, so `alpha_in` carries the
    /// parent's state instead, as for `posteriors()`. `alpha_in` is used at ploidy 1 only.
    ///
    /// @throws runtime_error If `ploidy` is 2 and the sites name more than 65536 panel haplotypes.
    vector<Phase> phasing(const vector<Site>& sites, const vector<size_t>& constraint,
                          size_t ploidy = 2, const vector<double>* alpha_in = nullptr) const;

    /// The constraint that leaves a site's genotype free in `phasing()`.
    static constexpr size_t NO_CONSTRAINT = (size_t)-1;

    /// Return the index of the diploid genotype (i, j) in VCF genotype order.
    static size_t genotype_index(size_t i, size_t j) {
        if (i > j) {
            size_t t = i; i = j; j = t;
        }
        return j * (j + 1) / 2 + i;
    }

    /// Return the per-strand switch probability between two sites `gap` bp apart, after
    /// weighting.
    double switch_probability(size_t gap) const;

    /// Fill `out` with the posteriors over diploid `sites`, decoded as a single window.
    ///
    /// The window starts from the message `alpha_in`. The linkage pass decodes a diploid group
    /// this way, from its parent's chosen state.
    void segment_posteriors(const vector<Site>& sites, const vector<double>* alpha_in,
                            vector<vector<double>>& out) const {
        // `window_posteriors` writes `out[t]` unchecked, so size `out` here.
        out.resize(sites.size());
        window_posteriors(sites, 0, sites.size(), out, alpha_in);
    }

    /// Get the counters of this model's runs, which its const methods also count in.
    LinkageCounters& counters() const { return counter_set; }

private:

    /// Fill `out` with posteriors over one window of diploid sites, by exact forward-backward.
    ///
    /// Site `from + t` goes to `out[from + t - out_base]`, so that a window can be decoded into a
    /// buffer of its own size.
    ///
    /// `alpha_in` is the message over haplotype pairs entering the window's start, with m*m
    /// entries, at a * m + b. It is uniform when null.
    void window_posteriors(const vector<Site>& sites, size_t from, size_t to,
                           vector<vector<double>>& out,
                           const vector<double>* alpha_in = nullptr,
                           size_t out_base = 0) const;

    /// Fill `out` with the most probable path of haplotype pairs through one window, indexed from
    /// `from`.
    ///
    /// The state at `pin_index` is pinned to `pin`, so that consecutive windows join without a
    /// spurious switch between them. `pin_index` is `(size_t)-1` for no pin.
    ///
    /// @throws runtime_error If the window's sites name more than 65536 panel haplotypes.
    void window_phasing(const vector<Site>& sites, size_t from, size_t to,
                        const vector<size_t>& constraint,
                        size_t pin_index, const Phase& pin, vector<Phase>& out) const;


    /// Fill `e` with the emission over single haplotypes at a haploid site, and `per_allele` with
    /// its allele likelihoods scaled so that the best is 1.
    ///
    /// `e[a]` is the relative likelihood of the reads given that the strand copies haplotype `a`.
    void haploid_emission(const Site& site, size_t n_hap, vector<double>& e,
                          vector<double>& per_allele) const;

    /// Fill `out` with posteriors over one window of a ploidy-1 chain, by forward-backward.
    ///
    /// The states are single haplotypes. Site `from + t` goes to `out[from + t - out_base]`.
    void window_haploid_posteriors(const vector<Site>& sites, size_t from, size_t to,
                                   vector<vector<double>>& out,
                                   const vector<double>* alpha_in = nullptr,
                                   size_t out_base = 0) const;

    /// Return the most probable path of single haplotypes through one window of a ploidy-1 chain.
    ///
    /// The result is indexed from `from`. The state at `pin_index` is pinned to haplotype `pin`,
    /// so that consecutive windows join without a spurious switch. `pin_index` is `(size_t)-1`
    /// for no pin.
    vector<size_t> window_haploid_phasing(const vector<Site>& sites, size_t from, size_t to,
                                          const vector<size_t>& constraint, size_t pin_index,
                                          size_t pin,
                                          const vector<double>* alpha_in = nullptr) const;

    Params params;

    /// The counts of what the model did, mutable so that the const decoding methods can count.
    mutable LinkageCounters counter_set;
};

/// Apply one step of the forward or backward transition to `in`, over ordered pairs with `m`
/// states per strand.
///
/// The two strands switch independently, each with probability `rho`. Declared here so that the unit tests can call it.
void transition_apply(const std::vector<double>& in, size_t m, double rho,
                      std::vector<double>& out);

}

#endif
