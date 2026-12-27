/// \file linkage_hmm.cpp
/// Tests for the Li-Stephens model of a chain of sites: its posteriors and its phasing, diploid and
/// haploid. Some check that linkage decides what the reads cannot, and others that it does not
/// override reads that are decisive.

#include <algorithm>
#include <cmath>
#include <limits>
#include <numeric>
#include <stdexcept>
#include <vector>

#include "../../src/unittest/catch.hpp"
#include "../linkage_hmm.hpp"

namespace vg {
namespace unittest {

using namespace std;

/// A biallelic site: three genotypes in VCF order 0/0, 0/1, 1/1.
static LinkageModel::Site biallelic(size_t position, double ln_00, double ln_01, double ln_11,
                                    const vector<int>& haps) {
    LinkageModel::Site s;
    s.position = position;
    s.num_alleles = 2;
    s.genotype_ln_likelihood = {ln_00, ln_01, ln_11};
    s.haplotype_allele = haps;
    return s;
}

static size_t best_genotype(const vector<double>& post) {
    size_t best = 0;
    for (size_t i = 1; i < post.size(); ++i) {
        if (post[i] > post[best]) {
            best = i;
        }
    }
    return best;
}

TEST_CASE("Zero weight leaves the per-site genotype untouched", "[linkage_hmm]") {
    // The inertness property, and it is not decoration: the whole point of a weight is that the
    // shipped default recovers the existing caller exactly. Zero weight makes every transition
    // uniform, so the chain is memoryless and the posterior is the emission.
    LinkageModel::Params p;
    p.freq_prior = 0.0;
    p.weight = 0.0;
    LinkageModel model(p);

    // Site 2's reads prefer 1/1, and the panel links site 1's called allele to allele 0. With no
    // transition model the reads must win outright.
    vector<LinkageModel::Site> sites{
        biallelic(1000, -20.0, -20.0, 0.0, {1, 1, 0, 0}),
        biallelic(1200, -20.0, -20.0, 0.0, {0, 0, 1, 1}),
    };
    auto post = model.posteriors(sites);
    REQUIRE(post.size() == 2);
    REQUIRE(best_genotype(post[0]) == LinkageModel::genotype_index(1, 1));
    REQUIRE(best_genotype(post[1]) == LinkageModel::genotype_index(1, 1));
    REQUIRE_FALSE(model.active());
}

TEST_CASE("Linkage decides a site whose reads cannot", "[linkage_hmm]") {
    // The gain case. Site 1's reads are decisive for 1/1; site 2's reads are flat between 0/0 and
    // 1/1. Every panel haplotype carrying allele 1 at site 1 carries allele 1 at site 2, so
    // linkage is the only thing that can break the tie, and it should.
    LinkageModel::Params p;
    p.freq_prior = 0.0;
    p.weight = 1.0;
    p.scale = 100000.0;      // sites are close, so a switch should be expensive
    p.rho_min = 1e-4;
    LinkageModel model(p);

    vector<LinkageModel::Site> sites{
        biallelic(1000, -30.0, -30.0, 0.0, {1, 1, 0, 0}),
        biallelic(1100, 0.0, -30.0, 0.0, {1, 1, 0, 0}),
    };
    auto post = model.posteriors(sites);
    REQUIRE(best_genotype(post[1]) == LinkageModel::genotype_index(1, 1));

    // And with the linkage reversed -- the same flat site, but now the panel puts allele 0
    // alongside site 1's allele 1 -- the answer must flip. Otherwise the test is passing on the
    // emission rather than on linkage.
    sites[1] = biallelic(1100, 0.0, -30.0, 0.0, {0, 0, 1, 1});
    post = model.posteriors(sites);
    REQUIRE(best_genotype(post[1]) == LinkageModel::genotype_index(0, 0));
}

TEST_CASE("Linkage does not override decisive reads", "[linkage_hmm]") {
    // The harm case, and the more important of the pair. Site 2's reads strongly favour the
    // allele that linkage argues against. At a sane weight the reads must still win: a prior that
    // can overturn 30 nats of read evidence is not a prior, it is an assertion.
    LinkageModel::Params p;
    p.freq_prior = 0.0;
    p.weight = 1.0;
    p.scale = 100000.0;
    p.rho_min = 1e-4;
    LinkageModel model(p);

    vector<LinkageModel::Site> sites{
        biallelic(1000, -30.0, -30.0, 0.0, {1, 1, 0, 0}),
        // Panel links site 1's allele 1 to allele 0 here, but the reads say 1/1 by 30 nats.
        biallelic(1100, -30.0, -30.0, 0.0, {0, 0, 1, 1}),
    };
    auto post = model.posteriors(sites);
    REQUIRE(best_genotype(post[1]) == LinkageModel::genotype_index(1, 1));
}

TEST_CASE("An allele no panel haplotype carries stays callable", "[linkage_hmm]") {
    // Without mutation a state would imply only the genotype its pair spells, so a genotype the
    // panel cannot spell would be unreachable and the model would suppress novel alleles. The
    // graph need not contain the sample, so this is the common case.
    LinkageModel::Params p;
    p.freq_prior = 0.0;
    p.weight = 1.0;
    p.escape = 1e-2;
    LinkageModel model(p);

    // Three alleles; every panel haplotype carries 0 or 1, and nothing carries allele 2. The
    // reads are decisive for 2/2.
    LinkageModel::Site s;
    s.position = 1000;
    s.num_alleles = 3;
    s.genotype_ln_likelihood.assign(6, -40.0);
    s.genotype_ln_likelihood[LinkageModel::genotype_index(2, 2)] = 0.0;
    s.haplotype_allele = {0, 0, 1, 1};

    LinkageModel::Site s2 = s;
    s2.position = 1200;

    auto post = model.posteriors({s, s2});
    REQUIRE(post[0].size() == 6);
    REQUIRE(post[0][LinkageModel::genotype_index(2, 2)] > 0.0);
    REQUIRE(best_genotype(post[0]) == LinkageModel::genotype_index(2, 2));
}

TEST_CASE("A haplotype absent from a site carries no allele there", "[linkage_hmm]") {
    // A haplotype whose path ends between two sites -- a fragment boundary, which happens in real
    // pangenomes and not only in sampled ones -- must contribute no linkage across the gap.
    // Treating absence as the reference allele would invent evidence for the reference.
    LinkageModel::Params p;
    p.freq_prior = 0.0;
    p.weight = 1.0;
    p.scale = 100000.0;
    LinkageModel model(p);

    // At site 2 the haplotypes carrying allele 1 at site 1 are absent (-1). The flat site must
    // not be pulled toward allele 1, because nothing links the two.
    vector<LinkageModel::Site> linked{
        biallelic(1000, -30.0, -30.0, 0.0, {1, 1, 0, 0}),
        biallelic(1100, 0.0, -30.0, 0.0, {1, 1, 0, 0}),
    };
    vector<LinkageModel::Site> absent{
        biallelic(1000, -30.0, -30.0, 0.0, {1, 1, 0, 0}),
        biallelic(1100, 0.0, -30.0, 0.0, {-1, -1, 0, 0}),
    };
    auto with_link = model.posteriors(linked);
    auto without = model.posteriors(absent);
    size_t hom_alt = LinkageModel::genotype_index(1, 1);
    // Linkage should support 1/1 strictly more when the carriers are actually present.
    REQUIRE(with_link[1][hom_alt] > without[1][hom_alt]);
}

TEST_CASE("A certain switch is equivalent to forgetting the previous site",
          "[linkage_hmm]") {
    // A switch probability of 1 means the panel certainly changed identity between the sites, so
    // the transition must carry nothing across -- the same posterior as a fresh chain. Reached
    // here by making the sites effectively infinitely far apart, which is the only way to
    // saturate rho.
    LinkageModel::Params p;
    p.freq_prior = 0.0;
    p.weight = 1.0;
    p.scale = 1e-9;             // gap / scale enormous, so rho saturates at 1
    p.rho_min = 0.0;
    LinkageModel model(p);

    vector<LinkageModel::Site> sites{
        biallelic(1000, -30.0, -30.0, 0.0, {1, 1, 0, 0}),
        biallelic(1100, 0.0, -30.0, 0.0, {1, 1, 0, 0}),
    };
    auto post = model.posteriors(sites);

    LinkageModel::Params alone = p;
    LinkageModel single(alone);
    auto isolated = single.posteriors({sites[1]});

    REQUIRE(post[1].size() == isolated[0].size());
    for (size_t g = 0; g < post[1].size(); ++g) {
        REQUIRE(post[1][g] == Approx(isolated[0][g]).margin(1e-9));
    }
}

TEST_CASE("Posteriors are a distribution over genotypes", "[linkage_hmm]") {
    LinkageModel::Params p;
    p.freq_prior = 0.0;
    p.weight = 1.0;
    LinkageModel model(p);
    vector<LinkageModel::Site> sites{
        biallelic(1000, -1.0, 0.0, -2.0, {1, 0, 0, 1}),
        biallelic(3000, -2.0, 0.0, -1.0, {0, 1, 1, 0}),
        biallelic(9000, 0.0, -1.0, -3.0, {1, 1, 0, 0}),
    };
    auto post = model.posteriors(sites);
    for (const auto& p_site : post) {
        REQUIRE(p_site.size() == 3);
        double total = 0.0;
        for (double v : p_site) {
            REQUIRE(v >= 0.0);
            total += v;
        }
        REQUIRE(total == Approx(1.0).margin(1e-9));
    }
}

TEST_CASE("A windowed pass matches exact inference on a short chain", "[linkage_hmm]") {
    // Windowed decoding must agree with exact inference where both can run. The sites are spaced
    // well past the linkage scale, so influence fades within a few steps and a modest margin is
    // enough; at 500 bp against a 10 kb scale it would take about 137 sites.
    vector<LinkageModel::Site> sites;
    for (size_t i = 0; i < 40; ++i) {
        sites.push_back(biallelic(1000 + i * 20000,
                                  -(double)(i % 3), 0.0, -(double)((i + 1) % 3),
                                  {(int)(i % 2), (int)((i + 1) % 2), 0, 1}));
    }
    LinkageModel::Params exact;
    exact.freq_prior = 0.0;
    exact.weight = 1.0;
    exact.window = 1000;         // one window covers the chain
    exact.margin = 0;
    LinkageModel::Params windowed = exact;
    windowed.window = 8;
    windowed.margin = 12;        // margin well past the range over which linkage carries

    auto a = LinkageModel(exact).posteriors(sites);
    auto b = LinkageModel(windowed).posteriors(sites);
    REQUIRE(a.size() == b.size());
    for (size_t t = 0; t < a.size(); ++t) {
        REQUIRE(a[t].size() == b[t].size());
        for (size_t g = 0; g < a[t].size(); ++g) {
            REQUIRE(a[t][g] == Approx(b[t][g]).margin(1e-6));
        }
    }
}

TEST_CASE("The frequency prior is separable from linkage", "[linkage_hmm]") {
    // Summing state posteriors per genotype weights each genotype by how many haplotype pairs
    // spell it, which is a panel allele-frequency prior rather than linkage. Over a panel chosen
    // by haplotype sampling against the reads being genotyped, that is the same evidence twice,
    // so it must be separately switchable -- and off by default.
    LinkageModel::Params off;
    off.weight = 0.0;
    off.freq_prior = 0.0;
    LinkageModel::Params on = off;
    on.freq_prior = 1.0;

    // Flat reads, and a panel where allele 0 is much commoner than allele 1.
    vector<LinkageModel::Site> sites{
        biallelic(1000, 0.0, 0.0, 0.0, {0, 0, 0, 0, 0, 1}),
        biallelic(1500, 0.0, 0.0, 0.0, {0, 0, 0, 0, 0, 1}),
    };
    auto without = LinkageModel(off).posteriors(sites);
    auto with = LinkageModel(on).posteriors(sites);

    size_t hom_ref = LinkageModel::genotype_index(0, 0);
    // With the prior, the common allele's homozygote must gain; without it, flat reads must stay
    // flat between the genotypes the panel can spell.
    REQUIRE(with[0][hom_ref] > without[0][hom_ref]);
    REQUIRE(without[0][hom_ref] == Approx(without[0][LinkageModel::genotype_index(1, 1)])
                                        .margin(1e-6));
}

TEST_CASE("Genotype indices round-trip through the collector's decode", "[linkage_hmm]") {
    // resolve() decodes a genotype index back to an allele pair by inverting the triangular
    // number. Worth pinning: an off-by-one here would emit a plausible but wrong genotype.
    for (size_t j = 0; j < 8; ++j) {
        for (size_t i = 0; i <= j; ++i) {
            size_t idx = LinkageModel::genotype_index(i, j);
            size_t dj = 0;
            while (LinkageModel::genotype_index(0, dj) <= idx) {
                ++dj;
            }
            --dj;
            size_t di = idx - (dj * (dj + 1) / 2);
            REQUIRE(di == i);
            REQUIRE(dj == j);
        }
    }
}

//------------------------------------------------------------------------------
// phasing()

/// Every site free, sized to the chain.
static vector<size_t> unconstrained(size_t n) {
    return vector<size_t>(n, LinkageModel::NO_CONSTRAINT);
}

static size_t count_switches(const vector<LinkageModel::Phase>& ph) {
    size_t n = 0;
    for (size_t t = 1; t < ph.size(); ++t) {
        n += (ph[t].first != ph[t - 1].first) + (ph[t].second != ph[t - 1].second);
    }
    return n;
}

TEST_CASE("Phasing recovers a planted mosaic", "[linkage_hmm]") {
    // Haplotypes 0 and 1 spell what the reads want over the first half, 2 and 3 over the second,
    // so the only path explaining the whole chain switches once per strand in the middle. This is
    // the property the mosaic output rests on and it cannot be checked against posteriors(),
    // which never forms a path at all.
    LinkageModel::Params p;
    p.freq_prior = 0.0;
    p.weight = 2.0;
    LinkageModel model(p);

    vector<LinkageModel::Site> sites;
    for (size_t i = 0; i < 6; ++i) {
        vector<int> haps = (i < 3) ? vector<int>{0, 1, 0, 0} : vector<int>{0, 0, 0, 1};
        sites.push_back(biallelic(1000 + i * 100, -20.0, 0.0, -20.0, haps));
    }
    auto ph = model.phasing(sites, unconstrained(sites.size()));
    REQUIRE(ph.size() == sites.size());

    for (size_t t = 0; t < sites.size(); ++t) {
        const vector<int>& h = sites[t].haplotype_allele;
        int a = ph[t].first == NO_HAPLOTYPE ? -1 : h[ph[t].first];
        int b = ph[t].second == NO_HAPLOTYPE ? -1 : h[ph[t].second];
        REQUIRE(((a == 0 && b == 1) || (a == 1 && b == 0) || a < 0 || b < 0));
    }
    // One switch per strand, not one per site: the mosaic is piecewise, which is the whole basis
    // for run-length encoding the output.
    REQUIRE(count_switches(ph) <= 2);
}

TEST_CASE("Constrained phasing spells the required genotype everywhere", "[linkage_hmm]") {
    // The consistency guarantee the mosaic output exists to provide. If this can fail, the
    // emitted genome and the emitted VCF can disagree, which is the one thing it must not do.
    LinkageModel::Params p;
    p.freq_prior = 0.0;
    p.weight = 2.0;
    LinkageModel model(p);

    // Haplotype 1 carries allele 1 throughout and haplotype 2 alternates, so the pair (1,2)
    // spells the constraint at every site with no switch at all. Every site's *reads* are set to
    // prefer 0/0, so only the constraint can be producing the answer.
    //
    // The constraints have to be jointly explicable by some pair, which is not a weakness of the
    // test but the model working: constraints that flip genotype faster than any panel pair can
    // follow are better explained by mutations than by paying a switch per site, and the model
    // will correctly say so. Real calls come from the panel, so they do not look like that.
    size_t n = 6;
    vector<LinkageModel::Site> sites;
    vector<size_t> want;
    for (size_t i = 0; i < n; ++i) {
        vector<int> haps{0, 1, (int)(i % 2), 0};
        sites.push_back(biallelic(1000 + i * 100, 0.0, -20.0, -20.0, haps));
        want.push_back(LinkageModel::genotype_index(1, i % 2));
    }
    auto ph = model.phasing(sites, want);
    REQUIRE(ph.size() == n);
    for (size_t t = 0; t < n; ++t) {
        const vector<int>& h = sites[t].haplotype_allele;
        REQUIRE(ph[t].first != NO_HAPLOTYPE);
        REQUIRE(ph[t].second != NO_HAPLOTYPE);
        size_t got = LinkageModel::genotype_index((size_t)h[ph[t].first],
                                                  (size_t)h[ph[t].second]);
        REQUIRE(got == want[t]);
    }
    // And it should find the pair that needs no switching, not merely *a* consistent pair.
    REQUIRE(count_switches(ph) == 0);
}

TEST_CASE("A constraint no panel pair can follow is explained by mutations", "[linkage_hmm]") {
    // The other side of the same behaviour. Here the constraint flips 1/1, 0/0, 0/1 at 100 bp
    // spacing. A panel explanation would have to switch both strands twice, at about 10.6 nats a
    // switch, against about 5.8 nats per mutation, so mutations are the better answer and the
    // model returns them: some strand carries an allele its haplotype does not.
    LinkageModel::Params p;
    p.freq_prior = 0.0;
    p.weight = 2.0;
    LinkageModel model(p);
    vector<LinkageModel::Site> sites{
        biallelic(1000, 0.0, -20.0, -20.0, {0, 1, 0, 1}),
        biallelic(1100, -20.0, 0.0, -20.0, {0, 1, 0, 1}),
        biallelic(1200, -20.0, -20.0, 0.0, {0, 1, 0, 1}),
    };
    vector<size_t> want{
        LinkageModel::genotype_index(1, 1),
        LinkageModel::genotype_index(0, 0),
        LinkageModel::genotype_index(0, 1),
    };
    auto ph = model.phasing(sites, want);
    REQUIRE(ph.size() == 3);
    bool any_mutation = false;
    for (size_t t = 0; t < ph.size(); ++t) {
        REQUIRE(ph[t].first != NO_HAPLOTYPE);
        REQUIRE(ph[t].second != NO_HAPLOTYPE);
        const vector<int>& h = sites[t].haplotype_allele;
        any_mutation |= LinkageModel::genotype_index((size_t)h[ph[t].first],
                                                     (size_t)h[ph[t].second]) != want[t];
    }
    REQUIRE(any_mutation);
}

TEST_CASE("Phasing stays feasible where the panel cannot spell the call", "[linkage_hmm]") {
    // When the candidate alleles come from the panel's haplotypes, every called allele is on some
    // panel haplotype. When they come from the read support, a called allele can be one that no
    // panel haplotype carries. Here all four panel haplotypes carry allele 0 and the call is 1/1.
    // A mutation can carry any allele, so a path that spells the call still exists, and the chain
    // is phased through such a site. Each strand still names the haplotype it copies.
    LinkageModel::Params p;
    p.freq_prior = 0.0;
    p.weight = 2.0;
    LinkageModel model(p);

    vector<LinkageModel::Site> sites{
        biallelic(1000, 0.0, -20.0, -20.0, {0, 0, 0, 0}),
        biallelic(1100, 0.0, -20.0, -20.0, {0, 0, 0, 0}),
    };
    vector<size_t> want{LinkageModel::genotype_index(1, 1),
                        LinkageModel::genotype_index(1, 1)};
    auto ph = model.phasing(sites, want);
    REQUIRE(ph.size() == 2);
    REQUIRE(ph[0].first != NO_HAPLOTYPE);
    REQUIRE(ph[0].second != NO_HAPLOTYPE);
}

TEST_CASE("The pruned pair model matches the full model where it keeps the true pair",
          "[linkage_hmm]") {
    // Twelve haplotypes with pseudo-random alleles over 60 sites; the reads call the genotype
    // that haplotypes 3 and 8 spell, so the pair (3, 8) is among the few that explain the chain.
    LinkageModel::Params p;
    p.freq_prior = 0.0;
    p.weight = 2.0;
    p.haplotypes = 0;
    LinkageModel model(p);
    // The same model, keeping k haplotypes per site.
    auto keeping = [&](size_t k) {
        LinkageModel::Params pk = p;
        pk.haplotypes = k;
        return LinkageModel(pk);
    };
    const size_t m = 12;
    vector<LinkageModel::Site> sites;
    uint32_t state = 12345;
    for (size_t i = 0; i < 60; ++i) {
        vector<int> haps(m);
        for (size_t h = 0; h < m; ++h) {
            state = state * 1103515245u + 12345u;
            haps[h] = (int)((state >> 16) & 1u);
        }
        const int g = haps[3] + haps[8];
        sites.push_back(biallelic(1000 + i * 100, g == 0 ? 0.0 : -15.0, g == 1 ? 0.0 : -15.0,
                                  g == 2 ? 0.0 : -15.0, haps));
    }
    const auto full_phase = model.phasing(sites, unconstrained(sites.size()));
    const auto full_post = model.posteriors(sites);

    SECTION("k at least the panel width is the full model") {
        const LinkageModel pruned = keeping(12);
        const auto ph = pruned.phasing(sites, unconstrained(sites.size()));
        const auto post = pruned.posteriors(sites);
        for (size_t t = 0; t < sites.size(); ++t) {
            REQUIRE(ph[t].first == full_phase[t].first);
            REQUIRE(ph[t].second == full_phase[t].second);
            REQUIRE(post[t] == full_post[t]);
        }
    }
    SECTION("a pruned panel returns the full model's phasing and calls") {
        const LinkageModel pruned = keeping(4);
        const auto ph = pruned.phasing(sites, unconstrained(sites.size()));
        const auto post = pruned.posteriors(sites);
        for (size_t t = 0; t < sites.size(); ++t) {
            REQUIRE(ph[t].first == full_phase[t].first);
            REQUIRE(ph[t].second == full_phase[t].second);
            REQUIRE(post[t].size() == full_post[t].size());
            const size_t best = std::max_element(post[t].begin(), post[t].end()) - post[t].begin();
            const size_t full_best =
                std::max_element(full_post[t].begin(), full_post[t].end()) - full_post[t].begin();
            REQUIRE(best == full_best);
        }
    }
}

/// A chain of `n` sites over 12 haplotypes with pseudo-random alleles, whose reads call the
/// genotype that haplotypes `x` and `y` spell from site `from` on, and that 3 and 8 spell before.
static vector<LinkageModel::Site> pair_chain(size_t n, size_t from = 0, size_t x = 3,
                                             size_t y = 8) {
    const size_t m = 12;
    vector<LinkageModel::Site> sites;
    uint32_t state = 12345;
    for (size_t i = 0; i < n; ++i) {
        vector<int> haps(m);
        for (size_t h = 0; h < m; ++h) {
            state = state * 1103515245u + 12345u;
            haps[h] = (int)((state >> 16) & 1u);
        }
        const int g = i < from ? haps[3] + haps[8] : haps[x] + haps[y];
        sites.push_back(biallelic(1000 + i * 100, g == 0 ? 0.0 : -15.0, g == 1 ? 0.0 : -15.0,
                                  g == 2 ? 0.0 : -15.0, haps));
    }
    return sites;
}

TEST_CASE("The full pair model matches a brute-force pair HMM", "[linkage_hmm]") {
    // 8 sites over 5 haplotypes, with a 3-allele site, a haplotype missing from a site, a genotype
    // without likelihood, a constrained site, an impossible constrained site and two pins.
    LinkageModel::Params p;
    p.freq_prior = 1.0;
    p.haplotypes = 0;
    const LinkageModel model(p);
    const size_t m = 5;
    const size_t M = m * m;
    const double inf = std::numeric_limits<double>::infinity();
    uint32_t seed = 99;
    auto rnd = [&]() { seed = seed * 1103515245u + 12345u; return (seed >> 16) & 0x7fffu; };
    vector<LinkageModel::Site> sites(8);
    for (size_t t = 0; t < sites.size(); ++t) {
        LinkageModel::Site& s = sites[t];
        s.position = 1000 + t * 700 + rnd() % 300;
        s.num_alleles = t % 3 == 2 ? 3 : 2;
        for (size_t h = 0; h < m; ++h) {
            s.haplotype_allele.push_back((int)(rnd() % s.num_alleles));
        }
        for (size_t g = 0; g < s.num_alleles * (s.num_alleles + 1) / 2; ++g) {
            s.genotype_ln_likelihood.push_back(-(double)(rnd() % 1000) / 100.0);
        }
    }
    sites[3].haplotype_allele[1] = -1;
    sites[5].genotype_ln_likelihood[0] = -inf;
    vector<size_t> constraint(sites.size(), LinkageModel::NO_CONSTRAINT);
    constraint[2] = LinkageModel::genotype_index(0, 2);
    constraint[4] = LinkageModel::genotype_index(0, 0);
    // Strand probability of allele i on haplotype h, and the scaled genotype likelihood.
    auto strand_p = [&](const LinkageModel::Site& s, size_t h, size_t i) {
        const int x = s.haplotype_allele[h];
        const double base = x < 0 ? p.escape / s.num_alleles : p.mutation / (s.num_alleles - 1);
        return base + (x >= 0 && (size_t)x == i ? 1.0 - p.mutation - base : 0.0);
    };
    auto like = [&](const LinkageModel::Site& s, size_t i, size_t j) {
        const auto& ll = s.genotype_ln_likelihood;
        return exp(ll[LinkageModel::genotype_index(min(i, j), max(i, j))]
                   - *std::max_element(ll.begin(), ll.end()));
    };
    // Emission of the ordered pair (a, b), and its share for genotype {i, j} drawn in that order.
    auto share = [&](size_t t, size_t a, size_t b, size_t i, size_t j, bool constrained) {
        const LinkageModel::Site& s = sites[t];
        if (constrained && constraint[t] != LinkageModel::NO_CONSTRAINT
            && LinkageModel::genotype_index(min(i, j), max(i, j)) != constraint[t]) {
            return 0.0;
        }
        return strand_p(s, a, i) * strand_p(s, b, j) * like(s, i, j);
    };
    auto emission = [&](size_t t, size_t k, bool constrained) {
        double e = 0.0;
        for (size_t i = 0; i < sites[t].num_alleles; ++i) {
            for (size_t j = 0; j < sites[t].num_alleles; ++j) {
                e += share(t, k / m, k % m, i, j, constrained);
            }
        }
        return e;
    };
    auto trans = [&](size_t t, size_t from, size_t to) {
        const double rho = model.switch_probability(sites[t].position - sites[t - 1].position);
        auto one = [&](size_t x, size_t y) { return (x == y ? 1.0 - rho : 0.0) + rho / m; };
        return one(from / m, to / m) * one(from % m, to % m);
    };
    // Forward-backward posteriors, unconstrained and unpinned.
    const size_t n = sites.size();
    vector<vector<double>> alpha(n, vector<double>(M)), beta(n, vector<double>(M, 1.0));
    for (size_t t = 0; t < n; ++t) {
        for (size_t k = 0; k < M; ++k) {
            double prior = 0.0;
            for (size_t j = 0; j < M; ++j) {
                prior += t == 0 ? (j == k ? 1.0 : 0.0) : alpha[t - 1][j] * trans(t, j, k);
            }
            alpha[t][k] = prior * emission(t, k, false);
        }
    }
    for (size_t t = n - 1; t-- > 0;) {
        for (size_t k = 0; k < M; ++k) {
            beta[t][k] = 0.0;
            for (size_t j = 0; j < M; ++j) {
                beta[t][k] += trans(t + 1, k, j) * emission(t + 1, j, false) * beta[t + 1][j];
            }
        }
    }
    const auto post = model.posteriors(sites);
    for (size_t t = 0; t < n; ++t) {
        vector<double> want(sites[t].genotype_ln_likelihood.size(), 0.0);
        for (size_t k = 0; k < M; ++k) {
            const double w = alpha[t][k] * beta[t][k] / emission(t, k, false);
            for (size_t i = 0; i < sites[t].num_alleles; ++i) {
                for (size_t j = 0; j < sites[t].num_alleles; ++j) {
                    want[LinkageModel::genotype_index(min(i, j), max(i, j))] +=
                        w * share(t, k / m, k % m, i, j, false);
                }
            }
        }
        const double total = std::accumulate(want.begin(), want.end(), 0.0);
        REQUIRE(post[t].size() == want.size());
        for (size_t g = 0; g < want.size(); ++g) {
            REQUIRE(std::abs(post[t][g] - want[g] / total) <= 1e-9 * want[g] / total + 1e-15);
        }
    }
    // Viterbi with the constraints and two pins, restarting where no state survives.
    sites[1].pinned = true;
    sites[1].pin_first = 2;
    sites[1].pin_second = 0;
    sites[6].pinned = true;
    sites[6].pin_first = 0;
    sites[6].pin_second = 3;
    auto pinned_e = [&](size_t t, size_t k) {
        const LinkageModel::Site& s = sites[t];
        return s.pinned && k != s.pin_first * m + s.pin_second ? 0.0 : emission(t, k, true);
    };
    vector<double> delta(M);
    vector<vector<size_t>> back(n, vector<size_t>(M));
    for (size_t k = 0; k < M; ++k) {
        delta[k] = pinned_e(0, k) > 0.0 ? log(pinned_e(0, k)) - log((double)M) : -inf;
    }
    for (size_t t = 1; t < n; ++t) {
        vector<double> next(M, -inf);
        for (size_t k = 0; k < M; ++k) {
            for (size_t j = 0; j < M && pinned_e(t, k) > 0.0; ++j) {
                const double v = delta[j] + log(trans(t, j, k)) + log(pinned_e(t, k));
                if (v > next[k]) {
                    next[k] = v;
                    back[t][k] = j;
                }
            }
        }
        if (std::ranges::none_of(next, [&](double v) { return v > -inf; })) {
            for (size_t k = 0; k < M; ++k) {
                next[k] = pinned_e(t, k) > 0.0 ? log(pinned_e(t, k)) : -inf;
                back[t][k] = k;
            }
        }
        delta = std::move(next);
    }
    const auto ph = model.phasing(sites, constraint);
    size_t k = (size_t)(std::max_element(delta.begin(), delta.end()) - delta.begin());
    for (size_t t = n; t-- > 0; k = t > 0 ? back[t][k] : k) {
        REQUIRE(ph[t].first == k / m);
        REQUIRE(ph[t].second == k % m);
    }
}

TEST_CASE("Pruned phasing restarts after a site the constraint makes impossible",
          "[linkage_hmm]") {
    // Site 15 is constrained to a genotype with no likelihood, so no state survives it and the
    // path restarts there and at the site after it. With 2 haplotypes kept, and the reads calling
    // the pair (10, 11) after site 15, the restarted site keeps haplotypes site 15 does not, and
    // every site must still name a panel haplotype.
    LinkageModel::Params p;
    p.freq_prior = 0.0;
    p.window = 6;
    p.margin = 2;
    p.haplotypes = 2;
    LinkageModel model(p);
    vector<LinkageModel::Site> sites = pair_chain(30, 16, 10, 11);
    vector<size_t> constraint = unconstrained(sites.size());
    sites[15].genotype_ln_likelihood = {0.0, 0.0, -std::numeric_limits<double>::infinity()};
    constraint[15] = LinkageModel::genotype_index(1, 1);
    const auto ph = model.phasing(sites, constraint);
    REQUIRE(ph.size() == sites.size());
    for (size_t t = 0; t < sites.size(); ++t) {
        REQUIRE(ph[t].first < 12);
        REQUIRE(ph[t].second < 12);
    }
}

TEST_CASE("Pruned phasing keeps pins and matches the full model across window seams",
          "[linkage_hmm]") {
    LinkageModel::Params p;
    p.freq_prior = 0.0;
    p.window = 10;
    p.margin = 3;
    p.haplotypes = 0;
    vector<LinkageModel::Site> sites = pair_chain(60);
    // Pin site 20 to the true pair with its strands swapped.
    sites[20].pinned = true;
    sites[20].pin_first = 8;
    sites[20].pin_second = 3;
    const LinkageModel full(p);
    p.haplotypes = 4;
    const LinkageModel pruned(p);
    const auto full_ph = full.phasing(sites, unconstrained(sites.size()));
    const auto ph = pruned.phasing(sites, unconstrained(sites.size()));
    REQUIRE(ph[20].first == 8);
    REQUIRE(ph[20].second == 3);
    for (size_t t = 0; t < sites.size(); ++t) {
        REQUIRE(ph[t].first == full_ph[t].first);
        REQUIRE(ph[t].second == full_ph[t].second);
    }
}

TEST_CASE("The pruned pair model keeps a carrier of every plausible allele", "[linkage_hmm]") {
    // Three alleles: haplotypes 0-5 carry 0, 6 carries 1, 7 carries 2, and the reads call 1/2.
    // With one active haplotype by ranking, the other allele's only carrier must still be added.
    LinkageModel::Params p;
    p.freq_prior = 0.0;
    p.haplotypes = 0;
    LinkageModel model(p);
    p.haplotypes = 1;
    LinkageModel pruned_model(p);
    LinkageModel::Site site;
    site.position = 1000;
    site.num_alleles = 3;
    // VCF order: 0/0 0/1 1/1 0/2 1/2 2/2.
    site.genotype_ln_likelihood = {-30.0, -20.0, -20.0, -20.0, 0.0, -20.0};
    site.haplotype_allele = {0, 0, 0, 0, 0, 0, 1, 2};
    vector<LinkageModel::Site> sites{site};
    const auto full = model.posteriors(sites);
    const auto pruned = pruned_model.posteriors(sites);
    const auto ph = pruned_model.phasing(sites, {LinkageModel::genotype_index(1, 2)});
    REQUIRE(best_genotype(full[0]) == LinkageModel::genotype_index(1, 2));
    REQUIRE(best_genotype(pruned[0]) == LinkageModel::genotype_index(1, 2));
    REQUIRE(std::min(ph[0].first, ph[0].second) == 6);
    REQUIRE(std::max(ph[0].first, ph[0].second) == 7);
    // The pruned posterior is close to the full one, since the pair (6, 7) holds nearly all mass.
    REQUIRE(std::abs(pruned[0][LinkageModel::genotype_index(1, 2)]
                     - full[0][LinkageModel::genotype_index(1, 2)]) < 1e-3);
}

TEST_CASE("Window seams do not manufacture switches", "[linkage_hmm]") {
    // Decoded independently, two windows could choose different states where they meet, putting a
    // switch at every window boundary.
    //
    // A chain one haplotype pair explains throughout must phase to zero switches whatever the
    // window size, so run it with a window far shorter than the chain to force seams.
    LinkageModel::Params p;
    p.freq_prior = 0.0;
    p.weight = 2.0;
    p.window = 5;
    p.margin = 2;
    LinkageModel model(p);

    vector<LinkageModel::Site> sites;
    for (size_t i = 0; i < 40; ++i) {
        sites.push_back(biallelic(1000 + i * 100, -20.0, 0.0, -20.0, {0, 1, 0, 1}));
    }
    auto windowed = model.phasing(sites, unconstrained(sites.size()));

    LinkageModel::Params q = p;
    q.window = 1000;   // one window, no seams
    LinkageModel exact(q);
    auto whole = exact.phasing(sites, unconstrained(sites.size()));

    REQUIRE(windowed.size() == whole.size());
    REQUIRE(count_switches(windowed) == 0);
    REQUIRE(count_switches(whole) == 0);
}

/// A haploid site: one likelihood per allele, indexed by allele rather than by genotype pair.
static LinkageModel::Site haploid_site(size_t position, double ln_0, double ln_1,
                                       const vector<int>& haps) {
    LinkageModel::Site s;
    s.position = position;
    s.num_alleles = 2;
    s.genotype_ln_likelihood = {ln_0, ln_1};
    s.haplotype_allele = haps;
    return s;
}

TEST_CASE("A haploid chain gets a mosaic", "[linkage_hmm]") {
    // A haploid chain, as on chrY or on chrX outside the pseudoautosomal regions: the states are
    // single haplotypes.
    //
    // Haplotype 1 carries the alleles the reads want over the first half and haplotype 3 over the
    // second, so the one path explaining the chain switches once.
    LinkageModel::Params p;
    p.freq_prior = 0.0;
    p.weight = 2.0;
    LinkageModel model(p);

    vector<LinkageModel::Site> sites;
    for (size_t i = 0; i < 6; ++i) {
        vector<int> haps = (i < 3) ? vector<int>{0, 1, 0, 0} : vector<int>{0, 0, 0, 1};
        sites.push_back(haploid_site(1000 + i * 100, -20.0, 0.0, haps));
    }
    vector<size_t> free_all(sites.size(), LinkageModel::NO_CONSTRAINT);
    auto path = model.phasing(sites, free_all, /*ploidy*/ 1);
    REQUIRE(path.size() == sites.size());

    // Every site must be explained by a haplotype carrying the allele the reads chose.
    for (size_t t = 0; t < sites.size(); ++t) {
        // One strand, so `second` names none everywhere and only `first` says anything.
        REQUIRE(path[t].second == NO_HAPLOTYPE);
        if (path[t].first == NO_HAPLOTYPE) {
            continue;
        }
        REQUIRE(sites[t].haplotype_allele[path[t].first] == 1);
    }
    size_t switches = 0;
    for (size_t t = 1; t < path.size(); ++t) {
        switches += (path[t].first != path[t - 1].first);
    }
    REQUIRE(switches <= 1);
}

TEST_CASE("Haploid posteriors are a distribution over alleles", "[linkage_hmm]") {
    LinkageModel::Params p;
    p.freq_prior = 0.0;
    p.weight = 2.0;
    LinkageModel model(p);
    vector<LinkageModel::Site> sites{
        haploid_site(1000, 0.0, -5.0, {0, 1, 0, 1}),
        haploid_site(1100, -5.0, 0.0, {0, 1, 0, 1}),
    };
    auto post = model.posteriors(sites, /*ploidy*/ 1);
    REQUIRE(post.size() == 2);
    for (const auto& row : post) {
        // One entry per allele, not per genotype pair -- getting that wrong would index a
        // triangular vector with an allele and silently mis-call.
        REQUIRE(row.size() == 2);
        double sum = 0.0;
        for (double v : row) {
            REQUIRE(v >= 0.0);
            sum += v;
        }
        REQUIRE(sum == Approx(1.0).margin(1e-9));
    }
}

TEST_CASE("Haploid posteriors are empty, not allele 0, when no state can explain a site",
          "[linkage_hmm]") {
    LinkageModel::Params p;
    p.freq_prior = 0.0;
    p.weight = 1.0;
    LinkageModel model(p);
    const double NINF = -numeric_limits<double>::infinity();

    // No allele has a finite likelihood, so every state has zero mass. An empty posterior keeps
    // the site's own call, as at ploidy 2; a vector of zeros would read as allele 0.
    vector<LinkageModel::Site> none{haploid_site(1000, NINF, NINF, {0, 1})};
    auto post = model.posteriors(none, /*ploidy*/ 1);
    REQUIRE(post.size() == 1);
    REQUIRE(post[0].empty());

    // An entering message all on haplotype 0, whose allele 1 is too unlikely to be represented.
    // The message and the reads disagree outright, so the decode starts from a uniform
    // distribution instead, and the reads choose allele 0.
    vector<LinkageModel::Site> clash{haploid_site(1000, 0.0, -1000.0, {1, 0})};
    vector<double> message{1.0, 0.0, 0.0};
    post = model.posteriors(clash, /*ploidy*/ 1, &message);
    REQUIRE(post.size() == 1);
    REQUIRE(post[0].size() == 2);
    REQUIRE(post[0][0] == Approx(1.0));
}

TEST_CASE("Constrained haploid phasing spells the called allele", "[linkage_hmm]") {
    // The same consistency guarantee the diploid path gives: the emitted mosaic must agree with
    // the emitted VCF.
    LinkageModel::Params p;
    p.freq_prior = 0.0;
    p.weight = 2.0;
    LinkageModel model(p);
    vector<LinkageModel::Site> sites;
    vector<size_t> want;
    for (size_t i = 0; i < 6; ++i) {
        // Haplotype 2 carries allele 1 throughout; the reads prefer allele 0 everywhere, so only
        // the constraint can produce the answer.
        sites.push_back(haploid_site(1000 + i * 100, 0.0, -20.0, {0, 0, 1, 0}));
        want.push_back(1);
    }
    auto path = model.phasing(sites, want, /*ploidy*/ 1);
    REQUIRE(path.size() == 6);
    for (size_t t = 0; t < 6; ++t) {
        REQUIRE(path[t].first != NO_HAPLOTYPE);
        REQUIRE(sites[t].haplotype_allele[path[t].first] == 1);
    }
}

TEST_CASE("Haploid window seams do not manufacture switches", "[linkage_hmm]") {
    LinkageModel::Params p;
    p.freq_prior = 0.0;
    p.weight = 2.0;
    p.window = 5;
    p.margin = 2;
    LinkageModel model(p);
    vector<LinkageModel::Site> sites;
    for (size_t i = 0; i < 40; ++i) {
        sites.push_back(haploid_site(1000 + i * 100, -20.0, 0.0, {0, 1, 0, 1}));
    }
    vector<size_t> free_all(sites.size(), LinkageModel::NO_CONSTRAINT);
    auto path = model.phasing(sites, free_all, /*ploidy*/ 1);
    size_t switches = 0;
    for (size_t t = 1; t < path.size(); ++t) {
        switches += (path[t].first != path[t - 1].first);
    }
    REQUIRE(switches == 0);
}

TEST_CASE("Haploid phasing traces haplotypes past index 65535", "[linkage_hmm]") {
    // Only the last haplotype carries the allele the reads want. Its index does not fit in 16
    // bits, so a narrower backpointer would send the path to another haplotype.
    LinkageModel::Params p;
    p.freq_prior = 0.0;
    p.weight = 2.0;
    LinkageModel model(p);
    const size_t n_hap = 65538;
    vector<int> haps(n_hap, 0);
    haps.back() = 1;
    vector<LinkageModel::Site> sites;
    for (size_t i = 0; i < 3; ++i) {
        sites.push_back(haploid_site(1000 + i * 100, -20.0, 0.0, haps));
    }
    vector<size_t> free_all(sites.size(), LinkageModel::NO_CONSTRAINT);
    auto path = model.phasing(sites, free_all, /*ploidy*/ 1);
    REQUIRE(path.size() == sites.size());
    for (const auto& phase : path) {
        REQUIRE(phase.first == n_hap - 1);
    }
}

TEST_CASE("The full diploid model refuses a panel too wide for its backpointers",
          "[linkage_hmm]") {
    LinkageModel::Params p;
    p.freq_prior = 0.0;
    p.weight = 2.0;
    p.haplotypes = 0;
    LinkageModel model(p);
    vector<int> haps(65537, 0);
    vector<LinkageModel::Site> sites{biallelic(1000, 0.0, -5.0, -10.0, haps),
                                     biallelic(1100, 0.0, -5.0, -10.0, haps)};
    REQUIRE_THROWS_AS(model.phasing(sites, unconstrained(sites.size())), runtime_error);
    // Keeping fewer haplotypes per site, the same panel phases.
    p.haplotypes = 4;
    LinkageModel pruned(p);
    REQUIRE(pruned.phasing(sites, unconstrained(sites.size())).size() == sites.size());
}

TEST_CASE("Phasing is deterministic", "[linkage_hmm]") {
    // Two runs over one input must agree exactly. Ties broken by iteration order are
    // deterministic; ties broken by anything else would make the emitted genome irreproducible
    // without moving any accuracy metric.
    LinkageModel::Params p;
    p.freq_prior = 0.0;
    p.weight = 2.0;
    LinkageModel model(p);
    vector<LinkageModel::Site> sites;
    for (size_t i = 0; i < 20; ++i) {
        sites.push_back(biallelic(1000 + i * 137, -3.0, 0.0, -2.0,
                                  {(int)(i % 2), 1, 0, (int)((i + 1) % 2)}));
    }
    auto a = model.phasing(sites, unconstrained(sites.size()));
    auto b = model.phasing(sites, unconstrained(sites.size()));
    REQUIRE(a.size() == b.size());
    for (size_t t = 0; t < a.size(); ++t) {
        REQUIRE(a[t].first == b[t].first);
        REQUIRE(a[t].second == b[t].second);
    }
}

TEST_CASE("The transition over kept haplotypes computes the pair transition", "[linkage_hmm]") {
    // Asserted to 1e-12 rather than bit-identity, since the two add their terms in another order.
    const size_t m = 5;
    vector<double> in(m * m);
    // A fixed, uneven state vector. Deterministic rather than random: a failure has to be
    // reproducible, and there is nothing about randomness this test needs.
    for (size_t i = 0; i < m * m; ++i) {
        in[i] = 0.001 + 0.37 * ((double)((i * 7919) % 101) / 101.0);
    }

    // The transition written out here, so that the comparison is not against the code's own
    // factorisation.
    auto reference = [&](double rho, vector<double>& out) {
        double stay = 1.0 - rho;
        double jump = rho / (double)m;
        vector<double> row(m, 0.0), col(m, 0.0);
        double total = 0.0;
        for (size_t a = 0; a < m; ++a) {
            for (size_t b = 0; b < m; ++b) {
                double v = in[a * m + b];
                row[a] += v;
                col[b] += v;
                total += v;
            }
        }
        out.assign(m * m, 0.0);
        for (size_t a = 0; a < m; ++a) {
            for (size_t b = 0; b < m; ++b) {
                out[a * m + b] = stay * stay * in[a * m + b]
                                 + stay * jump * (row[a] + col[b])
                                 + jump * jump * total;
            }
        }
    };

    for (double rho : {0.0, 1e-4, 0.013, 0.5, 0.97, 1.0}) {
        vector<double> want, got;
        reference(rho, want);
        transition_apply(in, m, rho, got);
        REQUIRE(got.size() == want.size());
        for (size_t i = 0; i < want.size(); ++i) {
            REQUIRE(got[i] == Approx(want[i]).margin(1e-12));
        }
    }
}

TEST_CASE("A larger gap gives a larger switch probability", "[linkage_hmm]") {
    LinkageModel::Params p;
    p.freq_prior = 0.0;
    p.weight = 1.0;
    p.scale = 10000.0;
    p.rho_min = 1e-3;
    LinkageModel model(p);
    REQUIRE(model.switch_probability(1000) < model.switch_probability(5000));
}


TEST_CASE("A run-length site is two alleles one homopolymer length apart", "[linkage_hmm]") {
    // In scope: the same base, inserted or deleted, inside a run of at least min_run.
    REQUIRE(LinkageModel::run_length_site({"CAAAAAAAAT", "CAAAAAAAT"}, 8));
    REQUIRE(LinkageModel::run_length_site({"CAAAAAAAT", "CAAAAAAAAAT"}, 8));
    // Either order, and among more than two alleles.
    REQUIRE(LinkageModel::run_length_site({"CGT", "CAAAAAAAAAT", "CAAAAAAAT"}, 8));
    // The run is measured in the longer allele of the pair: 8 there, 7 in the shorter.
    REQUIRE(LinkageModel::run_length_site({"C" + string(8, 'A') + "T", "C" + string(7, 'A') + "T"}, 8));
    REQUIRE_FALSE(LinkageModel::run_length_site({"C" + string(7, 'A') + "T", "C" + string(6, 'A') + "T"}, 8));
    // Not in scope: a substitution, a mixed-base insertion, a tandem repeat, a lone allele.
    REQUIRE_FALSE(LinkageModel::run_length_site({"CAAAAAAAAAT", "CAAAAGAAAAT"}, 8));
    REQUIRE_FALSE(LinkageModel::run_length_site({"CAAAAAAAAAT", "CAAAAAAAAAGAT"}, 8));
    REQUIRE_FALSE(LinkageModel::run_length_site({"CACACACACACACAT", "CACACACACACACACAT"}, 8));
    REQUIRE_FALSE(LinkageModel::run_length_site({"CAAAAAAAAAT"}, 8));
    // A base inserted beside a run of a different base is not a run-length change of that run.
    REQUIRE_FALSE(LinkageModel::run_length_site({"CAAAAAAAAAT", "CAAAAAAAAAGT"}, 8));
    // Over 49 bp apart is not a homopolymer miscount.
    REQUIRE_FALSE(LinkageModel::run_length_site({"C" + string(80, 'A') + "T", "C" + string(20, 'A') + "T"}, 8));
    // A run that reaches an end of the allele continues into a boundary node the graph cut it at,
    // so it counts as long however short it looks inside the allele.
    REQUIRE(LinkageModel::run_length_site({"TTTTCAAA", "TTTCAAA"}, 11));
    REQUIRE(LinkageModel::run_length_site({"GAAT", "GAATT"}, 11));
    REQUIRE_FALSE(LinkageModel::run_length_site({"GCAAAAT", "GCAAAT"}, 11));
    // With a reference allele named, only pairs that include it count: two ALTs a poly-A length
    // apart do not put a site in scope when neither is a run-length change of the reference.
    const vector<string> alts{"CGT", "C" + string(9, 'A') + "T", "C" + string(10, 'A') + "T"};
    REQUIRE(LinkageModel::run_length_site(alts, 8));
    REQUIRE_FALSE(LinkageModel::run_length_site(alts, 8, 0));
    REQUIRE(LinkageModel::run_length_site(alts, 8, 1));
}

TEST_CASE("An SV site's candidate alleles differ in length by 50 bp or more", "[linkage_hmm]") {
    REQUIRE_FALSE(LinkageModel::sv_site({1, 50}));
    REQUIRE(LinkageModel::sv_site({1, 51}));
    REQUIRE(LinkageModel::sv_site({30, 2, 80}));
    REQUIRE_FALSE(LinkageModel::sv_site({120}));
    REQUIRE_FALSE(LinkageModel::sv_site({}));
    REQUIRE(LinkageModel::sv_site({0, 50}));
}

TEST_CASE("An SV site takes sv_prior, even where it is also a run-length site", "[linkage_hmm]") {
    LinkageModel::Params params;
    params.hp_prior = 20.0;
    params.hp_prior_run = 11;
    params.sv_prior = 4.0;
    // Two candidates one homopolymer copy apart and a third 60 bp longer: both an SV site and a
    // run-length site.
    const vector<string> alleles = {"C" + string(12, 'A') + "T", "C" + string(13, 'A') + "T",
                                    "C" + string(12, 'A') + "T" + string(60, 'G')};
    REQUIRE(LinkageModel::run_length_site(alleles, params.hp_prior_run));
    const vector<size_t> lengths = {alleles[0].size(), alleles[1].size(), alleles[2].size()};
    REQUIRE(LinkageModel::sv_site(lengths));
    auto spell = [&]() { return alleles; };
    REQUIRE(LinkageModel::site_freq_prior(params, lengths, spell) == 4.0);
    // Without sv_prior, the same site takes hp_prior; with neither, the model's own exponent.
    params.sv_prior = 0.0;
    REQUIRE(LinkageModel::site_freq_prior(params, lengths, spell) == 20.0);
    params.hp_prior = 0.0;
    REQUIRE(LinkageModel::site_freq_prior(params, lengths, spell) == -1.0);
    // A short run-length difference is not an SV site and keeps hp_prior.
    params.hp_prior = 20.0;
    params.sv_prior = 4.0;
    const vector<string> short_alleles = {"C" + string(12, 'A') + "T", "C" + string(13, 'A') + "T"};
    REQUIRE(LinkageModel::site_freq_prior(params, {14, 15}, [&]() { return short_alleles; }) == 20.0);
}

TEST_CASE("A site's own exponent replaces freq_prior in its decode, and only there", "[linkage_hmm]") {
    // Reads mildly prefer 0/1; three of four panel haplotypes carry allele 0. A strong enough
    // exponent at site 1 lets the panel's 0/0 win there, and must leave site 2 untouched.
    LinkageModel::Params p;
    p.weight = 0.0;  // memoryless, so each site is its own emission times its own prior
    p.freq_prior = 1.0;
    LinkageModel model(p);
    vector<LinkageModel::Site> sites{
        biallelic(1000, -1.0, 0.0, -20.0, {0, 0, 0, 1}),
        biallelic(1200, -1.0, 0.0, -20.0, {0, 0, 0, 1}),
    };
    auto base = model.posteriors(sites);
    REQUIRE(best_genotype(base[0]) == LinkageModel::genotype_index(0, 1));
    sites[0].freq_prior = 60.0;
    auto post = model.posteriors(sites);
    REQUIRE(best_genotype(post[0]) == LinkageModel::genotype_index(0, 0));
    for (double v : post[0]) {
        REQUIRE(std::isfinite(v));
    }
    REQUIRE(post[1] == base[1]);
}


//------------------------------------------------------------------------------
// Mutation

/// P(allele i | a strand whose haplotype carries `allele`), as `Params::mutation` defines it, written
/// out case by case rather than through the model's base-plus-point-mass form.
static double strand_p(int allele, size_t i, size_t n, double mutation, double escape) {
    if (allele < 0) {
        return escape / (double)n;
    }
    if (n == 1) {
        return 1.0;
    }
    return (size_t)allele == i ? 1.0 - mutation : mutation / (double)(n - 1);
}

TEST_CASE("Mutation posteriors match a brute-force sum over paths and alleles", "[linkage_hmm]") {
    // The model sums a state's emission over its strands' alleles in four terms, and splits each
    // state's mass three ways for the frequency prior. At freq_prior 1 the split changes nothing,
    // so the posteriors must equal a plain sum over every path and every ordered allele pair.
    // Haplotype 2 does not pass through the first site, and no haplotype carries allele 2 at the
    // second.
    LinkageModel::Params p;
    p.freq_prior = 1.0;
    p.weight = 1.0;
    p.mutation = 0.05;
    p.escape = 0.02;
    LinkageModel model(p);
    const size_t n = 3, m = 3;

    LinkageModel::Site s1, s2;
    s1.position = 1000;
    s1.num_alleles = n;
    s1.haplotype_allele = {0, 1, -1};
    s1.genotype_ln_likelihood = {-1.0, -0.5, -3.0, -2.0, -4.0, -6.0};
    s2.position = 1400;
    s2.num_alleles = n;
    s2.haplotype_allele = {0, 1, 1};
    s2.genotype_ln_likelihood = {-5.0, -3.0, -4.0, -0.2, -2.5, -1.0};
    const vector<LinkageModel::Site> sites{s1, s2};
    auto post = model.posteriors(sites);

    // joint(s, a, b, g): P(genotype g, reads | state (a, b)).
    auto joint = [&](const LinkageModel::Site& s, size_t a, size_t b, size_t g) {
        double v = 0.0;
        for (size_t i = 0; i < n; ++i) {
            for (size_t j = 0; j < n; ++j) {
                if (LinkageModel::genotype_index(i, j) == g) {
                    v += strand_p(s.haplotype_allele[a], i, n, p.mutation, p.escape)
                         * strand_p(s.haplotype_allele[b], j, n, p.mutation, p.escape)
                         * exp(s.genotype_ln_likelihood[g]);
                }
            }
        }
        return v;
    };
    auto emission = [&](const LinkageModel::Site& s, size_t a, size_t b) {
        double v = 0.0;
        for (size_t g = 0; g < 6; ++g) {
            v += joint(s, a, b, g);
        }
        return v;
    };
    const double rho = model.switch_probability(400);
    auto step = [&](size_t from, size_t to) { return (from == to ? 1.0 - rho : 0.0) + rho / m; };

    vector<vector<double>> want(2, vector<double>(6, 0.0));
    for (size_t a1 = 0; a1 < m; ++a1) {
        for (size_t b1 = 0; b1 < m; ++b1) {
            for (size_t a2 = 0; a2 < m; ++a2) {
                for (size_t b2 = 0; b2 < m; ++b2) {
                    const double t = step(a1, a2) * step(b1, b2);
                    for (size_t g = 0; g < 6; ++g) {
                        want[0][g] += joint(s1, a1, b1, g) * t * emission(s2, a2, b2);
                        want[1][g] += emission(s1, a1, b1) * t * joint(s2, a2, b2, g);
                    }
                }
            }
        }
    }
    for (size_t k = 0; k < 2; ++k) {
        double total = 0.0;
        for (double v : want[k]) {
            total += v;
        }
        REQUIRE(post[k].size() == 6);
        for (size_t g = 0; g < 6; ++g) {
            REQUIRE(post[k][g] == Approx(want[k][g] / total).margin(1e-12));
        }
    }
}

TEST_CASE("Haploid mutation posteriors match a brute-force sum over paths and alleles",
          "[linkage_hmm]") {
    LinkageModel::Params p;
    p.freq_prior = 1.0;
    p.weight = 1.0;
    p.mutation = 0.05;
    p.escape = 0.02;
    LinkageModel model(p);
    const size_t n = 3, m = 3;

    LinkageModel::Site s1, s2;
    for (LinkageModel::Site* s : {&s1, &s2}) {
        s->num_alleles = n;
    }
    s1.position = 1000;
    s1.haplotype_allele = {0, 1, -1};
    s1.genotype_ln_likelihood = {-1.0, -0.5, -3.0};
    s2.position = 1400;
    s2.haplotype_allele = {0, 1, 1};
    s2.genotype_ln_likelihood = {-5.0, -3.0, -0.2};
    auto post = model.posteriors({s1, s2}, 1);

    auto joint = [&](const LinkageModel::Site& s, size_t a, size_t i) {
        return strand_p(s.haplotype_allele[a], i, n, p.mutation, p.escape)
               * exp(s.genotype_ln_likelihood[i]);
    };
    auto emission = [&](const LinkageModel::Site& s, size_t a) {
        return joint(s, a, 0) + joint(s, a, 1) + joint(s, a, 2);
    };
    const double rho = model.switch_probability(400);
    vector<vector<double>> want(2, vector<double>(n, 0.0));
    for (size_t a1 = 0; a1 < m; ++a1) {
        for (size_t a2 = 0; a2 < m; ++a2) {
            const double t = (a1 == a2 ? 1.0 - rho : 0.0) + rho / m;
            for (size_t i = 0; i < n; ++i) {
                want[0][i] += joint(s1, a1, i) * t * emission(s2, a2);
                want[1][i] += emission(s1, a1) * t * joint(s2, a2, i);
            }
        }
    }
    for (size_t k = 0; k < 2; ++k) {
        const double total = want[k][0] + want[k][1] + want[k][2];
        REQUIRE(post[k].size() == n);
        for (size_t i = 0; i < n; ++i) {
            REQUIRE(post[k][i] == Approx(want[k][i] / total).margin(1e-12));
        }
    }
}

TEST_CASE("A strand keeps its haplotype through an allele no haplotype carries",
          "[linkage_hmm]") {
    // Haplotypes 0 and 1 spell the call at every site but the middle one, where the call is 1/2
    // and nothing carries allele 2. Haplotype 0 carries allele 2 there as a mutation, and neither
    // strand switches.
    LinkageModel::Params p;
    p.freq_prior = 0.0;
    p.weight = 2.0;
    p.mutation = 1e-3;
    LinkageModel model(p);
    vector<LinkageModel::Site> sites;
    vector<size_t> want;
    for (size_t i = 0; i < 5; ++i) {
        if (i == 2) {
            LinkageModel::Site s;
            s.position = 1000 + i * 100;
            s.num_alleles = 3;
            s.genotype_ln_likelihood.assign(6, -20.0);
            s.genotype_ln_likelihood[LinkageModel::genotype_index(1, 2)] = 0.0;
            s.haplotype_allele = {0, 1, 0, 1};
            sites.push_back(s);
            want.push_back(LinkageModel::genotype_index(1, 2));
        } else {
            sites.push_back(biallelic(1000 + i * 100, -20.0, 0.0, -20.0,
                                      i % 2 ? vector<int>{0, 1, 1, 0} : vector<int>{0, 1, 0, 1}));
            want.push_back(LinkageModel::genotype_index(0, 1));
        }
    }
    auto ph = model.phasing(sites, want);
    REQUIRE(ph.size() == sites.size());
    for (size_t t = 0; t < ph.size(); ++t) {
        REQUIRE(ph[t].first != NO_HAPLOTYPE);
        REQUIRE(ph[t].second != NO_HAPLOTYPE);
    }
    REQUIRE(count_switches(ph) == 0);
    // The strands are haplotypes 0 and 1, in either order.
    REQUIRE(min(ph[0].first, ph[0].second) == 0);
    REQUIRE(max(ph[0].first, ph[0].second) == 1);
}

}
}
