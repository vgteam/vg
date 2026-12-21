/// \file linkage_model.cpp
/// Tests for the Li-Stephens linkage layer. The properties tested here are the ones the design
/// note (planning/vg-call-linkage-hmm.md, section 8) named in advance, and two of them exist to
/// catch harm rather than to confirm gain.

#include <algorithm>
#include <cmath>
#include <limits>
#include <numeric>
#include <stdexcept>
#include <vector>

#include "../../src/unittest/catch.hpp"
#include "../limit_counts.hpp"
#include "../linkage_model.hpp"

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

/// Return the crossing set whose first word is `mask`.
static CrossingSet mask_set(uint64_t mask) {
    return {&mask, 1};
}

/// Record a site from a dense likelihood vector in genotype-index order and a panel in allele
/// numbering. The collector takes candidate traversal indices; these tests use the identity case,
/// where a traversal index equals its allele number, since they exercise the model and the arenas
/// rather than the numbering. Construction of the compact space is tested separately, against
/// `compact_allele_space`.
static void record_dense(LinkageCollector& c, const string& contig, size_t position,
                         size_t num_alleles, const vector<double>& dense_gls,
                         const vector<int>& panel, size_t called_i, size_t called_j,
                         size_t record_key, double share, size_t ploidy = 2,
                         int64_t start_node = 0, int64_t end_node = 0,
                         bool nested = false, size_t parent_record_key = 0, const CrossingSet& parent_crossing = {}, size_t level = 0,
                         bool emitted = true, size_t chain_key = 0, bool unpositioned = false) {
    map<vector<int>, double> gls;
    if (ploidy == 1) {
        for (size_t a = 0; a < num_alleles && a < dense_gls.size(); ++a) {
            gls[vector<int>{(int)a}] = dense_gls[a];
        }
    } else {
        for (size_t j = 0; j < num_alleles; ++j) {
            for (size_t i = 0; i <= j; ++i) {
                size_t g = LinkageModel::genotype_index(i, j);
                if (g < dense_gls.size()) {
                    gls[vector<int>{(int)i, (int)j}] = dense_gls[g];
                }
            }
        }
    }
    vector<int> ident(num_alleles);
    for (size_t i = 0; i < num_alleles; ++i) {
        ident[i] = (int)i;
    }
    c.record(SiteLocus{contig, position}, gls, panel,
             LinkageCollector::DirectCall{
                 .called_i = (int)called_i,
                 .called_j = (int)called_j,
                 .ploidy = ploidy,
                 .quality = LinkageCollector::DirectQuality{.explained_share = share},
             },
             ident, record_key,
             LinkageCollector::SiteContext{
                 .start_node = start_node,
                 .end_node = end_node,
                 .nested = nested,
                 .parent_record_key = parent_record_key,
                 .parent_crossing = parent_crossing,
                 .level = level,
                 .emitted = emitted,
                 .unpositioned = unpositioned,
                 .chain_key = chain_key,
             });
}

static bool respecify_dense(LinkageCollector& c, size_t record_key,
                            const string& contig, size_t position, size_t num_alleles,
                            const vector<double>& dense_gls, const vector<int>& panel,
                            size_t called_i, size_t called_j, size_t ploidy,
                            bool nested, const CrossingSet& parent_crossing,
                            bool emitted = true,
                            int64_t start_node = 0, int64_t end_node = 0,
                            size_t parent_record_key = 0) {
    map<vector<int>, double> gls;
    if (ploidy == 1) {
        for (size_t a = 0; a < num_alleles && a < dense_gls.size(); ++a) {
            gls[vector<int>{(int)a}] = dense_gls[a];
        }
    } else {
        for (size_t j = 0; j < num_alleles; ++j) {
            for (size_t i = 0; i <= j; ++i) {
                size_t g = LinkageModel::genotype_index(i, j);
                if (g < dense_gls.size()) {
                    gls[vector<int>{(int)i, (int)j}] = dense_gls[g];
                }
            }
        }
    }
    vector<int> ident(num_alleles);
    for (size_t i = 0; i < num_alleles; ++i) {
        ident[i] = (int)i;
    }
    // What the linkage pass does: retract the entry the direct pass added, then record the site
    // again at the chosen ploidy.
    if (c.has_entry(record_key)) {
        c.retract(record_key);
    }
    c.record(SiteLocus{contig, position}, gls, panel,
             LinkageCollector::DirectCall{
                 .called_i = (int)called_i, .called_j = (int)called_j, .ploidy = ploidy},
             ident, record_key,
             LinkageCollector::SiteContext{
                 .start_node = start_node,
                 .end_node = end_node,
                 .nested = nested,
                 .parent_record_key = parent_record_key,
                 .parent_crossing = parent_crossing,
                 .emitted = emitted,
             });
    return c.has_entry(record_key);
}

TEST_CASE("Zero weight leaves the per-site genotype untouched", "[linkage_model]") {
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

TEST_CASE("Linkage decides a site whose reads cannot", "[linkage_model]") {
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

TEST_CASE("Linkage does not override decisive reads", "[linkage_model]") {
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

TEST_CASE("An allele no panel haplotype carries stays callable", "[linkage_model]") {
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

TEST_CASE("A haplotype absent from a site carries no allele there", "[linkage_model]") {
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
          "[linkage_model]") {
    // A switch probability of 1 means the panel certainly changed identity between the sites, so
    // the transition must carry nothing across -- the same posterior as a fresh chain. Reached
    // here by making the sites effectively infinitely far apart, which is the only way to
    // saturate rho now that the separate block-switch term is gone.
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

TEST_CASE("Posteriors are a distribution over genotypes", "[linkage_model]") {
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

TEST_CASE("A windowed pass matches exact inference on a short chain", "[linkage_model]") {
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

TEST_CASE("The frequency prior is separable from linkage", "[linkage_model]") {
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


/// A biallelic diploid site in compact form, with candidate traversals 3 and 5.
static CompactSite biallelic_compact(float ln_het) {
    CompactSite cs;
    cs.space = {3, 5};
    cs.gls = {0.0f, ln_het, -10.0f};
    cs.ci = 0;
    cs.cj = 1;
    cs.site_ploidy = 2;
    cs.ok = true;
    return cs;
}

TEST_CASE("Sites with many alleles keep every allele, and only overflowing fields stop the run",
          "[linkage_model][limits]") {
    SECTION("a site with more than 127 alleles is filed with every allele") {
        const size_t alleles = 300;
        EntryTable table(alleles);
        EntryTable::Entry e;
        e.record_key = 7;
        e.contig = table.contig_id("chr1");
        CompactSite cs;
        vector<int> panel(alleles);
        vector<int> to_allele(alleles);
        for (size_t a = 0; a < alleles; ++a) {
            cs.space.push_back((int)a);
            panel[a] = (int)a;
            to_allele[a] = (int)a;
        }
        cs.gls.assign(alleles * (alleles + 1) / 2, -1.0f);
        cs.ci = 0;
        cs.cj = (int)alleles - 1;
        cs.site_ploidy = 2;
        cs.ok = true;
        table.add(e, cs, panel, to_allele);
        REQUIRE(table[0].num_alleles == alleles);
        REQUIRE(table.haplotype_allele(table[0], 200) == 200);
        REQUIRE(table.vcf_allele_at(table[0], 299) == 299);
        // Rendering the record again rewrites its VCF alleles in place.
        to_allele[299] = 250;
        table.set_vcf_alleles(table[0], to_allele);
        REQUIRE(table.vcf_allele_at(table[0], 299) == 250);
    }
    SECTION("an entry keeps a crossing set of any width") {
        EntryTable table(1);
        EntryTable::Entry e;
        e.record_key = 7;
        CrossingSet wide;
        wide.insert(3);
        wide.insert(130);
        table.add(e, biallelic_compact(-1.0f), {3}, {}, wide);
        table.add(e, biallelic_compact(-1.0f), {3}, {});
        REQUIRE(table.crossing_of(table[0]) == wide);
        REQUIRE(table.crossing_of(table[1]).empty());
    }
    SECTION("an offset past 32 bits, a traversal past 65,535 or an allele past 32,767 stops the run") {
        // Any of them would name another site's slices, another traversal or another allele.
        REQUIRE(narrow_field_error("chr1:100", numeric_limits<uint32_t>::max(), 65535, 32767)
                    .empty());
        REQUIRE(narrow_field_error("chr1:100", (size_t)numeric_limits<uint32_t>::max() + 1, -1)
                == "the linkage model's arena offset 4294967296 at site chr1:100 passes its "
                   "32-bit limit of 4294967295");
        REQUIRE(narrow_field_error("chr1:100", 0, 70000)
                == "traversal 70000 at site chr1:100 passes the linkage model's 16-bit limit of "
                   "65535");
        REQUIRE(narrow_field_error("chr1:100", 0, -1, 40000)
                == "allele 40000 at site chr1:100 passes the linkage model's 16-bit limit of "
                   "32767");
    }
}

TEST_CASE("A site with more than 127 alleles links, and places a child its 130th walk crosses",
          "[linkage_model]") {
    LinkageModel::Params p;
    p.freq_prior = 0.0;
    p.weight = 1.0;
    p.scale = 100000.0;
    p.rho_min = 1e-4;

    const size_t PARENT = 9, CHILD = 91;
    const size_t alleles = 130;
    const int last = (int)alleles - 1;
    // One panel haplotype per allele, and a parent decisively 0/129.
    vector<int> panel(alleles);
    for (size_t h = 0; h < alleles; ++h) {
        panel[h] = (int)h;
    }
    vector<double> gls(alleles * (alleles + 1) / 2, -30.0);
    gls[LinkageModel::genotype_index(0, (size_t)last)] = 0.0;
    CrossingSet crossing;
    crossing.insert((size_t)last);

    LinkageCollector collector(p, alleles);
    record_dense(collector, "chr1", 1000, alleles, gls, panel, 0, (size_t)last, PARENT,
                 /*share*/ 1.0, /*ploidy*/ 2, /*start*/ 10, /*end*/ 20);
    vector<int> child_panel(alleles, 0);
    record_dense(collector, "chr1", 1010, 2, {0.0, -30.0}, child_panel, 0, 0, CHILD,
                 /*share*/ 1.0, /*ploidy*/ 1, /*start*/ 11, /*end*/ 12,
                 /*nested*/ true, PARENT, crossing, /*level*/ 1);
    REQUIRE(collector.has_entry(PARENT));

    vector<LinkageCollector::PhaseCall> phased;
    for (size_t level = 0; level <= 1; ++level) {
        collector.resolve_level(level, level == 1, &phased);
    }
    const LinkageCollector::PhaseCall* child = nullptr;
    const LinkageCollector::PhaseCall* parent = nullptr;
    for (const auto& pc : phased) {
        if (pc.record_key == CHILD) {
            child = &pc;
        } else if (pc.record_key == PARENT) {
            parent = &pc;
        }
    }
    REQUIRE(parent != nullptr);
    REQUIRE(child != nullptr);
    REQUIRE(((parent->trav_first == 0 && parent->trav_second == last)
             || (parent->trav_first == last && parent->trav_second == 0)));
    // The child sits on the strand of the parent's walk 129.
    REQUIRE(child->nested_strand == (parent->trav_first == last ? 0 : 1));
    // Haplotype h carries allele h, so the strand with walk 129 copies haplotype 129.
    if (child->nested_strand == 0) {
        REQUIRE(parent->hap_first == (size_t)last);
    } else {
        REQUIRE(parent->hap_second == (size_t)last);
    }
}

TEST_CASE("An entry table finds each key's live entry and keeps every slice in place",
          "[linkage_model]") {
    EntryTable table(2);
    EntryTable::Entry e;
    e.record_key = 7;
    e.contig = table.contig_id("chr1");
    e.level = 1;
    // Haplotype 0 carries traversal 5, and haplotype 1 does not visit the site.
    table.add(e, biallelic_compact(-1.0f), {5, -1}, {0, 0, 0, 0, 0, 1});
    table.add(e, biallelic_compact(-2.0f), {3, 3}, {});

    REQUIRE(table.contig_id("chr1") == 0);
    REQUIRE(table.contig_id("chr2") == 1);
    REQUIRE(table.contig_name(1) == "chr2");
    REQUIRE(table.size() == 2);
    REQUIRE(table.at_level(1) == vector<uint32_t>{0, 1});
    REQUIRE(table.at_level(5).empty());
    // The second entry for key 7 is counted but not live.
    REQUIRE(table.num_duplicate_live_keys() == 1);
    REQUIRE(table.live_index(7) == 0);
    REQUIRE(table.live_index(8) == EntryTable::NO_ENTRY);

    const EntryTable::Entry& first = table[0];
    REQUIRE(table.traversal_at(first, 1) == 5);
    REQUIRE(table.traversal_at(first, 2) == -1);
    REQUIRE(table.vcf_allele_at(first, 1) == 1);
    REQUIRE(table.likelihood_at(first, 1) == -1.0f);
    REQUIRE(table.haplotype_allele(first, 0) == 1);
    REQUIRE(table.haplotype_allele(first, 1) == -1);
    REQUIRE(table.vcf_allele_at(table[1], 1) == -1);

    // An unchanged space is overwritten in place.
    REQUIRE(table.replace_site_data(table[0], biallelic_compact(-3.0f), {5, -1}));
    REQUIRE(table[0].gl_offset == 0);
    REQUIRE(table.likelihood_at(table[0], 1) == -3.0f);

    // A wider space gets new slices, and leaves the second entry's alone.
    CompactSite wider = biallelic_compact(-4.0f);
    wider.space = {3, 5, 6};
    wider.gls = {0.0f, -4.0f, -9.0f, -9.0f, -9.0f, -9.0f};
    REQUIRE(table.replace_site_data(table[0], wider, {6, -1}));
    REQUIRE(table[0].num_alleles == 3);
    REQUIRE(table.traversal_at(table[0], 2) == 6);
    REQUIRE(table.haplotype_allele(table[0], 0) == 2);
    REQUIRE(table.likelihood_at(table[1], 1) == -2.0f);
    table.set_vcf_alleles(table[0], {0, 0, 0, 0, 0, 1, 2});
    REQUIRE(table.vcf_allele_at(table[0], 2) == 2);

    // Retracting the live entry makes the next one live, and then leaves none.
    REQUIRE(table.retract(7));
    REQUIRE(table.live_index(7) == 1);
    REQUIRE(table.retract(7));
    REQUIRE(table.live_index(7) == EntryTable::NO_ENTRY);
    REQUIRE(!table.retract(7));
}

TEST_CASE("The collector keeps sites compactly and re-decides only what changed",
          "[linkage_model]") {
    // The compact form is the reason the two-phase design fits: keeping a CallInfo per site --
    // with its vector<SnarlTraversal> and map -- would run to hundreds of megabytes over a
    // chromosome arm. This asserts the budget rather than trusting the estimate.
    LinkageModel::Params p;
    p.freq_prior = 0.0;
    p.weight = 1.0;
    p.scale = 100000.0;
    p.rho_min = 1e-4;
    LinkageCollector collector(p, 4);

    // Site 1 decisive for 1/1; site 2 flat, with the panel linking allele 1 to allele 1.
    record_dense(collector, "chr1", 1000, 2, {-30.0, -30.0, 0.0}, {1, 1, 0, 0}, 1, 1, /*key*/ 11, /*share*/ 1.0);
    record_dense(collector, "chr1", 1100, 2, {0.0, -30.0, 0.0}, {1, 1, 0, 0}, 0, 0, /*key*/ 22, /*share*/ 1.0);

    REQUIRE(collector.num_sites() == 2);
    // Two entries, six floats, eight int8s, all in shared arrays, plus the record-key index at two
    // hash nodes a site, which `bytes()` counts. A bound rather than the exact figure, so that adding
    // a field does not fail the test; a layout with vectors per site would add 72 bytes a site and
    // exceed it.
    REQUIRE(collector.bytes() < 2 * (128 + 48) + 128);

    const size_t moved = collector.resolve();
    // Site 1 was already called 1/1 and must not be counted; site 2 was called 0/0 and the model
    // should move it to 1/1. Asserted on the chosen genotype, from which the record is built.
    REQUIRE(moved == 1);
    int a = -1, b = -1;
    size_t chosen_ploidy = 0;
    REQUIRE(collector.chosen_traversals(22, &a, &b, &chosen_ploidy));
    REQUIRE(chosen_ploidy == 2);
    REQUIRE(a == 1);
    REQUIRE(b == 1);
    // And the site that was already right stayed where it was.
    REQUIRE(collector.chosen_traversals(11, &a, &b, &chosen_ploidy));
    REQUIRE(a == 1);
    REQUIRE(b == 1);
}

TEST_CASE("moved_quality describes the latest resolution alone", "[linkage_model]") {
    // When the caller re-genotypes from the read phase, the linkage pass resolves again each
    // round. A record the model moved in an earlier round and not in the latest one must not keep
    // the earlier posterior, or its line is rewritten from a genotype it no longer has.
    LinkageModel::Params p;
    p.freq_prior = 0.0;
    p.weight = 1.0;
    p.scale = 100000.0;
    p.rho_min = 1e-4;
    LinkageCollector collector(p, 4);
    // As in the test above: site 22 is flat and linked to the decisive site 11, so it moves.
    record_dense(collector, "chr1", 1000, 2, {-30.0, -30.0, 0.0}, {1, 1, 0, 0}, 1, 1, 11, 1.0);
    map<vector<int>, double> flat{{{0, 0}, 0.0}, {{0, 1}, -30.0}, {{1, 1}, 0.0}};
    collector.record(SiteLocus{"chr1", 1100}, flat, {1, 1, 0, 0},
                     LinkageCollector::DirectCall{
                         .called_i = 0,
                         .called_j = 0,
                         .ploidy = 2,
                         .quality = LinkageCollector::DirectQuality{
                             .explained_share = 0.75, .gq_factor = 0.5, .achievable_gap = 12.0},
                     },
                     {0, 1}, 22, LinkageCollector::SiteContext{});
    REQUIRE(collector.resolve() == 1);
    REQUIRE(collector.moved_quality().count(11) == 0);
    REQUIRE(collector.moved_quality().count(22) == 1);
    // The direct call's quality inputs travel with the posterior.
    const LinkageCollector::MovedQuality& q = collector.moved_quality().at(22);
    REQUIRE(q.direct.explained_share == Approx(0.75));
    REQUIRE(q.direct.gq_factor == Approx(0.5));
    REQUIRE(q.direct.achievable_gap == Approx(12.0));
    REQUIRE(q.posterior > 0.5);

    SECTION("a later resolution that leaves the site alone removes it") {
        // Decisive reads for 0/0, as a re-genotyping correction might leave them.
        map<vector<int>, double> decisive{{{0, 0}, 0.0}, {{0, 1}, -60.0}, {{1, 1}, -120.0}};
        REQUIRE(collector.rescore(22, decisive, {1, 1, 0, 0}, 0, 0));
        REQUIRE(collector.resolve() == 0);
        REQUIRE(collector.moved_quality().count(22) == 0);
    }
    SECTION("retracting the site removes it") {
        REQUIRE(collector.retract(22));
        REQUIRE(collector.moved_quality().count(22) == 0);
    }
}

TEST_CASE("The collector reports nothing at zero weight", "[linkage_model]") {
    // The shipped default. If this ever reports a change, the caller's output has moved without
    // anyone asking for it.
    LinkageModel::Params p;
    p.freq_prior = 0.0;
    p.weight = 0.0;
    LinkageCollector collector(p, 4);
    record_dense(collector, "chr1", 1000, 2, {-30.0, -30.0, 0.0}, {1, 1, 0, 0}, 1, 1, 11, /*share*/ 1.0);
    record_dense(collector, "chr1", 1100, 2, {0.0, -30.0, 0.0}, {1, 1, 0, 0}, 0, 0, 22, /*share*/ 1.0);
    REQUIRE(collector.resolve() == 0);
}

TEST_CASE("The collector does not link across contigs", "[linkage_model]") {
    // Two sites at the same coordinates on different contigs are not neighbours. Linking them
    // would be an easy mistake to make and an invisible one, since the gap would look tiny.
    LinkageModel::Params p;
    p.freq_prior = 0.0;
    p.weight = 1.0;
    p.scale = 100000.0;
    p.rho_min = 1e-4;

    LinkageCollector same(p, 4);
    record_dense(same, "chr1", 1000, 2, {-30.0, -30.0, 0.0}, {1, 1, 0, 0}, 1, 1, 11, /*share*/ 1.0);
    record_dense(same, "chr1", 1100, 2, {0.0, -30.0, 0.0}, {1, 1, 0, 0}, 0, 0, 22, /*share*/ 1.0);

    LinkageCollector split(p, 4);
    record_dense(split, "chr1", 1000, 2, {-30.0, -30.0, 0.0}, {1, 1, 0, 0}, 1, 1, 11, /*share*/ 1.0);
    record_dense(split, "chr2", 1100, 2, {0.0, -30.0, 0.0}, {1, 1, 0, 0}, 0, 0, 22, /*share*/ 1.0);

    REQUIRE(same.resolve() == 1);
    REQUIRE(split.resolve() == 0);
}

TEST_CASE("The collector sorts by reference position, not arrival order",
          "[linkage_model]") {
    // Sites arrive in node-ID order, which is close to reference order but not guaranteed to be
    // it. Transition probabilities come from the gaps, so arrival order would silently feed the
    // model wrong distances -- and with a short scale, a wrong gap changes the answer.
    LinkageModel::Params p;
    p.freq_prior = 0.0;
    p.weight = 1.0;
    p.scale = 500.0;            // short, so the gap matters
    p.rho_min = 1e-4;

    LinkageCollector ordered(p, 4);
    record_dense(ordered, "chr1", 1000, 2, {-30.0, -30.0, 0.0}, {1, 1, 0, 0}, 1, 1, 11, /*share*/ 1.0);
    record_dense(ordered, "chr1", 1100, 2, {0.0, -30.0, 0.0}, {1, 1, 0, 0}, 0, 0, 22, /*share*/ 1.0);

    LinkageCollector shuffled(p, 4);
    record_dense(shuffled, "chr1", 1100, 2, {0.0, -30.0, 0.0}, {1, 1, 0, 0}, 0, 0, 22, /*share*/ 1.0);
    record_dense(shuffled, "chr1", 1000, 2, {-30.0, -30.0, 0.0}, {1, 1, 0, 0}, 1, 1, 11, /*share*/ 1.0);

    // Independence of order, asserted on the chosen genotypes, which is what the caller reads.
    REQUIRE(ordered.resolve() == shuffled.resolve());
    for (size_t key : {(size_t)11, (size_t)22}) {
        int ai = -1, aj = -1, bi = -1, bj = -1;
        size_t ap = 0, bp = 0;
        REQUIRE(ordered.chosen_traversals(key, &ai, &aj, &ap));
        REQUIRE(shuffled.chosen_traversals(key, &bi, &bj, &bp));
        REQUIRE(ai == bi);
        REQUIRE(aj == bj);
        REQUIRE(ap == bp);
    }
}

TEST_CASE("respecify moves a site to the ploidy its chosen parent implies", "[linkage_model]") {
    // Descent records a child at the ploidy its parent's genotype from the direct pass implied; the
    // linkage pass then finds what the chosen genotype implies and moves the entry before the child's
    // level resolves, so that the child's ploidy agrees with its parent.
    LinkageModel::Params p;
    p.freq_prior = 0.0;
    p.weight = 1.0;
    p.scale = 100000.0;
    p.rho_min = 1e-4;

    const size_t PARENT = 9, CHILD = 91;
    LinkageCollector collector(p, 2);
    record_dense(collector, "chr1", 1000, 2, {-30.0, -30.0, 0.0}, {1, 1}, 1, 1, PARENT,
                     1.0, 2, 10, 20);
    // Recorded haploid, as descent would: one allele, one likelihood per allele.
    record_dense(collector, "chr1", 1010, 2, {0.0, -30.0}, {0, 0}, 0, 0, CHILD,
                     1.0, 1, 11, 12, true, PARENT, /*crossing*/ mask_set((uint64_t)1 << 1));

    // The chosen parent crosses the child on both strands, so the child is diploid, and its
    // likelihoods are the triangular vector.
    REQUIRE(respecify_dense(collector, CHILD, "chr1", 1010, 2, {-30.0, -30.0, 0.0}, {1, 1}, 1, 1, 2,
                                /*nested*/ false, CrossingSet(), 0));
    // An unknown key is recorded, not refused: this is how a chain reachable only under a chosen
    // parent enters the collector.
    REQUIRE(respecify_dense(collector, 12345, "chr1", 1010, 2, {0.0, -30.0, -30.0}, {0, 0},
                            0, 0, 1, true, CrossingSet(), 0));
    REQUIRE(collector.has_entry(12345));

    vector<LinkageCollector::PhaseCall> phased;
    collector.resolve(&phased);

    // Nothing to flag: the ploidy the record carries is the one its parent implies.
        const LinkageCollector::PhaseCall* child = nullptr;
    for (const auto& pc : phased) {
        if (pc.record_key == CHILD) {
            child = &pc;
        }
    }
    REQUIRE(child != nullptr);
    REQUIRE(child->ploidy == 2);
    // Asserted on the traversal, not the compact allele index. The collector's space is the called
    // pair plus the panel-carried traversals, so a site whose panel names one traversal has a
    // one-element space and compact 0 *is* traversal 1. The genome fact -- which traversal each
    // strand is on -- is what this test is about, and it is what trav_* carries.
    REQUIRE(child->trav_first == 1);
    REQUIRE(child->trav_second == 1);
}

TEST_CASE("retract drops a site the chosen parent does not carry", "[linkage_model]") {
    // The other half. Where the chosen genotype crosses the chain on neither haplotype the sample
    // has no copy of it, so there is no site: the entry leaves the chains, the phasing and every
    // count. Marked rather than erased, because the arenas are flat and every other entry holds
    // offsets into them -- so the neighbours must survive it untouched.
    LinkageModel::Params p;
    p.freq_prior = 0.0;
    p.weight = 1.0;
    p.scale = 100000.0;
    p.rho_min = 1e-4;

    const size_t PARENT = 9, CHILD = 91, SIBLING = 92;
    LinkageCollector collector(p, 2);
    record_dense(collector, "chr1", 1000, 2, {-30.0, -30.0, 0.0}, {1, 1}, 1, 1, PARENT,
                     1.0, 2, 10, 20);
    record_dense(collector, "chr1", 1010, 2, {0.0, -30.0}, {0, 0}, 0, 0, CHILD,
                     1.0, 1, 11, 12, true, PARENT, /*crossing*/ mask_set((uint64_t)1 << 0));
    // A neighbour recorded *after* the retracted one, so its arena offsets sit beyond the hole.
    record_dense(collector, "chr1", 1020, 2, {-30.0, -30.0, 0.0}, {1, 1}, 1, 1, SIBLING,
                     1.0, 2, 13, 14);

    size_t before = collector.num_sites_at(0);
    REQUIRE(collector.retract(CHILD));
    REQUIRE_FALSE(collector.retract(CHILD));        // already gone
    REQUIRE_FALSE(collector.retract(999));          // never existed

    vector<LinkageCollector::PhaseCall> phased;
    collector.resolve(&phased);

    for (const auto& pc : phased) {
        REQUIRE(pc.record_key != CHILD);
    }
    // The neighbour past the hole is still read correctly, which is the thing marking rather than
    // erasing is for.
    const LinkageCollector::PhaseCall* sibling = nullptr;
    for (const auto& pc : phased) {
        if (pc.record_key == SIBLING) {
            sibling = &pc;
        }
    }
    REQUIRE(sibling != nullptr);
    REQUIRE(sibling->position == 1020);
    REQUIRE(sibling->trav_first == 1);
    REQUIRE(collector.num_sites_at(0) < before);
}

TEST_CASE("A nested site takes its strand from the parent traversal that carries it",
          "[linkage_model]") {
    // The single derivation, and the reason it replaced three. A nested chain is carried by exactly
    // one of its parent's chosen traversals; that it has one copy and that it sits on that
    // traversal's strand are the same statement, so nothing can disagree about them.
    //
    // What this pins is the identity match. The collector sorts the called pair and the Viterbi then
    // orients it against the panel, so the *index* a traversal sat at during descent means nothing
    // by the time the child is placed -- which is why the traversal itself is recorded. Both strands
    // are exercised, because getting this backwards puts every child on the wrong haplotype and
    // still produces perfectly well-formed output.
    LinkageModel::Params p;
    p.freq_prior = 0.0;
    p.weight = 1.0;
    p.scale = 100000.0;
    p.rho_min = 1e-4;

    const size_t PARENT = 9, CHILD = 91;

    // Which parent traversal the child hangs off -- stated as the CROSSING MASK, which is what
    // the placement derives from -- and whether that traversal is in the chosen pair.
    struct Case { int carrying_trav; bool placed; };
    const Case cases[] = {{0, true}, {1, true}, {7, false}};
    for (const Case& c : cases) {
        LinkageCollector collector(p, 2);
        // A het parent, decisively 0/1, with one panel haplotype on each allele so the Viterbi has
        // a strand to put each on.
        record_dense(collector, "chr1", 1000, 2, {-30.0, 0.0, -30.0}, {1, 0}, 0, 1, PARENT,
                         /*share*/ 1.0, /*ploidy*/ 2, /*start*/ 10, /*end*/ 20);
        record_dense(collector, "chr1", 1010, 2, {0.0, -30.0}, {0, 0}, 0, 0, CHILD,
                         /*share*/ 1.0, /*ploidy*/ 1, /*start*/ 11, /*end*/ 12,
                         /*nested*/ true, PARENT,
                         /*crossing*/ mask_set((uint64_t)1 << c.carrying_trav), /*level*/ 1);

        vector<LinkageCollector::PhaseCall> phased;
        for (size_t gen = 0; gen <= 1; ++gen) {
            collector.resolve_level(gen, gen == 1, &phased);
        }

        const LinkageCollector::PhaseCall* child = nullptr;
        const LinkageCollector::PhaseCall* parent = nullptr;
        for (const auto& pc : phased) {
            if (pc.record_key == CHILD) {
                child = &pc;
            } else if (pc.record_key == PARENT) {
                parent = &pc;
            }
        }
        REQUIRE(child != nullptr);
        REQUIRE(parent != nullptr);
        // In the parent's block either way: the record is at that locus whether or not a strand
        // could be named for it, and starting a block of its own would fragment the phasing.
        REQUIRE(child->phase_set == parent->phase_set);

        if (!c.placed) {
            // The parent's chosen pair does not contain this traversal, so there is no
            // haplotype to name. Claiming one would put a variant in the emitted genome that the
            // parent record does not carry.
            REQUIRE(child->nested_strand == -1);
            REQUIRE(child->hap_first == LinkageModel::NO_HAPLOTYPE);
            REQUIRE(child->hap_second == LinkageModel::NO_HAPLOTYPE);
            continue;
        }
        // Placed on the strand the carrying traversal was phased onto -- found by asking the
        // parent's own phased pair, not by trusting an index recorded earlier.
        REQUIRE(child->nested_strand >= 0);
        const int want = parent->trav_first == c.carrying_trav ? 0 : 1;
        REQUIRE(child->nested_strand == want);
        if (want == 0) {
            REQUIRE(child->hap_first == parent->hap_first);
            REQUIRE(child->hap_second == LinkageModel::NO_HAPLOTYPE);
        } else {
            REQUIRE(child->hap_second == parent->hap_second);
            REQUIRE(child->hap_first == LinkageModel::NO_HAPLOTYPE);
        }
    }
}

TEST_CASE("The phasing comes back in reference order even with nested sites in it",
          "[linkage_model]") {
    // The mosaic writer reads the phasing as one ordered pass per contig and ends a segment only
    // where the haplotype changes, so the order matters. Nested sites are appended after every
    // chain, since placing one needs its parent's phase, so `phasing_out` must be sorted afterwards,
    // or a nested site early on a contig would share a segment with one far along it.
    LinkageModel::Params p;
    p.freq_prior = 0.0;
    p.weight = 1.0;
    p.scale = 100000.0;
    p.rho_min = 1e-4;

    LinkageCollector collector(p, 2);
    // Two ordinary sites far apart, and a nested child of the first that belongs between them.
    record_dense(collector, "chr1", 1000, 2, {-30.0, 0.0, -30.0}, {1, 0}, 0, 1, /*key*/ 1,
                     /*share*/ 1.0, /*ploidy*/ 2, /*start*/ 10, /*end*/ 20);
    record_dense(collector, "chr1", 900000, 2, {-30.0, 0.0, -30.0}, {1, 0}, 0, 1, /*key*/ 2,
                     /*share*/ 1.0, /*ploidy*/ 2, /*start*/ 90, /*end*/ 100);
    record_dense(collector, "chr1", 1010, 2, {0.0, -30.0}, {0, 0}, 0, 0, /*key*/ 3,
                     /*share*/ 1.0, /*ploidy*/ 1, /*start*/ 11, /*end*/ 12,
                     /*nested*/ true, /*parent*/ 1, /*crossing*/ mask_set(1), /*level*/ 1);

    vector<LinkageCollector::PhaseCall> phased;
    for (size_t gen = 0; gen <= 1; ++gen) {
        collector.resolve_level(gen, gen == 1, &phased);
    }

    REQUIRE(phased.size() == 3);
    for (size_t i = 1; i < phased.size(); ++i) {
        REQUIRE(phased[i - 1].contig <= phased[i].contig);
        if (phased[i - 1].contig == phased[i].contig) {
            REQUIRE(phased[i - 1].position < phased[i].position);
        }
    }
    // Specifically: the nested site sits between its parent and the far site, not after both.
    REQUIRE(phased[1].record_key == 3);
}

TEST_CASE("Genotype indices round-trip through the collector's decode", "[linkage_model]") {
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

TEST_CASE("Phasing recovers a planted mosaic", "[linkage_model]") {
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
        int a = ph[t].first == LinkageModel::NO_HAPLOTYPE ? -1 : h[ph[t].first];
        int b = ph[t].second == LinkageModel::NO_HAPLOTYPE ? -1 : h[ph[t].second];
        REQUIRE(((a == 0 && b == 1) || (a == 1 && b == 0) || a < 0 || b < 0));
    }
    // One switch per strand, not one per site: the mosaic is piecewise, which is the whole basis
    // for run-length encoding the output.
    REQUIRE(count_switches(ph) <= 2);
}

TEST_CASE("Constrained phasing spells the required genotype everywhere", "[linkage_model]") {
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
        REQUIRE(ph[t].first != LinkageModel::NO_HAPLOTYPE);
        REQUIRE(ph[t].second != LinkageModel::NO_HAPLOTYPE);
        size_t got = LinkageModel::genotype_index((size_t)h[ph[t].first],
                                                  (size_t)h[ph[t].second]);
        REQUIRE(got == want[t]);
    }
    // And it should find the pair that needs no switching, not merely *a* consistent pair.
    REQUIRE(count_switches(ph) == 0);
}

TEST_CASE("A constraint no panel pair can follow is explained by mutations", "[linkage_model]") {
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
        REQUIRE(ph[t].first != LinkageModel::NO_HAPLOTYPE);
        REQUIRE(ph[t].second != LinkageModel::NO_HAPLOTYPE);
        const vector<int>& h = sites[t].haplotype_allele;
        any_mutation |= LinkageModel::genotype_index((size_t)h[ph[t].first],
                                                     (size_t)h[ph[t].second]) != want[t];
    }
    REQUIRE(any_mutation);
}

TEST_CASE("Phasing stays feasible where the panel cannot spell the call", "[linkage_model]") {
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
    REQUIRE(ph[0].first != LinkageModel::NO_HAPLOTYPE);
    REQUIRE(ph[0].second != LinkageModel::NO_HAPLOTYPE);
}

TEST_CASE("The pruned pair model matches the full model where it keeps the true pair",
          "[linkage_model]") {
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

TEST_CASE("The full pair model matches a brute-force pair HMM", "[linkage_model]") {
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
          "[linkage_model]") {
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
          "[linkage_model]") {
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

TEST_CASE("The pruned pair model keeps a carrier of every plausible allele", "[linkage_model]") {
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

TEST_CASE("Window seams do not manufacture switches", "[linkage_model]") {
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
    s.ploidy = 1;
    s.genotype_ln_likelihood = {ln_0, ln_1};
    s.haplotype_allele = haps;
    return s;
}

TEST_CASE("A haploid chain gets a mosaic", "[linkage_model]") {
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
        REQUIRE(path[t].second == LinkageModel::NO_HAPLOTYPE);
        if (path[t].first == LinkageModel::NO_HAPLOTYPE) {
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

TEST_CASE("Haploid posteriors are a distribution over alleles", "[linkage_model]") {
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
          "[linkage_model]") {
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

TEST_CASE("Constrained haploid phasing spells the called allele", "[linkage_model]") {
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
        REQUIRE(path[t].first != LinkageModel::NO_HAPLOTYPE);
        REQUIRE(sites[t].haplotype_allele[path[t].first] == 1);
    }
}

TEST_CASE("Haploid window seams do not manufacture switches", "[linkage_model]") {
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

TEST_CASE("Haploid phasing traces haplotypes past index 65535", "[linkage_model]") {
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
          "[linkage_model]") {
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

TEST_CASE("Phasing is deterministic", "[linkage_model]") {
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


TEST_CASE("A site below depth 1 inherits its parent's strand, not strand 0",
          "[linkage_model]") {
    // A nested parent at ploidy 1 is on one strand, so everything inside it is on that strand. A
    // match against its traversals cannot tell which, since such a parent has trav_first ==
    // trav_second and ploidy 1, so the match would always answer strand 0.
    LinkageModel::Params p;
    p.freq_prior = 0.0;
    p.weight = 1.0;
    p.scale = 100000.0;
    p.rho_min = 1e-4;

    const size_t TOP = 7, MID = 71, DEEP = 711;

    // Try both parent orientations, since which traversal the Viterbi puts on which haplotype is
    // its choice and the grandchild must follow whichever it made.
    for (int which : {0, 1}) {
        LinkageCollector collector(p, 2);
        // A het top-level parent with one panel haplotype on each allele.
        record_dense(collector, "chr1", 1000, 2, {-30.0, 0.0, -30.0}, {1, 0}, 0, 1, TOP,
                     /*share*/ 1.0, /*ploidy*/ 2, /*start*/ 10, /*end*/ 40);
        // A nested haploid child hanging off one of the parent's traversals.
        record_dense(collector, "chr1", 1010, 2, {0.0, -30.0}, {0, 0}, 0, 0, MID,
                     /*share*/ 1.0, /*ploidy*/ 1, /*start*/ 11, /*end*/ 30,
                     /*nested*/ true, TOP,
                     /*crossing*/ mask_set((uint64_t)1 << which), /*level*/ 1);
        // And a grandchild hanging off the child's own single traversal.
        record_dense(collector, "chr1", 1020, 2, {0.0, -30.0}, {0, 0}, 0, 0, DEEP,
                     /*share*/ 1.0, /*ploidy*/ 1, /*start*/ 12, /*end*/ 20,
                     /*nested*/ true, MID,
                     /*crossing*/ mask_set((uint64_t)1 << 0), /*level*/ 2);

        // Each level in turn, accumulating -- a nested site is only produced by the pass for
        // its own level, and a deeper site needs its parent already phased.
        vector<LinkageCollector::PhaseCall> phased;
        for (size_t gen = 0; gen <= 2; ++gen) {
            collector.resolve_level(gen, gen == 2, &phased);
        }

        const LinkageCollector::PhaseCall* mid = nullptr;
        const LinkageCollector::PhaseCall* deep = nullptr;
        for (const auto& pc : phased) {
            if (pc.record_key == MID) {
                mid = &pc;
            } else if (pc.record_key == DEEP) {
                deep = &pc;
            }
        }
        REQUIRE(mid != nullptr);
        REQUIRE(deep != nullptr);
        REQUIRE(mid->nested_strand >= 0);
        // The property: the grandchild is on the same haplotype as the site that contains it. Before
        // this it was always strand 0, so it agreed only when the middle site happened to be there.
        REQUIRE(deep->nested_strand == mid->nested_strand);
        // And it names a haplotype rather than inheriting the parent's empty slot.
        const size_t named = deep->nested_strand == 0 ? deep->hap_first : deep->hap_second;
        REQUIRE(named != LinkageModel::NO_HAPLOTYPE);
        // The same haplotype as the site that contains it, which both panel haplotypes would
        // explain equally well without the parent's message, on either of the parent's strands.
        const size_t mid_named = mid->nested_strand == 0 ? mid->hap_first : mid->hap_second;
        REQUIRE(named == mid_named);
    }
}

TEST_CASE("A child of a haploid locus gets no strand, so it is not written as a half-call",
          "[linkage_model]") {
    // A strand is a claim that the locus has two haplotypes and this allele sits on one of them.
    // Where the parent has one copy because the whole contig is haploid -- chrX outside the
    // pseudoautosomal regions, or chrY -- that claim is false, and the renderer turns a strand into
    // "a|.", which says the other haplotype carries nothing here. On a haploid contig there is no
    // other haplotype to be empty and the record should be a bare `a`.
    //
    // Here the parent is haploid, so no strand may be handed down.
    LinkageModel::Params p;
    p.freq_prior = 0.0;
    p.weight = 1.0;
    p.scale = 100000.0;
    p.rho_min = 1e-4;

    const size_t TOP = 9, KID = 91;

    LinkageCollector collector(p, 2);
    // A haploid top-level site: one copy because the contig has one, not because a sibling allele
    // deleted anything. It has no parent and therefore no strand of its own.
    record_dense(collector, "chrX", 1000, 2, {0.0, -30.0}, {0, 0}, 0, 0, TOP,
                 /*share*/ 1.0, /*ploidy*/ 1, /*start*/ 10, /*end*/ 40);
    // A nested child hanging off its single traversal.
    record_dense(collector, "chrX", 1010, 2, {0.0, -30.0}, {0, 0}, 0, 0, KID,
                 /*share*/ 1.0, /*ploidy*/ 1, /*start*/ 11, /*end*/ 30,
                 /*nested*/ true, TOP,
                 /*crossing*/ mask_set((uint64_t)1 << 0), /*level*/ 1);

    vector<LinkageCollector::PhaseCall> phased;
    for (size_t gen = 0; gen <= 1; ++gen) {
        collector.resolve_level(gen, gen == 1, &phased);
    }

    const LinkageCollector::PhaseCall* kid = nullptr;
    for (const auto& pc : phased) {
        if (pc.record_key == KID) {
            kid = &pc;
        }
    }
    REQUIRE(kid != nullptr);
    REQUIRE(kid->ploidy == 1);
    // The whole point: no strand, because the locus has no second haplotype for one to mean
    // anything against. `nested_strand >= 0` is what makes the renderer write "a|." instead of "a".
    REQUIRE(kid->nested_strand < 0);
}

TEST_CASE("The per-strand transition reduces to the single-rho form when both strands agree",
          "[linkage_model]") {
    // With one value for both strands, the per-strand form must compute what the single-rho form
    // does. Asserted to 1e-12 rather than bit-identity, since writing the row and column terms with
    // separate coefficients changes the order of floating-point operations.
    const size_t m = 5;
    vector<double> in(m * m);
    // A fixed, uneven state vector. Deterministic rather than random: a failure has to be
    // reproducible, and there is nothing about randomness this test needs.
    for (size_t i = 0; i < m * m; ++i) {
        in[i] = 0.001 + 0.37 * ((double)((i * 7919) % 101) / 101.0);
    }

    // The single-rho form, written out here so that the comparison is not against the code's own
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
        transition_apply(in, m, rho, rho, got);
        REQUIRE(got.size() == want.size());
        for (size_t i = 0; i < want.size(); ++i) {
            REQUIRE(got[i] == Approx(want[i]).margin(1e-12));
        }
    }
}

TEST_CASE("The per-strand transition can move one strand and leave the other",
          "[linkage_model]") {
    // The point of the pair form, and the case the scalar version could not express at all: one
    // strand certain to stay, the other certain to jump. The closed form is exact -- strand a keeps
    // its index, strand b is uniform over m -- so this is checkable without a reference
    // implementation, and it is what a per-haplotype distance will actually ask for.
    const size_t m = 4;
    vector<double> in(m * m, 0.0);
    // All mass on (2, 1).
    in[2 * m + 1] = 1.0;

    vector<double> out;
    transition_apply(in, m, /*rho_a*/ 0.0, /*rho_b*/ 1.0, out);
    for (size_t a = 0; a < m; ++a) {
        for (size_t b = 0; b < m; ++b) {
            // Row 2 spreads uniformly across b; every other row is empty.
            const double want = (a == 2) ? 1.0 / (double)m : 0.0;
            REQUIRE(out[a * m + b] == Approx(want).margin(1e-12));
        }
    }

    // And the mirror image, so neither axis is privileged by accident.
    transition_apply(in, m, /*rho_a*/ 1.0, /*rho_b*/ 0.0, out);
    for (size_t a = 0; a < m; ++a) {
        for (size_t b = 0; b < m; ++b) {
            const double want = (b == 1) ? 1.0 / (double)m : 0.0;
            REQUIRE(out[a * m + b] == Approx(want).margin(1e-12));
        }
    }
}

TEST_CASE("Two strands with different deletion content get different switch probabilities",
          "[linkage_model]") {
    // The transition must support a different distance for each strand. switch_probability is
    // monotone in the gap, and the transition treats its two strands independently.
    LinkageModel::Params p;
    p.freq_prior = 0.0;
    p.weight = 1.0;
    p.scale = 10000.0;
    p.rho_min = 1e-3;
    LinkageModel model(p);

    const size_t ref_gap = 5000;
    // switch_probability is monotone in the gap, so the strand that travelled less must be stickier.
    REQUIRE(model.switch_probability(ref_gap - 4000) < model.switch_probability(ref_gap));

    // And the transition has to use the two differently rather than symmetrising them. All mass on
    // one state, strand a pinned and strand b loosened: row 1 must keep everything while column 1
    // must not.
    const size_t m = 4;
    vector<double> in(m * m, 0.0);
    in[1 * m + 1] = 1.0;
    vector<double> out;
    transition_apply(in, m, /*rho_a*/ 0.0, /*rho_b*/ 0.8, out);
    double row1 = 0.0, col1 = 0.0;
    for (size_t k = 0; k < m; ++k) {
        row1 += out[1 * m + k];
        col1 += out[k * m + 1];
    }
    REQUIRE(row1 == Approx(1.0).margin(1e-12));
    REQUIRE(col1 < 0.9);
}

TEST_CASE("Every level is resolved, not only the first", "[linkage_model]") {
    // Chain construction skips entries above the level being resolved, so resolving level
    // 0 alone drops every nested site from linkage, from phasing and from the mosaic. The caller
    // that runs the deferred-descent linkage pass loops the levels itself, which is why this is
    // latent rather than live -- but the invariant is that a recorded site is always chosen, and it
    // should not depend on which caller got there first.
    LinkageModel::Params p;
    p.freq_prior = 0.0;
    p.weight = 1.0;
    p.scale = 100000.0;
    p.rho_min = 1e-4;

    const size_t TOP = 3, DEEP = 31;

    LinkageCollector collector(p, 2);
    record_dense(collector, "chr1", 1000, 2, {-30.0, 0.0, -30.0}, {1, 0}, 0, 1, TOP,
                 /*share*/ 1.0, /*ploidy*/ 2, /*start*/ 10, /*end*/ 20);
    record_dense(collector, "chr1", 1010, 2, {0.0, -30.0}, {0, 0}, 0, 0, DEEP,
                 /*share*/ 1.0, /*ploidy*/ 1, /*start*/ 11, /*end*/ 12,
                 /*nested*/ true, TOP, /*crossing*/ mask_set((uint64_t)1 << 0),
                 /*level*/ 1);

    // resolve() is level 0 only, by contract. The level-1 site must not appear.
    vector<LinkageCollector::PhaseCall> gen0;
    collector.resolve(&gen0);
    bool deep_in_gen0 = false;
    for (const auto& pc : gen0) {
        deep_in_gen0 = deep_in_gen0 || pc.record_key == DEEP;
    }
    REQUIRE_FALSE(deep_in_gen0);
    REQUIRE(collector.max_level() == 1);

    // Resolving the level it belongs to is what produces it, and that is what any caller
    // reaching the writer must do for every level the collector holds.
    vector<LinkageCollector::PhaseCall> all = gen0;
    collector.resolve_level(1, true, &all);
    bool deep_now = false;
    for (const auto& pc : all) {
        deep_now = deep_now || pc.record_key == DEEP;
    }
    REQUIRE(deep_now);
}

TEST_CASE("A nested site names the haplotype its strand copies, in its strand's slot",
          "[linkage_model]") {
    // The child's own haplotype is decoded with the parent's as an entering message. The message is
    // a prior, not a constraint: decisive reads overrule it, and weak ones follow it.
    //
    // A strand whose reads want an allele its haplotype does not carry keeps the haplotype and
    // carries the allele as a mutation, so the record names that haplotype.
    LinkageModel::Params p;
    p.freq_prior = 0.0;
    p.weight = 1.0;
    p.scale = 100000.0;
    p.rho_min = 1e-4;

    const size_t PARENT = 4, CHILD = 41;

    // How many nats the reads prefer allele 1 by.
    for (double margin : {30.0, 1.0}) {
        LinkageCollector collector(p, 2);
        // A het parent, decisively 0/1, one panel haplotype on each allele so each strand gets one.
        record_dense(collector, "chr1", 1000, 2, {-30.0, 0.0, -30.0}, {1, 0}, 0, 1, PARENT,
                     /*share*/ 1.0, /*ploidy*/ 2, /*start*/ 10, /*end*/ 20);
        // The child hangs off the parent's traversal 0, so it enters on that strand's haplotype --
        // panel haplotype 1, per the parent's {1, 0} above. At the child, BOTH panel haplotypes
        // carry allele 0 while the READS prefer allele 1, so the parent's haplotype and the reads
        // want different answers and one of them has to give.
        record_dense(collector, "chr1", 1010, 2, {-margin, 0.0}, {0, 0}, 1, 1, CHILD,
                     /*share*/ 1.0, /*ploidy*/ 1, /*start*/ 11, /*end*/ 12,
                     /*nested*/ true, PARENT, /*crossing*/ mask_set((uint64_t)1 << 0), /*level*/ 1);

        vector<LinkageCollector::PhaseCall> phased;
        for (size_t gen = 0; gen <= 1; ++gen) {
            collector.resolve_level(gen, gen == 1, &phased);
        }

        const LinkageCollector::PhaseCall* child = nullptr;
        for (const auto& pc : phased) {
            if (pc.record_key == CHILD) {
                child = &pc;
            }
        }
        REQUIRE(child != nullptr);
        // It is still placed, since the strand and the phase set are known, and it still names an
        // allele. Which strand index it gets is not asserted, since the Viterbi path decides which
        // of the parent's traversals is on which strand.
        REQUIRE(child->nested_strand >= 0);
        // The slot the strand names holds the haplotype and the other is empty. The mosaic reads it
        // that way -- `strand_kind` calls the unnamed side of a nested site "empty" rather than
        // "unexplained" precisely because of this -- so a decode that always filled slot 0
        // reported every second-strand chain as carried on the strand it is not on.
        const size_t named = child->nested_strand == 0 ? child->hap_first : child->hap_second;
        const size_t other = child->nested_strand == 0 ? child->hap_second : child->hap_first;
        REQUIRE(other == LinkageModel::NO_HAPLOTYPE);
        REQUIRE(child->allele_first == child->allele_second);    // ploidy 1: one strand, one allele
        if (margin > 10.0) {
            // An e^30 preference outweighs the chance of leaving the parent's haplotype, or of a
            // mutation on it, so the record says allele 1, which no panel haplotype spells here.
            REQUIRE(child->allele_first == 1);
            REQUIRE(named == 1);
        } else {
            // An e^1 preference does not, so the child stays on the parent's haplotype and says
            // the allele it spells.
            REQUIRE(child->allele_first == 0);
            REQUIRE(named == 1);
        }
    }
}

TEST_CASE("An off-reference child is linked to its positioned parent by its offset",
          "[linkage_model]") {
    // An off-reference child's position is its parent's start plus its offset along the parent's
    // allele, so the distance from the parent is known even though the child has no reference
    // position. A diploid child's phase must therefore follow its parent's pinned haplotypes.
    LinkageModel::Params p;
    p.freq_prior = 0.0;
    p.weight = 1.0;
    p.scale = 100000.0;
    p.rho_min = 1e-4;

    const size_t PARENT = 5, CHILD = 51;

    for (bool unpositioned : {false, true}) {
        LinkageCollector collector(p, 2);
        // A het parent, one panel haplotype on each allele.
        record_dense(collector, "chr1", 1000, 2, {-30.0, 0.0, -30.0}, {0, 1}, 0, 1, PARENT,
                     /*share*/ 1.0, /*ploidy*/ 2, /*start*/ 10, /*end*/ 40);
        // A het diploid child 5 bp along the parent, where the panel carries the same alleles.
        record_dense(collector, "chr1", 1005, 2, {-30.0, 0.0, -30.0}, {0, 1}, 0, 1, CHILD,
                     /*share*/ 1.0, /*ploidy*/ 2, /*start*/ 11, /*end*/ 20,
                     /*nested*/ false, PARENT, /*crossing*/ mask_set(3), /*level*/ 1,
                     /*emitted*/ true, /*chain_key*/ 0, unpositioned);

        vector<LinkageCollector::PhaseCall> phased;
        collector.resolve_level(0, false, &phased);
        // Put the parent on (1, 0), against the order a tie between the two mirror-image paths
        // gives, so that the child can follow it only through linkage.
        for (auto& pc : phased) {
            if (pc.record_key == PARENT && pc.hap_first == 0) {
                std::swap(pc.hap_first, pc.hap_second);
                std::swap(pc.allele_first, pc.allele_second);
                std::swap(pc.trav_first, pc.trav_second);
            }
        }
        collector.resolve_level(1, true, &phased);

        const LinkageCollector::PhaseCall* child = nullptr;
        for (const auto& pc : phased) {
            if (pc.record_key == CHILD) {
                child = &pc;
            }
        }
        REQUIRE(child != nullptr);
        REQUIRE(child->hap_first == 1);
        REQUIRE(child->hap_second == 0);
        REQUIRE(child->allele_first == 1);
        REQUIRE(child->allele_second == 0);
    }
}

TEST_CASE("A nested site that cannot be grouped is still phased when no site can be",
          "[linkage_model]") {
    // A site whose parent has no live entry is decoded alone. That must not depend on some other
    // site of its level having been grouped.
    LinkageModel::Params p;
    p.freq_prior = 0.0;
    p.weight = 1.0;
    p.scale = 100000.0;
    p.rho_min = 1e-4;

    const size_t TOP = 6, ORPHAN = 61, MISSING = 62;

    LinkageCollector collector(p, 2);
    record_dense(collector, "chr1", 1000, 2, {-30.0, 0.0, -30.0}, {0, 1}, 0, 1, TOP,
                 /*share*/ 1.0, /*ploidy*/ 2, /*start*/ 10, /*end*/ 40);
    // The only site of level 1, under a parent that was never recorded.
    record_dense(collector, "chr1", 1010, 2, {-30.0, 0.0, -30.0}, {0, 1}, 0, 1, ORPHAN,
                 /*share*/ 1.0, /*ploidy*/ 2, /*start*/ 11, /*end*/ 20,
                 /*nested*/ false, MISSING, /*crossing*/ mask_set(3), /*level*/ 1);

    vector<LinkageCollector::PhaseCall> phased;
    for (size_t gen = 0; gen <= 1; ++gen) {
        collector.resolve_level(gen, gen == 1, &phased);
    }
    size_t orphan_calls = 0;
    for (const auto& pc : phased) {
        orphan_calls += pc.record_key == ORPHAN;
    }
    REQUIRE(orphan_calls == 1);
}

TEST_CASE("Ploidy-1 sites of one chain on different parent strands are placed apart",
          "[linkage_model]") {
    // Two ploidy-1 sites of one child chain, each carried by a different one of the parent's two
    // chosen traversals. Each is on the strand that carries it, so they cannot share one group,
    // which is placed on a single strand.
    LinkageModel::Params p;
    p.freq_prior = 0.0;
    p.weight = 1.0;
    p.scale = 100000.0;
    p.rho_min = 1e-4;

    const size_t PARENT = 7, FIRST = 71, SECOND = 72, CHAIN = 777;

    LinkageCollector collector(p, 2);
    // A het parent, decisively 0/1, one panel haplotype on each allele.
    record_dense(collector, "chr1", 1000, 2, {-30.0, 0.0, -30.0}, {1, 0}, 0, 1, PARENT,
                 /*share*/ 1.0, /*ploidy*/ 2, /*start*/ 10, /*end*/ 20);
    // The first site is crossed by the parent's traversal 0 only, the second by traversal 1 only.
    record_dense(collector, "chr1", 1010, 2, {0.0, -30.0}, {0, 0}, 0, 0, FIRST,
                 /*share*/ 1.0, /*ploidy*/ 1, /*start*/ 11, /*end*/ 12,
                 /*nested*/ true, PARENT, /*crossing*/ mask_set((uint64_t)1 << 0), /*level*/ 1,
                 /*emitted*/ true, CHAIN);
    record_dense(collector, "chr1", 1020, 2, {0.0, -30.0}, {0, 0}, 0, 0, SECOND,
                 /*share*/ 1.0, /*ploidy*/ 1, /*start*/ 13, /*end*/ 14,
                 /*nested*/ true, PARENT, /*crossing*/ mask_set((uint64_t)1 << 1), /*level*/ 1,
                 /*emitted*/ true, CHAIN);

    vector<LinkageCollector::PhaseCall> phased;
    for (size_t gen = 0; gen <= 1; ++gen) {
        collector.resolve_level(gen, gen == 1, &phased);
    }

    const LinkageCollector::PhaseCall* first = nullptr;
    const LinkageCollector::PhaseCall* second = nullptr;
    for (const auto& pc : phased) {
        if (pc.record_key == FIRST) {
            first = &pc;
        } else if (pc.record_key == SECOND) {
            second = &pc;
        }
    }
    REQUIRE(first != nullptr);
    REQUIRE(second != nullptr);
    REQUIRE(first->nested_strand >= 0);
    REQUIRE(second->nested_strand >= 0);
    REQUIRE(first->nested_strand != second->nested_strand);
}

TEST_CASE("A nested haploid chain its parent carries TWICE names no haplotype",
          "[linkage_model]") {
    // The one way a nested chain under a diploid parent that reaches the collector gets no strand,
    // and the only case with `nameable == false`: both of the parent's chosen traversals cross
    // the chain (`copies == 2`), while the chain is still at ploidy 1 because the linkage pass could not
    // revise it. (A chain the parent does not carry is retracted before its level is
    // grouped.) No haplotype is named, although both strands carry the chain.
    LinkageModel::Params p;
    p.freq_prior = 0.0;
    p.weight = 1.0;
    p.scale = 100000.0;
    p.rho_min = 1e-4;

    const size_t PARENT = 6, CHILD = 61;

    LinkageCollector collector(p, 2);
    // A het parent, decisively 0/1, one panel haplotype on each allele so each strand gets one.
    record_dense(collector, "chr1", 1000, 2, {-30.0, 0.0, -30.0}, {1, 0}, 0, 1, PARENT,
                 /*share*/ 1.0, /*ploidy*/ 2, /*start*/ 10, /*end*/ 20);
    // Crossing BOTH of the parent's traversals, at ploidy 1.
    record_dense(collector, "chr1", 1010, 2, {0.0, -30.0}, {0, 0}, 0, 0, CHILD,
                 /*share*/ 1.0, /*ploidy*/ 1, /*start*/ 11, /*end*/ 12,
                 /*nested*/ true, PARENT,
                 /*crossing*/ mask_set(0b11), /*level*/ 1);

    vector<LinkageCollector::PhaseCall> phased;
    for (size_t gen = 0; gen <= 1; ++gen) {
        collector.resolve_level(gen, gen == 1, &phased);
    }

    const LinkageCollector::PhaseCall* child = nullptr;
    for (const auto& pc : phased) {
        if (pc.record_key == CHILD) {
            child = &pc;
        }
    }
    REQUIRE(child != nullptr);
    // No single strand, because it is on both.
    REQUIRE(child->nested_strand == -1);
    // And no haplotype on either side. A named haplotype here would put the chain on one of the
    // parent's two strands, which is the one thing known to be false about it.
    REQUIRE(child->hap_first == LinkageModel::NO_HAPLOTYPE);
    REQUIRE(child->hap_second == LinkageModel::NO_HAPLOTYPE);
}

TEST_CASE("A revised site stops being unemitted when the revision writes a line",
          "[linkage_model]") {
    // A chain no called parent allele reached in the direct pass is recorded with no line, and gets a
    // line once the chosen parent turns out to carry it. Recording it again at the linkage pass must
    // update its `emitted` flag, or it would be treated as having no record, and would get no
    // linkage change and no phase set.
    LinkageModel::Params p;
    p.freq_prior = 0.0;
    p.weight = 1.0;
    p.scale = 100000.0;
    p.rho_min = 1e-4;

    const size_t A = 1, B = 2;

    LinkageCollector collector(p, 2);
    // An ordinary neighbour, so there is a chain for the revised site to be phased within.
    record_dense(collector, "chr1", 1000, 2, {-30.0, 0.0, -30.0}, {1, 0}, 0, 1, A,
                 /*share*/ 1.0, /*ploidy*/ 2, /*start*/ 10, /*end*/ 20);
    // Recorded with no line of its own, as a chain nothing was written for during the direct pass.
    record_dense(collector, "chr1", 1010, 2, {-30.0, 0.0, -30.0}, {1, 0}, 0, 1, B,
                 /*share*/ 1.0, /*ploidy*/ 2, /*start*/ 11, /*end*/ 12,
                 /*nested*/ false, /*parent*/ 0, /*crossing*/ CrossingSet(),
                 /*level*/ 0, /*emitted*/ false);

    // The linkage pass revises it, and this time a line is written, 3 bp along, since changing the
    // written alleles moves POS.
    REQUIRE(respecify_dense(collector, B, "chr1", 1013, 2, {-30.0, 0.0, -30.0}, {1, 0}, 0, 1,
                            /*ploidy*/ 2, /*nested*/ false,
                            /*crossing*/ CrossingSet(), /*emitted*/ true));

    vector<LinkageCollector::PhaseCall> phased;
    collector.resolve(&phased);

    const LinkageCollector::PhaseCall* revised = nullptr;
    for (const auto& pc : phased) {
        if (pc.record_key == B) {
            revised = &pc;
        }
    }
    REQUIRE(revised != nullptr);
    // The entry now says a line exists.
    REQUIRE(collector.emitted_records().count(B) == 1);
    // And the entry has the position the line was written to.
    REQUIRE(revised->position == 1013);
}


TEST_CASE("A run-length site is two alleles one homopolymer length apart", "[linkage_model]") {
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

TEST_CASE("An SV site's candidate alleles differ in length by 50 bp or more", "[linkage_model]") {
    REQUIRE_FALSE(LinkageModel::sv_site({1, 50}));
    REQUIRE(LinkageModel::sv_site({1, 51}));
    REQUIRE(LinkageModel::sv_site({30, 2, 80}));
    REQUIRE_FALSE(LinkageModel::sv_site({120}));
    REQUIRE_FALSE(LinkageModel::sv_site({}));
    REQUIRE(LinkageModel::sv_site({0, 50}));
}

TEST_CASE("An SV site takes sv_prior, even where it is also a run-length site", "[linkage_model]") {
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

TEST_CASE("A site's own exponent replaces freq_prior in its decode, and only there", "[linkage_model]") {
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


TEST_CASE("A site's exponent survives the collector into the decode", "[linkage_model]") {
    // The path a lost field would take: SiteContext -> Entry -> Site. One site, so transitions do
    // not matter; the reads mildly prefer 0/1 and three of four haplotypes carry allele 0.
    for (double f : {-1.0, 60.0}) {
        LinkageModel::Params p;
        p.weight = 1.0;
        p.freq_prior = 1.0;
        LinkageCollector c(p, 4);
        c.record(SiteLocus{"chr1", 1000}, {{{0, 0}, -1.0}, {{0, 1}, 0.0}, {{1, 1}, -20.0}},
                 {0, 0, 0, 1},
                 LinkageCollector::DirectCall{.called_i = 0, .called_j = 1, .ploidy = 2},
                 {0, 1}, 11, LinkageCollector::SiteContext{.freq_prior = f});
        REQUIRE(c.num_site_prior_entries() == (f >= 0.0 ? 1 : 0));
        c.resolve();
        int a = -1, b = -1;
        size_t ploidy = 0;
        REQUIRE(c.chosen_traversals(11, &a, &b, &ploidy));
        if (f < 0.0) {
            REQUIRE(a != b);  // freq_prior 1 leaves the reads' 0/1
        } else {
            REQUIRE((a == 0 && b == 0));  // the site's own exponent lets the panel's 0/0 win
        }
    }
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

TEST_CASE("Mutation posteriors match a brute-force sum over paths and alleles", "[linkage_model]") {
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
          "[linkage_model]") {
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
        s->ploidy = 1;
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
          "[linkage_model]") {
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
        REQUIRE(ph[t].first != LinkageModel::NO_HAPLOTYPE);
        REQUIRE(ph[t].second != LinkageModel::NO_HAPLOTYPE);
    }
    REQUIRE(count_switches(ph) == 0);
    // The strands are haplotypes 0 and 1, in either order.
    REQUIRE(min(ph[0].first, ph[0].second) == 0);
    REQUIRE(max(ph[0].first, ph[0].second) == 1);
}

TEST_CASE("A het whose other allele is a mutation on either of two like haplotypes has no order",
          "[linkage_model]") {
    // Every haplotype carries allele 0 at the middle site, and the call there is 0/1. Either strand
    // could have mutated, so the panel does not order the pair, and the PhaseCall says so; both
    // strands still name the haplotypes they copy.
    LinkageModel::Params p;
    p.freq_prior = 0.0;
    p.weight = 2.0;
    p.mutation = 1e-3;
    LinkageCollector c(p, 4);
    const vector<double> het{-20.0, 0.0, -20.0};
    record_dense(c, "chr1", 1000, 2, het, {0, 1, 0, 1}, 0, 1, 1, 1.0);
    record_dense(c, "chr1", 1100, 2, het, {0, 0, 0, 0}, 0, 1, 2, 1.0);
    record_dense(c, "chr1", 1200, 2, het, {0, 1, 0, 1}, 0, 1, 3, 1.0);
    vector<LinkageCollector::PhaseCall> phasing;
    c.resolve(&phasing);
    const LinkageCollector::PhaseCall* mid = nullptr;
    for (const auto& pc : phasing) {
        if (pc.record_key == 2) {
            mid = &pc;
        }
    }
    REQUIRE(mid != nullptr);
    REQUIRE(mid->order_arbitrary);
    REQUIRE(mid->hap_first != LinkageModel::NO_HAPLOTYPE);
    REQUIRE(mid->hap_second != LinkageModel::NO_HAPLOTYPE);
    REQUIRE(c.mutated_strands() == 1);
}

}
}
