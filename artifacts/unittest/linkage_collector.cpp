/// \file linkage_collector.cpp
/// Tests for the collector that keeps the sites of the linkage layer and resolves and phases their
/// chains: which sites a chain links, in what order, and which strand and haplotype a nested site
/// takes from its parent.

#include <cmath>
#include <map>
#include <string>
#include <vector>

#include "../../src/unittest/catch.hpp"
#include "../linkage_collector.hpp"
#include "../linkage_hmm.hpp"

namespace vg {
namespace unittest {

using namespace std;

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
                         size_t parent_record_key = 0, const CrossingSet& parent_crossing = {}, size_t level = 0,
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
    c.record(SiteLocus{contig, position}, gls, panel,
             LinkageCollector::DirectCall{
                 .called_i = (int)called_i,
                 .called_j = (int)called_j,
                 .ploidy = ploidy,
                 .quality = LinkageCollector::DirectQuality{.explained_share = share},
             },
             record_key,
             LinkageCollector::SiteContext{
                 .start_node = start_node,
                 .end_node = end_node,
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
                            const CrossingSet& parent_crossing,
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
    // What the linkage pass does: retract the entry the direct pass added, then record the site
    // again at the chosen ploidy.
    if (c.has_entry(record_key)) {
        c.retract(record_key);
    }
    c.record(SiteLocus{contig, position}, gls, panel,
             LinkageCollector::DirectCall{
                 .called_i = (int)called_i, .called_j = (int)called_j, .ploidy = ploidy},
             record_key,
             LinkageCollector::SiteContext{
                 .start_node = start_node,
                 .end_node = end_node,
                 .parent_record_key = parent_record_key,
                 .parent_crossing = parent_crossing,
                 .emitted = emitted,
             });
    return c.has_entry(record_key);
}

TEST_CASE("A site with more than 127 alleles links, and places a child its 130th walk crosses",
          "[linkage_collector]") {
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
                 PARENT, crossing, /*level*/ 1);
    REQUIRE(collector.has_entry(PARENT));

    vector<PhaseCall> phased;
    for (size_t level = 0; level <= 1; ++level) {
        collector.resolve_level(level, level == 1, &phased);
    }
    const PhaseCall* child = nullptr;
    const PhaseCall* parent = nullptr;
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

TEST_CASE("The collector keeps sites compactly and re-decides only what changed",
          "[linkage_collector]") {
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

    const size_t moved = collector.resolve_level(0, true);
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

TEST_CASE("moved_quality describes the latest resolution alone", "[linkage_collector]") {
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
                     22, LinkageCollector::SiteContext{});
    REQUIRE(collector.resolve_level(0, true) == 1);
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
        REQUIRE(collector.resolve_level(0, true) == 0);
        REQUIRE(collector.moved_quality().count(22) == 0);
    }
    SECTION("retracting the site removes it") {
        REQUIRE(collector.retract(22));
        REQUIRE(collector.moved_quality().count(22) == 0);
    }
}

TEST_CASE("The collector reports nothing at zero weight", "[linkage_collector]") {
    // The shipped default. If this ever reports a change, the caller's output has moved without
    // anyone asking for it.
    LinkageModel::Params p;
    p.freq_prior = 0.0;
    p.weight = 0.0;
    LinkageCollector collector(p, 4);
    record_dense(collector, "chr1", 1000, 2, {-30.0, -30.0, 0.0}, {1, 1, 0, 0}, 1, 1, 11, /*share*/ 1.0);
    record_dense(collector, "chr1", 1100, 2, {0.0, -30.0, 0.0}, {1, 1, 0, 0}, 0, 0, 22, /*share*/ 1.0);
    REQUIRE(collector.resolve_level(0, true) == 0);
}

TEST_CASE("The collector does not link across contigs", "[linkage_collector]") {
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

    REQUIRE(same.resolve_level(0, true) == 1);
    REQUIRE(split.resolve_level(0, true) == 0);
}

TEST_CASE("The collector sorts by reference position, not arrival order",
          "[linkage_collector]") {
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
    REQUIRE(ordered.resolve_level(0, true) == shuffled.resolve_level(0, true));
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

TEST_CASE("respecify moves a site to the ploidy its chosen parent implies", "[linkage_collector]") {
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
                     1.0, 1, 11, 12, PARENT, /*crossing*/ mask_set((uint64_t)1 << 1));

    // The chosen parent crosses the child on both strands, so the child is diploid, and its
    // likelihoods are the triangular vector.
    REQUIRE(respecify_dense(collector, CHILD, "chr1", 1010, 2, {-30.0, -30.0, 0.0}, {1, 1}, 1, 1, 2,
                                CrossingSet(), 0));
    // An unknown key is recorded, not refused: this is how a chain reachable only under a chosen
    // parent enters the collector.
    REQUIRE(respecify_dense(collector, 12345, "chr1", 1010, 2, {0.0, -30.0, -30.0}, {0, 0},
                            0, 0, 1, CrossingSet(), 0));
    REQUIRE(collector.has_entry(12345));

    vector<PhaseCall> phased;
    collector.resolve_level(0, true, &phased);

    // Nothing to flag: the ploidy the record carries is the one its parent implies.
        const PhaseCall* child = nullptr;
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

TEST_CASE("retract drops a site the chosen parent does not carry", "[linkage_collector]") {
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
                     1.0, 1, 11, 12, PARENT, /*crossing*/ mask_set((uint64_t)1 << 0));
    // A neighbour recorded *after* the retracted one, so its arena offsets sit beyond the hole.
    record_dense(collector, "chr1", 1020, 2, {-30.0, -30.0, 0.0}, {1, 1}, 1, 1, SIBLING,
                     1.0, 2, 13, 14);

    size_t before = collector.num_sites_at(0);
    REQUIRE(collector.retract(CHILD));
    REQUIRE_FALSE(collector.retract(CHILD));        // already gone
    REQUIRE_FALSE(collector.retract(999));          // never existed

    vector<PhaseCall> phased;
    collector.resolve_level(0, true, &phased);

    for (const auto& pc : phased) {
        REQUIRE(pc.record_key != CHILD);
    }
    // The neighbour past the hole is still read correctly, which is the thing marking rather than
    // erasing is for.
    const PhaseCall* sibling = nullptr;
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
          "[linkage_collector]") {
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
                         PARENT,
                         /*crossing*/ mask_set((uint64_t)1 << c.carrying_trav), /*level*/ 1);

        vector<PhaseCall> phased;
        for (size_t gen = 0; gen <= 1; ++gen) {
            collector.resolve_level(gen, gen == 1, &phased);
        }

        const PhaseCall* child = nullptr;
        const PhaseCall* parent = nullptr;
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
            REQUIRE(child->hap_first == NO_HAPLOTYPE);
            REQUIRE(child->hap_second == NO_HAPLOTYPE);
            continue;
        }
        // Placed on the strand the carrying traversal was phased onto -- found by asking the
        // parent's own phased pair, not by trusting an index recorded earlier.
        REQUIRE(child->nested_strand >= 0);
        const int want = parent->trav_first == c.carrying_trav ? 0 : 1;
        REQUIRE(child->nested_strand == want);
        if (want == 0) {
            REQUIRE(child->hap_first == parent->hap_first);
            REQUIRE(child->hap_second == NO_HAPLOTYPE);
        } else {
            REQUIRE(child->hap_second == parent->hap_second);
            REQUIRE(child->hap_first == NO_HAPLOTYPE);
        }
    }
}

TEST_CASE("The phasing comes back in reference order even with nested sites in it",
          "[linkage_collector]") {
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
                     /*parent*/ 1, /*crossing*/ mask_set(1), /*level*/ 1);

    vector<PhaseCall> phased;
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


TEST_CASE("A site below depth 1 inherits its parent's strand, not strand 0",
          "[linkage_collector]") {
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
                     TOP,
                     /*crossing*/ mask_set((uint64_t)1 << which), /*level*/ 1);
        // And a grandchild hanging off the child's own single traversal.
        record_dense(collector, "chr1", 1020, 2, {0.0, -30.0}, {0, 0}, 0, 0, DEEP,
                     /*share*/ 1.0, /*ploidy*/ 1, /*start*/ 12, /*end*/ 20,
                     MID,
                     /*crossing*/ mask_set((uint64_t)1 << 0), /*level*/ 2);

        // Each level in turn, accumulating -- a nested site is only produced by the pass for
        // its own level, and a deeper site needs its parent already phased.
        vector<PhaseCall> phased;
        for (size_t gen = 0; gen <= 2; ++gen) {
            collector.resolve_level(gen, gen == 2, &phased);
        }

        const PhaseCall* mid = nullptr;
        const PhaseCall* deep = nullptr;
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
        // The property: the grandchild is on the same haplotype as the site that contains it, and
        // not on strand 0 whatever that site's strand is.
        REQUIRE(deep->nested_strand == mid->nested_strand);
        // And it names a haplotype rather than inheriting the parent's empty slot.
        const size_t named = deep->nested_strand == 0 ? deep->hap_first : deep->hap_second;
        REQUIRE(named != NO_HAPLOTYPE);
        // The same haplotype as the site that contains it, which both panel haplotypes would
        // explain equally well without the parent's message, on either of the parent's strands.
        const size_t mid_named = mid->nested_strand == 0 ? mid->hap_first : mid->hap_second;
        REQUIRE(named == mid_named);
    }
}

TEST_CASE("A child of a haploid locus gets no strand, so it is not written as a half-call",
          "[linkage_collector]") {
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
                 TOP,
                 /*crossing*/ mask_set((uint64_t)1 << 0), /*level*/ 1);

    vector<PhaseCall> phased;
    for (size_t gen = 0; gen <= 1; ++gen) {
        collector.resolve_level(gen, gen == 1, &phased);
    }

    const PhaseCall* kid = nullptr;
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

TEST_CASE("Every level is resolved, not only the first", "[linkage_collector]") {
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
                 TOP, /*crossing*/ mask_set((uint64_t)1 << 0),
                 /*level*/ 1);

    // resolve() is level 0 only, by contract. The level-1 site must not appear.
    vector<PhaseCall> gen0;
    collector.resolve_level(0, true, &gen0);
    bool deep_in_gen0 = false;
    for (const auto& pc : gen0) {
        deep_in_gen0 = deep_in_gen0 || pc.record_key == DEEP;
    }
    REQUIRE_FALSE(deep_in_gen0);
    REQUIRE(collector.max_level() == 1);

    // Resolving the level it belongs to is what produces it, and that is what any caller
    // reaching the writer must do for every level the collector holds.
    vector<PhaseCall> all = gen0;
    collector.resolve_level(1, true, &all);
    bool deep_now = false;
    for (const auto& pc : all) {
        deep_now = deep_now || pc.record_key == DEEP;
    }
    REQUIRE(deep_now);
}

TEST_CASE("A nested site names the haplotype its strand copies, in its strand's slot",
          "[linkage_collector]") {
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
                     PARENT, /*crossing*/ mask_set((uint64_t)1 << 0), /*level*/ 1);

        vector<PhaseCall> phased;
        for (size_t gen = 0; gen <= 1; ++gen) {
            collector.resolve_level(gen, gen == 1, &phased);
        }

        const PhaseCall* child = nullptr;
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
        REQUIRE(other == NO_HAPLOTYPE);
        REQUIRE(child->trav_first == child->trav_second);    // ploidy 1: one strand, one allele
        if (margin > 10.0) {
            // An e^30 preference outweighs the chance of leaving the parent's haplotype, or of a
            // mutation on it, so the record says allele 1, which no panel haplotype spells here.
            REQUIRE(child->trav_first == 1);
            REQUIRE(named == 1);
        } else {
            // An e^1 preference does not, so the child stays on the parent's haplotype and says
            // the allele it spells.
            REQUIRE(child->trav_first == 0);
            REQUIRE(named == 1);
        }
    }
}

TEST_CASE("An off-reference child is linked to its positioned parent by its offset",
          "[linkage_collector]") {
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
                     PARENT, /*crossing*/ mask_set(3), /*level*/ 1,
                     /*emitted*/ true, /*chain_key*/ 0, unpositioned);

        vector<PhaseCall> phased;
        collector.resolve_level(0, false, &phased);
        // Put the parent on (1, 0), against the order a tie between the two mirror-image paths
        // gives, so that the child can follow it only through linkage.
        for (auto& pc : phased) {
            if (pc.record_key == PARENT && pc.hap_first == 0) {
                std::swap(pc.hap_first, pc.hap_second);
                std::swap(pc.trav_first, pc.trav_second);
            }
        }
        collector.resolve_level(1, true, &phased);

        const PhaseCall* child = nullptr;
        for (const auto& pc : phased) {
            if (pc.record_key == CHILD) {
                child = &pc;
            }
        }
        REQUIRE(child != nullptr);
        REQUIRE(child->hap_first == 1);
        REQUIRE(child->hap_second == 0);
        REQUIRE(child->trav_first == 1);
        REQUIRE(child->trav_second == 0);
    }
}

TEST_CASE("A nested site that cannot be grouped is still phased when no site can be",
          "[linkage_collector]") {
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
                 MISSING, /*crossing*/ mask_set(3), /*level*/ 1);

    vector<PhaseCall> phased;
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
          "[linkage_collector]") {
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
                 PARENT, /*crossing*/ mask_set((uint64_t)1 << 0), /*level*/ 1,
                 /*emitted*/ true, CHAIN);
    record_dense(collector, "chr1", 1020, 2, {0.0, -30.0}, {0, 0}, 0, 0, SECOND,
                 /*share*/ 1.0, /*ploidy*/ 1, /*start*/ 13, /*end*/ 14,
                 PARENT, /*crossing*/ mask_set((uint64_t)1 << 1), /*level*/ 1,
                 /*emitted*/ true, CHAIN);

    vector<PhaseCall> phased;
    for (size_t gen = 0; gen <= 1; ++gen) {
        collector.resolve_level(gen, gen == 1, &phased);
    }

    const PhaseCall* first = nullptr;
    const PhaseCall* second = nullptr;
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
          "[linkage_collector]") {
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
                 PARENT,
                 /*crossing*/ mask_set(0b11), /*level*/ 1);

    vector<PhaseCall> phased;
    for (size_t gen = 0; gen <= 1; ++gen) {
        collector.resolve_level(gen, gen == 1, &phased);
    }

    const PhaseCall* child = nullptr;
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
    REQUIRE(child->hap_first == NO_HAPLOTYPE);
    REQUIRE(child->hap_second == NO_HAPLOTYPE);
}

TEST_CASE("A revised site stops being unemitted when the revision writes a line",
          "[linkage_collector]") {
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
                 /*parent*/ 0, /*crossing*/ CrossingSet(),
                 /*level*/ 0, /*emitted*/ false);

    // The linkage pass revises it, and this time a line is written, 3 bp along, since changing the
    // written alleles moves POS.
    REQUIRE(respecify_dense(collector, B, "chr1", 1013, 2, {-30.0, 0.0, -30.0}, {1, 0}, 0, 1,
                            /*ploidy*/ 2, /*crossing*/ CrossingSet(), /*emitted*/ true));

    vector<PhaseCall> phased;
    collector.resolve_level(0, true, &phased);

    const PhaseCall* revised = nullptr;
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


TEST_CASE("A site's exponent survives the collector into the decode", "[linkage_collector]") {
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
                 11, LinkageCollector::SiteContext{.freq_prior = f});
        REQUIRE(c.num_site_prior_entries() == (f >= 0.0 ? 1 : 0));
        c.resolve_level(0, true);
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

TEST_CASE("A het whose other allele is a mutation on either of two like haplotypes has no order",
          "[linkage_collector]") {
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
    vector<PhaseCall> phasing;
    c.resolve_level(0, true, &phasing);
    const PhaseCall* mid = nullptr;
    for (const auto& pc : phasing) {
        if (pc.record_key == 2) {
            mid = &pc;
        }
    }
    REQUIRE(mid != nullptr);
    REQUIRE(mid->order_arbitrary);
    REQUIRE(mid->hap_first != NO_HAPLOTYPE);
    REQUIRE(mid->hap_second != NO_HAPLOTYPE);
    REQUIRE(c.mutated_strands() == 1);
}

}
}
