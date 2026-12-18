/// \file contig_scaffold.cpp
///
/// Unit tests for the scaffolder that builds a site's alleles from assembled contigs.

#include "../../src/unittest/catch.hpp"
#include "../contig_scaffold.hpp"

#include <algorithm>
#include <numeric>
#include <optional>
#include <random>
#include <string>
#include <vector>

namespace vg {
namespace unittest {

using namespace vg::multipass;

namespace {

/// Return `length` random bases drawn with `seed`.
string scaffold_bases(size_t length, unsigned seed) {
    std::mt19937 draw(seed);
    string out(length, 'A');
    for (char& base : out) {
        base = "ACGT"[draw() % 4];
    }
    return out;
}

/// Return `bases` with every `every`th base changed.
string substituted(string bases, size_t every) {
    for (size_t at = every / 2; at < bases.size(); at += every) {
        bases[at] = bases[at] == 'A' ? 'C' : 'A';
    }
    return bases;
}

/// Return `bases` with the base at `at` changed.
string changed(string bases, size_t at) {
    bases[at] = bases[at] == 'A' ? 'C' : 'A';
    return bases;
}

/// Return `bases` reverse complemented.
string reverse_complement(const string& bases) {
    string out;
    for (auto base = bases.rbegin(); base != bases.rend(); ++base) {
        out += *base == 'A' ? 'T' : *base == 'C' ? 'G' : *base == 'G' ? 'C' : 'A';
    }
    return out;
}

/// Return each strand's allele from `contigs` at a site whose bounds do not move.
array<optional<ScaffoldedAllele>, 2> scaffold(const array<optional<ScaffoldGuide>, 2>& guides,
                                              const vector<ScaffoldContig>& contigs) {
    return scaffold_alleles(guides, contigs, {}).alleles;
}

vector<string> junction_names(const ScaffoldedAllele& allele) {
    vector<string> names;
    for (const ScaffoldJunction junction : allele.junctions) {
        names.emplace_back(junction_name(junction));
    }
    return names;
}

}

TEST_CASE("A site's alleles are scaffolded from contigs placed along its strands", "[contig_scaffold]") {
    const string before = scaffold_bases(2000, 1);
    const string called = scaffold_bases(1000, 2);
    const string after = scaffold_bases(2000, 3);
    const array<optional<ScaffoldGuide>, 2> one{ScaffoldGuide{before, called, after}, nullopt};

    SECTION("One contig that spans the site gives the allele, cut exactly at the bounds") {
        const string allele = called.substr(0, 500) + scaffold_bases(200, 4) + called.substr(500);
        const auto alleles = scaffold(one, {{"c", before.substr(500) + allele + after.substr(0, 1500), nullopt}});
        REQUIRE(alleles[0]);
        REQUIRE(!alleles[1]);
        REQUIRE(alleles[0]->bases == allele);
        REQUIRE(alleles[0]->contig_bases == allele.size());
        REQUIRE(alleles[0]->fill_bases == 0);
        REQUIRE(alleles[0]->contigs == vector<string>{"c+"});
        REQUIRE(junction_names(*alleles[0]) == vector<string>{"bound", "bound"});
        REQUIRE(alleles[0]->provenance.size() == 1);
        REQUIRE(alleles[0]->provenance[0].source_from == 1500);
    }
    SECTION("A contig read the other way is placed reversed") {
        const string forward = before.substr(1000) + called + after.substr(0, 1000);
        string reversed;
        for (auto base = forward.rbegin(); base != forward.rend(); ++base) {
            reversed += *base == 'A' ? 'T' : *base == 'C' ? 'G' : *base == 'G' ? 'C' : 'A';
        }
        const auto alleles = scaffold(one, {{"c", reversed, nullopt}});
        REQUIRE(alleles[0]->bases == called);
        REQUIRE(alleles[0]->contigs == vector<string>{"c-"});
    }
    SECTION("Called bases fill a gap between two contigs") {
        const auto alleles = scaffold(one, {{"a", before.substr(1000) + called.substr(0, 300), nullopt},
                                                    {"b", called.substr(700) + after.substr(0, 1000), nullopt}});
        REQUIRE(alleles[0]->bases == called);
        REQUIRE(alleles[0]->contig_bases == 600);
        REQUIRE(alleles[0]->fill_bases == 400);
        REQUIRE(alleles[0]->contigs == vector<string>{"a+", "b+"});
        REQUIRE(junction_names(*alleles[0]) == vector<string>{"bound", "fill", "bound"});
        REQUIRE(!alleles[0]->provenance[1].from_contig);
        REQUIRE(alleles[0]->provenance[1].source == "called");
        REQUIRE(alleles[0]->provenance[1].source_from == 300);
        REQUIRE(alleles[0]->provenance[1].source_to == 700);
    }
    SECTION("Overlapping contigs are joined end to end, and a contained one is dropped") {
        const auto alleles = scaffold(one, {{"a", before.substr(1000) + called.substr(0, 600), nullopt},
                                                    {"b", called.substr(400) + after.substr(0, 1000), nullopt},
                                                    {"c", called.substr(100, 300), nullopt}});
        REQUIRE(alleles[0]->bases == called);
        REQUIRE(alleles[0]->fill_bases == 0);
        REQUIRE(alleles[0]->contigs == vector<string>{"a+", "b+"});
        REQUIRE(junction_names(*alleles[0]) == vector<string>{"bound", "dovetail", "bound"});
        REQUIRE(alleles[0]->provenance[1].source_from == 200);
    }
    SECTION("A contig sharing too few anchors with the strand is not placed") {
        const string spurious = scaffold_bases(1000, 5) + called.substr(200, 60) + scaffold_bases(1000, 6);
        const auto alleles = scaffold(one, {{"c", spurious, nullopt}});
        REQUIRE(alleles[0]->bases == called);
        REQUIRE(alleles[0]->contig_bases == 0);
        REQUIRE(alleles[0]->contigs.empty());
        REQUIRE(junction_names(*alleles[0]) == vector<string>{"fill"});
    }
}

TEST_CASE("An allele's ends are cut from the flanks or filled from the called bases",
          "[contig_scaffold]") {
    const string before = scaffold_bases(2000, 11);
    const string called = scaffold_bases(1000, 12);
    const string after = scaffold_bases(2000, 13);
    const string inserted = scaffold_bases(200, 14);
    const array<optional<ScaffoldGuide>, 2> one{ScaffoldGuide{before, called, after}, nullopt};
    // Each case is checked as built and mirrored: the guide and the contig reverse complemented,
    // which swaps the two ends.
    auto check = [&](const string& left, const string& site, const string& right, const string& contig,
                     const string& allele, const vector<string>& junctions, size_t fill) {
        for (const bool mirrored : {false, true}) {
            const array<optional<ScaffoldGuide>, 2> guides{
                mirrored ? ScaffoldGuide{reverse_complement(right), reverse_complement(site),
                                         reverse_complement(left)}
                         : ScaffoldGuide{left, site, right},
                nullopt};
            const auto alleles = scaffold(guides, {{"c", mirrored ? reverse_complement(contig) : contig, nullopt}});
            REQUIRE(alleles[0]);
            REQUIRE(alleles[0]->bases == (mirrored ? reverse_complement(allele) : allele));
            vector<string> expected = junctions;
            if (mirrored) {
                std::reverse(expected.begin(), expected.end());
            }
            REQUIRE(junction_names(*alleles[0]) == expected);
            REQUIRE(alleles[0]->fill_bases == fill);
            REQUIRE(alleles[0]->contig_bases + fill == alleles[0]->bases.size());
        }
    };
    SECTION("A pure insertion: no called bases, the contig's inserted bases are the allele") {
        check(before, "", after, before.substr(1000) + inserted + after.substr(0, 1000), inserted,
              {"bound", "bound"}, 0);
    }
    // With one called base, an anchor at the start bound is the called base and the bases after
    // the site, which the contig also has where the insertion ends in that base.
    const string base = called.substr(0, 1);
    SECTION("An insertion at the start bound is kept, though its last base is the called one") {
        string at_bound = inserted;
        at_bound.back() = base[0];
        check(before, base, after, before.substr(1000) + at_bound + base + after.substr(0, 1000),
              at_bound + base, {"bound", "bound"}, 0);
    }
    SECTION("An insertion at the end bound is kept, though its first base is the called one") {
        string at_bound = inserted;
        at_bound.front() = base[0];
        check(before, base, after, before.substr(1000) + base + at_bound + after.substr(0, 1000),
              base + at_bound, {"bound", "bound"}, 0);
    }
    // A contig that differs from the called bases 5 bases into the site, so that no anchor
    // spans the start bound, with a change in the flank between its nearest anchor and the bound:
    // the flank aligned from that anchor still cuts at the bound.
    const string differing = changed(called, 5);
    SECTION("An insertion in the flank near the bound: cut at the bound, no flank base used") {
        check(before, called, after,
              before.substr(1000, 985) + "T" + before.substr(1985) + differing + after.substr(0, 1000),
              differing, {"flank", "bound"}, 0);
    }
    SECTION("A deletion in the flank near the bound: cut at the bound, no flank base used") {
        check(before, called, after,
              before.substr(1000, 985) + before.substr(1986) + differing + after.substr(0, 1000),
              differing, {"flank", "bound"}, 0);
    }
    SECTION("A mismatch in the flank near the bound: cut at the bound") {
        check(before, called, after, changed(before, 1990).substr(1000) + called + after.substr(0, 1000),
              called, {"flank", "bound"}, 0);
    }
    SECTION("A chance anchor on another diagonal nearer the bound loses to the chain's diagonal") {
        // A copy of the flank's 31-mer 34 bases before the bound inside the site, and a mismatch
        // 5 bases before the bound that no anchor of the flank's own diagonal spans.
        const string copied = called.substr(0, 500) + before.substr(1966, 31) + called.substr(500);
        check(before, called, after, changed(before, 1995).substr(1000) + copied + after.substr(0, 1000),
              copied, {"flank", "bound"}, 0);
    }
    SECTION("A contig with no flank chain is used from its first anchor inside the site") {
        check(before, called, after, called.substr(100) + after.substr(0, 1000), called, {"fill", "bound"}, 100);
    }
    SECTION("A contig that begins 20 bases before the bound and differs right at it") {
        check(before, called, after, before.substr(1980) + changed(called, 0) + after.substr(0, 1000),
              called, {"fill", "bound"}, 1);
    }
}

TEST_CASE("The scaffolder counts its limits where they fire", "[contig_scaffold][limits]") {
    const string before = scaffold_bases(2000, 41);
    const string called = scaffold_bases(1000, 42);
    const string after = scaffold_bases(2000, 43);
    const array<optional<ScaffoldGuide>, 2> one{ScaffoldGuide{before, called, after}, nullopt};
    const string spanning = before.substr(1000) + called + after.substr(0, 1000);

    SECTION("a contig with no anchor on the guide") {
        const ScaffoldCounters counted =
            scaffold_alleles(one, {{"a", spanning, nullopt}, {"b", scaffold_bases(3000, 44), nullopt}}, {})
                .counters;
        REQUIRE(counted.no_anchor.times == 1);
        REQUIRE(counted.no_anchor.amount == 3000);
    }
    SECTION("a piece with fewer than 50 anchors") {
        // 70 bases of the site hold 40 anchors, or one more where a random base beside them
        // happens to match.
        const string piece = scaffold_bases(1000, 45) + called.substr(200, 70) + scaffold_bases(1000, 46);
        const ScaffoldCounters counted = scaffold_alleles(one, {{"a", piece, nullopt}}, {}).counters;
        REQUIRE(counted.no_anchor.times == 0);
        REQUIRE(counted.min_anchors.times >= 1);
        REQUIRE(counted.min_anchors.largest >= 40);
        REQUIRE(counted.min_anchors.largest < SCAFFOLD_MIN_ANCHORS);
        REQUIRE(counted.min_anchors.limit == SCAFFOLD_MIN_ANCHORS);
    }
    SECTION("a chain cut by a jump") {
        // The contig deletes the 60,000 called bases, more than the jump.
        const string long_called = scaffold_bases(60000, 47);
        const array<optional<ScaffoldGuide>, 2> wide{ScaffoldGuide{before, long_called, after}, nullopt};
        const ScaffoldCounters counted =
            scaffold_alleles(wide, {{"a", before.substr(1000) + after.substr(0, 1000), nullopt}}, {})
                .counters;
        REQUIRE(counted.jump.times >= 1);
        REQUIRE(counted.jump.smallest > SCAFFOLD_JUMP);
        REQUIRE(counted.jump.limit == SCAFFOLD_JUMP);
    }
    SECTION("a placement that reaches the end of a flank cut at the near flank") {
        const string far_before = scaffold_bases(SCAFFOLD_NEAR_FLANK + 50000, 48);
        const array<optional<ScaffoldGuide>, 2> deep{ScaffoldGuide{far_before, called, after}, nullopt};
        const ScaffoldCounters counted =
            scaffold_alleles(deep, {{"a", far_before.substr(40000) + called + after.substr(0, 1000), nullopt}}, {})
                .counters;
        REQUIRE(counted.flank_edge.times >= 1);
        REQUIRE(counted.flank_edge.limit == SCAFFOLD_NEAR_FLANK);
    }
    SECTION("a cut aligned in the flank") {
        // A mismatch 10 bases before the bound leaves no anchor that the contig matches to it.
        const ScaffoldCounters counted =
            scaffold_alleles(one, {{"a", changed(before, 1990).substr(1000) + called + after.substr(0, 1000), nullopt}}, {})
                .counters;
        REQUIRE(counted.band.times >= 1);
        REQUIRE(counted.band.amount >= counted.band.times);
        REQUIRE(counted.band.largest > 0);
        REQUIRE(counted.band.limit == SCAFFOLD_NEAR_FLANK);
    }
    SECTION("a contig that fits the guide fires none") {
        const ScaffoldCounters counted = scaffold_alleles(one, {{"a", spanning, nullopt}}, {}).counters;
        REQUIRE(counted.no_anchor.times == 0);
        REQUIRE(counted.jump.times == 0);
        REQUIRE(counted.flank_edge.times == 0);
        REQUIRE(counted.band.times == 0);
    }
}

TEST_CASE("Contigs are bridges between their landings, and bounds move to candidate pairs",
          "[contig_scaffold]") {
    const string before = scaffold_bases(2000, 21);
    const string after = scaffold_bases(2000, 23);
    SECTION("An inversion: the contig is a bridge, used whole between the flanks") {
        const string called = scaffold_bases(3000, 22);
        const string allele = called.substr(0, 750) + reverse_complement(called.substr(750, 1500)) + called.substr(2250);
        const array<optional<ScaffoldGuide>, 2> one{ScaffoldGuide{before, called, after}, nullopt};
        const ScaffoldResult result = scaffold_alleles(one, {{"c", before.substr(1000) + allele + after.substr(0, 1000), nullopt}}, {});
        REQUIRE(result.alleles[0]->bases == allele);
        REQUIRE(junction_names(*result.alleles[0]) == vector<string>{"bound", "bound"});
        REQUIRE(result.counters.bridges == 1);
        REQUIRE(!result.moves[0]);
        REQUIRE(!result.moves[1]);
    }
    SECTION("A bridge the walk takes no bases from covers nothing: the guide under it is filled") {
        // An inversion and the end flank, with no start flank landing and no landing in line
        // inside the site, so the walk can neither cut nor enter it.
        const string called = scaffold_bases(3000, 22);
        const array<optional<ScaffoldGuide>, 2> one{ScaffoldGuide{before, called, after}, nullopt};
        const ScaffoldResult result = scaffold_alleles(
            one, {{"c", reverse_complement(called.substr(750, 1500)) + after.substr(0, 1000), nullopt}}, {});
        REQUIRE(result.counters.bridges == 1);
        REQUIRE(result.counters.skipped_bridges == 1);
        // The inverted 1500 bases, and any base its junction with the flank happens to share.
        REQUIRE(result.counters.skipped_bridge_bases >= 1500);
        REQUIRE(result.counters.skipped_bridge_bases < 1500 + SCAFFOLD_KMER);
        REQUIRE(result.alleles[0]->bases == called);
        REQUIRE(result.alleles[0]->contig_bases == 0);
    }
    // A deletion of the last 59 kb of the site and the first 500 bases after it: the contig
    // lands in the site and after the deletion, a jump apart.
    const string called = scaffold_bases(60000, 24);
    const array<optional<ScaffoldGuide>, 2> one{ScaffoldGuide{before, called, after}, nullopt};
    const string deleted = before.substr(1000) + called.substr(0, 1000) + after.substr(500, 1000);
    const size_t end = before.size() + called.size();
    SECTION("A deletion across the end bound: the bound moves to the candidate where the contig agrees again") {
        // The first candidate is where the contig does not reach.
        const ScaffoldResult result = scaffold_alleles(one, {{"c", deleted, nullopt}}, {{end + 100, end + 100}, {end + 600, end + 600}});
        REQUIRE(result.counters.bridges == 1);
        REQUIRE(!result.moves[0]);
        REQUIRE(result.moves[1]);
        REQUIRE(result.moves[1]->pair == ScaffoldBoundPair{end + 600, end + 600});
        REQUIRE(result.counters.bound_moves == 1);
        REQUIRE(result.alleles[0]->end == end + 600);
        REQUIRE(result.alleles[0]->bases == called.substr(0, 1000) + after.substr(500, 100));
        REQUIRE(junction_names(*result.alleles[0]) == vector<string>{"bound", "bound"});
    }
    SECTION("Without candidate pairs the bounds stay where they are") {
        const ScaffoldResult result = scaffold_alleles(one, {{"c", deleted, nullopt}}, {});
        REQUIRE(!result.moves[0]);
        REQUIRE(!result.moves[1]);
        REQUIRE(result.counters.refused_moves == 1);
        REQUIRE(result.alleles[0]->start == before.size());
        REQUIRE(result.alleles[0]->end == end);
        // Cut at the end bound by aligning the flank: the contig's bases up to where it ends.
        const string& bases = result.alleles[0]->bases;
        REQUIRE(bases.size() <= 1000);
        REQUIRE(bases == called.substr(0, bases.size()));
        REQUIRE(junction_names(*result.alleles[0]) == vector<string>{"bound", "flank"});
    }
    SECTION("A point difference near the bound moves the bound past it, to where the contig agrees again") {
        const string short_called = called.substr(0, 1000);
        const array<optional<ScaffoldGuide>, 2> near{ScaffoldGuide{before, short_called, after}, nullopt};
        vector<ScaffoldBoundPair> everywhere;
        for (size_t at = 0; at <= 5000; ++at) {
            everywhere.push_back({at, at});
        }
        const string contig_before = changed(before, 1990);
        const ScaffoldResult result = scaffold_alleles(
            near, {{"c", contig_before.substr(1000) + short_called + after.substr(0, 1000), nullopt}}, everywhere);
        REQUIRE(result.moves[0]);
        REQUIRE(result.moves[0]->pair == ScaffoldBoundPair{1990, 1990});
        REQUIRE(!result.moves[1]);
        REQUIRE(result.alleles[0]->start == 1990);
        REQUIRE(result.alleles[0]->bases == contig_before.substr(1990) + short_called);
        REQUIRE(junction_names(*result.alleles[0]) == vector<string>{"bound", "bound"});
    }
    SECTION("A contig anchored in no flank inside one that is anchored in both is left out as contained") {
        const string short_called = called.substr(0, 3000);
        const array<optional<ScaffoldGuide>, 2> near{ScaffoldGuide{before, short_called, after}, nullopt};
        const vector<ScaffoldContig> contigs{
            {"a", before.substr(1000) + short_called + after.substr(0, 1000), nullopt},
            {"b", substituted(short_called.substr(1000, 1500), 100), nullopt}};
        const ScaffoldResult result = scaffold_alleles(near, contigs, {}, {.flank_partition = false});
        REQUIRE(result.alleles[0]->bases == short_called);
        REQUIRE(result.alleles[0]->contigs == vector<string>{"a+"});
        REQUIRE(result.counters.contained == 1);
        // By the flank partition it lands in no flank, and is left out before it is placed.
        const ScaffoldResult partitioned = scaffold_alleles(near, contigs, {});
        REQUIRE(partitioned.alleles[0]->bases == short_called);
        REQUIRE(partitioned.counters.contained == 0);
        REQUIRE(partitioned.counters.flankless_contigs == 1);
        REQUIRE(partitioned.flankless == vector<string>{"b"});
    }
    SECTION("A start bound moved over a bridge's flank landing: those bases are its, not filled again") {
        // The bridge differs from the flank at a base in every 60 near the bound, so it agrees
        // again only 570 bases out, then turns back into the site; a second contig ends the site.
        string flank = before;
        for (size_t at = 1430; at <= 1910; at += 60) {
            flank = changed(flank, at);
        }
        flank = changed(flank, 1940);
        const string short_called = called.substr(0, 6000);
        const array<optional<ScaffoldGuide>, 2> near{ScaffoldGuide{before, short_called, after}, nullopt};
        const ScaffoldResult result = scaffold_alleles(
            near, {{"a", flank + reverse_complement(short_called.substr(0, 1500)), nullopt},
                   {"b", short_called.substr(2000) + after.substr(0, 1000), nullopt}},
            {{1000, 1000}});
        REQUIRE(result.counters.bridges == 1);
        REQUIRE(result.moves[0]);
        REQUIRE(result.moves[0]->pair == ScaffoldBoundPair{1000, 1000});
        REQUIRE(result.alleles[0]->start == 1000);
        REQUIRE(result.alleles[0]->bases == flank.substr(1000) + reverse_complement(short_called.substr(0, 1500))
                                                + short_called.substr(1500));
        REQUIRE(junction_names(*result.alleles[0]) == vector<string>{"bound", "fill", "bound"});
    }
}

TEST_CASE("A contig moves only to a strand it is placed on", "[contig_scaffold]") {
    // One strand's guide, and three contigs of it: the middle one shares so many anchors with
    // the other two that moving it to the other strand would gain, but that strand has no guide.
    const string before = scaffold_bases(2000, 31);
    const string called = scaffold_bases(3000, 32);
    const string after = scaffold_bases(2000, 33);
    const array<optional<ScaffoldGuide>, 2> one{ScaffoldGuide{before, called, after}, nullopt};
    const auto alleles = scaffold(one, {{"x", before.substr(1000) + called.substr(0, 2000), nullopt},
                                        {"y", before.substr(1500) + called + after.substr(0, 1000), nullopt},
                                        {"z", called.substr(1000) + after.substr(0, 1500), nullopt}});
    REQUIRE(alleles[0]->contigs == vector<string>{"x+", "y+"});
    REQUIRE(alleles[0]->bases == called);
    REQUIRE(!alleles[1]);
}

TEST_CASE("Which bridges are outvoted does not depend on the contigs' names", "[contig_scaffold]") {
    const string before = scaffold_bases(2000, 41);
    const string called = scaffold_bases(6000, 42);
    const string after = scaffold_bases(2000, 43);
    const array<optional<ScaffoldGuide>, 2> one{ScaffoldGuide{before, called, after}, nullopt};
    // Bridge A, placed by its inversion, holds p and q; bridge B holds q and A's placement,
    // but not p, so B is outvoted only if A's placement already stands in for A.
    const string a = before.substr(1000) + called.substr(0, 1000) + reverse_complement(called.substr(1000, 3000));
    const string b = called.substr(500, 500) + reverse_complement(called.substr(1000, 3500))
                     + called.substr(4500, 500) + after.substr(0, 1000);
    const string p = called.substr(100, 800);
    const string q = called.substr(2000, 1000);
    for (const bool a_first : {true, false}) {
        CAPTURE(a_first);
        const ScaffoldResult result = scaffold_alleles(
            one, {{a_first ? "a" : "b", a, nullopt}, {a_first ? "b" : "a", b, nullopt},
                  {"p", p, nullopt}, {"q", q, nullopt}}, {}, {.flank_partition = false});
        REQUIRE(result.counters.outvoted_bridges == 1);
    }
}

TEST_CASE("An in-line contig placed in the other orientation is not counted as a bridge",
          "[contig_scaffold]") {
    // The contig lands far out in the start flank forwards, and is placed, on the guide near the
    // site, by bases it holds reverse complemented, a flank landing of the orientation not taken.
    const string before = scaffold_bases(150000, 51);
    const string called = scaffold_bases(1000, 52);
    const string after = scaffold_bases(2000, 53);
    const array<optional<ScaffoldGuide>, 2> one{ScaffoldGuide{before, called, after}, nullopt};
    const ScaffoldResult result = scaffold_alleles(
        one, {{"c", before.substr(0, 3000) + reverse_complement(before.substr(148000, 1000)), nullopt}}, {});
    REQUIRE(result.counters.other_orientation_flank_landings == 1);
    REQUIRE(result.counters.bridges == 0);
    REQUIRE(result.alleles[0]->bases == called);
}

TEST_CASE("Two haplotypes' contigs go to opposite strands", "[contig_scaffold]") {
    // Two strands that differ by a base in every 97, and by an insertion inside the site.
    const string zero = scaffold_bases(5000, 7);
    const string one = substituted(zero, 97);
    const string inserted = scaffold_bases(150, 8);
    const array<optional<ScaffoldGuide>, 2> guides{
        ScaffoldGuide{zero.substr(0, 2000), zero.substr(2000, 1000), zero.substr(3000)},
        ScaffoldGuide{one.substr(0, 2000), one.substr(2000, 500) + inserted + one.substr(2500, 500), one.substr(3000)}};
    const string haplotype_one = one.substr(500, 2000) + inserted + one.substr(2500, 2000);
    SECTION("By the strand-specific 31-mers they carry and the guide they share") {
        // Named so that name order does not put them on their strands.
        const auto alleles = scaffold(guides, {{"a", haplotype_one, nullopt},
                                                       {"b", zero.substr(500, 4000), nullopt}});
        REQUIRE(alleles[0]->contigs == vector<string>{"b+"});
        REQUIRE(alleles[1]->contigs == vector<string>{"a+"});
        REQUIRE(alleles[0]->bases == guides[0]->called);
        REQUIRE(alleles[1]->bases == guides[1]->called);
    }
    SECTION("A fixed strand is kept whatever the evidence") {
        const auto alleles = scaffold(guides, {{"a", haplotype_one, 0}, {"b", zero.substr(500, 4000), 1}});
        REQUIRE(alleles[0]->contigs == vector<string>{"a+"});
        REQUIRE(alleles[1]->contigs == vector<string>{"b+"});
        REQUIRE(alleles[1]->bases == zero.substr(2000, 1000));
    }
}


TEST_CASE("By the flank partition a contig serves a site only where it lands in its flanks",
          "[contig_scaffold][partition]") {
    const string before = scaffold_bases(3000, 61);
    const string called = scaffold_bases(4000, 62);
    const string after = scaffold_bases(3000, 63);
    const array<optional<ScaffoldGuide>, 2> one{ScaffoldGuide{before, called, after}, nullopt};
    // A copy of the site's middle, as a paralog would be, differing at one base in 200.
    const string paralog = substituted(called.substr(1000, 2000), 200);
    SECTION("A contig landing only inside the site is left out, where without the partition it is used") {
        const vector<ScaffoldContig> contigs{{"a", before.substr(2000) + called.substr(0, 800), nullopt},
                                             {"p", paralog, nullopt}};
        const ScaffoldResult old_rules = scaffold_alleles(one, contigs, {}, {.flank_partition = false});
        REQUIRE(old_rules.alleles[0]->contigs == vector<string>{"a+", "p+"});
        const ScaffoldResult result = scaffold_alleles(one, contigs, {});
        REQUIRE(result.alleles[0]->contigs == vector<string>{"a+"});
        REQUIRE(result.alleles[0]->bases == called);
        REQUIRE(result.alleles[0]->fill_bases == called.size() - 800);
        REQUIRE(result.counters.flankless_contigs == 1);
        REQUIRE(result.counters.flankless_bases == paralog.size());
    }
    SECTION("A contig landing in both flanks, or in one and ending inside the site, is used") {
        const ScaffoldResult both = scaffold_alleles(
            one, {{"a", before.substr(2000) + called + after.substr(0, 1000), nullopt}}, {});
        REQUIRE(both.alleles[0]->contigs == vector<string>{"a+"});
        REQUIRE(both.alleles[0]->bases == called);
        const ScaffoldResult ends = scaffold_alleles(
            one, {{"a", before.substr(2000) + called.substr(0, 2500), nullopt},
                  {"b", called.substr(2000) + after.substr(0, 1000), nullopt}}, {});
        REQUIRE(ends.alleles[0]->contigs == vector<string>{"a+", "b+"});
        REQUIRE(ends.alleles[0]->bases == called);
        REQUIRE(ends.counters.flankless_contigs == 0);
    }
    SECTION("A contig landing in a flank but not reaching the site is left out") {
        const ScaffoldResult result = scaffold_alleles(
            one, {{"a", before.substr(2000) + called + after.substr(0, 1000), nullopt},
                  {"f", after.substr(1500, 1000), nullopt}}, {});
        REQUIRE(result.alleles[0]->contigs == vector<string>{"a+"});
        REQUIRE(result.counters.flankless_contigs == 1);
    }
    SECTION("A contig landing in one flank and running past the other bound without landing is left out") {
        // Its bases past the end bound are not the end flank's: another haplotype's, or another
        // site's.
        const ScaffoldResult result = scaffold_alleles(
            one, {{"a", before.substr(2000) + called + scaffold_bases(2000, 64), nullopt}}, {});
        REQUIRE(result.counters.flankless_contigs == 1);
        REQUIRE(result.alleles[0]->contigs.empty());
    }
    SECTION("At a chromosome's end a contig need not land in a flank too short to land in") {
        // The guide starts 60 bases before the site; the contig holds more telomere than that.
        const string telomere = scaffold_bases(500, 65);
        const array<optional<ScaffoldGuide>, 2> end_guide{
            ScaffoldGuide{telomere.substr(440), called, after}, nullopt};
        const ScaffoldResult result = scaffold_alleles(
            end_guide, {{"t", telomere + called + after.substr(0, 1000), nullopt}}, {});
        REQUIRE(result.counters.flankless_contigs == 0);
        REQUIRE(result.alleles[0]->contigs == vector<string>{"t+"});
        REQUIRE(result.alleles[0]->bases == called);
    }
    SECTION("A contig left out for landing in no flank is not tried on the other strand") {
        const array<optional<ScaffoldGuide>, 2> two{ScaffoldGuide{before, called, after},
                                                    ScaffoldGuide{before, called, after}};
        const ScaffoldResult result = scaffold_alleles(
            two, {{"a", before.substr(2000) + called + after.substr(0, 1000), 0},
                  {"b", before.substr(2000) + called + after.substr(0, 1000), 1},
                  {"p", paralog, nullopt}}, {});
        REQUIRE(result.flankless == vector<string>{"p"});
        REQUIRE(result.alleles[0]->contigs == vector<string>{"a+"});
        REQUIRE(result.alleles[1]->contigs == vector<string>{"b+"});
    }
}

TEST_CASE("By the flank partition an overlap join does not override a contig's own end flank cut",
          "[contig_scaffold][partition]") {
    const string before = scaffold_bases(2000, 71);
    const string called = scaffold_bases(6000, 72);
    const string after = scaffold_bases(2000, 73);
    const array<optional<ScaffoldGuide>, 2> one{ScaffoldGuide{before, called, after}, nullopt};
    // A bridge across the site with an inversion in it, two contigs inside it anchored in no
    // flank, which outvote it without the partition (its placement, with no flank landing, then
    // stands in for it, which an overlap join can carry on from), and a contig that overlaps its
    // end and runs on into bases of elsewhere, as one of a duplication does.
    const string a = before.substr(1000) + called.substr(0, 1000) + reverse_complement(called.substr(1000, 3000))
                     + called.substr(4000) + after.substr(0, 1000);
    const string elsewhere = scaffold_bases(3000, 74);
    const vector<ScaffoldContig> contigs{{"a", a, nullopt},
                                         {"d", after.substr(0, 1500) + elsewhere, nullopt},
                                         {"p", called.substr(100, 800), nullopt},
                                         {"q", called.substr(2000, 1000), nullopt}};
    const ScaffoldResult old_rules = scaffold_alleles(one, contigs, {}, {.flank_partition = false});
    REQUIRE(old_rules.counters.outvoted_bridges == 1);
    const ScaffoldResult result = scaffold_alleles(one, contigs, {});
    REQUIRE(result.counters.outvoted_bridges == 0);
    REQUIRE(result.alleles[0]->contigs == vector<string>{"a+"});
    REQUIRE(result.alleles[0]->bases
            == called.substr(0, 1000) + reverse_complement(called.substr(1000, 3000)) + called.substr(4000));
    REQUIRE(result.alleles[0]->bases.find(elsewhere.substr(0, 100)) == string::npos);
}


TEST_CASE("Prefix edits are those of the whole alignment table", "[contig_scaffold]") {
    // The fewest edits of all of `x` against each prefix of `y`, by the whole table, and the
    // prefix taken: nearest `x`'s length, the shorter on a tie.
    auto last_row = [](const string& x, const string& y) {
        vector<int64_t> row(y.size() + 1);
        std::iota(row.begin(), row.end(), 0);
        for (size_t i = 1; i <= x.size(); ++i) {
            vector<int64_t> next(y.size() + 1);
            next[0] = int64_t(i);
            for (size_t j = 1; j <= y.size(); ++j) {
                next[j] = std::min({row[j] + 1, next[j - 1] + 1, row[j - 1] + (x[i - 1] == y[j - 1] ? 0 : 1)});
            }
            row = std::move(next);
        }
        return row;
    };
    auto by_table = [&last_row](const string& x, const string& y, int64_t most) {
        const size_t n = x.size();
        const vector<int64_t> row = last_row(x, y);
        int64_t edits = most + 1;
        int64_t length = 0;
        for (size_t j = 0; j <= y.size(); ++j) {
            const int64_t offset = std::abs(int64_t(j) - int64_t(n));
            if (row[j] < edits || (row[j] == edits && offset < std::abs(length - int64_t(n)))) {
                edits = row[j];
                length = int64_t(j);
            }
        }
        optional<pair<int64_t, int64_t>> found;
        if (edits <= most) {
            found = make_pair(edits, length);
        }
        return found;
    };
    std::mt19937 random(11);
    const string letters = "ACGTN";
    for (size_t trial = 0; trial < 3000; ++trial) {
        // Over two letters, ties are common; strings past 64 bases span several words.
        const size_t kinds = trial % 2 == 0 ? 2 : letters.size();
        string x;
        string y;
        for (size_t i = random() % 150; i > 0; --i) {
            x += letters[random() % kinds];
        }
        for (size_t i = random() % 250; i > 0; --i) {
            y += letters[random() % kinds];
        }
        if (trial % 3 == 0) {
            y = x.substr(0, x.size() / 2) + y;
        }
        const auto most = int64_t(random() % (x.size() + 2));
        REQUIRE(prefix_edits(x, y, most) == by_table(x, y, most));
    }
}

}
}
