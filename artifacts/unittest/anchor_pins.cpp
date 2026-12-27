/// \file anchor_pins.cpp
/// Tests for the resolution of anchor pins.
///
/// The pin is a zero-length point between two positions, so everything here is off-by-one and
/// strand arithmetic. These tests pin the convention; the check made while pins are resolved
/// (`AnchorPinCounters::verify_failed`) catches errors in a run.

#include <string>
#include <vector>

#include <bdsg/hash_graph.hpp>

#include "../../src/unittest/catch.hpp"
#include "../../src/snarls.hpp"
#include "../../src/utility.hpp"
#include "../anchor_pins.hpp"

namespace vg {
namespace unittest {

using namespace std;

/// A site with a SNP and a deletion of the SNP-bearing node:
///
///        2 (T)
///      /      \
///   1 --- 3 (G) --- 4          and the deletion edge 1 -> 4
///      \__________/
///
/// Node 1 is "AAAACCCC" and node 4 "GGGGTTTT", both 8 bp, so a pin at either boundary has a
/// distinctive base on each side.
struct PinSite {
    bdsg::HashGraph graph;
    Snarl snarl;

    PinSite() {
        graph.create_handle("AAAACCCC", 1);
        graph.create_handle("T", 2);
        graph.create_handle("G", 3);
        graph.create_handle("GGGGTTTT", 4);
        graph.create_edge(graph.get_handle(1), graph.get_handle(2));
        graph.create_edge(graph.get_handle(2), graph.get_handle(4));
        graph.create_edge(graph.get_handle(1), graph.get_handle(3));
        graph.create_edge(graph.get_handle(3), graph.get_handle(4));
        graph.create_edge(graph.get_handle(1), graph.get_handle(4));
        snarl.mutable_start()->set_node_id(1);
        snarl.mutable_end()->set_node_id(4);
        snarl.set_type(ULTRABUBBLE);
        snarl.set_start_end_reachable(true);
    }
};

/// An all-match alignment over the given (node, is_reverse) steps.
static Alignment matching_read(const HandleGraph& graph, const string& name,
                               const vector<pair<nid_t, bool>>& steps) {
    Alignment aln;
    aln.set_name(name);
    string seq;
    for (const auto& step : steps) {
        string node_seq = graph.get_sequence(graph.get_handle(step.first, step.second));
        Mapping* m = aln.mutable_path()->add_mapping();
        m->mutable_position()->set_node_id(step.first);
        m->mutable_position()->set_is_reverse(step.second);
        m->mutable_position()->set_offset(0);
        Edit* e = m->add_edit();
        e->set_from_length(node_seq.size());
        e->set_to_length(node_seq.size());
        seq += node_seq;
    }
    aln.set_sequence(seq);
    aln.set_mapping_quality(60);
    return aln;
}

TEST_CASE("A forward read pins at the base before each junction", "[anchor_pins]") {
    PinSite site;
    AnchorCounters counters;
    // 1 -> 2 -> 4, all forward: "AAAACCCC" "T" "GGGGTTTT".
    Alignment aln = matching_read(site.graph, "fwd", {{1, false}, {2, false}, {4, false}});

    AnchorPlacement s = resolve_anchor_pin(SiteRead{&aln}, site.graph, 1, false, true, counters);
    REQUIRE(s.placed());
    // The pin follows node 1's last base, which is read index 7.
    REQUIRE(s.offset == 7);
    REQUIRE(s.direction == 0);

    AnchorPlacement e = resolve_anchor_pin(SiteRead{&aln}, site.graph, 4, false, false, counters);
    REQUIRE(e.placed());
    // The pin precedes node 4's first base at read index 9, so the last base BEFORE it is node 2's
    // single base at index 8 -- inside the site, which is where the entry pin's upstream side is.
    REQUIRE(e.offset == 8);
    REQUIRE(e.direction == 0);
    REQUIRE(counters.pins.verify_failed.load() == 0);
}

TEST_CASE("A reverse read pins on the same graph positions with strand 1", "[anchor_pins]") {
    PinSite site;
    AnchorCounters counters;
    // The same walk read the other way: 4rev -> 2rev -> 1rev.
    Alignment aln = matching_read(site.graph, "rev", {{4, true}, {2, true}, {1, true}});
    REQUIRE(aln.sequence() == "AAAACCCCAGGGGTTTT");

    AnchorPlacement s = resolve_anchor_pin(SiteRead{&aln}, site.graph, 1, false, true, counters);
    REQUIRE(s.placed());
    // Node 1's last base in the SITE's direction is its node-forward index 7, which this read places
    // at index 9 -- the first base of its node-1 mapping, because it reads the node backwards.
    REQUIRE(s.offset == 9);
    REQUIRE(s.direction == 1);
    // And the read base there is the complement of the graph's, which is what the invariant checks.
    REQUIRE(aln.sequence()[9] == 'G');

    AnchorPlacement e = resolve_anchor_pin(SiteRead{&aln}, site.graph, 4, false, false, counters);
    REQUIRE(e.placed());
    // Node 4's first base in the site's direction sits at read index 7; upstream in the site's
    // direction is LATER in this read, so the offset steps forward rather than back.
    REQUIRE(e.offset == 8);
    REQUIRE(e.direction == 1);
    REQUIRE(counters.pins.verify_failed.load() == 0);
}

TEST_CASE("A soft clip shifts the offset without moving the pin", "[anchor_pins]") {
    PinSite site;
    AnchorCounters counters;
    Alignment aln = matching_read(site.graph, "clipped", {{1, false}, {2, false}, {4, false}});
    // Three unaligned bases at the front: a soft clip is an edit that consumes read but no node.
    Mapping* first = aln.mutable_path()->mutable_mapping(0);
    Edit clip;
    clip.set_from_length(0);
    clip.set_to_length(3);
    clip.set_sequence("GGG");
    *first->add_edit() = *first->mutable_edit(0);
    *first->mutable_edit(0) = clip;
    aln.set_sequence("GGG" + aln.sequence());

    AnchorPlacement s = resolve_anchor_pin(SiteRead{&aln}, site.graph, 1, false, true, counters);
    REQUIRE(s.placed());
    REQUIRE(s.offset == 10);
    AnchorPlacement e = resolve_anchor_pin(SiteRead{&aln}, site.graph, 4, false, false, counters);
    REQUIRE(e.placed());
    REQUIRE(e.offset == 11);
    REQUIRE(counters.pins.verify_failed.load() == 0);
}

TEST_CASE("An insertion at the junction falls after the pin", "[anchor_pins]") {
    PinSite site;
    AnchorCounters counters;
    Alignment aln = matching_read(site.graph, "ins", {{1, false}, {2, false}, {4, false}});
    // Two inserted bases after node 2's base, so they sit between the site interior and node 4.
    Mapping* mid = aln.mutable_path()->mutable_mapping(1);
    Edit* ins = mid->add_edit();
    ins->set_from_length(0);
    ins->set_to_length(2);
    ins->set_sequence("CC");
    aln.set_sequence("AAAACCCCT" "CC" "GGGGTTTT");

    AnchorPlacement e = resolve_anchor_pin(SiteRead{&aln}, site.graph, 4, false, false, counters);
    REQUIRE(e.placed());
    // Node 4's first base is now at read index 11, but indices 9 and 10 consume no node base, so
    // the pin steps over them to node 2's base at 8 rather than reporting an inserted base.
    REQUIRE(e.offset == 8);
    REQUIRE(counters.pins.verify_failed.load() == 0);
}

TEST_CASE("A mismatch at the pin is still placeable and still verified", "[anchor_pins]") {
    PinSite site;
    AnchorCounters counters;
    Alignment aln = matching_read(site.graph, "snv", {{1, false}, {2, false}, {4, false}});
    // Node 1's last base wrong: split its 8M into 7M + 1X.
    Mapping* first = aln.mutable_path()->mutable_mapping(0);
    first->clear_edit();
    Edit* match = first->add_edit();
    match->set_from_length(7);
    match->set_to_length(7);
    Edit* sub = first->add_edit();
    sub->set_from_length(1);
    sub->set_to_length(1);
    sub->set_sequence("A");
    aln.set_sequence("AAAACCCA" "T" "GGGGTTTT");

    AnchorPlacement s = resolve_anchor_pin(SiteRead{&aln}, site.graph, 1, false, true, counters);
    REQUIRE(s.placed());
    REQUIRE(s.offset == 7);
    // The base legitimately differs from the graph, so the edit's own sequence is the reference the
    // invariant uses instead. It still checks the offset arithmetic.
    REQUIRE(counters.pins.verified.load() == 1);
    REQUIRE(counters.pins.verify_failed.load() == 0);
}

TEST_CASE("A deletion over the pin's node base refuses the pin rather than walking back",
          "[anchor_pins]") {
    PinSite site;
    AnchorCounters counters;
    Alignment aln = matching_read(site.graph, "del", {{1, false}, {2, false}, {4, false}});
    // Node 1's last base deleted: 7M then 1D.
    Mapping* first = aln.mutable_path()->mutable_mapping(0);
    first->clear_edit();
    Edit* match = first->add_edit();
    match->set_from_length(7);
    match->set_to_length(7);
    Edit* del = first->add_edit();
    del->set_from_length(1);
    del->set_to_length(0);
    aln.set_sequence("AAAACCC" "T" "GGGGTTTT");

    AnchorPlacement s = resolve_anchor_pin(SiteRead{&aln}, site.graph, 1, false, true, counters);
    // Refused, NOT resolved to the previous base. On a 1 bp boundary node walking back would step
    // straight past the node and land on the neighbouring snarl's pin position.
    REQUIRE(!s.placed());
    REQUIRE(counters.pins.unaligned_base.load() == 1);
}

TEST_CASE("A read that does not reach the junction is refused", "[anchor_pins]") {
    PinSite site;
    AnchorCounters counters;
    // Starts at node 4, so nothing of it lies upstream of the entry pin.
    Alignment aln = matching_read(site.graph, "starts_here", {{4, false}});
    AnchorPlacement e = resolve_anchor_pin(SiteRead{&aln}, site.graph, 4, false, false, counters);
    REQUIRE(!e.placed());
    REQUIRE(counters.pins.no_neighbour.load() == 1);

    // And a read that never visits the node at all.
    AnchorPlacement s = resolve_anchor_pin(SiteRead{&aln}, site.graph, 1, false, true, counters);
    REQUIRE(!s.placed());
    REQUIRE(counters.pins.no_visit.load() == 1);
}

TEST_CASE("A read spanning the deletion edge lands both pins on one position", "[anchor_pins]") {
    PinSite site;
    AnchorCounters counters;
    // 1 -> 4 directly: the allele that deletes the whole site, so the read has no bases inside it.
    Alignment aln = matching_read(site.graph, "spanner", {{1, false}, {4, false}});

    AnchorPlacement s = resolve_anchor_pin(SiteRead{&aln}, site.graph, 1, false, true, counters);
    AnchorPlacement e = resolve_anchor_pin(SiteRead{&aln}, site.graph, 4, false, false, counters);
    REQUIRE(s.placed());
    REQUIRE(e.placed());
    // This is the one case where two pins of one snarl coincide in a read, and it is why
    // build_site_anchors keeps such a read at S and drops it from E.
    REQUIRE(s.offset == e.offset);
    REQUIRE(s.direction == e.direction);
}

TEST_CASE("A deleted node upstream of an entry pin refuses it, rather than stepping over it",
          "[anchor_pins]") {
    PinSite site;
    AnchorCounters counters;
    // 1 -> 2 -> 4, but node 2's single base is deleted in this read. The read still WALKS through
    // node 2 -- it just places no base there.
    Alignment aln = matching_read(site.graph, "gap", {{1, false}, {2, false}, {4, false}});
    Mapping* mid = aln.mutable_path()->mutable_mapping(1);
    mid->clear_edit();
    Edit* del = mid->add_edit();
    del->set_from_length(1);
    del->set_to_length(0);
    aln.set_sequence("AAAACCCC" "GGGGTTTT");

    AnchorPlacement e = resolve_anchor_pin(SiteRead{&aln}, site.graph, 4, false, false, counters);
    // Node 4's first base is at read index 8, and the base before it in READ order is node 1's last
    // base at index 7 -- but that is a whole node further upstream in the GRAPH, and index 7 is
    // where the snarl's own start pin sits. Reporting it would put one read position in two anchors,
    // which is the thing the pin geometry exists to prevent. So the pin is refused.
    REQUIRE(!e.placed());
    REQUIRE(counters.pins.no_neighbour.load() == 1);

    // The start pin is unaffected: its reference base is inside its own node.
    AnchorPlacement s = resolve_anchor_pin(SiteRead{&aln}, site.graph, 1, false, true, counters);
    REQUIRE(s.placed());
    REQUIRE(s.offset == 7);
}

TEST_CASE("An entry pin steps one node, not one aligned base", "[anchor_pins]") {
    PinSite site;
    AnchorCounters counters;
    // Node 2 present but carrying an insertion after its base, so the read base immediately before
    // node 4 is inserted. The pin must report node 2's own base, not the inserted one.
    Alignment aln = matching_read(site.graph, "ins2", {{1, false}, {2, false}, {4, false}});
    Mapping* mid = aln.mutable_path()->mutable_mapping(1);
    Edit* ins = mid->add_edit();
    ins->set_from_length(0);
    ins->set_to_length(3);
    ins->set_sequence("AAA");
    aln.set_sequence("AAAACCCCT" "AAA" "GGGGTTTT");

    AnchorPlacement e = resolve_anchor_pin(SiteRead{&aln}, site.graph, 4, false, false, counters);
    REQUIRE(e.placed());
    REQUIRE(e.offset == 8);        // node 2's base, not index 11
    REQUIRE(counters.pins.verify_failed.load() == 0);
}

TEST_CASE("A pin inside a node is resolved against the base before it or the base after it",
          "[anchor_pins]") {
    PinSite site;
    AnchorCounters counters;
    // Pin 5 of node 1 "AAAACCCC" lies between its bases 4 and 5.
    Alignment aln = matching_read(site.graph, "fwd", {{1, false}, {2, false}, {4, false}});

    SECTION("an exit pin against base 4 and an entry pin against base 5 meet at one point") {
        AnchorPlacement s = resolve_anchor_pin(SiteRead{&aln}, site.graph, 1, false, true, counters, 5);
        AnchorPlacement e = resolve_anchor_pin(SiteRead{&aln}, site.graph, 1, false, false, counters, 5);
        REQUIRE(s.offset == 4);
        REQUIRE(e.offset == 4);
        REQUIRE(e.direction == 0);
    }
    SECTION("a reverse read crosses the entry pin on strand 1, after base 5 in the read") {
        Alignment rev = matching_read(site.graph, "rev", {{4, true}, {2, true}, {1, true}});
        // Node 1 reversed starts at read index 9, so its base b is at index 9 + 7 - b.
        AnchorPlacement e = resolve_anchor_pin(SiteRead{&rev}, site.graph, 1, false, false, counters, 5);
        REQUIRE(e.direction == 1);
        REQUIRE(e.offset == 9 + 7 - 5 + 1);
    }
    SECTION("bases inserted before base 5 lie before an entry pin's point") {
        Mapping* first = aln.mutable_path()->mutable_mapping(0);
        first->clear_edit();
        for (auto lengths : vector<pair<int, int>>{{5, 5}, {0, 2}, {3, 3}}) {
            Edit* e = first->add_edit();
            e->set_from_length(lengths.first);
            e->set_to_length(lengths.second);
            if (lengths.first == 0) {
                e->set_sequence("GG");
            }
        }
        aln.set_sequence("AAAAC" "GG" "CCC" "T" "GGGGTTTT");
        AnchorPlacement e = resolve_anchor_pin(SiteRead{&aln}, site.graph, 1, false, false, counters, 5);
        REQUIRE(e.offset == 6);
    }
    SECTION("a read deleting base 5 is not placed at an entry pin before it") {
        Mapping* first = aln.mutable_path()->mutable_mapping(0);
        first->mutable_edit(0)->set_from_length(5);
        first->mutable_edit(0)->set_to_length(5);
        Edit* e = first->add_edit();
        e->set_from_length(1);
        e = first->add_edit();
        e->set_from_length(2);
        e->set_to_length(2);
        aln.set_sequence("AAAAC" "CC" "T" "GGGGTTTT");
        REQUIRE(!resolve_anchor_pin(SiteRead{&aln}, site.graph, 1, false, false, counters, 5).placed());
        REQUIRE(counters.pins.unaligned_base.load() == 1);
    }
    SECTION("a read starting at base 5 has no base before an entry pin there") {
        Mapping* first = aln.mutable_path()->mutable_mapping(0);
        first->mutable_position()->set_offset(5);
        first->mutable_edit(0)->set_from_length(3);
        first->mutable_edit(0)->set_to_length(3);
        aln.set_sequence("CCC" "T" "GGGGTTTT");
        REQUIRE(!resolve_anchor_pin(SiteRead{&aln}, site.graph, 1, false, false, counters, 5).placed());
        REQUIRE(counters.pins.no_neighbour.load() == 1);
    }
    SECTION("a read soft clipped before base 5 has no aligned base before an entry pin there") {
        Mapping* first = aln.mutable_path()->mutable_mapping(0);
        first->mutable_position()->set_offset(5);
        first->clear_edit();
        Edit* clip = first->add_edit();
        clip->set_to_length(2);
        clip->set_sequence("GG");
        Edit* match = first->add_edit();
        match->set_from_length(3);
        match->set_to_length(3);
        aln.set_sequence("GG" "CCC" "T" "GGGGTTTT");
        REQUIRE(!resolve_anchor_pin(SiteRead{&aln}, site.graph, 1, false, false, counters, 5).placed());
        REQUIRE(counters.pins.no_neighbour.load() == 1);
    }
    REQUIRE(counters.pins.verify_failed.load() == 0);
}

TEST_CASE("A placement names the alignment, which mates sharing a name do not share", "[anchor_pins]") {
    PinSite site;
    AnchorCounters counters;
    Alignment one = matching_read(site.graph, "pair", {{1, false}, {2, false}, {4, false}});
    Alignment other = matching_read(site.graph, "pair", {{4, true}, {2, true}, {1, true}});
    const AnchorPlacement a = resolve_anchor_pin(SiteRead{&one}, site.graph, 1, false, true, counters);
    const AnchorPlacement b = resolve_anchor_pin(SiteRead{&other}, site.graph, 1, false, true, counters);
    REQUIRE(a.alignment != b.alignment);
    REQUIRE(a.alignment == resolve_anchor_pin(SiteRead{&one}, site.graph, 4, false, false, counters).alignment);
}

}
}
