/// \file off_panel_merge.cpp
///
/// Unit tests for merging touching off-panel candidates on one node into one candidate, whose ALTs
/// are what the reads spell over the bases the candidates change, and for leaving out a change that
/// a walk of the graph already spells.

#include <algorithm>
#include <map>
#include <string>
#include <vector>

#include <bdsg/hash_graph.hpp>

#include "../../src/unittest/catch.hpp"
#include "../off_panel.hpp"

namespace vg {
namespace unittest {

using namespace std;

static const string NODE1 = "GATCCTGACGTTAGCATGCA";
static const string NODE2 = "CTGTCAGCTA";

/// `count` reads along nodes 1 and 2, named from `prefix`, each with the walk bases in `changes`
/// read as the bases given: one for a substitution, none for a deletion, and more for an insertion
/// after the first.
static vector<Alignment> reads_of(const string& prefix, size_t count,
                                  const map<size_t, string>& changes) {
    const string walk = NODE1 + NODE2;
    Alignment aln;
    aln.set_mapping_quality(60);
    string sequence;
    for (size_t x = 0; x < walk.size(); ++x) {
        if (x == 0 || x == NODE1.size()) {
            aln.mutable_path()->add_mapping()->mutable_position()->set_node_id(x == 0 ? 1 : 2);
        }
        Mapping* m = aln.mutable_path()->mutable_mapping(aln.path().mapping_size() - 1);
        auto found = changes.find(x);
        const string bases = found == changes.end() ? walk.substr(x, 1) : found->second;
        Edit* e = m->add_edit();
        e->set_from_length(1);
        e->set_to_length(bases.empty() ? 0 : 1);
        if (!bases.empty() && bases[0] != walk[x]) {
            e->set_sequence(bases.substr(0, 1));
        }
        if (bases.size() > 1) {
            e = m->add_edit();
            e->set_to_length(bases.size() - 1);
            e->set_sequence(bases.substr(1));
        }
        sequence += bases;
    }
    aln.set_sequence(sequence);
    vector<Alignment> reads(count, aln);
    for (size_t i = 0; i < count; ++i) {
        reads[i].set_name(prefix + to_string(i));
    }
    return reads;
}

TEST_CASE("Touching off-panel changes on one node are one candidate, with the ALTs the reads spell",
          "[off_panel]") {
    bdsg::HashGraph graph;
    graph.create_edge(graph.create_handle(NODE1, 1), graph.create_handle(NODE2, 2));
    EditCallBar bar;
    auto count = [&](const vector<vector<Alignment>>& haplotypes, bool merge = true) {
        vector<Alignment> reads;
        for (const auto& haplotype : haplotypes) {
            reads.insert(reads.end(), haplotype.begin(), haplotype.end());
        }
        EditCountParams params;
        params.bar = merge ? &bar : nullptr;
        return count_edits(graph,
                           [&](const function<void(const Alignment&)>& visit) {
                               for (const Alignment& aln : reads) {
                                   visit(aln);
                               }
                           },
                           [](nid_t) { return true; }, params);
    };
    // Node 1 is GATCCTGA C G TTAGCATGCA: C at 8 and G at 9.
    const vector<Alignment> ref = reads_of("r", 4, {});

    SECTION("two touching substitutions, one haplotype with both and one with the second alone") {
        const auto both = reads_of("x", 8, {{8, "A"}, {9, "T"}});
        const auto second = reads_of("y", 8, {{9, "T"}});
        const vector<EditCandidate> found = count({both, second, ref});
        REQUIRE(found.size() == 1);
        const EditCandidate& c = found.front();
        REQUIRE(c.kind == 'M');
        REQUIRE(c.node == 1);
        REQUIRE(c.offset == 8);
        REQUIRE(c.span == 2);
        REQUIRE(c.sequence == "CG");
        REQUIRE(c.alts == vector<string>{"AT", "CT"});
        REQUIRE(c.alt_fragments == 16);
        REQUIRE(c.ref_fragments == 4);
        REQUIRE(c.walk == vector<nid_t>{1});

        // Whatever order the reads come in.
        const vector<EditCandidate> reordered = count({ref, second, both});
        REQUIRE(reordered.size() == 1);
        REQUIRE(reordered.front().alts == c.alts);
        REQUIRE(reordered.front().alt_fragments == c.alt_fragments);
        // Without the bar, each is a candidate of its own.
        REQUIRE(count({both, second, ref}, false).size() == 2);
    }
    SECTION("a fragment whose reads spell two strings is counted under neither") {
        auto discordant = reads_of("d", 1, {{8, "A"}, {9, "T"}});
        discordant.push_back(reads_of("d", 1, {}).front());
        const vector<EditCandidate> found =
            count({reads_of("x", 8, {{8, "A"}, {9, "T"}}), reads_of("y", 8, {{9, "T"}}), ref,
                   discordant});
        REQUIRE(found.size() == 1);
        REQUIRE(found.front().alt_fragments == 16);
        REQUIRE(found.front().ref_fragments == 4);
        REQUIRE(found.front().discordant_fragments == 1);
    }
    SECTION("a substitution and an insertion after it are one complex change") {
        const vector<EditCandidate> found = count({reads_of("x", 8, {{8, "AA"}}), ref});
        REQUIRE(found.size() == 1);
        REQUIRE(found.front().kind == 'M');
        REQUIRE(found.front().sequence == "C");
        REQUIRE(found.front().alts == vector<string>{"AA"});
    }
    SECTION("two substitutions of one base are one change with two ALTs") {
        const vector<EditCandidate> found =
            count({reads_of("x", 8, {{8, "A"}}), reads_of("y", 8, {{8, "T"}}), ref});
        REQUIRE(found.size() == 1);
        REQUIRE(found.front().alts == vector<string>{"A", "T"});
    }
    SECTION("a change the call bar does not admit is not merged") {
        const vector<EditCandidate> found =
            count({reads_of("x", 8, {{8, "A"}}), reads_of("y", 4, {{9, "T"}}), ref,
                   reads_of("s", 4, {})});
        REQUIRE(found.size() == 2);
        REQUIRE(found[0].kind == 'S');
        REQUIRE(found[1].kind == 'S');
    }
    SECTION("changes that touch across a node end are not merged") {
        const vector<EditCandidate> found = count({reads_of("x", 8, {{19, "T"}, {20, "A"}}), ref});
        REQUIRE(found.size() == 2);
        REQUIRE(found[0].node == 1);
        REQUIRE(found[1].node == 2);
    }
}

/// `count` reads along `nodes` of `graph`, each read forward, matching all their bases but for
/// `edit`, which takes the place of the `from` bases at `offset` of the node at `at` in `nodes`.
static vector<Alignment> reads_along(const HandleGraph& graph, const vector<nid_t>& nodes, size_t count,
                                     size_t at, size_t offset, int from, const string& edit) {
    Alignment aln;
    aln.set_mapping_quality(60);
    string sequence;
    for (size_t i = 0; i < nodes.size(); ++i) {
        const string bases = graph.get_sequence(graph.get_handle(nodes[i]));
        Mapping* m = aln.mutable_path()->add_mapping();
        m->mutable_position()->set_node_id(nodes[i]);
        const auto match = [&](size_t begin, size_t end) {
            if (begin < end) {
                Edit* e = m->add_edit();
                e->set_from_length(end - begin);
                e->set_to_length(end - begin);
                sequence += bases.substr(begin, end - begin);
            }
        };
        if (i != at) {
            match(0, bases.size());
            continue;
        }
        match(0, offset);
        Edit* e = m->add_edit();
        e->set_from_length(from);
        e->set_to_length(edit.size());
        e->set_sequence(edit);
        sequence += edit;
        match(offset + from, bases.size());
    }
    aln.set_sequence(sequence);
    vector<Alignment> reads(count, aln);
    for (size_t i = 0; i < count; ++i) {
        reads[i].set_name("read" + to_string(i));
    }
    return reads;
}

// A failure would call a panel allele twice, at its snarl and at an off-panel site inside a node, or
// lose a change that no haplotype has.
TEST_CASE("A change that a walk of the graph spells is not an off-panel candidate", "[off_panel]") {
    // Between GATTC and CTTGG: ACA, AGA, or nothing.
    bdsg::HashGraph graph;
    const handle_t start = graph.create_handle("GATTC", 1);
    const handle_t aca = graph.create_handle("ACA", 2);
    const handle_t aga = graph.create_handle("AGA", 3);
    const handle_t end = graph.create_handle("CTTGG", 4);
    for (const handle_t& arm : {aca, aga}) {
        graph.create_edge(start, arm);
        graph.create_edge(arm, end);
    }
    graph.create_edge(start, end);
    const auto count = [&](const vector<Alignment>& reads) {
        return count_edits(graph,
                           [&](const function<void(const Alignment&)>& visit) {
                               std::ranges::for_each(reads, visit);
                           },
                           [](nid_t) { return true; }, EditCountParams());
    };

    SECTION("a substitution that makes one arm of a bubble the other") {
        REQUIRE(count(reads_along(graph, {1, 2, 4}, 8, 1, 1, 1, "G")).empty());
        const vector<EditCandidate> found = count(reads_along(graph, {1, 2, 4}, 8, 1, 1, 1, "T"));
        REQUIRE(found.size() == 1);
        REQUIRE(found.front().kind == 'S');
        REQUIRE(found.front().node == 2);
        REQUIRE(found.front().offset == 1);
        REQUIRE(found.front().alt == 'T');
        REQUIRE(found.front().alt_fragments == 8);
        // The same change to a node with no other beside it that spells it.
        REQUIRE(count(reads_along(graph, {1, 2, 4}, 8, 0, 1, 1, "G")).size() == 1);
    }
    SECTION("a deletion of a node that an edge skips") {
        REQUIRE(count(reads_along(graph, {1, 2, 4}, 8, 1, 0, 3, "")).empty());
        const vector<EditCandidate> found = count(reads_along(graph, {1, 2, 4}, 8, 1, 0, 2, ""));
        REQUIRE(found.size() == 1);
        REQUIRE(found.front().kind == 'D');
        REQUIRE(found.front().sequence.size() == 2);
        REQUIRE(found.front().alt_fragments == 8);
    }
    SECTION("an insertion of the bases of a node on another walk") {
        REQUIRE(count(reads_along(graph, {1, 4}, 8, 1, 0, 0, "ACA")).empty());
        REQUIRE(count(reads_along(graph, {1, 4}, 8, 1, 0, 0, "AGA")).empty());
        const vector<EditCandidate> found = count(reads_along(graph, {1, 4}, 8, 1, 0, 0, "ATA"));
        REQUIRE(found.size() == 1);
        REQUIRE(found.front().kind == 'I');
        REQUIRE(found.front().sequence == "ATA");
        REQUIRE(found.front().alt_fragments == 8);
    }
}


TEST_CASE("A substitution that an inverted sibling spells is not an off-panel candidate",
          "[off_panel][off_panel_merge]") {
    // If this failed, a variant the graph holds on a reversed node would be reported as novel.
    bdsg::HashGraph graph;
    const handle_t start = graph.create_handle("GATTC", 1);
    const handle_t arm = graph.create_handle("ACA", 2);
    const handle_t inverted = graph.create_handle("TCT", 3);
    const handle_t end = graph.create_handle("CTTGG", 4);
    graph.create_edge(start, arm);
    graph.create_edge(arm, end);
    graph.create_edge(start, graph.flip(inverted));
    graph.create_edge(graph.flip(inverted), end);
    // Eight reads along the forward arm with G in its middle spell AGA, which node 3 read in
    // reverse also spells.
    const vector<Alignment> reads = reads_along(graph, {1, 2, 4}, 8, 1, 1, 1, "G");
    const auto edits = count_edits(graph,
                                   [&](const function<void(const Alignment&)>& visit) {
                                       std::ranges::for_each(reads, visit);
                                   },
                                   [](nid_t) { return true; }, EditCountParams());
    CHECK(edits.empty());
}

}
}
