/// \file candidate_finder.cpp
///
/// Unit tests for CandidateFinder, which finds the reference path and the walks of a site.

#include "../../src/unittest/catch.hpp"
#include "../../src/traversal_support.hpp"
#include "../candidate_finder.hpp"
#include "support/positioned_nested_graph.hpp"

#include <algorithm>
#include <limits>
#include <vector>

namespace vg {
namespace unittest {

using namespace vg::multipass;

namespace {

/// The nested fixture graph with "ref" along every node but 6, "alt" through node 6 and
/// "del" along the edge from 1 to 8, and a finder of candidates on "ref".
struct Candidates {
    PositionedNestedGraph fixture{{{"alt", {1, 2, 6, 7, 8}}, {"del", {1, 8}}}};
    PathTraversalFinder walk_finder{fixture.graph};
    const ReferencePathTable ref_paths{{"ref"}, {0}, {2}};
    CandidateFinder finder = with_lengths(0, std::numeric_limits<size_t>::max());

    /// Make a finder that skips sites whose longest walk is shorter than `least` or longer than
    /// `most`.
    CandidateFinder with_lengths(size_t least, size_t most) {
        return {fixture.graph, walk_finder, ref_paths, make_pair(least, most)};
    }

    handle_t at(nid_t id, bool reverse = false) const { return fixture.nested.handle(id, reverse); }
};

}

TEST_CASE("A site's candidates are the walks through it, with the reference's marked",
          "[candidate_finder]") {
    Candidates graph;
    CandidateFinder::WalkSite site;
    REQUIRE(graph.finder.find(graph.at(1), graph.at(8), "", {0, 0}, nullptr, false, site));
    REQUIRE(site.walks.size() == 3);
    // If these failed, the record's REF would not be the reference's bases, or its POS be wrong.
    REQUIRE(site.ref_path_name == "ref");
    REQUIRE(!site.use_parent_interval);
    REQUIRE(site.ref_trav_idx >= 0);
    REQUIRE(site.walks[(size_t)site.ref_trav_idx] == graph.fixture.walk(graph.fixture.ref_nodes));

    // If these failed, a site the decomposition gives backward would be called against the
    // reference's strand.
    CandidateFinder::WalkSite turned;
    REQUIRE(graph.finder.find(graph.at(7, true), graph.at(2, true), "", {0, 0}, nullptr, false,
                              turned));
    REQUIRE(turned.start == graph.at(2));
    REQUIRE(turned.end == graph.at(7));
    REQUIRE(turned.walks[(size_t)turned.ref_trav_idx] == graph.fixture.walk({2, 3, 4, 5, 7}));
}

TEST_CASE("A site on no reference path takes its parent's, and only where that is allowed",
          "[candidate_finder]") {
    Candidates graph;
    // Only "alt" is usable as the reference, and it does not visit nodes 3 and 5.
    const ReferencePathTable alt_only({"alt"}, {0}, {2});
    const CandidateFinder finder(graph.fixture.graph, graph.walk_finder, alt_only,
                                 make_pair((size_t)0, std::numeric_limits<size_t>::max()));
    CandidateFinder::WalkSite site;
    // If this failed, a site with no position would be given a record.
    REQUIRE(!finder.find(graph.at(3), graph.at(5), "alt", {3, 9}, nullptr, false, site));
    // Nor can it take the path of a parent that has none.
    REQUIRE(!finder.find(graph.at(3), graph.at(5), "", {3, 9}, nullptr, true, site));

    // If these failed, off-reference nested calling would lose the site.
    CandidateFinder::WalkSite placed;
    REQUIRE(finder.find(graph.at(3), graph.at(5), "alt", {3, 9}, nullptr, true, placed));
    REQUIRE(placed.use_parent_interval);
    REQUIRE(placed.ref_path_name == "alt");
    REQUIRE(get<0>(placed.ref_interval) == 3);
    REQUIRE(get<1>(placed.ref_interval) == 9);
}

TEST_CASE("A site of one node, or outside the size limits, has no candidates",
          "[candidate_finder]") {
    Candidates graph;
    CandidateFinder::WalkSite site;
    REQUIRE(!graph.finder.find(graph.at(4), graph.at(4), "", {0, 0}, nullptr, false, site));

    // If these failed, one giant site could take the run's time and memory.
    REQUIRE(!graph.with_lengths(0, 1).find(graph.at(1), graph.at(8), "", {0, 0}, nullptr, false,
                                           site));
    REQUIRE(!graph.with_lengths(1000, 2000).find(graph.at(1), graph.at(8), "", {0, 0}, nullptr,
                                                 false, site));
    graph.finder.set_max_snarl_edges(3);
    REQUIRE(!graph.finder.find(graph.at(1), graph.at(8), "", {0, 0}, nullptr, false, site));
    // The site 3 to 5 has 3 edges, which is not more than the limit.
    REQUIRE(graph.finder.find(graph.at(3), graph.at(5), "", {0, 0}, nullptr, false, site));
    // If this failed, zero, which turns the limit off, would skip every site.
    graph.finder.set_max_snarl_edges(0);
    REQUIRE(graph.finder.find(graph.at(1), graph.at(8), "", {0, 0}, nullptr, false, site));
}

TEST_CASE("A parent walk gives its child's walks only if it visits both ends of the child",
          "[candidate_finder]") {
    Candidates graph;
    // If these failed, top-down calling would give a deleted child the alleles of its site.
    const vector<nid_t> through{1, 2, 6, 7, 8};
    REQUIRE(graph.finder.find_child_walk_set(graph.fixture.walk(through), graph.at(2), graph.at(7))
                .size()
            == 2);
    REQUIRE(graph.finder.find_child_walk_set(graph.fixture.walk({1, 8}), graph.at(2), graph.at(7))
                .empty());
    // This walk visits neither end of the inner site, whose ends node 6 goes round.
    REQUIRE(graph.finder.find_child_walk_set(graph.fixture.walk(through), graph.at(3), graph.at(5))
                .empty());
}

}
}
