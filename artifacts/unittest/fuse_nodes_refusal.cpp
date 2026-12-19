/// \file fuse_nodes_refusal.cpp
///
/// Unit tests for fuse_nodes refusing to fuse nodes it cannot.

#include "../../src/unittest/catch.hpp"
#include "../../src/algorithms/fuse_nodes.hpp"

#include <bdsg/hash_graph.hpp>

namespace vg {
namespace unittest {

TEST_CASE("fuse_nodes throws and leaves the graph unchanged when an edge would be dropped", "[fuse_nodes][algorithms]") {
    bdsg::HashGraph graph;
    handle_t left = graph.create_handle("AAA");
    handle_t right = graph.create_handle("CC");
    handle_t other = graph.create_handle("GGGG");
    // Fusing would drop this edge off the right side of left.
    graph.create_edge(left, other);
    REQUIRE_THROWS_AS(algorithms::fuse_nodes(&graph, left, right), std::invalid_argument);
    REQUIRE(graph.get_node_count() == 3);
    REQUIRE(graph.get_edge_count() == 1);
    REQUIRE(graph.has_edge(left, other));
}

}
}
