/// \file distance_query_shortcuts.cpp
///
/// Unit tests for the parts of SnarlDistanceIndex::minimum_distance() that
/// skip work: the search for the lowest common ancestor, and the two early
/// ends of the climb up the snarl tree. The climb ends once no higher ancestor
/// can give a smaller distance, or when only the root is left and the root
/// connects the current ancestor to nothing.
///
/// A query that records a traceback does not end the climb early, so
/// comparing it with one that does tests the early ends. The skips of
/// distance_in_parent() queries and the new lowest common ancestor search run
/// in both forms; the independent check of those is the test
/// [snarl_distance_random] in src/unittest/snarl_distance_index.cpp, which
/// compares queries without a traceback with Dijkstra's algorithm.
///
/// Three small graphs with distances worked out by hand give wrong answers if
/// either early end fires too soon: an early end one base too early, a root
/// check that tests only some of the ways back into the current ancestor, and
/// a root check that does not first make sure that only the root is left.

#include <limits>
#include <random>
#include <string>
#include <tuple>
#include <unordered_set>
#include <vector>

#include <bdsg/hash_graph.hpp>

#include "catch.hpp"
#include "support/random_graph.hpp"
#include "support/randomness.hpp"
#include "support/randomly_flipped_nodes.hpp"
#include "support/snarl_decomposition_fuzzer.hpp"
#include "../snarl_distance_index.hpp"
#include "../integrated_snarl_finder.hpp"
#include "../vg.hpp"

namespace vg {
namespace unittest {

/// Find the lowest common ancestor of two net handles by collecting every
/// ancestor of the first in a set, and the root above each.
static pair<net_handle_t, bool> lowest_common_ancestor_by_set(const SnarlDistanceIndex& index,
                                                              const net_handle_t& net1,
                                                              const net_handle_t& net2) {
    net_handle_t parent1 = net1;
    std::unordered_set<net_handle_t> ancestors1;
    while (!index.is_root(parent1)) {
        ancestors1.insert(index.canonical(parent1));
        parent1 = index.get_parent(parent1);
    }
    net_handle_t parent2 = net2;
    while (ancestors1.count(index.canonical(parent2)) == 0 && !index.is_root(parent2)) {
        parent2 = index.get_parent(parent2);
    }
    // Two positions under the root are connected if both roots are the
    // same, which the index checks by their parent records; compare the
    // handles here, and the connectivity flag through minimum_distance().
    return make_pair(index.canonical(parent2), !(index.is_root(parent1) && index.is_root(parent2)));
}

/// Build a random graph of several connected components, with some nodes and
/// chains flipped, and its distance index.
static void make_random_indexed_graph(std::default_random_engine& generator,
                                      bdsg::HashGraph& graph, SnarlDistanceIndex& distance_index) {
    std::uniform_int_distribution<size_t> component_count_dist(1, 3);
    std::uniform_int_distribution<int64_t> bases_dist(50, 500);
    std::vector<int64_t> component_bases;
    int64_t total_bases = 0;
    for (size_t i = component_count_dist(generator); i > 0; i--) {
        component_bases.push_back(bases_dist(generator));
        total_bases += component_bases.back();
    }
    std::uniform_int_distribution<int64_t> variant_bases_dist(1, std::max<int64_t>(1, total_bases / 20));
    std::uniform_int_distribution<int64_t> variant_count_dist(1, std::max<int64_t>(1, total_bases / 20));
    VG base_graph;
    random_graph(component_bases, variant_bases_dist(generator), variant_count_dist(generator), &base_graph);

    std::uniform_real_distribution<double> flip_dist(0.0, 1.0);
    graph = randomly_flipped_nodes(base_graph, flip_dist(generator), generator);
    IntegratedSnarlFinder base_finder(graph);
    SnarlDecompositionFuzzer finder(&graph, &base_finder, flip_dist(generator), generator);
    std::uniform_int_distribution<size_t> snarl_size_limit_dist(2, 500);
    fill_in_distance_index(&distance_index, &graph, &finder, snarl_size_limit_dist(generator));
}

TEST_CASE("Minimum distance without a traceback matches the full climb of the snarl tree on random graphs",
          "[snarl_distance][distance_query_shortcuts]") {
    std::default_random_engine generator(test_seed_source());
    for (size_t repeat = 0; repeat < 100; repeat++) {
        bdsg::HashGraph graph;
        SnarlDistanceIndex distance_index;
        make_random_indexed_graph(generator, graph, distance_index);

        std::vector<handle_t> handles;
        graph.for_each_handle([&](const handle_t& handle) {
            handles.push_back(handle);
        });
        std::uniform_int_distribution<size_t> handle_dist(0, handles.size() - 1);
        std::bernoulli_distribution coin(0.5);

        for (size_t query = 0; query < 200; query++) {
            handle_t handle1 = handles[handle_dist(generator)];
            handle_t handle2 = handles[handle_dist(generator)];
            nid_t id1 = graph.get_id(handle1);
            nid_t id2 = graph.get_id(handle2);
            std::uniform_int_distribution<size_t> offset_dist1(0, graph.get_length(handle1) - 1);
            std::uniform_int_distribution<size_t> offset_dist2(0, graph.get_length(handle2) - 1);
            size_t offset1 = offset_dist1(generator);
            size_t offset2 = offset_dist2(generator);
            bool rev1 = coin(generator);
            bool rev2 = coin(generator);

            net_handle_t net1 = distance_index.get_node_net_handle(id1);
            net_handle_t net2 = distance_index.get_node_net_handle(id2);
            pair<net_handle_t, bool> expected_ancestor = lowest_common_ancestor_by_set(distance_index, net1, net2);
            pair<net_handle_t, bool> found_ancestor = distance_index.lowest_common_ancestor(net1, net2);
            REQUIRE(found_ancestor.first == expected_ancestor.first);
            if (expected_ancestor.second) {
                // The flag is false only if both walks reach the root. The
                // index then also compares the handles' root records, which
                // this does not, so the test checks the flag only when it is
                // true.
                REQUIRE(found_ancestor.second);
            }

            for (bool unoriented : {false, true}) {
                pair<vector<tuple<net_handle_t, int32_t, int32_t>>, vector<tuple<net_handle_t, int32_t, int32_t>>> traceback;
                size_t full_climb = distance_index.minimum_distance(id1, rev1, offset1, id2, rev2, offset2,
                                                                    unoriented, &graph, &traceback);
                size_t with_shortcuts = distance_index.minimum_distance(id1, rev1, offset1, id2, rev2, offset2,
                                                                        unoriented, &graph);
                REQUIRE(with_shortcuts == full_climb);
            }
        }
    }
}

/// A query and the minimum distance worked out by hand for it.
struct HandWorkedDistance {
    nid_t id1;
    bool rev1;
    size_t offset1;
    nid_t id2;
    bool rev2;
    size_t offset2;
    bool unoriented;
    size_t distance;
};

/// Make a graph from node sequences, numbered from 1, and edges, each given as
/// the two handles it joins: (node ID, is reverse) for the handle the edge
/// leaves and for the handle it enters.
static void make_graph(bdsg::HashGraph& graph, const std::vector<std::string>& sequences,
                       const std::vector<std::tuple<nid_t, bool, nid_t, bool>>& edges) {
    for (size_t i = 0; i < sequences.size(); i++) {
        graph.create_handle(sequences[i], i + 1);
    }
    for (const auto& edge : edges) {
        graph.create_edge(graph.get_handle(std::get<0>(edge), std::get<1>(edge)),
                          graph.get_handle(std::get<2>(edge), std::get<3>(edge)));
    }
}

/// Index the graph with the given limit on the size of a snarl, and require
/// that each query, with and without a traceback, gives the distance worked
/// out by hand.
static void require_hand_worked_distances(const bdsg::HashGraph& graph, size_t snarl_size_limit,
                                          const std::vector<HandWorkedDistance>& queries) {
    IntegratedSnarlFinder finder(graph);
    SnarlDistanceIndex distance_index;
    fill_in_distance_index(&distance_index, &graph, &finder, snarl_size_limit);
    for (const HandWorkedDistance& query : queries) {
        INFO("from " << query.id1 << (query.rev1 ? "-" : "+") << ":" << query.offset1
             << " to " << query.id2 << (query.rev2 ? "-" : "+") << ":" << query.offset2
             << (query.unoriented ? ", unoriented" : ", oriented"));
        size_t with_shortcuts = distance_index.minimum_distance(query.id1, query.rev1, query.offset1,
                                                                query.id2, query.rev2, query.offset2,
                                                                query.unoriented, &graph);
        REQUIRE(with_shortcuts == query.distance);
        pair<vector<tuple<net_handle_t, int32_t, int32_t>>, vector<tuple<net_handle_t, int32_t, int32_t>>> traceback;
        size_t full_climb = distance_index.minimum_distance(query.id1, query.rev1, query.offset1,
                                                            query.id2, query.rev2, query.offset2,
                                                            query.unoriented, &graph, &traceback);
        REQUIRE(full_climb == query.distance);
    }
}

TEST_CASE("Minimum distance matches distances worked out by hand where an early end of the climb would go wrong",
          "[snarl_distance][distance_query_shortcuts]") {

    SECTION("A node with an edge from its end to its start") {
        // 1 (3 bp) with an edge from its end back to its start; 2 and 3 hang
        // off the start of 1. The shortest way from the last base of 1 to its
        // first goes through that edge, one base long. An early end that
        // fires when the bound is one more than the distance found misses it.
        bdsg::HashGraph graph;
        make_graph(graph, {"TCG", "TT", "TT"}, {
            {1, false, 1, false},
            {1, false, 2, false},
            {1, true, 2, true},
            {1, true, 3, false},
            {1, true, 3, true}
        });
        require_hand_worked_distances(graph, 2, {
            // From the last base of 1 through the edge to its first base.
            {1, false, 0, 1, false, 2, true, 1},
            {1, false, 2, 1, false, 0, false, 1},
            // Forward within the node.
            {1, false, 0, 1, false, 2, false, 2}
        });
    }

    SECTION("A node with an edge from its end to its start, at the top level of the snarl tree") {
        // 1 (2 bp) -> 3 (2 bp) or 4 (4 bp); the start of 2 (1 bp) joins the
        // ends of 3 and 4; an edge from the end of 1 to its start, and one
        // from the end of 4 to its start. The way back to an earlier base of
        // 4 is its own edge, which leaves 4 at one end and enters it at the
        // other. The root check must ask about that way, not only about ways
        // that leave and enter at the same end.
        bdsg::HashGraph graph;
        make_graph(graph, {"TC", "G", "CT", "ATTA"}, {
            {1, false, 1, false},
            {1, false, 3, false},
            {1, false, 4, false},
            {2, true, 3, true},
            {2, true, 4, true},
            {4, false, 4, false}
        });
        require_hand_worked_distances(graph, 50000, {
            // The last two bases of 4, then through its edge to its first base.
            {4, false, 2, 4, false, 0, false, 2},
            {4, false, 3, 4, false, 0, false, 1}
        });
    }

    SECTION("A node that a walk leaves and enters again in the other orientation") {
        // 3 (3 bp) is read forward, then back in reverse, through 4 (3 bp),
        // 1 (4 bp), 2 (2 bp) and 5 (2 bp): 3+ 4+ 1+ 2+ 5+ 3-. With a snarl
        // size limit of 5, the climb reaches an ancestor whose parent
        // connects it to nothing, but a higher ancestor holds this walk.
        // So the root check must end the climb only when that parent is the
        // root.
        bdsg::HashGraph graph;
        make_graph(graph, {"AATA", "GG", "CAA", "GAG", "CC"}, {
            {1, false, 2, false},
            {1, true, 4, true},
            {2, false, 2, false},
            {2, false, 3, false},
            {2, false, 5, false},
            {3, false, 4, false},
            {3, false, 5, true},
            {3, true, 5, true}
        });
        require_hand_worked_distances(graph, 5, {
            // All of 3, then 4, 1, 2 and 5, then the first base of 3 in reverse.
            {3, false, 0, 3, true, 0, false, 3 + 3 + 4 + 2 + 2},
            // The last two bases of 3, then 4, 1 and 2, back into the start of 3.
            {3, false, 1, 3, false, 0, false, 2 + 3 + 4 + 2}
        });
    }
}

}
}
