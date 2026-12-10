/// \file unittest/chain_component_clusters.cpp
///
/// Unit tests for how the seed clusterer treats a multicomponent chain at the
/// top level of the snarl tree.
///
/// A snarl that no walk crosses from its start to its end splits its chain
/// into chain components, and prefix sums restart at 0 in each component. No
/// walk connects seeds in different components of a top-level chain, so the
/// clusterer must never put them in one cluster, however close their prefix
/// sums are. Each test works out the clusters it expects from minimum
/// distances in the distance index, as well as by hand where the graph is
/// small.

#include <algorithm>
#include <limits>
#include <random>
#include <set>
#include <vector>

#include <bdsg/hash_graph.hpp>
#include <structures/union_find.hpp>

#include "../../src/unittest/catch.hpp"
#include "../../src/integrated_snarl_finder.hpp"
#include "../../src/snarl_distance_index.hpp"
#include "../../src/snarl_seed_clusterer.hpp"

namespace vg {
namespace unittest {

using namespace std;

namespace {

using Seed = SnarlDistanceIndexClusterer::Seed;
using Cluster = SnarlDistanceIndexClusterer::Cluster;

/// A partition of seed numbers into clusters, comparable with ==.
using Partition = set<set<size_t>>;

/// Make one seed at each position, with its zipcode filled in.
vector<Seed> make_seeds(const SnarlDistanceIndex& distance_index, const vector<pos_t>& positions) {
    vector<Seed> seeds;
    for (const pos_t& pos : positions) {
        ZipCode zipcode;
        zipcode.fill_in_zipcode_from_pos(distance_index, pos);
        zipcode.fill_in_full_decoder();
        seeds.push_back({pos, 0, zipcode});
    }
    return seeds;
}

/// Make the seeds of a pair of reads.
vector<vector<Seed>> make_paired_seeds(const SnarlDistanceIndex& distance_index, const vector<vector<pos_t>>& positions) {
    vector<vector<Seed>> seeds;
    for (const vector<pos_t>& read_positions : positions) {
        seeds.push_back(make_seeds(distance_index, read_positions));
    }
    return seeds;
}

/// Return the clusters that the clusterer should make of these positions:
/// two positions share a cluster when a sequence of the positions joins
/// them, each within limit of the next by minimum distance, in either
/// orientation.
Partition expected_clusters(const SnarlDistanceIndex& distance_index, const HandleGraph& graph,
                            const vector<pos_t>& positions, size_t limit) {
    structures::UnionFind groups(positions.size(), false);
    for (size_t i = 0; i < positions.size(); i++) {
        for (size_t j = i + 1; j < positions.size(); j++) {
            const pos_t& a = positions[i];
            const pos_t& b = positions[j];
            size_t distance = distance_index.minimum_distance(id(a), is_rev(a), offset(a),
                                                              id(b), is_rev(b), offset(b), true, &graph);
            if (distance <= limit) {
                groups.union_groups(i, j);
            }
        }
    }
    Partition partition;
    for (const vector<size_t>& group : groups.all_groups()) {
        partition.emplace(group.begin(), group.end());
    }
    return partition;
}

/// Return the seeds of each cluster.
Partition partition_of(const vector<Cluster>& clusters) {
    Partition partition;
    for (const Cluster& cluster : clusters) {
        partition.emplace(cluster.seeds.begin(), cluster.seeds.end());
    }
    return partition;
}

/// Return the fragment clusters of a pair of reads, numbering read 1's seeds
/// after read 0's.
Partition fragment_partition_of(const vector<vector<Cluster>>& clusters, size_t read_0_seed_count) {
    vector<set<size_t>> by_fragment;
    for (size_t read = 0; read < clusters.size(); read++) {
        for (const Cluster& cluster : clusters[read]) {
            if (cluster.fragment >= by_fragment.size()) {
                by_fragment.resize(cluster.fragment + 1);
            }
            for (size_t seed : cluster.seeds) {
                by_fragment[cluster.fragment].insert(read == 0 ? seed : seed + read_0_seed_count);
            }
        }
    }
    return Partition(by_fragment.begin(), by_fragment.end());
}

/// Cluster a pair of reads and check their read clusters and fragment
/// clusters against the minimum distances.
void check_paired_clusters(const SnarlDistanceIndexClusterer& clusterer, const SnarlDistanceIndex& distance_index,
                           const HandleGraph& graph, const vector<vector<pos_t>>& positions,
                           size_t read_limit, size_t fragment_limit) {
    vector<vector<Cluster>> clusters = clusterer.cluster_seeds(make_paired_seeds(distance_index, positions),
                                                               read_limit, fragment_limit);
    REQUIRE(clusters.size() == 2);
    for (size_t read = 0; read < 2; read++) {
        REQUIRE(partition_of(clusters[read]) == expected_clusters(distance_index, graph, positions[read], read_limit));
    }
    vector<pos_t> all_positions = positions[0];
    all_positions.insert(all_positions.end(), positions[1].begin(), positions[1].end());
    REQUIRE(fragment_partition_of(clusters, positions[0].size())
            == expected_clusters(distance_index, graph, all_positions, fragment_limit));
}

}

TEST_CASE("Seeds in different components of a top-level chain are not clustered", "[cluster][chain_component]") {
    // The chain is 10 -> 1 -> 3 -> 4. Between 1 and 3 is a snarl holding
    // node 2, whose left side has edges to the right side of 1 and to the left
    // side of 3, and whose right side is a dead end. A walk into 2 from either
    // side can only leave by the dead end, so no walk crosses the snarl from 1
    // to 3, and the snarl splits the chain into two chain components.
    bdsg::HashGraph graph;
    handle_t n10 = graph.create_handle("GCAT", 10);
    handle_t n1 = graph.create_handle("A", 1);
    handle_t n2 = graph.create_handle("GG", 2);
    handle_t n3 = graph.create_handle("T", 3);
    handle_t n4 = graph.create_handle("CCCC", 4);
    graph.create_edge(n10, n1);
    graph.create_edge(n1, n2);
    graph.create_edge(graph.flip(n2), n3);
    graph.create_edge(n3, n4);

    IntegratedSnarlFinder snarl_finder(graph);
    SnarlDistanceIndex distance_index;
    fill_in_distance_index(&distance_index, &graph, &snarl_finder);
    SnarlDistanceIndexClusterer clusterer(distance_index, &graph);

    // The tests below rely on this snarl decomposition.
    net_handle_t chain = distance_index.get_parent(distance_index.get_node_net_handle(10));
    REQUIRE(distance_index.is_chain(chain));
    REQUIRE(distance_index.is_root(distance_index.get_parent(chain)));
    REQUIRE(distance_index.get_parent(distance_index.get_node_net_handle(3)) == chain);
    REQUIRE(distance_index.get_chain_component(distance_index.get_node_net_handle(10))
            != distance_index.get_chain_component(distance_index.get_node_net_handle(3)));
    REQUIRE(distance_index.minimum_distance(10, false, 0, 3, false, 0, true, &graph)
            == std::numeric_limits<size_t>::max());

    SECTION("Seeds at the starts of the two components are apart") {
        // Both seeds have prefix sum 0 in their own component.
        vector<pos_t> positions {make_pos_t(10, false, 0), make_pos_t(3, false, 0)};
        vector<Cluster> clusters = clusterer.cluster_seeds(make_seeds(distance_index, positions), 5);
        REQUIRE(clusters.size() == 2);
        REQUIRE(partition_of(clusters) == expected_clusters(distance_index, graph, positions, 5));
    }

    SECTION("Seeds in one component are together") {
        vector<pos_t> positions {make_pos_t(3, false, 0), make_pos_t(4, false, 2)};
        vector<Cluster> clusters = clusterer.cluster_seeds(make_seeds(distance_index, positions), 5);
        REQUIRE(clusters.size() == 1);
        REQUIRE(partition_of(clusters) == expected_clusters(distance_index, graph, positions, 5));
    }

    SECTION("Seeds on both sides of the split, each component holding two") {
        vector<pos_t> positions {make_pos_t(10, false, 0), make_pos_t(1, false, 0),
                                 make_pos_t(3, false, 0), make_pos_t(4, true, 1)};
        vector<Cluster> clusters = clusterer.cluster_seeds(make_seeds(distance_index, positions), 5);
        REQUIRE(partition_of(clusters) == Partition{{0, 1}, {2, 3}});
        REQUIRE(partition_of(clusters) == expected_clusters(distance_index, graph, positions, 5));
    }

    SECTION("Paired reads in different components are in different fragments") {
        vector<vector<pos_t>> positions {{make_pos_t(10, false, 0)}, {make_pos_t(3, false, 0)}};
        vector<vector<Cluster>> clusters = clusterer.cluster_seeds(make_paired_seeds(distance_index, positions), 5, 10);
        REQUIRE(clusters[0].size() == 1);
        REQUIRE(clusters[1].size() == 1);
        REQUIRE(clusters[0][0].fragment != clusters[1][0].fragment);
        check_paired_clusters(clusterer, distance_index, graph, positions, 5, 10);
    }

    SECTION("Paired reads with seeds in both components") {
        vector<vector<pos_t>> positions {{make_pos_t(10, false, 0), make_pos_t(3, false, 0)},
                                         {make_pos_t(1, false, 0), make_pos_t(4, false, 0)}};
        check_paired_clusters(clusterer, distance_index, graph, positions, 3, 10);
    }

    SECTION("A seed in the snarl joins only the component it can reach within the limit") {
        // A seed on node 2 is a child of the snarl, so the chain is clustered
        // child by child rather than as a run of seeds. The seed on node 2
        // is 1 base from the seed on node 3 and 5 bases from the seed on
        // node 10.
        vector<pos_t> positions {make_pos_t(10, false, 0), make_pos_t(2, false, 0), make_pos_t(3, false, 0)};
        vector<Cluster> clusters = clusterer.cluster_seeds(make_seeds(distance_index, positions), 3);
        REQUIRE(partition_of(clusters) == Partition{{0}, {1, 2}});
        REQUIRE(partition_of(clusters) == expected_clusters(distance_index, graph, positions, 3));
    }

    SECTION("A seed in the snarl can join both components") {
        // Distances only need to chain: 10 to 2, and 2 to 3, are each
        // within the limit, though no walk goes from 10 to 3.
        vector<pos_t> positions {make_pos_t(10, false, 0), make_pos_t(2, false, 0), make_pos_t(3, false, 0)};
        vector<Cluster> clusters = clusterer.cluster_seeds(make_seeds(distance_index, positions), 10);
        REQUIRE(clusters.size() == 1);
        REQUIRE(partition_of(clusters) == expected_clusters(distance_index, graph, positions, 10));
    }
}

TEST_CASE("Clusters on random top-level chains with several components match minimum distances",
          "[cluster][chain_component]") {
    std::mt19937 generator(5150);
    size_t tested_graphs = 0;
    for (size_t graph_number = 0; graph_number < 100; graph_number++) {
        // Build a chain of backbone nodes. Between consecutive backbone nodes
        // put an edge, a bubble of two nodes, or a dead-end node that splits
        // the chain into components as node 2 does in the test above.
        bdsg::HashGraph graph;
        vector<handle_t> backbone;
        vector<handle_t> all_nodes;
        size_t backbone_size = std::uniform_int_distribution<size_t>(3, 12)(generator);
        std::uniform_int_distribution<size_t> node_length(1, 8);
        auto make_node = [&]() {
            handle_t node = graph.create_handle(string(node_length(generator), 'A'));
            all_nodes.push_back(node);
            return node;
        };
        backbone.push_back(make_node());
        for (size_t i = 1; i < backbone_size; i++) {
            handle_t next = make_node();
            switch (std::uniform_int_distribution<int>(0, 2)(generator)) {
            case 0:
                graph.create_edge(backbone.back(), next);
                break;
            case 1:
                for (int allele = 0; allele < 2; allele++) {
                    handle_t middle = make_node();
                    graph.create_edge(backbone.back(), middle);
                    graph.create_edge(middle, next);
                }
                break;
            default:
                handle_t dead_end = make_node();
                graph.create_edge(backbone.back(), dead_end);
                graph.create_edge(graph.flip(dead_end), next);
                break;
            }
            backbone.push_back(next);
        }

        IntegratedSnarlFinder snarl_finder(graph);
        SnarlDistanceIndex distance_index;
        fill_in_distance_index(&distance_index, &graph, &snarl_finder);
        SnarlDistanceIndexClusterer clusterer(distance_index, &graph);

        // Test only graphs whose backbone is one top-level chain that does
        // not loop. The snarl finder sometimes makes a bubble's two alleles
        // into a looping top-level chain instead.
        net_handle_t chain = distance_index.get_parent(distance_index.get_node_net_handle(graph.get_id(backbone.front())));
        if (!distance_index.is_chain(chain) || !distance_index.is_root(distance_index.get_parent(chain))
            || distance_index.is_looping_chain(chain)
            || distance_index.get_parent(distance_index.get_node_net_handle(graph.get_id(backbone.back()))) != chain) {
            continue;
        }
        tested_graphs++;

        for (size_t seed_set = 0; seed_set < 10; seed_set++) {
            // Put most seeds on the backbone, so that many chains hold only
            // seeds on their own nodes.
            vector<vector<pos_t>> positions(2);
            for (auto& read_positions : positions) {
                size_t seed_count = std::uniform_int_distribution<size_t>(1, 8)(generator);
                for (size_t i = 0; i < seed_count; i++) {
                    const vector<handle_t>& pool = std::uniform_int_distribution<int>(0, 3)(generator) == 0
                                                   ? all_nodes : backbone;
                    handle_t node = pool[std::uniform_int_distribution<size_t>(0, pool.size() - 1)(generator)];
                    size_t length = graph.get_length(node);
                    read_positions.push_back(make_pos_t(graph.get_id(node),
                                                        std::uniform_int_distribution<int>(0, 1)(generator) == 1,
                                                        std::uniform_int_distribution<size_t>(0, length - 1)(generator)));
                }
            }
            size_t read_limit = std::uniform_int_distribution<size_t>(2, 12)(generator);
            size_t fragment_limit = read_limit + std::uniform_int_distribution<size_t>(0, 15)(generator);

            vector<Cluster> clusters = clusterer.cluster_seeds(make_seeds(distance_index, positions[0]), read_limit);
            REQUIRE(partition_of(clusters) == expected_clusters(distance_index, graph, positions[0], read_limit));

            check_paired_clusters(clusterer, distance_index, graph, positions, read_limit, fragment_limit);
        }
    }
    REQUIRE(tested_graphs >= 50);
}

}
}
