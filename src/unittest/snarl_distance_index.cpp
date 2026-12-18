//
//  snarl_distance_index.cpp
//
//  Unit tests for SnarlDistanceIndex and related functions
//
//TODO: Tips at the end of the top-level chain?

#include <stdio.h>
#include <iostream>
#include <sstream>
#include <set>
#include <algorithm>
#include <vector>
#include "../io/json2graph.hpp"
#include <bdsg/hash_graph.hpp>
#include "catch.hpp"
#include "support/random_graph.hpp"
#include "support/randomness.hpp"
#include "support/randomly_flipped_nodes.hpp"
#include "support/snarl_decomposition_fuzzer.hpp"
#include "support/decomposition_lineup.hpp"
#include "../snarl_distance_index.hpp"
#include "../integrated_snarl_finder.hpp"
#include "../genotypekit.hpp"
#include "../traversal_finder.hpp"
#include "../io/save_handle_graph.hpp"
#include <vg/io/protobuf_emitter.hpp>
#include <vg/io/vpkg.hpp>
#include "xg.hpp"
#include <handlegraph/algorithms/weakly_connected_components.hpp>
#include <handlegraph/algorithms/find_shortest_paths.hpp>

//#define debug

namespace vg {
    namespace unittest {

    // TODO: Having *any* operator<< overloads in vg::unittest seems to hide
    // the ones that are just in vg, somehow.
    using vg::operator<<;

    /**
     * Key an adjacency between two traversals the same way from either
     * direction.
     *
     * Traversal right following traversal left is the same adjacency as
     * flip(left) following flip(right). The key is the smaller of these two
     * pairs. One graph edge can make several adjacencies, one for each
     * realizable traversal it leads into.
     */
    static pair<uint64_t, uint64_t> adjacency_key(const SnarlDistanceIndex& index, const net_handle_t& left,
                                                  const net_handle_t& right) {
        return std::min(make_pair(as_integer(left), as_integer(right)),
                        make_pair(as_integer(index.flip(right)), as_integer(index.flip(left))));
    }


    static pair<unordered_set<Node*>, unordered_set<Edge*> > pb_contents(
        VG& graph, const pair<unordered_set<id_t>, unordered_set<edge_t> >& contents) {
        pair<unordered_set<Node*>, unordered_set<Edge*> > ret;
        for (id_t node_id : contents.first) {
            ret.first.insert(graph.get_node(node_id));
        }
        for (const edge_t& edge_handle : contents.second) {
            Edge* edge = graph.get_edge(NodeTraversal(graph.get_node(graph.get_id(edge_handle.first)),
                                                      graph.get_is_reverse(edge_handle.first)),
                                        NodeTraversal(graph.get_node(graph.get_id(edge_handle.second)),
                                                      graph.get_is_reverse(edge_handle.second)));
            ret.second.insert(edge);
        }
        return ret;
    }

    
    /*
        TEST_CASE( "Load",
                  "[load]" ) {
            SnarlDistanceIndex distance_index;
            distance_index.deserialize("/private/groups/patenlab/xhchang/graphs/hprc_1.1_d9/hprc-v1.1-mc-chm13.d9.dist");


            auto graph = vg::io::VPKG::load_one<HandleGraph>("/private/groups/patenlab/xhchang/graphs/hprc_1.1_d9/hprc-v1.1-mc-chm13.d9.gbz");

            net_handle_t n = distance_index.get_node_net_handle(3604315);
            net_handle_t snarl;
            while (!distance_index.is_root(n)) {
                cerr << distance_index.net_handle_as_string(n) << " " << distance_index.minimum_length(n);
                if (distance_index.is_snarl(n) && ! distance_index.is_dag(n)) {
                    cerr << "CYCLIC";
                    snarl = n;
                }
                cerr << endl;
                n = distance_index.get_parent(n);
            }

            distance_index.for_each_child(snarl, [&](const net_handle_t child) {
                cerr << "SNARL CHILD: "<< distance_index.net_handle_as_string(child) 
                     << " " << distance_index.minimum_length(child) << endl;
                cerr << "FD:" << endl;
                distance_index.follow_net_edges(child,  graph.get(), false, [&](net_handle_t next) {
                    cerr << "\t" << distance_index.net_handle_as_string(next) << endl;
                });
                cerr << "BK: " << endl;
                distance_index.follow_net_edges(child,  graph.get(), true, [&](net_handle_t next) {
                    cerr << "\t" << distance_index.net_handle_as_string(next) << endl;
                });
            });
            net_handle_t sentinel = distance_index.get_bound(snarl, false, true);
            cerr << "from start sentinel:" << endl;
            distance_index.follow_net_edges(sentinel,  graph.get(), false, [&](net_handle_t next) {
                cerr << "\t" << distance_index.net_handle_as_string(next) << endl;
            });
            cerr << "DISTANCE START START" << distance_index.distance_in_snarl(snarl, 0, false, 0, false) << endl;
            sentinel = distance_index.get_bound(snarl, true, true);
            cerr << "from end sentinel:" << endl;
            distance_index.follow_net_edges(sentinel,  graph.get(), false, [&](net_handle_t next) {
                cerr << "\t" << distance_index.net_handle_as_string(next) << endl;
            });
            cerr << "DISTANCE END END" << distance_index.distance_in_snarl(snarl, 1, false, 1, false) << endl;
            
        }
        */
        
        TEST_CASE( "Build a snarl distance index for a graph with one node",
                  "[snarl_distance]" ) {
        
        
            VG graph;
                
            Node* n1 = graph.create_node("GCAAACAGATT");

            IntegratedSnarlFinder snarl_finder(graph); 
            SnarlDistanceIndex distance_index;
            fill_in_distance_index(&distance_index, &graph, &snarl_finder);
            SECTION("Traverse the snarl decomposition") {
                bool found_start = false;
                bool found_end = false;
                snarl_finder.traverse_decomposition(
                [&](handle_t chain_start_handle) {
                    REQUIRE(graph.get_id(chain_start_handle) == 1);
                    found_start = true;
                },[&](handle_t chain_end_handle) {
                    REQUIRE(graph.get_id(chain_end_handle) == 1);
                    found_end = true;
                }, [&](handle_t snarl_start_handle) {
                }, [&](handle_t snarl_end_handle) {
                });
                REQUIRE(found_start);
                REQUIRE(found_end);
            }
            SECTION("Traverse the graph") {
                net_handle_t root_handle = distance_index.get_root();
                net_handle_t child_handle;
                size_t root_child_count = 0;
                distance_index.for_each_child(root_handle, [&](const net_handle_t& child) {
                    REQUIRE(distance_index.is_chain(child));
                    child_handle = child;
                    root_child_count++;
                    REQUIRE(distance_index.get_depth(child) == 1);
                    REQUIRE(distance_index.minimum_length(child) == 11);
                    REQUIRE(distance_index.maximum_length(child) == 11);
                });
                REQUIRE(root_child_count == 1);
                REQUIRE(distance_index.get_depth(root_handle) == 0);
                REQUIRE(distance_index.get_connected_component_number(child_handle) == 0);

            }
            SECTION("Minimum distances") {
                REQUIRE(distance_index.minimum_length(distance_index.get_node_net_handle(1)) == 11);
                REQUIRE(distance_index.maximum_length(distance_index.get_node_net_handle(1)) == 11);
                REQUIRE(distance_index.minimum_distance(1, false, 0, 1, false, 5) == 5);
                REQUIRE(distance_index.maximum_distance(1, false, 0, 1, false, 5) == 5);
                REQUIRE(distance_index.minimum_distance(1, true, 0, 1, true, 5) == 5);
            }
            SECTION("Traceback") {
                pair<vector<tuple<net_handle_t, int32_t, int32_t>>,vector<tuple<net_handle_t, int32_t, int32_t>>> traceback;
                REQUIRE(distance_index.minimum_distance(1, false, 0, 1, false, 5, false, nullptr, &traceback) == 5);
                REQUIRE(traceback.first.size() == 1);
                REQUIRE(traceback.second.size() == 1);
                REQUIRE(std::get<0>(traceback.first.back()) == distance_index.get_node_net_handle(1));
                REQUIRE(std::get<1>(traceback.first.back()) == 5);
                REQUIRE(std::get<2>(traceback.first.back()) == std::numeric_limits<int32_t>::max());
                REQUIRE(std::get<0>(traceback.second.back()) == distance_index.get_node_net_handle(1));
                REQUIRE(std::get<1>(traceback.second.back()) == std::numeric_limits<int32_t>::max());
                REQUIRE(std::get<2>(traceback.second.back()) == -5);
            }
        }
        TEST_CASE( "Distances for past-the-end positions", "[snarl_distance]" ) {
            VG graph;
                
            Node* n1 = graph.create_node("GC");
            Node* n2 = graph.create_node("T");

            Edge* e1 = graph.create_edge(n1, n2);

            IntegratedSnarlFinder snarl_finder(graph); 
            SnarlDistanceIndex distance_index;
            fill_in_distance_index(&distance_index, &graph, &snarl_finder);
            SECTION("Forward distances") {
                // Start of node 1 to past the end of node 1
                REQUIRE(distance_index.minimum_distance(1, false, 0, 1, false, 2) == 2);
                // Start of node 1 to past the end of node 2
                REQUIRE(distance_index.minimum_distance(1, false, 0, 2, false, 1) == 3);
                // Past the end of node 1 to start of node 2
                REQUIRE(distance_index.maximum_distance(1, false, 2, 2, false, 0) == 0);
                // Past the end of node 1 to past the end of node 2
                REQUIRE(distance_index.minimum_distance(1, false, 2, 2, false, 1) == 1);
                // Start of node 2 to past the end of node 2
                REQUIRE(distance_index.minimum_distance(2, false, 0, 2, false, 1) == 1);
            }
            SECTION("Backward distances") {
                // End of node 1 to past the start of node 1
                REQUIRE(distance_index.minimum_distance(1, true, 0, 1, true, 2) == 2);
                // Past the start of node 2 to past the start of node 1
                REQUIRE(distance_index.maximum_distance(2, true, 1, 1, true, 2) == 2);
                // End of node 2 to past the start of node 1
                REQUIRE(distance_index.minimum_distance(2, true, 0, 1, true, 2) == 3);
                // Past the start of node 2 to end of node 1
                REQUIRE(distance_index.minimum_distance(2, true, 1, 1, true, 0) == 0);
                // End of node 2 to past the start of node 2
                REQUIRE(distance_index.minimum_distance(2, true, 0, 2, true, 1) == 1);
            }
        }
        TEST_CASE( "Can distance index nested chain without loop", "[snarl_distance]" ) {
            bdsg::HashGraph graph;
            handle_t h1 = graph.create_handle("G");
            handle_t h2 = graph.create_handle("A");
            handle_t h3 = graph.create_handle("T");
            handle_t h4 = graph.create_handle("T");
            handle_t h5 = graph.create_handle("A");
            handle_t h6 = graph.create_handle("C");
            handle_t h7 = graph.create_handle("A");
            
            // Wire it up as a stick
            graph.create_edge(h1, h2);
            graph.create_edge(h2, h3);
            graph.create_edge(h3, h4);
            graph.create_edge(h4, h5);
            graph.create_edge(h5, h6);
            graph.create_edge(h6, h7);

            // Allow skipping a run of nodes to make a snarl with a child chain
            graph.create_edge(h2, h5);

            IntegratedSnarlFinder snarl_finder(graph);

            SECTION("Snarl classifications are correct") {
                SECTION("Distance index") {
                    SnarlDistanceIndex distance_index;
                    fill_in_distance_index(&distance_index, &graph, &snarl_finder);
                    REQUIRE(distance_index.is_regular_snarl(distance_index.get_parent(distance_index.get_parent(distance_index.get_node_net_handle(graph.get_id(h3))))));
                }
                SECTION("Distanceless index") {
                    SnarlDistanceIndex distance_index;
                    fill_in_distance_index(&distance_index, &graph, &snarl_finder, 0);
                    REQUIRE(distance_index.is_regular_snarl(distance_index.get_parent(distance_index.get_parent(distance_index.get_node_net_handle(graph.get_id(h3))))));
                }
            }
        }
        TEST_CASE( "Can distance index nested chain with a loop hiding in the middle", "[snarl_distance]" ) {
            bdsg::HashGraph graph;
            handle_t h1 = graph.create_handle("G");
            handle_t h2 = graph.create_handle("A");
            handle_t h3 = graph.create_handle("T");
            handle_t h4 = graph.create_handle("T");
            handle_t h5 = graph.create_handle("A");
            handle_t h6 = graph.create_handle("C");
            handle_t h7 = graph.create_handle("A");
            
            // Wire it up as a stick
            graph.create_edge(h1, h2);
            graph.create_edge(h2, h3);
            graph.create_edge(h3, h4);
            graph.create_edge(h4, h5);
            graph.create_edge(h5, h6);
            graph.create_edge(h6, h7);

            // Allow skipping a run of nodes to make a snarl with a child chain that has a few nodes in it
            graph.create_edge(h1, h6);

            // Allow turning around with an edge hiding somewhere in the middle of the chain
            graph.create_edge(h3, graph.flip(h3));

            IntegratedSnarlFinder snarl_finder(graph);

            SECTION("Snarl classifications are correct") {
                SECTION("Distance index") {
                    SnarlDistanceIndex distance_index;
                    fill_in_distance_index(&distance_index, &graph, &snarl_finder);
                    REQUIRE(!distance_index.is_regular_snarl(distance_index.get_parent(distance_index.get_parent(distance_index.get_node_net_handle(graph.get_id(h3))))));
                }
                SECTION("Distanceless index") {
                    SnarlDistanceIndex distance_index;
                    fill_in_distance_index(&distance_index, &graph, &snarl_finder, 0);
                    REQUIRE(!distance_index.is_regular_snarl(distance_index.get_parent(distance_index.get_parent(distance_index.get_node_net_handle(graph.get_id(h3))))));
                }
            }
        }
        TEST_CASE( "Can distance index nested chain with a loop", "[snarl_distance]" ) {
        
            VG graph;
                
            Node* n1 = graph.create_node("GCA");
            Node* n2 = graph.create_node("T");
            Node* n3 = graph.create_node("GGCTGACTGA");
            Node* n4 = graph.create_node("CTGA");
            Node* n5 = graph.create_node("GCA");
            Node* n6 = graph.create_node("T");
            Node* n7 = graph.create_node("G");
            Node* n8 = graph.create_node("CTGA");
            Node* n9 = graph.create_node("GCA");
            Node* n10 = graph.create_node("T");
            Node* n11 = graph.create_node("G");
            Node* n12 = graph.create_node("CTGA");
            Node* n13 = graph.create_node("GCA");

            
            Edge* e1 = graph.create_edge(n1, n2);
            Edge* e2 = graph.create_edge(n2, n2, true, false);
            Edge* e3 = graph.create_edge(n2, n3);
            Edge* e4 = graph.create_edge(n2, n4);
            Edge* e5 = graph.create_edge(n3, n3, true, false);
            Edge* e6 = graph.create_edge(n3, n4);
            Edge* e7 = graph.create_edge(n4, n5);
            Edge* e8 = graph.create_edge(n5, n6);
            Edge* e9 = graph.create_edge(n5, n7);
            Edge* e10 = graph.create_edge(n6, n12);
            Edge* e11 = graph.create_edge(n7, n10);
            Edge* e12 = graph.create_edge(n7, n8);
            Edge* e13 = graph.create_edge(n7, n8, false, true);
            Edge* e14 = graph.create_edge(n7, n9);
            Edge* e15 = graph.create_edge(n9, n10);
            Edge* e16 = graph.create_edge(n10, n11);
            Edge* e17 = graph.create_edge(n11, n12);
            Edge* e18 = graph.create_edge(n12, n13);
            
            vg::io::save_handle_graph(&graph, "test_graph.vg");
            
            //get the snarls
            IntegratedSnarlFinder snarl_finder(graph); 
            SECTION("Traversal of chain") {
                SnarlDistanceIndex distance_index;
                fill_in_distance_index(&distance_index, &graph, &snarl_finder);
                net_handle_t chain1_13 = distance_index.get_parent(distance_index.get_node_net_handle(n1->id()));
                distance_index.for_each_child(chain1_13, [&](const net_handle_t& child) {
                    if (distance_index.is_node(child)) {
                    }
                });
            }
            SECTION("Snarl classifications are correct") {
                SECTION("Distance index") {
                    SnarlDistanceIndex distance_index;
                    fill_in_distance_index(&distance_index, &graph, &snarl_finder);
                    REQUIRE(!distance_index.is_regular_snarl(distance_index.get_parent(distance_index.get_parent(distance_index.get_node_net_handle(n3->id())))));
                    REQUIRE(!distance_index.is_regular_snarl(distance_index.get_parent(distance_index.get_parent(distance_index.get_node_net_handle(n8->id())))));
                    REQUIRE(!distance_index.is_regular_snarl(distance_index.get_parent(distance_index.get_parent(distance_index.get_node_net_handle(n6->id())))));
                } SECTION("Distanceless index") {
                    SnarlDistanceIndex distance_index;
                    fill_in_distance_index(&distance_index, &graph, &snarl_finder, 0);
                    REQUIRE(!distance_index.is_regular_snarl(distance_index.get_parent(distance_index.get_parent(distance_index.get_node_net_handle(n3->id())))));
                    REQUIRE(!distance_index.is_regular_snarl(distance_index.get_parent(distance_index.get_parent(distance_index.get_node_net_handle(n8->id())))));
                    REQUIRE(!distance_index.is_regular_snarl(distance_index.get_parent(distance_index.get_parent(distance_index.get_node_net_handle(n6->id())))));
                }
            }
            SECTION("Minimum distances are correct") {
                SnarlDistanceIndex distance_index;
                fill_in_distance_index(&distance_index, &graph, &snarl_finder);
                net_handle_t node2 = distance_index.get_node_net_handle(n2->id());
                net_handle_t chain1_13 = distance_index.get_parent(node2);
                REQUIRE(distance_index.distance_in_parent(chain1_13, distance_index.flip(node2), distance_index.flip(node2)) == 0); 
                REQUIRE(distance_index.minimum_distance(n2->id(),true, 0, n2->id(), false, 0) == 1);
                REQUIRE(distance_index.minimum_distance(n4->id(),true, 0, n5->id(), true, 0) == 19);
                REQUIRE(distance_index.minimum_distance(n5->id(),false, 0, n5->id(), true, 0) == 9);
                REQUIRE(distance_index.minimum_distance(n7->id(),false, 0, n7->id(), true, 0) == 5);
                REQUIRE(distance_index.minimum_distance(n7->id(),false, 0, n8->id(), false, 0) == 1);
                REQUIRE(distance_index.minimum_distance(n7->id(),false, 0, n8->id(), true, 0) == 1);
            }
            SECTION("Paths are correct") {
                SnarlDistanceIndex distance_index;
                fill_in_distance_index(&distance_index, &graph, &snarl_finder);

                size_t traversal_i = 0;
                vector<pair<handlegraph::handle_t, size_t>> actual_path;
                actual_path.emplace_back(graph.get_handle(2, true), 0);
                actual_path.emplace_back(graph.get_handle(2, false), 1);
                actual_path.emplace_back(graph.get_handle(4, false), 2);
                actual_path.emplace_back(graph.get_handle(5, false), 6);
                actual_path.emplace_back(graph.get_handle(7, false), 9);
                actual_path.emplace_back(graph.get_handle(8, false), 10);
                actual_path.emplace_back(graph.get_handle(7, true), 14);

                //distance_index.for_each_handle_in_shortest_path(n4->id(), true, 5, true, &graph, [&](const handlegraph::handle_t handle, size_t distance) {
                //    REQUIRE(handle == actual_path[traversal_i].first);
                //    REQUIRE(distance == actual_path[traversal_i].second);
                //    traversal_i ++;
                //    return true;
                //});
                //REQUIRE(traversal_i == 7);
            }
            SECTION("Path that leaves lowest common ancestor") {
                SnarlDistanceIndex distance_index;
                fill_in_distance_index(&distance_index, &graph, &snarl_finder);

                size_t traversal_i = 0;
                vector<pair<handlegraph::handle_t, size_t>> actual_path;
                actual_path.emplace_back(graph.get_handle(n7->id(), true), 0);
                actual_path.emplace_back(graph.get_handle(n5->id(), true), 1);
                actual_path.emplace_back(graph.get_handle(n4->id(), true), 4);
                actual_path.emplace_back(graph.get_handle(n2->id(), true), 8);
                actual_path.emplace_back(graph.get_handle(n2->id(), false), 9);
                actual_path.emplace_back(graph.get_handle(n4->id(), false), 10);
                actual_path.emplace_back(graph.get_handle(n5->id(), false), 14);
                actual_path.emplace_back(graph.get_handle(n7->id(), false), 17);

                //distance_index.for_each_handle_in_shortest_path(n8->id(), true, n9->id(), false, &graph, [&](const handlegraph::handle_t handle, size_t distance) {
                //    REQUIRE(handle == actual_path[traversal_i].first);
                //    REQUIRE(distance == actual_path[traversal_i].second);
                //    traversal_i ++;
                //    if (traversal_i > 8) {
                //        REQUIRE(false);
                //    }
                //    return true;
                //});
                //REQUIRE(traversal_i == 8);
            }
            SECTION("Distanceless index") {
                SnarlDistanceIndex distance_index;
                fill_in_distance_index(&distance_index, &graph, &snarl_finder, 0);

                for (auto& id : {n1->id(), n2->id(), n3->id(), n4->id(), n5->id(), n6->id(), n7->id(), n8->id(), n9->id(), n10->id(), n11->id(), n12->id(), n13->id()}) { 
                    net_handle_t n = distance_index.get_node_net_handle(id);
                    net_handle_t parent = distance_index.get_parent(n);
                    try {
                        distance_index.minimum_length(n);
                        distance_index.minimum_length(parent);
                        REQUIRE(false);
                    } catch (const std::runtime_error& err) {
                        REQUIRE(true);
                    }
                }
            }
            SECTION("Top-level distances only index") {
                SnarlDistanceIndex distance_index;
                fill_in_distance_index(&distance_index, &graph, &snarl_finder, 500, true);

                //Nodes on the top-level chain have distances
                for (auto& id : {n1->id(), n2->id(), n4->id(), n5->id(), n12->id(), n13->id()}) { 
                    net_handle_t n = distance_index.get_node_net_handle(id);
                    net_handle_t parent = distance_index.get_parent(n);
                    assert(distance_index.is_root(distance_index.get_parent(parent)));
                    distance_index.minimum_length(n);
                    distance_index.minimum_length(parent);
                    REQUIRE(true);
                }

                //Nested nodes don't have distances
                for (auto& id : {n3->id(), n6->id(), n7->id(), n8->id(), n9->id(), n10->id(), n11->id()}) { 
                    net_handle_t n = distance_index.get_node_net_handle(id);
                    net_handle_t parent = distance_index.get_parent(n);
                    assert(!distance_index.is_root(distance_index.get_parent(parent)));
                    try {
                        distance_index.minimum_length(n);
                        distance_index.minimum_length(parent);
                        REQUIRE(false);
                    } catch (const std::runtime_error& err) {
                        REQUIRE(true);
                    }
                }

                SECTION("Find minimum distances along the top-level chain") {
                    REQUIRE(distance_index.minimum_distance(n2->id(),true, 0, n2->id(), false, 0) == 1);
                    REQUIRE(distance_index.minimum_distance(n4->id(),true, 0, n5->id(), true, 0) == 19);
                    REQUIRE(distance_index.minimum_distance(n5->id(),false, 0, n5->id(), true, 0) == 9);
                }
            }
        }
        TEST_CASE( "Snarl decomposition can deal with multiple connected components",
                  "[snarl_distance]" ) {
        
        
            // This graph will have a snarl from 1 to 8, a snarl from 2 to 7,
            // and a snarl from 3 to 5, all nested in each other.
            // And a chain from 9 to 11 that is attached to the node 12
            VG graph;
                
            Node* n1 = graph.create_node("GCA");
            Node* n2 = graph.create_node("T");
            Node* n3 = graph.create_node("G");
            Node* n4 = graph.create_node("CTGA");
            Node* n5 = graph.create_node("GCA");
            Node* n6 = graph.create_node("T");
            Node* n7 = graph.create_node("G");
            Node* n8 = graph.create_node("CTGA");

            Node* n9 = graph.create_node("CTGA");
            Node* n10 = graph.create_node("GCA");
            Node* n11 = graph.create_node("T");
            Node* n12 = graph.create_node("G");
            
            Edge* e1 = graph.create_edge(n1, n2);
            Edge* e2 = graph.create_edge(n1, n8);
            Edge* e3 = graph.create_edge(n2, n3);
            Edge* e4 = graph.create_edge(n2, n6);
            Edge* e5 = graph.create_edge(n3, n4);
            Edge* e6 = graph.create_edge(n3, n5);
            Edge* e7 = graph.create_edge(n4, n5);
            Edge* e8 = graph.create_edge(n5, n7);
            Edge* e9 = graph.create_edge(n6, n7);
            Edge* e10 = graph.create_edge(n7, n8);

            Edge* e11 = graph.create_edge(n9, n10);
            Edge* e12 = graph.create_edge(n9, n11);
            Edge* e13 = graph.create_edge(n10, n11);
            Edge* e14 = graph.create_edge(n11, n12);
            Edge* e15 = graph.create_edge(n11, n12, false, true);

            path_handle_t path_handle = graph.create_path_handle("path");
            graph.append_step(path_handle,graph.get_handle(n2->id(), false)); 
            graph.append_step(path_handle,graph.get_handle(n3->id(), false)); 
            graph.append_step(path_handle,graph.get_handle(n4->id(), false)); 

            
            //get the snarls
            IntegratedSnarlFinder snarl_finder(graph); 
            SnarlDistanceIndex distance_index;
            fill_in_distance_index(&distance_index, &graph, &snarl_finder);
            SECTION("Nodes all have correct lengths") {
                REQUIRE(distance_index.node_length(distance_index.get_net(graph.get_handle(n1->id(), true), &graph)) == 3);
                REQUIRE(distance_index.node_length(distance_index.get_net(graph.get_handle(n2->id(), true), &graph)) == 1);
                REQUIRE(distance_index.node_length(distance_index.get_net(graph.get_handle(n3->id(), true), &graph)) == 1);
                REQUIRE(distance_index.node_length(distance_index.get_net(graph.get_handle(n4->id(), true), &graph)) == 4);
                REQUIRE(distance_index.node_length(distance_index.get_net(graph.get_handle(n5->id(), true), &graph)) == 3);
                REQUIRE(distance_index.node_length(distance_index.get_net(graph.get_handle(n6->id(), true), &graph)) == 1);
                REQUIRE(distance_index.node_length(distance_index.get_net(graph.get_handle(n7->id(), true), &graph)) == 1);
                REQUIRE(distance_index.node_length(distance_index.get_net(graph.get_handle(n8->id(), true), &graph)) == 4);
                REQUIRE(distance_index.node_length(distance_index.get_net(graph.get_handle(n9->id(), true), &graph)) == 4);
            }
            SECTION("into_which_snarl") {
                REQUIRE((distance_index.into_which_snarl(n3->id(), false) == std::make_tuple(3, false, false) ||
                         distance_index.into_which_snarl(n3->id(), false) == std::make_tuple(5, true, false)));
                REQUIRE((distance_index.into_which_snarl(n5->id(), true) == std::make_tuple(3, false, false) ||
                         distance_index.into_which_snarl(n5->id(), true) == std::make_tuple(5, true, false)));
                REQUIRE(distance_index.into_which_snarl(n3->id(), false) == 
                         distance_index.into_which_snarl(n5->id(), true));
                REQUIRE(distance_index.into_which_snarl(n3->id(), true) == std::make_tuple(0, false, false));
                REQUIRE(distance_index.into_which_snarl(n5->id(), false) == std::make_tuple(0, false, false));
            }
            SECTION("Find snarl children") {
                net_handle_t node2 = distance_index.get_node_net_handle(n2->id());
                net_handle_t chain2 = distance_index.get_parent(node2);
                net_handle_t snarl1 = distance_index.get_parent(chain2);


                REQUIRE(distance_index.canonical(distance_index.get_snarl_child_from_rank(snarl1, distance_index.get_rank_in_parent(chain2))) ==
                        distance_index.canonical(chain2));

                net_handle_t node3 = distance_index.get_node_net_handle(n3->id());
                net_handle_t chain3 = distance_index.get_parent(node3);
                net_handle_t snarl2 = distance_index.get_parent(chain3);


                REQUIRE(distance_index.canonical(distance_index.get_snarl_child_from_rank(snarl2, distance_index.get_rank_in_parent(chain3))) ==
                        distance_index.canonical(chain3));

                net_handle_t node4 = distance_index.get_node_net_handle(n4->id());
                net_handle_t chain4 = distance_index.get_parent(node4);
                net_handle_t snarl3 = distance_index.get_parent(chain4);


                REQUIRE(distance_index.canonical(distance_index.get_snarl_child_from_rank(snarl3, distance_index.get_rank_in_parent(chain4))) ==
                        distance_index.canonical(chain4));
            }
            SECTION("Root has three children") {
                net_handle_t root = distance_index.get_root();
                size_t child_count = 0;

                distance_index.for_each_child(root, [&](const net_handle_t& child) {
                    child_count++;
                });
                REQUIRE(child_count == 3);
            }

            SECTION("Node 4 is in a simple snarl") {
                net_handle_t node4 = distance_index.get_node_net_handle(n4->id());
                REQUIRE(distance_index.node_id(node4) == n4->id());
                net_handle_t chain4 = distance_index.get_parent(node4);
                REQUIRE(distance_index.is_chain(chain4));
                REQUIRE(distance_index.maximum_length(chain4) == 4);
                net_handle_t snarl4 = distance_index.get_parent(chain4);
                REQUIRE(distance_index.is_simple_snarl(snarl4));
            }
            SECTION("Get child from its rank in the snarl") {
                net_handle_t node4 = distance_index.get_node_net_handle(n4->id());
                net_handle_t chain4 = distance_index.get_parent(node4);
                net_handle_t snarl4 = distance_index.get_parent(chain4);
                size_t rank = distance_index.get_rank_in_parent(chain4);
                REQUIRE(distance_index.canonical(distance_index.get_snarl_child_from_rank(snarl4, rank)) ==
                        distance_index.canonical(chain4));
            }

            //Handle for first node facing in
            net_handle_t n1_fd = distance_index.get_net(graph.get_handle(1, false), &graph); 
            REQUIRE(distance_index.get_depth(n1_fd) == 1);

            //Make sure that we really got the right handle
            REQUIRE(distance_index.get_handle(n1_fd, &graph) == graph.get_handle(1, false));

            //Handle for top level chain 
            net_handle_t chain1 = distance_index.get_parent(n1_fd);
            REQUIRE(distance_index.is_chain(chain1));
            REQUIRE(distance_index.get_depth(chain1) == 1);
            REQUIRE(distance_index.minimum_length(chain1) == 7);
            REQUIRE(distance_index.maximum_length(chain1) == 17);
            size_t child_i = 0;
            net_handle_t top_snarl;
            net_handle_t start_node;
            net_handle_t end_node;
            vector<net_handle_t> child_handles;//This should be start node, snarl, end node
            bool first = true;
            net_handle_t last_child;
            distance_index.for_each_child(chain1, [&](const net_handle_t& child) {
                REQUIRE((first  || distance_index.is_ordered_in_chain(last_child, child)));
                last_child = child;
                first = false;
                if (child_i == 0) {
                    REQUIRE(distance_index.is_node(child));
                    REQUIRE(distance_index.node_id(child) == 1);
                    REQUIRE(graph.get_id(distance_index.get_handle(child, &graph)) == 1);
                    REQUIRE(distance_index.get_depth(child) == 1);
                    start_node=child;
                } else if (child_i == 1) {
                    REQUIRE(distance_index.is_snarl(child));
                    child_handles.emplace_back(child);
                    top_snarl = child;
                    REQUIRE(distance_index.get_depth(child) == 1);
                } else if (child_i == 2) {
                    REQUIRE(distance_index.is_node(child));
                    REQUIRE(graph.get_id(distance_index.get_handle(child, &graph)) == 8);
                    REQUIRE(distance_index.get_depth(child) == 1);
                    end_node = child;
                } else {
                    //The chain should only contain two nodes and a snarl
                    REQUIRE(false);
                }
                REQUIRE( distance_index.canonical(distance_index.get_parent(child))
                            == distance_index.canonical(chain1));
                child_i++;
                return true;
            });
            SECTION("The sentinels are correct") {
                net_handle_t start_sentinel_in = distance_index.get_bound(top_snarl, false, true);
                REQUIRE(distance_index.is_sentinel(start_sentinel_in));
                net_handle_t start_node_in = distance_index.get_node_from_sentinel(start_sentinel_in);
                REQUIRE(distance_index.is_node(start_node_in));
                REQUIRE(distance_index.node_id(start_node_in) == distance_index.node_id(start_node));
                REQUIRE(start_node_in == start_node);

                net_handle_t end_sentinel_out = distance_index.get_bound(top_snarl, true, false); 
                REQUIRE(distance_index.is_sentinel(end_sentinel_out));
                net_handle_t end_node_out = distance_index.get_node_from_sentinel(end_sentinel_out);
                REQUIRE(distance_index.is_node(end_node_out));
                REQUIRE(distance_index.node_id(end_node_out) == distance_index.node_id(end_node));
                REQUIRE(end_node_out == end_node);

            }
            SECTION("The distances in the top-level chain are correct"){
                REQUIRE(distance_index.distance_in_parent(chain1, 
                        distance_index.get_net(graph.get_handle(n1->id(), false), &graph),
                        distance_index.get_net(graph.get_handle(n8->id(), true), &graph)) == 0);
                REQUIRE(distance_index.distance_in_parent(chain1, 
                        distance_index.get_net(graph.get_handle(n1->id(), true), &graph),
                        distance_index.get_net(graph.get_handle(n8->id(), true), &graph)) == std::numeric_limits<size_t>:: max());
                REQUIRE(distance_index.distance_in_parent(chain1, 
                        distance_index.get_net(graph.get_handle(n1->id(), true), &graph),
                        distance_index.get_net(graph.get_handle(n8->id(), false), &graph)) == std::numeric_limits<size_t>:: max());
                REQUIRE(distance_index.distance_in_parent(chain1, 
                        distance_index.get_net(graph.get_handle(n1->id(), false), &graph),
                        distance_index.get_net(graph.get_handle(n8->id(), false), &graph)) == std::numeric_limits<size_t>:: max());
            }

            SECTION( "The top-level snarl has 3 nodes" ) {

                //The snarl 1,8 has one child (not counting the boundary nodes)
                size_t node_count = 0;
                REQUIRE(distance_index.is_snarl(top_snarl));
                REQUIRE(distance_index.get_depth(top_snarl) == 1);
                net_handle_t child;
                distance_index.for_each_child(top_snarl, [&](const net_handle_t& handle) {
                    node_count++;
                    REQUIRE( distance_index.canonical(distance_index.get_parent(handle))
                            == distance_index.canonical(top_snarl));
                    REQUIRE(distance_index.get_depth(handle) == 2);
                    child=handle;
                    return true;
                });
                
                REQUIRE(node_count == 1);
             
                SECTION("Distances in the top-level snarl is correct"){

                    size_t d_start_start = distance_index.distance_in_parent(top_snarl,
                                                distance_index.get_bound(top_snarl, false, true), 
                                                child);
                    size_t d_start_end = distance_index.distance_in_parent(top_snarl,
                                                distance_index.get_bound(top_snarl, false, true), 
                                                distance_index.flip(child));
                    size_t d_end_start = distance_index.distance_in_parent(top_snarl,
                                                distance_index.get_bound(top_snarl, true, true), 
                                                child);
                    size_t d_end_end = distance_index.distance_in_parent(top_snarl,
                                                distance_index.get_bound(top_snarl, true, true), 
                                                distance_index.flip(child));
                    size_t d_across = distance_index.distance_in_parent(top_snarl,
                                                distance_index.get_bound(top_snarl, false, true), 
                                                distance_index.get_bound(top_snarl, true, true));
                    REQUIRE(d_across == 0);
                    REQUIRE(((d_start_start == 0 && d_start_end == std::numeric_limits<size_t>::max()) ||
                            (d_start_end == 0 && d_start_start == std::numeric_limits<size_t>::max())));
                    REQUIRE(((d_end_start == 0 && d_end_end == std::numeric_limits<size_t>::max()) ||
                            (d_end_end == 0 && d_end_start == std::numeric_limits<size_t>::max())));

                }   
            }
            
            SECTION( "The top-level NetGraph has 3 edges" ) {
                vector<net_handle_t> handles;
                distance_index.for_each_child(top_snarl, [&](const net_handle_t& handle) {
                    handles.emplace_back(handle);
                    REQUIRE( distance_index.canonical(distance_index.get_parent(handle))
                            == distance_index.canonical(top_snarl));
                    return true;
                });
                handles.emplace_back(distance_index.get_bound(top_snarl, false, true));
                handles.emplace_back(distance_index.get_bound(top_snarl, true, true));
                std::set<pair<uint64_t, uint64_t>> adjacencies;
                for (net_handle_t& handle : handles) {
                    distance_index.follow_net_edges(handle, &graph, false, [&](const net_handle_t& other) {
                        adjacencies.insert(adjacency_key(distance_index, handle, other));
                        return true;
                    });
                    distance_index.follow_net_edges(handle, &graph, true, [&](const net_handle_t& other) {
                        adjacencies.insert(adjacency_key(distance_index, other, handle));
                        return true;
                    });
                }

                // The start bound is adjacent to the child chain and to the end
                // bound, and the child chain is adjacent to the end bound.
                REQUIRE(adjacencies.size() == 3);
            }
            SECTION("Get the ancestors of a single node") {
                net_handle_t node6 = distance_index.get_net(graph.get_handle(n6->id(), false), &graph); 
                net_handle_t n6_as_chain = distance_index.get_parent(node6);
                REQUIRE(distance_index.is_chain(n6_as_chain));
                REQUIRE(distance_index.is_trivial_chain(distance_index.canonical(n6_as_chain)));
                REQUIRE(distance_index.is_chain(distance_index.canonical(n6_as_chain)));
                REQUIRE(distance_index.is_trivial_chain(n6_as_chain));
                net_handle_t snarl27 = distance_index.get_parent(n6_as_chain);
                REQUIRE(distance_index.is_snarl(snarl27));
                net_handle_t chain27 = distance_index.get_parent(snarl27);
                REQUIRE(distance_index.is_chain(chain27));
                net_handle_t snarl18 = distance_index.get_parent(chain27);
                REQUIRE(distance_index.is_snarl(snarl18));
                net_handle_t chain18 = distance_index.get_parent(snarl18);
                REQUIRE(distance_index.is_chain(chain18));
                net_handle_t root = distance_index.get_parent(chain18);
                REQUIRE(distance_index.is_root(root));
            }
            SECTION("Depths and parents are correct") {
                net_handle_t node4 = distance_index.get_net(graph.get_handle(n4->id(), false), &graph); 
                REQUIRE(distance_index.get_depth(node4) == 4);

                net_handle_t chain4 = distance_index.get_parent(node4);
                REQUIRE(distance_index.is_chain(chain4));
                REQUIRE(distance_index.is_trivial_chain(chain4));
                REQUIRE(distance_index.get_depth(chain4) == 4);

                net_handle_t snarl35 = distance_index.get_parent(chain4);
                REQUIRE(distance_index.is_snarl(snarl35));
                REQUIRE(distance_index.get_depth(snarl35) == 3);
                
                net_handle_t chain35 = distance_index.get_parent(snarl35);
                REQUIRE(distance_index.is_chain(chain35));
                REQUIRE(distance_index.get_depth(chain35) == 3);

                net_handle_t snarl27 = distance_index.get_parent(chain35);
                REQUIRE(distance_index.is_snarl(snarl27));
                REQUIRE(distance_index.get_depth(snarl27) == 2);
                
                net_handle_t chain27 = distance_index.get_parent(snarl27);
                REQUIRE(distance_index.is_chain(chain27));
                REQUIRE(distance_index.get_depth(chain27) == 2);

                net_handle_t snarl18 = distance_index.get_parent(chain27);
                REQUIRE(distance_index.is_snarl(snarl18));
                REQUIRE(distance_index.get_depth(snarl18) == 1);
                
                net_handle_t chain18 = distance_index.get_parent(snarl18);
                REQUIRE(distance_index.is_chain(chain18));
                REQUIRE(distance_index.get_depth(chain18) == 1);

                net_handle_t root = distance_index.get_parent(chain18);
                REQUIRE(distance_index.is_root(root));
                REQUIRE(distance_index.get_depth(root) == 0);

                REQUIRE(distance_index.get_connected_component_number(distance_index.get_node_net_handle(n9->id())) == 
                distance_index.get_connected_component_number(distance_index.get_node_net_handle(n12->id()))); 
                REQUIRE(distance_index.get_connected_component_number(distance_index.get_node_net_handle(n9->id())) != 
                distance_index.get_connected_component_number(distance_index.get_node_net_handle(n1->id()))); 
                REQUIRE(distance_index.get_handle_from_connected_component(distance_index.get_connected_component_number(distance_index.get_node_net_handle(n1->id()))) == chain18);


                REQUIRE(distance_index.is_root(distance_index.get_handle_from_connected_component(distance_index.get_connected_component_number(distance_index.get_node_net_handle(n9->id()))))); 



            }
            SECTION("Get children of a snarl from their ranks") {
                net_handle_t node6 = distance_index.get_net(graph.get_handle(n6->id(), false), &graph); 
                net_handle_t n6_as_chain = distance_index.get_parent(node6);
                net_handle_t snarl27 = distance_index.get_parent(n6_as_chain);
                net_handle_t chain27 = distance_index.get_parent(snarl27);
                net_handle_t snarl18 = distance_index.get_parent(chain27);

                net_handle_t chain35 = distance_index.get_parent(distance_index.get_node_net_handle(n3->id()));

                REQUIRE(distance_index.canonical(distance_index.get_snarl_child_from_rank(snarl27, distance_index.get_rank_in_parent(n6_as_chain))) ==
                        distance_index.canonical(n6_as_chain));

                REQUIRE(distance_index.canonical(distance_index.get_snarl_child_from_rank(snarl27, distance_index.get_rank_in_parent(chain35))) ==
                        distance_index.canonical(chain35));

                REQUIRE(distance_index.canonical(distance_index.get_snarl_child_from_rank(snarl18, distance_index.get_rank_in_parent(chain27))) ==
                        distance_index.canonical(chain27));

            }
            SECTION("Minimum distances are correct") {
                REQUIRE(distance_index.minimum_distance(
                         n1->id(), false, 0, n2->id(), false, 0) == 3);
                REQUIRE(distance_index.minimum_distance(
                         n1->id(), false, 0, n8->id(), false, 0) == 3);
                REQUIRE(distance_index.minimum_distance(
                         n1->id(), false, 0, n7->id(), false, 0) == 5);
                REQUIRE(distance_index.minimum_distance(
                         n3->id(), false, 0, n7->id(), false, 0) == 4);
                REQUIRE(distance_index.minimum_distance(
                         n7->id(), true, 0, n3->id(), true, 0) == 4);
                REQUIRE(distance_index.minimum_distance(
                         n2->id(), false, 0, n5->id(), false, 0) == 2);
                REQUIRE(distance_index.minimum_distance(
                         n6->id(), false, 0, n8->id(), false, 1) == 3);
                REQUIRE(distance_index.minimum_distance(
                         n2->id(), false, 0, n6->id(), false, 0) == 1);
                REQUIRE(distance_index.minimum_distance(
                         n7->id(), true, 0, n4->id(), true, 0) == 4);
                REQUIRE(distance_index.minimum_distance(
                         n5->id(), true, 0, n2->id(), true, 0) == 4);
                REQUIRE(distance_index.minimum_distance(
                         n5->id(), true, 0, n2->id(), false, 0) == std::numeric_limits<size_t>::max());
                REQUIRE(distance_index.minimum_distance(
                         n6->id(), false, 0, n5->id(), false, 0) == std::numeric_limits<size_t>::max());
                REQUIRE(distance_index.minimum_distance(
                         n5->id(), false, 0, n6->id(), false, 0) == std::numeric_limits<size_t>::max());
                REQUIRE(distance_index.minimum_distance(
                         n5->id(), true, 0, n6->id(), true, 0) == std::numeric_limits<size_t>::max());
                REQUIRE(distance_index.minimum_distance(
                         n5->id(), false, 0, n6->id(), true, 0) == std::numeric_limits<size_t>::max());
                REQUIRE(distance_index.minimum_distance(
                         n9->id(), false, 0, n12->id(), false, 0) == 5);
            }
        
            SECTION("Snarl based subgraph gets correct nodes") {
                std::unordered_set<nid_t> subgraph;
                subgraph_containing_path_snarls(distance_index, &graph, path_from_path_handle(graph, path_handle), subgraph); 
                REQUIRE(subgraph.count(n2->id()));
                REQUIRE(subgraph.count(n3->id()));
                REQUIRE(subgraph.count(n4->id()));
                REQUIRE(subgraph.count(n5->id()));
                REQUIRE(subgraph.count(n6->id()));
                REQUIRE(subgraph.size() == 5);
            }

            SECTION("Traceback on distances works when there is no path") {
                pair<vector<tuple<net_handle_t, int32_t, int32_t>>,vector<tuple<net_handle_t, int32_t, int32_t>>> traceback;
                distance_index.minimum_distance(n5->id(), true, 0, n6->id(), true, 0, false, nullptr, &traceback);
                REQUIRE(traceback.first.empty());
                REQUIRE(traceback.second.empty());

            }
            SECTION("Traceback on distances works in same chain") {
                pair<vector<tuple<net_handle_t, int32_t, int32_t>>,vector<tuple<net_handle_t, int32_t, int32_t>>> traceback;
                distance_index.minimum_distance(n2->id(), false, 0, n7->id(), false, 0, false, nullptr, &traceback);
                bool rev = distance_index.is_reversed_in_parent(distance_index.get_node_net_handle(n2->id()));
                REQUIRE(traceback.first.size() == 2);
                REQUIRE(std::get<0>(traceback.first[0]) == distance_index.get_node_net_handle(n2->id()));

                //Node 2 has distances (inf, 1)
                REQUIRE(std::get<1>(traceback.first[0]) == std::numeric_limits<int32_t>::max());
                REQUIRE(std::get<2>(traceback.first[0]) == 1);
                //Node 7 has distances (1, inf)
                REQUIRE(std::get<1>(traceback.second[0]) == 1);
                REQUIRE(std::get<2>(traceback.second[0]) == std::numeric_limits<int32_t>::max());
                //The distance between them in the chain is the same
                //For node 2, (1, inf)
                //For node 7, (inf, -1)
                REQUIRE(std::get<1>(traceback.first[1]) == 1);
                REQUIRE(std::get<2>(traceback.first[1]) == std::numeric_limits<int32_t>::max());
                REQUIRE(std::get<1>(traceback.second[1]) == std::numeric_limits<int32_t>::max());
                REQUIRE(std::get<2>(traceback.second[1]) == -1);

                REQUIRE(std::get<0>(traceback.first[1]) == distance_index.get_parent(distance_index.get_node_net_handle(n2->id())));
                REQUIRE(traceback.second.size() == 2);
                REQUIRE(std::get<0>(traceback.second[0]) == distance_index.get_node_net_handle(n7->id()));
                REQUIRE(std::get<0>(traceback.second[1]) == distance_index.get_parent(distance_index.get_node_net_handle(n2->id())));

            }
            SECTION("Traceback on distances works in different common ancestors") {
                pair<vector<tuple<net_handle_t, int32_t, int32_t>>,vector<tuple<net_handle_t, int32_t, int32_t>>> traceback;
                distance_index.minimum_distance(n6->id(), false, 0, n8->id(), false, 0, false, nullptr, &traceback);
                bool rev = distance_index.is_reversed_in_parent(distance_index.get_node_net_handle(n2->id()));
                REQUIRE(traceback.first.size() == 5);
                REQUIRE(traceback.second.size() == 2);

                //First for node 6: (n6, inf, 1)
                net_handle_t node6 = distance_index.get_node_net_handle(n6->id());
                REQUIRE(std::get<0>(traceback.first[0]) == node6);
                REQUIRE(std::get<1>(traceback.first[0]) == std::numeric_limits<int32_t>::max());
                REQUIRE(std::get<2>(traceback.first[0]) == 1);

                //second for node 6: (chain6, inf, 0)
                net_handle_t chain6 = distance_index.get_parent(node6);
                //REQUIRE(std::get<0>(traceback.first[1]) == chain6);
                //REQUIRE(std::get<1>(traceback.first[1]) == std::numeric_limits<int32_t>::max());
                //REQUIRE(std::get<2>(traceback.first[1]) == 0);

                //Second for node 6: (snarl 27, inf, 0
                net_handle_t snarl27 = distance_index.get_parent(chain6);
                REQUIRE(std::get<0>(traceback.first[1]) == snarl27);
                REQUIRE(std::get<1>(traceback.first[1]) == std::numeric_limits<int32_t>::max());
                REQUIRE(std::get<2>(traceback.first[1]) == 0);
                
                //Third for node 6: (chain 27, inf, 1
                net_handle_t chain27 = distance_index.get_parent(snarl27);
                REQUIRE(std::get<0>(traceback.first[2]) == chain27);
                REQUIRE(std::get<1>(traceback.first[2]) == std::numeric_limits<int32_t>::max());
                REQUIRE(std::get<2>(traceback.first[2]) == 1);
                
                //Fourth for node 6: (snarl18, inf, 0
                net_handle_t snarl18 = distance_index.get_parent(chain27);
                REQUIRE(std::get<0>(traceback.first[3]) == snarl18);
                REQUIRE(std::get<1>(traceback.first[3]) == std::numeric_limits<int32_t>::max());
                REQUIRE(std::get<2>(traceback.first[3]) == 0);

                //Fifth for node 6: (chain18, inf, 0
                net_handle_t chain18 = distance_index.get_parent(snarl18);
                REQUIRE(std::get<0>(traceback.first[4]) == chain18);
                REQUIRE(std::get<1>(traceback.first[4]) == 0);
                REQUIRE(std::get<2>(traceback.first[4]) == std::numeric_limits<int32_t>::max());

                //First for node 8: (n8, 1, inf)
                net_handle_t node8 = distance_index.get_node_net_handle(n8->id());
                REQUIRE(std::get<0>(traceback.second[0]) == node8);
                REQUIRE(std::get<1>(traceback.second[0]) == 1);
                REQUIRE(std::get<2>(traceback.second[0]) == std::numeric_limits<int32_t>::max());

                //Sixth for node 6: (chain18, 0, inf
                REQUIRE(distance_index.get_parent(node8) == chain18);
                REQUIRE(std::get<0>(traceback.second[1]) == chain18);
                REQUIRE(std::get<1>(traceback.second[1]) == std::numeric_limits<int32_t>::max());
                REQUIRE(std::get<2>(traceback.second[1]) == std::numeric_limits<int32_t>::min());

            }
            SECTION("Max distance") {
                REQUIRE(distance_index.maximum_distance(n3->id(), false, 0, n5->id(), false, 0) == 5);
                REQUIRE(distance_index.maximum_distance(n2->id(), false, 0, n7->id(), false, 0) == 9);
                REQUIRE(distance_index.maximum_distance(n1->id(), false, 0, n8->id(), false, 0) == 13);
                REQUIRE(distance_index.maximum_distance(n2->id(), false, 0, n5->id(), false, 0) == 6);
            }
        }
        TEST_CASE( "Snarl decomposition can traverse multiple components in the root",
                  "[snarl_distance]" ) {
        
        
            // This graph will have a node 1 and a chain 2-5 that are connected in the root
            VG graph;
                
            Node* n1 = graph.create_node("GCA");
            Node* n2 = graph.create_node("T");
            Node* n3 = graph.create_node("G");
            Node* n4 = graph.create_node("CTGA");
            Node* n5 = graph.create_node("GCA");
            
            Edge* e1 = graph.create_edge(n1, n2);
            Edge* e2 = graph.create_edge(n1, n1);
            Edge* e3 = graph.create_edge(n2, n3);
            Edge* e4 = graph.create_edge(n2, n4);
            Edge* e5 = graph.create_edge(n3, n4);
            Edge* e6 = graph.create_edge(n4, n5);
            
            //get the snarls
            IntegratedSnarlFinder snarl_finder(graph); 
            SECTION("Traverse the root") {
                SnarlDistanceIndex distance_index;
                fill_in_distance_index(&distance_index, &graph, &snarl_finder);
                net_handle_t chain1 = distance_index.get_parent(distance_index.get_node_net_handle(n1->id()));
                net_handle_t node2 = distance_index.get_node_net_handle(n2->id());
                net_handle_t chain2 = distance_index.get_parent(node2);
                net_handle_t root_snarl = distance_index.get_parent(chain1);
                REQUIRE(distance_index.is_root(root_snarl));
                REQUIRE(distance_index.get_parent(chain2) == root_snarl);

                size_t found = 0;
                distance_index.follow_net_edges(chain1, &graph, false, [&](const net_handle_t next) {
                    REQUIRE((next == chain2 || next == distance_index.flip(chain2) || next == chain1));
                    found++;
                });
                REQUIRE(found == 2);
            }
            SECTION("into_which_snarl") {
                SnarlDistanceIndex distance_index;
                fill_in_distance_index(&distance_index, &graph, &snarl_finder);
                REQUIRE((distance_index.into_which_snarl(n4->id(), false) == std::make_tuple(4, false, true) ||
                        distance_index.into_which_snarl(n4->id(), false) == std::make_tuple(5, true, true)));
                REQUIRE((distance_index.into_which_snarl(n5->id(), true) == std::make_tuple(4, false, true) ||
                        distance_index.into_which_snarl(n5->id(), true) == std::make_tuple(5, true, true)));
                REQUIRE(distance_index.into_which_snarl(n4->id(), false) == 
                        distance_index.into_which_snarl(n5->id(), true));
                REQUIRE((distance_index.into_which_snarl(n4->id(), true) == std::make_tuple(4, true, false) ||
                        distance_index.into_which_snarl(n4->id(), true) == std::make_tuple(2, false, false)));
            }
            SECTION("distanceless index") {
                SnarlDistanceIndex distance_index;
                fill_in_distance_index(&distance_index, &graph, &snarl_finder, 0);
            }
        }


        TEST_CASE( "Snarl decomposition can allow traversal of a simple net graph",
                  "[snarl_distance]" ) {
        
        
            // This graph will have a snarl from 1 to 8, a snarl from 2 to 7,
            // and a snarl from 3 to 5, all nested in each other.
            VG graph;
                
            Node* n1 = graph.create_node("GCA");
            Node* n2 = graph.create_node("T");
            Node* n3 = graph.create_node("G");
            Node* n4 = graph.create_node("CTGA");
            Node* n5 = graph.create_node("GCA");
            Node* n6 = graph.create_node("T");
            Node* n7 = graph.create_node("G");
            Node* n8 = graph.create_node("CTGA");
            
            Edge* e1 = graph.create_edge(n1, n2);
            Edge* e2 = graph.create_edge(n1, n8);
            Edge* e3 = graph.create_edge(n2, n3);
            Edge* e4 = graph.create_edge(n2, n6);
            Edge* e5 = graph.create_edge(n3, n4);
            Edge* e6 = graph.create_edge(n3, n5);
            Edge* e7 = graph.create_edge(n4, n5);
            Edge* e8 = graph.create_edge(n5, n7);
            Edge* e9 = graph.create_edge(n6, n7);
            Edge* e10 = graph.create_edge(n7, n8);
            
            //get the snarls
            IntegratedSnarlFinder snarl_finder(graph); 
            SnarlDistanceIndex distance_index;
            fill_in_distance_index(&distance_index, &graph, &snarl_finder);
            SECTION("Nodes all have correct lengths") {
                REQUIRE(distance_index.node_length(distance_index.get_net(graph.get_handle(n1->id(), true), &graph)) == 3);
                REQUIRE(distance_index.node_length(distance_index.get_net(graph.get_handle(n2->id(), true), &graph)) == 1);
                REQUIRE(distance_index.node_length(distance_index.get_net(graph.get_handle(n3->id(), true), &graph)) == 1);
                REQUIRE(distance_index.node_length(distance_index.get_net(graph.get_handle(n4->id(), true), &graph)) == 4);
                REQUIRE(distance_index.node_length(distance_index.get_net(graph.get_handle(n5->id(), true), &graph)) == 3);
                REQUIRE(distance_index.node_length(distance_index.get_net(graph.get_handle(n6->id(), true), &graph)) == 1);
                REQUIRE(distance_index.node_length(distance_index.get_net(graph.get_handle(n7->id(), true), &graph)) == 1);
                REQUIRE(distance_index.node_length(distance_index.get_net(graph.get_handle(n8->id(), true), &graph)) == 4);
            }

            //Handle for first node facing in
            net_handle_t n1_fd = distance_index.get_net(graph.get_handle(1, false), &graph); 
            REQUIRE(distance_index.get_depth(n1_fd) == 1);

            //Make sure that we really got the right handle
            REQUIRE(distance_index.get_handle(n1_fd, &graph) == graph.get_handle(1, false));

            //Handle for top level chain of just one node
            net_handle_t chain1 = distance_index.get_parent(n1_fd);
            REQUIRE(distance_index.is_chain(chain1));
            REQUIRE(distance_index.get_depth(chain1) == 1);
            size_t child_i = 0;
            net_handle_t top_snarl;
            vector<net_handle_t> child_handles;//This should be start node, snarl, end node
            bool first = true;
            net_handle_t last_child;
            distance_index.for_each_child(chain1, [&](const net_handle_t& child) {
                REQUIRE((first  || distance_index.is_ordered_in_chain(last_child, child)));
                last_child = child;
                first = false;
                if (child_i == 0) {
                    REQUIRE(distance_index.is_node(child));
                    REQUIRE(graph.get_id(distance_index.get_handle(child, &graph)) == 1);
                    REQUIRE(distance_index.get_depth(child) == 1);
                } else if (child_i == 1) {
                    REQUIRE(distance_index.is_snarl(child));
                    child_handles.emplace_back(child);
                    top_snarl = child;
                    REQUIRE(distance_index.get_depth(child) == 1);
                } else if (child_i == 2) {
                    REQUIRE(distance_index.is_node(child));
                    REQUIRE(graph.get_id(distance_index.get_handle(child, &graph)) == 8);
                    REQUIRE(distance_index.get_depth(child) == 1);
                } else {
                    //The chain should only contain two nodes and a snarl
                    REQUIRE(false);
                }
                REQUIRE( distance_index.canonical(distance_index.get_parent(child))
                            == distance_index.canonical(chain1));
                child_i++;
                return true;
            });
            SECTION("The distances in the top-level chain are correct"){
                REQUIRE(distance_index.distance_in_parent(chain1, 
                        distance_index.get_net(graph.get_handle(n1->id(), false), &graph),
                        distance_index.get_net(graph.get_handle(n8->id(), true), &graph)) == 0);
                REQUIRE(distance_index.distance_in_parent(chain1, 
                        distance_index.get_net(graph.get_handle(n1->id(), true), &graph),
                        distance_index.get_net(graph.get_handle(n8->id(), true), &graph)) == std::numeric_limits<size_t>:: max());
                REQUIRE(distance_index.distance_in_parent(chain1, 
                        distance_index.get_net(graph.get_handle(n1->id(), true), &graph),
                        distance_index.get_net(graph.get_handle(n8->id(), false), &graph)) == std::numeric_limits<size_t>:: max());
                REQUIRE(distance_index.distance_in_parent(chain1, 
                        distance_index.get_net(graph.get_handle(n1->id(), false), &graph),
                        distance_index.get_net(graph.get_handle(n8->id(), false), &graph)) == std::numeric_limits<size_t>:: max());
            }
            SECTION("distance to parent bound is correct for a chain"){
                bool node1_is_start = !distance_index.is_reversed_in_parent(n1_fd);
                REQUIRE(distance_index.distance_to_parent_bound(chain1, node1_is_start, distance_index.flip(n1_fd)) == 0);
                REQUIRE(distance_index.distance_to_parent_bound(chain1, node1_is_start, n1_fd) == std::numeric_limits<size_t>::max());
                net_handle_t n8_rev = distance_index.get_net(graph.get_handle(n8->id(), true), &graph);
                REQUIRE(distance_index.distance_to_parent_bound(chain1, !node1_is_start, distance_index.flip(n8_rev)) == 0);
                REQUIRE(distance_index.distance_to_parent_bound(chain1, !node1_is_start, n8_rev) == std::numeric_limits<size_t>::max());
            }

            SECTION( "The top-level snarl has 3 nodes" ) {

                //The snarl 1,8 has one child (not counting the boundary nodes)
                size_t node_count = 0;
                REQUIRE(distance_index.is_snarl(top_snarl));
                REQUIRE(distance_index.get_depth(top_snarl) == 1);
                net_handle_t child;
                distance_index.for_each_child(top_snarl, [&](const net_handle_t& handle) {
                    node_count++;
                    REQUIRE( distance_index.canonical(distance_index.get_parent(handle))
                            == distance_index.canonical(top_snarl));
                    REQUIRE(distance_index.get_depth(handle) == 2);
                    child=handle;
                    return true;
                });
                
                REQUIRE(node_count == 1);
             
                SECTION("Distances in the top-level snarl is correct"){

                    size_t d_start_start = distance_index.distance_in_parent(top_snarl,
                                                distance_index.get_bound(top_snarl, false, true), 
                                                child);
                    size_t d_start_end = distance_index.distance_in_parent(top_snarl,
                                                distance_index.get_bound(top_snarl, false, true), 
                                                distance_index.flip(child));
                    size_t d_end_start = distance_index.distance_in_parent(top_snarl,
                                                distance_index.get_bound(top_snarl, true, true), 
                                                child);
                    size_t d_end_end = distance_index.distance_in_parent(top_snarl,
                                                distance_index.get_bound(top_snarl, true, true), 
                                                distance_index.flip(child));
                    size_t d_across = distance_index.distance_in_parent(top_snarl,
                                                distance_index.get_bound(top_snarl, false, true), 
                                                distance_index.get_bound(top_snarl, true, true));
                    REQUIRE(d_across == 0);
                    REQUIRE(((d_start_start == 0 && d_start_end == std::numeric_limits<size_t>::max()) ||
                            (d_start_end == 0 && d_start_start == std::numeric_limits<size_t>::max())));
                    REQUIRE(((d_end_start == 0 && d_end_end == std::numeric_limits<size_t>::max()) ||
                            (d_end_end == 0 && d_end_start == std::numeric_limits<size_t>::max())));

                }   
            }
            
            SECTION( "The top-level NetGraph has 3 edges" ) {
                vector<net_handle_t> handles;
                distance_index.for_each_child(top_snarl, [&](const net_handle_t& handle) {
                    handles.emplace_back(handle);
                    REQUIRE( distance_index.canonical(distance_index.get_parent(handle))
                            == distance_index.canonical(top_snarl));
                    return true;
                });
                handles.emplace_back(distance_index.get_bound(top_snarl, false, true));
                handles.emplace_back(distance_index.get_bound(top_snarl, true, true));
                std::set<pair<uint64_t, uint64_t>> adjacencies;
                for (net_handle_t& handle : handles) {
                    distance_index.follow_net_edges(handle, &graph, false, [&](const net_handle_t& other) {
                        adjacencies.insert(adjacency_key(distance_index, handle, other));
                        return true;
                    });
                    distance_index.follow_net_edges(handle, &graph, true, [&](const net_handle_t& other) {
                        adjacencies.insert(adjacency_key(distance_index, other, handle));
                        return true;
                    });
                }

                // The start bound is adjacent to the child chain and to the end
                // bound, and the child chain is adjacent to the end bound.
                REQUIRE(adjacencies.size() == 3);
            }
            SECTION("Get the ancestors of a single node") {
                net_handle_t node6 = distance_index.get_net(graph.get_handle(n6->id(), false), &graph); 
                net_handle_t n6_as_chain = distance_index.get_parent(node6);
                REQUIRE(distance_index.is_chain(n6_as_chain));
                REQUIRE(distance_index.is_trivial_chain(distance_index.canonical(n6_as_chain)));
                REQUIRE(distance_index.is_chain(distance_index.canonical(n6_as_chain)));
                REQUIRE(distance_index.is_trivial_chain(n6_as_chain));
                net_handle_t snarl27 = distance_index.get_parent(n6_as_chain);
                REQUIRE(distance_index.is_snarl(snarl27));
                net_handle_t chain27 = distance_index.get_parent(snarl27);
                REQUIRE(distance_index.is_chain(chain27));
                net_handle_t snarl18 = distance_index.get_parent(chain27);
                REQUIRE(distance_index.is_snarl(snarl18));
                net_handle_t chain18 = distance_index.get_parent(snarl18);
                REQUIRE(distance_index.is_chain(chain18));
                net_handle_t root = distance_index.get_parent(chain18);
                REQUIRE(distance_index.is_root(root));
            }
            SECTION("Depths and parents are correct") {
                net_handle_t node4 = distance_index.get_net(graph.get_handle(n4->id(), false), &graph); 
                REQUIRE(distance_index.get_depth(node4) == 4);

                net_handle_t chain4 = distance_index.get_parent(node4);
                REQUIRE(distance_index.is_chain(chain4));
                REQUIRE(distance_index.is_trivial_chain(chain4));
                REQUIRE(distance_index.get_depth(chain4) == 4);

                net_handle_t snarl35 = distance_index.get_parent(chain4);
                REQUIRE(distance_index.is_snarl(snarl35));
                REQUIRE(distance_index.get_depth(snarl35) == 3);
                
                net_handle_t chain35 = distance_index.get_parent(snarl35);
                REQUIRE(distance_index.is_chain(chain35));
                REQUIRE(distance_index.get_depth(chain35) == 3);

                net_handle_t snarl27 = distance_index.get_parent(chain35);
                REQUIRE(distance_index.is_snarl(snarl27));
                REQUIRE(distance_index.get_depth(snarl27) == 2);
                
                net_handle_t chain27 = distance_index.get_parent(snarl27);
                REQUIRE(distance_index.is_chain(chain27));
                REQUIRE(distance_index.get_depth(chain27) == 2);

                net_handle_t snarl18 = distance_index.get_parent(chain27);
                REQUIRE(distance_index.is_snarl(snarl18));
                REQUIRE(distance_index.get_depth(snarl18) == 1);
                
                net_handle_t chain18 = distance_index.get_parent(snarl18);
                REQUIRE(distance_index.is_chain(chain18));
                REQUIRE(distance_index.get_depth(chain18) == 1);

                net_handle_t root = distance_index.get_parent(chain18);
                REQUIRE(distance_index.is_root(root));
                REQUIRE(distance_index.get_depth(root) == 0);


            }
            SECTION("Minimum distances are correct") {
                REQUIRE(distance_index.minimum_distance(
                         n1->id(), false, 0, n2->id(), false, 0) == 3);
                REQUIRE(distance_index.minimum_distance(
                         n1->id(), false, 0, n8->id(), false, 0) == 3);
                REQUIRE(distance_index.minimum_distance(
                         n1->id(), false, 0, n7->id(), false, 0) == 5);
                REQUIRE(distance_index.minimum_distance(
                         n3->id(), false, 0, n7->id(), false, 0) == 4);
                REQUIRE(distance_index.minimum_distance(
                         n7->id(), true, 0, n3->id(), true, 0) == 4);
                REQUIRE(distance_index.minimum_distance(
                         n2->id(), false, 0, n5->id(), false, 0) == 2);
                REQUIRE(distance_index.minimum_distance(
                         n6->id(), false, 0, n8->id(), false, 1) == 3);
                REQUIRE(distance_index.minimum_distance(
                         n2->id(), false, 0, n6->id(), false, 0) == 1);
                REQUIRE(distance_index.minimum_distance(
                         n7->id(), true, 0, n4->id(), true, 0) == 4);
                REQUIRE(distance_index.minimum_distance(
                         n5->id(), true, 0, n2->id(), true, 0) == 4);
                REQUIRE(distance_index.minimum_distance(
                         n5->id(), true, 0, n2->id(), false, 0) == std::numeric_limits<size_t>::max());
                REQUIRE(distance_index.minimum_distance(
                         n6->id(), false, 0, n5->id(), false, 0) == std::numeric_limits<size_t>::max());
                REQUIRE(distance_index.minimum_distance(
                         n5->id(), false, 0, n6->id(), false, 0) == std::numeric_limits<size_t>::max());
                REQUIRE(distance_index.minimum_distance(
                         n5->id(), true, 0, n6->id(), true, 0) == std::numeric_limits<size_t>::max());
                REQUIRE(distance_index.minimum_distance(
                         n5->id(), false, 0, n6->id(), true, 0) == std::numeric_limits<size_t>::max());
            }
            SECTION("Maximum distances are correct") {
                REQUIRE(distance_index.maximum_distance(
                         n1->id(), false, 0, n2->id(), false, 0) >= 3);
                REQUIRE(distance_index.maximum_distance(
                         n1->id(), false, 0, n8->id(), false, 0) == 13);
                REQUIRE(distance_index.maximum_distance(
                         n1->id(), false, 0, n7->id(), false, 0) >= 12);
                REQUIRE(distance_index.maximum_distance(
                         n3->id(), false, 0, n7->id(), false, 0) >= 4);
                REQUIRE(distance_index.maximum_distance(
                         n7->id(), true, 0, n3->id(), true, 0) >= 4);
                REQUIRE(distance_index.maximum_distance(
                         n2->id(), false, 0, n5->id(), false, 0) >= 2);
                REQUIRE(distance_index.maximum_distance(
                         n6->id(), false, 0, n8->id(), false, 1) >= 3);
                REQUIRE(distance_index.maximum_distance(
                         n2->id(), false, 0, n6->id(), false, 0) >= 1);
                REQUIRE(distance_index.maximum_distance(
                         n7->id(), true, 0, n4->id(), true, 0) >= 4);
                REQUIRE(distance_index.maximum_distance(
                         n5->id(), true, 0, n2->id(), true, 0) >= 4);
                REQUIRE(distance_index.maximum_distance(
                         n5->id(), true, 0, n2->id(), false, 0) == std::numeric_limits<size_t>::max());
                REQUIRE(distance_index.maximum_distance(
                         n6->id(), false, 0, n5->id(), false, 0) == std::numeric_limits<size_t>::max());
                REQUIRE(distance_index.maximum_distance(
                         n5->id(), false, 0, n6->id(), false, 0) == std::numeric_limits<size_t>::max());
                REQUIRE(distance_index.maximum_distance(
                         n5->id(), true, 0, n6->id(), true, 0) == std::numeric_limits<size_t>::max());
                REQUIRE(distance_index.maximum_distance(
                         n5->id(), false, 0, n6->id(), true, 0) == std::numeric_limits<size_t>::max());
            }
            SECTION("Find shortest path") {
                SECTION("Distance traceback") {
                    pair<vector<tuple<net_handle_t, int32_t, int32_t>>,vector<tuple<net_handle_t, int32_t, int32_t>>> traceback;
                    REQUIRE(distance_index.minimum_distance(2, false, 0, 8, false, 0, false, &graph, &traceback) == 3);

                    REQUIRE(traceback.first.size() == 4);
                    REQUIRE(traceback.second.size() == 2);

                    //What the traceback should be
                    vector<tuple<net_handle_t, int32_t, int32_t>> traceback1;
                    net_handle_t node2 = distance_index.get_node_net_handle(n2->id());
                    net_handle_t chain27 = distance_index.canonical(distance_index.get_parent(node2));
                    net_handle_t snarl18 = distance_index.canonical(distance_index.get_parent(chain27));
                    net_handle_t node8 = distance_index.get_node_net_handle(n8->id());
                    net_handle_t chain18 = distance_index.canonical(distance_index.get_parent(node8));

                    traceback1.emplace_back(node2, std::numeric_limits<int32_t>::max(), 1);
                    if (distance_index.is_reversed_in_parent(node2)) {
                        traceback1.emplace_back(chain27, 2, std::numeric_limits<int32_t>::max());
                        if (distance_index.is_reversed_in_parent(node8)) {
                            traceback1.emplace_back(snarl18, std::numeric_limits<int32_t>::min(), std::numeric_limits<int32_t>::max());
                        } else {
                            traceback1.emplace_back(snarl18, std::numeric_limits<int32_t>::max(), std::numeric_limits<int32_t>::min());
                        }
                    } else {
                        traceback1.emplace_back(chain27, std::numeric_limits<int32_t>::max(), 2);
                        if (distance_index.is_reversed_in_parent(node8)) {
                            traceback1.emplace_back(snarl18, 0, std::numeric_limits<int32_t>::max());
                        } else {
                            traceback1.emplace_back(snarl18, std::numeric_limits<int32_t>::max(), 0);
                        }
                    }
                    if (distance_index.is_reversed_in_parent(node8)) {
                        traceback1.emplace_back(chain18, std::numeric_limits<int32_t>::min(), std::numeric_limits<int32_t>::max());
                    } else {
                        traceback1.emplace_back(chain18, 0, std::numeric_limits<int32_t>::max());
                    }

                    vector<tuple<net_handle_t, int32_t, int32_t>> traceback2;
                    traceback2.emplace_back(node8, 1, std::numeric_limits<int32_t>::max());
                    if (distance_index.is_reversed_in_parent(node2)) {
                        traceback2.emplace_back(chain18, std::numeric_limits<int32_t>::max(), std::numeric_limits<int32_t>::min());
                    } else {
                        traceback2.emplace_back(chain18, std::numeric_limits<int32_t>::min(), std::numeric_limits<int32_t>::max());
                    }

                    REQUIRE(traceback.first[0] == traceback1[0]);
                    REQUIRE(traceback.first[1] == traceback1[1]);
                    REQUIRE(traceback.first[2] == traceback1[2]);
                    REQUIRE(traceback.first[3] == traceback1[3]);
                    REQUIRE(traceback.second[0] == traceback2[0]);
                    REQUIRE(traceback.second[1] == traceback2[1]);
                }

                size_t traversal_i = 0;
                vector<pair<handlegraph::handle_t, size_t>> actual_path;
                actual_path.emplace_back(graph.get_handle(6, false), 0);
                actual_path.emplace_back(graph.get_handle(7, false), 1);

                //distance_index.for_each_handle_in_shortest_path(2, false, 8, false, &graph, [&](const handlegraph::handle_t handle, size_t distance) {
                //    REQUIRE(handle == actual_path[traversal_i].first);
                //    REQUIRE(distance == actual_path[traversal_i].second);
                //    traversal_i ++;
                //    return true;
                //});
                //REQUIRE(traversal_i == 2);
            }
            SECTION("Find shortest path") {
                SECTION("Distance traceback") {
                    pair<vector<tuple<net_handle_t, int32_t, int32_t>>,vector<tuple<net_handle_t, int32_t, int32_t>>> traceback;
                    REQUIRE(distance_index.minimum_distance(1, false, 0, 7, false, 0, false, &graph, &traceback) == 5);

                    REQUIRE(traceback.first.size() == 2);
                    REQUIRE(traceback.second.size() == 4);

                    //What the traceback should be
                    net_handle_t node1 = distance_index.get_node_net_handle(n1->id());
                    net_handle_t chain18 = distance_index.canonical(distance_index.get_parent(node1));
                    net_handle_t node7 = distance_index.get_node_net_handle(n7->id());
                    net_handle_t chain27 = distance_index.canonical(distance_index.get_parent(node7));
                    net_handle_t snarl18 = distance_index.canonical(distance_index.get_parent(chain27));


                    vector<tuple<net_handle_t, int32_t, int32_t>> traceback1;
                    traceback1.emplace_back(node1, std::numeric_limits<int32_t>::max(), 3);
                    if (distance_index.is_reversed_in_parent(node7)) {
                        traceback1.emplace_back(chain18, 0, std::numeric_limits<int32_t>::max());
                    } else {
                        traceback1.emplace_back(chain18, std::numeric_limits<int32_t>::max(), 0);
                    }
                    vector<tuple<net_handle_t, int32_t, int32_t>> traceback2;
                    traceback2.emplace_back(node7, 1, std::numeric_limits<int32_t>::max());
                    if (distance_index.is_reversed_in_parent(node7)) {
                        traceback2.emplace_back(chain27, std::numeric_limits<int32_t>::max(), -2);
                        if (distance_index.is_reversed_in_parent(node1)) {
                            traceback2.emplace_back(snarl18, std::numeric_limits<int32_t>::max(), 0);
                        } else {
                            traceback2.emplace_back(snarl18, 0, std::numeric_limits<int32_t>::max());
                        }
                    } else {
                        traceback2.emplace_back(chain27, -2, std::numeric_limits<int32_t>::max());
                        if (distance_index.is_reversed_in_parent(node1)) {
                            traceback2.emplace_back(snarl18, std::numeric_limits<int32_t>::max(), std::numeric_limits<int32_t>::min());
                        } else {
                            traceback2.emplace_back(snarl18, std::numeric_limits<int32_t>::min(), std::numeric_limits<int32_t>::max());
                        }
                    }
                    if (distance_index.is_reversed_in_parent(node1)) {
                        traceback2.emplace_back(chain18, std::numeric_limits<int32_t>::max(), 0);
                    } else {
                        traceback2.emplace_back(chain18, std::numeric_limits<int32_t>::max(), std::numeric_limits<int32_t>::min());
                    }

                    REQUIRE(traceback.first[0] == traceback1[0]);
                    REQUIRE(traceback.first[1] == traceback1[1]);
                    REQUIRE(traceback.second[0] == traceback2[0]);
                    REQUIRE(traceback.second[1] == traceback2[1]);
                    REQUIRE(traceback.second[2] == traceback2[2]);
                    REQUIRE(traceback.second[3] == traceback2[3]);
                }

                size_t traversal_i = 0;
                vector<pair<handlegraph::handle_t, size_t>> actual_path;
                actual_path.emplace_back(graph.get_handle(2, false), 0);
                actual_path.emplace_back(graph.get_handle(6, false), 1);

                //distance_index.for_each_handle_in_shortest_path(1, false, 7, false, &graph, [&](const handlegraph::handle_t handle, size_t distance) {
                //    REQUIRE(handle == actual_path[traversal_i].first);
                //    REQUIRE(distance == actual_path[traversal_i].second);
                //    traversal_i ++;
                //    return true;
                //});
                //REQUIRE(traversal_i == 2);
            }
        
        }
        TEST_CASE( "Snarl decomposition can traverse a simple chain with trivial snarls",
                  "[snarl_distance]" ) {
        
        
            VG graph;
                
            Node* n1 = graph.create_node("GCA");
            Node* n2 = graph.create_node("T");
            Node* n3 = graph.create_node("G");
            Node* n4 = graph.create_node("CTGA");
            Node* n5 = graph.create_node("GCA");
            Node* n6 = graph.create_node("T");
            Node* n7 = graph.create_node("G");
            Node* n8 = graph.create_node("CTGA");
            Node* n9 = graph.create_node("GCA");
            Node* n10 = graph.create_node("T");
            
            Edge* e1 = graph.create_edge(n1, n2);
            Edge* e2 = graph.create_edge(n2, n3);
            Edge* e3 = graph.create_edge(n2, n4);
            Edge* e4 = graph.create_edge(n3, n5);
            Edge* e5 = graph.create_edge(n4, n5);
            Edge* e6 = graph.create_edge(n5, n6);
            Edge* e7 = graph.create_edge(n6, n7);
            Edge* e8 = graph.create_edge(n7, n8);
            Edge* e9 = graph.create_edge(n7, n9);
            Edge* e10 = graph.create_edge(n8, n9);
            Edge* e11 = graph.create_edge(n9, n10);
            
            //get the snarls
            IntegratedSnarlFinder snarl_finder(graph); 
            SnarlDistanceIndex distance_index;
            fill_in_distance_index(&distance_index, &graph, &snarl_finder);
            SECTION("Traversal of top-level chain hits all children") {
                //Should be node 1, node 2, snarl 2-5, node 5, node 6, node 7, snarl 7-9, node 9, node 10
                net_handle_t node1 = distance_index.get_node_net_handle(n1->id());
                net_handle_t node2 = distance_index.get_node_net_handle(n2->id());
                net_handle_t node3 = distance_index.get_node_net_handle(n3->id());
                net_handle_t node4 = distance_index.get_node_net_handle(n4->id());
                net_handle_t node5 = distance_index.get_node_net_handle(n5->id());
                net_handle_t node6 = distance_index.get_node_net_handle(n6->id());
                net_handle_t node7 = distance_index.get_node_net_handle(n7->id());
                net_handle_t node8 = distance_index.get_node_net_handle(n8->id());
                net_handle_t node9 = distance_index.get_node_net_handle(n9->id());
                net_handle_t node10 = distance_index.get_node_net_handle(n10->id());
                net_handle_t snarl25 = distance_index.get_parent(distance_index.get_parent(node3));
                net_handle_t snarl79 = distance_index.get_parent(distance_index.get_parent(node8));
                net_handle_t chain = distance_index.get_parent(node1);
                size_t child_index = 0;
                distance_index.for_each_child(chain, [&](const net_handle_t& child) {
                    if (child_index == 0) {
                        REQUIRE(child == node1);
                    } else if (child_index == 1) {
                        REQUIRE(child == node2);
                    } else if (child_index == 2) {
                        REQUIRE(child == snarl25);
                    } else if (child_index == 3) {
                        REQUIRE(child == node5);
                    } else if (child_index == 4) {
                        REQUIRE(child == node6);
                    } else if (child_index == 5) {
                        REQUIRE(child == node7);
                    } else if (child_index == 6) {
                        REQUIRE(child == snarl79);
                    } else if (child_index == 7) {
                        REQUIRE(child == node9);
                    } else if (child_index == 8) {
                        REQUIRE(child == node10);
                    } else {
                        REQUIRE(false);
                    }
                    child_index++;
                });
                REQUIRE(child_index == 9);
            }
            SECTION("Find shortest path") {
                SECTION("Distance traceback") {
                    pair<vector<tuple<net_handle_t, int32_t, int32_t>>,vector<tuple<net_handle_t, int32_t, int32_t>>> traceback;
                    REQUIRE(distance_index.minimum_distance(1, false, 0, 10, false, 0, false, &graph, &traceback) == 13);
                    REQUIRE(traceback.first.size() == 2);
                    REQUIRE(traceback.second.size() == 2);

                    //What the traceback should be
                    vector<tuple<net_handle_t, int32_t, int32_t>> traceback1;
                    traceback1.emplace_back(distance_index.get_node_net_handle(n1->id()), std::numeric_limits<int32_t>::max(), 3);
                    traceback1.emplace_back(distance_index.get_parent(distance_index.get_node_net_handle(n1->id())), 10, std::numeric_limits<int32_t>::max());

                    vector<tuple<net_handle_t, int32_t, int32_t>> traceback2;
                    traceback2.emplace_back(distance_index.get_node_net_handle(n10->id()), 1, std::numeric_limits<int32_t>::max());
                    traceback2.emplace_back(distance_index.get_parent(distance_index.get_node_net_handle(n1->id())), std::numeric_limits<int32_t>::max(), -10);

                    REQUIRE(traceback.first[0] == traceback1[0]);
                    REQUIRE(traceback.first[1] == traceback1[1]);
                    REQUIRE(traceback.second[0] == traceback2[0]);
                    REQUIRE(traceback.second[1] == traceback2[1]);
                }

                size_t traversal_i = 0;
                vector<pair<handlegraph::handle_t, size_t>> actual_path;
                actual_path.emplace_back(graph.get_handle(2, false), 0);
                actual_path.emplace_back(graph.get_handle(3, false), 1);
                actual_path.emplace_back(graph.get_handle(5, false), 2);
                actual_path.emplace_back(graph.get_handle(6, false), 5);
                actual_path.emplace_back(graph.get_handle(7, false), 6);
                actual_path.emplace_back(graph.get_handle(9, false), 7);

                //distance_index.for_each_handle_in_shortest_path(1, false, 10, false, &graph, [&](const handlegraph::handle_t handle, size_t distance) {
                //    REQUIRE(handle == actual_path[traversal_i].first);
                //    REQUIRE(distance == actual_path[traversal_i].second);
                //    traversal_i ++;
                //    return true;
                //});
                //REQUIRE(traversal_i == 6);
            }
            SECTION("Find shortest path from simple snarl") {
                SECTION("Distance traceback") {
                    pair<vector<tuple<net_handle_t, int32_t, int32_t>>,vector<tuple<net_handle_t, int32_t, int32_t>>> traceback;
                    REQUIRE(distance_index.minimum_distance(3, false, 0, 10, false, 0, false, &graph, &traceback) == 9);
                    REQUIRE(traceback.first.size() == 3);
                    REQUIRE(traceback.second.size() == 2);

                    //What the traceback should be
                    vector<tuple<net_handle_t, int32_t, int32_t>> traceback1;
                    traceback1.emplace_back(distance_index.get_node_net_handle(n3->id()), std::numeric_limits<int32_t>::max(), 1);
                    if (distance_index.is_reversed_in_parent(distance_index.get_node_net_handle(n1->id()))) {
                        //IF the chain is traversed backwards, then distance to start
                        traceback1.emplace_back(distance_index.get_parent(distance_index.get_node_net_handle(n3->id())), 0, std::numeric_limits<int32_t>::max());

                    } else { 
                        traceback1.emplace_back(distance_index.get_parent(distance_index.get_parent(distance_index.get_node_net_handle(n3->id()))), std::numeric_limits<int32_t>::max(), 0);
                    }
                    traceback1.emplace_back(distance_index.get_parent(distance_index.get_node_net_handle(n1->id())), 8, std::numeric_limits<int32_t>::max());

                    vector<tuple<net_handle_t, int32_t, int32_t>> traceback2;
                    traceback2.emplace_back(distance_index.get_node_net_handle(n10->id()), 1, std::numeric_limits<int32_t>::max());
                    traceback2.emplace_back(distance_index.get_parent(distance_index.get_node_net_handle(n1->id())), std::numeric_limits<int32_t>::max(), -8);

                    REQUIRE(traceback.first[0] == traceback1[0]);
                    REQUIRE(traceback.first[1] == traceback1[1]);
                    REQUIRE(traceback.first[2] == traceback1[2]);
                    REQUIRE(traceback.second[0] == traceback2[0]);
                    REQUIRE(traceback.second[1] == traceback2[1]);
                }

                size_t traversal_i = 0;
                vector<pair<handlegraph::handle_t, size_t>> actual_path;
                actual_path.emplace_back(graph.get_handle(5, false), 0);
                actual_path.emplace_back(graph.get_handle(6, false), 3);
                actual_path.emplace_back(graph.get_handle(7, false), 4);
                actual_path.emplace_back(graph.get_handle(9, false), 5);

                //distance_index.for_each_handle_in_shortest_path(3, false, 10, false, &graph, [&](const handlegraph::handle_t handle, size_t distance) {
                //    REQUIRE(handle == actual_path[traversal_i].first);
                //    REQUIRE(distance == actual_path[traversal_i].second);
                //    traversal_i ++;
                //    return true;
                //});
                //REQUIRE(traversal_i == 4);
            }
        }
  
        TEST_CASE( "Snarl decomposition can handle start-start connectivity",
                  "[snarl_distance]" ) {
        
        
            // This graph will have a snarl from 1 to 8, a snarl from 2 to 7,
            // and a snarl from 3 to 5, all nested in each other.
            VG graph;
                
            Node* n1 = graph.create_node("GCA");
            Node* n2 = graph.create_node("T");
            Node* n3 = graph.create_node("G");
            Node* n4 = graph.create_node("CTGA");
            Node* n5 = graph.create_node("GCA");
            Node* n6 = graph.create_node("T");
            Node* n7 = graph.create_node("G");
            Node* n8 = graph.create_node("CTGA");
            
            Edge* e1 = graph.create_edge(n1, n2);
            Edge* e2 = graph.create_edge(n1, n8);
            Edge* e3 = graph.create_edge(n2, n3);
            Edge* e4 = graph.create_edge(n2, n6);
            Edge* e5 = graph.create_edge(n3, n4);
            // Add an extra reversing edge so you can leave out the start
            Edge* eRev = graph.create_edge(n3, n3, false, true);
            Edge* e6 = graph.create_edge(n3, n5);
            Edge* e7 = graph.create_edge(n4, n5);
            Edge* e8 = graph.create_edge(n5, n7);
            Edge* e9 = graph.create_edge(n6, n7);
            Edge* e10 = graph.create_edge(n7, n8);
            
            IntegratedSnarlFinder snarl_finder(graph); 
            SnarlDistanceIndex distance_index;
            fill_in_distance_index(&distance_index, &graph, &snarl_finder);
            
            SECTION( "A connectivity-ignoring net graph ignores connectivity" ) {
            
                //Handle for first node facing in
                net_handle_t n1_fd = distance_index.get_net(graph.get_handle(1, false), &graph); 
                //Handle for top level chain of just one node
                net_handle_t chain1 = distance_index.get_parent(n1_fd);
                REQUIRE(distance_index.is_chain(chain1));
                size_t child_i = 0;
                vector<net_handle_t> child_handles;//This should be start node, snarl, end node
                distance_index.for_each_child(chain1, [&](const net_handle_t& child) {
                    if (child_i == 0) {
                        REQUIRE(distance_index.is_node(child));
                        REQUIRE(graph.get_id(distance_index.get_handle(child, &graph)) == 1);
                    } else if (child_i == 1) {
                        REQUIRE(distance_index.is_snarl(child));
                        child_handles.emplace_back(child);
                    } else if (child_i == 2) {
                        REQUIRE(distance_index.is_node(child));
                        REQUIRE(graph.get_id(distance_index.get_handle(child, &graph)) == 8);
                    } else {
                        //The chain should only contain two nodes and a snarl
                        REQUIRE(false);
                    }
                    REQUIRE( distance_index.canonical(distance_index.get_parent(child))
                            == distance_index.canonical(chain1));
                    child_i++;
                    return true;
                });

                //Get a net_handle for the top-level snarl
                net_handle_t& top_snarl = child_handles[0];
                
                SECTION( "The top-level NetGraph has 3 nodes" ) {

                    size_t node_count = 0;
                    distance_index.for_each_child(top_snarl, [&](const net_handle_t& handle) {
                        node_count++;
                        REQUIRE( distance_index.canonical(distance_index.get_parent(handle))
                            == distance_index.canonical(top_snarl));
                        return true;
                    });
                    
                    REQUIRE(node_count == 1);

                }
                
                SECTION( "The top-level NetGraph has 4 adjacencies between traversals" ) {

                    vector<net_handle_t> handles;
                    distance_index.for_each_child(top_snarl, [&](const net_handle_t& handle) {
                        handles.emplace_back(handle);
                        REQUIRE( distance_index.canonical(distance_index.get_parent(handle))
                            == distance_index.canonical(top_snarl));
                        return true;
                    });
                    handles.emplace_back(distance_index.get_bound(top_snarl, false, true));
                    handles.emplace_back(distance_index.get_bound(top_snarl, true, true));

                    std::set<pair<uint64_t, uint64_t>> adjacencies;
                    for (net_handle_t& handle : handles) {
                        distance_index.follow_net_edges(handle, &graph, false, [&](const net_handle_t& other) {
                            adjacencies.insert(adjacency_key(distance_index, handle, other));
                            return true;
                        });
                        distance_index.follow_net_edges(handle, &graph, true, [&](const net_handle_t& other) {
                            adjacencies.insert(adjacency_key(distance_index, other, handle));
                            return true;
                        });
                    }

                    // The start bound is adjacent to the child chain and to the end
                    // bound, and the child chain is adjacent to the end bound. The
                    // self-loop on the end of node 3 lets a walk turn around in the
                    // child chain, so the start bound is also adjacent to the child
                    // chain's traversal from its start back to its start.
                    REQUIRE(adjacencies.size() == 4);
                }
            }
            
            SECTION("Distances within snarl 3,5 are correct") {
                net_handle_t chain4 = distance_index.get_parent(distance_index.get_net(graph.get_handle(4, false), &graph));
                REQUIRE(distance_index.is_trivial_chain(chain4));
                REQUIRE(distance_index.is_chain(chain4));
                net_handle_t snarl_3_5 = distance_index.get_parent(chain4);
                REQUIRE(distance_index.is_snarl(snarl_3_5));
                net_handle_t start_in = distance_index.get_bound(snarl_3_5, false, true);
                net_handle_t end_in = distance_index.get_bound(snarl_3_5, true, true);
                if (distance_index.node_id(start_in) == n5->id()) {
                    net_handle_t tmp = start_in;
                    start_in = end_in;
                    end_in = tmp;
                }

                REQUIRE(distance_index.distance_in_parent(snarl_3_5, start_in, start_in) == 0);
                REQUIRE(distance_index.distance_in_parent(snarl_3_5, end_in, end_in) == std::numeric_limits<size_t>::max());
                REQUIRE(distance_index.distance_in_parent(snarl_3_5, start_in, end_in) == 0);
                REQUIRE(distance_index.distance_in_parent(snarl_3_5, end_in, start_in) == 0);
            }

            SECTION("Distances within snarl 2,7 are correct") {
                net_handle_t chain6 = distance_index.get_parent(distance_index.get_net(graph.get_handle(6, false), &graph));
                REQUIRE(distance_index.is_trivial_chain(chain6));
                REQUIRE(distance_index.is_chain(chain6));
                net_handle_t snarl_2_7 = distance_index.get_parent(chain6);
                REQUIRE(distance_index.is_snarl(snarl_2_7));
                net_handle_t start_in = distance_index.get_bound(snarl_2_7, false, true);
                net_handle_t end_in = distance_index.get_bound(snarl_2_7, true, true);
                REQUIRE((distance_index.node_id(start_in) == 2 || distance_index.node_id(start_in) == 7));
                REQUIRE((distance_index.node_id(end_in) == 2 || distance_index.node_id(end_in) == 7));
                if (distance_index.node_id(start_in) == n7->id()) {
                    net_handle_t tmp = start_in;
                    start_in = end_in;
                    end_in = tmp;
                }

                REQUIRE(distance_index.distance_in_parent(snarl_2_7, start_in, start_in) == 2);
                REQUIRE(distance_index.distance_in_parent(snarl_2_7, end_in, end_in) == std::numeric_limits<size_t>::max());
                REQUIRE(distance_index.distance_in_parent(snarl_2_7, start_in, end_in) == 1);
                REQUIRE(distance_index.distance_in_parent(snarl_2_7, end_in, start_in) == 1);
            }
            SECTION("Minimum distances are correct") {
                REQUIRE(distance_index.minimum_distance(
                         n1->id(), false, 0, n8->id(), false, 0) == 3);
                REQUIRE(distance_index.minimum_distance(
                         n1->id(), false, 0, n7->id(), false, 0) == 5);
                REQUIRE(distance_index.minimum_distance(
                         n3->id(), false, 0, n7->id(), false, 0) == 4);
                REQUIRE(distance_index.minimum_distance(
                         n7->id(), true, 0, n3->id(), true, 0) == 4);
                REQUIRE(distance_index.minimum_distance(
                         n2->id(), false, 0, n5->id(), false, 0) == 2);
                REQUIRE(distance_index.minimum_distance(
                         n6->id(), false, 0, n8->id(), false, 1) == 3);
                REQUIRE(distance_index.minimum_distance(
                         n2->id(), false, 0, n6->id(), false, 0) == 1);
                REQUIRE(distance_index.minimum_distance(
                         n7->id(), true, 0, n4->id(), true, 0) == 4);
                REQUIRE(distance_index.minimum_distance(
                         n5->id(), true, 0, n2->id(), true, 0) == 4);
                REQUIRE(distance_index.minimum_distance(
                         n3->id(), false, 0, n3->id(), true, 0) == 1);
                REQUIRE(distance_index.minimum_distance(
                         n2->id(), false, 0, n2->id(), true, 0) == 3);
                REQUIRE(distance_index.minimum_distance(
                         n1->id(), false, 0, n1->id(), true, 0) == 7);
                REQUIRE(distance_index.minimum_distance(
                         n1->id(), false, 0, n3->id(), true, 0) == 5);
                REQUIRE(distance_index.minimum_distance(
                         n5->id(), true, 0, n2->id(), false, 0) == std::numeric_limits<size_t>::max());
                REQUIRE(distance_index.minimum_distance(
                         n6->id(), false, 0, n5->id(), false, 0) == std::numeric_limits<size_t>::max());
            }
            /*
             * TODO: SHould we allow a netgraph that respects internal connectivity?
            SECTION( "A connectivity-respecting net graph allows more traversals" ) {
            
                // Make a connectivity-respecting graph
                NetGraph net_graph(top_snarl.start(), top_snarl.end(), top_chains, top_unary_snarls, &graph, true);
                
                SECTION( "The top-level NetGraph has 3 nodes" ) {
                    unordered_set<handle_t> nodes;
                    size_t node_count = 0;
                    net_graph.for_each_handle([&](const handle_t& handle) {
                        nodes.insert(handle);
                        node_count++;
                    });
                    REQUIRE(nodes.size() == node_count);
                    
                    REQUIRE(nodes.size() == 3);
                    
                    SECTION( "The nodes are numbered 1, 2, and 8" ) {
                        REQUIRE(nodes.count(net_graph.get_handle(1, false)) == 1);
                        REQUIRE(nodes.count(net_graph.get_handle(2, false)) == 1);
                        REQUIRE(nodes.count(net_graph.get_handle(8, false)) == 1);
                    }
                }
                
                SECTION( "The top-level NetGraph has 4 adjacencies between traversals" ) {
                    unordered_set<pair<handle_t, handle_t>> edges;
                    for (auto& id : {1, 2, 8}) {
                        // Go through the nodes we should have manually.
                        handle_t handle = net_graph.get_handle(id, false);
                    
                        // Save all the edges off of each node
                        net_graph.follow_edges(handle, false, [&](const handle_t& other) {
                            edges.insert(net_graph.edge_handle(handle, other));
                        });
                        net_graph.follow_edges(handle, true, [&](const handle_t& other) {
                            edges.insert(net_graph.edge_handle(other, handle));
                        });
                    }
                    
                    REQUIRE(edges.size() == 4);
                    
#ifdef debug
                    for (auto& edge : edges) {
                        cerr << net_graph.get_id(edge.first) << " " << net_graph.get_is_reverse(edge.first) << " -> "
                            << net_graph.get_id(edge.second) << " " << net_graph.get_is_reverse(edge.second) << endl;
                    }
#endif
                    
                    SECTION( "One edge is from node 1 to node 2 in reverse" ) {
                        REQUIRE(edges.count(net_graph.edge_handle(net_graph.get_handle(1, false),
                            net_graph.get_handle(2, true))) == 1);
                    }
                }
            
            }
            */
        
        }

        
        TEST_CASE( "Snarl decomposition can handle end-end connectivity",
                  "[snarl_distance]" ) {
        
        
            // This graph will have a snarl from 1 to 8, a snarl from 2 to 7,
            // and a snarl from 3 to 5, all nested in each other.
            VG graph;
                
            Node* n1 = graph.create_node("GCA");
            Node* n2 = graph.create_node("T");
            Node* n3 = graph.create_node("G");
            Node* n4 = graph.create_node("CTGA");
            Node* n5 = graph.create_node("GCA");
            Node* n6 = graph.create_node("T");
            Node* n7 = graph.create_node("G");
            Node* n8 = graph.create_node("CTGA");
            
            Edge* e1 = graph.create_edge(n1, n2);
            Edge* e2 = graph.create_edge(n1, n8);
            Edge* e3 = graph.create_edge(n2, n3);
            Edge* e4 = graph.create_edge(n2, n6);
            Edge* e5 = graph.create_edge(n3, n4);
            // Add an extra reversing edge so you can leave out the end
            Edge* eRev = graph.create_edge(n4, n4, true, false);
            Edge* e6 = graph.create_edge(n3, n5);
            Edge* e7 = graph.create_edge(n4, n5);
            Edge* e8 = graph.create_edge(n5, n7);
            Edge* e9 = graph.create_edge(n6, n7);
            Edge* e10 = graph.create_edge(n7, n8);
            
            IntegratedSnarlFinder snarl_finder(graph); 
            SnarlDistanceIndex distance_index;
            fill_in_distance_index(&distance_index, &graph, &snarl_finder);
            
            
            SECTION( "A connectivity-ignoring net graph ignores connectivity" ) {
            
                //Handle for first node facing in
                net_handle_t n1_fd = distance_index.get_net(graph.get_handle(1, false), &graph); 
                //Handle for top level chain of just one node
                net_handle_t chain1 = distance_index.get_parent(n1_fd);
                REQUIRE(distance_index.is_chain(chain1));
                size_t child_i = 0;
                vector<net_handle_t> child_handles;//This should be start node, snarl, end node
                distance_index.for_each_child(chain1, [&](const net_handle_t& child) {
                    if (child_i == 0) {
                        REQUIRE(distance_index.is_node(child));
                        REQUIRE(graph.get_id(distance_index.get_handle(child, &graph)) == 1);
                    } else if (child_i == 1) {
                        REQUIRE(distance_index.is_snarl(child));
                        child_handles.emplace_back(child);
                    } else if (child_i == 2) {
                        REQUIRE(distance_index.is_node(child));
                        REQUIRE(graph.get_id(distance_index.get_handle(child, &graph)) == 8);
                    } else {
                        //The chain should only contain two nodes and a snarl
                        REQUIRE(false);
                    }
                    REQUIRE( distance_index.canonical(distance_index.get_parent(child))
                            == distance_index.canonical(chain1));
                    child_i++;
                    return true;
                });

                //Get a net_handle for the top-level snarl
                net_handle_t& top_snarl = child_handles[0];
                
                SECTION( "The top-level NetGraph has 3 nodes" ) {

                    size_t node_count = 0;
                    distance_index.for_each_child(top_snarl, [&](const net_handle_t& handle) {
                        node_count++;
                        REQUIRE( distance_index.canonical(distance_index.get_parent(handle))
                            == distance_index.canonical(top_snarl));
                        return true;
                    });
                    
                    REQUIRE(node_count == 1);

                }
                
                SECTION( "The top-level NetGraph has 4 adjacencies between traversals" ) {
                    vector<net_handle_t> handles;
                    distance_index.for_each_child(top_snarl, [&](const net_handle_t& handle) {
                        handles.emplace_back(handle);
                        REQUIRE( distance_index.canonical(distance_index.get_parent(handle))
                            == distance_index.canonical(top_snarl));
                        return true;
                    });
                    handles.emplace_back(distance_index.get_bound(top_snarl, false, true));
                    handles.emplace_back(distance_index.get_bound(top_snarl, true, true));

                    std::set<pair<uint64_t, uint64_t>> adjacencies;
                    for (net_handle_t& handle : handles) {
                        distance_index.follow_net_edges(handle, &graph, false, [&](const net_handle_t& other) {
                            adjacencies.insert(adjacency_key(distance_index, handle, other));
                            return true;
                        });
                        distance_index.follow_net_edges(handle, &graph, true, [&](const net_handle_t& other) {
                            adjacencies.insert(adjacency_key(distance_index, other, handle));
                            return true;
                        });
                    }

                    // The start bound is adjacent to the child chain and to the end
                    // bound, and the child chain is adjacent to the end bound. The
                    // self-loop on the start of node 4 lets a walk turn around in the
                    // child chain, so the child chain's traversal from its end back to
                    // its end is also adjacent to the end bound.
                    REQUIRE(adjacencies.size() == 4);
                }
            }
            
            SECTION("Distances in snarl 3 5 are correct") {
                net_handle_t chain_4 = distance_index.get_parent(distance_index.get_net(graph.get_handle(4, false), &graph));
                REQUIRE(distance_index.is_chain(chain_4));
                REQUIRE(distance_index.is_trivial_chain(chain_4));
                net_handle_t snarl_3_5 = distance_index.get_parent(chain_4);
                REQUIRE(distance_index.is_snarl(snarl_3_5));
                net_handle_t start_in = distance_index.get_bound(snarl_3_5, false, true);
                net_handle_t end_in = distance_index.get_bound(snarl_3_5, true, true);
                if (distance_index.node_id(start_in) == n5->id()) {
                    net_handle_t temp = start_in;
                    start_in = end_in;
                    end_in = temp;
                }
                REQUIRE(distance_index.distance_in_parent(snarl_3_5, distance_index.flip(chain_4), distance_index.flip(chain_4)) == 0);
                REQUIRE(distance_index.distance_in_parent(snarl_3_5, end_in, end_in) == 8);
                REQUIRE(distance_index.distance_in_parent(snarl_3_5, start_in, start_in) == std::numeric_limits<size_t>::max());


            }
            SECTION("Distances in chain 2 7 are correct") {
                net_handle_t chain_6 = distance_index.get_parent(distance_index.get_net(graph.get_handle(6, false), &graph));
                REQUIRE(distance_index.is_chain(chain_6));
                REQUIRE(distance_index.is_trivial_chain(chain_6));
                net_handle_t snarl_2_7 = distance_index.get_parent(chain_6);
                REQUIRE(distance_index.is_snarl(snarl_2_7));
                net_handle_t chain_2_7 = distance_index.get_parent(snarl_2_7);
                net_handle_t start_in = distance_index.get_bound(chain_2_7, false, true);
                net_handle_t end_in = distance_index.get_bound(chain_2_7, true, true);
                if (distance_index.node_id(start_in) == n7->id()) {
                    net_handle_t temp = start_in;
                    start_in = end_in;
                    end_in = temp;
                }
                REQUIRE (distance_index.distance_in_parent(chain_2_7, end_in, end_in) == 14);


            }
            SECTION("Minimum distances are correct") {
                REQUIRE(distance_index.minimum_distance(
                         n1->id(), false, 0, n8->id(), false, 0) == 3);
                REQUIRE(distance_index.minimum_distance(
                         n1->id(), false, 0, n7->id(), false, 0) == 5);
                REQUIRE(distance_index.minimum_distance(
                         n3->id(), false, 0, n7->id(), false, 0) == 4);
                REQUIRE(distance_index.minimum_distance(
                         n7->id(), true, 0, n3->id(), true, 0) == 4);
                REQUIRE(distance_index.minimum_distance(
                         n2->id(), false, 0, n5->id(), false, 0) == 2);
                REQUIRE(distance_index.minimum_distance(
                         n6->id(), false, 0, n8->id(), false, 1) == 3);
                REQUIRE(distance_index.minimum_distance(
                         n5->id(), true, 0, n2->id(), true, 0) == 4);
                REQUIRE(distance_index.minimum_distance(
                         n5->id(), true, 0, n2->id(), false, 0) == std::numeric_limits<size_t>::max());
                REQUIRE(distance_index.minimum_distance(
                         n6->id(), false, 0, n5->id(), false, 0) == std::numeric_limits<size_t>::max());
                REQUIRE(distance_index.minimum_distance(
                         n4->id(), true, 0, n4->id(), false, 0) == 4);
                REQUIRE(distance_index.minimum_distance(
                         n5->id(), true, 0, n4->id(), false, 0) == 7);
                REQUIRE(distance_index.minimum_distance(
                         n7->id(), true, 0, n8->id(), false, 0) == 16);
            }
                   
        } 
        TEST_CASE( "Ranks are given correctly for DAG with a tip",
                  "[snarl_distance]" ) {
            SECTION( "node tip oriented forward" ) {
                VG graph;
                
                Node* n1 = graph.create_node("GCA");
                Node* n2 = graph.create_node("T");
                Node* n3 = graph.create_node("G");
                Node* n4 = graph.create_node("C");
                Node* n5 = graph.create_node("CTGA");
                
                Edge* e1 = graph.create_edge(n1, n3);
                Edge* e2 = graph.create_edge(n3, n5);
                Edge* e3 = graph.create_edge(n4, n3);
                Edge* e4 = graph.create_edge(n4, n5);
                Edge* e5 = graph.create_edge(n3, n2);
                Edge* e6 = graph.create_edge(n2, n5);
                
                IntegratedSnarlFinder snarl_finder(graph); 
                SnarlDistanceIndex distance_index;
                fill_in_distance_index(&distance_index, &graph, &snarl_finder);

                net_handle_t chain2 = distance_index.get_parent(distance_index.get_node_net_handle(n2->id()));
                net_handle_t chain3 = distance_index.get_parent(distance_index.get_node_net_handle(n3->id()));
                net_handle_t snarl_start = distance_index.get_node_from_sentinel(
                    distance_index.get_bound(distance_index.get_parent(chain2), false, true));
                if (distance_index.node_id(snarl_start) == 1) {
                    // Node 2 is strictly after node 3
                    REQUIRE(distance_index.get_rank_in_parent(chain2) > distance_index.get_rank_in_parent(chain3));
                } else {
                    cerr << "Snarl is reversed so this test is no longer valid" << endl;
                }
            }
            SECTION( "node tip oriented backward" ) {
                VG graph;
                
                Node* n1 = graph.create_node("GCA");
                Node* n2 = graph.create_node("T");
                Node* n3 = graph.create_node("G");
                Node* n4 = graph.create_node("C");
                Node* n5 = graph.create_node("CTGA");
                
                Edge* e1 = graph.create_edge(n1, n3);
                Edge* e2 = graph.create_edge(n3, n5);
                Edge* e3 = graph.create_edge(n4, n3, true, false);
                Edge* e4 = graph.create_edge(n4, n5, true, false);
                Edge* e5 = graph.create_edge(n3, n2);
                Edge* e6 = graph.create_edge(n2, n5);
                
                IntegratedSnarlFinder snarl_finder(graph); 
                SnarlDistanceIndex distance_index;
                fill_in_distance_index(&distance_index, &graph, &snarl_finder);

                net_handle_t chain2 = distance_index.get_parent(distance_index.get_node_net_handle(n2->id()));
                net_handle_t chain3 = distance_index.get_parent(distance_index.get_node_net_handle(n3->id()));
                net_handle_t snarl_start = distance_index.get_node_from_sentinel(
                    distance_index.get_bound(distance_index.get_parent(chain2), false, true));
                if (distance_index.node_id(snarl_start) == 1) {
                    // Node 2 is strictly after node 3
                    REQUIRE(distance_index.get_rank_in_parent(chain2) > distance_index.get_rank_in_parent(chain3));
                } else {
                    cerr << "Snarl is reversed so this test is no longer valid" << endl;
                }
            }
            SECTION( "chain tip oriented forward" ) {
                VG graph;
                
                Node* n1 = graph.create_node("GCA");
                Node* n2 = graph.create_node("T");
                Node* n3 = graph.create_node("G");
                Node* n4 = graph.create_node("C");
                Node* n5 = graph.create_node("CTGA");
                Node* n6 = graph.create_node("A");
                
                Edge* e1 = graph.create_edge(n1, n3);
                Edge* e2 = graph.create_edge(n3, n5);
                Edge* e3 = graph.create_edge(n4, n3);
                Edge* e4 = graph.create_edge(n4, n5);
                Edge* e5 = graph.create_edge(n3, n2);
                Edge* e6 = graph.create_edge(n2, n5);
                Edge* e7 = graph.create_edge(n6, n4);
                
                IntegratedSnarlFinder snarl_finder(graph); 
                SnarlDistanceIndex distance_index;
                fill_in_distance_index(&distance_index, &graph, &snarl_finder);

                net_handle_t chain2 = distance_index.get_parent(distance_index.get_node_net_handle(n2->id()));
                net_handle_t chain3 = distance_index.get_parent(distance_index.get_node_net_handle(n3->id()));
                net_handle_t snarl_start = distance_index.get_node_from_sentinel(
                    distance_index.get_bound(distance_index.get_parent(chain2), false, true));
                if (distance_index.node_id(snarl_start) == 1) {
                    // Node 2 is strictly after node 3
                    REQUIRE(distance_index.get_rank_in_parent(chain2) > distance_index.get_rank_in_parent(chain3));
                } else {
                    cerr << "Snarl is reversed so this test is no longer valid" << endl;
                }
            }
            SECTION( "chain tip oriented backward" ) {
                VG graph;
                
                Node* n1 = graph.create_node("GCA");
                Node* n2 = graph.create_node("T");
                Node* n3 = graph.create_node("G");
                Node* n4 = graph.create_node("C");
                Node* n5 = graph.create_node("CTGA");
                Node* n6 = graph.create_node("A");
                
                Edge* e1 = graph.create_edge(n1, n3);
                Edge* e2 = graph.create_edge(n3, n5);
                Edge* e3 = graph.create_edge(n4, n3, true, false);
                Edge* e4 = graph.create_edge(n4, n5, true, false);
                Edge* e5 = graph.create_edge(n3, n2);
                Edge* e6 = graph.create_edge(n2, n5);
                Edge* e7 = graph.create_edge(n6, n4, false, true);
                
                IntegratedSnarlFinder snarl_finder(graph); 
                SnarlDistanceIndex distance_index;
                fill_in_distance_index(&distance_index, &graph, &snarl_finder);

                net_handle_t chain2 = distance_index.get_parent(distance_index.get_node_net_handle(n2->id()));
                net_handle_t chain3 = distance_index.get_parent(distance_index.get_node_net_handle(n3->id()));
                net_handle_t snarl_start = distance_index.get_node_from_sentinel(
                    distance_index.get_bound(distance_index.get_parent(chain2), false, true));
                if (distance_index.node_id(snarl_start) == 1) {
                    // Node 2 is strictly after node 3
                    REQUIRE(distance_index.get_rank_in_parent(chain2) > distance_index.get_rank_in_parent(chain3));
                } else {
                    cerr << "Snarl is reversed so this test is no longer valid" << endl;
                }
            }
        } 
        TEST_CASE( "Snarl decomposition can handle chains with nodes in different directions",
                  "[snarl_distance]" ) {
        
        
            // This graph will have a snarl from 1 to 8, a snarl from 2 to 7,
            // and a snarl from 3 to 5, all nested in each other.
            VG graph;
                
            Node* n1 = graph.create_node("GCA");
            Node* n2 = graph.create_node("T");
            Node* n3 = graph.create_node("G");
            Node* n4 = graph.create_node("CTGA");
            Node* n5 = graph.create_node("GCA");
            Node* n6 = graph.create_node("T");
            Node* n7 = graph.create_node("G");
            Node* n8 = graph.create_node("CTGA");
            Node* n9 = graph.create_node("GCA");
            Node* n10 = graph.create_node("T");
            Node* n11 = graph.create_node("G");
            
            Edge* e1 = graph.create_edge(n1, n2, true, true);
            Edge* e2 = graph.create_edge(n1, n3, true, true);
            Edge* e3 = graph.create_edge(n2, n4, true, true);
            Edge* e4 = graph.create_edge(n3, n4, true, true);
            Edge* e5 = graph.create_edge(n4, n5, true, false);
            Edge* e6 = graph.create_edge(n5, n6);
            Edge* e7 = graph.create_edge(n5, n7);
            Edge* e8 = graph.create_edge(n6, n8);
            Edge* e9 = graph.create_edge(n7, n8);
            Edge* e10 = graph.create_edge(n8, n9);
            Edge* e11 = graph.create_edge(n8, n10);
            Edge* e12 = graph.create_edge(n9, n11);
            Edge* e13 = graph.create_edge(n10, n11);
            
            IntegratedSnarlFinder snarl_finder(graph); 
            SnarlDistanceIndex distance_index;
            fill_in_distance_index(&distance_index, &graph, &snarl_finder);
            
            
            SECTION ("Traversing the top-level chain hits all the nodes in the correct orientation" ) {
                net_handle_t root = distance_index.get_root();
                net_handle_t chain;
                distance_index.for_each_child(root, [&](const net_handle_t& child) {
                    chain = child;
                });
                net_handle_t node1 = distance_index.get_node_net_handle(n1->id());
                REQUIRE(chain == distance_index.get_parent(node1));
                net_handle_t current = distance_index.flip(node1);
                net_handle_t node11 = distance_index.get_node_net_handle(n11->id());

                net_handle_t n1 = distance_index.flip(distance_index.get_node_net_handle(n4->id()));
                net_handle_t n2 = distance_index.get_node_net_handle(n5->id());
                net_handle_t n3 = distance_index.get_node_net_handle(n8->id());

                size_t i = 0;
                while (current != node11) {
                    net_handle_t next_current;
                    distance_index.follow_net_edges(current, &graph, false, [&](const net_handle_t& next) {
                        next_current = next; 
                    });
                    current = next_current;

                    if (i == 1) {
                        //First next thing we see is a snarl, then node 4  
                        REQUIRE(current == n1);
                    } else if (i == 2) {
                        //Then  node 5
                        REQUIRE(current == n2);
                    } else if (i == 4) {
                        //Then a snarl then node 8
                        REQUIRE(current == n3);
                    } else if (i == 6) {
                        REQUIRE(current == node11);
                    } else if (i < 6) {
                        REQUIRE(distance_index.is_snarl(current));
                    } else {
                        //Otherwise it went too far
                        REQUIRE(false);
                    }
                    i++;
                }


            }
        } 
        
        /*TOOD: This had a weird snarl decomposition
        TEST_CASE( "Snarl decomposition can handle disconnected chain bounds",
                  "[snarl_distance]" ) {
        
        
            // We will have a snarl 1 to 2, and within it a chain of 3 to 4 and
            // 4 to 5 (both trivial)
            VG graph;
                
            Node* n1 = graph.create_node("GCA");
            Node* n2 = graph.create_node("T");
            Node* n3 = graph.create_node("G");
            Node* n4 = graph.create_node("CTGA");
            Node* n5 = graph.create_node("GCA");
            
            Edge* e1 = graph.create_edge(n1, n2);
            Edge* e2 = graph.create_edge(n3, n4);
            Edge* e3 = graph.create_edge(n4, n5);
            
            for (bool do_start : {false, true}) {
            
                // Attach only start or end of chain to parent snarl
                Edge* e4 = do_start ? graph.create_edge(n1, n3) : graph.create_edge(n5, n2);
                
                //get the snarls
                IntegratedSnarlFinder snarl_finder(graph); 
                SnarlDistanceIndex distance_index;
                fill_in_distance_index(&distance_index, &graph, &snarl_finder);
                
                //Handle for first node facing in
                net_handle_t n1_fd = distance_index.get_net(graph.get_handle(1, false), &graph); 
                //Handle for top level chain of just one node
                net_handle_t chain1 = distance_index.get_parent(n1_fd);
                REQUIRE(distance_index.is_chain(chain1));
                size_t child_i = 0;
                vector<net_handle_t> child_handles;//This should be start node, snarl, end node
                distance_index.for_each_child(chain1, [&](const net_handle_t& child) {
                    if (child_i == 0) {
                        REQUIRE(distance_index.is_node(child));
                        REQUIRE(graph.get_id(distance_index.get_handle(child, &graph)) == 1);
                    } else if (child_i == 1) {
                        REQUIRE(distance_index.is_snarl(child));
                        child_handles.emplace_back(child);
                    } else if (child_i == 2) {
                        REQUIRE(distance_index.is_node(child));
                        REQUIRE(graph.get_id(distance_index.get_handle(child, &graph)) == 8);
                    } else {
                        //The chain should only contain two nodes and a snarl
                        REQUIRE(false);
                    }
                    child_i++;
                });
                //Get a net_handle for the top-level snarl
                net_handle_t& top_snarl = child_handles[0];
                
                SECTION( "The top-level NetGraph has 1 node" ) {

                    size_t node_count = 0;
                    distance_index.for_each_child(child_handles[1], [&](const net_handle_t& handle) {
                        node_count++;
                    });
                    
                    REQUIRE(node_count == 1);

                }
                 
                SECTION( "The top-level NetGraph has 2 edges" ) {
                    vector<net_handle_t> handles;
                    distance_index.for_each_child(top_snarl, [&](const net_handle_t& handle) {
                        handles.emplace_back(handle);
                    });
                    handles.emplace_back(distance_index.get_bound(top_snarl, false, true));
                    handles.emplace_back(distance_index.get_bound(top_snarl, true, true));


                    unordered_set<pair<net_handle_t, net_handle_t>> edges;
                    for (net_handle_t& handle : handles) {
                        // Go through the nodes we should have manually.
                    
                        // Save all the edges off of each node
                        distance_index.follow_net_edges(handle, &graph, false, [&](const net_handle_t& other) {
                            edges.insert(make_pair(handle, other));
                            return true;
                        });
                        distance_index.follow_net_edges(handle, &graph, true, [&](const net_handle_t& other) {
                            edges.insert(make_pair(other, handle));
                            return true;
                        });
                    }
                    
                    //Double counting I think
                    REQUIRE(edges.size() == 4);
                }
            }
        }
        
        TEST_CASE( "Snarl decomposition can handle no connectivity",
                  "[snarl_distance]" ) {
        
        
            // This graph will have a snarl from 1 to 8, a snarl from 2 to 7,
            // and a snarl from 3 to 5, all nested in each other.
            VG graph;
                
            Node* n1 = graph.create_node("GCA");
            Node* n2 = graph.create_node("T");
            Node* n3 = graph.create_node("G");
            Node* n4 = graph.create_node("CTGA");
            Node* n5 = graph.create_node("GCA");
            Node* n6 = graph.create_node("T");
            Node* n7 = graph.create_node("G");
            Node* n8 = graph.create_node("CTGA");
            
            Edge* e1 = graph.create_edge(n1, n2);
            Edge* e2 = graph.create_edge(n1, n8);
            Edge* e3 = graph.create_edge(n2, n3);
            Edge* e4 = graph.create_edge(n2, n6);
            Edge* e5 = graph.create_edge(n3, n4);
            Edge* e6 = graph.create_edge(n3, n5);
            Edge* e7 = graph.create_edge(n4, n5);
            // Make node 7's start connect to what node 2's end connects to, so the 2 to 7 snarl has two children.
            Edge* e8 = graph.create_edge(n7, n3, true, false);
            Edge* e9 = graph.create_edge(n7, n6, true, false);
            Edge* e10 = graph.create_edge(n7, n8);
            
            //get the snarls
            IntegratedSnarlFinder snarl_finder(graph); 
            SnarlDistanceIndex distance_index;
            fill_in_distance_index(&distance_index, &graph, &snarl_finder);
            
            SECTION( "A connectivity-ignoring net graph ignores connectivity" ) {
            
                //Handle for first node facing in
                net_handle_t n1_fd = distance_index.get_net(graph.get_handle(1, false), &graph); 
                //Handle for top level chain of just one node
                net_handle_t chain1 = distance_index.get_parent(n1_fd);
                REQUIRE(distance_index.is_chain(chain1));
                size_t child_i = 0;
                vector<net_handle_t> child_handles;//This should be start node, snarl, end node
                distance_index.for_each_child(chain1, [&](const net_handle_t& child) {
                    if (child_i == 0) {
                        REQUIRE(distance_index.is_node(child));
                        REQUIRE(graph.get_id(distance_index.get_handle(child, &graph)) == 1);
                    } else if (child_i == 1) {
                        REQUIRE(distance_index.is_snarl(child));
                        child_handles.emplace_back(child);
                    } else if (child_i == 2) {
                        REQUIRE(distance_index.is_node(child));
                        REQUIRE(graph.get_id(distance_index.get_handle(child, &graph)) == 8);
                    } else {
                        //The chain should only contain two nodes and a snarl
                        REQUIRE(false);
                    }
                    child_i++;
                });

                //Get a net_handle for the top-level snarl
                net_handle_t& top_snarl = child_handles[0];
                
                SECTION( "The top-level NetGraph has 3 nodes" ) {

                    size_t node_count = 0;
                    distance_index.for_each_child(top_snarl, [&](const net_handle_t& handle) {
                        node_count++;
                    });
                    
                    REQUIRE(node_count == 1);

                }
                
                SECTION( "The top-level NetGraph has 3 edges" ) {
                    vector<net_handle_t> handles;
                    distance_index.for_each_child(top_snarl, [&](const net_handle_t& handle) {
                        handles.emplace_back(handle);
                    });
                    handles.emplace_back(distance_index.get_bound(top_snarl, false, true));
                    handles.emplace_back(distance_index.get_bound(top_snarl, true, true));


                    unordered_set<pair<net_handle_t, net_handle_t>> edges;
                    for (net_handle_t& handle : handles) {
                        // Go through the nodes we should have manually.
                    
                        // Save all the edges off of each node
                        distance_index.follow_net_edges(handle, &graph, false, [&](const net_handle_t& other) {
                            edges.insert(make_pair(handle, other));
                            return true;
                        });
                        distance_index.follow_net_edges(handle, &graph, true, [&](const net_handle_t& other) {
                            edges.insert(make_pair(other, handle));
                            return true;
                        });
                    }
                    
                    //Double counting I think
                    REQUIRE(edges.size() == 6);
                }
            }
            
            SECTION( "A connectivity-respecting net graph doesn't allow through-traversal" ) {
            
                // Make a connectivity-respecting graph
                NetGraph net_graph(top_snarl.start(), top_snarl.end(), top_chains, top_unary_snarls, &graph, true);
                
                SECTION( "The top-level NetGraph has 3 nodes" ) {
                    unordered_set<handle_t> nodes;
                    size_t node_count = 0;
                    net_graph.for_each_handle([&](const handle_t& handle) {
                        nodes.insert(handle);
                        node_count++;
                    });
                    REQUIRE(nodes.size() == node_count);
                    
                    REQUIRE(nodes.size() == 3);
                    
                    SECTION( "The nodes are numbered 1, 2, and 8" ) {
                        REQUIRE(nodes.count(net_graph.get_handle(1, false)) == 1);
                        REQUIRE(nodes.count(net_graph.get_handle(2, false)) == 1);
                        REQUIRE(nodes.count(net_graph.get_handle(8, false)) == 1);
                    }
                }
                
                SECTION( "The top-level NetGraph has 3 edges looking around node 2" ) {
                    unordered_set<pair<handle_t, handle_t>> edges;
                    for (auto& id : {1, 8}) {
                        // Go through the nodes we should have manually.
                        handle_t handle = net_graph.get_handle(id, false);
                    
                        // Save all the edges off of each node
                        net_graph.follow_edges(handle, false, [&](const handle_t& other) {
                            edges.insert(net_graph.edge_handle(handle, other));
                        });
                        net_graph.follow_edges(handle, true, [&](const handle_t& other) {
                            edges.insert(net_graph.edge_handle(other, handle));
                        });
                    }
                    
                    REQUIRE(edges.size() == 3);
             
#ifdef debug
                    for (auto& edge : edges) {
                        cerr << net_graph.get_id(edge.first) << " " << net_graph.get_is_reverse(edge.first) << " -> "
                            << net_graph.get_id(edge.second) << " " << net_graph.get_is_reverse(edge.second) << endl;
                    }
#endif
                }
                
                SECTION( "The top-level NetGraph has 0 edges looking at node 2" ) {
                    unordered_set<pair<handle_t, handle_t>> edges;
                    for (auto& id : {2}) {
                        // Go through the nodes we should have manually.
                        handle_t handle = net_graph.get_handle(id, false);
                    
                        // Save all the edges off of each node
                        net_graph.follow_edges(handle, false, [&](const handle_t& other) {
                            edges.insert(net_graph.edge_handle(handle, other));
                        });
                        net_graph.follow_edges(handle, true, [&](const handle_t& other) {
                            edges.insert(net_graph.edge_handle(other, handle));
                        });
                    }
                    
                    REQUIRE(edges.size() == 0);
             
#ifdef debug
                    for (auto& edge : edges) {
                        cerr << net_graph.get_id(edge.first) << " " << net_graph.get_is_reverse(edge.first) << " -> "
                            << net_graph.get_id(edge.second) << " " << net_graph.get_is_reverse(edge.second) << endl;
                    }
#endif
                }
            
            }
        
        }
        */
        
        /*  
        TEST_CASE( "NetGraph finds all edges correctly when traversing in all directions",
                  "[snarl_distance]" ) {
        
        
            // This graph will have a snarl from 1 to 8, a snarl from 2 to 7,
            // and a snarl from 3 to 5, all nested in each other.
            VG graph;
                
            Node* n1 = graph.create_node("GCA");
            Node* n2 = graph.create_node("T");
            Node* n3 = graph.create_node("G");
            Node* n4 = graph.create_node("CTGA");
            Node* n5 = graph.create_node("GCA");
            Node* n6 = graph.create_node("T");
            Node* n7 = graph.create_node("G");
            Node* n8 = graph.create_node("CTGA");
            
            Edge* e1 = graph.create_edge(n1, n2);
            Edge* e2 = graph.create_edge(n1, n8);
            Edge* e3 = graph.create_edge(n2, n3);
            Edge* e4 = graph.create_edge(n2, n6);
            Edge* e5 = graph.create_edge(n3, n4);
            // Add an extra reversing edge so you can leave out the start
            Edge* eRev = graph.create_edge(n3, n3, false, true);
            // Add an extra reversing edge so you can leave out the end
            Edge* eRev2 = graph.create_edge(n5, n5, false, true);
            Edge* e6 = graph.create_edge(n3, n5);
            Edge* e7 = graph.create_edge(n4, n5);
            Edge* e8 = graph.create_edge(n5, n7);
            Edge* e9 = graph.create_edge(n6, n7);
            Edge* e10 = graph.create_edge(n7, n8);
            
            // Define the snarls for the top level
            Snarl top_snarl;
            top_snarl.mutable_start()->set_node_id(n1->id());
            top_snarl.mutable_end()->set_node_id(n8->id());
            
            // We have a chain with a snarl in it
            vector<vector<pair<Snarl, bool>>> top_chains;
            top_chains.emplace_back();
            auto& top_chain1 = top_chains.back();
            top_chain1.emplace_back();
            auto& nested_snarl1 = top_chain1.back().first;
            
            // And that snarl has these characteristics
            nested_snarl1.mutable_start()->set_node_id(n2->id());
            nested_snarl1.mutable_end()->set_node_id(n7->id());
            nested_snarl1.set_type(UNCLASSIFIED);
            *nested_snarl1.mutable_parent() = top_snarl;
            nested_snarl1.set_directed_acyclic_net_graph(true);
            // Because we can reverse inside a child, we are start-start and end-end reachable
            nested_snarl1.set_start_self_reachable(true);
            nested_snarl1.set_end_self_reachable(true);
            nested_snarl1.set_start_end_reachable(true);
            
            // We have an empty vector of top-level unary snarls.
            // TODO: should we have any?
            vector<Snarl> top_unary_snarls;
            
            // Make a connectivity-respecting graph
            NetGraph net_graph(top_snarl.start(), top_snarl.end(), top_chains, top_unary_snarls, &graph, true);
        
            // Make a handle to the nested child snarl
            handle_t nested_fwd = net_graph.get_handle(n2->id(), false);
            
            // ANd reverse it
            auto nested_rev = net_graph.flip(nested_fwd);
            
            SECTION( "Forward handle sees 1 fwd and 8 rev on its left" ) {
                unordered_set<handle_t> seen;
                net_graph.follow_edges(nested_fwd, true, [&](const handle_t& other) {
                    seen.insert(other);
                });
                
                REQUIRE(seen.size() == 2);
                REQUIRE(seen.count(net_graph.get_handle(n1->id(), false)) == 1);
                REQUIRE(seen.count(net_graph.get_handle(n8->id(), true)) == 1);
            }
            
            SECTION( "Forward handle sees 1 rev and 8 fwd on its right" ) {
                unordered_set<handle_t> seen;
                net_graph.follow_edges(nested_fwd, false, [&](const handle_t& other) {
                    seen.insert(other);
                });
                
                REQUIRE(seen.size() == 2);
                REQUIRE(seen.count(net_graph.get_handle(n1->id(), true)) == 1);
                REQUIRE(seen.count(net_graph.get_handle(n8->id(), false)) == 1);
            }
            
            SECTION( "Reverse handle sees 1 fwd and 8 rev on its left" ) {
                unordered_set<handle_t> seen;
                net_graph.follow_edges(nested_rev, true, [&](const handle_t& other) {
                    seen.insert(other);
                });
                
                REQUIRE(seen.size() == 2);
                REQUIRE(seen.count(net_graph.get_handle(n1->id(), false)) == 1);
                REQUIRE(seen.count(net_graph.get_handle(n8->id(), true)) == 1);
            }
            
            SECTION( "Reverse handle sees 1 rev and 8 fwd on its right" ) {
                unordered_set<handle_t> seen;
                net_graph.follow_edges(nested_rev, false, [&](const handle_t& other) {
                    seen.insert(other);
                });
                
                REQUIRE(seen.size() == 2);
                REQUIRE(seen.count(net_graph.get_handle(n1->id(), true)) == 1);
                REQUIRE(seen.count(net_graph.get_handle(n8->id(), false)) == 1);
            }
        
        }
        
        TEST_CASE( "NetGraph can handle nested unary snarls",
                  "[snarl_distance]" ) {
        
        
            // This graph will have a snarl from 1 to 8, a nested unary snarl on 2, and a nested unary snarl on 4.
            VG graph;
                
            Node* n1 = graph.create_node("GCA");
            Node* n2 = graph.create_node("T");
            Node* n3 = graph.create_node("G");
            Node* n4 = graph.create_node("CTGA");
            Node* n5 = graph.create_node("GCA");
            Node* n6 = graph.create_node("T");
            Node* n7 = graph.create_node("G");
            Node* n8 = graph.create_node("CTGA");
            
            Edge* e1 = graph.create_edge(n1, n2);
            Edge* e2 = graph.create_edge(n1, n4);
            Edge* e3 = graph.create_edge(n1, n8);
            Edge* e4 = graph.create_edge(n2, n3);
            Edge* e5 = graph.create_edge(n4, n5);
            Edge* e6 = graph.create_edge(n4, n6);
            Edge* e7 = graph.create_edge(n5, n7);
            Edge* e8 = graph.create_edge(n6, n7);
            Edge* e9 = graph.create_edge(n7, n7, false, true);
            Edge* e10 = graph.create_edge(n8, n4, true, false);
            Edge* e11 = graph.create_edge(n8, n2, true, false);
            
            // Define the snarls for the top level
            Snarl top_snarl;
            top_snarl.mutable_start()->set_node_id(n1->id());
            top_snarl.mutable_end()->set_node_id(n8->id());
            
            // We have no chains
            vector<vector<pair<Snarl, bool>>> top_chains;
            
            // We havetwo child unary snarls.
            vector<Snarl> top_unary_snarls;

            top_unary_snarls.emplace_back();
            auto& nested_snarl1 = top_unary_snarls.back(); 
            
            // The first one is a tip of nodes 2 and 3, based at node 2
            nested_snarl1.mutable_start()->set_node_id(n2->id());
            nested_snarl1.mutable_end()->set_node_id(n2->id());
            nested_snarl1.mutable_end()->set_backward(true);
            nested_snarl1.set_type(UNARY);
            *nested_snarl1.mutable_parent() = top_snarl;
            nested_snarl1.set_directed_acyclic_net_graph(true);
            // We aren't actually traversable at all
            nested_snarl1.set_start_self_reachable(false);
            nested_snarl1.set_end_self_reachable(false);
            nested_snarl1.set_start_end_reachable(false);
            
            top_unary_snarls.emplace_back();
            auto& nested_snarl2 = top_unary_snarls.back(); 
            
            // The second one is a big assemblage rooted at 4 with a child snarl and a reversing edge in it.
            nested_snarl2.mutable_start()->set_node_id(n4->id());
            nested_snarl2.mutable_end()->set_node_id(n4->id());
            nested_snarl2.mutable_end()->set_backward(true);
            nested_snarl2.set_type(UNARY);
            *nested_snarl2.mutable_parent() = top_snarl;
            // The reversal is actually in a child unary snarl.
            nested_snarl2.set_directed_acyclic_net_graph(true);
            // We are traversable in all directions
            nested_snarl2.set_start_self_reachable(true);
            nested_snarl2.set_end_self_reachable(true);
            nested_snarl2.set_start_end_reachable(true);
            
            SECTION( "A connectivity-ignoring net graph ignores connectivity" ) {
            
                // Make a net graph
                NetGraph net_graph(top_snarl.start(), top_snarl.end(), top_chains, top_unary_snarls, &graph, false);
                
                SECTION( "The top-level NetGraph has 4 nodes" ) {
                    unordered_set<handle_t> nodes;
                    size_t node_count = 0;
                    net_graph.for_each_handle([&](const handle_t& handle) {
                        nodes.insert(handle);
                        node_count++;
                    });
                    REQUIRE(nodes.size() == node_count);
                    
                    REQUIRE(nodes.size() == 4);
                    
                    SECTION( "The nodes are numbered 1, 2, 4, and 8" ) {
                        REQUIRE(nodes.count(net_graph.get_handle(1, false)) == 1);
                        REQUIRE(nodes.count(net_graph.get_handle(2, false)) == 1);
                        REQUIRE(nodes.count(net_graph.get_handle(4, false)) == 1);
                        REQUIRE(nodes.count(net_graph.get_handle(8, false)) == 1);
                    }
                }
                
                SECTION( "The top-level NetGraph has 5 edges" ) {
                    unordered_set<pair<handle_t, handle_t>> edges;
                    for (auto& id : {1, 2, 4, 8}) {
                        // Go through the nodes we should have manually.
                        handle_t handle = net_graph.get_handle(id, false);
                    
                        // Save all the edges off of each node
                        net_graph.follow_edges(handle, false, [&](const handle_t& other) {
                            edges.insert(net_graph.edge_handle(handle, other));
                        });
                        net_graph.follow_edges(handle, true, [&](const handle_t& other) {
                            edges.insert(net_graph.edge_handle(other, handle));
                        });
                    }
#ifdef debug
                    for (auto& edge : edges) {
                        cerr << net_graph.get_id(edge.first) << " " << net_graph.get_is_reverse(edge.first) << " -> "
                            << net_graph.get_id(edge.second) << " " << net_graph.get_is_reverse(edge.second) << endl;
                    }
#endif
                    
                    REQUIRE(edges.size() == 5);
                    
                    // The edges are 1 to 8, 1 to 2, 1 to 4, 2 rev to 8, and 4 rev to 8.
                    SECTION( "All of the expected edges exist" ) {
                        REQUIRE(edges.count(net_graph.edge_handle(net_graph.get_handle(1, false),
                            net_graph.get_handle(8, false))) == 1);
                        REQUIRE(edges.count(net_graph.edge_handle(net_graph.get_handle(1, false),
                            net_graph.get_handle(2, false))) == 1);
                        REQUIRE(edges.count(net_graph.edge_handle(net_graph.get_handle(1, false),
                            net_graph.get_handle(4, false))) == 1);
                        REQUIRE(edges.count(net_graph.edge_handle(net_graph.get_handle(2, true),
                            net_graph.get_handle(8, false))) == 1);
                        REQUIRE(edges.count(net_graph.edge_handle(net_graph.get_handle(4, true),
                            net_graph.get_handle(8, false))) == 1);
                    }
                }
            }
            
             SECTION( "A connectivity-respecting net graph respects connectivity" ) {
            
                // Make a net graph
                NetGraph net_graph(top_snarl.start(), top_snarl.end(), top_chains, top_unary_snarls, &graph, true);
                
                SECTION( "The top-level NetGraph has 4 nodes" ) {
                    unordered_set<handle_t> nodes;
                    size_t node_count = 0;
                    net_graph.for_each_handle([&](const handle_t& handle) {
                        nodes.insert(handle);
                        node_count++;
                    });
                    REQUIRE(nodes.size() == node_count);
                    
                    REQUIRE(nodes.size() == 4);
                    
                    SECTION( "The nodes are numbered 1, 2, 4, and 8" ) {
                        REQUIRE(nodes.count(net_graph.get_handle(1, false)) == 1);
                        REQUIRE(nodes.count(net_graph.get_handle(2, false)) == 1);
                        REQUIRE(nodes.count(net_graph.get_handle(4, false)) == 1);
                        REQUIRE(nodes.count(net_graph.get_handle(8, false)) == 1);
                    }
                }
                
                SECTION( "The top-level NetGraph has 5 edges when looking at its ends" ) {
                    unordered_set<pair<handle_t, handle_t>> edges;
                    for (auto& id : {1, 8}) {
                        // Go through the nodes we should have manually.
                        handle_t handle = net_graph.get_handle(id, false);
                    
                        // Save all the edges off of each node
                        net_graph.follow_edges(handle, false, [&](const handle_t& other) {
                            edges.insert(net_graph.edge_handle(handle, other));
                        });
                        net_graph.follow_edges(handle, true, [&](const handle_t& other) {
                            edges.insert(net_graph.edge_handle(other, handle));
                        });
                    }
#ifdef debug
                    for (auto& edge : edges) {
                        cerr << net_graph.get_id(edge.first) << " " << net_graph.get_is_reverse(edge.first) << " -> "
                            << net_graph.get_id(edge.second) << " " << net_graph.get_is_reverse(edge.second) << endl;
                    }
#endif
                    
                    REQUIRE(edges.size() == 5);
                    
                    // The edges are 1 to 8, 1 to 2, 1 to 4, 2 rev to 8, and 4 rev to 8.
                    SECTION( "All of the expected edges exist" ) {
                        REQUIRE(edges.count(net_graph.edge_handle(net_graph.get_handle(1, false),
                            net_graph.get_handle(8, false))) == 1);
                        REQUIRE(edges.count(net_graph.edge_handle(net_graph.get_handle(1, false),
                            net_graph.get_handle(2, false))) == 1);
                        REQUIRE(edges.count(net_graph.edge_handle(net_graph.get_handle(1, false),
                            net_graph.get_handle(4, false))) == 1);
                        REQUIRE(edges.count(net_graph.edge_handle(net_graph.get_handle(2, true),
                            net_graph.get_handle(8, false))) == 1);
                        REQUIRE(edges.count(net_graph.edge_handle(net_graph.get_handle(4, true),
                            net_graph.get_handle(8, false))) == 1);
                    }
                }
                
                SECTION( "The top-level NetGraph only has edges for the connected child when looking at its child snarls" ) {
                    unordered_set<pair<handle_t, handle_t>> edges;
                    for (auto& id : {2, 4}) {
                        // Go through the nodes we should have manually.
                        handle_t handle = net_graph.get_handle(id, false);
                    
                        // Save all the edges off of each node
                        net_graph.follow_edges(handle, false, [&](const handle_t& other) {
                            edges.insert(net_graph.edge_handle(handle, other));
                        });
                        net_graph.follow_edges(handle, true, [&](const handle_t& other) {
                            edges.insert(net_graph.edge_handle(other, handle));
                        });
                    }
#ifdef debug
                    for (auto& edge : edges) {
                        cerr << net_graph.get_id(edge.first) << " " << net_graph.get_is_reverse(edge.first) << " -> "
                            << net_graph.get_id(edge.second) << " " << net_graph.get_is_reverse(edge.second) << endl;
                    }
#endif
                    
                    // We ignore the edges we would get if we could do a real
                    // predecessor lookup. In this mode we only allow real
                    // traversals, so looking left from entering the unary snarl
                    // gives you nothing, not the edges you could have come from.
                    REQUIRE(edges.size() == 2);
                    
                    // The edges are the fake traversal-allowing ones: 4 forward to 8 forward, and 4 forward to 1 reverse.
                    SECTION( "All of the expected edges exist" ) {
                        REQUIRE(edges.count(net_graph.edge_handle(net_graph.get_handle(4, false),
                            net_graph.get_handle(8, false))) == 1);
                        REQUIRE(edges.count(net_graph.edge_handle(net_graph.get_handle(4, false),
                            net_graph.get_handle(1, true))) == 1);
                    }
                }
            }
            
        }
        
        TEST_CASE( "NetGraph can find hard-to-reach snarl contents",
                  "[snarl_distance]" ) {
        
        
            // This graph will have a snarl from 1 to 8, a nested unary snarl on 2, and a nested unary snarl on 4.
            // Node 3 will be attached only through these non-traversable unary snarls.
            VG graph;
                
            Node* n1 = graph.create_node("GCA");
            Node* n2 = graph.create_node("T");
            Node* n3 = graph.create_node("G");
            Node* n4 = graph.create_node("CTGA");
            Node* n5 = graph.create_node("GCA");
            Node* n6 = graph.create_node("T");
            Node* n7 = graph.create_node("G");
            Node* n8 = graph.create_node("CTGA");
            
            Edge* e1 = graph.create_edge(n1, n2);
            Edge* e2 = graph.create_edge(n1, n4);
            Edge* e3 = graph.create_edge(n1, n8);
            Edge* e4 = graph.create_edge(n3, n2);
            Edge* e5 = graph.create_edge(n4, n5);
            Edge* e6 = graph.create_edge(n4, n6);
            Edge* e7 = graph.create_edge(n5, n7);
            Edge* e8 = graph.create_edge(n6, n7);
            Edge* e9 = graph.create_edge(n8, n4, true, false);
            Edge* e10 = graph.create_edge(n3, n4);
            
            // Define the snarls for the top level
            Snarl top_snarl;
            top_snarl.mutable_start()->set_node_id(n1->id());
            top_snarl.mutable_end()->set_node_id(n8->id());
            
            // We have no chains
            vector<vector<pair<Snarl, bool>>> top_chains;
            
            // We havetwo child unary snarls.
            vector<Snarl> top_unary_snarls;

            top_unary_snarls.emplace_back();
            auto& nested_snarl1 = top_unary_snarls.back(); 
            
            // The first one is a tip of just node 2, based at node 2
            nested_snarl1.mutable_start()->set_node_id(n2->id());
            nested_snarl1.mutable_end()->set_node_id(n2->id());
            nested_snarl1.mutable_end()->set_backward(true);
            nested_snarl1.set_type(UNARY);
            *nested_snarl1.mutable_parent() = top_snarl;
            nested_snarl1.set_directed_acyclic_net_graph(true);
            // We aren't actually traversable at all
            nested_snarl1.set_start_self_reachable(false);
            nested_snarl1.set_end_self_reachable(false);
            nested_snarl1.set_start_end_reachable(false);
            
            top_unary_snarls.emplace_back();
            auto& nested_snarl2 = top_unary_snarls.back(); 
            
            // The second one is a big assemblage rooted at 4 that also isn't traversable
            nested_snarl2.mutable_start()->set_node_id(n4->id());
            nested_snarl2.mutable_end()->set_node_id(n4->id());
            nested_snarl2.mutable_end()->set_backward(true);
            nested_snarl2.set_type(UNARY);
            *nested_snarl2.mutable_parent() = top_snarl;
            nested_snarl2.set_directed_acyclic_net_graph(true);
            // We aren't actually traversable at all
            nested_snarl2.set_start_self_reachable(false);
            nested_snarl2.set_end_self_reachable(false);
            nested_snarl2.set_start_end_reachable(false);
            
            SECTION( "A connectivity-ignoring net graph lets you find all the nodes" ) {
            
                // Make a net graph
                NetGraph net_graph(top_snarl.start(), top_snarl.end(), top_chains, top_unary_snarls, &graph, false);
                
                SECTION( "The top-level NetGraph has 5 nodes" ) {
                    unordered_set<handle_t> nodes;
                    size_t node_count = 0;
                    net_graph.for_each_handle([&](const handle_t& handle) {
                        nodes.insert(handle);
                        node_count++;
                    });
                    REQUIRE(nodes.size() == node_count);
                    
                    REQUIRE(nodes.size() == 5);
                    
                }
                
            }
            
            SECTION( "A connectivity-respecting net graph still lets you find all the nodes" ) {
            
                // Make a net graph
                NetGraph net_graph(top_snarl.start(), top_snarl.end(), top_chains, top_unary_snarls, &graph, true);
                
                SECTION( "The top-level NetGraph has 5 nodes" ) {
                    unordered_set<handle_t> nodes;
                    size_t node_count = 0;
                    net_graph.for_each_handle([&](const handle_t& handle) {
                        nodes.insert(handle);
                        node_count++;
                    });
                    REQUIRE(nodes.size() == node_count);
                    
                    REQUIRE(nodes.size() == 5);
                    
                }
                
            }
            
        }
        */
    
        TEST_CASE( "Distance index's snarl functions return expected answers",
                  "[snarl_distance]" ) {
            
            SECTION( "Distance index can be constructed with cactus ultrabubbles") {
                
                VG graph;
                
                Node* n1 = graph.create_node("GCA");
                Node* n2 = graph.create_node("T");
                Node* n3 = graph.create_node("G");
                Node* n4 = graph.create_node("CTG");
                
                graph.create_edge(n1, n2);
                graph.create_edge(n1, n3);
                graph.create_edge(n2, n4);
                graph.create_edge(n3, n4);
                
                IntegratedSnarlFinder snarl_finder(graph);
                SnarlDistanceIndex distance_index;
                fill_in_distance_index(&distance_index, &graph, &snarl_finder);

                net_handle_t node1 = distance_index.get_node_net_handle(n1->id());
                net_handle_t node2 = distance_index.get_node_net_handle(n2->id());
                net_handle_t node3 = distance_index.get_node_net_handle(n3->id());
                net_handle_t node4 = distance_index.get_node_net_handle(n4->id());
                net_handle_t chain14 = distance_index.get_parent(node1);

            }
            
            SECTION( "Snarls can correctly navigate tree relationships") {
                
                VG graph;
                
                Node* n1 = graph.create_node("GCA");
                Node* n2 = graph.create_node("T");
                Node* n3 = graph.create_node("G");
                Node* n4 = graph.create_node("CTGA");
                Node* n5 = graph.create_node("GCA");
                Node* n6 = graph.create_node("T");
                Node* n7 = graph.create_node("G");
                Node* n8 = graph.create_node("CTGA");
                
                Edge* e1 = graph.create_edge(n1, n2);
                Edge* e2 = graph.create_edge(n1, n8);
                Edge* e3 = graph.create_edge(n2, n3);
                Edge* e4 = graph.create_edge(n2, n6);
                Edge* e5 = graph.create_edge(n3, n4);
                Edge* e6 = graph.create_edge(n3, n5);
                Edge* e7 = graph.create_edge(n4, n5);
                Edge* e8 = graph.create_edge(n5, n7);
                Edge* e9 = graph.create_edge(n6, n7);
                Edge* e10 = graph.create_edge(n7, n8);
                
                IntegratedSnarlFinder snarl_finder(graph);
                SnarlDistanceIndex distance_index;
                fill_in_distance_index(&distance_index, &graph, &snarl_finder);

                //The root contains one connected component
                net_handle_t root_handle = distance_index.get_root();
                net_handle_t top_chain_handle;
                size_t component_count = 0;
                distance_index.for_each_child(root_handle, [&](const net_handle_t& child) {
                    component_count += 1;
                    top_chain_handle = child;
                    REQUIRE( distance_index.canonical(distance_index.get_parent(child))
                            == distance_index.canonical(root_handle));
                    REQUIRE(distance_index.is_root(distance_index.get_parent(child)));
                });
                REQUIRE(component_count == 1);
                REQUIRE(distance_index.is_chain(top_chain_handle));


                //The top connected component is a chain with one snarl
                net_handle_t top_snarl_handle;
                size_t child_i = 0;
                distance_index.for_each_child(top_chain_handle, [&](const net_handle_t& child) {
                    if (child_i == 0) {
                        REQUIRE(distance_index.is_node(child));
                        REQUIRE((graph.get_id(distance_index.get_handle(child, &graph)) == n1->id() ||
                                graph.get_id(distance_index.get_handle(child, &graph)) == n8->id()));
                    } else if (child_i == 1) {
                        REQUIRE(distance_index.is_snarl(child));
                        top_snarl_handle = child;
                    } else if (child_i == 2) {
                        REQUIRE(distance_index.is_node(child));
                        REQUIRE((graph.get_id(distance_index.get_handle(child, &graph)) == n1->id() ||
                                graph.get_id(distance_index.get_handle(child, &graph)) == n8->id()));
                    } else {
                        //The chain should only contain two nodes and a snarl
                        REQUIRE(false);
                    }
                    REQUIRE( distance_index.canonical(distance_index.get_parent(child))
                            == distance_index.canonical(top_chain_handle));
                    child_i++;
                });
                REQUIRE(child_i == 3);


                //Get graph handle for bounds of the top snarl facing in
                handle_t top_snarl_start = distance_index.get_handle(
                    distance_index.get_bound(top_snarl_handle, false, true), &graph);
                handle_t top_snarl_end  = distance_index.get_handle(
                    distance_index.get_bound(top_snarl_handle, true, true), &graph);
                
                bool top_level_correct = ((graph.get_id(top_snarl_start) == n1->id() &&
                                           graph.get_id(top_snarl_end) == n8->id() &&
                                           !graph.get_is_reverse(top_snarl_start) &&
                                           graph.get_is_reverse(top_snarl_end)) ||
                                          (graph.get_id(top_snarl_start) == n8->id() &&
                                           graph.get_id(top_snarl_end) == n1->id() &&
                                           !graph.get_is_reverse(top_snarl_start) &&
                                           graph.get_is_reverse(top_snarl_end)));
                REQUIRE(top_level_correct);


                //There should be two middle level chains, a trivial chain 6 and a chain
                //thats a snarl from 2 to 7
                
                net_handle_t middle_level_chain;
                size_t middle_chain_count = 0;
                distance_index.for_each_child(top_snarl_handle, [&](const net_handle_t& child) {
                    middle_level_chain = child;
                    middle_chain_count ++;
                    REQUIRE( distance_index.canonical(distance_index.get_parent(child))
                            == distance_index.canonical(top_snarl_handle));
                });
                REQUIRE(middle_chain_count == 1);

                net_handle_t middle_level_snarl;
                size_t middle_snarl_count = 0;
                distance_index.for_each_child(middle_level_chain, [&](const net_handle_t& child) {
                    if (middle_snarl_count == 0 || middle_snarl_count == 2) {
                        REQUIRE(distance_index.is_node(child));
                    } else {
                        REQUIRE(distance_index.is_snarl(child));
                        middle_level_snarl = child;
                    }
                    REQUIRE( distance_index.canonical(distance_index.get_parent(child))
                            == distance_index.canonical(middle_level_chain));
                    middle_snarl_count ++;
                });
                REQUIRE(middle_snarl_count == 3); //Actually two nodes and a snarl
                REQUIRE(distance_index.is_snarl(middle_level_snarl));

                //Get graph handle for bounds of snarl facing in
                handle_t middle_snarl_start = distance_index.get_handle(
                    distance_index.get_bound(middle_level_snarl, false, true), &graph);
                handle_t middle_snarl_end  = distance_index.get_handle(
                    distance_index.get_bound(middle_level_snarl, true, true), &graph);
                
                bool middle_level_correct = ((graph.get_id(middle_snarl_start) == n2->id() &&
                                           graph.get_id(middle_snarl_end) == n7->id() &&
                                           !graph.get_is_reverse(middle_snarl_start) &&
                                           graph.get_is_reverse(middle_snarl_end)) ||
                                          (graph.get_id(middle_snarl_start) == n7->id() &&
                                           graph.get_id(middle_snarl_end) == n2->id() &&
                                           graph.get_is_reverse(middle_snarl_start) &&
                                           !graph.get_is_reverse(middle_snarl_end)));
                REQUIRE(middle_level_correct);
                

                //There should be one bottom level snarl should be from 2 to 7
                
                net_handle_t bottom_level_chain;
                net_handle_t bottom_level_node;
                size_t bottom_level_chain_count = 0;
                distance_index.for_each_child(middle_level_snarl, [&](const net_handle_t& child) {
                    if (distance_index.is_trivial_chain(child)){
                        distance_index.for_each_child(child, [&](const net_handle_t& grandchild) {
                            bottom_level_node = grandchild;
                        });
                    } else {
                        bottom_level_chain = child;
                    }
                    bottom_level_chain_count ++;
                    REQUIRE( distance_index.canonical(distance_index.get_parent(child))
                            == distance_index.canonical(middle_level_snarl));
                });
                REQUIRE(bottom_level_chain_count == 2);

                REQUIRE(graph.get_id(distance_index.get_handle(bottom_level_node, &graph)) 
                        == n6->id());
                vector<net_handle_t> bottom_level_snarls;
                distance_index.for_each_child(bottom_level_chain, [&](const net_handle_t& child) {
                    bottom_level_snarls.emplace_back(child);
                    REQUIRE( distance_index.canonical(distance_index.get_parent(child))
                            == distance_index.canonical(bottom_level_chain));
                });
                REQUIRE(bottom_level_snarls.size() == 3); //Actually two nodes and a snarl

                //Get graph handle for bounds of snarl facing in
                handle_t bottom_snarl_start = distance_index.get_handle(
                    distance_index.get_bound(bottom_level_snarls[1], false, true), &graph);
                handle_t bottom_snarl_end  = distance_index.get_handle(
                    distance_index.get_bound(bottom_level_snarls[1], true, true), &graph);
                
                bool bottom_level_correct = ((graph.get_id(bottom_snarl_start) == n3->id() &&
                                           graph.get_id(bottom_snarl_end) == n5->id() &&
                                           !graph.get_is_reverse(bottom_snarl_start) &&
                                           graph.get_is_reverse(bottom_snarl_end)) ||
                                          (graph.get_id(bottom_snarl_start) == n5->id() &&
                                           graph.get_id(bottom_snarl_end) == n3->id() &&
                                           graph.get_is_reverse(bottom_snarl_start) &&
                                           !graph.get_is_reverse(bottom_snarl_end)));
                REQUIRE(bottom_level_correct);
                
            }
            
            SECTION( "Distance index can correctly extract the contents of a snarl") {
                
                VG graph;
                
                Node* n0 = graph.create_node("CA");
                Node* n1 = graph.create_node("GCA");
                Node* n2 = graph.create_node("C");
                Node* n3 = graph.create_node("A");
                Node* n4 = graph.create_node("CTGA");
                Node* n5 = graph.create_node("GCA");
                Node* n6 = graph.create_node("T");
                Node* n7 = graph.create_node("G");
                Node* n8 = graph.create_node("AGTA");
                Node* n9 = graph.create_node("CCC");
                
                Edge* e0 = graph.create_edge(n0, n1);
                Edge* e1 = graph.create_edge(n1, n2);
                Edge* e2 = graph.create_edge(n1, n8);
                Edge* e3 = graph.create_edge(n2, n3);
                Edge* e4 = graph.create_edge(n2, n6);
                Edge* e5 = graph.create_edge(n3, n4);
                Edge* e6 = graph.create_edge(n3, n5);
                Edge* e7 = graph.create_edge(n4, n5);
                Edge* e8 = graph.create_edge(n5, n7);
                Edge* e9 = graph.create_edge(n6, n7);
                Edge* e10 = graph.create_edge(n7, n8);
                Edge* e11 = graph.create_edge(n8, n9);
                
                IntegratedSnarlFinder snarl_finder(graph);
                SnarlDistanceIndex distance_index;
                fill_in_distance_index(&distance_index, &graph, &snarl_finder);
                
                //The root contains one connected component
                net_handle_t root_handle = distance_index.get_root();
                net_handle_t top_chain_handle;
                size_t component_count = 0;
                distance_index.for_each_child(root_handle, [&](const net_handle_t& child) {
                    component_count += 1;
                    top_chain_handle = child;
                    REQUIRE( distance_index.canonical(distance_index.get_parent(child))
                            == distance_index.canonical(root_handle));
                    REQUIRE(distance_index.is_root(distance_index.get_parent(child)));
                });
                REQUIRE(component_count == 1);


                //The top connected component is a chain with one snarl and four boundaries
                net_handle_t top_snarl_handle;
                size_t child_i = 0;
                distance_index.for_each_child(top_chain_handle, [&](const net_handle_t& child) {

                    if (child_i == 0) {
                        REQUIRE(distance_index.is_node(child));
                        REQUIRE((graph.get_id(distance_index.get_handle(child, &graph)) == n0->id() ||
                                graph.get_id(distance_index.get_handle(child, &graph)) == n9->id()));
                    } else if (child_i == 1) {
                        REQUIRE(distance_index.is_node(child));
                        REQUIRE((graph.get_id(distance_index.get_handle(child, &graph)) == n1->id() ||
                                graph.get_id(distance_index.get_handle(child, &graph)) == n8->id()));
                    } else if (child_i == 2) {
                        REQUIRE(distance_index.is_snarl(child));
                        top_snarl_handle = child;
                    } else if (child_i == 3) {
                        REQUIRE(distance_index.is_node(child));
                        REQUIRE((graph.get_id(distance_index.get_handle(child, &graph)) == n1->id() ||
                                graph.get_id(distance_index.get_handle(child, &graph)) == n8->id()));
                    } else if (child_i == 4) {
                        REQUIRE(distance_index.is_node(child));
                        REQUIRE((graph.get_id(distance_index.get_handle(child, &graph)) == n0->id() ||
                                graph.get_id(distance_index.get_handle(child, &graph)) == n9->id()));} else {
                        //The chain should only contain two nodes and a snarl
                        REQUIRE(false);
                    }
                    REQUIRE( distance_index.canonical(distance_index.get_parent(child))
                            == distance_index.canonical(top_chain_handle));
                    child_i++;
                });
                REQUIRE(child_i == 5);


                //Get graph handle for bounds of the top snarl facing in
                handle_t top_snarl_start = distance_index.get_handle(
                    distance_index.get_bound(top_snarl_handle, false, true), &graph);
                handle_t top_snarl_end  = distance_index.get_handle(
                    distance_index.get_bound(top_snarl_handle, true, true), &graph);
                
                bool top_level_correct = ((graph.get_id(top_snarl_start) == n1->id() &&
                                           graph.get_id(top_snarl_end) == n8->id() &&
                                           !graph.get_is_reverse(top_snarl_start) &&
                                           graph.get_is_reverse(top_snarl_end)) ||
                                          (graph.get_id(top_snarl_start) == n8->id() &&
                                           graph.get_id(top_snarl_end) == n1->id() &&
                                           graph.get_is_reverse(top_snarl_start) &&
                                           !graph.get_is_reverse(top_snarl_end)));
                REQUIRE(top_level_correct);

                //Check that for the top level snarl (1,8), we have all three edges
                net_handle_t snarl_start = 
                    distance_index.get_bound(top_snarl_handle, false, true);
                size_t edge_count = 0;
                distance_index.follow_net_edges(snarl_start, &graph, false, [&](const net_handle_t& other) {
                    if (distance_index.is_chain(other)) {
                    //TODO: It should be 2 but I think it might be ok if it reaches 7 since it's the end of the snarl. Same below
                        id_t start_id = graph.get_id(distance_index.get_handle(
                                distance_index.get_bound(other, false, true), &graph));
                        id_t end_id = graph.get_id(distance_index.get_handle(
                                distance_index.get_bound(other, true, true), &graph));
                        REQUIRE(((start_id == n2->id() && end_id == n7->id()) ||
                                (start_id == n7->id() && end_id == n2->id())));
                    } else {
                        REQUIRE(distance_index.is_sentinel(other));
                        REQUIRE(graph.get_id(distance_index.get_handle(other, &graph)) == n8->id());
                    }
                    edge_count ++;
                    return true;
                });
                REQUIRE(edge_count == 2);

                net_handle_t snarl_end  = distance_index.get_bound(top_snarl_handle, true, true);
                edge_count = 0;
                distance_index.follow_net_edges(snarl_end, &graph, false, [&](const net_handle_t& other) {
                    if (distance_index.is_chain(other)) {
                        id_t start_id = graph.get_id(distance_index.get_handle(
                                distance_index.get_bound(other, false, true), &graph));
                        id_t end_id = graph.get_id(distance_index.get_handle(
                                distance_index.get_bound(other, true, true), &graph));
                        REQUIRE(((start_id == n2->id() && end_id == n7->id()) ||
                                (start_id == n7->id() && end_id == n2->id())));
                    } else {
                        REQUIRE(distance_index.is_sentinel(other));
                        REQUIRE(graph.get_id(distance_index.get_handle(other, &graph)) == n1->id());
                    }
                    edge_count++;
                    return true;
                });
                REQUIRE(edge_count == 2);

                //Got through the children of the top snarl, should just be chain 2,7
                distance_index.for_each_child(top_snarl_handle, [&](const net_handle_t& child) {
                    //Count how many edges leaving this child, should only reach the boundaries
                    size_t count = 0;
                    distance_index.follow_net_edges(child, &graph, false, [&](const net_handle_t& other) {
                        REQUIRE(distance_index.is_sentinel(other));
                        id_t id = graph.get_id(distance_index.get_handle(other, &graph));
                        REQUIRE((id == n1->id() || id == n8->id()));
                        count ++;
                    });
                    REQUIRE(count == 1);
                    REQUIRE( distance_index.canonical(distance_index.get_parent(child))
                            == distance_index.canonical(top_snarl_handle));
                    return true;
                });
                
            }
           
            SECTION( "Distance index can correctly extract the contents of a snarl containing cycles and tips") {
                //TODO: Add tests for identifying tips
                //
                //Chain: 1 - (snarl 2-7) - 8
                
                VG graph;
                
                Node* n1 = graph.create_node("GCA");
                Node* n2 = graph.create_node("C");
                Node* n3 = graph.create_node("A");
                Node* n4 = graph.create_node("CTGA");
                Node* n5 = graph.create_node("GCA");
                Node* n6 = graph.create_node("T");
                Node* n7 = graph.create_node("G");
                Node* n8 = graph.create_node("AGTA");
                
                Edge* e1 = graph.create_edge(n1, n2);
                Edge* e2 = graph.create_edge(n2, n7);
                Edge* e3 = graph.create_edge(n2, n4);
                Edge* e4 = graph.create_edge(n3, n4);
                Edge* e5 = graph.create_edge(n4, n5);
                Edge* e6 = graph.create_edge(n4, n6);
                Edge* e7 = graph.create_edge(n5, n6);
                Edge* e8 = graph.create_edge(n6, n2, false, true);
                Edge* e9 = graph.create_edge(n6, n7);
                Edge* e10 = graph.create_edge(n7, n8);

                IntegratedSnarlFinder snarl_finder(graph);
                SnarlDistanceIndex distance_index;
                fill_in_distance_index(&distance_index, &graph, &snarl_finder);
                
                //The root contains one connected component
                net_handle_t root_handle = distance_index.get_root();
                net_handle_t top_chain_handle;
                size_t component_count = 0;
                distance_index.for_each_child(root_handle, [&](const net_handle_t& child) {
                    component_count += 1;
                    top_chain_handle = child;
                    REQUIRE( distance_index.canonical(distance_index.get_parent(child))
                            == distance_index.canonical(root_handle));
                });
                REQUIRE(component_count == 1);


                //The top connected component is a chain with one snarl and four boundaries
                net_handle_t top_snarl_handle;
                size_t child_i = 0;
                distance_index.for_each_child(top_chain_handle, [&](const net_handle_t& child) {
                    ;
                    if (child_i == 0 || child_i == 4) {
                        //FIrst or last child
                        REQUIRE(distance_index.is_node(child));
                        REQUIRE((graph.get_id(distance_index.get_handle(child, &graph)) == n1->id() ||
                                graph.get_id(distance_index.get_handle(child, &graph)) == n8->id()));
                    } else if (child_i == 1 || child_i == 3) {
                        REQUIRE(distance_index.is_node(child));
                        REQUIRE((graph.get_id(distance_index.get_handle(child, &graph)) == n2->id() ||
                                graph.get_id(distance_index.get_handle(child, &graph)) == n7->id()));
                    }  else {
                        //Middle child = snarl
                        REQUIRE(distance_index.is_snarl(child));
                        top_snarl_handle = child;
                    }
                    child_i++;
                    REQUIRE( distance_index.canonical(distance_index.get_parent(child))
                            == distance_index.canonical(top_chain_handle));
                });
                REQUIRE(child_i == 5);

                SECTION( "Index finds only possible traversals") {
                    size_t traversal_count = 0;
                    distance_index.for_each_traversal(top_snarl_handle, [&](const net_handle_t net) {

                        bool end_end = distance_index.starts_at(net) == SnarlDecomposition::END &&
                            distance_index.ends_at(net) == SnarlDecomposition::END;
                        if (graph.get_id(distance_index.get_handle(distance_index.get_bound(top_snarl_handle, false, false), &graph)) == 7) {
                            end_end = distance_index.starts_at(net) == SnarlDecomposition::START &&
                                 distance_index.ends_at(net) == SnarlDecomposition::START;
                        }
                        bool tip_tip = distance_index.starts_at(net) == SnarlDecomposition::TIP &&
                            distance_index.ends_at(net) == SnarlDecomposition::TIP;
                        REQUIRE((! tip_tip && !end_end));
                        traversal_count++;
                    });
                    REQUIRE(traversal_count == 7);
                }

                //Get graph handle for bounds of the top snarl facing in
                handle_t top_snarl_start = distance_index.get_handle(
                    distance_index.get_bound(top_snarl_handle, false, true), &graph);
                handle_t top_snarl_end  = distance_index.get_handle(
                    distance_index.get_bound(top_snarl_handle, true, true), &graph);
                
                bool top_level_correct = ((graph.get_id(top_snarl_start) == n2->id() &&
                                           graph.get_id(top_snarl_end) == n7->id() &&
                                           !graph.get_is_reverse(top_snarl_start) &&
                                           graph.get_is_reverse(top_snarl_end)) ||
                                          (graph.get_id(top_snarl_start) == n7->id() &&
                                           graph.get_id(top_snarl_end) == n2->id() &&
                                           graph.get_is_reverse(top_snarl_start) &&
                                           !graph.get_is_reverse(top_snarl_end)));
                REQUIRE(top_level_correct);
                

                //Go through children of top snarl (1->7);
                size_t snarl_child_count = 0;
                net_handle_t node_3;
                net_handle_t chain_4_6;
                distance_index.for_each_child(top_snarl_handle, [&](const net_handle_t& child) {
                    REQUIRE(distance_index.is_chain(child));
                    size_t chain_child_count = 0;
                    //Go through children of chains (trivial chain 3 and chain 4->6);
                    distance_index.for_each_child(child, [&](const net_handle_t& grandchild){
                        if (distance_index.is_node(grandchild)) {
                            id_t id = graph.get_id(distance_index.get_handle(grandchild, &graph));
                            REQUIRE((id == n3->id() || id == n4->id() || id == n6->id()));
                        } else {
                            REQUIRE(distance_index.is_snarl(grandchild));
                            id_t start_id = graph.get_id(distance_index.get_handle(
                                    distance_index.get_bound(grandchild, false, true), &graph));
                            id_t end_id = graph.get_id(distance_index.get_handle(
                                    distance_index.get_bound(grandchild, true, true), &graph));
                            REQUIRE( ((start_id == n4->id() && end_id == n6->id()) ||
                                      (start_id == n6->id() && end_id == n4->id())));
                        }
                        chain_child_count ++;
                        REQUIRE( distance_index.canonical(distance_index.get_parent(grandchild))
                            == distance_index.canonical(child));
                        return true;

                    });
                    REQUIRE(((chain_child_count == 1) || (chain_child_count == 3)));
                    if (chain_child_count == 1) {
                        node_3 = child;
                    } else {
                        chain_4_6 = child;
                    }
                    snarl_child_count++;
                    REQUIRE( distance_index.canonical(distance_index.get_parent(child))
                            == distance_index.canonical(top_snarl_handle));
                    return true;
                });
                REQUIRE(snarl_child_count == 2);
                size_t edge_count = 0;

                //Node 3 is a tip connected to chain 4-6
                distance_index.follow_net_edges(node_3, &graph, false, [&](const net_handle_t& next) {
                    REQUIRE(distance_index.is_chain(next));
                    id_t start = graph.get_id(distance_index.get_handle(
                            distance_index.get_bound(next, false, true), &graph));
                    id_t end = graph.get_id(distance_index.get_handle(
                            distance_index.get_bound(next, true, true), &graph));
                    REQUIRE(( (start == n4->id() && end == n6->id()) ||
                              (start == n6->id() && end == n4->id())));
                    edge_count++;
                });
                REQUIRE(edge_count == 1);
                edge_count = 0;
                distance_index.follow_net_edges(node_3,&graph,  true, [&](const net_handle_t& next) {
                    edge_count++;
                });
                REQUIRE(edge_count == 0);

                
                //Walking out from chain 4,6 should reach 3, 2, or 7
                bool snarl_rev = graph.get_id(distance_index.get_handle(
                    distance_index.get_bound(chain_4_6, false, true), &graph)) == n6->id();


                //Traverse 4->6
                edge_count = 0;
                bool found_2 = false;
                bool found_7 = false;
                distance_index.follow_net_edges(chain_4_6, &graph, snarl_rev, [&](const net_handle_t& next) {
                    REQUIRE(distance_index.is_sentinel(next));
                    //This is 2 or 7
                    id_t id = graph.get_id(distance_index.get_handle(next, &graph));
                    if (id == n2->id()) {
                        found_2 = true; 
                    } else {
                        found_7 = true;
                    }
                    REQUIRE((id == n2->id() || n7->id())); 
                    edge_count++;
                });


                //Traverse 6->4
                REQUIRE(found_2);
                REQUIRE(found_7);
                edge_count = 0;
                distance_index.follow_net_edges(chain_4_6, &graph, !snarl_rev, [&](const net_handle_t& next) {
                    if (distance_index.is_chain(next)){
                        //This is the node 3
                        REQUIRE(distance_index.is_trivial_chain(next));
                        distance_index.for_each_child(next, [&](const net_handle_t& child){
                            REQUIRE(distance_index.is_node(child));
                            REQUIRE(graph.get_id(distance_index.get_handle(child, &graph)) == n3->id());
                            REQUIRE( distance_index.canonical(distance_index.get_parent(child))
                                == distance_index.canonical(next));
                        });

                    } else {
                        REQUIRE(distance_index.is_sentinel(next));
                        //This is 2 or 7
                        id_t id = graph.get_id(distance_index.get_handle(next, &graph));
                        REQUIRE(id == n2->id());
                    }
                    edge_count++;
                });
                REQUIRE(edge_count == 2);

                SECTION("Minimum distances are correct") {
                    REQUIRE(distance_index.minimum_distance(
                             n1->id(), false, 0, n8->id(), false, 0) == 5);
                    REQUIRE(distance_index.minimum_distance(
                             n3->id(), false, 0, n8->id(), false, 0) == 7);
                    REQUIRE(distance_index.minimum_distance(
                             n8->id(), true, 0, n3->id(), true, 0) == 10);
                    REQUIRE(distance_index.minimum_distance(
                             n2->id(), false, 0, n6->id(), true, 0) == 1);
                    REQUIRE(distance_index.minimum_distance(
                             n4->id(), false, 0, n7->id(), false, 0) == 5);
                    REQUIRE(distance_index.minimum_distance(
                             n1->id(), false, 0, n7->id(), false, 0) == 4);
                    REQUIRE(distance_index.minimum_distance(
                             n5->id(), false, 0, n1->id(), true, 0) == 5);
                    REQUIRE(distance_index.minimum_distance(
                             n5->id(), false, 0, n5->id(), false, 0) == 0);
                    REQUIRE(distance_index.minimum_distance(
                             n5->id(), false, 0, n5->id(), true, 0) == std::numeric_limits<size_t>::max());
                }
                SECTION("Distanceless index") {
                    SnarlDistanceIndex distance_index;
                    fill_in_distance_index(&distance_index, &graph, &snarl_finder, 0);

                    for (auto& id : {n1->id(), n2->id(), n3->id(), n4->id(), n5->id(), n6->id(), n7->id(), n8->id()}) { 
                        net_handle_t n = distance_index.get_node_net_handle(id);
                        distance_index.get_parent(n);
                    }
                }
                
            }
            
            
            
            
            //SECTION( "Distance index can correctly extract the full contents of a reversing-edge snarl") {
            //    
            //    string graph_json = R"(
            //    {
            //        "node": [
            //                 {
            //                 "sequence": "TTTTTG",
            //                 "id": 6462830
            //                 },
            //                 {
            //                 "sequence": "AAAAAAAAAAAAAA",
            //                 "id": 8480141
            //                 },
            //                 {
            //                 "sequence": "A",
            //                 "id": 6462831
            //                 },
            //                 {
            //                 "sequence": "T",
            //                 "id": 6462832
            //                 },
            //                 {
            //                 "sequence": "G",
            //                 "id": 8480142
            //                 },
            //                 {
            //                 "sequence": "A",
            //                 "id": 8480143
            //                 }
            //                 ],
            //        "edge": [
            //                 {
            //                 "to": 8480141,
            //                 "from": 6462830,
            //                 "from_start": true
            //                 },
            //                 {
            //                 "to": 6462831,
            //                 "from": 6462830
            //                 },
            //                 {
            //                 "to": 6462832,
            //                 "from": 6462830
            //                 },
            //                 {
            //                 "to": 8480142,
            //                 "from": 8480141
            //                 },
            //                 {
            //                 "to": 8480143,
            //                 "from": 8480141
            //                 }
            //                 ]
            //    }
            //    )";
            //    
            //    // Load up the graph
            //    VG graph;
            //    vg::io::json2graph(graph_json, &graph);
            //    
            //    // Define the one snarl
            //    Snarl snarl1;
            //    snarl1.mutable_start()->set_node_id(6462830);
            //    snarl1.mutable_start()->set_backward(true);
            //    snarl1.mutable_end()->set_node_id(8480141);
            //    snarl1.set_type(ULTRABUBBLE);
            //    
            //    list<Snarl> snarls;
            //    snarls.push_back(snarl1);
            //    
            //    
            //    // Find the snarl again
            //    const Snarl* snarl = snarl_manager.top_level_snarls()[0];
            //    
            //    // Get its contents
            //    pair<unordered_set<Node*>, unordered_set<Edge*> > contents = pb_contents(graph, snarl_manager.deep_contents(snarl, graph, true));
            //    
            //    // We need the right snarl
            //    REQUIRE(snarl->start().node_id() == 6462830);
            //    REQUIRE(snarl->start().backward());
            //    REQUIRE(snarl->end().node_id() == 8480141);
            //    REQUIRE(!snarl->end().backward());

            //    // And it needs to contain just those two nodes and the edges connecting them.
            //    REQUIRE(contents.first.size() == 2);
            //    REQUIRE(contents.second.size() == 1);
            //    
            //}
            //
            //SECTION( "Distance index does not include child snarls' edges in parent snarls") {
            //    
            //    // This graph is 3 nodes in a row, with two anchoring nodes on
            //    // the end, and an edge deleting the three in the middle and
            //    // just linking the anchoring nodes.
            //    string graph_json = R"(
            //    {
            //      "node": [
            //        {
            //          "sequence": "A",
            //          "id": 178895
            //        },
            //        {
            //          "sequence": "G",
            //          "id": 178896
            //        },
            //        {
            //          "sequence": "A",
            //          "id": 187209
            //        },
            //        {
            //          "sequence": "TCTCAAAAAAAAAAAAAAAAAAAAAAAAAA",
            //          "id": 178894
            //        },
            //        {
            //          "sequence": "AATGTGTCTTCCTGGGT",
            //          "id": 187208
            //        }
            //      ],
            //      "edge": [
            //        {
            //          "from": 187209,
            //          "to": 178895
            //        },
            //        {
            //          "from": 178895,
            //          "to": 178896
            //        },
            //        {
            //          "from": 178896,
            //          "to": 187208
            //        },
            //        {
            //          "from": 178894,
            //          "to": 187209
            //        },
            //        {
            //          "from": 178894,
            //          "to": 187208
            //        }
            //      ],
            //      "path": [
            //        {
            //          "name": "5",
            //          "mapping": [
            //            {
            //              "position": {
            //                "node_id": 178894
            //              },
            //              "rank": 98372
            //            },
            //            {
            //              "position": {
            //                "node_id": 187209
            //              },
            //              "rank": 98373
            //            },
            //            {
            //              "position": {
            //                "node_id": 178895
            //              },
            //              "rank": 98374
            //            },
            //            {
            //              "position": {
            //                "node_id": 178896
            //              },
            //              "rank": 98375
            //            },
            //            {
            //              "position": {
            //                "node_id": 187208
            //              },
            //              "rank": 98376
            //            }
            //          ]
            //        }
            //      ]
            //    }
            //    )";
            //    
            //    // We have one parent snarl for the deletion, with two back-to-back trivial child snarls.
            //    string snarl1_json = R"({"type": 1, "end": {"node_id": 187208}, "start": {"node_id": 178894}})";
            //    string snarl2_json = R"({"type": 1, "end": {"node_id": 187209, "backward": true}, "start": {"node_id": 178895, "backward": true}, "parent": {"end": {"node_id": 187208}, "start": {"node_id": 178894}}})";
            //    string snarl3_json = R"({"type": 1, "end": {"node_id": 178896}, "start": {"node_id": 178895}, "parent": {"end": {"node_id": 187208}, "start": {"node_id": 178894}}})";
            //    
            //    // Load up the graph
            //    VG graph;
            //    vg::io::json2graph(graph_json, &graph);
            //    
            //    // Load the snarls
            //    Snarl snarl1, snarl2, snarl3;
            //    json2pb(snarl1, snarl1_json.c_str(), snarl1_json.size());
            //    json2pb(snarl2, snarl2_json.c_str(), snarl2_json.size());
            //    json2pb(snarl3, snarl3_json.c_str(), snarl3_json.size());
            //    
            //    // Put them in a list
            //    list<Snarl> snarls;
            //    snarls.push_back(snarl1);
            //    snarls.push_back(snarl2);
            //    snarls.push_back(snarl3);
            //    
            //    SnarlManager snarl_manager(snarls.begin(), snarls.end());
            //    
            //    // Find the root snarl again
            //    const Snarl* snarl = snarl_manager.manage(snarl1);
            //    
            //    // Get its contents0
            //    pair<unordered_set<Node*>, unordered_set<Edge*> > contents = pb_contents(graph, snarl_manager.shallow_contents(snarl, graph, true));
            //    
            //    // We need the right snarl
            //    REQUIRE(snarl->start().node_id() == 178894);
            //    REQUIRE(!snarl->start().backward());
            //    REQUIRE(snarl->end().node_id() == 187208);
            //    REQUIRE(!snarl->end().backward());
            //    
            //    SECTION("The top-level snarl contains all 5 nodes") {
            //        REQUIRE(contents.first.size() == 5);
            //    }
            //    
            //    SECTION("The top-level snarl only contains the three edges not in any child snarl") {
            //        REQUIRE(contents.second.size() == 3);
            //    }
            //    
            //}  
        }

        TEST_CASE("Path through big snarl", "[snarl_distance]") {
                //Chain: 1 - (snarl 2-7) - 8
                
                VG graph;
                
                Node* n1 = graph.create_node("GCA");
                Node* n2 = graph.create_node("C");
                Node* n3 = graph.create_node("A");
                Node* n4 = graph.create_node("CTGA");
                Node* n5 = graph.create_node("GCA");
                Node* n6 = graph.create_node("T");
                Node* n7 = graph.create_node("G");
                Node* n8 = graph.create_node("AGTA");
                Node* n9 = graph.create_node("AGTAAGTA");
                
                Edge* e1 = graph.create_edge(n1, n2);
                Edge* e3 = graph.create_edge(n2, n4);
                Edge* e4 = graph.create_edge(n3, n4);
                Edge* e5 = graph.create_edge(n4, n5);
                Edge* e6 = graph.create_edge(n4, n6);
                Edge* e7 = graph.create_edge(n5, n6);
                Edge* e8 = graph.create_edge(n6, n2, false, true);
                Edge* e9 = graph.create_edge(n6, n7);
                Edge* e10 = graph.create_edge(n7, n8);
                Edge* e11 = graph.create_edge(n4, n9);
                Edge* e12 = graph.create_edge(n9, n7);

                IntegratedSnarlFinder snarl_finder(graph);
                SnarlDistanceIndex distance_index;
                fill_in_distance_index(&distance_index, &graph, &snarl_finder);
                SECTION ("Snarl has the right children") {
                    net_handle_t chain3 = distance_index.get_parent(distance_index.get_node_net_handle(n3->id()));
                    net_handle_t chain4 = distance_index.get_parent(distance_index.get_node_net_handle(n4->id()));
                    net_handle_t chain5 = distance_index.get_parent(distance_index.get_node_net_handle(n5->id()));
                    net_handle_t chain6 = distance_index.get_parent(distance_index.get_node_net_handle(n6->id()));
                    net_handle_t chain9 = distance_index.get_parent(distance_index.get_node_net_handle(n9->id()));

                    net_handle_t snarl27 = distance_index.get_parent(chain3);
                    size_t child_count = 0;
                    distance_index.for_each_child(snarl27, [&](const net_handle_t& child) {
                        child_count++;
                    });
                    REQUIRE(child_count == 5);

                    REQUIRE(distance_index.canonical(distance_index.get_snarl_child_from_rank(snarl27, distance_index.get_rank_in_parent(chain3))) ==
                            distance_index.canonical(chain3));
                    REQUIRE(distance_index.canonical(distance_index.get_snarl_child_from_rank(snarl27, distance_index.get_rank_in_parent(chain4))) ==
                            distance_index.canonical(chain4));
                    REQUIRE(distance_index.canonical(distance_index.get_snarl_child_from_rank(snarl27, distance_index.get_rank_in_parent(chain5))) ==
                            distance_index.canonical(chain5));
                    REQUIRE(distance_index.canonical(distance_index.get_snarl_child_from_rank(snarl27, distance_index.get_rank_in_parent(chain6))) ==
                            distance_index.canonical(chain6));
                    REQUIRE(distance_index.canonical(distance_index.get_snarl_child_from_rank(snarl27, distance_index.get_rank_in_parent(chain9))) ==
                            distance_index.canonical(chain9));
                    
                }
                SECTION ("Distances in snarl using child ranks") {
                    net_handle_t chain3 = distance_index.get_parent(distance_index.get_node_net_handle(n3->id()));
                    size_t rank3 = distance_index.get_rank_in_parent(chain3);
                    net_handle_t chain4 = distance_index.get_parent(distance_index.get_node_net_handle(n4->id()));
                    size_t rank4 = distance_index.get_rank_in_parent(chain4);
                    net_handle_t chain5 = distance_index.get_parent(distance_index.get_node_net_handle(n5->id()));
                    size_t rank5 = distance_index.get_rank_in_parent(chain5);
                    net_handle_t chain6 = distance_index.get_parent(distance_index.get_node_net_handle(n6->id()));
                    size_t rank6 = distance_index.get_rank_in_parent(chain6);
                    net_handle_t chain9 = distance_index.get_parent(distance_index.get_node_net_handle(n9->id()));
                    size_t rank9 = distance_index.get_rank_in_parent(chain9);

                    net_handle_t snarl27 = distance_index.get_parent(chain3);

                    bool snarl_is_reversed = distance_index.is_reversed_in_parent(distance_index.get_node_net_handle(n2->id()));
                    
                    REQUIRE(distance_index.distance_in_snarl(snarl27, rank3, true, rank4, false) == 0); 
                    REQUIRE(distance_index.distance_in_snarl(snarl27, rank3, true, rank5, false) == 4); 
                    REQUIRE(distance_index.distance_in_snarl(snarl27, rank9, true, rank3, true) == std::numeric_limits<size_t>::max()); 
                    REQUIRE(distance_index.distance_in_snarl(snarl27, rank9, false, rank3, true) == 4);
                    REQUIRE(distance_index.distance_in_snarl(snarl27, snarl_is_reversed ? 1 : 0, false, rank4, false) == 0);
                    REQUIRE(distance_index.distance_in_snarl(snarl27, snarl_is_reversed ? 1 : 0, false, rank5, false) == 4);
                    REQUIRE(distance_index.distance_in_snarl(snarl27, snarl_is_reversed ? 1 : 0, false, snarl_is_reversed ? 0 : 1, false) == 5);
                    REQUIRE(distance_index.distance_in_snarl(snarl27, snarl_is_reversed ? 1 : 0, true, snarl_is_reversed ? 0 : 1, false) == 5);
                }

        }
        
        TEST_CASE("Snarls can be found", "[snarl_distance]") {
    
            // Build a toy graph
            // Top-level chain with snarls (1,6) and (6,9)
            // Snarl (1,6) has a child snarl (2,5)
            //
            const string graph_json = R"(
            
            {
                "node": [
                    {"id": 1, "sequence": "G"},
                    {"id": 2, "sequence": "A"},
                    {"id": 3, "sequence": "T"},
                    {"id": 4, "sequence": "GGG"},
                    {"id": 5, "sequence": "T"},
                    {"id": 6, "sequence": "A"},
                    {"id": 7, "sequence": "C"},
                    {"id": 8, "sequence": "A"},
                    {"id": 9, "sequence": "A"}
                ],
                "edge": [
                    {"from": 1, "to": 2},
                    {"from": 1, "to": 6},
                    {"from": 2, "to": 3},
                    {"from": 2, "to": 4},
                    {"from": 3, "to": 5},
                    {"from": 4, "to": 5},
                    {"from": 5, "to": 6},
                    {"from": 6, "to": 7},
                    {"from": 6, "to": 8},
                    {"from": 7, "to": 9},
                    {"from": 8, "to": 9}
                    
                ],
                "path": [
                    {"name": "hint", "mapping": [
                        {"position": {"node_id": 1}, "rank" : 1 },
                        {"position": {"node_id": 6}, "rank" : 2 },
                        {"position": {"node_id": 8}, "rank" : 3 },
                        {"position": {"node_id": 9}, "rank" : 4 }
                    ]}
                ]
            }
            
            )";
            
            // Make an actual graph
            VG graph;
            vg::io::json2graph(graph_json, &graph);
            
            // We need to see the path.
            REQUIRE(graph.paths.size() == 1);

            IntegratedSnarlFinder snarl_finder(graph); 
            SnarlDistanceIndex distance_index;
            fill_in_distance_index(&distance_index, &graph, &snarl_finder);
            SECTION("The snarl distance index finds the right snarls") {
                
                    
                SECTION("There are 2 top level snarls") {

                    net_handle_t root_handle = distance_index.get_root();
                    net_handle_t top_chain_handle;
                    size_t component_count = 0;
                    distance_index.for_each_child(root_handle, [&](const net_handle_t& child) {
                        component_count += 1;
                        top_chain_handle = child;
                        REQUIRE( distance_index.canonical(distance_index.get_parent(child))
                                == distance_index.canonical(root_handle));
                    });
                    REQUIRE(component_count == 1);

                    //The top-level chain contains two snarls, 1-6 and 6-9
                    REQUIRE(distance_index.is_chain(top_chain_handle));
                    size_t chain_child_i = 0;
                    net_handle_t child1; //snarl 1-6
                    net_handle_t child2; //snarl 6-9

                    //should go 1, (1-6), 6, (6-9), 9 in either order
                    distance_index.for_each_child(top_chain_handle, [&](const net_handle_t& child) {
                        if (chain_child_i == 0 || chain_child_i == 4) {
                            REQUIRE(distance_index.is_node(child));
                            REQUIRE((graph.get_id(distance_index.get_handle(child, &graph)) == 1 ||
                                    graph.get_id(distance_index.get_handle(child, &graph)) == 9));
                        } else if (chain_child_i == 2) {
                            REQUIRE(distance_index.is_node(child));
                            REQUIRE(graph.get_id(distance_index.get_handle(child, &graph)) == 6);
                        } else {
                            //This is the snarl 1-6 or 6-9
                            REQUIRE(distance_index.is_snarl(child));
                            id_t start = graph.get_id(distance_index.get_handle(
                                    distance_index.get_bound(child, false, false), &graph));
                            id_t end = graph.get_id(distance_index.get_handle(
                                    distance_index.get_bound(child, true, false), &graph));
                            if (start == 1 || end == 1) {
                                child1 = child;
                                REQUIRE(((start == 1 && end == 6) ||
                                         (start == 6 && end == 1) ));
                            } else {
                                REQUIRE((start == 9 || end == 9));
                                child2 = child;
                                REQUIRE(((start == 9 && end == 6) ||
                                         (start == 6 && end == 9) ));
                            }

                        }
                        chain_child_i ++;
                        REQUIRE( distance_index.canonical(distance_index.get_parent(child))
                                == distance_index.canonical(top_chain_handle));

                        return true;
                    });
                    REQUIRE(chain_child_i == 5);

                    SECTION( "Chain can only traverse start to end") {
                        size_t traversal_count = 0;
                        distance_index.for_each_traversal(top_chain_handle, [&](const net_handle_t net) {

                            bool start_end = distance_index.starts_at(net) == SnarlDecomposition::START &&
                                distance_index.ends_at(net) == SnarlDecomposition::END;
                            bool end_start = distance_index.starts_at(net) == SnarlDecomposition::END &&
                                distance_index.ends_at(net) == SnarlDecomposition::START;
                            REQUIRE((start_end || end_start));
                            traversal_count++;
                        });
                        REQUIRE(traversal_count == 2);
                    }
                    
                    SECTION("First child is from 1 end to 6 start") {
                        
                        {
                            handle_t start = distance_index.get_handle(distance_index.get_bound(child1, false, true), &graph);
                            handle_t end = distance_index.get_handle(distance_index.get_bound(child1, true, false), &graph);
                            
                            bool found_in_forward_orientation = (graph.get_id(start) == 1 &&
                                                                 graph.get_is_reverse(start) == false &&
                                                                 graph.get_id(end) == 6 &&
                                                                 graph.get_is_reverse(end) == false);
                            bool found_in_reverse_orientation = (graph.get_id(start) == 6 &&
                                                                 graph.get_is_reverse(start) == true &&
                                                                 graph.get_id(end) == 1 &&
                                                                 graph.get_is_reverse(end) == true);
                            bool found_snarl = found_in_forward_orientation || found_in_reverse_orientation;
                            REQUIRE(found_snarl);
                        }
                        SECTION( "Child1 can only traverse start to end") {
                            size_t traversal_count = 0;
                            distance_index.for_each_traversal(child1, [&](const net_handle_t net) {

                                bool start_end = distance_index.starts_at(net) == SnarlDecomposition::START &&
                                    distance_index.ends_at(net) == SnarlDecomposition::END;
                                bool end_start = distance_index.starts_at(net) == SnarlDecomposition::END &&
                                    distance_index.ends_at(net) == SnarlDecomposition::START;
                                REQUIRE((start_end || end_start));
                                traversal_count++;
                            });
                            REQUIRE(traversal_count == 2);
                        }
                        
                        SECTION("First child has a child from 2 end to 5 start") {
                            
                            size_t child_count = 0;
                            net_handle_t subchild;//Chain 2-5
                            distance_index.for_each_child(child1, [&](const net_handle_t& child) {
                                REQUIRE(distance_index.is_chain(child));
                                subchild = child;
                                child_count ++;
                                REQUIRE( distance_index.canonical(distance_index.get_parent(child))
                                == distance_index.canonical(child1));
                                return true;
                            });
                            REQUIRE(child_count == 1);

                            {
                                handle_t start = distance_index.get_handle(distance_index.get_bound(subchild, false, true), &graph);
                                handle_t end = distance_index.get_handle(distance_index.get_bound(subchild, true, false), &graph);

                                bool found_in_forward_orientation = (graph.get_id(start) == 2 &&
                                                                     graph.get_is_reverse(start) == false &&
                                                                     graph.get_id(end) == 5 &&
                                                                     graph.get_is_reverse(end) == false);
                                bool found_in_reverse_orientation = (graph.get_id(start) == 5 &&
                                                                     graph.get_is_reverse(start) == true &&
                                                                     graph.get_id(end)== 2 &&
                                                                     graph.get_is_reverse(end) == true);
                                bool found_snarl = found_in_forward_orientation || found_in_reverse_orientation;
                                REQUIRE(found_snarl);
                            }

                            
                            SECTION("Subchild has no children") {
                                //Subchild is chain 2-5, which only has trivial children
                                size_t subchild_count = 0;
                                REQUIRE(distance_index.is_chain(subchild));
                                distance_index.for_each_child(subchild, [&](const net_handle_t& child) {
                                    REQUIRE((distance_index.is_node(child) || distance_index.is_snarl(child)));
                                    if (distance_index.is_snarl(child)){
                                        distance_index.for_each_child(child, [&](const net_handle_t& grandchild) {
                                            REQUIRE(distance_index.is_trivial_chain(grandchild));
                                        });
                                    }

                                    size_t traversal_count = 0;
                                    distance_index.for_each_traversal(child, [&](const net_handle_t net) {

                                        bool start_end = distance_index.starts_at(net) == SnarlDecomposition::START &&
                                            distance_index.ends_at(net) == SnarlDecomposition::END;
                                        bool end_start = distance_index.starts_at(net) == SnarlDecomposition::END &&
                                            distance_index.ends_at(net) == SnarlDecomposition::START;
                                        REQUIRE((start_end || end_start));
                                        traversal_count++;
                                    });
                                    REQUIRE(traversal_count == 2);
                       
                                    subchild_count ++;
                                    return true;
                                });
                                REQUIRE(subchild_count == 3);
                            }
                                
                        }
                        
                    }
                    
                    SECTION("Second child is from 6 end to 9 start") {
                        {
                            handle_t start = distance_index.get_handle(distance_index.get_bound(child2, false, true), &graph);
                            handle_t end = distance_index.get_handle(distance_index.get_bound(child2, true, false), &graph);
                            bool found_in_forward_orientation = (graph.get_id(start)== 6 &&
                                                                 graph.get_is_reverse(start) == false &&
                                                                 graph.get_id(end)== 9 &&
                                                                 graph.get_is_reverse(end) == false);
                            bool found_in_reverse_orientation = (graph.get_id(start)== 9 &&
                                                                 graph.get_is_reverse(start) == true &&
                                                                 graph.get_id(end)== 6 &&
                                                                 graph.get_is_reverse(end) == true);
                            bool found_snarl = found_in_forward_orientation || found_in_reverse_orientation;
                            REQUIRE(found_snarl);
                        }
                        
                        SECTION("Second child has no grandchildren") {
                            //Subchild is snarl 2-5, which only has trivial children
                            size_t child_count = 0;
                            distance_index.for_each_child(child2, [&](const net_handle_t& subchild) {
                                REQUIRE(distance_index.is_trivial_chain(subchild));
                                child_count ++;
                                return true;
                            });
                            REQUIRE(child_count == 2);
                        }
                        SECTION( "Second child can only traverse start to end") {
                            size_t traversal_count = 0;
                            distance_index.for_each_traversal(child2, [&](const net_handle_t net) {

                                bool start_end = distance_index.starts_at(net) == SnarlDecomposition::START &&
                                    distance_index.ends_at(net) == SnarlDecomposition::END;
                                bool end_start = distance_index.starts_at(net) == SnarlDecomposition::END &&
                                    distance_index.ends_at(net) == SnarlDecomposition::START;
                                REQUIRE((start_end || end_start));
                                traversal_count++;
                            });
                            REQUIRE(traversal_count == 2);
                        }
                    }
                    
                }
                
            }
            SECTION("Minimum distances are correct") {
                REQUIRE(distance_index.minimum_distance(
                         1, false, 0, 8, false, 0) == 2);
                REQUIRE(distance_index.minimum_distance(
                         8, true, 0, 1, true, 0) == 2);
                REQUIRE(distance_index.minimum_distance(
                         4, false, 0, 9, false, 0) == 6);
                REQUIRE(distance_index.minimum_distance(
                         4, false, 0, 4, false, 2) == 2);
            }
        }

        TEST_CASE("Bubbles can be found in graphs with only heads", "[snarl_distance]") {
            
            // Build a toy graph
            const string graph_json = R"(
            
            {
                "node": [
                    {"id": 1, "sequence": "G"},
                    {"id": 2, "sequence": "A"}
                ],
                "edge": [
                    {"from": 1, "to": 2, "to_end": true}
                    
                ],
                "path": [
                    {"name": "hint", "mapping": [
                        {"position": {"node_id": 1}, "rank" : 1 },
                        {"position": {"node_id": 2, "is_reverse": true}, "rank" : 2 }
                    ]}
                ]
            }
            
            )";
            
            // Make an actual graph
            VG graph;
            vg::io::json2graph(graph_json, &graph);
            
            IntegratedSnarlFinder snarl_finder(graph); 
            SnarlDistanceIndex distance_index;
            fill_in_distance_index(&distance_index, &graph, &snarl_finder);

        
            SECTION("Root node has 1 child bubble") {
                //The root contains one connected component
                net_handle_t root_handle = distance_index.get_root();
                net_handle_t top_chain_handle;
                size_t component_count = 0;
                distance_index.for_each_child(root_handle, [&](const net_handle_t& child) {
                    component_count += 1;
                    top_chain_handle = child;
                });
                REQUIRE(component_count == 1);
                REQUIRE(distance_index.is_chain(top_chain_handle));

                net_handle_t child1;
                size_t chain_child_count = 0;
                distance_index.for_each_child(top_chain_handle, [&](const net_handle_t& child) {
                    chain_child_count++;
                    if (distance_index.is_snarl(child)) {
                        child1 = child;
                        handle_t start = distance_index.get_handle(distance_index.get_bound(child, false, true), &graph);
                        handle_t end = distance_index.get_handle(distance_index.get_bound(child, true, true), &graph);
                        if (graph.get_id(start) == 1) {
                            REQUIRE(graph.get_id(end) == 2);
                            REQUIRE(!graph.get_is_reverse(start));
                            REQUIRE(graph.get_is_reverse(end));
                        } else {
                            REQUIRE(graph.get_id(start) == 2);
                            REQUIRE(graph.get_id(end) == 1);
                            REQUIRE(graph.get_is_reverse(start));
                            REQUIRE(!graph.get_is_reverse(end));
                        }
                    } else {
                        REQUIRE(distance_index.is_node(child));
                    }
                });
                REQUIRE(chain_child_count == 2);

                SECTION( "Chain can only traverse start to end") {
                    size_t traversal_count = 0;
                    distance_index.for_each_traversal(top_chain_handle, [&](const net_handle_t net) {

                        bool start_end = distance_index.starts_at(net) == SnarlDecomposition::START &&
                            distance_index.ends_at(net) == SnarlDecomposition::END;
                        bool end_start = distance_index.starts_at(net) == SnarlDecomposition::END &&
                            distance_index.ends_at(net) == SnarlDecomposition::START;
                        REQUIRE((start_end || end_start));
                        traversal_count++;
                    });
                    REQUIRE(traversal_count == 2);
                }
            }
            SECTION("Minimum distances are correct") {
                REQUIRE(distance_index.minimum_distance(
                         1, false, 0, 2, false, 0) == std::numeric_limits<size_t>::max());
                REQUIRE(distance_index.minimum_distance(
                         1, false, 0, 2, true, 0) == 1);
            }
        }


        TEST_CASE("Bubbles can be found in bigger graphs with only heads", "[snarl_distance]") {
            
            // Build a toy graph
            const string graph_json = R"(
            
            {
                "node": [
                    {"id": 1, "sequence": "G"},
                    {"id": 2, "sequence": "A"},
                    {"id": 3, "sequence": "T"},
                    {"id": 4, "sequence": "GGG"},
                    {"id": 5, "sequence": "T"},
                    {"id": 6, "sequence": "A"},
                    {"id": 7, "sequence": "C"},
                    {"id": 8, "sequence": "A"},
                    {"id": 9, "sequence": "T"}
                ],
                "edge": [
                    {"from": 1, "to": 2},
                    {"from": 1, "to": 6},
                    {"from": 2, "to": 3},
                    {"from": 2, "to": 4},
                    {"from": 3, "to": 5},
                    {"from": 4, "to": 5},
                    {"from": 5, "to": 6},
                    {"from": 6, "to": 7},
                    {"from": 6, "to": 8},
                    {"from": 7, "to": 9, "to_end": true},
                    {"from": 8, "to": 9, "to_end": true}
                    
                ],
                "path": [
                    {"name": "hint", "mapping": [
                        {"position": {"node_id": 1}, "rank" : 1 },
                        {"position": {"node_id": 6}, "rank" : 2 },
                        {"position": {"node_id": 8}, "rank" : 3 },
                        {"position": {"node_id": 9, "is_reverse": true}, "rank" : 4 }
                    ]}
                ]
            }
            
            )";
            
            // Make an actual graph
            VG graph;
            vg::io::json2graph(graph_json, &graph);
            
            IntegratedSnarlFinder snarl_finder(graph); 
            SnarlDistanceIndex distance_index;
            fill_in_distance_index(&distance_index, &graph, &snarl_finder);
            
            SECTION("Root node has 2 child bubbles") {

                net_handle_t root_handle = distance_index.get_root();
                net_handle_t top_chain_handle;
                size_t component_count = 0;
                distance_index.for_each_child(root_handle, [&](const net_handle_t& child) {
                    component_count += 1;
                    top_chain_handle = child;
                });
                REQUIRE(component_count == 1);
                REQUIRE(distance_index.is_chain(top_chain_handle));


                //The top connected component is a chain with one snarl
                size_t child_i = 0;
                distance_index.for_each_child(top_chain_handle, [&](const net_handle_t& child) {
                    if (child_i == 0 || child_i == 4) {
                        //start or end of chain
                        REQUIRE(distance_index.is_node(child));
                    } else if (child_i == 1 || child_i == 3) {
                        REQUIRE(distance_index.is_snarl(child));
                        handle_t start = distance_index.get_handle(distance_index.get_bound(child, false, true), &graph);
                        handle_t end = distance_index.get_handle(distance_index.get_bound(child, true, true), &graph);
                        if (graph.get_id(start) == 1){
                            REQUIRE(graph.get_id(end) == 6);
                            REQUIRE(!graph.get_is_reverse(start));
                            REQUIRE(graph.get_is_reverse(end));
                        } else if (graph.get_id(end) == 1) {
                            REQUIRE(graph.get_id(start) == 6);
                            REQUIRE(graph.get_is_reverse(start));
                            REQUIRE(!graph.get_is_reverse(end));
                        } else if (graph.get_id(start) == 9) {
                            REQUIRE(graph.get_id(end) == 6);
                            REQUIRE(!graph.get_is_reverse(start));
                            REQUIRE(!graph.get_is_reverse(end));
                        } else if (graph.get_id(end) == 9){
                            REQUIRE(graph.get_id(start) == 6);
                            REQUIRE(!graph.get_is_reverse(start));
                            REQUIRE(!graph.get_is_reverse(end));
                        }

                    } else {
                        REQUIRE(distance_index.is_node(child));
                        REQUIRE(graph.get_id(distance_index.get_handle(child, &graph)) == 6);
                    }
                    child_i++;

                    SECTION( "Snarl can only traverse start to end") {
                        size_t traversal_count = 0;
                        distance_index.for_each_traversal(child, [&](const net_handle_t net) {

                            bool start_end = distance_index.starts_at(net) == SnarlDecomposition::START &&
                                distance_index.ends_at(net) == SnarlDecomposition::END;
                            bool end_start = distance_index.starts_at(net) == SnarlDecomposition::END &&
                                distance_index.ends_at(net) == SnarlDecomposition::START;
                            REQUIRE((start_end || end_start));
                            traversal_count++;
                        });
                        REQUIRE(traversal_count == 2);
                    }
                        });
                        REQUIRE(child_i == 5);
                SECTION( "Chain can only traverse start to end") {
                    size_t traversal_count = 0;
                    distance_index.for_each_traversal(top_chain_handle, [&](const net_handle_t net) {
    
                        bool start_end = distance_index.starts_at(net) == SnarlDecomposition::START &&
                            distance_index.ends_at(net) == SnarlDecomposition::END;
                        bool end_start = distance_index.starts_at(net) == SnarlDecomposition::END &&
                            distance_index.ends_at(net) == SnarlDecomposition::START;
                        REQUIRE((start_end || end_start));
                        traversal_count++;
                    });
                    REQUIRE(traversal_count == 2);
                }
            }
            SECTION("Minimum distances are correct") {
                REQUIRE(distance_index.minimum_distance(
                         1, false, 0, 6, false, 0) == 1);
                REQUIRE(distance_index.minimum_distance(
                         1, false, 0, 2, false, 0) == 1);
                REQUIRE(distance_index.minimum_distance(
                         1, false, 0, 4, false, 0) == 2);
                REQUIRE(distance_index.minimum_distance(
                         1, false, 0, 4, false, 2) == 4);
                REQUIRE(distance_index.minimum_distance(
                         5, false, 0, 9, false, 0) == std::numeric_limits<size_t>::max());
                REQUIRE(distance_index.minimum_distance(
                         1, false, 0, 9, false, 0) == std::numeric_limits<size_t>::max());
                REQUIRE(distance_index.minimum_distance(
                         9, true, 0, 1, true, 0) == std::numeric_limits<size_t>::max());
                REQUIRE(distance_index.minimum_distance(
                         1, false, 0, 9, true, 0) == 3);
            }
        }

        TEST_CASE("Bubbles can be found in graphs with only tails", "[snarl_distance]") {
            
            // Build a toy graph
            const string graph_json = R"(
            
            {
                "node": [
                    {"id": 1, "sequence": "C"},
                    {"id": 2, "sequence": "A"},
                    {"id": 3, "sequence": "T"},
                    {"id": 4, "sequence": "GGG"},
                    {"id": 5, "sequence": "T"},
                    {"id": 6, "sequence": "A"},
                    {"id": 7, "sequence": "C"},
                    {"id": 8, "sequence": "A"},
                    {"id": 9, "sequence": "A"}
                ],
                "edge": [
                    {"from": 1, "to": 2, "from_start": true},
                    {"from": 1, "to": 6, "from_start": true},
                    {"from": 2, "to": 3},
                    {"from": 2, "to": 4},
                    {"from": 3, "to": 5},
                    {"from": 4, "to": 5},
                    {"from": 5, "to": 6},
                    {"from": 6, "to": 7},
                    {"from": 6, "to": 8},
                    {"from": 7, "to": 9},
                    {"from": 8, "to": 9}
                    
                ],
                "path": [
                    {"name": "hint", "mapping": [
                        {"position": {"node_id": 1, "is_reverse": true}, "rank" : 1 },
                        {"position": {"node_id": 6}, "rank" : 2 },
                        {"position": {"node_id": 8}, "rank" : 3 },
                        {"position": {"node_id": 9}, "rank" : 4 }
                    ]}
                ]
            }
            
            )";
            
            // Make an actual graph
            VG graph;
            vg::io::json2graph(graph_json, &graph);
         
            IntegratedSnarlFinder snarl_finder(graph); 
            SnarlDistanceIndex distance_index;
            fill_in_distance_index(&distance_index, &graph, &snarl_finder);
            
            SECTION("Root node has 2 child bubbles") {

                net_handle_t root_handle = distance_index.get_root();
                net_handle_t top_chain_handle;
                size_t component_count = 0;
                distance_index.for_each_child(root_handle, [&](const net_handle_t& child) {
                    component_count += 1;
                    top_chain_handle = child;
                });
                REQUIRE(component_count == 1);
                REQUIRE(distance_index.is_chain(top_chain_handle));


                //The top connected component is a chain with one snarl
                size_t child_i = 0;
                distance_index.for_each_child(top_chain_handle, [&](const net_handle_t& child) {
                    if (child_i == 0 || child_i == 4) {
                        //start or end of chain
                        REQUIRE(distance_index.is_node(child));
                    } else if (child_i == 1 || child_i == 3) {
                        REQUIRE(distance_index.is_snarl(child));
                        handle_t start = distance_index.get_handle(distance_index.get_bound(child, false, true), &graph);
                        handle_t end = distance_index.get_handle(distance_index.get_bound(child, true, true), &graph);
                        if (graph.get_id(start) == 1){
                            REQUIRE(graph.get_id(end) == 6);
                            REQUIRE(graph.get_is_reverse(start));
                            REQUIRE(graph.get_is_reverse(end));
                        } else if (graph.get_id(end) == 1) {
                            REQUIRE(graph.get_id(start) == 6);
                            REQUIRE(graph.get_is_reverse(start));
                            REQUIRE(graph.get_is_reverse(end));
                        } else if (graph.get_id(start) == 9) {
                            REQUIRE(graph.get_id(end) == 6);
                            REQUIRE(graph.get_is_reverse(start));
                            REQUIRE(!graph.get_is_reverse(end));
                        } else if (graph.get_id(end) == 9){
                            REQUIRE(graph.get_id(start) == 6);
                            REQUIRE(!graph.get_is_reverse(start));
                            REQUIRE(graph.get_is_reverse(end));
                        }

                    } else {
                        REQUIRE(distance_index.is_node(child));
                        REQUIRE(graph.get_id(distance_index.get_handle(child, &graph)) == 6);
                    }
                    child_i++;
                    SECTION( "child can only traverse start to end") {
                        size_t traversal_count = 0;
                        distance_index.for_each_traversal(child, [&](const net_handle_t net) {
    
                            bool start_end = distance_index.starts_at(net) == SnarlDecomposition::START &&
                                distance_index.ends_at(net) == SnarlDecomposition::END;
                            bool end_start = distance_index.starts_at(net) == SnarlDecomposition::END &&
                                distance_index.ends_at(net) == SnarlDecomposition::START;
                            REQUIRE((start_end || end_start));
                            traversal_count++;
                        });
                        REQUIRE(traversal_count == 2);
                    }
                });
                REQUIRE(child_i == 5);
            }
            SECTION("Minimum distances are correct") {
                REQUIRE(distance_index.minimum_distance(
                         1, false, 0, 2, false, 0) == std::numeric_limits<size_t>::max());
                REQUIRE(distance_index.minimum_distance(
                         1, true, 0, 2, false, 0) == 1);
                REQUIRE(distance_index.minimum_distance(
                         1, true, 0, 5, false, 0) == 3);
                REQUIRE(distance_index.minimum_distance(
                         1, true, 0, 4, false, 2) == 4);
                REQUIRE(distance_index.minimum_distance(
                         6, true, 0, 1, false, 0) == 1);
                REQUIRE(distance_index.minimum_distance(
                         9, true, 0, 1, false, 0) == 3);
                REQUIRE(distance_index.minimum_distance(
                         7, true, 0, 1, false, 0) == 2);
                REQUIRE(distance_index.minimum_distance(
                         8, true, 0, 1, false, 0) == 2);
                REQUIRE(distance_index.minimum_distance(
                         1, true, 0, 8, false, 0) == 2);
                REQUIRE(distance_index.minimum_distance(
                         1, false, 0, 8, false, 0) == std::numeric_limits<size_t>::max());
                REQUIRE(distance_index.minimum_distance(
                         8, true, 0, 1, true, 0) == std::numeric_limits<size_t>::max());
            }
        }

        TEST_CASE("Bubbles can be found when heads cannot reach tails", "[snarl_distance]") {
            
            // Build a toy graph
            // Looks like:
            //
            //    1\
            //  2---3
            //  v\4 v
            //
            // The head is 1, the tail is 4, 2 and 3 have self loops, and the graph is connected.
            // But the head cannot reach the tail.
            const string graph_json = R"(
            
            {
                "node": [
                    {"id": 1, "sequence": "A"},
                    {"id": 2, "sequence": "AA"},
                    {"id": 3, "sequence": "AA"},
                    {"id": 4, "sequence": "AA"}
                ],
                "edge": [
                    {"from": 1, "to": 3},
                    {"from": 2, "to": 4},
                    {"from": 2, "to": 3},
                    {"from": 2, "to": 2},
                    {"from": 3, "to": 3}            
                ]
            }
            
            )";
            
            // Make an actual graph
            VG graph;
            vg::io::json2graph(graph_json, &graph);
            
            IntegratedSnarlFinder snarl_finder(graph); 
            SnarlDistanceIndex distance_index;
            fill_in_distance_index(&distance_index, &graph, &snarl_finder);
           
            SECTION("Root should have one child actual bubble") {

                net_handle_t root_handle = distance_index.get_root();
                net_handle_t top_chain_handle;
                size_t component_count = 0;
                distance_index.for_each_child(root_handle, [&](const net_handle_t& child) {
                    component_count += 1;
                    top_chain_handle = child;
                });
                REQUIRE(component_count == 1);
                REQUIRE(distance_index.is_chain(top_chain_handle));


                //The top connected component is a chain with one snarl
                size_t child_i = 0;
                distance_index.for_each_child(top_chain_handle, [&](const net_handle_t& child) {
                    if (distance_index.is_snarl(child)) {
                        REQUIRE(distance_index.is_snarl(child));
                        size_t grandchild_count = 0;
                        distance_index.for_each_child(child, [&](const net_handle_t& grandchild) {
                            REQUIRE(distance_index.is_trivial_chain(grandchild));
                            grandchild_count++;
                        });
                        REQUIRE(grandchild_count == 2);
                        /*TODO: I think it should have no connectivity
                        SECTION( "snarl can only traverse start-tip or end-tip") {
                            size_t traversal_count = 0;
                            distance_index.for_each_traversal(child, [&](const net_handle_t net) {
                                traversal_count++;
                            });
                            REQUIRE(traversal_count == 0);
                        }
                        */
                    }
                    child_i++;
                });
                REQUIRE(child_i == 3);
            }
            SECTION("Minimum distances are correct") {
                REQUIRE(distance_index.minimum_distance(
                         1, false, 0, 2, false, 0) == std::numeric_limits<size_t>::max());
                REQUIRE(distance_index.minimum_distance(
                         1, false, 0, 4, false, 0) == std::numeric_limits<size_t>::max());
                REQUIRE(distance_index.minimum_distance(
                         1, false, 0, 4, false, 0) == std::numeric_limits<size_t>::max());
                REQUIRE(distance_index.minimum_distance(
                         3, false, 0, 4, false, 0) == std::numeric_limits<size_t>::max());
                REQUIRE(distance_index.minimum_distance(
                         1, false, 0, 3, false, 0) == 1);
                REQUIRE(distance_index.minimum_distance(
                         3, false, 1, 3, false, 0) == 1);
                REQUIRE(distance_index.minimum_distance(
                         2, false, 1, 2, false, 0) == 1);
                REQUIRE(distance_index.minimum_distance(
                         2, false, 0, 4, false, 0) == 2);
                REQUIRE(distance_index.minimum_distance(
                         2, false, 0, 3, false, 0) == 2);
                REQUIRE(distance_index.minimum_distance(
                         4, false, 1, 4, false, 0) == std::numeric_limits<size_t>::max());
            }
        }

        TEST_CASE("Chain can be found when heads cannot reach tails", "[snarl_distance]") {
            
            // Build a toy graph
            // Looks like:
            //
            //1---2
            //     \
            //  3---4
            //   \
            //    5---6 
            //
            // This makes a chain with snarls (1,2), (2,5), (5,6)
            // where (1,2) and (5,6) are trivial and the snarl (2,5) is not start-end reachable
            //
            // TODO: I think this would break the distance index's chain prefix sum
            const string graph_json = R"(
            
            {
                "node": [
                    {"id": 1, "sequence": "A"},
                    {"id": 2, "sequence": "A"},
                    {"id": 3, "sequence": "A"},
                    {"id": 4, "sequence": "A"},
                    {"id": 5, "sequence": "A"},
                    {"id": 6, "sequence": "A"}
                ],
                "edge": [
                    {"from": 1, "to": 2},
                    {"from": 3, "to": 4},
                    {"from": 5, "to": 6},
                    {"from": 2, "to": 4},
                    {"from": 3, "to": 5}
                ]
            }
            
            )";
            
            // Make an actual graph
            VG graph;
            vg::io::json2graph(graph_json, &graph);
            
            IntegratedSnarlFinder snarl_finder(graph); 
            SnarlDistanceIndex distance_index;
            fill_in_distance_index(&distance_index, &graph, &snarl_finder);
           
            SECTION("Root should have one child actual bubble") {

                net_handle_t root_handle = distance_index.get_root();
                net_handle_t top_chain_handle;
                size_t component_count = 0;
                distance_index.for_each_child(root_handle, [&](const net_handle_t& child) {
                    component_count += 1;
                    top_chain_handle = child;
                });
                REQUIRE(component_count == 1);
                REQUIRE(distance_index.is_chain(top_chain_handle));


                //The top connected component is a chain with one snarl
                size_t child_i = 0;
                distance_index.for_each_child(top_chain_handle, [&](const net_handle_t& child) {
                    if (distance_index.is_snarl(child)) {
                        REQUIRE(distance_index.is_snarl(child));
                        size_t grandchild_count = 0;
                        distance_index.for_each_child(child, [&](const net_handle_t& grandchild) {
                            REQUIRE(distance_index.is_trivial_chain(grandchild));
                            grandchild_count++;
                        });
                        REQUIRE(grandchild_count == 2);
                    }
                    child_i++;
                });
                REQUIRE(child_i == 5);
            }
            SECTION("Minimum distances are correct") {
                REQUIRE(distance_index.minimum_distance(
                         1, false, 0, 2, false, 0) == 1);
                REQUIRE(distance_index.minimum_distance(
                         1, false, 0, 3, false, 0) == std::numeric_limits<size_t>::max());
                REQUIRE(distance_index.minimum_distance(
                         1, false, 0, 4, false, 0) == 2);
                REQUIRE(distance_index.minimum_distance(
                         1, false, 0, 5, false, 0) == std::numeric_limits<size_t>::max());
                REQUIRE(distance_index.minimum_distance(
                         1, false, 0, 6, false, 0) == std::numeric_limits<size_t>::max());
                REQUIRE(distance_index.minimum_distance(
                         2, false, 0, 4, false, 0) == 1);
                REQUIRE(distance_index.minimum_distance(
                         2, false, 0, 3, false, 0) == std::numeric_limits<size_t>::max());
                REQUIRE(distance_index.minimum_distance(
                         2, false, 0, 5, false, 0) == std::numeric_limits<size_t>::max());
                REQUIRE(distance_index.minimum_distance(
                         2, false, 0, 6, false, 0) == std::numeric_limits<size_t>::max());
                REQUIRE(distance_index.minimum_distance(
                         5, true, 0, 6, true, 0) == std::numeric_limits<size_t>::max());
                REQUIRE(distance_index.minimum_distance(
                         5, true, 0, 4, true, 0) == std::numeric_limits<size_t>::max());
                REQUIRE(distance_index.minimum_distance(
                         5, true, 0, 1, true, 0) == std::numeric_limits<size_t>::max());
                REQUIRE(distance_index.minimum_distance(
                         5, true, 0, 2, true, 0) == std::numeric_limits<size_t>::max());
                REQUIRE(distance_index.minimum_distance(
                         5, true, 0, 3, true, 0) == 1);
                REQUIRE(distance_index.minimum_distance(
                         5, true, 0, 4, true, 0) == std::numeric_limits<size_t>::max());
                REQUIRE(distance_index.minimum_distance(
                         6, true, 0, 4, true, 0) == std::numeric_limits<size_t>::max());
                REQUIRE(distance_index.minimum_distance(
                         3, false, 0, 4, false, 0) == 1);
                REQUIRE(distance_index.minimum_distance(
                         3, false, 0, 3, false, 0) == 0);
            }
        }
        TEST_CASE("Distance index can deal with chains that loop at the root", "[snarl_distance]") {
            //TODO: I think it should actually be a chain, whose parent is a root snarl
            
            // Build a toy graph
            const string graph_json = R"(
            
            {
                "node": [
                    {"id": 1, "sequence": "G"},
                    {"id": 2, "sequence": "A"}
                ],
                "edge": [
                    {"from": 1, "to": 2},
                    {"from": 2, "to": 1}
                    
                ],
                "path": [
                    {"name": "hint", "mapping": [
                        {"position": {"node_id": 1}, "rank" : 1 },
                        {"position": {"node_id": 2}, "rank" : 2 }
                    ]}
                ]
            }
            
            )";
            
            // Make an actual graph
            VG graph;
            vg::io::json2graph(graph_json, &graph);
            
            IntegratedSnarlFinder snarl_finder(graph); 
            SnarlDistanceIndex distance_index;
            fill_in_distance_index(&distance_index, &graph, &snarl_finder);
           
            SECTION("Root should have one child actual bubble") {

                net_handle_t root_handle = distance_index.get_root();
                net_handle_t top_chain_handle;
                size_t component_count = 0;
                distance_index.for_each_child(root_handle, [&](const net_handle_t& child) {
                    component_count += 1;
                    top_chain_handle = child;
                });
                REQUIRE(component_count == 1);
                REQUIRE(distance_index.is_chain(top_chain_handle));


                //The top connected component is a chain with one snarl
                size_t child_i = 0;
                distance_index.for_each_child(top_chain_handle, [&](const net_handle_t& child) {
                    REQUIRE(distance_index.is_node(child));
                    child_i++;
                    REQUIRE(child_i <= 2);
                });
                REQUIRE(child_i == 2);
            }
            SECTION("Traverse the looping chain going 'forward'") {

                net_handle_t root_handle = distance_index.get_root();
                net_handle_t top_chain_handle;
                distance_index.for_each_child(root_handle, [&](const net_handle_t& child) {
                    top_chain_handle = child;
                });
                net_handle_t chain_start_in_handle = distance_index.get_bound(top_chain_handle, false, true);
                net_handle_t chain_end_out_handle = distance_index.get_bound(top_chain_handle, true, false);
                // A looping chain's first node is both its start bound and its
                // end bound, so the start bound facing in is the end bound facing
                // out.
                REQUIRE(chain_start_in_handle == chain_end_out_handle);

                //Traverse start node in, to reach middle node going forward
                bool found_next_node = false;
                net_handle_t middle_forward_handle;
                distance_index.follow_net_edges(chain_start_in_handle, &graph, false, [&](const net_handle_t& next) {
                    REQUIRE(distance_index.is_node(next));
                    found_next_node = true;
                    middle_forward_handle = next;
                });
                REQUIRE(found_next_node);
                REQUIRE(distance_index.node_id(middle_forward_handle) != distance_index.node_id(chain_start_in_handle)); 
                //Traverse middle node going forward to reach the end node (start) going in (out)
                found_next_node = false;
                distance_index.follow_net_edges(middle_forward_handle, &graph, false, [&](const net_handle_t& next) {
                    REQUIRE(distance_index.is_node(next));
                    REQUIRE(next == chain_end_out_handle);
                    found_next_node = true;
                });
                REQUIRE(found_next_node);
                //Traverse end node going out to reach middle node going forward again
                found_next_node = false;
                distance_index.follow_net_edges(chain_end_out_handle, &graph, false, [&](const net_handle_t& next) {
                    REQUIRE(distance_index.is_node(next));
                    //TODO: IDK what the orientations should be
                    REQUIRE(distance_index.canonical(next) == distance_index.canonical(middle_forward_handle));
                    found_next_node = true;
                });
                REQUIRE(found_next_node);



            }
            SECTION("Traverse the looping chain going 'backward'") {

                net_handle_t root_handle = distance_index.get_root();
                net_handle_t top_chain_handle;
                distance_index.for_each_child(root_handle, [&](const net_handle_t& child) {
                    top_chain_handle = child;
                });
                net_handle_t chain_start_out_handle = distance_index.get_bound(top_chain_handle, false, false);
                net_handle_t chain_end_in_handle = distance_index.get_bound(top_chain_handle, true, true);
                REQUIRE(chain_end_in_handle == chain_start_out_handle);

                //Traverse end node in, to reach middle node going backward
                bool found_next_node = false;
                net_handle_t middle_backward_handle;
                distance_index.follow_net_edges(chain_end_in_handle, &graph, false, [&](const net_handle_t& next) {
                    REQUIRE(distance_index.is_node(next));
                    found_next_node = true;
                    middle_backward_handle = next;
                });
                REQUIRE(found_next_node);
                REQUIRE(distance_index.node_id(middle_backward_handle) != distance_index.node_id(chain_start_out_handle));
                //Traverse middle node going backward to reach the start node (end) going out (in)
                found_next_node = false;
                distance_index.follow_net_edges(middle_backward_handle, &graph, false, [&](const net_handle_t& next) {
                    REQUIRE(distance_index.is_node(next));
                    REQUIRE(distance_index.canonical(next) == distance_index.canonical(chain_start_out_handle));
                    found_next_node = true;
                });
                REQUIRE(found_next_node);
                //Traverse end node going out to reach middle node going forward again
                found_next_node = false;
                distance_index.follow_net_edges(chain_start_out_handle, &graph, false, [&](const net_handle_t& next) {
                    REQUIRE(distance_index.is_node(next));
                    REQUIRE(next == middle_backward_handle);
                    found_next_node = true;
                });
                REQUIRE(found_next_node);



            }
            SECTION("Minimum distances are correct") {
                REQUIRE(distance_index.minimum_distance(
                         1, false, 0, 2, false, 0) == 1);
                REQUIRE(distance_index.minimum_distance(
                         2, false, 0, 1, false, 0) == 1);
                REQUIRE(distance_index.minimum_distance(
                         1, false, 0, 1, false, 0) == 0);
                REQUIRE(distance_index.minimum_distance(
                         2, false, 0, 1, false, 0) == 1);
                REQUIRE(distance_index.minimum_distance(
                         1, true, 0, 2, true, 0) == 1);
                REQUIRE(distance_index.minimum_distance(
                         2, true, 0, 1, true, 0) == 1);
                REQUIRE(distance_index.minimum_distance(
                         1, false, 0, 2, true, 0) == std::numeric_limits<size_t>::max());
            }
            
            
        }

        TEST_CASE("Bubbles are created based on most distant connected tips", "[snarl_distance]") {
            
            // Build a toy graph
            // Looks like:
            //
            //       1\
            //  5--2---3--6
            //      \4  
            //
            // The head is 1, the tail is 4, 2 and 3 have self loops, and the graph is connected.
            // But the head cannot reach the tail.
            //
            // TODO: Check distances since this will create a multicomponent chain
            const string graph_json = R"(
            
            {
                "node": [
                    {"id": 1, "sequence": "A"},
                    {"id": 2, "sequence": "A"},
                    {"id": 3, "sequence": "A"},
                    {"id": 4, "sequence": "A"},
                    {"id": 5, "sequence": "A"},
                    {"id": 6, "sequence": "A"}
                ],
                "edge": [
                    {"from": 1, "to": 3},
                    {"from": 2, "to": 4},
                    {"from": 2, "to": 3},
                    {"from": 5, "to": 2},
                    {"from": 3, "to": 6}
                ]
            }
            
            )";
            
            // Make an actual graph
            VG graph;
            vg::io::json2graph(graph_json, &graph);
            
            IntegratedSnarlFinder snarl_finder(graph); 
            SnarlDistanceIndex distance_index;
            fill_in_distance_index(&distance_index, &graph, &snarl_finder);
           
            
                
            SECTION("Root should have three child actual bubbles") {


                net_handle_t root_handle = distance_index.get_root();
                net_handle_t top_chain_handle;
                size_t component_count = 0;
                distance_index.for_each_child(root_handle, [&](const net_handle_t& child) {
                    component_count += 1;
                    top_chain_handle = child;
                });
                REQUIRE(component_count == 1);
                REQUIRE(distance_index.is_chain(top_chain_handle));


                //The top connected component is a chain with one snarl
                size_t child_i = 0;
                distance_index.for_each_child(top_chain_handle, [&](const net_handle_t& child) {
                    if (distance_index.is_snarl(child)) {
                        REQUIRE(distance_index.is_snarl(child));
                        size_t grandchild_count = 0;
                        distance_index.for_each_child(child, [&](const net_handle_t& grandchild) {
                            REQUIRE(distance_index.is_trivial_chain(grandchild));
                            grandchild_count++;
                        });
                        REQUIRE(grandchild_count == 2);
                    } else {
                        REQUIRE(distance_index.is_node(child));
                        id_t id = graph.get_id(distance_index.get_handle(child, &graph));
                        REQUIRE((id == 5 || id == 2 || id == 3 || id == 6));
                    }
                    child_i++;
                });
                REQUIRE(child_i == 5);
            }
            SECTION("Minimum distances are correct") {
                REQUIRE(distance_index.minimum_distance(
                         1, false, 0, 3, false, 0) == 1);
                REQUIRE(distance_index.minimum_distance(
                         1, false, 0, 6, false, 0) == 2);
                REQUIRE(distance_index.minimum_distance(
                         5, false, 0, 6, false, 0) == 3);
                REQUIRE(distance_index.minimum_distance(
                         6, true, 0, 5, true, 0) == 3);
                REQUIRE(distance_index.minimum_distance(
                         2, false, 0, 6, false, 0) == 2);
                REQUIRE(distance_index.minimum_distance(
                         5, false, 0, 2, false, 0) == 1);
                REQUIRE(distance_index.minimum_distance(
                         1, false, 0, 2, false, 0) == std::numeric_limits<size_t>::max());
                REQUIRE(distance_index.minimum_distance(
                         1, true, 0, 2, true, 0) == std::numeric_limits<size_t>::max());
                REQUIRE(distance_index.minimum_distance(
                         1, false, 0, 4, false, 0) == std::numeric_limits<size_t>::max());
                REQUIRE(distance_index.minimum_distance(
                         1, false, 0, 4, true, 0) == std::numeric_limits<size_t>::max());
                REQUIRE(distance_index.minimum_distance(
                         4, false, 0, 1, false, 0) == std::numeric_limits<size_t>::max());
                REQUIRE(distance_index.minimum_distance(
                         4, false, 0, 2, false, 0) == std::numeric_limits<size_t>::max());
                REQUIRE(distance_index.minimum_distance(
                         4, false, 0, 3, false, 0) == std::numeric_limits<size_t>::max());
                REQUIRE(distance_index.minimum_distance(
                         4, false, 0, 5, false, 0) == std::numeric_limits<size_t>::max());
                REQUIRE(distance_index.minimum_distance(
                         4, false, 0, 6, false, 0) == std::numeric_limits<size_t>::max());
            }
        }
        
        
        TEST_CASE("DistanceIndex exposes chains correctly", "[snarl_distance]") {
            
            // We need a graph a chain in it.
            // Looks like:
            //
            //    2   5   8
            //  1   4   7   10 
            //    3   6   9
            //
            const string graph_json = R"(
            
            {
                "node": [
                    {"id": 1, "sequence": "A"},
                    {"id": 2, "sequence": "A"},
                    {"id": 3, "sequence": "A"},
                    {"id": 4, "sequence": "A"},
                    {"id": 5, "sequence": "A"},
                    {"id": 6, "sequence": "A"},
                    {"id": 7, "sequence": "A"},
                    {"id": 8, "sequence": "A"},
                    {"id": 9, "sequence": "A"},
                    {"id": 10, "sequence": "A"}
                ],
                "edge": [
                    {"from": 1, "to": 2},
                    {"from": 1, "to": 3},
                    {"from": 2, "to": 4},
                    {"from": 3, "to": 4},
                    {"from": 4, "to": 5},
                    {"from": 4, "to": 6},
                    {"from": 5, "to": 7},
                    {"from": 6, "to": 7},
                    {"from": 7, "to": 8},
                    {"from": 7, "to": 9},
                    {"from": 8, "to": 10},
                    {"from": 9, "to": 10}
                ]
            }
            
            )";
            
            // Make an actual graph
            VG graph;
            vg::io::json2graph(graph_json, &graph);
            
            IntegratedSnarlFinder snarl_finder(graph); 
            SnarlDistanceIndex distance_index;
            fill_in_distance_index(&distance_index, &graph, &snarl_finder);
            
                
            SECTION("There should be three top-level snarls") {


                net_handle_t root_handle = distance_index.get_root();
                net_handle_t top_chain_handle;
                size_t component_count = 0;
                distance_index.for_each_child(root_handle, [&](const net_handle_t& child) {
                    component_count += 1;
                    top_chain_handle = child;
                });
                REQUIRE(component_count == 1);
                REQUIRE(distance_index.is_chain(top_chain_handle));


                //The top connected component is a chain with one snarl
                size_t child_i = 0;
                vector<net_handle_t> top_snarls;
                distance_index.for_each_child(top_chain_handle, [&](const net_handle_t& child) {
                    REQUIRE( distance_index.canonical(distance_index.get_parent(child))
                                == distance_index.canonical(top_chain_handle));
                    if (child_i % 2 == 1) {
                        REQUIRE(distance_index.is_snarl(child));
                        top_snarls.emplace_back(child);
                    } else {
                        REQUIRE(distance_index.is_node(child));
                    } 
                    child_i++;
                });
                REQUIRE(child_i == 7);

                SECTION("They should be in a chain") {
                    for (net_handle_t& snarl : top_snarls) {
                        REQUIRE( distance_index.is_chain(distance_index.get_parent(snarl)));
                    }
                }
                
                SECTION("They should be in the same chain") {
                    for (net_handle_t& snarl : top_snarls) {
                        REQUIRE( distance_index.canonical(distance_index.get_parent(snarl))
                                == distance_index.canonical(top_chain_handle));
                    }
                }
                
            }
         
            SECTION("Minimum distances are correct") {
                REQUIRE(distance_index.minimum_distance(
                         1, false, 0, 2, false, 0) == 1); 
                REQUIRE(distance_index.minimum_distance(
                         1, false, 0, 3, false, 0) == 1);
                REQUIRE(distance_index.minimum_distance(
                         1, false, 0, 4, false, 0) == 2); 
                REQUIRE(distance_index.minimum_distance(
                         1, false, 0, 5, false, 0) == 3); 
                REQUIRE(distance_index.minimum_distance(
                         1, false, 0, 6, false, 0) == 3); 
                REQUIRE(distance_index.minimum_distance(
                         1, false, 0, 7, false, 0) == 4); 
                REQUIRE(distance_index.minimum_distance(
                         1, false, 0, 8, false, 0) == 5); 
                REQUIRE(distance_index.minimum_distance(
                         1, false, 0, 9, false, 0) == 5); 
                REQUIRE(distance_index.minimum_distance(
                         1, false, 0, 10, false, 0) == 6); 
            }
        }
        
        TEST_CASE("chain start and end functions work on difficult chains", "[snarl_distance]") {
            // This graph will have a snarl from 1 to 8, a snarl from 2 to 4, and a
            // snarl from 4 to 7, with a chain in the top snarl. The snarl from 4 to 7
            // will have a child snarl from 5 to 6 (an insertion of node 9)
            VG graph;
                
            Node* n1 = graph.create_node("GCA");
            Node* n2 = graph.create_node("T");
            Node* n3 = graph.create_node("G");
            Node* n4 = graph.create_node("CTGA");
            Node* n5 = graph.create_node("GCA");
            Node* n6 = graph.create_node("T");
            Node* n7 = graph.create_node("G");
            Node* n8 = graph.create_node("CTGA");
            Node* n9 = graph.create_node("GCA");
            
            Edge* e1 = graph.create_edge(n1, n2);
            Edge* e2 = graph.create_edge(n1, n8);
            Edge* e3 = graph.create_edge(n2, n3);
            Edge* e4 = graph.create_edge(n2, n4);
            Edge* e5 = graph.create_edge(n3, n4);
            Edge* e6 = graph.create_edge(n4, n5);
            Edge* e7 = graph.create_edge(n4, n7);
            Edge* e8 = graph.create_edge(n5, n6);
            Edge* e9 = graph.create_edge(n5, n9);
            Edge* e10 = graph.create_edge(n9, n6);
            Edge* e11 = graph.create_edge(n6, n7);
            Edge* e12 = graph.create_edge(n7, n8);
            
            // Work out its snarls
            IntegratedSnarlFinder snarl_finder(graph); 
            SnarlDistanceIndex distance_index;
            fill_in_distance_index(&distance_index, &graph, &snarl_finder);
                
            //The root contains one connected component
            net_handle_t root_handle = distance_index.get_root();
            net_handle_t top_chain_handle;
            size_t component_count = 0;
            distance_index.for_each_child(root_handle, [&](const net_handle_t& child) {
                component_count += 1;
                REQUIRE(distance_index.is_chain(child));
                top_chain_handle = child;
            });
            REQUIRE(component_count == 1);
            
            size_t top_child_count = 0;
            net_handle_t top_snarl;
            distance_index.for_each_child(top_chain_handle, [&](const net_handle_t& child) {
                top_child_count += 1;
                if (distance_index.is_snarl(child)){
                    top_snarl = child;
                } else {
                    REQUIRE(distance_index.is_node(child));
                    id_t id = graph.get_id(distance_index.get_handle(child, &graph));
                    REQUIRE((id == 1 || id == 8));
                }
            });
            REQUIRE(top_child_count == 3);
            id_t start_id = graph.get_id(distance_index.get_handle(distance_index.get_bound(top_snarl, false, false), &graph));
            id_t end_id = graph.get_id(distance_index.get_handle(distance_index.get_bound(top_snarl, true, false), &graph));
            REQUIRE((start_id == 1 || start_id == 8));
            REQUIRE((end_id == 1 || end_id == 8));
            REQUIRE(start_id != end_id);

            size_t snarl_child_count = 0;
            net_handle_t child_chain;
            distance_index.for_each_child(top_snarl, [&](const net_handle_t& child) {
                snarl_child_count++;
                REQUIRE(distance_index.is_chain(child));
                REQUIRE(!distance_index.is_trivial_chain(child));
                child_chain = child;
            });
            REQUIRE(snarl_child_count == 1);
            // Make sure we have one chain    
            
            net_handle_t snarl1;
            net_handle_t snarl2;
            size_t chain_child_count = 0;
            distance_index.for_each_child(child_chain, [&](const net_handle_t& child) {
                if (distance_index.is_snarl(child)) {
                    id_t start = graph.get_id(distance_index.get_handle(distance_index.get_bound(child, false, false), &graph));
                    id_t end = graph.get_id(distance_index.get_handle(distance_index.get_bound(child, true, false), &graph));
                    if ((start == 2 && end == 4) || (start == 4 && end == 2)){
                        snarl1 = child;
                    } else {
                        REQUIRE(((start == 7 && end == 4) || (start == 4 && end == 7)));
                        snarl2 = child;
                    }
                } else {
                    REQUIRE(distance_index.is_node(child));
                }
                chain_child_count++;
            });
            REQUIRE(chain_child_count == 5);

            
            SECTION("A chain can be found from a member snarl") {
                REQUIRE(distance_index.canonical(distance_index.get_parent(snarl1)) == 
                        distance_index.canonical(child_chain));
                REQUIRE(distance_index.canonical(distance_index.get_parent(snarl2)) == 
                        distance_index.canonical(child_chain));
                
            }
         
            SECTION("Minimum distances are correct") {
                REQUIRE(distance_index.minimum_distance(
                         1, false, 0, 2, false, 0) == 3);
                REQUIRE(distance_index.minimum_distance(
                         1, false, 0, 3, false, 0) == 4);
                REQUIRE(distance_index.minimum_distance(
                         1, false, 0, 4, false, 0) == 4);
                REQUIRE(distance_index.minimum_distance(
                         1, false, 0, 5, false, 0) == 8);
                REQUIRE(distance_index.minimum_distance(
                         1, false, 0, 6, false, 0) == 11);
                REQUIRE(distance_index.minimum_distance(
                         1, false, 0, 9, false, 0) == 11);
                REQUIRE(distance_index.minimum_distance(
                         1, false, 0, 7, false, 0) == 8);
                REQUIRE(distance_index.minimum_distance(
                         1, false, 0, 8, false, 0) == 3);
            }
        }


        TEST_CASE( "Distance index can deal with edges in the root", "[snarl_distance]" ) {
            VG graph;
                
            // We have this dumbell-shaped graph, where you have to break open
            // a cycle but just saying you go from a node to itself isn't a
            // valid snarl.
            //
            // TODO: CHeck for connectivity at the root
            
            Node* n1 = graph.create_node("A");
            Node* n2 = graph.create_node("G");
            
            Edge* e1 = graph.create_edge(n1, n2);
            Edge* e2 = graph.create_edge(n1, n1, true, false);
            Edge* e3 = graph.create_edge(n2, n2, false, true);
            
            IntegratedSnarlFinder snarl_finder(graph); 
            SnarlDistanceIndex distance_index;
            fill_in_distance_index(&distance_index, &graph, &snarl_finder);
           
            SECTION("Root should have one child actual bubble") {

                net_handle_t root_handle = distance_index.get_root();
                size_t component_count = 0;
                distance_index.for_each_child(root_handle, [&](const net_handle_t& child) {

                    REQUIRE(distance_index.is_chain(child));
                    REQUIRE(distance_index.starts_at(child) == SnarlDecomposition::START);
                    REQUIRE(distance_index.ends_at(child) == SnarlDecomposition::END);
                    REQUIRE(distance_index.is_root(distance_index.get_parent(child)));

                    //Following edges of a start-end handle reaches the end
                    distance_index.follow_net_edges(child, &graph, false, [&](const net_handle_t& next) {
                        REQUIRE(distance_index.is_chain(next));
                        REQUIRE((distance_index.starts_at(next) == SnarlDecomposition::END 
                              && distance_index.ends_at(next) == SnarlDecomposition::START));
                    });
                    //Going left gives the END_START traversal. A walk can
                    //traverse the chain end to start, take the self-loop on
                    //the start of node 1, and come back in at the start of
                    //the chain.
                    distance_index.follow_net_edges(child, &graph, true, [&](const net_handle_t& next) {
                        REQUIRE(distance_index.is_chain(next));
                        REQUIRE((distance_index.starts_at(next) == SnarlDecomposition::END 
                              && distance_index.ends_at(next) == SnarlDecomposition::START));
                    });

                    //Flipping the handle to a end-start handle, we can find the start
                    net_handle_t flipped_child = distance_index.flip(child);

                    REQUIRE(distance_index.starts_at(flipped_child) == SnarlDecomposition::END);
                    REQUIRE(distance_index.ends_at(flipped_child) == SnarlDecomposition::START);
                    distance_index.follow_net_edges(flipped_child, &graph, false, [&](const net_handle_t& next) {
                        REQUIRE(distance_index.is_chain(next));
                        REQUIRE((distance_index.starts_at(next) == SnarlDecomposition::START 
                              && distance_index.ends_at(next) == SnarlDecomposition::END));
                    });
                    //Going left gives the START_END traversal. A walk can
                    //traverse the chain start to end, take the self-loop on
                    //the end of node 2, and come back in at the end of the
                    //chain.
                    distance_index.follow_net_edges(flipped_child, &graph, true, [&](const net_handle_t& next) {
                        REQUIRE(distance_index.is_chain(next));
                        REQUIRE((distance_index.starts_at(next) == SnarlDecomposition::START 
                              && distance_index.ends_at(next) == SnarlDecomposition::END));
                    });



                    component_count += 1;
                });
                REQUIRE(component_count == 1);

            }
            
         
            SECTION("Minimum distances are correct") {
                REQUIRE(distance_index.minimum_distance(
                         1, false, 0, 2, false, 0) == 1);
                REQUIRE(distance_index.minimum_distance(
                         2, true, 0, 1, true, 0) == 1);
                REQUIRE(distance_index.minimum_distance(
                         1, false, 0, 2, true, 0) == 2);
                REQUIRE(distance_index.minimum_distance(
                         1, false, 0, 1, true, 0) == 3);
                REQUIRE(distance_index.minimum_distance(
                         1, true, 0, 1, false, 0) == 1);
                REQUIRE(distance_index.minimum_distance(
                         1, true, 0, 2, false, 0) == 2);
                REQUIRE(distance_index.minimum_distance(
                         1, true, 0, 2, true, 0) == 3);
                REQUIRE(distance_index.minimum_distance(
                         2, false, 0, 1, true, 0) == 2);
                REQUIRE(distance_index.minimum_distance(
                         2, false, 0, 2, true, 0) == 1);
            }
        }
        
        TEST_CASE( "Distance index can deal with a bigger graph with no ordinary cycles", "[snarl_distance]" ) {
            //Four components of the root: 1, 4, and 5 are single nodes, 2-3 is a chain
            VG graph;
                
            Node* n1 = graph.create_node("GCA");
            Node* n2 = graph.create_node("T");
            Node* n3 = graph.create_node("G");
            Node* n4 = graph.create_node("CTGA");
            Node* n5 = graph.create_node("GCA");
            
            Edge* e1 = graph.create_edge(n1, n2);
            Edge* e2 = graph.create_edge(n1, n2, true, false);
            Edge* e3 = graph.create_edge(n2, n3);
            Edge* e4 = graph.create_edge(n3, n4);
            Edge* e5 = graph.create_edge(n3, n5);
            Edge* e6 = graph.create_edge(n4, n5);
            Edge* e7 = graph.create_edge(n5, n3, false, true);
            
           
            IntegratedSnarlFinder snarl_finder(graph); 
            
            SnarlDistanceIndex distance_index;
            fill_in_distance_index(&distance_index, &graph, &snarl_finder);
           
            SECTION("Find all the nodes") {

                net_handle_t root_handle = distance_index.get_root();
                size_t component_count = 0;
                size_t chain_count = 0;
                size_t node_count = 0;
                distance_index.for_each_child(root_handle, [&](const net_handle_t& child) {
                    //REQUIRE(distance_index.canonical(distance_index.get_parent(child)) == distance_index.canonical(root_handle));
                    REQUIRE(distance_index.is_root(distance_index.get_parent(child)));
                    component_count += 1;
                    if (distance_index.is_node(child) || distance_index.is_trivial_chain(child)) {
                        node_count ++;
                    } else if (distance_index.is_chain(child)) {
                        chain_count ++;
                    } else {
                        REQUIRE(false);
                    }
                });
                //TODO: The way it is now there's four components but I don't think this must be true
                REQUIRE(component_count == 4);
                REQUIRE(node_count == 3);
                REQUIRE(chain_count == 1);

            }
            
            SECTION("Minimum distances are correct") {
                REQUIRE(distance_index.minimum_distance(
                         1, false, 0, 2, false, 0) == 3);
                REQUIRE(distance_index.minimum_distance(
                         1, false, 0, 3, false, 0) == 4);
                REQUIRE(distance_index.minimum_distance(
                         1, false, 0, 4, false, 0) == 5);
                REQUIRE(distance_index.minimum_distance(
                         1, false, 0, 5, false, 0) == 5);
                REQUIRE(distance_index.minimum_distance(
                         1, true, 0, 2, false, 0) == 3);
                REQUIRE(distance_index.minimum_distance(
                         1, true, 0, 3, false, 0) == 4);
                REQUIRE(distance_index.minimum_distance(
                         1, true, 0, 4, false, 0) == 5);
                REQUIRE(distance_index.minimum_distance(
                         1, true, 0, 5, false, 0) == 5);

                REQUIRE(distance_index.minimum_distance(
                         5, false, 1, 5, false, 0) == 9);
                REQUIRE(distance_index.minimum_distance(
                         5, false, 0, 4, false, 0) == 10);
                REQUIRE(distance_index.minimum_distance(
                         3, false, 0, 3, true, 0) == 4);
                REQUIRE(distance_index.minimum_distance(
                         2, false, 0, 2, true, 0) == 6);
                REQUIRE(distance_index.minimum_distance(
                         2, true, 0, 3, true, 0) == 9);
                REQUIRE(distance_index.minimum_distance(
                         3, false, 0, 2, false, 0) == 9);
                REQUIRE(distance_index.minimum_distance(
                         3, false, 0, 3, true, 0) == 4);
            }
        }
        TEST_CASE( "Snarl distance index can deal with loops in a chain", "[snarl_distance]") {
            VG graph;
                
            //chain 1-8-10-12
            Node* n1 = graph.create_node("GCA");
            Node* n2 = graph.create_node("T");
            Node* n3 = graph.create_node("G");
            Node* n4 = graph.create_node("CTGA");
            Node* n5 = graph.create_node("GCA");
            Node* n6 = graph.create_node("G");
            Node* n7 = graph.create_node("T");
            Node* n8 = graph.create_node("GAAT");
            Node* n9 = graph.create_node("CTG");
            Node* n10 = graph.create_node("G");
            Node* n11 = graph.create_node("C");
            Node* n12 = graph.create_node("GCAA");
            
            Edge* e1 = graph.create_edge(n1, n2);
            Edge* e2 = graph.create_edge(n1, n8);
            Edge* e3 = graph.create_edge(n2, n3);
            Edge* e4 = graph.create_edge(n2, n4);
            Edge* e5 = graph.create_edge(n3, n5);
            Edge* e6 = graph.create_edge(n4, n5);
            Edge* e7 = graph.create_edge(n5, n5, true, false);
            Edge* e8 = graph.create_edge(n5, n6);
            Edge* e9 = graph.create_edge(n5, n7);
            Edge* e10 = graph.create_edge(n6, n7);
            Edge* e11 = graph.create_edge(n7, n8);
            Edge* e12 = graph.create_edge(n8, n9);
            Edge* e13 = graph.create_edge(n8, n10);
            Edge* e14 = graph.create_edge(n9, n10);
            Edge* e15 = graph.create_edge(n10, n11);
            Edge* e16 = graph.create_edge(n10, n12);
            Edge* e17 = graph.create_edge(n11, n12);
            Edge* e18 = graph.create_edge(n11, n11, false, true);
            Edge* e19 = graph.create_edge(n6, n6, false, true);
            
            path_handle_t path_handle = graph.create_path_handle("path");
            graph.append_step(path_handle,graph.get_handle(n4->id(), false)); 
            graph.append_step(path_handle,graph.get_handle(n6->id(), false)); 
           
            IntegratedSnarlFinder snarl_finder(graph); 
            SnarlDistanceIndex distance_index;
            fill_in_distance_index(&distance_index, &graph, &snarl_finder);
           
            SECTION("Minimum distances are correct") {
                REQUIRE(distance_index.minimum_distance(
                         1, false, 0, 7, true, 0) == 15);
                REQUIRE(distance_index.minimum_distance(
                         7, false, 0, 1, true, 0) == 13);
                REQUIRE(distance_index.minimum_distance(
                         4, false, 0, 10, true, 0) == 15);
                REQUIRE(distance_index.minimum_distance(
                         4, false, 0, 11, true, 0) == 14);
                REQUIRE(distance_index.minimum_distance(
                         12, true, 0, 12, false, 0) == 22);
                REQUIRE(distance_index.minimum_distance(
                         1, false, 0, 6, true, 0) == 9);
                REQUIRE(distance_index.minimum_distance(
                         5, false, 0, 5, true, 0) == 5);
                REQUIRE(distance_index.minimum_distance(
                         2, false, 0, 2, true, 0) == 11);
                REQUIRE(distance_index.minimum_distance(
                         1, false, 0, 1, true, 0) == 15);
                REQUIRE(distance_index.minimum_distance(
                         8, true, 0, 9, false, 0) == 16);
                REQUIRE(distance_index.minimum_distance(
                         12, false, 0, 1, true, 0) == std::numeric_limits<size_t>::max());
                REQUIRE(distance_index.minimum_distance(
                         1, true, 0, 7, false, 0) == std::numeric_limits<size_t>::max());
                REQUIRE(distance_index.minimum_distance(
                         10, true, 0, 4, false, 0) == std::numeric_limits<size_t>::max());
                REQUIRE(distance_index.minimum_distance(
                         11, true, 0, 4, false, 0) == std::numeric_limits<size_t>::max());
            }
            SECTION("Snarl based subgraph gets correct nodes") {
                std::unordered_set<nid_t> subgraph;
                subgraph_containing_path_snarls(distance_index, &graph, path_from_path_handle(graph, path_handle), subgraph); 
                REQUIRE(subgraph.count(n3->id()));
                REQUIRE(subgraph.count(n4->id()));
                REQUIRE(subgraph.count(n5->id()));
                REQUIRE(subgraph.count(n6->id()));
                REQUIRE(subgraph.size() == 4);
            }
        }
        TEST_CASE( "Snarl distance index can deal with loops in a snarl", "[snarl_distance]" ) {
            //THis actually makes a chain 4fd->2fd, 2fd->4fd that is disconnected
            VG graph;
        
            Node* n1 = graph.create_node("GCA");
            Node* n2 = graph.create_node("T");
            Node* n3 = graph.create_node("G");
            Node* n4 = graph.create_node("CTGA");
            Node* n5 = graph.create_node("GCA");
            Node* n6 = graph.create_node("T");
            Node* n7 = graph.create_node("G");
        
            Edge* e1 = graph.create_edge(n1, n2);
            Edge* e2 = graph.create_edge(n1, n7);
            Edge* e3 = graph.create_edge(n2, n3);
            Edge* e4 = graph.create_edge(n2, n4);
            Edge* e5 = graph.create_edge(n3, n4);
            Edge* e6 = graph.create_edge(n4, n5);
            Edge* e7 = graph.create_edge(n4, n6);
            Edge* e8 = graph.create_edge(n5, n7);
            Edge* e9 = graph.create_edge(n6, n7);
            Edge* e10 = graph.create_edge(n3, n3, true, false);
        
            IntegratedSnarlFinder snarl_finder(graph); 
            SnarlDistanceIndex distance_index;
            fill_in_distance_index(&distance_index, &graph, &snarl_finder);
        
        
        
            SECTION ("Min distance") {
        
                REQUIRE(distance_index.minimum_distance(1, false, 0,4, false, 0) == 4);
                REQUIRE(distance_index.minimum_distance(5, false, 0,6, false, 0) == std::numeric_limits<size_t>::max());
                REQUIRE(distance_index.minimum_distance(5, false, 0,6, true, 0) == std::numeric_limits<size_t>::max());
                REQUIRE(distance_index.minimum_distance(5, true, 2,6, false, 0) == 11);
                REQUIRE(distance_index.minimum_distance(2, false, 0,7, false, 0) == 6);
        
        
            }
        }


        TEST_CASE( "Snarl distance index can deal with edges that exit common ancestor","[snarl_distance]" ) {

            SECTION("chain") {
                //This is a looping chain with snarls 1fd->12fd and 12fd->1fd
                VG graph;
        
                Node* n1 = graph.create_node("GCA");
                Node* n2 = graph.create_node("T");
                Node* n3 = graph.create_node("G");
                Node* n4 = graph.create_node("CTGA");
                Node* n5 = graph.create_node("GGGGGGGGGGGG");//12 Gs
                Node* n6 = graph.create_node("T");
                Node* n7 = graph.create_node("G");
                Node* n8 = graph.create_node("G");
                Node* n9 = graph.create_node("AA");
                Node* n10 = graph.create_node("G");
                Node* n11 = graph.create_node("G");
                Node* n12 = graph.create_node("G");
                Node* n13 = graph.create_node("GA");
                Node* n14 = graph.create_node("G");
                Node* n15 = graph.create_node("G");
                Node* n16 = graph.create_node("G");
        
                Edge* e1 = graph.create_edge(n1, n2);
                Edge* e2 = graph.create_edge(n1, n13);
                Edge* e3 = graph.create_edge(n2, n3);
                Edge* e4 = graph.create_edge(n2, n16);
                Edge* e27 = graph.create_edge(n16, n9);
                Edge* e5 = graph.create_edge(n3, n4);
                Edge* e6 = graph.create_edge(n3, n5);
                Edge* e7 = graph.create_edge(n4, n6);
                Edge* e8 = graph.create_edge(n5, n6);
                Edge* e9 = graph.create_edge(n6, n7);
                Edge* e10 = graph.create_edge(n6, n8);
                Edge* e11 = graph.create_edge(n7, n8);
                Edge* e12 = graph.create_edge(n8, n9);
                Edge* e13 = graph.create_edge(n9, n10);
                Edge* e14 = graph.create_edge(n9, n11);
                Edge* e15 = graph.create_edge(n10, n11);
                Edge* e16 = graph.create_edge(n11, n12);
                Edge* e17 = graph.create_edge(n11, n2);
                Edge* e18 = graph.create_edge(n12, n1);
                Edge* e19 = graph.create_edge(n13, n14);
                Edge* e20 = graph.create_edge(n13, n15);
                Edge* e21 = graph.create_edge(n14, n15);
                Edge* e22 = graph.create_edge(n15, n12);
                Edge* e23 = graph.create_edge(n2, n2, true, false);
                Edge* e24 = graph.create_edge(n11, n11, false, true);
                Edge* e25 = graph.create_edge(n1, n1, true, false);
                Edge* e26 = graph.create_edge(n12, n12, false, true);

                IntegratedSnarlFinder snarl_finder(graph); 
                SnarlDistanceIndex distance_index;
                fill_in_distance_index(&distance_index, &graph, &snarl_finder);

                REQUIRE(distance_index.minimum_distance(2, true, 0,10, true, 0) == 2);
                REQUIRE(distance_index.minimum_distance(2, false, 0,10, false, 0) == 4);
                REQUIRE(distance_index.minimum_distance(4, true, 3,5, false, 0) == 5);
                REQUIRE(distance_index.minimum_distance(4, false, 0,5, false, 0) == 11);
                REQUIRE(distance_index.minimum_distance(4, true, 3,5, true, 0) == 8);
                REQUIRE(distance_index.minimum_distance(14, false, 0,10, false, 0) == 10);
                REQUIRE(distance_index.minimum_distance(14, false, 0,10, true, 0) == 5);
                REQUIRE(distance_index.minimum_distance(14, false, 0,3, false, 0) == 7);
                REQUIRE(distance_index.minimum_distance(16, false, 0,3, false, 0) == 5);

            }
            SECTION ("snarl") {
                VG graph;
                
                Node* n1 = graph.create_node("GCA");
                Node* n2 = graph.create_node("T");
                Node* n3 = graph.create_node("G");
                Node* n4 = graph.create_node("CTGA");
                Node* n5 = graph.create_node("GGGGGGGGGGGG");//12 Gs
                Node* n6 = graph.create_node("T");
                Node* n7 = graph.create_node("G");
                Node* n8 = graph.create_node("CTGA");
                Node* n9 = graph.create_node("AA");
                Node* n10 = graph.create_node("G");
                Node* n11 = graph.create_node("G");
                Node* n12 = graph.create_node("G");
                
                Edge* e1 = graph.create_edge(n1, n2);
                Edge* e2 = graph.create_edge(n1, n10);
                Edge* e3 = graph.create_edge(n2, n3);
                Edge* e4 = graph.create_edge(n2, n11);
                Edge* e5 = graph.create_edge(n11, n9);
                Edge* e6 = graph.create_edge(n3, n4);
                Edge* e7 = graph.create_edge(n3, n5);
                Edge* e8 = graph.create_edge(n4, n6);
                Edge* e9 = graph.create_edge(n5, n6);
                Edge* e10 = graph.create_edge(n6, n7);
                Edge* e11 = graph.create_edge(n6, n12);
                Edge* e12 = graph.create_edge(n12, n8);
                Edge* e13 = graph.create_edge(n7, n8);
                Edge* e14 = graph.create_edge(n8, n9);
                Edge* e15 = graph.create_edge(n9, n10);
                Edge* e16 = graph.create_edge(n2, n2, true, false);
                Edge* e17 = graph.create_edge(n9, n9, false, true);
                Edge* e18 = graph.create_edge(n2, n9, true, true);
                
                IntegratedSnarlFinder snarl_finder(graph); 
                SnarlDistanceIndex distance_index;
                fill_in_distance_index(&distance_index, &graph, &snarl_finder);

                
                REQUIRE(distance_index.minimum_distance(2, true, 0,9, true, 1) == 2);
                REQUIRE(distance_index.minimum_distance(2, false, 0,9, true, 1) == 5);
                REQUIRE(distance_index.minimum_distance(3, true, 0,9, false, 0) == 4);
                REQUIRE(distance_index.minimum_distance(3, true, 0,9, true, 1) == 3);
                REQUIRE(distance_index.minimum_distance(3, false, 0,9, false, 0) == 11);
                REQUIRE(distance_index.minimum_distance(4, false, 0,5, false, 0) == 14);
                REQUIRE(distance_index.minimum_distance(4, true, 0,5, false, 0) == 8);
                REQUIRE(distance_index.minimum_distance(7, false, 0,12, false, 0) == 14);
                REQUIRE(distance_index.minimum_distance(7, false, 0,12, true, 0) == 13);
                REQUIRE(distance_index.minimum_distance(7, true, 0,12, false, 0) == 15);
                REQUIRE(distance_index.minimum_distance(8, false, 0,11, false, 0) == 7);


            }
        }

        TEST_CASE("Snarl distance index can handle top-level loops that make a looping chain", "[snarl_distance]") {
            //This make a chain with snarls 2->5, 5->7, and 7->2 (or going backwards)
            VG graph;
        
            Node* n1 = graph.create_node("G");
            Node* n2 = graph.create_node("T");
            Node* n3 = graph.create_node("G");
            Node* n4 = graph.create_node("CTGAAAAAAAAAAAA"); //15
            Node* n5 = graph.create_node("GCAA");
            Node* n6 = graph.create_node("T");
            Node* n7 = graph.create_node("G");
            Node* n8 = graph.create_node("A");
            Node* n9 = graph.create_node("T");
            Node* n10 = graph.create_node("G");
        
            Edge* e1 = graph.create_edge(n9, n1);
            Edge* e2 = graph.create_edge(n9, n10);
            Edge* e3 = graph.create_edge(n1, n2);
            Edge* e4 = graph.create_edge(n1, n8);
            Edge* e5 = graph.create_edge(n2, n3);
            Edge* e6 = graph.create_edge(n2, n4);
            Edge* e7 = graph.create_edge(n3, n5);
            Edge* e8 = graph.create_edge(n4, n5);
            Edge* e9 = graph.create_edge(n5, n6);
            Edge* e10 = graph.create_edge(n5, n7);
            Edge* e11 = graph.create_edge(n6, n7);
            Edge* e12 = graph.create_edge(n7, n8);
            Edge* e13 = graph.create_edge(n8, n10);
            Edge* e14 = graph.create_edge(n10, n10, false, true);
            Edge* e15 = graph.create_edge(n9, n9, true, false);
            Edge* e16 = graph.create_edge(n10, n9);
            Edge* e17 = graph.create_edge(n2, n2, true, false);
        
            IntegratedSnarlFinder snarl_finder(graph); 
            SnarlDistanceIndex distance_index;
            fill_in_distance_index(&distance_index, &graph, &snarl_finder);
        
            SECTION ("Min distance") {
        
                REQUIRE(distance_index.minimum_distance(4, false, 0,
                                       6, false, 0) == 19);
                REQUIRE(distance_index.minimum_distance(4, false, 0,
                                       6, true, 0) == 25);
                REQUIRE(distance_index.minimum_distance(3, true, 0,
                                       7, false, 0) == 8);
                REQUIRE(distance_index.minimum_distance(2, true, 0,
                                       7, false, 0) == 7);
                REQUIRE(distance_index.minimum_distance(2, false, 0,
                                       7, false, 0) == 6);
                REQUIRE(distance_index.minimum_distance(2, false, 0,
                                       7, true, 0) == 11);
      
            }
        }

        TEST_CASE( "Distances where shortest path exits common ancestor","[snarl_distance]" ) {
            VG graph;
        
            Node* n1 = graph.create_node("GCA");
            Node* n2 = graph.create_node("T");
            Node* n3 = graph.create_node("G");
            Node* n4 = graph.create_node("CTGA");
            Node* n5 = graph.create_node("GGGGGGGGGGGG");//12 Gs
            Node* n6 = graph.create_node("T");
            Node* n7 = graph.create_node("G");
            Node* n8 = graph.create_node("CTGA");
            Node* n9 = graph.create_node("A");
            Node* n10 = graph.create_node("G");
        
            Edge* e1 = graph.create_edge(n1, n2);
            Edge* e2 = graph.create_edge(n1, n10);
            Edge* e3 = graph.create_edge(n2, n3);
            Edge* e4 = graph.create_edge(n2, n9);
            Edge* e5 = graph.create_edge(n3, n4);
            Edge* e6 = graph.create_edge(n3, n5);
            Edge* e7 = graph.create_edge(n4, n6);
            Edge* e8 = graph.create_edge(n5, n6);
            Edge* e9 = graph.create_edge(n6, n7);
            Edge* e10 = graph.create_edge(n6, n8);
            Edge* e11 = graph.create_edge(n7, n8);
            Edge* e12 = graph.create_edge(n8, n9);
            Edge* e13 = graph.create_edge(n9, n10);
            Edge* e14 = graph.create_edge(n2, n2, true, false);
            Edge* e15 = graph.create_edge(n5, n5);
        

            IntegratedSnarlFinder snarl_finder(graph); 
            SnarlDistanceIndex distance_index;
            fill_in_distance_index(&distance_index, &graph, &snarl_finder);

            SECTION( "Min distance" ) {
                REQUIRE(distance_index.minimum_distance(5, false, 1,5, false, 0) == 11);
                REQUIRE(distance_index.minimum_distance(5, false, 0,5, false, 0) == 0);
            }
        
        }//End test case

        TEST_CASE("Distance index can deal with top level loop", "[snarl_distance]") {
            VG graph;
        
            Node* n1 = graph.create_node("GCA");
            Node* n2 = graph.create_node("T");
            Node* n3 = graph.create_node("G");
            Node* n4 = graph.create_node("CTGA");
            Node* n5 = graph.create_node("GCA");
            Node* n6 = graph.create_node("T");
            Node* n7 = graph.create_node("G");
        
            Edge* e1 = graph.create_edge(n1, n2);
            Edge* e2 = graph.create_edge(n1, n3);
            Edge* e3 = graph.create_edge(n2, n7);
            Edge* e4 = graph.create_edge(n3, n4);
            Edge* e5 = graph.create_edge(n3, n5);
            Edge* e6 = graph.create_edge(n4, n6);
            Edge* e7 = graph.create_edge(n5, n6);
            Edge* e8 = graph.create_edge(n6, n7);
            Edge* e9 = graph.create_edge(n1, n1, true, false);
        

            IntegratedSnarlFinder snarl_finder(graph); 
            SnarlDistanceIndex distance_index;
            fill_in_distance_index(&distance_index, &graph, &snarl_finder);

       
            // We end up with a big unary snarl of 7 rev -> 7 rev
            // Inside that we have a chain of two normal snarls 2 rev -> 3 fwd, and 3 fwd -> 6 fwd
            // And inside 2 rev -> 3 fwd, we get 1 rev -> 1 rev as another unary snarl.
        
            // We name the snarls for the distance index by their start nodes.
        
            SECTION("Minimum distance") {
                REQUIRE(distance_index.minimum_distance(1, false, 0,7, false, 0) == 4);
                REQUIRE(distance_index.minimum_distance(2, true, 0,3, false, 0) == 7);
                REQUIRE(distance_index.minimum_distance(4, true, 0,2, false, 0) == 11);
            }
        }//end test case
        TEST_CASE("Distance index can deal with an interior chain", "[snarl_distance]") {
            VG graph;
        
            Node* n1 = graph.create_node("GCA");
            Node* n2 = graph.create_node("T");
            Node* n3 = graph.create_node("G");
            Node* n4 = graph.create_node("CTGA");
            Node* n5 = graph.create_node("GCA");
            Node* n6 = graph.create_node("T");
            Node* n7 = graph.create_node("G");
            Node* n8 = graph.create_node("CTGA");
            Node* n9 = graph.create_node("T");
            Node* n10 = graph.create_node("G");
        
            Edge* e1 = graph.create_edge(n1, n2);
            Edge* e2 = graph.create_edge(n1, n10);
            Edge* e3 = graph.create_edge(n2, n3);
            Edge* e4 = graph.create_edge(n2, n4);
            Edge* e5 = graph.create_edge(n3, n4);
            Edge* e6 = graph.create_edge(n4, n5);
            Edge* e7 = graph.create_edge(n4, n6);
            Edge* e8 = graph.create_edge(n4, n7);
            Edge* e9 = graph.create_edge(n5, n7);
            Edge* e10 = graph.create_edge(n6, n7);
            Edge* e11 = graph.create_edge(n7, n8);
            Edge* e12 = graph.create_edge(n7, n8, false, true);
            Edge* e13 = graph.create_edge(n8, n9);
            Edge* e14 = graph.create_edge(n8, n9, true, false);
            Edge* e15 = graph.create_edge(n9, n10);
        
            IntegratedSnarlFinder snarl_finder(graph); 
            SnarlDistanceIndex distance_index;
            fill_in_distance_index(&distance_index, &graph, &snarl_finder);

            SECTION("Get all children") {
                net_handle_t root_handle = distance_index.get_root();
                net_handle_t top_chain_handle;
                bool found_chain = false;
                distance_index.for_each_child(root_handle, [&](const net_handle_t& child) {
                    REQUIRE(!found_chain);
                    found_chain = true;
                    top_chain_handle = child;
                });
                size_t child_count = 0;
                distance_index.for_each_child(top_chain_handle, [&](const net_handle_t& child) {
                    REQUIRE((distance_index.is_node(child) || distance_index.is_snarl(child)));
                    child_count ++;
                });
                REQUIRE(child_count == 8);
            }
        
            SECTION("Check distances") {
                REQUIRE(distance_index.minimum_distance(1, false, 0,7, false, 0) == 8);
                REQUIRE(distance_index.minimum_distance(1, false, 0,8, false, 0) == 9);
                REQUIRE(distance_index.minimum_distance(1, false, 0,8, true, 0) == 9);
                REQUIRE(distance_index.minimum_distance(1, false, 0,5, false, 0) == 8);
                REQUIRE(distance_index.minimum_distance(8, false, 0,5, true, 0) == 5);
                REQUIRE(distance_index.minimum_distance(3, false, 0,6, false, 0) == 5);
                REQUIRE(distance_index.minimum_distance(3, false, 0,10, false, 0) == 11);
                REQUIRE(distance_index.minimum_distance(7, false, 0,1, true, 0) == 11);
        
            }
        }//end test case

        TEST_CASE("Distance index can save and load", "[snarl_distance][save]") {
            VG graph;
        
            Node* n1 = graph.create_node("GCA");
            Node* n2 = graph.create_node("T");
            Node* n3 = graph.create_node("G");
            Node* n4 = graph.create_node("CTGA");
            Node* n5 = graph.create_node("GCA");
            Node* n6 = graph.create_node("T");
            Node* n7 = graph.create_node("G");
            Node* n8 = graph.create_node("CTGA");
            Node* n9 = graph.create_node("T");
            Node* n10 = graph.create_node("G");
        
            Edge* e1 = graph.create_edge(n1, n2);
            Edge* e2 = graph.create_edge(n1, n10);
            Edge* e3 = graph.create_edge(n2, n3);
            Edge* e4 = graph.create_edge(n2, n4);
            Edge* e5 = graph.create_edge(n3, n4);
            Edge* e6 = graph.create_edge(n4, n5);
            Edge* e7 = graph.create_edge(n4, n6);
            Edge* e8 = graph.create_edge(n4, n7);
            Edge* e9 = graph.create_edge(n5, n7);
            Edge* e10 = graph.create_edge(n6, n7);
            Edge* e11 = graph.create_edge(n7, n8);
            Edge* e12 = graph.create_edge(n7, n8, false, true);
            Edge* e13 = graph.create_edge(n8, n9);
            Edge* e14 = graph.create_edge(n8, n9, true, false);
            Edge* e15 = graph.create_edge(n9, n10);
        
            IntegratedSnarlFinder snarl_finder(graph); 
         
            SECTION("Save distance index as a string") {
                SnarlDistanceIndex distance_index;

                string file = "test_graph.dist"; 
                fill_in_distance_index(&distance_index, &graph, &snarl_finder);
                distance_index.serialize(file);

                REQUIRE(distance_index.minimum_distance(1, false, 0,7, false, 0) == 8);
                REQUIRE(distance_index.minimum_distance(1, false, 0,8, false, 0) == 9);
                REQUIRE(distance_index.minimum_distance(1, false, 0,8, true, 0) == 9);
                REQUIRE(distance_index.minimum_distance(1, false, 0,5, false, 0) == 8);
                REQUIRE(distance_index.minimum_distance(8, false, 0,5, true, 0) == 5);
                REQUIRE(distance_index.minimum_distance(3, false, 0,6, false, 0) == 5);
                REQUIRE(distance_index.minimum_distance(3, false, 0,10, false, 0) == 11);
                REQUIRE(distance_index.minimum_distance(7, false, 0,1, true, 0) == 11);
        
                SECTION("Load index") {
                    SnarlDistanceIndex new_distance_index;
                    new_distance_index.deserialize(file);


                    REQUIRE(new_distance_index.minimum_distance(1, false, 0,7, false, 0) == 8);
                    REQUIRE(new_distance_index.minimum_distance(1, false, 0,8, false, 0) == 9);
                    REQUIRE(new_distance_index.minimum_distance(1, false, 0,8, true, 0) == 9);
                    REQUIRE(new_distance_index.minimum_distance(1, false, 0,5, false, 0) == 8);
                    REQUIRE(new_distance_index.minimum_distance(8, false, 0,5, true, 0) == 5);
                    REQUIRE(new_distance_index.minimum_distance(3, false, 0,6, false, 0) == 5);
                    REQUIRE(new_distance_index.minimum_distance(3, false, 0,10, false, 0) == 11);
                    REQUIRE(new_distance_index.minimum_distance(7, false, 0,1, true, 0) == 11);
        
                }
            }
            SECTION("Save distance index as a file stream") {
                SnarlDistanceIndex distance_index;
                fill_in_distance_index(&distance_index, &graph, &snarl_finder);

                string file = "test_graph.dist"; 
                ofstream out (file);
                distance_index.serialize(out);
                out.close();

                REQUIRE(distance_index.minimum_distance(1, false, 0,7, false, 0) == 8);
                REQUIRE(distance_index.minimum_distance(1, false, 0,8, false, 0) == 9);
                REQUIRE(distance_index.minimum_distance(1, false, 0,8, true, 0) == 9);
                REQUIRE(distance_index.minimum_distance(1, false, 0,5, false, 0) == 8);
                REQUIRE(distance_index.minimum_distance(8, false, 0,5, true, 0) == 5);
                REQUIRE(distance_index.minimum_distance(3, false, 0,6, false, 0) == 5);
                REQUIRE(distance_index.minimum_distance(3, false, 0,10, false, 0) == 11);
                REQUIRE(distance_index.minimum_distance(7, false, 0,1, true, 0) == 11);
        
                SECTION("Load index") {
                    ifstream in ( file);
                    SnarlDistanceIndex new_distance_index;
                    new_distance_index.deserialize(in);
                    in.close();


                    REQUIRE(new_distance_index.minimum_distance(1, false, 0,7, false, 0) == 8);
                    REQUIRE(new_distance_index.minimum_distance(1, false, 0,8, false, 0) == 9);
                    REQUIRE(new_distance_index.minimum_distance(1, false, 0,8, true, 0) == 9);
                    REQUIRE(new_distance_index.minimum_distance(1, false, 0,5, false, 0) == 8);
                    REQUIRE(new_distance_index.minimum_distance(8, false, 0,5, true, 0) == 5);
                    REQUIRE(new_distance_index.minimum_distance(3, false, 0,6, false, 0) == 5);
                    REQUIRE(new_distance_index.minimum_distance(3, false, 0,10, false, 0) == 11);
                    REQUIRE(new_distance_index.minimum_distance(7, false, 0,1, true, 0) == 11);
        
                }
            }
            SECTION("Save distance index with vpkg") {
                SnarlDistanceIndex distance_index;

                string file = "test_graph.dist"; 
                fill_in_distance_index(&distance_index, &graph, &snarl_finder);
                distance_index.serialize(file);

                REQUIRE(distance_index.minimum_distance(1, false, 0,7, false, 0) == 8);
                REQUIRE(distance_index.minimum_distance(1, false, 0,8, false, 0) == 9);
                REQUIRE(distance_index.minimum_distance(1, false, 0,8, true, 0) == 9);
                REQUIRE(distance_index.minimum_distance(1, false, 0,5, false, 0) == 8);
                REQUIRE(distance_index.minimum_distance(8, false, 0,5, true, 0) == 5);
                REQUIRE(distance_index.minimum_distance(3, false, 0,6, false, 0) == 5);
                REQUIRE(distance_index.minimum_distance(3, false, 0,10, false, 0) == 11);
                REQUIRE(distance_index.minimum_distance(7, false, 0,1, true, 0) == 11);
        
                SECTION("Load index") {
                    auto new_distance_index = vg::io::VPKG::load_one<SnarlDistanceIndex>(file);


                    REQUIRE(new_distance_index->minimum_distance(1, false, 0,7, false, 0) == 8);
                    REQUIRE(new_distance_index->minimum_distance(1, false, 0,8, false, 0) == 9);
                    REQUIRE(new_distance_index->minimum_distance(1, false, 0,8, true, 0) == 9);
                    REQUIRE(new_distance_index->minimum_distance(1, false, 0,5, false, 0) == 8);
                    REQUIRE(new_distance_index->minimum_distance(8, false, 0,5, true, 0) == 5);
                    REQUIRE(new_distance_index->minimum_distance(3, false, 0,6, false, 0) == 5);
                    REQUIRE(new_distance_index->minimum_distance(3, false, 0,10, false, 0) == 11);
                    REQUIRE(new_distance_index->minimum_distance(7, false, 0,1, true, 0) == 11);
        
                }
            }
        }//end test case




        /*
        TEST_CASE( "NetGraph can traverse looping snarls",
                  "[snarl_distance]" ) {
        
            VG graph;
                
            Node* n1 = graph.create_node("GCA");
            Node* n2 = graph.create_node("T");
            Node* n3 = graph.create_node("G");
            Node* n4 = graph.create_node("CTGA");
            Node* n5 = graph.create_node("GCA");
            
            Edge* e1 = graph.create_edge(n1, n2);
            Edge* e2 = graph.create_edge(n1, n2, true, false);
            Edge* e3 = graph.create_edge(n2, n3);
            Edge* e4 = graph.create_edge(n3, n4);
            Edge* e5 = graph.create_edge(n3, n5);
            Edge* e6 = graph.create_edge(n4, n5);
            Edge* e7 = graph.create_edge(n5, n3, false, true);
            
            // Define the snarls for the top level
            
            // This test depends on the snarl decomposition being rooted at
            // node 1. So we force that to happen by specifying the snarls
            // manually.
            
            vector<Snarl> to_manage;
            
            // We only need the top snarl and its direct child for this test.
            to_manage.emplace_back();
            to_manage.back().mutable_start()->set_node_id(1);
            to_manage.back().mutable_start()->set_backward(true);
            to_manage.back().mutable_end()->set_node_id(1);
            to_manage.back().mutable_end()->set_backward(true);
            to_manage.back().set_type(SnarlType::UNCLASSIFIED);
            to_manage.back().set_start_self_reachable(true);
            to_manage.back().set_end_self_reachable(true);
            to_manage.back().set_start_end_reachable(true);
            
            
            to_manage.emplace_back();
            to_manage.back().mutable_start()->set_node_id(2);
            to_manage.back().mutable_start()->set_backward(false);
            to_manage.back().mutable_end()->set_node_id(2);
            to_manage.back().mutable_end()->set_backward(true);
            to_manage.back().set_type(SnarlType::UNARY);
            to_manage.back().set_start_self_reachable(true);
            to_manage.back().set_end_self_reachable(true);
            to_manage.back().set_start_end_reachable(true);
            to_manage.back().mutable_parent()->mutable_start()->set_node_id(1);
            to_manage.back().mutable_parent()->mutable_start()->set_backward(true);
            to_manage.back().mutable_parent()->mutable_end()->set_node_id(1);
            to_manage.back().mutable_parent()->mutable_end()->set_backward(true);
            
           
            SnarlManager snarl_manager(to_manage.begin(), to_manage.end());

            const vector<const Snarl*>& snarls = snarl_manager.top_level_snarls();
            
            const Snarl* topSnarl = snarls[0];
            //top level snarl starting and ending at node 1 in reverse - 
            //Not a unary snarl but starts and ends at opposite sides of the same node  
            
            
            SECTION( "Traverse unary snarl in netgraph with internal connectivity" ) {

                // Make a net graph - contains two nodes - node1 and the unary 
                // snarl at node2. node1 has two edges to the beginning of node2
                // Top snarl starts at node1 pointing left and ends at node1 
                // pointing left
                // 

                NetGraph ng(topSnarl->start(), topSnarl->end(), snarl_manager.chains_of(topSnarl), &graph, true);
  
                handle_t startHandle = ng.get_handle(topSnarl->start().node_id()
                          , topSnarl->start().backward());
                handle_t startHandleR = ng.get_handle(
                    topSnarl->start().node_id(), !topSnarl->start().backward());


                const vector<const Snarl*>& children= snarl_manager.children_of(
                                                                   topSnarl);
                //One child snarl starting at node 2 forward
                const Snarl* childSnarl = children.at(0);
                pair<id_t, bool> childNode (childSnarl->start().node_id(),
                                            childSnarl->start().backward());

 
                pair<id_t, bool> nextFd;
                auto getNextFd = [&](const handle_t& h) -> bool {
                    nextFd.first =  ng.get_id(h); 
                    nextFd.second = ng.get_is_reverse(h);
                    return true;
                };          

                ng.follow_edges(startHandle, false, getNextFd);
              
                //Following edges going forward from start will find child node
                REQUIRE(nextFd == childNode);

                pair<id_t, bool> nextRev;
                auto getNextRev = [&](const handle_t& h) -> bool {
                    nextRev.first =  ng.get_id(h);
                    nextRev.second = ng.get_is_reverse(h);
                    return true;
                };          

                //Following edges going backward from start will find child node
                ng.follow_edges(startHandleR, false, getNextRev);
                REQUIRE(nextRev == childNode);

 
                unordered_set<id_t> allHandles;
                auto addHandle = [&](const handle_t& h) -> bool {
                    allHandles.insert(ng.get_id(h));
                    return true;
                };          
                ng.for_each_handle(addHandle);                   


                //for_each_handle finds both nodes in net graph
                REQUIRE(allHandles.size() == 2);
                REQUIRE(allHandles.count(childSnarl->start().node_id()) == 1);


                //Check following edges from child snarl
                handle_t childFd = ng.get_handle(childNode.first, childNode.second);
                handle_t childRev = ng.get_handle(childNode.first, !childNode.second);

                //Following edges going fd from child node will find start
                unordered_set<pair<id_t, bool>> seenFd;

                auto childNextFd = [&](const handle_t& h) -> bool {
                    seenFd.insert(make_pair( ng.get_id(h), 
                                             ng.get_is_reverse(h)));
                    return true;
                };          
                ng.follow_edges(childFd, false, childNextFd);
                REQUIRE(seenFd.size() == 2);
                REQUIRE(seenFd.count(make_pair(topSnarl->start().node_id(),
                                           topSnarl->start().backward())) == 1);
                REQUIRE(seenFd.count(make_pair(topSnarl->start().node_id(),
                                          !topSnarl->start().backward())) == 1);
                
                //Following edges going back from child node will find nothing
                unordered_set<pair<id_t, bool>> seenRev;

                auto childNextRev = [&](const handle_t& h) -> bool {
                    seenRev.insert(make_pair( ng.get_id(h), 
                                             ng.get_is_reverse(h)));
                    return true;
                };          
                ng.follow_edges(childRev, false, childNextRev);
                REQUIRE(seenRev.size() == 0);
                
    
                //Following edges fd from child going left (predecessors) finds nothing 
                unordered_set<pair<id_t, bool>> seenFdPred;
                ng.follow_edges(childFd, true, [&](const handle_t& other) {
                    seenFdPred.insert(make_pair(ng.get_id(other), 
                                             ng.get_is_reverse(other)));
                });
                REQUIRE(seenFdPred.size() == 0);

                //Following edges rev from child going left (predecessors) finds nothing 
                unordered_set<pair<id_t, bool>> seenRevPred;
                ng.follow_edges(childRev, true, [&](const handle_t& other) {
                    seenRevPred.insert(make_pair(ng.get_id(other), 
                                             ng.get_is_reverse(other)));
                });
                REQUIRE(seenRevPred.size() == 2);
                REQUIRE(seenRevPred.count(make_pair(topSnarl->start().node_id(),
                                           topSnarl->start().backward())) == 1);
                REQUIRE(seenRevPred.count(make_pair(topSnarl->start().node_id(),
                                          !topSnarl->start().backward())) == 1);

            }
            SECTION( "Traverse unary snarl in netgraph without internal connectivity" ) {

                // Make a net graph - contains two nodes - node1 and the unary 
                // snarl at node2. node1 has two edges to the beginning of node2
                // Top snarl starts at node1 pointing left and ends at node1 
                // pointing left
                // 

                NetGraph ng(topSnarl->start(), topSnarl->end(), snarl_manager.chains_of(topSnarl), &graph);
  
                handle_t startHandle = ng.get_handle(topSnarl->start().node_id()
                          , topSnarl->start().backward());
                handle_t startHandleR = ng.get_handle(
                    topSnarl->start().node_id(), !topSnarl->start().backward());


                const vector<const Snarl*>& children= snarl_manager.children_of(
                                                                   topSnarl);
                //One child snarl starting at node 2 forward
                const Snarl* childSnarl = children.at(0);
                pair<id_t, bool> childNode (childSnarl->start().node_id(),
                                            childSnarl->start().backward());

 
                pair<id_t, bool> nextFd;
                auto getNextFd = [&](const handle_t& h) -> bool {
                    nextFd.first =  ng.get_id(h); 
                    nextFd.second = ng.get_is_reverse(h);
                    return true;
                };          

                ng.follow_edges(startHandle, false, getNextFd);
              
                //Following edges going forward from start will find child node
                REQUIRE(nextFd == childNode);

                pair<id_t, bool> nextRev;
                auto getNextRev = [&](const handle_t& h) -> bool {
                    nextRev.first =  ng.get_id(h);
                    nextRev.second = ng.get_is_reverse(h);
                    return true;
                };          

                //Following edges going backward from start will find child node
                ng.follow_edges(startHandleR, false, getNextRev);
                REQUIRE(nextRev == childNode);

 
                unordered_set<id_t> allHandles;
                auto addHandle = [&](const handle_t& h) -> bool {
                    allHandles.insert(ng.get_id(h));
                    return true;
                };          
                ng.for_each_handle(addHandle);                   


                //for_each_handle finds both nodes in net graph
                REQUIRE(allHandles.size() == 2);
                REQUIRE(allHandles.count(childSnarl->start().node_id()) == 1);


                //Check following edges from child snarl
                handle_t childFd = ng.get_handle(childNode.first, childNode.second);
                handle_t childRev = ng.get_handle(childNode.first, !childNode.second);


                //Following edges going fd from child node will find start
                unordered_set<pair<id_t, bool>> seenFd;

                auto childNextFd = [&](const handle_t& h) -> bool {
                    seenFd.insert(make_pair( ng.get_id(h), 
                                             ng.get_is_reverse(h)));
                    return true;
                };          
                ng.follow_edges(childFd, false, childNextFd);
                REQUIRE(seenFd.size() == 0);
                
                //Following edges going back from child node will find start
                unordered_set<pair<id_t, bool>> seenRev;

                auto childNextRev = [&](const handle_t& h) -> bool {
                    seenRev.insert(make_pair( ng.get_id(h), 
                                             ng.get_is_reverse(h)));
                    return true;
                };          
                ng.follow_edges(childRev, false, childNextRev);
                REQUIRE(seenRev.size() == 2);
                REQUIRE(seenRev.count(make_pair(topSnarl->start().node_id(),
                                           topSnarl->start().backward())) == 1);
                REQUIRE(seenRev.count(make_pair(topSnarl->start().node_id(),
                                          !topSnarl->start().backward())) == 1);
    
                //Following edges fd from child going left (predecessors) finds start 
                unordered_set<pair<id_t, bool>> seenFdPred;
                ng.follow_edges(childFd, true, [&](const handle_t& other) {
                    seenFdPred.insert(make_pair(ng.get_id(other), 
                                             ng.get_is_reverse(other)));
                });
                REQUIRE(seenFdPred.size() == 2);
                REQUIRE(seenFdPred.count(make_pair(topSnarl->start().node_id(),
                                           topSnarl->start().backward())) == 1);
                REQUIRE(seenFdPred.count(make_pair(topSnarl->start().node_id(),
                                          !topSnarl->start().backward())) == 1);



                //Following edges rev from child going left (predecessors) finds nothing 
                unordered_set<pair<id_t, bool>> seenRevPred;
                ng.follow_edges(childRev, true, [&](const handle_t& other) {
                    seenRevPred.insert(make_pair(ng.get_id(other), 
                                             ng.get_is_reverse(other)));
                });
                REQUIRE(seenRevPred.size() == 0);
            }

            
            
             
        }
        */
    
        TEST_CASE( "Chain with two snarls", "[snarl_distance]" ) {

            //Intuitively, snarls from 1 to 10 and 10 to 13
            //Actually, looping chain from 8fd to 8fd, containing snarl 8-9, etc
        
        
            VG graph;
            
            Node* n1 = graph.create_node("GCA");
            Node* n2 = graph.create_node("T");
            Node* n3 = graph.create_node("G");
            Node* n4 = graph.create_node("CTGA");
            Node* n5 = graph.create_node("GCA");
            Node* n6 = graph.create_node("T");
            Node* n7 = graph.create_node("G");
            Node* n8 = graph.create_node("CTGA");
            Node* n9 = graph.create_node("GCA");
            Node* n10 = graph.create_node("T");
            Node* n11 = graph.create_node("G");
            Node* n12 = graph.create_node("CTGA");
            Node* n13 = graph.create_node("GCA");
            
            Edge* e1 = graph.create_edge(n1, n2);
            Edge* e2 = graph.create_edge(n1, n9);
            Edge* e3 = graph.create_edge(n2, n3);
            Edge* e4 = graph.create_edge(n2, n4);
            Edge* e5 = graph.create_edge(n3, n4);
            Edge* e6 = graph.create_edge(n4, n5);
            Edge* e7 = graph.create_edge(n4, n5, false, true);
            Edge* e8 = graph.create_edge(n5, n6);
            Edge* e9 = graph.create_edge(n5, n6, true, false);
            Edge* e10 = graph.create_edge(n6, n7);
            Edge* e11 = graph.create_edge(n6, n8);
            Edge* e12 = graph.create_edge(n7, n8);
            Edge* e13 = graph.create_edge(n8, n10);
            Edge* e14 = graph.create_edge(n9, n10);
            Edge* e15 = graph.create_edge(n10, n11);
            Edge* e16 = graph.create_edge(n10, n12);
            Edge* e17 = graph.create_edge(n11, n13);
            Edge* e18 = graph.create_edge(n12, n13);

            IntegratedSnarlFinder snarl_finder(graph); 
            SnarlDistanceIndex distance_index;
            fill_in_distance_index(&distance_index, &graph, &snarl_finder);
            SECTION("Traverse the snarl decomposition") {
                net_handle_t root_handle = distance_index.get_root();
                size_t root_child_count = 0;
                net_handle_t top_chain_handle;
                distance_index.for_each_child(root_handle, [&](const net_handle_t& child) {
                    REQUIRE(distance_index.is_chain(child));
                    top_chain_handle = child;
                    root_child_count++;
                    REQUIRE(distance_index.get_depth(child) == 1);
                });
                REQUIRE(root_child_count == 1);

                net_handle_t node_8 = distance_index.get_node_net_handle(8);
                REQUIRE(distance_index.distance_in_parent(top_chain_handle, distance_index.flip(node_8), distance_index.flip(node_8)) == 5);
                REQUIRE(distance_index.distance_in_parent(top_chain_handle, node_8, distance_index.flip(node_8)) == std::numeric_limits<size_t>::max());
                REQUIRE(distance_index.distance_in_parent(top_chain_handle, distance_index.flip(node_8),node_8) ==  std::numeric_limits<size_t>::max());
                REQUIRE(distance_index.distance_in_parent(top_chain_handle, node_8,node_8) ==  std::numeric_limits<size_t>::max());

            }
        }
        TEST_CASE( "Looping, multicomponent chain", "[snarl_distance]" ) {

            //Intuitively, snarl from 1 to 10 with chain 2-5-7-9
            //Actually looping chain starting and ending 5fd
        
            VG graph;

            Node* n1 = graph.create_node("GCA");
            Node* n2 = graph.create_node("T");
            Node* n3 = graph.create_node("G");
            Node* n4 = graph.create_node("CTGA");
            Node* n5 = graph.create_node("G");
            Node* n6 = graph.create_node("T");
            Node* n7 = graph.create_node("G");
            Node* n8 = graph.create_node("G");
            Node* n9 = graph.create_node("AA");
            Node* n10 = graph.create_node("G");
            Node* n11 = graph.create_node("GGGGGGGGGG");//10

            Edge* e1 = graph.create_edge(n1, n2);
            Edge* e2 = graph.create_edge(n1, n10);
            Edge* e3 = graph.create_edge(n2, n3);
            Edge* e4 = graph.create_edge(n2, n4);
            Edge* e5 = graph.create_edge(n3, n5);
            Edge* e6 = graph.create_edge(n4, n5);
            Edge* e7 = graph.create_edge(n5, n6);
            Edge* e8 = graph.create_edge(n5, n11);
            Edge* e9 = graph.create_edge(n11, n7);
            Edge* e10 = graph.create_edge(n6, n7);
            Edge* e11 = graph.create_edge(n8, n8, false, true);
            Edge* e12 = graph.create_edge(n7, n8);
            Edge* e13 = graph.create_edge(n7, n9);
            Edge* e14 = graph.create_edge(n8, n9);
            Edge* e15 = graph.create_edge(n9, n10);
       
            
            IntegratedSnarlFinder snarl_finder(graph); 
            SnarlDistanceIndex distance_index;
            fill_in_distance_index(&distance_index, &graph, &snarl_finder);
            SECTION("Distances within snarls and chains") {
                net_handle_t root_handle = distance_index.get_root();
                size_t root_child_count = 0;
                net_handle_t top_chain_handle;
                distance_index.for_each_child(root_handle, [&](const net_handle_t& child) {
                    REQUIRE(distance_index.is_chain(child));
                    top_chain_handle = child;
                    root_child_count++;
                    REQUIRE(distance_index.get_depth(child) == 1);
                });
                REQUIRE(root_child_count == 1);


                net_handle_t chain_8 = distance_index.get_parent(distance_index.get_node_net_handle(8));;
                net_handle_t snarl_79 = distance_index.get_parent(chain_8); 
                net_handle_t snarl_79_start = distance_index.get_bound(snarl_79, false, true);
                net_handle_t snarl_79_end = distance_index.get_bound(snarl_79, true, true);
                REQUIRE(distance_index.distance_in_parent(snarl_79, distance_index.flip(chain_8), distance_index.flip(chain_8)) == std::numeric_limits<size_t>::max());
                REQUIRE(distance_index.distance_in_parent(snarl_79, chain_8, chain_8) == 0);
                REQUIRE(distance_index.distance_in_parent(snarl_79, snarl_79_start, snarl_79_start) == 2);



                net_handle_t node_7 = distance_index.get_node_net_handle(7);
                REQUIRE(distance_index.distance_in_parent(top_chain_handle, distance_index.flip(node_7), distance_index.flip(node_7)) == std::numeric_limits<size_t>::max());
                REQUIRE(distance_index.distance_in_parent(top_chain_handle, node_7, distance_index.flip(node_7)) == std::numeric_limits<size_t>::max());
                REQUIRE(distance_index.distance_in_parent(top_chain_handle, distance_index.flip(node_7),node_7) ==  std::numeric_limits<size_t>::max());
                REQUIRE(distance_index.distance_in_parent(top_chain_handle, node_7,node_7) ==  2);

                net_handle_t node_5 = distance_index.get_node_net_handle(5);
                REQUIRE(distance_index.distance_in_parent(top_chain_handle, distance_index.flip(node_5), distance_index.flip(node_5)) == std::numeric_limits<size_t>::max());
                REQUIRE(distance_index.distance_in_parent(top_chain_handle, node_5, distance_index.flip(node_5)) == std::numeric_limits<size_t>::max());
                REQUIRE(distance_index.distance_in_parent(top_chain_handle, distance_index.flip(node_5),node_5) ==  std::numeric_limits<size_t>::max());
                REQUIRE(distance_index.distance_in_parent(top_chain_handle, node_5,node_5) ==  6);

                net_handle_t node_2 = distance_index.get_node_net_handle(2);
                REQUIRE(distance_index.distance_in_parent(top_chain_handle, distance_index.flip(node_2), distance_index.flip(node_2)) == std::numeric_limits<size_t>::max());
                REQUIRE(distance_index.distance_in_parent(top_chain_handle, node_2, distance_index.flip(node_2)) == std::numeric_limits<size_t>::max());
                REQUIRE(distance_index.distance_in_parent(top_chain_handle, distance_index.flip(node_2),node_2) ==  std::numeric_limits<size_t>::max());
                REQUIRE(distance_index.distance_in_parent(top_chain_handle, node_2,node_2) ==  10);

                REQUIRE(distance_index.distance_in_parent(top_chain_handle, node_5, distance_index.flip(node_7)) ==  1);

                REQUIRE(distance_index.distance_in_parent(top_chain_handle, distance_index.flip(node_2), node_5) ==  std::numeric_limits<size_t>::max());
                REQUIRE(distance_index.distance_in_parent(top_chain_handle, node_2, distance_index.flip(node_5)) ==  1);
                REQUIRE(distance_index.distance_in_parent(top_chain_handle, distance_index.flip(node_5), node_2) ==  1);

            }
            SECTION("Minimum distances") {
                REQUIRE(distance_index.minimum_distance(5, false, 0, 6, true, 0) == 6);
                REQUIRE(distance_index.minimum_distance(5, false, 0, 5, true, 0) == 7);
            }
        }

        TEST_CASE( "trivial snarls at the ends of a chain","[snarl_distance]" ) {
            VG graph;
         
            Node* n1 = graph.create_node("GCA");
            Node* n2 = graph.create_node("T");
            Node* n3 = graph.create_node("G");
            Node* n4 = graph.create_node("CTGA");
            Node* n5 = graph.create_node("GCA");
            Node* n6 = graph.create_node("G");
            Node* n7 = graph.create_node("C");
         
            Edge* e1 = graph.create_edge(n1, n2);
            Edge* e2 = graph.create_edge(n2, n3);
            Edge* e3 = graph.create_edge(n3, n4);
            Edge* e4 = graph.create_edge(n3, n5);
            Edge* e5 = graph.create_edge(n4, n5);
            Edge* e6 = graph.create_edge(n5, n6);
            Edge* e7 = graph.create_edge(n6, n7);
         
            IntegratedSnarlFinder snarl_finder(graph);
            SnarlDistanceIndex distance_index;
            fill_in_distance_index(&distance_index, &graph, &snarl_finder);

            SECTION( "Traverse down from the root" ) {
                net_handle_t node_1 = distance_index.get_node_net_handle(n1->id());
                net_handle_t node_2 = distance_index.get_node_net_handle(n2->id());
                net_handle_t node_3 = distance_index.get_node_net_handle(n3->id());
                net_handle_t node_4 = distance_index.get_node_net_handle(n4->id());
                net_handle_t node_5 = distance_index.get_node_net_handle(n5->id());
                net_handle_t node_6 = distance_index.get_node_net_handle(n6->id());
                net_handle_t node_7 = distance_index.get_node_net_handle(n7->id());
                net_handle_t root = distance_index.get_root();

                size_t child_count = 0;
                net_handle_t top_chain;
                distance_index.for_each_child(root, [&](const net_handle_t& child) {
                    child_count++;
                    top_chain=child;
                    REQUIRE(distance_index.is_chain(child));
                });
                REQUIRE(child_count == 1);

                child_count=0;
                distance_index.for_each_child(top_chain, [&](const net_handle_t& child) {
                    child_count++;
                });
                REQUIRE(child_count==7);


            }        
            SECTION( "Traverse the top-level chain" ) {
                net_handle_t node_1 = distance_index.get_node_net_handle(n1->id());
                net_handle_t node_2 = distance_index.get_node_net_handle(n2->id());
                net_handle_t node_3 = distance_index.get_node_net_handle(n3->id());
                net_handle_t node_4 = distance_index.get_node_net_handle(n4->id());
                net_handle_t node_5 = distance_index.get_node_net_handle(n5->id());
                net_handle_t node_6 = distance_index.get_node_net_handle(n6->id());
                net_handle_t node_7 = distance_index.get_node_net_handle(n7->id());

                distance_index.follow_net_edges(node_1, &graph, false, [&](const net_handle_t& other) {
                    REQUIRE(node_2 == other);
                    return true;
                });
                distance_index.follow_net_edges(node_2, &graph, false, [&](const net_handle_t& other) {
                    REQUIRE(node_3 == other);
                    return true;
                });
                net_handle_t snarl;
                distance_index.follow_net_edges(node_3, &graph, false, [&](const net_handle_t& other) {
                    snarl = other;
                    REQUIRE(distance_index.is_snarl(other));
                    distance_index.for_each_child(other, [&](const net_handle_t& child) {
                        REQUIRE(distance_index.is_chain(child));
                    });
                    return true;
                });
                distance_index.follow_net_edges(snarl, &graph, false, [&](const net_handle_t& other) {
                    REQUIRE(other==node_5);
                    return true;
                });
                distance_index.follow_net_edges(node_5, &graph, false, [&](const net_handle_t& other) {
                    REQUIRE(other==node_6);
                    return true;
                });
                distance_index.follow_net_edges(node_6, &graph, false, [&](const net_handle_t& other) {
                    REQUIRE(other==node_7);
                    return true;
                });
                distance_index.follow_net_edges(node_7, &graph, false, [&](const net_handle_t& other) {
                    REQUIRE(false);
                    return true;
                });
            }
            SECTION( "Minimum distances" ) {
                REQUIRE(distance_index.minimum_distance(n1->id(), false, 0, n2->id(), false, 0) == 3);
                REQUIRE(distance_index.minimum_distance(n1->id(), false, 0, n4->id(), false, 0) == 5);
            }
        }
        TEST_CASE( "trivial snarls within a snarl","[snarl_distance]" ) {
            VG graph;
         
            Node* n1 = graph.create_node("GCA");
            Node* n2 = graph.create_node("T");
            Node* n3 = graph.create_node("G");
            Node* n4 = graph.create_node("CTGA");
            Node* n5 = graph.create_node("GCA");
            Node* n6 = graph.create_node("G");
         
            Edge* e1 = graph.create_edge(n1, n2);
            Edge* e2 = graph.create_edge(n1, n5);
            Edge* e3 = graph.create_edge(n2, n3);
            Edge* e4 = graph.create_edge(n3, n4);
            Edge* e5 = graph.create_edge(n4, n5);
            Edge* e6 = graph.create_edge(n5, n6);
         
            IntegratedSnarlFinder snarl_finder(graph);
            SnarlDistanceIndex distance_index;
            fill_in_distance_index(&distance_index, &graph, &snarl_finder);
         
            SECTION( "Traverse the top-level chain" ) {
                net_handle_t node_1 = distance_index.get_node_net_handle(n1->id());
                net_handle_t node_2 = distance_index.get_node_net_handle(n2->id());
                net_handle_t node_3 = distance_index.get_node_net_handle(n3->id());
                net_handle_t node_4 = distance_index.get_node_net_handle(n4->id());
                net_handle_t node_5 = distance_index.get_node_net_handle(n5->id());
                net_handle_t node_6 = distance_index.get_node_net_handle(n6->id());

                net_handle_t snarl;
                distance_index.follow_net_edges(node_1, &graph, false, [&](const net_handle_t& other) {
                    snarl=other;
                    REQUIRE(distance_index.is_snarl(other));
                    size_t child_count = 0;
                    distance_index.for_each_child(other, [&](const net_handle_t& child) {
                        REQUIRE(distance_index.is_chain(child));
                        distance_index.for_each_child(child, [&](const net_handle_t& grandchild) {

                            child_count++;
                            REQUIRE(distance_index.is_node(grandchild));
                        });
                    });
                    REQUIRE(child_count==3);

                    return true;
                });


                distance_index.follow_net_edges(node_2, &graph, false, [&](const net_handle_t& other) {
                    REQUIRE(node_3 == other);
                    return true;
                });
                distance_index.follow_net_edges(node_3, &graph, false, [&](const net_handle_t& other) {
                    REQUIRE(node_4 == other);
                    return true;
                });
                distance_index.follow_net_edges(snarl, &graph, false, [&](const net_handle_t& other) {
                    REQUIRE(node_5 == other);
                    return true;
                });
            }
            SECTION( "Minimum distances" ) {
                REQUIRE(distance_index.minimum_distance(n1->id(), false, 0, n2->id(), false, 0) == 3);
                REQUIRE(distance_index.minimum_distance(n1->id(), false, 0, n4->id(), false, 0) == 5);
                REQUIRE(distance_index.minimum_distance(n1->id(), false, 0, n5->id(), false, 0) == 3);
            }
        }

        TEST_CASE( "Tiny oversized snarl", "[snarl_distance]" ) {
          VG graph;
          handle_t n1 = graph.create_handle("GCA");
          handle_t n2 = graph.create_handle("T");
          handle_t n3 = graph.create_handle("G");
          handle_t n4 = graph.create_handle("CTGA");  

          graph.create_edge(n1, n2);
          graph.create_edge(n1, n3);
          graph.create_edge(n2, n3); 
          graph.create_edge(n2, n4);  
          graph.create_edge(n3, n4); 
          IntegratedSnarlFinder snarl_finder(graph);
          SnarlDistanceIndex distance_index;
          fill_in_distance_index(&distance_index, &graph, &snarl_finder, 1); 

          REQUIRE(distance_index.minimum_distance(2, false, 0, 3, false, 0, false, &graph) == 1); 
        } 

        TEST_CASE( "Oversized snarl","[snarl_distance]" ) {
            VG graph;
         
            Node* n1 = graph.create_node("GCA");
            Node* n2 = graph.create_node("T");
            Node* n3 = graph.create_node("G");
            Node* n4 = graph.create_node("CTGA");
            Node* n5 = graph.create_node("GCA");
            Node* n6 = graph.create_node("G");
            Node* n7 = graph.create_node("GCA");
            Node* n8 = graph.create_node("T");
            Node* n9 = graph.create_node("G");
            Node* n10 = graph.create_node("CTGA");
            Node* n11 = graph.create_node("GCA");
            Node* n12 = graph.create_node("G");
         
            Edge* e1 = graph.create_edge(n1, n2);
            Edge* e2 = graph.create_edge(n1, n9);
            Edge* e3 = graph.create_edge(n2, n3);
            Edge* e4 = graph.create_edge(n2, n4);
            Edge* e5 = graph.create_edge(n2, n8, false, true);
            Edge* e6 = graph.create_edge(n3, n4);
            Edge* e7 = graph.create_edge(n3, n5);
            Edge* e8 = graph.create_edge(n4, n6);
            Edge* e9 = graph.create_edge(n4, n7);
            Edge* e10 = graph.create_edge(n5, n8);
            Edge* e11 = graph.create_edge(n6, n8);
            Edge* e12 = graph.create_edge(n7, n8);
            Edge* e13 = graph.create_edge(n8, n9);
            Edge* e14 = graph.create_edge(n9, n10);
            Edge* e15 = graph.create_edge(n10, n11);
            Edge* e16 = graph.create_edge(n10, n12);
            Edge* e17 = graph.create_edge(n11, n12);
         
            IntegratedSnarlFinder snarl_finder(graph);
            SnarlDistanceIndex distance_index;
            fill_in_distance_index(&distance_index, &graph, &snarl_finder, 3);
         
            SECTION( "Traverse the top-level chain" ) {
                net_handle_t node_1 = distance_index.get_node_net_handle(n1->id());
                net_handle_t node_9 = distance_index.get_node_net_handle(n9->id());
                net_handle_t node_10 = distance_index.get_node_net_handle(n10->id());
                net_handle_t node_12 = distance_index.get_node_net_handle(n12->id());

                net_handle_t snarl;
                distance_index.follow_net_edges(node_1, &graph, false, [&](const net_handle_t& other) {
                    snarl=other;
                    REQUIRE(distance_index.is_snarl(other));
                    size_t child_count = 0;
                    distance_index.for_each_child(other, [&](const net_handle_t& child) {
                        REQUIRE(distance_index.is_chain(child));
                        distance_index.for_each_child(child, [&](const net_handle_t& grandchild) {

                            child_count++;
                            REQUIRE(distance_index.is_node(grandchild));
                        });
                    });
                    REQUIRE(child_count==7);

                    return true;
                });


                distance_index.follow_net_edges(snarl, &graph, false, [&](const net_handle_t& other) {
                    REQUIRE(node_9 == other);
                    return true;
                });
                distance_index.follow_net_edges(node_9, &graph, false, [&](const net_handle_t& other) {
                    REQUIRE(node_10 == other);
                    return true;
                });
                net_handle_t snarl2;
                distance_index.follow_net_edges(node_10, &graph, false, [&](const net_handle_t& other) {
                    REQUIRE(distance_index.is_snarl(other));
                    REQUIRE(distance_index.is_simple_snarl(other));
                    snarl2 = other;
                    return true;
                });
                distance_index.follow_net_edges(snarl2, &graph, false, [&](const net_handle_t& other) {
                    REQUIRE(node_12 == other);
                    return true;
                });
            }
            SECTION( "Minimum distances" ) {
                REQUIRE(distance_index.minimum_distance(n1->id(), false, 0, n2->id(), false, 0, false, &graph) == 3);
                REQUIRE(distance_index.minimum_distance(n1->id(), false, 0, n4->id(), false, 0, false, &graph) == 4);
                REQUIRE(distance_index.minimum_distance(n1->id(), false, 0, n7->id(), false, 0,  false,&graph) == 8);
                REQUIRE(distance_index.minimum_distance(n1->id(), false, 0, n8->id(), false, 0, false, &graph) == 8);
                REQUIRE(distance_index.minimum_distance(n8->id(), false, 0, n2->id(), true,  0, false, &graph) == 1);
            }
            SECTION( "Is oversized" ) {
                net_handle_t node_1 = distance_index.get_node_net_handle(n1->id());
                net_handle_t snarl;
                distance_index.follow_net_edges(node_1, &graph, false, [&](const net_handle_t& other) {
                    snarl=other;
                    return false;
                });
                REQUIRE(distance_index.is_oversized_snarl(snarl));
            }
            SECTION( "Is not oversized with size limit equal to snarl size " ) {
                SnarlDistanceIndex distance_index2;
                // Exactly equal to the snarl size
                fill_in_distance_index(&distance_index2, &graph, &snarl_finder, 7);
                net_handle_t node_1 = distance_index2.get_node_net_handle(n1->id());
                net_handle_t snarl;
                distance_index2.follow_net_edges(node_1, &graph, false, [&](const net_handle_t& other) {
                    snarl=other;
                    return false;
                });
                REQUIRE(!distance_index2.is_oversized_snarl(snarl));
            }
        }
        TEST_CASE( "Nested oversized snarl","[snarl_distance]" ) {
            VG graph;
         
            Node* n1 = graph.create_node("GCA");
            Node* n2 = graph.create_node("T");
            Node* n3 = graph.create_node("G");
            Node* n4 = graph.create_node("CTGA");
            Node* n5 = graph.create_node("GCA");
            Node* n6 = graph.create_node("G");
            Node* n7 = graph.create_node("GCA");
            Node* n8 = graph.create_node("T");
            Node* n9 = graph.create_node("GTACA");
            Node* n10 = graph.create_node("CTGA");
            Node* n11 = graph.create_node("GCA");
            Node* n12 = graph.create_node("G");
         
            Edge* e1 = graph.create_edge(n1, n2);
            Edge* e2 = graph.create_edge(n1, n7);
            Edge* e3 = graph.create_edge(n1, n9);
            Edge* e4 = graph.create_edge(n2, n3);
            Edge* e5 = graph.create_edge(n2, n5);
            Edge* e6 = graph.create_edge(n2, n6);
            Edge* e7 = graph.create_edge(n3, n4);
            Edge* e8 = graph.create_edge(n3, n5);
            Edge* e9 = graph.create_edge(n4, n5);
            Edge* e10 = graph.create_edge(n5, n6);
            Edge* e11 = graph.create_edge(n6, n11);
            Edge* e12 = graph.create_edge(n7, n8);
            Edge* e13 = graph.create_edge(n8, n11);
            Edge* e14 = graph.create_edge(n9, n10);
            Edge* e15 = graph.create_edge(n9, n11);
            Edge* e16 = graph.create_edge(n10, n11);
            Edge* e17 = graph.create_edge(n11, n12);
         
            IntegratedSnarlFinder snarl_finder(graph);
            SnarlDistanceIndex distance_index;
            fill_in_distance_index(&distance_index, &graph, &snarl_finder, 3);
         
            SECTION( "Traverse the top-level chain" ) {
                net_handle_t node_1 = distance_index.get_node_net_handle(n1->id());
                net_handle_t node_11 = distance_index.get_node_net_handle(n11->id());
                net_handle_t node_12 = distance_index.get_node_net_handle(n12->id());

                net_handle_t snarl;
                distance_index.follow_net_edges(node_1, &graph, false, [&](const net_handle_t& other) {
                    snarl=other;
                    REQUIRE(distance_index.is_snarl(other));
                    size_t child_count = 0;
                    distance_index.for_each_child(other, [&](const net_handle_t& child) {
                        REQUIRE(distance_index.is_chain(child));
                        child_count++;
                    });
                    REQUIRE(child_count==4);

                    return true;
                });


                distance_index.follow_net_edges(snarl, &graph, false, [&](const net_handle_t& other) {
                    REQUIRE(node_11 == other);
                    return true;
                });
                distance_index.follow_net_edges(node_11, &graph, false, [&](const net_handle_t& other) {
                    REQUIRE(node_12 == other);
                    return true;
                });
            }
            SECTION( "Minimum distances" ) {
                REQUIRE(distance_index.minimum_distance(n1->id(), false, 0, n2->id(), false, 0, false, &graph) == 3);
                REQUIRE(distance_index.minimum_distance(n1->id(), false, 0, n4->id(), false, 0, false, &graph) == 5);
                REQUIRE(distance_index.minimum_distance(n1->id(), false, 0, n7->id(), false, 0,  false,&graph) == 3);
                REQUIRE(distance_index.minimum_distance(n1->id(), false, 0, n8->id(), false, 0, false, &graph) == 6);
                REQUIRE(distance_index.minimum_distance(n2->id(), false, 0, n5->id(), false,  0, false, &graph) == 1);
            }
        }
        TEST_CASE( "simple snarl subgraph",
                       "[snarl_distance][snarl_distance_subgraph]" ) {
            VG graph;

            Node* n1 = graph.create_node("GCA");
            Node* n2 = graph.create_node("T");
            Node* n3 = graph.create_node("G");
            Node* n4 = graph.create_node("CTGA");
            Node* n5 = graph.create_node("GCA");
            Node* n6 = graph.create_node("T");
            Node* n7 = graph.create_node("G");
            Node* n8 = graph.create_node("CTGA");

            Edge* e1 = graph.create_edge(n1, n2);
            Edge* e2 = graph.create_edge(n1, n8);
            Edge* e3 = graph.create_edge(n2, n3);
            Edge* e4 = graph.create_edge(n2, n6);
            Edge* e5 = graph.create_edge(n3, n4);
            Edge* e6 = graph.create_edge(n3, n5);
            Edge* e7 = graph.create_edge(n4, n5);
            Edge* e8 = graph.create_edge(n5, n7);
            Edge* e9 = graph.create_edge(n6, n7);
            Edge* e10 = graph.create_edge(n7, n8);

            IntegratedSnarlFinder snarl_finder(graph);
            SECTION("Subgraph extraction") {

                std::unordered_set<id_t> sub_graph;
                handle_t handle = graph.get_handle(2, false);
                path_handle_t path_handle = graph.create_path_handle("path");
                graph.append_step(path_handle, handle);
                Path path = path_from_path_handle(graph, path_handle);

                SnarlDistanceIndex distance_index;
                fill_in_distance_index(&distance_index, &graph, &snarl_finder);
                subgraph_in_distance_range(distance_index, path, &graph, 4, 7, sub_graph, true);

                REQUIRE(!sub_graph.count(3));
                REQUIRE(sub_graph.count(4));
                REQUIRE(sub_graph.count(5));
                REQUIRE(!sub_graph.count(6));
                REQUIRE(!sub_graph.count(7));
                REQUIRE(sub_graph.count(8));
            }
            SECTION("Subgraph extraction same node") {

                std::unordered_set<id_t> sub_graph;
                handle_t handle = graph.get_handle(3, false);
                path_handle_t path_handle = graph.create_path_handle("path");
                graph.append_step(path_handle, handle);
                Path path = path_from_path_handle(graph, path_handle);

                SnarlDistanceIndex distance_index;
                fill_in_distance_index(&distance_index, &graph, &snarl_finder);
                subgraph_in_distance_range(distance_index, path, &graph, 4, 7, sub_graph, true);

                REQUIRE(!sub_graph.count(3));
                REQUIRE(sub_graph.count(4));
                REQUIRE(!sub_graph.count(5));
                REQUIRE(!sub_graph.count(6));
                REQUIRE(sub_graph.count(7));
                REQUIRE(sub_graph.count(8));
            }
        } //end test case


        TEST_CASE("chain subgraph", "[snarl_distance][snarl_distance_subgraph]") {
            VG graph;
        
            Node* n1 = graph.create_node("GCA");
            Node* n2 = graph.create_node("T");
            Node* n3 = graph.create_node("G");
            Node* n4 = graph.create_node("CTGA");
            Node* n5 = graph.create_node("GCA");
            Node* n6 = graph.create_node("T");
            Node* n7 = graph.create_node("G");
            Node* n8 = graph.create_node("CTGA");
        
            Edge* e1 = graph.create_edge(n1, n2);
            Edge* e2 = graph.create_edge(n1, n8);
            Edge* e3 = graph.create_edge(n2, n3);
            Edge* e4 = graph.create_edge(n5, n6);
            Edge* e5 = graph.create_edge(n2, n4);
            Edge* e6 = graph.create_edge(n3, n5);
            Edge* e7 = graph.create_edge(n4, n5);
            Edge* e8 = graph.create_edge(n5, n7);
            Edge* e9 = graph.create_edge(n6, n7);
            Edge* e10 = graph.create_edge(n7, n8);
        
            IntegratedSnarlFinder snarl_finder(graph);
            SECTION("Chain traversal with follow_net_edges") {
                SnarlDistanceIndex distance_index;
                fill_in_distance_index(&distance_index, &graph, &snarl_finder);
                net_handle_t current_net = distance_index.get_node_net_handle(2);
                distance_index.follow_net_edges(current_net, &graph,false, [&] (const net_handle_t& next) {
                    //snarl 2-5
                    REQUIRE(distance_index.is_snarl(next));
                    current_net = next;
                    return false;
                });
                distance_index.follow_net_edges(current_net, &graph, false, [&](const net_handle_t& next) {
                    //node 5
                    REQUIRE(distance_index.is_node(next));
                    REQUIRE(distance_index.node_id(next) == 5);
                    current_net = next;
                    return false;
                });
                distance_index.follow_net_edges(current_net, &graph, false, [&] (const net_handle_t& next) {
                    //snarl 5-7
                    REQUIRE(distance_index.is_snarl(next));
                    current_net = next;
                    return false;
                });
                distance_index.follow_net_edges(current_net, &graph, false, [&] (const net_handle_t& next) {
                    //node 7
                    REQUIRE(distance_index.is_node(next));
                    REQUIRE(distance_index.node_id(next) == 7);
                    current_net = next;
                    return false;
                });
                distance_index.follow_net_edges(current_net, &graph, false, [&] (const net_handle_t& next) {
                    //end
                    REQUIRE(false);
                    return false;
                });
            }
            SECTION("Subgraph extraction") {
        
                std::unordered_set<id_t> sub_graph;
                handle_t handle = graph.get_handle(2, false);
                path_handle_t path_handle = graph.create_path_handle("path");
                graph.append_step(path_handle, handle);
                Path path = path_from_path_handle(graph, path_handle);
        
                SnarlDistanceIndex distance_index;
                fill_in_distance_index(&distance_index, &graph, &snarl_finder);
                subgraph_in_distance_range(distance_index, path, &graph, 4, 7, sub_graph, true);
        
                REQUIRE(!sub_graph.count(3));
                REQUIRE(sub_graph.count(4));
                REQUIRE(sub_graph.count(5));
                REQUIRE(sub_graph.count(6));
                REQUIRE(sub_graph.count(7));
                REQUIRE(sub_graph.count(8));
            }
            SECTION ("Skip to end of parent chain") {
                std::unordered_set<id_t> sub_graph;
                handle_t handle = graph.get_handle(2, false);
                path_handle_t path_handle = graph.create_path_handle("path");
                graph.append_step(path_handle, handle);
                Path path = path_from_path_handle(graph, path_handle);
        
                SnarlDistanceIndex distance_index;
                fill_in_distance_index(&distance_index, &graph, &snarl_finder);
                subgraph_in_distance_range(distance_index, path, &graph, 8, 8, sub_graph, true);
        
                REQUIRE(!sub_graph.count(1));
                REQUIRE(!sub_graph.count(2));
                REQUIRE(!sub_graph.count(3));
                REQUIRE(!sub_graph.count(4));
                REQUIRE(!sub_graph.count(5));
                REQUIRE(!sub_graph.count(6));
                REQUIRE(!sub_graph.count(7));
                REQUIRE(sub_graph.count(8));
            }
            SECTION ("Another subgraph") {
                std::unordered_set<id_t> sub_graph;
                handle_t handle = graph.get_handle(1, false);
                path_handle_t path_handle = graph.create_path_handle("path");
                graph.append_step(path_handle, handle);
                Path path = path_from_path_handle(graph, path_handle);
        
                SnarlDistanceIndex distance_index;
                fill_in_distance_index(&distance_index, &graph, &snarl_finder);
                subgraph_in_distance_range(distance_index, path, &graph, 8, 8, sub_graph, true);
        
                REQUIRE(!sub_graph.count(1));
                REQUIRE(!sub_graph.count(2));
                REQUIRE(!sub_graph.count(3));
                REQUIRE(!sub_graph.count(4));
                REQUIRE(!sub_graph.count(5));
                REQUIRE(sub_graph.count(6));
                REQUIRE(sub_graph.count(7));
                REQUIRE(!sub_graph.count(8));
            }
            SECTION ("Skip snarl") {
                std::unordered_set<id_t> sub_graph;
                handle_t handle = graph.get_handle(2, false);
                path_handle_t path_handle = graph.create_path_handle("path");
                graph.append_step(path_handle, handle);
                Path path = path_from_path_handle(graph, path_handle);
        
                SnarlDistanceIndex distance_index;
                fill_in_distance_index(&distance_index, &graph, &snarl_finder);
                subgraph_in_distance_range(distance_index, path, &graph, 5, 5, sub_graph, true);
        
                REQUIRE(!sub_graph.count(3));
                REQUIRE(!sub_graph.count(4));
                REQUIRE(!sub_graph.count(5));
                REQUIRE(sub_graph.count(6));
                REQUIRE(sub_graph.count(7));
                REQUIRE(!sub_graph.count(8));
                REQUIRE(!sub_graph.count(3));
            }
        
        }//end test case
        TEST_CASE("single node loop subgraph", "[snarl_distance][snarl_distance_subgraph]") {
            VG graph;
        
            Node* n1 = graph.create_node("GCA");
            Node* n2 = graph.create_node("TTTTT"); //5
            Node* n3 = graph.create_node("G");
        
            Edge* e1 = graph.create_edge(n1, n2);
            Edge* e2 = graph.create_edge(n2, n3);
            Edge* e3 = graph.create_edge(n2, n2);
        
            IntegratedSnarlFinder snarl_finder(graph);
        
            SECTION("Take loop once") {
        
                std::unordered_set<id_t> sub_graph;
                handle_t handle = graph.get_handle(2, true);
                path_handle_t path_handle = graph.create_path_handle("path");
                graph.append_step(path_handle, handle);
                Path path = path_from_path_handle(graph, path_handle);
        
                SnarlDistanceIndex distance_index;
                fill_in_distance_index(&distance_index, &graph, &snarl_finder);
                subgraph_in_distance_range(distance_index, path, &graph, 9, 9, sub_graph, true);
        
                REQUIRE(!sub_graph.count(1));
                REQUIRE(sub_graph.count(2));
                REQUIRE(!sub_graph.count(3));
        
            }
            SECTION("Don't take loop twice") {
        
                std::unordered_set<id_t> sub_graph;
                handle_t handle = graph.get_handle(2, true);
                path_handle_t path_handle = graph.create_path_handle("path");
                graph.append_step(path_handle, handle);
                Path path = path_from_path_handle(graph, path_handle);
        
                SnarlDistanceIndex distance_index;
                fill_in_distance_index(&distance_index, &graph, &snarl_finder);
                subgraph_in_distance_range(distance_index, path, &graph, 11, 11, sub_graph, true);
        
                REQUIRE(!sub_graph.count(1));
                REQUIRE(!sub_graph.count(2));
                REQUIRE(!sub_graph.count(3));
        
            }
        } //End test case
        TEST_CASE("top level chain subgraph", "[snarl_distance][snarl_distance_subgraph]") {
            VG graph;
        
            Node* n1 = graph.create_node("GCA");
            Node* n2 = graph.create_node("T");
            Node* n3 = graph.create_node("G");
            Node* n4 = graph.create_node("CTGA");
            Node* n5 = graph.create_node("GCA");
            Node* n6 = graph.create_node("T");
            Node* n7 = graph.create_node("G");
            Node* n8 = graph.create_node("CTGA");
            Node* n9 = graph.create_node("T");
            Node* n10 = graph.create_node("G");
            Node* n11 = graph.create_node("G");
            Node* n12 = graph.create_node("G");
        
            Edge* e1 = graph.create_edge(n1, n2);
            Edge* e2 = graph.create_edge(n1, n8);
            Edge* e3 = graph.create_edge(n2, n3);
            Edge* e5 = graph.create_edge(n2, n4);
            Edge* e6 = graph.create_edge(n3, n5);
            Edge* e7 = graph.create_edge(n4, n5);
            Edge* e4 = graph.create_edge(n5, n6);
            Edge* e8 = graph.create_edge(n5, n7);
            Edge* e9 = graph.create_edge(n6, n7);
            Edge* e10 = graph.create_edge(n7, n8);
            Edge* e11 = graph.create_edge(n8, n9);
            Edge* e12 = graph.create_edge(n9, n10);
            Edge* e13 = graph.create_edge(n8, n10);
            Edge* e14 = graph.create_edge(n5, n5, true, false);
            Edge* e15 = graph.create_edge(n10, n11);
            Edge* e16 = graph.create_edge(n10, n12);
            Edge* e17 = graph.create_edge(n11, n12);


        
            IntegratedSnarlFinder snarl_finder(graph);
            SECTION("Skip right in chain") {
        
                std::unordered_set<id_t> sub_graph;
                handle_t handle = graph.get_handle(1, false);
                path_handle_t path_handle = graph.create_path_handle("path");
                graph.append_step(path_handle, handle);
                Path path = path_from_path_handle(graph, path_handle);
        
                SnarlDistanceIndex distance_index;
                fill_in_distance_index(&distance_index, &graph, &snarl_finder);
                subgraph_in_distance_range(distance_index, path, &graph, 8, 8, sub_graph, true);
        
                REQUIRE(!sub_graph.count(3));
                REQUIRE(!sub_graph.count(8));
                REQUIRE(!sub_graph.count(9));
                REQUIRE(!sub_graph.count(10));
                REQUIRE(sub_graph.count(11));
                REQUIRE(sub_graph.count(12));
        
            }
        
            SECTION("Skip right in root chain") {
        
                std::unordered_set<id_t> sub_graph;
                handle_t handle = graph.get_handle(2, false);
                path_handle_t path_handle = graph.create_path_handle("path");
                graph.append_step(path_handle, handle);
                Path path = path_from_path_handle(graph, path_handle);
        
                SnarlDistanceIndex distance_index;
                fill_in_distance_index(&distance_index, &graph, &snarl_finder);
                subgraph_in_distance_range(distance_index, path, &graph, 11, 14, sub_graph, true);
        
                REQUIRE(!sub_graph.count(3));
                REQUIRE(!sub_graph.count(8));
                REQUIRE(!sub_graph.count(9));
                REQUIRE(!sub_graph.count(10));
                REQUIRE(sub_graph.count(11));
                REQUIRE(sub_graph.count(12));
        
            }
            SECTION("Skip left in root chain") {
        
                std::unordered_set<id_t> sub_graph;
                handle_t handle = graph.get_handle(11, true);
                path_handle_t path_handle = graph.create_path_handle("path");
                graph.append_step(path_handle, handle);
                Path path = path_from_path_handle(graph, path_handle);
        
                SnarlDistanceIndex distance_index;
                fill_in_distance_index(&distance_index, &graph, &snarl_finder);
                subgraph_in_distance_range(distance_index, path, &graph, 7, 10, sub_graph, true);
        
                REQUIRE(sub_graph.count(1));
                REQUIRE(!sub_graph.count(2));
                REQUIRE(sub_graph.count(3));
                REQUIRE(sub_graph.count(4));
                REQUIRE(sub_graph.count(5));
                REQUIRE(sub_graph.count(6));
                REQUIRE(!sub_graph.count(7));
        
            }
            SECTION("Take loop") {
        
                std::unordered_set<id_t> sub_graph;
                handle_t handle = graph.get_handle(8, true);
                path_handle_t path_handle = graph.create_path_handle("path");
                graph.append_step(path_handle, handle);
                Path path = path_from_path_handle(graph, path_handle);
        
                SnarlDistanceIndex distance_index;
                fill_in_distance_index(&distance_index, &graph, &snarl_finder);
                subgraph_in_distance_range(distance_index, path, &graph, 11, 12, sub_graph, true);
        
                REQUIRE(!sub_graph.count(1));
                REQUIRE(!sub_graph.count(2));
                REQUIRE(!sub_graph.count(3));
                REQUIRE(sub_graph.count(4));
                REQUIRE(!sub_graph.count(5));
                REQUIRE(sub_graph.count(6));
                REQUIRE(sub_graph.count(7));
                REQUIRE(sub_graph.count(8));
                REQUIRE(!sub_graph.count(9));
        
            }
            SECTION("Take loop again") {
        
                std::unordered_set<id_t> sub_graph;
                handle_t handle = graph.get_handle(8, true);
                path_handle_t path_handle = graph.create_path_handle("path");
                graph.append_step(path_handle, handle);
                Path path = path_from_path_handle(graph, path_handle);
        
                SnarlDistanceIndex distance_index;
                fill_in_distance_index(&distance_index, &graph, &snarl_finder);
                subgraph_in_distance_range(distance_index, path, &graph, 15, 16, sub_graph, true);
        
                REQUIRE(!sub_graph.count(1));
                REQUIRE(!sub_graph.count(2));
                REQUIRE(!sub_graph.count(3));
                REQUIRE(!sub_graph.count(4));
                REQUIRE(!sub_graph.count(5));
                REQUIRE(!sub_graph.count(6));
                REQUIRE(!sub_graph.count(7));
                REQUIRE(sub_graph.count(8));
                REQUIRE(sub_graph.count(9));
                REQUIRE(sub_graph.count(10));
                REQUIRE(!sub_graph.count(11));
                REQUIRE(!sub_graph.count(12));
        
            }
        }//end test case

        TEST_CASE("weird loop in snarl", "[snarl_distance][snarl_distance_subgraph]") {
            VG graph;
        
            Node* n1 = graph.create_node("GCA");
            Node* n2 = graph.create_node("T");
            Node* n3 = graph.create_node("G");
            Node* n4 = graph.create_node("CTGA");
            Node* n5 = graph.create_node("GCA");
            Node* n6 = graph.create_node("GCA");
        
            Edge* e1 = graph.create_edge(n1, n2);
            Edge* e2 = graph.create_edge(n1, n4);
            Edge* e3 = graph.create_edge(n2, n3);
            Edge* e4 = graph.create_edge(n3, n2, false, true);
            Edge* e5 = graph.create_edge(n3, n6);
            Edge* e6 = graph.create_edge(n6, n4);
            Edge* e7 = graph.create_edge(n6, n6, false, true);
            Edge* e8 = graph.create_edge(n4, n5);
        
            IntegratedSnarlFinder snarl_finder(graph);
            SECTION("Don't take loop") {
        
                std::unordered_set<id_t> sub_graph;
                handle_t handle = graph.get_handle(2, false);
                path_handle_t path_handle = graph.create_path_handle("path");
                graph.append_step(path_handle, handle);
                Path path = path_from_path_handle(graph, path_handle);
        
                SnarlDistanceIndex distance_index;
                fill_in_distance_index(&distance_index, &graph, &snarl_finder);
                subgraph_in_distance_range(distance_index, path, &graph, 9, 9, sub_graph, true);
        
                REQUIRE(!sub_graph.count(1));
                REQUIRE(!sub_graph.count(2));
                REQUIRE(!sub_graph.count(3));
                REQUIRE(!sub_graph.count(4));
                REQUIRE(sub_graph.count(5));
                REQUIRE(!sub_graph.count(6));
        
            }
        
        }//end test case

        TEST_CASE( "Check snarl dags", "[snarl_distance]" ) {
        
            VG graph;
                
            Node* n1 = graph.create_node("GCA");
            Node* n2 = graph.create_node("T");
            Node* n3 = graph.create_node("GGCTGACTGA");
            Node* n4 = graph.create_node("CTGA");
            Node* n5 = graph.create_node("GCA");
            Node* n6 = graph.create_node("T");
            Node* n7 = graph.create_node("G");
            Node* n8 = graph.create_node("CTGA");
            Node* n9 = graph.create_node("GCA");
            Node* n10 = graph.create_node("T");
            Node* n11 = graph.create_node("G");
            Node* n12 = graph.create_node("CTGA");
            Node* n13 = graph.create_node("GCA");
            Node* n14 = graph.create_node("CTGA");
            Node* n15 = graph.create_node("GCA");
            Node* n16 = graph.create_node("CTGA");
            Node* n17 = graph.create_node("GCA");

            
            Edge* e1 = graph.create_edge(n1, n2);
            Edge* e2 = graph.create_edge(n1, n3);
            Edge* e3 = graph.create_edge(n2, n3);
            Edge* e4 = graph.create_edge(n2, n4);
            Edge* e5 = graph.create_edge(n3, n4);
            Edge* e6 = graph.create_edge(n4, n5);
            Edge* e7 = graph.create_edge(n4, n6);
            Edge* e8 = graph.create_edge(n5, n10);
            Edge* e9 = graph.create_edge(n5, n9, false, true);
            Edge* e10 = graph.create_edge(n6, n7);
            Edge* e11 = graph.create_edge(n6, n8);
            Edge* e12 = graph.create_edge(n7, n9);
            Edge* e13 = graph.create_edge(n8, n9);
            Edge* e14 = graph.create_edge(n9, n10);
            Edge* e15 = graph.create_edge(n10, n11);
            Edge* e16 = graph.create_edge(n10, n14);
            Edge* e17 = graph.create_edge(n11, n12);
            Edge* e18 = graph.create_edge(n11, n13);
            Edge* e19 = graph.create_edge(n12, n13);
            Edge* e20 = graph.create_edge(n13, n14);
            Edge* e21 = graph.create_edge(n13, n17);
            Edge* e22 = graph.create_edge(n14, n15);
            Edge* e23 = graph.create_edge(n14, n16);
            Edge* e24 = graph.create_edge(n15, n16);
            Edge* e25 = graph.create_edge(n16, n17);

            IntegratedSnarlFinder snarl_finder(graph);
            SnarlDistanceIndex distance_index;
            fill_in_distance_index(&distance_index, &graph, &snarl_finder);

            SECTION("Check for dag-ness") {

                //snarl 1-4 is a dag
                net_handle_t snarl14 = distance_index.get_parent(distance_index.get_parent(distance_index.get_node_net_handle(n2->id())));
                REQUIRE(distance_index.is_dag(snarl14));

                // snarl 4-10 is not a dag
                net_handle_t snarl410 = distance_index.get_parent(distance_index.get_parent(distance_index.get_node_net_handle(n5->id())));
                REQUIRE(!distance_index.is_dag(snarl410));

                //snarl 10-17 is a dag with nested chains
                net_handle_t snarl1017 = distance_index.get_parent(distance_index.get_parent(distance_index.get_node_net_handle(n14->id())));
                REQUIRE(distance_index.is_dag(snarl1017));
            }
        }

        TEST_CASE( "Loop in chain not connected to snarl", "[snarl_distance]" ) {

            VG graph;

            Node* n1 = graph.create_node("GCAA");
            Node* n2 = graph.create_node("GCAA");
            Node* n3 = graph.create_node("AAAT");
            Node* n4 = graph.create_node("T");
            Node* n5 = graph.create_node("G");
            Node* n6 = graph.create_node("AAAA");
            Node* n7 = graph.create_node("GGAA");
            Node* n8 = graph.create_node("TTT");

            Edge* e1 = graph.create_edge(n1, n2);
            Edge* e2 = graph.create_edge(n2, n2, true, false);
            Edge* e3 = graph.create_edge(n2, n3);

            Edge* e4 = graph.create_edge(n3, n4);
            Edge* e5 = graph.create_edge(n3, n5);
            Edge* e6 = graph.create_edge(n4, n6);
            Edge* e7 = graph.create_edge(n5, n6);
            Edge* e8 = graph.create_edge(n6, n7);
            Edge* e9 = graph.create_edge(n6, n6, false, true);
            Edge* e10 = graph.create_edge(n7, n8);


            //get the snarls
            IntegratedSnarlFinder snarl_finder(graph);
            SnarlDistanceIndex distance_index;
            fill_in_distance_index(&distance_index, &graph, &snarl_finder);


            SECTION("Traversal of chain") {
                net_handle_t chain1_6 = distance_index.get_parent(distance_index.get_node_net_handle(n1->id()));
                distance_index.for_each_child(chain1_6, [&](const net_handle_t& child) {
                    assert(distance_index.canonical(distance_index.get_parent(child)) == distance_index.canonical(chain1_6));
                });
            }
            SECTION("Minimum distances are correct") {
                REQUIRE(distance_index.minimum_distance(n1->id(),false, 0, n1->id(), true, 0) == 30);
            }

        }


        // TODO: This test case doesn't do anything (runs 0 iterations).
        // When I tell it to actually run iterations, it fails.
        // Has it ever worked?
        TEST_CASE("random test subgraph", "[snarl_distance][snarl_distance_subgraph]") {

            int64_t min = 20; int64_t max = 50;

//            ifstream vg_stream("testGraph");
//            VG vg(vg_stream);
//            vg_stream.close();
//            CactusSnarlFinder bubble_finder(vg);
//            SnarlManager snarl_manager = bubble_finder.find_snarls();
//
//            MinimumDistanceIndex di (&vg, &snarl_manager);
//            di.print_self();
//
//            handle_t handle = vg.get_handle(30, false);
//            path_handle_t path_handle = vg.create_path_handle("test_path");
//            vg.append_step(path_handle, handle);
//            Path path = path_from_path_handle(vg, path_handle);
//
//            std::unordered_set<id_t> sub_graph;
//            di.subgraph_in_range(path, &vg, min, max, sub_graph, false);
//
//            REQUIRE(sub_graph.count(27));

            for (int i = 0; i < 0; i++) {
                //1000 different graphs
                VG graph;
                random_graph(1000, 10, 16, &graph);

                IntegratedSnarlFinder snarl_finder(graph);
                SnarlManager snarl_manager = snarl_finder.find_snarls();
                SnarlDistanceIndex distance_index;
                fill_in_distance_index(&distance_index, &graph, &snarl_finder);

                vector<const Snarl*> allSnarls;
                auto addSnarl = [&] (const Snarl* s) {
                    allSnarls.push_back(s);
                };
                snarl_manager.for_each_snarl_preorder(addSnarl);

                uniform_int_distribution<int> randSnarlIndex(0, allSnarls.size()-1);
                default_random_engine generator(test_seed_source());
                for (int j = 0; j < 100; j++) {
                    //Check subgraphs
                    const Snarl* snarl1 = allSnarls[randSnarlIndex(generator)];

                    pair<unordered_set<Node*>, unordered_set<Edge*>> contents1 =
                        pb_contents(graph, snarl_manager.shallow_contents(snarl1, graph, true));

                    vector<Node*> nodes1 (contents1.first.begin(), contents1.first.end());

                    uniform_int_distribution<int> randNodeIndex1(0,nodes1.size()-1);

                    Node* node1 = nodes1[randNodeIndex1(generator)];
                    id_t nodeID1 = node1->id();
                    handle_t handle = graph.get_handle(nodeID1, false);
                    path_handle_t path_handle = graph.create_path_handle("test_path");
                    graph.prepend_step(path_handle, handle);
                    Path path = path_from_path_handle(graph, path_handle);
                    pos_t pos1 = make_pos_t(nodeID1, false, 0 );

                    std::unordered_set<id_t> sub_graph;
                    size_t node_len = graph.get_length(handle);
                    subgraph_in_distance_range(distance_index, path, &graph, min, max, sub_graph, true);

                    graph.for_each_handle([&] (const handle_t h ) {
                        id_t node_id = graph.get_id(h);
                        int64_t len = graph.get_length(h);
                        int64_t dist_start_fd = distance_index.minimum_distance(nodeID1, false, 0, node_id, false, 0);
                        int64_t dist_end_fd = dist_start_fd == -1 ? -1 : dist_start_fd + len - 1;

                        bool start_forward = dist_start_fd != -1 && (dist_start_fd >= min && dist_start_fd <= max);
                        bool end_forward = dist_end_fd != -1 && (dist_end_fd >= min && dist_end_fd <= max);
                        bool in_forward = dist_start_fd != -1 && dist_end_fd != -1 && (dist_start_fd <= min && dist_end_fd >= max);

                        if (dist_start_fd == 0) {
                            //If this node is the start node, then also check one loop
                            size_t loop_dist = SnarlDistanceIndex::sum(distance_index.minimum_distance(nodeID1, false, 1, node_id, false, 0), 1);
                            size_t loop_dist_end =  loop_dist == -1 ? -1 : loop_dist+len-1; 
                            start_forward = start_forward ||  (loop_dist != -1 && (loop_dist >= min && loop_dist <= max));
                            end_forward = end_forward || ( loop_dist_end != -1 && (loop_dist_end >= min && loop_dist_end <= max));
                            in_forward = in_forward ||  (loop_dist != -1 && loop_dist_end != -1 && (loop_dist <= min && loop_dist_end >= max));
                        }

                        int64_t dist_start_bk = distance_index.minimum_distance(nodeID1, false, 0, node_id, true, 0);
                        int64_t dist_end_bk = dist_start_bk == -1 ? -1 : dist_start_bk + len - 1;

                        bool start_backward = dist_start_bk != -1 && (dist_start_bk >= min && dist_start_bk <= max);
                        bool end_backward = dist_end_bk != -1 && (dist_end_bk >= min && dist_end_bk <= max);
                        bool in_backward = dist_start_bk != -1 && dist_end_bk != -1 && (dist_start_bk <= min && dist_end_bk >= max);

                        if (dist_start_bk == 0) {
                            //If this node is the start node, then also check one loop
                            size_t loop_dist = SnarlDistanceIndex::sum(distance_index.minimum_distance(nodeID1, false, 1, node_id, true, 0), 1);
                            size_t loop_dist_end =  loop_dist == -1 ? -1 : loop_dist+len-1; 

                            start_backward = start_backward || ( loop_dist != -1 && (loop_dist >= min && loop_dist <= max));
                            end_backward = end_backward || (loop_dist_end != -1 && (loop_dist_end >= min && loop_dist_end <= max));
                            in_backward = in_backward || (loop_dist != -1 && loop_dist_end != -1 && (loop_dist <= min && loop_dist_end >= max));
                        }
                        if (sub_graph.count(node_id)) {
                            //If this node is in the subgraph, then the node must be within the range

                            if (!(start_forward || end_forward || in_forward || start_backward || end_backward || in_backward)) {
                                cerr << "Node " << node_id << " from pos " << pos1 << " with distances "
                                     << distance_index.minimum_distance(nodeID1, false, 0, node_id, false, 0) << " and "
                                     << distance_index.minimum_distance(nodeID1, false, 0, node_id, true, 0)
                                     << " (" << dist_start_fd << " " << dist_end_fd << " " << dist_start_bk << " " << dist_end_bk << ") "
                                     << " is in the subgraph but shouldn't be " << endl;
                                vg::io::save_handle_graph(&graph, "test_graph.vg");
                            }
                            REQUIRE((start_forward || end_forward || in_forward || start_backward || end_backward || in_backward));
                        } else {
                            if ((start_forward || end_forward || in_forward || start_backward || end_backward || in_backward) &&
                                 node_id != get_id(pos1)) {
                                cerr << "Node " << node_id << " from pos " << pos1 <<" with distances "
                                     << distance_index.minimum_distance(nodeID1, false, 0,node_id, false, 0) << " and "
                                     << distance_index.minimum_distance(nodeID1, false, 0,node_id, true, 0)
                                     << " (" << dist_start_fd << " " << dist_end_fd << " " << dist_start_bk << " " << dist_end_bk << ") "
                                     << " is not in the subgraph but should be " << endl;
                                vg::io::save_handle_graph(&graph, "test_graph.vg");
                                REQUIRE(!(start_forward || end_forward || in_forward || start_backward || end_backward || in_backward));
                            }
                        }
                    });
                }
            }
        }//End test case




/*
        TEST_CASE("Failed unit test", "[failed]") {
            //Load failed random graph
            ifstream vg_stream("test_graph.vg");
            VG graph(vg_stream);
            vg_stream.close();
            IntegratedSnarlFinder snarl_finder(graph); 
            SnarlDistanceIndex distance_index;
            fill_in_distance_index(&distance_index, &graph, &snarl_finder);

            id_t node_id1 = 31; bool rev1 = true ; size_t offset1 = 0;
            id_t node_id2 = 68; bool rev2 = true ; size_t offset2 = 0;
            handle_t handle1 = graph.get_handle(node_id1, rev1);
            handle_t handle2 = graph.get_handle(node_id2, rev2);

            //Find actual distance
            size_t dijkstra_distance = std::numeric_limits<size_t>::max();
            if (node_id1 == node_id2 && offset1 <= offset2 && rev1 == rev2) {
                dijkstra_distance = offset2 - offset1;
                REQUIRE(distance_index.minimum_distance(node_id1, rev1, offset1, node_id2, rev2, offset2, false, &graph) == dijkstra_distance);
            } else if (node_id1 == node_id2) {
                //TODO: The way the dijkstra algorithm is set up, it won't return to the start node
            } else {
                handlegraph::algorithms::dijkstra(&graph, handle1, [&](const handle_t& reached, size_t distance) {
                    if (reached == handle2) {
                        dijkstra_distance = distance;
                        dijkstra_distance += graph.get_length(graph.get_handle(node_id1)) - offset1;
                        dijkstra_distance += offset2;
                        return false;
                    }
                    return true;
                }
                , false);

                //handlegraph::algorithms::dijkstra(&graph, graph.get_handle(243, false), [&](const handle_t& reached, size_t distance) {
                //    if (reached == graph.get_handle(261, false)) {
                //        cerr << " Calculated distance: " << distance << endl;
                //        return false;
                //    }
                //    return true;
                //}
                //, false);


                REQUIRE(distance_index.minimum_distance(node_id1, rev1, offset1, node_id2, rev2, offset2, false, &graph) == dijkstra_distance);
            }



        }
        */
        
        TEST_CASE( "Distance index can traverse all the snarls in random graphs",
                  "[snarl_distance][snarl_distance_random]" ) {
        
            // Each actual graph takes a fairly long time to do so we randomize sizes...
            
            std::default_random_engine generator(test_seed_source());
            
            for (size_t repeat = 0; repeat < 1000; repeat++) {
            
                std::uniform_int_distribution<size_t> bases_dist(100, 1000);
                size_t bases = bases_dist(generator);
                std::uniform_int_distribution<size_t> variant_bases_dist(1, bases/20);
                size_t variant_bases = variant_bases_dist(generator);
                std::uniform_int_distribution<size_t> variant_count_dist(1, bases/30);
                size_t variant_count = variant_count_dist(generator);
                
                std::uniform_real_distribution<double> flip_dist(0.0, 1.0);
                double node_flip_fraction = flip_dist(generator);
                double chain_flip_fraction = flip_dist(generator);

                std::uniform_int_distribution<size_t> snarl_size_limit_dist(2, 1000);
                size_t size_limit = snarl_size_limit_dist(generator);

#ifdef debug
                cerr << repeat << ": Do graph of " << bases << " bp with ~" << variant_bases << " bp large variant length and " << variant_count << " events with " << node_flip_fraction << " nodes flipped and " << chain_flip_fraction << " of chains flipped, with size limit " << size_limit << endl;
#endif
               
                // Generate a base graph
                VG base_graph;
                random_graph(bases, variant_bases, variant_count, &base_graph);
                
                // Flip some fraction of the nodes to their local reverse orientation
                bdsg::HashGraph graph = randomly_flipped_nodes(base_graph, node_flip_fraction, generator);

                // Find snarls
                IntegratedSnarlFinder base_finder(graph);

                // Flip some fraction of the chains to their opposite orientation.
                // Note that we can't flip the snarls because the snarl decomposition
                // requires snarls to be articulated as forward along their
                // chains.
                SnarlDecompositionFuzzer finder(&graph, &base_finder, chain_flip_fraction, generator);
                
                // Build the index
                SnarlDistanceIndex distance_index;
                fill_in_distance_index(&distance_index, &graph, &finder, size_limit);

                //Make sure that the distance index found all the nodes
                for (id_t id = graph.min_node_id() ; id <= graph.max_node_id() ; id++) {
                    if (graph.has_node(id)) {
                        handle_t handle = graph.get_handle(id);
                        REQUIRE(graph.get_length(handle) == 
                                distance_index.node_length(distance_index.get_net(handle, &graph)));
                    }
                }

                for (size_t repeat_positions = 0 ; repeat_positions < 500 ; repeat_positions++) {
                    //Pick random pairs of positions and find the distance between them
                    id_t node_id1 = 0;
                    id_t node_id2 = 0;
                    uniform_int_distribution<int> random_node_ids(graph.min_node_id(),graph.max_node_id());
                    default_random_engine generator(test_seed_source());
                    while (node_id1 == 0) {
                        id_t new_id = random_node_ids(generator); 
                        if (graph.has_node(new_id)) {
                            node_id1 = new_id;
                        }
                    }
                    while (node_id2 == 0) {
                        id_t new_id = random_node_ids(generator); 
                        if (graph.has_node(new_id)) {
                            node_id2 = new_id;
                        }
                    }

                    REQUIRE(graph.has_node(node_id1));
                    REQUIRE(graph.has_node(node_id2));

                    
                    offset_t offset1 = uniform_int_distribution<int>(0,graph.get_length(graph.get_handle(node_id1)) - 1)(generator);
                    offset_t offset2 = uniform_int_distribution<int>(0,graph.get_length(graph.get_handle(node_id2)) - 1)(generator);
                    bool rev1 = uniform_int_distribution<int>(0,1)(generator) == 0;
                    bool rev2 = uniform_int_distribution<int>(0,1)(generator) == 0;
                    
                    
                    handle_t handle1 = graph.get_handle(node_id1, rev1);
                    handle_t handle2 = graph.get_handle(node_id2, rev2);


                    //Find actual distance
                    size_t dijkstra_distance = std::numeric_limits<size_t>::max();
                    if (node_id1 == node_id2 && offset1 <= offset2 && rev1 == rev2) {
                        dijkstra_distance = offset2 - offset1;
    
                        pair<vector<tuple<net_handle_t, int32_t, int32_t>>,vector<tuple<net_handle_t, int32_t, int32_t>>> traceback;
                        size_t snarl_distance = distance_index.minimum_distance(node_id1, rev1, offset1, node_id2, rev2, offset2, false, &graph, &traceback);
                        size_t max_distance = distance_index.maximum_distance(node_id1, rev1, offset1, node_id2, rev2, offset2);
                        if (snarl_distance != dijkstra_distance){
                            cerr << "Failed random test" << endl;
                            cerr << "Snarl size limit: " << size_limit << endl;
                            cerr << node_id1 << " " << (rev1 ? "rev" : "fd") << offset1 << " -> " << node_id2 <<  (rev2 ? "rev" : "fd") << offset2 << endl;
                            cerr << "guessed: " << snarl_distance << " actual: " << dijkstra_distance << endl;
                            cerr << "serializing graph to test_graph.vg" << endl;
                            vg::io::save_handle_graph(&graph, "test_graph.vg");
                            REQUIRE(false);
                        }
                        if (max_distance < snarl_distance){
                            cerr << "Failed random test" << endl;
                            cerr << node_id1 << " " << (rev1 ? "rev" : "fd") << offset1 << " -> " << node_id2 <<  (rev2 ? "rev" : "fd") << offset2 << endl;
                            cerr << "minimum: " << snarl_distance << " maximum: " << max_distance << endl;
                            cerr << "serializing graph to test_graph.vg" << endl;
                            vg::io::save_handle_graph(&graph, "test_graph.vg");
                            REQUIRE(false);
                        }
                        REQUIRE((snarl_distance >= dijkstra_distance || snarl_distance == std::numeric_limits<size_t>::max()));
                        if (!traceback.first.empty() && ! traceback.second.empty()) {
                            size_t traceback_distance = 0;
                            for (auto x : traceback.first){
                                if (std::get<1>(x) != std::numeric_limits<int32_t>::max() && std::get<1>(x) != std::numeric_limits<int32_t>::min()) {
                                    traceback_distance += std::abs(std::get<1>(x));
                                } else if (std::get<2>(x) != std::numeric_limits<int32_t>::max() && std::get<2>(x) != std::numeric_limits<int32_t>::min()){
                                    traceback_distance += std::abs(std::get<2>(x));
                                }
                            }
                            for (size_t i = 0 ; i < traceback.second.size()-1 ; i++) {
                                auto x = traceback.second[i];

                                if (std::get<1>(x) != std::numeric_limits<int32_t>::max() && std::get<1>(x) != std::numeric_limits<int32_t>::min()) {
                                    traceback_distance += std::abs(std::get<1>(x));
                                } else if (std::get<2>(x) != std::numeric_limits<int32_t>::max() && std::get<2>(x) != std::numeric_limits<int32_t>::min()){
                                    traceback_distance += std::abs(std::get<2>(x));
                                }
                            }
                            REQUIRE(snarl_distance == traceback_distance);
                        } else {
                            REQUIRE(snarl_distance == std::numeric_limits<size_t>::max());
                        }

                    } else if (node_id1 == node_id2 ) {
                        //TOOD: The dijkstra algorithm won't visit the start node twice
                    } else {
                        bool first = true;
                        handlegraph::algorithms::dijkstra(&graph, handle1, [&](const handle_t& reached, size_t distance) {
                            if (reached == handle2 && ! first) {
                                dijkstra_distance = distance;
                                dijkstra_distance += graph.get_length(graph.get_handle(node_id1)) - offset1;
                                dijkstra_distance += offset2;
                                return false;
                            }
                            first = false;
                            return true;
                        }
                        , false);
    
                        size_t snarl_distance = distance_index.minimum_distance(node_id1, rev1, offset1, node_id2, rev2, offset2, false, &graph);
                        if (snarl_distance != dijkstra_distance){
                            cerr << "Failed random test" << endl;
                            cerr << "Snarl size limit: " << size_limit << endl;
                            cerr << node_id1 << " " << (rev1 ? "rev" : "fd") << offset1 << " -> " << node_id2 <<  (rev2 ? "rev" : "fd") << offset2 << endl;
                            cerr << "guessed: " << snarl_distance << " actual: " << dijkstra_distance << endl;
                            cerr << "serializing graph to test_graph.vg" << endl;
                            vg::io::save_handle_graph(&graph, "test_graph.vg");
                            REQUIRE(false);
                        }
                        REQUIRE((snarl_distance >= dijkstra_distance || snarl_distance == std::numeric_limits<size_t>::max()));
                    }
                    

                    

                }

                /* TODO: I don't think I can do this anymore
                auto manager = finder.find_snarls_parallel();
                
                size_t snarls_seen = 0;
                
                manager.for_each_snarl_preorder([&](const Snarl* snarl) {
                    snarls_seen++;
                    // Make sure we don't follow internal-snarl edges
                    NetGraph net_graph = manager.net_graph_of(snarl, &graph, false);
                    
                    // Make sure we like the nodes in this snarl
                    unordered_set<handle_t> nodes;
                    size_t node_count = 0;
                    net_graph.for_each_handle([&](const handle_t& handle) {
                        nodes.insert(handle);
                        node_count++;
                    });
                    if (nodes.size() != node_count) {
                        cerr << "Problem with graph: " << pb2json(graph.graph) << endl;
                    }
                    REQUIRE(nodes.size() == node_count);
                    
                    // Track edges as followed from, followed to
                    unordered_set<pair<handle_t, handle_t>> edges;
                    // And in canonical order
                    unordered_set<pair<handle_t, handle_t>> canonical_edges;
                    for (auto& handle : nodes) {
                    
                        // Save all the edges off of each node
                        net_graph.follow_edges(handle, false, [&](const handle_t& other) {
                            edges.emplace(handle, other);
                            canonical_edges.insert(net_graph.edge_handle(handle, other));
                        });
                        net_graph.follow_edges(handle, true, [&](const handle_t& other) {
                            edges.emplace(net_graph.flip(handle), net_graph.flip(other));
                            canonical_edges.insert(net_graph.edge_handle(other, handle));
                        });
                    }
                    if (canonical_edges.size() != net_graph.get_edge_count()) {
                        cerr << "Problem with graph: " << pb2json(graph.graph) << endl;
                        cerr << "In snarl: " << snarl->start().node_id() << " -> " << snarl->end().node_id() << endl;
                        cerr << "Observed edges: " << endl;
                        for (auto& edge : canonical_edges) {
                            cerr << "\t" << net_graph.get_id(edge.first) << (net_graph.get_is_reverse(edge.first) ? "-" : "+")
                                << " -> " << net_graph.get_id(edge.second) << (net_graph.get_is_reverse(edge.second) ? "-" : "+") << endl;
                        }
                    }
                    REQUIRE(canonical_edges.size() == net_graph.get_edge_count());
                    for (auto& edge : edges) {
                        // Each edge should be seen from both directions
                        REQUIRE(edges.count(make_pair(net_graph.flip(edge.second), net_graph.flip(edge.first))));
                    }
                });
                */
                    
            }


        }

        TEST_CASE( "Distance index hub labeling does not over-report unreachable distances",
                  "[snarl_distance][snarl_distance_hub_label_overreport]" ) {
            // Regression repro captured from the random hub-label fuzzer. In the dumped
            // graph, 103fd0 -> 154rev3 is unreachable (confirmed by bidirected BFS /
            // Dijkstra) but the reverse (NOT reverse complement) 154rev3 ->
            // 103fd0 IS reachable. The hub-label query was returning the
            // reverse direction's finite distance (264) for the unreachable
            // forward query.
            
            std::string graph_json = R"({"edge": [
                {"from": "55","to": "96"},
                {"from": "55","from_start": true,"to": "67"},
                {"from": "110","to": "110"},
                {"from": "110","from_start": true,"to": "111","to_end": true},
                {"from": "114","to": "115"},
                {"from": "114","from_start": true,"to": "115","to_end": true},
                {"from": "114","from_start": true,"to": "116"},
                {"from": "123","from_start": true,"to": "125","to_end": true},
                {"from": "6","to": "62"},
                {"from": "6","from_start": true,"to": "63","to_end": true},
                {"from": "67","to": "76","to_end": true},
                {"from": "67","from_start": true,"to": "96"},
                {"from": "145","from_start": true,"to": "147","to_end": true},
                {"from": "164","from_start": true,"to": "165","to_end": true},
                {"from": "115","to": "123","to_end": true},
                {"from": "115","from_start": true,"to": "116","to_end": true},
                {"from": "153","to": "154"},
                {"from": "153","from_start": true,"to": "157","to_end": true},
                {"from": "112","from_start": true,"to": "113","to_end": true},
                {"from": "151","from_start": true,"to": "152","to_end": true},
                {"from": "139","from_start": true,"to": "140","to_end": true},
                {"from": "63","from_start": true,"to": "145","to_end": true},
                {"from": "86","to": "165"},
                {"from": "86","from_start": true,"to": "87","to_end": true},
                {"from": "86","from_start": true,"to": "164","to_end": true},
                {"from": "104","to": "135","to_end": true},
                {"from": "104","to": "136"},
                {"from": "104","from_start": true,"to": "106","to_end": true},
                {"from": "104","from_start": true,"to": "108","to_end": true},
                {"from": "91","to": "159"},
                {"from": "91","from_start": true,"to": "92","to_end": true},
                {"from": "62","to": "62"},
                {"from": "62","to": "143"},
                {"from": "62","to": "63"},
                {"from": "158","from_start": true,"to": "159","to_end": true},
                {"from": "118","to": "119"},
                {"from": "118","from_start": true,"to": "122","to_end": true},
                {"from": "119","to": "122"},
                {"from": "119","from_start": true,"to": "121","to_end": true},
                {"from": "125","to": "125"},
                {"from": "125","from_start": true,"to": "149","to_end": true},
                {"from": "162","from_start": true,"to": "163","to_end": true},
                {"from": "84","from_start": true,"to": "164","to_end": true},
                {"from": "95","to": "157"},
                {"from": "95","from_start": true,"to": "96","to_end": true},
                {"from": "108","from_start": true,"to": "110","to_end": true},
                {"from": "71","to": "92"},
                {"from": "71","from_start": true,"to": "75","to_end": true},
                {"from": "103","to": "140"},
                {"from": "103","from_start": true,"to": "112"},
                {"from": "76","to": "157"},
                {"from": "76","from_start": true,"to": "119","to_end": true},
                {"from": "156","from_start": true,"to": "157","to_end": true},
                {"from": "59","to": "75"},
                {"from": "59","to": "129","to_end": true},
                {"from": "59","from_start": true,"to": "129","to_end": true},
                {"from": "59","from_start": true,"to": "75"},
                {"from": "34","to": "103"},
                {"from": "34","to": "101"},
                {"from": "34","to": "113","to_end": true},
                {"from": "34","from_start": true,"to": "35","to_end": true},
                {"from": "42","to": "112","to_end": true},
                {"from": "87","from_start": true,"to": "167"},
                {"from": "87","from_start": true,"to": "166","to_end": true},
                {"from": "132","from_start": true,"to": "163"},
                {"from": "116","from_start": true,"to": "123","to_end": true},
                {"from": "79","to": "122"},
                {"from": "79","from_start": true,"to": "84","to_end": true},
                {"from": "79","from_start": true,"to": "86","to_end": true},
                {"from": "127","to": "127"},
                {"from": "127","from_start": true,"to": "142","to_end": true},
                {"from": "127","from_start": true,"to": "141","to_end": true},
                {"from": "147","from_start": true,"to": "154","to_end": true},
                {"from": "144","to": "145"},
                {"from": "144","from_start": true,"to": "154","to_end": true},
                {"from": "141","from_start": true,"to": "143","to_end": true},
                {"from": "160","from_start": true,"to": "161","to_end": true},
                {"from": "160","from_start": true,"to": "163","to_end": true},
                {"from": "135","from_start": true,"to": "136","to_end": true},
                {"from": "9","to": "62"},
                {"from": "9","from_start": true,"to": "63","to_end": true},
                {"from": "31","to": "103"},
                {"from": "31","from_start": true,"to": "35","to_end": true},
                {"from": "74","to": "92"},
                {"from": "74","from_start": true,"to": "75","to_end": true},
                {"from": "138","from_start": true,"to": "139","to_end": true},
                {"from": "106","from_start": true,"to": "108","to_end": true},
                {"from": "94","to": "132"},
                {"from": "94","from_start": true,"to": "162","to_end": true},
                {"from": "161","from_start": true,"to": "162","to_end": true},
                {"from": "159","to": "159"},
                {"from": "70","to": "98"},
                {"from": "70","to": "100"},
                {"from": "70","from_start": true,"to": "99"},
                {"from": "70","from_start": true,"to": "97","to_end": true},
                {"from": "21","to": "35"},
                {"from": "21","to": "113"},
                {"from": "21","from_start": true,"to": "40","to_end": true},
                {"from": "21","from_start": true,"to": "138"},
                {"from": "88","to": "92","to_end": true},
                {"from": "88","from_start": true,"to": "159"},
                {"from": "129","from_start": true,"to": "160","to_end": true},
                {"from": "131","to": "161"},
                {"from": "131","from_start": true,"to": "132","to_end": true},
                {"from": "131","from_start": true,"to": "160","to_end": true},
                {"from": "101","to": "140"},
                {"from": "133","to": "163"},
                {"from": "133","from_start": true,"to": "134","to_end": true},
                {"from": "133","from_start": true,"to": "136","to_end": true},
                {"from": "17","to": "163"},
                {"from": "17","to": "94","to_end": true},
                {"from": "17","from_start": true,"to": "133","to_end": true},
                {"from": "137","from_start": true,"to": "138","to_end": true},
                {"from": "137","from_start": true,"to": "140","to_end": true},
                {"from": "154","from_start": true,"to": "156","to_end": true},
                {"from": "99","to": "100","to_end": true},
                {"from": "121","from_start": true,"to": "122","to_end": true},
                {"from": "166","from_start": true,"to": "167","to_end": true},
                {"from": "80","to": "166","to_end": true},
                {"from": "80","to": "167"},
                {"from": "80","from_start": true,"to": "114","to_end": true},
                {"from": "96","to": "157"},
                {"from": "51","to": "100"},
                {"from": "51","from_start": true,"to": "137","to_end": true},
                {"from": "149","from_start": true,"to": "151","to_end": true},
                {"from": "149","from_start": true,"to": "152","to_end": true},
                {"from": "40","to": "139","to_end": true},
                {"from": "40","from_start": true,"to": "42"},
                {"from": "40","from_start": true,"to": "112","to_end": true},
                {"from": "48","to": "100"},
                {"from": "48","from_start": true,"to": "137","to_end": true},
                {"from": "113","from_start": true,"to": "158","to_end": true},
                {"from": "113","from_start": true,"to": "139","to_end": true},
                {"from": "97","to": "152"},
                {"from": "97","from_start": true,"to": "98","to_end": true},
                {"from": "97","from_start": true,"to": "100","to_end": true},
                {"from": "165","to": "166"},
                {"from": "142","from_start": true,"to": "143","to_end": true},
                {"from": "134","from_start": true,"to": "136"},
                {"from": "134","from_start": true,"to": "135","to_end": true}
              ],"node": [
                {"id": "35","sequence": "AGG"},
                {"id": "55","sequence": "G"},
                {"id": "110","sequence": "AACCGAATG"},
                {"id": "114","sequence": "CAG"},
                {"id": "123","sequence": "GCGTCAATTGAGC"},
                {"id": "6","sequence": "G"},
                {"id": "136","sequence": "ATGGCTCACGA"},
                {"id": "67","sequence": "CGAA"},
                {"id": "145","sequence": "AAACATCCTA"},
                {"id": "164","sequence": "TCCC"},
                {"id": "115","sequence": "GGCGT"},
                {"id": "153","sequence": "C"},
                {"id": "112","sequence": "AC"},
                {"id": "151","sequence": "C"},
                {"id": "139","sequence": "T"},
                {"id": "63","sequence": "T"},
                {"id": "86","sequence": "A"},
                {"id": "104","sequence": "TTTCT"},
                {"id": "91","sequence": "C"},
                {"id": "62","sequence": "ACGTAGTTC"},
                {"id": "158","sequence": "CGTCTACC"},
                {"id": "122","sequence": "CAC"},
                {"id": "75","sequence": "GTTCTC"},
                {"id": "111","sequence": "TGGTGAGTGAGGTTAAGCCTTGG"},
                {"id": "92","sequence": "AATG"},
                {"id": "98","sequence": "TGGA"},
                {"id": "118","sequence": "C"},
                {"id": "119","sequence": "CCCATT"},
                {"id": "125","sequence": "GTAATACA"},
                {"id": "162","sequence": "A"},
                {"id": "84","sequence": "TCGTCG"},
                {"id": "95","sequence": "ACTGCA"},
                {"id": "108","sequence": "T"},
                {"id": "71","sequence": "A"},
                {"id": "103","sequence": "C"},
                {"id": "76","sequence": "ATTCGGATAAATGACA"},
                {"id": "156","sequence": "T"},
                {"id": "59","sequence": "GGGCTATGTGGCGG"},
                {"id": "34","sequence": "G"},
                {"id": "167","sequence": "ATCTTG"},
                {"id": "42","sequence": "G"},
                {"id": "87","sequence": "TTTT"},
                {"id": "132","sequence": "CA"},
                {"id": "140","sequence": "GTA"},
                {"id": "157","sequence": "GACACCCGAACGGCCATTA"},
                {"id": "100","sequence": "AGC"},
                {"id": "116","sequence": "TAGA"},
                {"id": "79","sequence": "CGGCATCGCAATACGGGTT"},
                {"id": "127","sequence": "GCGGGATCCGCC"},
                {"id": "147","sequence": "C"},
                {"id": "144","sequence": "C"},
                {"id": "141","sequence": "A"},
                {"id": "160","sequence": "TGCGGTT"},
                {"id": "135","sequence": "TATC"},
                {"id": "9","sequence": "C"},
                {"id": "31","sequence": "T"},
                {"id": "74","sequence": "T"},
                {"id": "138","sequence": "TCGTTGTCTGT"},
                {"id": "106","sequence": "AAGTCCT"},
                {"id": "94","sequence": "AACGCC"},
                {"id": "161","sequence": "CAT"},
                {"id": "159","sequence": "CCTCAGATAGTACGATG"},
                {"id": "152","sequence": "TCACG"},
                {"id": "70","sequence": "CCGAA"},
                {"id": "21","sequence": "T"},
                {"id": "88","sequence": "C"},
                {"id": "163","sequence": "A"},
                {"id": "129","sequence": "TTCCG"},
                {"id": "131","sequence": "ATGG"},
                {"id": "101","sequence": "G"},
                {"id": "133","sequence": "GTCGATTGTCCAGCCAAGACG"},
                {"id": "17","sequence": "A"},
                {"id": "137","sequence": "GGGAAGGTCCA"},
                {"id": "154","sequence": "CAGT"},
                {"id": "99","sequence": "TCA"},
                {"id": "121","sequence": "T"},
                {"id": "166","sequence": "CCG"},
                {"id": "80","sequence": "GAGGCACCCCATGTTATATACGGCCCAAAGCTGGTAAAGCG"},
                {"id": "96","sequence": "GGAAA"},
                {"id": "51","sequence": "A"},
                {"id": "149","sequence": "AGCATT"},
                {"id": "143","sequence": "CGCCGTTGCGCAA"},
                {"id": "40","sequence": "CA"},
                {"id": "48","sequence": "A"},
                {"id": "113","sequence": "AGTAC"},
                {"id": "97","sequence": "GCT"},
                {"id": "165","sequence": "TAGAGT"},
                {"id": "142","sequence": "A"},
                {"id": "134","sequence": "TAAC"}
            ]})";

            bdsg::HashGraph graph;
            vg::io::json2graph(graph_json, &graph);

            IntegratedSnarlFinder snarl_finder(graph);
            SnarlDistanceIndex distance_index;
            fill_in_distance_index(&distance_index, &graph, &snarl_finder, 1);

            size_t fwd = distance_index.minimum_distance(103, false, 0, 154, true, 3, false, &graph);
            size_t rev = distance_index.minimum_distance(154, true, 3, 103, false, 0, false, &graph);

            // Forward direction is genuinely unreachable.
            REQUIRE(fwd == std::numeric_limits<size_t>::max());
            // Reverse direction is reachable
            REQUIRE(rev != std::numeric_limits<size_t>::max());
        }

        TEST_CASE( "Distance index hub labeling does not under-report reachable distances across multi-component chains",
                  "[snarl_distance][snarl_distance_hub_label_underreport]" ) {
            // Regression repro captured from the random hub-label fuzzer. In the dumped
            // graph, the oversized root snarl contains a multi-component (disconnected)
            // sibling chain. The hub-label self-distance must not fabricate a traversal
            // across that disconnected chain (which would over-report), nor over-suppress
            // a genuinely reachable self-distance (which would under-report). 145fd9 ->
            // 51rev0 is reachable at distance 174 (confirmed by Dijkstra).
            
            // Generated with:
            // vg view -j test/underreport_145_51.vg | jq '.' | perl -0777 -pe 's/([^}[,],?)\n *([^{ ])/\1\2/g'
            // TODO: This is still huge and should be shrunk, or we should
            // invent a distance-measuring CLI command to wite a CLI test with
            // a data file.
            std::string graph_json = R"({"edge": [
                {"from": "220","to": "262"},
                {"from": "220","to": "260"},
                {"from": "220","from_start": true,"to": "221"},
                {"from": "220","from_start": true,"to": "222","to_end": true},
                {"from": "234","from_start": true,"to": "278"},
                {"from": "215","from_start": true,"to": "217"},
                {"from": "219","to": "256"},
                {"from": "272","to": "273","to_end": true},
                {"from": "164","to": "223","to_end": true},
                {"from": "164","from_start": true,"to": "250","to_end": true},
                {"from": "164","from_start": true,"to": "282"},
                {"from": "115","to": "225"},
                {"from": "115","from_start": true,"to": "238"},
                {"from": "186","from_start": true,"to": "187"},
                {"from": "112","to": "194"},
                {"from": "112","to": "192"},
                {"from": "112","from_start": true,"to": "113","to_end": true},
                {"from": "153","to": "154"},
                {"from": "253","from_start": true,"to": "254","to_end": true},
                {"from": "90","to": "215","to_end": true},
                {"from": "90","from_start": true,"to": "155"},
                {"from": "168","from_start": true,"to": "189","to_end": true},
                {"from": "263","to": "264"},
                {"from": "263","from_start": true,"to": "267"},
                {"from": "104","to": "166","to_end": true},
                {"from": "104","to": "167"},
                {"from": "104","from_start": true,"to": "126"},
                {"from": "183","to": "184","to_end": true},
                {"from": "183","from_start": true,"to": "187"},
                {"from": "224","to": "225","to_end": true},
                {"from": "224","from_start": true,"to": "228"},
                {"from": "177","to": "275"},
                {"from": "177","to": "179"},
                {"from": "177","from_start": true,"to": "178"},
                {"from": "177","from_start": true,"to": "179","to_end": true},
                {"from": "179","to": "180"},
                {"from": "179","from_start": true,"to": "269","to_end": true},
                {"from": "12","to": "272"},
                {"from": "12","to": "270","to_end": true},
                {"from": "12","from_start": true,"to": "267","to_end": true},
                {"from": "12","from_start": true,"to": "271"},
                {"from": "75","to": "198"},
                {"from": "75","from_start": true,"to": "79"},
                {"from": "75","from_start": true,"to": "151","to_end": true},
                {"from": "264","to": "283"},
                {"from": "264","from_start": true,"to": "266","to_end": true},
                {"from": "41","to": "108"},
                {"from": "41","to": "106","to_end": true},
                {"from": "41","from_start": true,"to": "42","to_end": true},
                {"from": "43","to": "178","to_end": true},
                {"from": "43","to": "241"},
                {"from": "43","from_start": true,"to": "151","to_end": true},
                {"from": "43","from_start": true,"to": "79"},
                {"from": "126","to": "127"},
                {"from": "172","to": "181","to_end": true},
                {"from": "172","from_start": true,"to": "213"},
                {"from": "172","from_start": true,"to": "234","to_end": true},
                {"from": "108","to": "248","to_end": true},
                {"from": "108","to": "246"},
                {"from": "108","to": "268"},
                {"from": "156","from_start": true,"to": "215","to_end": true},
                {"from": "280","from_start": true,"to": "281","to_end": true},
                {"from": "280","from_start": true,"to": "282","to_end": true},
                {"from": "208","from_start": true,"to": "209","to_end": true},
                {"from": "124","to": "267","to_end": true},
                {"from": "124","from_start": true,"to": "250","to_end": true},
                {"from": "124","from_start": true,"to": "249","to_end": true},
                {"from": "26","to": "142"},
                {"from": "26","from_start": true,"to": "65"},
                {"from": "261","to": "262","to_end": true},
                {"from": "144","to": "145","to_end": true},
                {"from": "127","to": "201","to_end": true},
                {"from": "127","to": "168","to_end": true},
                {"from": "127","from_start": true,"to": "128","to_end": true},
                {"from": "100","to": "156"},
                {"from": "100","to": "187","to_end": true},
                {"from": "100","from_start": true,"to": "197"},
                {"from": "100","from_start": true,"to": "195"},
                {"from": "257","to": "258"},
                {"from": "79","to": "245"},
                {"from": "230","from_start": true,"to": "273"},
                {"from": "195","to": "196"},
                {"from": "195","from_start": true,"to": "218","to_end": true},
                {"from": "278","to": "279","to_end": true},
                {"from": "187","to": "246"},
                {"from": "213","to": "256"},
                {"from": "213","to": "219"},
                {"from": "135","from_start": true,"to": "137"},
                {"from": "135","from_start": true,"to": "188"},
                {"from": "227","from_start": true,"to": "228"},
                {"from": "138","to": "246"},
                {"from": "138","from_start": true,"to": "243"},
                {"from": "138","from_start": true,"to": "180","to_end": true},
                {"from": "222","to": "223"},
                {"from": "222","from_start": true,"to": "262"},
                {"from": "109","to": "113","to_end": true},
                {"from": "109","from_start": true,"to": "194"},
                {"from": "276","from_start": true,"to": "277","to_end": true},
                {"from": "249","from_start": true,"to": "251"},
                {"from": "247","to": "248"},
                {"from": "241","to": "274","to_end": true},
                {"from": "241","to": "276","to_end": true},
                {"from": "170","to": "235","to_end": true},
                {"from": "170","to": "233","to_end": true},
                {"from": "170","from_start": true,"to": "234","to_end": true},
                {"from": "238","to": "239"},
                {"from": "250","from_start": true,"to": "251"},
                {"from": "78","to": "79","to_end": true},
                {"from": "78","to": "80"},
                {"from": "78","from_start": true,"to": "198"},
                {"from": "133","to": "209"},
                {"from": "133","from_start": true,"to": "144"},
                {"from": "258","to": "280","to_end": true},
                {"from": "258","from_start": true,"to": "279"},
                {"from": "184","to": "186","to_end": true},
                {"from": "252","to": "254","to_end": true},
                {"from": "137","to": "188"},
                {"from": "137","from_start": true,"to": "254"},
                {"from": "154","to": "159"},
                {"from": "154","to": "184"},
                {"from": "201","to": "284"},
                {"from": "201","from_start": true,"to": "202","to_end": true},
                {"from": "201","from_start": true,"to": "232"},
                {"from": "237","to": "238","to_end": true},
                {"from": "206","to": "240","to_end": true},
                {"from": "206","from_start": true,"to": "207","to_end": true},
                {"from": "206","from_start": true,"to": "209","to_end": true},
                {"from": "281","to": "283","to_end": true},
                {"from": "270","from_start": true,"to": "271","to_end": true},
                {"from": "231","from_start": true,"to": "232","to_end": true},
                {"from": "245","to": "246","to_end": true},
                {"from": "142","to": "143"},
                {"from": "142","to": "145","to_end": true},
                {"from": "269","to": "275"},
                {"from": "268","to": "277"},
                {"from": "268","from_start": true,"to": "269"},
                {"from": "117","to": "207"},
                {"from": "117","to": "238"},
                {"from": "117","from_start": true,"to": "225"},
                {"from": "197","to": "198","to_end": true},
                {"from": "145","from_start": true,"to": "233","to_end": true},
                {"from": "145","from_start": true,"to": "278","to_end": true},
                {"from": "282","to": "283","to_end": true},
                {"from": "233","to": "279","to_end": true},
                {"from": "233","from_start": true,"to": "234"},
                {"from": "233","from_start": true,"to": "235"},
                {"from": "196","from_start": true,"to": "197","to_end": true},
                {"from": "275","to": "277","to_end": true},
                {"from": "151","from_start": true,"to": "153"},
                {"from": "151","from_start": true,"to": "154"},
                {"from": "239","from_start": true,"to": "240"},
                {"from": "54","to": "281"},
                {"from": "54","to": "259"},
                {"from": "54","from_start": true,"to": "261"},
                {"from": "191","from_start": true,"to": "202"},
                {"from": "150","to": "270","to_end": true},
                {"from": "256","to": "279"},
                {"from": "188","to": "189"},
                {"from": "188","to": "191"},
                {"from": "235","from_start": true,"to": "278"},
                {"from": "204","to": "237"},
                {"from": "203","from_start": true,"to": "237"},
                {"from": "76","to": "138","to_end": true},
                {"from": "76","to": "187","to_end": true},
                {"from": "76","to": "155","to_end": true},
                {"from": "76","from_start": true,"to": "78"},
                {"from": "232","to": "273"},
                {"from": "232","from_start": true,"to": "253","to_end": true},
                {"from": "232","from_start": true,"to": "252"},
                {"from": "243","to": "276","to_end": true},
                {"from": "243","from_start": true,"to": "247"},
                {"from": "194","to": "285","to_end": true},
                {"from": "167","to": "168"},
                {"from": "167","from_start": true,"to": "191","to_end": true},
                {"from": "42","to": "108"},
                {"from": "42","from_start": true,"to": "204"},
                {"from": "42","from_start": true,"to": "268","to_end": true},
                {"from": "42","from_start": true,"to": "203","to_end": true},
                {"from": "132","to": "133","to_end": true},
                {"from": "132","from_start": true,"to": "209"},
                {"from": "202","to": "253","to_end": true},
                {"from": "16","to": "135","to_end": true},
                {"from": "16","from_start": true,"to": "102"},
                {"from": "180","to": "247"},
                {"from": "160","to": "196","to_end": true},
                {"from": "266","from_start": true,"to": "267"},
                {"from": "217","to": "218"},
                {"from": "146","to": "251","to_end": true},
                {"from": "146","from_start": true,"to": "150"},
                {"from": "106","from_start": true,"to": "248","to_end": true},
                {"from": "29","to": "65"},
                {"from": "29","from_start": true,"to": "142"},
                {"from": "212","to": "256"},
                {"from": "212","from_start": true,"to": "213","to_end": true},
                {"from": "225","to": "227","to_end": true},
                {"from": "228","to": "239","to_end": true},
                {"from": "102","to": "231","to_end": true},
                {"from": "102","to": "126"},
                {"from": "102","from_start": true,"to": "135","to_end": true},
                {"from": "128","to": "284","to_end": true},
                {"from": "128","from_start": true,"to": "201","to_end": true},
                {"from": "128","from_start": true,"to": "168","to_end": true},
                {"from": "159","to": "160","to_end": true},
                {"from": "159","from_start": true,"to": "196","to_end": true},
                {"from": "259","to": "260","to_end": true},
                {"from": "259","to": "262","to_end": true},
                {"from": "192","to": "285","to_end": true},
                {"from": "223","to": "280","to_end": true},
                {"from": "221","to": "257"},
                {"from": "221","from_start": true,"to": "223"},
                {"from": "271","to": "272","to_end": true},
                {"from": "175","to": "208","to_end": true},
                {"from": "175","to": "206","to_end": true},
                {"from": "175","from_start": true,"to": "228","to_end": true},
                {"from": "166","to": "191","to_end": true},
                {"from": "166","from_start": true,"to": "189","to_end": true},
                {"from": "214","to": "215"},
                {"from": "214","from_start": true,"to": "218"},
                {"from": "178","from_start": true,"to": "180"},
                {"from": "80","to": "241"},
                {"from": "80","to": "178","to_end": true},
                {"from": "80","from_start": true,"to": "245"},
                {"from": "96","to": "133"},
                {"from": "96","from_start": true,"to": "144"},
                {"from": "51","to": "281"},
                {"from": "51","from_start": true,"to": "261"},
                {"from": "274","from_start": true,"to": "275","to_end": true},
                {"from": "274","from_start": true,"to": "276"},
                {"from": "149","to": "150"},
                {"from": "149","from_start": true,"to": "251","to_end": true},
                {"from": "149","from_start": true,"to": "283"},
                {"from": "246","to": "247","to_end": true},
                {"from": "155","to": "156","to_end": true},
                {"from": "155","from_start": true,"to": "160"},
                {"from": "181","to": "221","to_end": true},
                {"from": "181","from_start": true,"to": "259"},
                {"from": "181","from_start": true,"to": "281"},
                {"from": "143","to": "175"},
                {"from": "65","to": "117"},
                {"from": "284","from_start": true,"to": "285"},
                {"from": "134","to": "135"},
                {"from": "134","to": "254"},
                {"from": "134","to": "137","to_end": true},
                {"from": "134","from_start": true,"to": "230","to_end": true},
                {"from": "134","from_start": true,"to": "137","to_end": true}
              ],"node": [
                {"id": "220","sequence": "TGC"},
                {"id": "234","sequence": "TTGGCCCTTAAC"},
                {"id": "215","sequence": "A"},
                {"id": "219","sequence": "G"},
                {"id": "272","sequence": "AGGCAGCCGTTCTTGATGTGCTTACCTTTCAGCTA"},
                {"id": "251","sequence": "GCGAGGCCCTCTTAT"},
                {"id": "164","sequence": "CCGAG"},
                {"id": "115","sequence": "CGTTCGAG"},
                {"id": "186","sequence": "A"},
                {"id": "112","sequence": "C"},
                {"id": "153","sequence": "T"},
                {"id": "253","sequence": "G"},
                {"id": "267","sequence": "TTGAA"},
                {"id": "90","sequence": "TGAGAAATG"},
                {"id": "168","sequence": "C"},
                {"id": "207","sequence": "AACGACC"},
                {"id": "263","sequence": "T"},
                {"id": "104","sequence": "GTG"},
                {"id": "183","sequence": "G"},
                {"id": "224","sequence": "T"},
                {"id": "177","sequence": "GGGCGTGAAATG"},
                {"id": "179","sequence": "ATAATTGCATT"},
                {"id": "12","sequence": "TGTCTAGTCAAT"},
                {"id": "75","sequence": "AA"},
                {"id": "264","sequence": "TGAGGTTTAGCCA"},
                {"id": "41","sequence": "G"},
                {"id": "43","sequence": "ACG"},
                {"id": "126","sequence": "TCACA"},
                {"id": "172","sequence": "CTGGATGGGCG"},
                {"id": "108","sequence": "T"},
                {"id": "156","sequence": "CAGGTC"},
                {"id": "280","sequence": "ATATACGTGT"},
                {"id": "208","sequence": "GGCCATCCAG"},
                {"id": "124","sequence": "GTA"},
                {"id": "26","sequence": "G"},
                {"id": "261","sequence": "C"},
                {"id": "144","sequence": "CTGGCCGCCCTAA"},
                {"id": "127","sequence": "GGGA"},
                {"id": "100","sequence": "AGTA"},
                {"id": "273","sequence": "AGGGACAG"},
                {"id": "257","sequence": "C"},
                {"id": "79","sequence": "C"},
                {"id": "230","sequence": "ATCTAA"},
                {"id": "279","sequence": "CA"},
                {"id": "195","sequence": "GGG"},
                {"id": "278","sequence": "CTAG"},
                {"id": "187","sequence": "AGTGTTACAGG"},
                {"id": "213","sequence": "AG"},
                {"id": "135","sequence": "GTCTAGGGACATC"},
                {"id": "189","sequence": "G"},
                {"id": "227","sequence": "A"},
                {"id": "138","sequence": "CCCT"},
                {"id": "222","sequence": "CACCCCTCTT"},
                {"id": "109","sequence": "C"},
                {"id": "276","sequence": "AAT"},
                {"id": "249","sequence": "T"},
                {"id": "247","sequence": "TCCTCA"},
                {"id": "241","sequence": "CAG"},
                {"id": "170","sequence": "TCTTGAGCAGGCAGAA"},
                {"id": "209","sequence": "CGAA"},
                {"id": "238","sequence": "CATGGTGCCTG"},
                {"id": "250","sequence": "C"},
                {"id": "78","sequence": "AGACGTTTG"},
                {"id": "260","sequence": "TCA"},
                {"id": "133","sequence": "G"},
                {"id": "258","sequence": "CCG"},
                {"id": "184","sequence": "TCGGTGGA"},
                {"id": "252","sequence": "T"},
                {"id": "137","sequence": "ACCGATG"},
                {"id": "154","sequence": "GAATA"},
                {"id": "201","sequence": "TACGCT"},
                {"id": "237","sequence": "TACCTCGCAA"},
                {"id": "206","sequence": "TGCAAA"},
                {"id": "281","sequence": "T"},
                {"id": "270","sequence": "CGCCGGCGCCTACTCGCA"},
                {"id": "113","sequence": "TCATCTGGCACAAAAGAGAGA"},
                {"id": "231","sequence": "AATTTGT"},
                {"id": "245","sequence": "TTGGT"},
                {"id": "254","sequence": "T"},
                {"id": "283","sequence": "CC"},
                {"id": "142","sequence": "GT"},
                {"id": "269","sequence": "C"},
                {"id": "268","sequence": "GT"},
                {"id": "117","sequence": "AAT"},
                {"id": "197","sequence": "ATTAC"},
                {"id": "145","sequence": "AGGCAACTAGTCTCAT"},
                {"id": "282","sequence": "CTCAATGAATATGTCGTC"},
                {"id": "233","sequence": "ATTTA"},
                {"id": "196","sequence": "TGATGCAT"},
                {"id": "262","sequence": "CCA"},
                {"id": "275","sequence": "GC"},
                {"id": "151","sequence": "GG"},
                {"id": "239","sequence": "GAAGGATGC"},
                {"id": "54","sequence": "T"},
                {"id": "191","sequence": "T"},
                {"id": "150","sequence": "T"},
                {"id": "218","sequence": "AACCCGC"},
                {"id": "256","sequence": "GGACTTCGG"},
                {"id": "277","sequence": "TTATC"},
                {"id": "188","sequence": "AACGCCGTC"},
                {"id": "235","sequence": "CCACA"},
                {"id": "204","sequence": "G"},
                {"id": "203","sequence": "T"},
                {"id": "76","sequence": "TCGAGTC"},
                {"id": "232","sequence": "TATT"},
                {"id": "243","sequence": "G"},
                {"id": "194","sequence": "A"},
                {"id": "240","sequence": "CGAGCC"},
                {"id": "167","sequence": "CCAACTATGTTAG"},
                {"id": "42","sequence": "CCCT"},
                {"id": "248","sequence": "GCAACATTTCGCCATTAT"},
                {"id": "132","sequence": "A"},
                {"id": "202","sequence": "CGAGAATCCGTGGAAGG"},
                {"id": "16","sequence": "C"},
                {"id": "180","sequence": "A"},
                {"id": "160","sequence": "TGAT"},
                {"id": "266","sequence": "A"},
                {"id": "217","sequence": "G"},
                {"id": "146","sequence": "A"},
                {"id": "106","sequence": "C"},
                {"id": "29","sequence": "C"},
                {"id": "212","sequence": "A"},
                {"id": "225","sequence": "GATA"},
                {"id": "228","sequence": "ATCTT"},
                {"id": "102","sequence": "TACCCT"},
                {"id": "128","sequence": "A"},
                {"id": "159","sequence": "C"},
                {"id": "259","sequence": "TTTAATACG"},
                {"id": "192","sequence": "C"},
                {"id": "223","sequence": "A"},
                {"id": "221","sequence": "TTGCGGGCAAA"},
                {"id": "285","sequence": "TTATCA"},
                {"id": "271","sequence": "CGGT"},
                {"id": "175","sequence": "ATTTGCAAGACG"},
                {"id": "198","sequence": "GGCA"},
                {"id": "166","sequence": "G"},
                {"id": "214","sequence": "C"},
                {"id": "178","sequence": "TCT"},
                {"id": "80","sequence": "CACCG"},
                {"id": "96","sequence": "T"},
                {"id": "51","sequence": "A"},
                {"id": "274","sequence": "CGTCTGCCT"},
                {"id": "149","sequence": "T"},
                {"id": "246","sequence": "T"},
                {"id": "155","sequence": "AGGCTGTAAT"},
                {"id": "181","sequence": "GAA"},
                {"id": "143","sequence": "CAG"},
                {"id": "65","sequence": "TGCAA"},
                {"id": "284","sequence": "TGTGT"},
                {"id": "134","sequence": "GTGGATTGGC"}
            ]})";

            bdsg::HashGraph graph;
            vg::io::json2graph(graph_json, &graph);

            IntegratedSnarlFinder snarl_finder(graph);
            SnarlDistanceIndex distance_index;
            fill_in_distance_index(&distance_index, &graph, &snarl_finder, 1);

            size_t d = distance_index.minimum_distance(145, false, 9, 51, true, 0, false, &graph);
            REQUIRE(d == 174);
        }

        TEST_CASE( "Distance index hub labeling matches Dijkstra on random graphs",
                  "[snarl_distance][snarl_distance_random_hub_labels]" ) {

            // Force hub labeling on essentially every snarl by pinning size_limit
            // to 1, and bias graphs toward snarlier topologies so the hub-label
            // path actually has interior nodes to label.

            std::default_random_engine generator(test_seed_source());

            for (size_t repeat = 0; repeat < 1000; repeat++) {

                std::uniform_int_distribution<size_t> bases_dist(200, 1500);
                size_t bases = bases_dist(generator);
                std::uniform_int_distribution<size_t> variant_bases_dist(1, bases/15);
                size_t variant_bases = variant_bases_dist(generator);
                std::uniform_int_distribution<size_t> variant_count_dist(bases/15, bases/8);
                size_t variant_count = variant_count_dist(generator);

                std::uniform_real_distribution<double> flip_dist(0.0, 1.0);
                double node_flip_fraction = flip_dist(generator);
                double chain_flip_fraction = flip_dist(generator);

                // Anything > 1 trips the populate_hub_labeling branch.
                const size_t size_limit = 1;

#ifdef debug
                cerr << repeat << ": Do graph of " << bases << " bp with ~" << variant_bases << " bp large variant length and " << variant_count << " events with " << node_flip_fraction << " nodes flipped and " << chain_flip_fraction << " of chains flipped, with size limit " << size_limit << endl;
#endif

                // Generate a base graph
                VG base_graph;
                random_graph(bases, variant_bases, variant_count, &base_graph);

                // Flip some fraction of the nodes to their local reverse orientation
                bdsg::HashGraph graph = randomly_flipped_nodes(base_graph, node_flip_fraction, generator);

                // Find snarls
                IntegratedSnarlFinder base_finder(graph);

                // Flip some fraction of the chains to their opposite orientation.
                SnarlDecompositionFuzzer finder(&graph, &base_finder, chain_flip_fraction, generator);

                // Build the index
                SnarlDistanceIndex distance_index;
                fill_in_distance_index(&distance_index, &graph, &finder, size_limit);

                //Make sure that the distance index found all the nodes
                for (id_t id = graph.min_node_id() ; id <= graph.max_node_id() ; id++) {
                    if (graph.has_node(id)) {
                        handle_t handle = graph.get_handle(id);
                        REQUIRE(graph.get_length(handle) ==
                                distance_index.node_length(distance_index.get_net(handle, &graph)));
                    }
                }

                for (size_t repeat_positions = 0 ; repeat_positions < 500 ; repeat_positions++) {
                    //Pick random pairs of positions and find the distance between them
                    id_t node_id1 = 0;
                    id_t node_id2 = 0;
                    uniform_int_distribution<int> random_node_ids(graph.min_node_id(),graph.max_node_id());
                    default_random_engine generator(test_seed_source());
                    while (node_id1 == 0) {
                        id_t new_id = random_node_ids(generator);
                        if (graph.has_node(new_id)) {
                            node_id1 = new_id;
                        }
                    }
                    while (node_id2 == 0) {
                        id_t new_id = random_node_ids(generator);
                        if (graph.has_node(new_id)) {
                            node_id2 = new_id;
                        }
                    }

                    REQUIRE(graph.has_node(node_id1));
                    REQUIRE(graph.has_node(node_id2));


                    offset_t offset1 = uniform_int_distribution<int>(0,graph.get_length(graph.get_handle(node_id1)) - 1)(generator);
                    offset_t offset2 = uniform_int_distribution<int>(0,graph.get_length(graph.get_handle(node_id2)) - 1)(generator);
                    bool rev1 = uniform_int_distribution<int>(0,1)(generator) == 0;
                    bool rev2 = uniform_int_distribution<int>(0,1)(generator) == 0;


                    handle_t handle1 = graph.get_handle(node_id1, rev1);
                    handle_t handle2 = graph.get_handle(node_id2, rev2);


                    //Find actual distance
                    size_t dijkstra_distance = std::numeric_limits<size_t>::max();
                    if (node_id1 == node_id2 && offset1 <= offset2 && rev1 == rev2) {
                        dijkstra_distance = offset2 - offset1;

                        pair<vector<tuple<net_handle_t, int32_t, int32_t>>,vector<tuple<net_handle_t, int32_t, int32_t>>> traceback;
                        size_t snarl_distance = distance_index.minimum_distance(node_id1, rev1, offset1, node_id2, rev2, offset2, false, &graph, &traceback);
                        size_t max_distance = distance_index.maximum_distance(node_id1, rev1, offset1, node_id2, rev2, offset2);
                        if (snarl_distance != dijkstra_distance){
                            cerr << "Failed random hub-label test" << endl;
                            cerr << "Snarl size limit: " << size_limit << endl;
                            cerr << node_id1 << " " << (rev1 ? "rev" : "fd") << offset1 << " -> " << node_id2 <<  (rev2 ? "rev" : "fd") << offset2 << endl;
                            cerr << "guessed: " << snarl_distance << " actual: " << dijkstra_distance << endl;
                            cerr << "serializing graph to test_graph.vg" << endl;
                            vg::io::save_handle_graph(&graph, "test_graph.vg");
                            REQUIRE(false);
                        }
                        if (max_distance < snarl_distance){
                            cerr << "Failed random hub-label test" << endl;
                            cerr << node_id1 << " " << (rev1 ? "rev" : "fd") << offset1 << " -> " << node_id2 <<  (rev2 ? "rev" : "fd") << offset2 << endl;
                            cerr << "minimum: " << snarl_distance << " maximum: " << max_distance << endl;
                            cerr << "serializing graph to test_graph.vg" << endl;
                            vg::io::save_handle_graph(&graph, "test_graph.vg");
                            REQUIRE(false);
                        }
                        REQUIRE((snarl_distance >= dijkstra_distance || snarl_distance == std::numeric_limits<size_t>::max()));
                        if (!traceback.first.empty() && ! traceback.second.empty()) {
                            size_t traceback_distance = 0;
                            for (auto x : traceback.first){
                                if (std::get<1>(x) != std::numeric_limits<int32_t>::max() && std::get<1>(x) != std::numeric_limits<int32_t>::min()) {
                                    traceback_distance += std::abs(std::get<1>(x));
                                } else if (std::get<2>(x) != std::numeric_limits<int32_t>::max() && std::get<2>(x) != std::numeric_limits<int32_t>::min()){
                                    traceback_distance += std::abs(std::get<2>(x));
                                }
                            }
                            for (size_t i = 0 ; i < traceback.second.size()-1 ; i++) {
                                auto x = traceback.second[i];

                                if (std::get<1>(x) != std::numeric_limits<int32_t>::max() && std::get<1>(x) != std::numeric_limits<int32_t>::min()) {
                                    traceback_distance += std::abs(std::get<1>(x));
                                } else if (std::get<2>(x) != std::numeric_limits<int32_t>::max() && std::get<2>(x) != std::numeric_limits<int32_t>::min()){
                                    traceback_distance += std::abs(std::get<2>(x));
                                }
                            }
                            REQUIRE(snarl_distance == traceback_distance);
                        } else {
                            REQUIRE(snarl_distance == std::numeric_limits<size_t>::max());
                        }

                    } else if (node_id1 == node_id2 ) {
                        //TOOD: The dijkstra algorithm won't visit the start node twice
                    } else {
                        bool first = true;
                        handlegraph::algorithms::dijkstra(&graph, handle1, [&](const handle_t& reached, size_t distance) {
                            if (reached == handle2 && ! first) {
                                dijkstra_distance = distance;
                                dijkstra_distance += graph.get_length(graph.get_handle(node_id1)) - offset1;
                                dijkstra_distance += offset2;
                                return false;
                            }
                            first = false;
                            return true;
                        }
                        , false);

                        size_t snarl_distance = distance_index.minimum_distance(node_id1, rev1, offset1, node_id2, rev2, offset2, false, &graph);
                        if (snarl_distance != dijkstra_distance){
                            cerr << "Failed random hub-label test" << endl;
                            cerr << "Snarl size limit: " << size_limit << endl;
                            cerr << node_id1 << " " << (rev1 ? "rev" : "fd") << offset1 << " -> " << node_id2 <<  (rev2 ? "rev" : "fd") << offset2 << endl;
                            cerr << "guessed: " << snarl_distance << " actual: " << dijkstra_distance << endl;
                            cerr << "serializing graph to test_graph.vg" << endl;
                            vg::io::save_handle_graph(&graph, "test_graph.vg");
                            REQUIRE(false);
                        }
                        REQUIRE((snarl_distance >= dijkstra_distance || snarl_distance == std::numeric_limits<size_t>::max()));
                    }
                }
            }
        }

        //TEST_CASE("Failed unit test", "[failed]") {
        //    //Load failed random graph
        //    ifstream vg_stream("test_graph.hg");
        //    VG graph(vg_stream);
        //    vg_stream.close();
        //    IntegratedSnarlFinder snarl_finder(graph); 
        //    SnarlDistanceIndex distance_index;
        //    fill_in_distance_index(&distance_index, &graph, &snarl_finder);

        //    id_t node_id1 = 42; bool rev1 = false ;
        //    id_t node_id2 = 36; bool rev2 = false ;
        //    handle_t handle1 = graph.get_handle(node_id1, rev1);
        //    handle_t handle2 = graph.get_handle(node_id2, rev2);
        //            distance_index.for_each_handle_in_shortest_path(node_id1, rev1, node_id2, rev2, &graph, [&](const handlegraph::handle_t handle, size_t distance) {
        //                cerr << "Traversing node " << graph.get_id(handle) << (graph.get_is_reverse(handle) ? " rev" : " fd") << " with distance " << distance << endl; 
        //                cerr << "\twith length " << graph.get_length(handle) << endl;
        //                path.emplace_back(handle, distance);
        //                return true;
        //            });
        //}
        
        TEST_CASE( "Distance index can query a troublesome oversized snarl",
                  "[snarl_distance]" ) {

            std::string graph_json = R"({
                "node": [
                    {"id": "19","sequence": "A"},
                    {"id": "20","sequence": "A"},
                    {"id": "21","sequence": "A"},
                    {"id": "22","sequence": "A"},
                    {"id": "23","sequence": "A"} 
                ], "edge": [
                    {"from": "19","to": "20"},
                    {"from": "19","to": "22"},
                    {"from": "20","to": "21"},
                    {"from": "20","to": "23"},
                    {"from": "21","to": "22"}, 
                    {"from": "22","to": "23"}
                ]
            })";

            bdsg::HashGraph graph;
            vg::io::json2graph(graph_json, &graph);

            IntegratedSnarlFinder snarl_finder(graph); 
            SnarlDistanceIndex distance_index;
            fill_in_distance_index(&distance_index, &graph, &snarl_finder, 2);

            id_t node_id1 = 19; bool rev1 = false ; size_t offset1 = 0;
            id_t node_id2 = 23; bool rev2 = false ; size_t offset2 = 0;
            handle_t handle1 = graph.get_handle(node_id1, rev1);
            handle_t handle2 = graph.get_handle(node_id2, rev2);

            //Find actual distance
            size_t dijkstra_distance = std::numeric_limits<size_t>::max();
            handlegraph::algorithms::dijkstra(&graph, handle1, [&](const handle_t& reached, size_t distance) {
                if (reached == handle2) {
                    dijkstra_distance = distance;
                    dijkstra_distance += graph.get_length(graph.get_handle(node_id1)) - offset1;
                    dijkstra_distance += offset2;
                    return false;
                }
                return true;
            }
            , false);

            REQUIRE(distance_index.minimum_distance(node_id1, rev1, offset1, node_id2, rev2, offset2, false, &graph) == dijkstra_distance);
        }

        TEST_CASE( "Distance index can query out of a SNP with a reversing allele as an oversided snarl",
                  "[snarl_distance]" ) {
            
            // This is a snarl from 1 to 2, where 4 nand 5 are a SNP, and 3
            // lets you double back to the start
            std::string graph_json = R"({
                "node": [
                    {"id": "1","sequence": "AAAAA"},
                    {"id": "2","sequence": "AAAAA"},
                    {"id": "3","sequence": "A"},
                    {"id": "4","sequence": "A"},
                    {"id": "5","sequence": "A"} 
                ], "edge": [
                    {"from": "1","to": "3"},
                    {"from": "1","to": "4"},
                    {"from": "1","to": "5"},
                    {"from": "3","to": "1", "to_end": true},
                    {"from": "4","to": "2"}, 
                    {"from": "5","to": "2"}
                ]
            })";

            bdsg::HashGraph graph;
            vg::io::json2graph(graph_json, &graph);

            IntegratedSnarlFinder snarl_finder(graph); 
            SnarlDistanceIndex distance_index;
            fill_in_distance_index(&distance_index, &graph, &snarl_finder, 2);
            
            // We want to be able to get out of the snarl from node 4, which we definitely can.
            id_t node_id1 = 4; bool rev1 = false ; size_t offset1 = 1;
            id_t node_id2 = 2; bool rev2 = false ; size_t offset2 = 0;
            handle_t handle1 = graph.get_handle(node_id1, rev1);
            handle_t handle2 = graph.get_handle(node_id2, rev2);

            //Find actual distance
            size_t true_distance = 0;

            REQUIRE(distance_index.minimum_distance(node_id1, rev1, offset1, node_id2, rev2, offset2, false, &graph) == true_distance);

            // And out of the snarl to the left from 3 reverse to 1 reverse should also be 0
            node_id1 = 3; rev1 = true; offset1 = 1;
            node_id2 = 1; rev2 = true; offset2 = 0;
            true_distance = 0;
            REQUIRE(distance_index.minimum_distance(node_id1, rev1, offset1, node_id2, rev2, offset2, false, &graph) == true_distance);

        }

        TEST_CASE( "Distance index can query within a fiddly snarl",
                  "[snarl_distance]" ) {
            
            std::string graph_json = R"({"edge": [{"from": "1", "to": "3"}, {"from": "1", "to": "3", "to_end": true}, {"from": "1", "to": "4"}, {"from": "1", "to": "5"}, {"from": "4", "to": "5", "to_end": true}, {"from": "2", "from_start": true, "to": "4", "to_end": true}], "node": [{"id": "5", "sequence": "A"}, {"id": "1", "sequence": "AAAAA"}, {"id": "4", "sequence": "A"}, {"id": "2", "sequence": "AAAAA"}, {"id": "3", "sequence": "A"}]})";

            bdsg::HashGraph graph;
            vg::io::json2graph(graph_json, &graph);

            IntegratedSnarlFinder snarl_finder(graph); 
            SnarlDistanceIndex distance_index;
            fill_in_distance_index(&distance_index, &graph, &snarl_finder, 2);
            
            id_t node_id1 = 4; bool rev1 = false ; size_t offset1 = 1;
            id_t node_id2 = 5; bool rev2 = true ; size_t offset2 = 0;
            handle_t handle1 = graph.get_handle(node_id1, rev1);
            handle_t handle2 = graph.get_handle(node_id2, rev2);

            //Find actual distance
            size_t true_distance = 0;

            REQUIRE(distance_index.minimum_distance(node_id1, rev1, offset1, node_id2, rev2, offset2, false, &graph) == true_distance);
        }

        TEST_CASE( "Distance index can query into a child snarl in reverse",
                  "[snarl_distance]" ) {
            
            std::string graph_json = R"({"node":[{"id":"79","sequence":"A"},{"id":"16","sequence":"A"},{"id":"60","sequence":"A"},{"id":"37","sequence":"A"},{"id":"40","sequence":"A"},{"id":"53","sequence":"A"},{"id":"59","sequence":"A"},{"id":"63","sequence":"A"},{"id":"18","sequence":"A"},{"id":"38","sequence":"A"},{"id":"62","sequence":"A"}],"edge":[{"from":"16","to":"53"},{"from":"16","from_start":true,"to":"79","to_end":true},{"from":"60","to":"62"},{"from":"60","from_start":true,"to":"79","to_end":true},{"from":"37","from_start":true,"to":"63","to_end":true},{"from":"37","from_start":true,"to":"40"},{"from":"53","to":"60"},{"from":"59","to":"63"},{"from":"59","from_start":true,"to":"60","to_end":true},{"from":"18","to":"53"},{"from":"18","to":"38"},{"from":"18","from_start":true,"to":"79","to_end":true},{"from":"18","from_start":true,"to":"37","to_end":true},{"from":"38","to":"63","to_end":true},{"from":"38","to":"40"},{"from":"62","to":"63"}]})";

            bdsg::HashGraph graph;
            vg::io::json2graph(graph_json, &graph);

            IntegratedSnarlFinder snarl_finder(graph); 
            SnarlDistanceIndex distance_index;
            fill_in_distance_index(&distance_index, &graph, &snarl_finder, 2);
            
            id_t node_id1 = 16; bool rev1 = false ; size_t offset1 = 1;
            id_t node_id2 = 62; bool rev2 = true ; size_t offset2 = 0;
            handle_t handle1 = graph.get_handle(node_id1, rev1);
            handle_t handle2 = graph.get_handle(node_id2, rev2);

            //Find actual distance
            size_t dijkstra_distance = std::numeric_limits<size_t>::max();
            handlegraph::algorithms::dijkstra(&graph, handle1, [&](const handle_t& reached, size_t distance) {
                if (reached == handle2) {
                    dijkstra_distance = distance;
                    dijkstra_distance += graph.get_length(graph.get_handle(node_id1)) - offset1;
                    dijkstra_distance += offset2;
                    return false;
                }
                return true;
            }
            , false);

            size_t index_distance = distance_index.minimum_distance(node_id1, rev1, offset1, node_id2, rev2, offset2, false, &graph);

            REQUIRE(index_distance == dijkstra_distance);
        }


        TEST_CASE( "Distance index can query all possible 3-node-with-legs snarls",
                 "[snarl_distance]" ) {

            // We're going to generate all possible snarls you can get by
            // starting with the boundary nodes, taking up to 3 nodes and
            // connecting them, one nodeside at a time, onto the existing
            // nodes.
            //
            // Combinatorics says this is a manageable number; each nodeside
            // picks from one of the previous nodesides and attaches to it.
            
            /// Call the callback with each possible combination of choices of
            /// previous items.
            ///
            /// start_size is the number of items present before we start
            /// making choices; the first entry can choose from start_size
            /// items.
            /// 
            /// end_size is the total number of items to think about, including
            /// those in start_size.
            /// 
            /// Calls the callback with all possible vectors of length
            /// (end_size - start_size) matching these constraints.
            auto for_all_choice_combinations = [](size_t start_size, size_t end_size, const std::function<void(const std::vector<size_t>&)>& callback) { 

                std::vector<size_t> choices(end_size - start_size, 0);
                while (true) {
#ifdef debug
                    std::cerr << "Consider combination:";
                    for (auto& item : choices) {
                        std::cerr << " " << item;
                    }
                    std::cerr << std::endl;
#endif
                    callback(choices);
                    choices.back()++;
                    for (size_t i = end_size - 1; i >= start_size; i--) {
                        if (choices.at(i - start_size) >= i) {
                            // We've reached the point where we want to pick from a
                            // choice not available at this point.
                            // At i=2 we can choose between 0 and 1, so we carry at i.
                            if (i == start_size) {
                                // We've counted all possibilities
                                return;
                            } else {
                                // Carry and reset to 0.
                                choices.at(i - start_size - 1)++;
                                choices.at(i - start_size) = 0;
                            }
                        } else {
                            // No more carrying to do
                            break;
                        }
                    }
                }
            };
            
            // How big should a snarl be allowed to be before being oversized?
            size_t size_limit = 2;
            // How many content nodes should be inside the snarl?
            const size_t MAX_NODES = 3;
            // How many node sides do we need to worry about, including the boundary sentinels?
            size_t max_node_sides = MAX_NODES * 2 + 2;
            for_all_choice_combinations(2, max_node_sides, [&](const std::vector<size_t>& choices) {
                // Build the choices into a graph.

                bdsg::HashGraph graph;
                // Make the bounding nodes heavy so they are likely to root the snarl
                handle_t start_node = graph.create_handle("AAAAA");
                handle_t end_node = graph.create_handle("AAAAA");

                std::vector<handle_t> connect_to;
                connect_to.reserve(max_node_sides);
                // Choice 0 is start node, arriving reading out
                connect_to.push_back(graph.flip(start_node));
                // Choice 1 is end node reading out
                connect_to.push_back(end_node);

                for (size_t i = 0; i < choices.size(); i += 2) {
                    // Make a node
                    handle_t new_node = graph.create_handle("A");
                    // Make sure to remember it so it can choose itself
                    connect_to.push_back(new_node);
                    connect_to.push_back(graph.flip(new_node));
                    // Connect its left and right to each pair of choices.
                    graph.create_edge(graph.flip(new_node), connect_to.at(choices.at(i)));
                    graph.create_edge(new_node, connect_to.at(choices.at(i + 1)));
                }

                // TODO: It might be more efficient to un-build the things that
                // change between graphs instead of rebuilding from scratch for
                // every case.
                
                // Skip graphs where the choices mean the graph isn't actually
                // connected, because then it can't be recognized as a snarl
                // probably.
                std::vector<std::unordered_set<nid_t>> components = handlegraph::algorithms::weakly_connected_components(&graph);
                if (components.size() > 1) {
                    return;
                }

                // Now index the graph for query
                IntegratedSnarlFinder finder(graph); 
                SnarlDistanceIndex distance_index;
                fill_in_distance_index(&distance_index, &graph, &finder, size_limit);

                // Compute the truth all-to-all distances, between outgoing
                // side of first handle and incoming side of second.
                // Both handles are oriented along the connecting path.
                // TODO: We compute/store both triangles of the matrix; can we avoid one somehow?
                std::unordered_map<handle_t, std::unordered_map<handle_t, size_t>> dijkstra_distances;
                graph.for_each_handle([&](const handle_t& base) {
                    for (const handle_t& here : {base, graph.flip(base)}) {
                        if (here == graph.flip(start_node) || here == end_node) {
                            // Skip traversals looking out of the snarl
                            return;
                        }
                        dijkstra_distances.emplace(here, handlegraph::algorithms::find_shortest_paths(&graph, here));
                    }
                });

                // The Dijkstra traversal always sees a handle to itself at
                // distance 0. We need to get the real back-to-self distance,
                // if any, and fill that in.
                graph.for_each_handle([&](const handle_t& base) {
                    for (const handle_t& here : {base, graph.flip(base)}) {
                        if (here == graph.flip(start_node) || here == end_node) {
                            // Skip traversals looking out of the snarl
                            return;
                        }

                        // The place we need to arrive at is ourselves, since
                        // both start and end are oriented along the connecting
                        // path here.
                    
                        size_t loop_distance = std::numeric_limits<size_t>::max();
                        // See if we can get back here from any of the places we can get
                        graph.follow_edges(here, false, [&](const handle_t next) {
                            if (next == here) {
                                // We found a real self loop
                                loop_distance = 0;
                                return false;
                            }
                            auto found_index = dijkstra_distances.find(next);
                            if (found_index == dijkstra_distances.end()) {
                                // This destination can't get anywhere.
                                // This should be impossible since the Dijkstra always will point a node at itself.
                                return true;
                            }
                            auto found_distance = found_index->second.find(here);
                            if (found_distance == found_index->second.end()) {
                                // This destination can't get back to us
                                return true;
                            }
                            // If we find a way back, min in its distance.
                            loop_distance = std::min(loop_distance, graph.get_length(next) + found_distance->second);
                            return true;
                        });

#ifdef debug
                        std::cerr << "Real self loop distance for " << graph.get_id(here) << (graph.get_is_reverse(here) ? "rev" : "fd") << " -> " << graph.get_id(here) << (graph.get_is_reverse(here) ? "rev" : "fd") << " is " << loop_distance << std::endl;
#endif

                        if (loop_distance == std::numeric_limits<size_t>::max()) {
                            // There's really no way back from this node to itself in the same orientation. Delete the entry the Dijkstra search adds.
                            dijkstra_distances.at(here).erase(here);
                        } else {
                            // There is a way back; store the value.
                            dijkstra_distances.at(here)[here] = loop_distance;
                        }
                    };
                });

#ifdef debug
                for (auto& [start_handle, distances] : dijkstra_distances) {
                    for (auto& [end_handle, dijkstra_distance] : distances) {
                        cerr << "Dijkstra sees: " << graph.get_id(start_handle) << (graph.get_is_reverse(start_handle) ? "rev" : "fd") << graph.get_length(start_handle) << " -> " << graph.get_id(end_handle) << (graph.get_is_reverse(end_handle) ? "rev" : "fd") << 0 << " = " << dijkstra_distance << endl;
                    }
                }
#endif

                // Now query all of the distances against the index
                for (auto& [start_handle, distances] : dijkstra_distances) {
                    for (auto& [end_handle, dijkstra_distance] : distances) {
                        // Ask for distance between outgoing side of first handle and incoming side of second.
                       
#ifdef debug
                        cerr << "Measure: " << graph.get_id(start_handle) << (graph.get_is_reverse(start_handle) ? "rev" : "fd") << graph.get_length(start_handle) << " -> " << graph.get_id(end_handle) << (graph.get_is_reverse(end_handle) ? "rev" : "fd") << 0 << endl;
#endif

                        size_t snarl_distance = distance_index.minimum_distance(graph.get_id(start_handle), graph.get_is_reverse(start_handle), graph.get_length(start_handle), graph.get_id(end_handle), graph.get_is_reverse(end_handle), 0, false, &graph);

                        if (snarl_distance != dijkstra_distance) {
                            cerr << "Failed exhaustive test" << endl;
                            cerr << "Snarl size limit: " << size_limit << endl;
                            cerr << graph.get_id(start_handle) << (graph.get_is_reverse(start_handle) ? "rev" : "fd") << graph.get_length(start_handle) << " -> " << graph.get_id(end_handle) << (graph.get_is_reverse(end_handle) ? "rev" : "fd") << 0 << endl;
                            cerr << "guessed: " << snarl_distance << " actual: " << dijkstra_distance << endl;
                            cerr << "serializing graph to test_graph.vg" << endl;
                            vg::io::save_handle_graph(&graph, "test_graph.vg");
                        }
                        REQUIRE(snarl_distance == dijkstra_distance);
                    }
                }
            });
            
        }
        

        TEST_CASE( "random minimum distance paths",
                  "[snarl_distance][snarl_distance_random_paths]" ) {
        
            // Each actual graph takes a fairly long time to do so we randomize sizes...
            
            default_random_engine generator(test_seed_source());
            
            for (size_t repeat = 0; repeat < 0; repeat++) {
            
                uniform_int_distribution<size_t> bases_dist(100, 1000);
                size_t bases = bases_dist(generator);
                uniform_int_distribution<size_t> variant_bases_dist(1, bases/20);
                size_t variant_bases = variant_bases_dist(generator);
                uniform_int_distribution<size_t> variant_count_dist(1, bases/30);
                size_t variant_count = variant_count_dist(generator);

                uniform_int_distribution<size_t> snarl_size_limit_dist(2, 1000);
                size_t size_limit = snarl_size_limit_dist(generator);
                        
#ifdef debug
                cerr << repeat << ": Do graph of " << bases << " bp with ~" << variant_bases << " bp large variant length and " << variant_count << " events with size limit " << size_limit << endl;
#endif
            
                VG graph;
                random_graph(bases, variant_bases, variant_count, &graph);
                IntegratedSnarlFinder finder(graph); 
                SnarlDistanceIndex distance_index;
                fill_in_distance_index(&distance_index, &graph, &finder, size_limit);

                vg::io::save_handle_graph(&graph, "test_graph.vg");
                for (size_t repeat_positions = 0 ; repeat_positions < 500 ; repeat_positions++) {
                    //Pick random pairs of positions and find the distance between them
                    id_t node_id1 = 0;
                    id_t node_id2 = 0;
                    uniform_int_distribution<int> random_node_ids(graph.min_node_id(),graph.max_node_id());
                    default_random_engine generator(test_seed_source());
                    while (node_id1 == 0) {
                        id_t new_id = random_node_ids(generator); 
                        if (graph.has_node(new_id)) {
                            node_id1 = new_id;
                        }
                    }
                    while (node_id2 == 0) {
                        id_t new_id = random_node_ids(generator); 
                        if (graph.has_node(new_id)) {
                            node_id2 = new_id;
                        }
                    }

                    REQUIRE(graph.has_node(node_id1));
                    REQUIRE(graph.has_node(node_id2));

                    bool rev1 = uniform_int_distribution<int>(0,1)(generator) == 0;
                    bool rev2 = uniform_int_distribution<int>(0,1)(generator) == 0;
                    
                    
                    handle_t handle1 = graph.get_handle(node_id1, rev1);
                    handle_t handle2 = graph.get_handle(node_id2, rev2);

                    size_t minimum_distance = distance_index.minimum_distance(node_id1, rev1, 0, node_id2, rev2, 0, false, &graph, nullptr);
                    vector<pair<handlegraph::handle_t, size_t>> path;
#ifdef debug
                    cerr << "Find path from " << graph.get_id(handle1) << (graph.get_is_reverse(handle1) ? " rev" : " fd") << " TO " << graph.get_id(handle2) << (graph.get_is_reverse(handle2) ? " rev" : " fd") << endl;
#endif

                    //distance_index.for_each_handle_in_shortest_path(node_id1, rev1, node_id2, rev2, &graph, [&](const handlegraph::handle_t handle, size_t distance) {
#ifdef debug
                    //    cerr << "Traversing node " << graph.get_id(handle) << (graph.get_is_reverse(handle) ? " rev" : " fd") << " with distance " << distance << endl; 
                    //    cerr << "\twith length " << graph.get_length(handle) << endl;
#endif
                    //    path.emplace_back(handle, distance);
                    //    return true;
                    //});
#ifdef debug
                    //cerr << "Distance path " << endl;
                    //for (auto x : path) {
                    //    cerr << graph.get_id(x.first) << (graph.get_is_reverse(x.first) ? " rev" : " fd") << " with distance " << x.second << endl; 

                    //}
#endif
                    //if (path.size() == 0) {
                    //    REQUIRE((minimum_distance == std::numeric_limits<size_t>::max() || node_id1 == node_id2 || minimum_distance == graph.get_length(handle1)));
                    //} else {
                    //    REQUIRE(minimum_distance != std::numeric_limits<size_t>::max());

                    //    size_t path_i = 0;
                    //    handlegraph::algorithms::dijkstra(&graph, handle1, [&](const handle_t& reached, size_t distance) {
                    //        if (path[path_i].first == reached) {
                    //            REQUIRE(distance == path[path_i].second);
                    //            if (path_i == path.size()-1) {
                    //                return false;
                    //            }
                    //            path_i++;
                    //        }
                    //        return true;
                    //    });
                    //    REQUIRE (path_i == path.size()-1);
                    //    //TODO: This isn't actually true because there could be multiple minimum-distance paths but maybe I'll fix it if I need it later
                    //    //path_i = 0;
                    //    ////Compare against libhandlegraph::algorithms::for_each_handle_in_shortest_path
                    //    //cerr << "Starting handlegraph traversal" << endl;
                    //    //handlegraph::algorithms::for_each_handle_in_shortest_path(&graph, handle1, handle2, [&](const handle_t reached, size_t distance) {
                    //    //    cerr << "At node " << graph.get_id(reached) << (graph.get_is_reverse(reached) ? " rev" : " fd") << " at distance " << distance << endl;
                    //    //    REQUIRE(path_i < path.size());
                    //    //    REQUIRE(path[path_i].first == reached);
                    //    //    REQUIRE(path[path_i].second == distance);
                    //    //    path_i++;
                    //    //    return true;
                    //    //});
                    //    //REQUIRE(path_i == path.size());
                    //}
                }
            }
        }
   }
}

// Tests that check SnarlDistanceIndex against the
// handlegraph::SnarlDecomposition interface. Most build a small graph for one
// rule of the interface. The last checks that indexes built without stored
// distances give the same traversals as one built with them.

namespace vg::unittest {

using handlegraph::net_handle_t;
using endpoint_t = SnarlDecomposition::endpoint_t;

/// Build a distance index over a graph, from the IntegratedSnarlFinder's
/// decomposition.
static void index_graph(const HandleGraph& graph, SnarlDistanceIndex& index) {
    IntegratedSnarlFinder finder(graph);
    fill_in_distance_index(&index, &graph, &finder);
}

/// Build a distance index over a graph from a decomposition written as
/// snarl finder events.
static void index_events(const HandleGraph& graph, const std::vector<DecompositionEvent>& events,
                         SnarlDistanceIndex& index) {
    ReplaySnarlFinder finder(&graph, events);
    fill_in_distance_index(&index, &graph, &finder);
}

/// Return true if for_each_traversal() gives a traversal of a net graph
/// element that starts at one endpoint and ends at another.
static bool has_traversal(const SnarlDistanceIndex& index, const net_handle_t& net, endpoint_t start,
                          endpoint_t end) {
    bool found = false;
    index.for_each_traversal(net, [&](const net_handle_t& traversal) {
        found |= index.starts_at(traversal) == start && index.ends_at(traversal) == end;
    });
    return found;
}

/// Get the start-to-end traversal of the chain that holds a node.
static net_handle_t chain_of_node(const SnarlDistanceIndex& index, nid_t id) {
    net_handle_t chain = index.get_parent(index.get_node_net_handle(id));
    return index.starts_at(chain) == SnarlDecomposition::START ? chain : index.flip(chain);
}

TEST_CASE("SnarlDistanceIndex for_each_child() of an END_START chain lists the end node first",
          "[snarl_distance_interface]") {
    // The chain is node 1, the snarl from 1 to 4, and node 4.
    bdsg::HashGraph graph;
    handle_t n1 = graph.create_handle("A");
    handle_t n2 = graph.create_handle("C");
    handle_t n3 = graph.create_handle("G");
    handle_t n4 = graph.create_handle("T");
    graph.create_edge(n1, n2);
    graph.create_edge(n1, n3);
    graph.create_edge(n2, n4);
    graph.create_edge(n3, n4);
    SnarlDistanceIndex index;
    index_graph(graph, index);

    net_handle_t backward = index.flip(chain_of_node(index, graph.get_id(n1)));
    std::vector<net_handle_t> children;
    index.for_each_child(backward, [&children](const net_handle_t& child) {
        children.push_back(child);
    });
    REQUIRE(children.size() == 3);
    REQUIRE(index.is_node(children.front()));
    REQUIRE(index.get_handle(children.front(), &graph) == graph.flip(n4));
    REQUIRE(index.get_handle(children.back(), &graph) == graph.flip(n1));
}

TEST_CASE("SnarlDistanceIndex for_each_traversal() gives START_TIP for a snarl with a walk from its start to a tip",
          "[snarl_distance_interface]") {
    // The snarl from 1 to 4 holds nodes 2, 3 and 5. An edge joins the end of 3
    // to node 5, and the end of 5 is a tip. The test replays a decomposition
    // written by hand, because a snarl finder may make node 5 an end of the
    // root chain.
    bdsg::HashGraph graph;
    handle_t n1 = graph.create_handle("A", 1);
    handle_t n2 = graph.create_handle("C", 2);
    handle_t n3 = graph.create_handle("G", 3);
    handle_t n4 = graph.create_handle("T", 4);
    handle_t n5 = graph.create_handle("A", 5);
    graph.create_edge(n1, n2);
    graph.create_edge(n1, n3);
    graph.create_edge(n2, n4);
    graph.create_edge(n3, n4);
    graph.create_edge(n3, n5);
    using Type = DecompositionEventType;
    SnarlDistanceIndex index;
    index_events(graph, {
        {Type::BEGIN_CHAIN, 1, false}, {Type::BEGIN_SNARL, 1, false},
        {Type::BEGIN_CHAIN, 2, false}, {Type::END_CHAIN, 2, false},
        {Type::BEGIN_CHAIN, 3, false}, {Type::END_CHAIN, 3, false},
        {Type::BEGIN_CHAIN, 5, false}, {Type::END_CHAIN, 5, false},
        {Type::END_SNARL, 4, false}, {Type::END_CHAIN, 4, false}
    }, index);

    net_handle_t snarl = index.get_parent(index.get_parent(index.get_node_net_handle(graph.get_id(n2))));
    REQUIRE(index.is_snarl(snarl));
    REQUIRE(has_traversal(index, snarl, SnarlDecomposition::START, SnarlDecomposition::TIP));
}

TEST_CASE("SnarlDistanceIndex for_each_traversal() gives START_TIP for a chain with a walk from its start to a tip in one of its snarls",
          "[snarl_distance_interface]") {
    // The chain is node 1, the snarl from 1 to 4, and node 4. In the snarl, an
    // edge joins the end of 1 to node 3, and the end of 3 is a tip. The test
    // replays a decomposition written by hand, because a snarl finder may make
    // node 3 an end of the root chain.
    bdsg::HashGraph graph;
    handle_t n1 = graph.create_handle("A", 1);
    handle_t n2 = graph.create_handle("C", 2);
    handle_t n3 = graph.create_handle("G", 3);
    handle_t n4 = graph.create_handle("T", 4);
    graph.create_edge(n1, n2);
    graph.create_edge(n1, n3);
    graph.create_edge(n2, n4);
    graph.create_edge(n1, n4);
    using Type = DecompositionEventType;
    SnarlDistanceIndex index;
    index_events(graph, {
        {Type::BEGIN_CHAIN, 1, false}, {Type::BEGIN_SNARL, 1, false},
        {Type::BEGIN_CHAIN, 2, false}, {Type::END_CHAIN, 2, false},
        {Type::BEGIN_CHAIN, 3, false}, {Type::END_CHAIN, 3, false},
        {Type::END_SNARL, 4, false}, {Type::END_CHAIN, 4, false}
    }, index);

    net_handle_t chain = chain_of_node(index, graph.get_id(n1));
    REQUIRE(index.get_handle(index.get_bound(chain, false, true), &graph) == n1);
    REQUIRE(has_traversal(index, chain, SnarlDecomposition::START, SnarlDecomposition::TIP));
}

TEST_CASE("SnarlDistanceIndex for_each_traversal() gives START_TIP for a snarl with a walk from its start to a tip in a child chain",
          "[snarl_distance_interface]") {
    // The snarl from 1 to 7 holds the chain of node 2, the snarl from 2 to 5,
    // and node 5. In the snarl from 2 to 5, an edge joins the end of 3 to node
    // 6, and the end of 6 is a tip. The test replays a decomposition written
    // by hand, because a snarl finder may make node 6 an end of the root
    // chain.
    bdsg::HashGraph graph;
    handle_t n1 = graph.create_handle("A", 1);
    handle_t n2 = graph.create_handle("C", 2);
    handle_t n3 = graph.create_handle("G", 3);
    handle_t n4 = graph.create_handle("T", 4);
    handle_t n5 = graph.create_handle("A", 5);
    handle_t n6 = graph.create_handle("C", 6);
    handle_t n7 = graph.create_handle("G", 7);
    graph.create_edge(n1, n2);
    graph.create_edge(n2, n3);
    graph.create_edge(n2, n4);
    graph.create_edge(n3, n5);
    graph.create_edge(n4, n5);
    graph.create_edge(n3, n6);
    graph.create_edge(n5, n7);
    graph.create_edge(n1, n7);
    using Type = DecompositionEventType;
    std::vector<DecompositionEvent> events {
        {Type::BEGIN_CHAIN, 1, false}, {Type::BEGIN_SNARL, 1, false},
        {Type::BEGIN_CHAIN, 2, false}, {Type::BEGIN_SNARL, 2, false},
        {Type::BEGIN_CHAIN, 3, false}, {Type::END_CHAIN, 3, false},
        {Type::BEGIN_CHAIN, 4, false}, {Type::END_CHAIN, 4, false},
        {Type::BEGIN_CHAIN, 6, false}, {Type::END_CHAIN, 6, false},
        {Type::END_SNARL, 5, false}, {Type::END_CHAIN, 5, false},
        {Type::END_SNARL, 7, false}, {Type::END_CHAIN, 7, false}
    };
    SnarlDistanceIndex index;
    index_events(graph, events, index);

    net_handle_t inner_chain = chain_of_node(index, graph.get_id(n2));
    REQUIRE(index.is_chain(inner_chain));
    size_t child_count = 0;
    index.for_each_child(inner_chain, [&child_count](const net_handle_t&) {
        child_count++;
    });
    REQUIRE(child_count == 3);
    net_handle_t outer_snarl = index.get_parent(inner_chain);
    REQUIRE(index.is_snarl(outer_snarl));
    REQUIRE(has_traversal(index, outer_snarl, SnarlDecomposition::START, SnarlDecomposition::TIP));
}

TEST_CASE("SnarlDistanceIndex get_bound() of a looping chain gives a START_END or END_START node traversal",
          "[snarl_distance_interface]") {
    // The chain is node 1, the snarl from 1 to 4, and node 4, and an edge
    // from the end of 4 to the start of 1 makes the chain a looping chain.
    bdsg::HashGraph graph;
    handle_t n1 = graph.create_handle("A");
    handle_t n2 = graph.create_handle("C");
    handle_t n3 = graph.create_handle("G");
    handle_t n4 = graph.create_handle("T");
    graph.create_edge(n1, n2);
    graph.create_edge(n1, n3);
    graph.create_edge(n2, n4);
    graph.create_edge(n3, n4);
    graph.create_edge(n4, n1);
    SnarlDistanceIndex index;
    index_graph(graph, index);

    net_handle_t chain = chain_of_node(index, graph.get_id(n1));
    // The interface gives a node only start-to-end and end-to-start
    // traversals.
    for (bool get_end : {false, true}) {
        for (bool face_in : {false, true}) {
            net_handle_t bound = index.get_bound(chain, get_end, face_in);
            INFO("get_end " << get_end << ", face_in " << face_in);
            REQUIRE(index.is_node(bound));
            REQUIRE(index.starts_at(bound) != index.ends_at(bound));
        }
    }
}

TEST_CASE("SnarlDistanceIndex for_each_traversal() gives START_START for a chain with a self-loop in a childless snarl",
          "[snarl_distance_interface]") {
    // The chain is node 1, the snarl from 1 to 4, node 4, a snarl with no
    // children from 4 to 5, and node 5. An edge from the end of 4 back into
    // the end of 4 lets a walk from the chain's start cross the snarl from 1
    // to 4, turn around, and leave by the chain's start.
    bdsg::HashGraph graph;
    handle_t n1 = graph.create_handle("A");
    handle_t n2 = graph.create_handle("C");
    handle_t n3 = graph.create_handle("G");
    handle_t n4 = graph.create_handle("T");
    handle_t n5 = graph.create_handle("A");
    graph.create_edge(n1, n2);
    graph.create_edge(n1, n3);
    graph.create_edge(n2, n4);
    graph.create_edge(n3, n4);
    graph.create_edge(n4, n5);
    graph.create_edge(n4, graph.flip(n4));
    SnarlDistanceIndex index;
    index_graph(graph, index);

    net_handle_t chain = chain_of_node(index, graph.get_id(n1));
    REQUIRE(has_traversal(index, chain, SnarlDecomposition::START, SnarlDecomposition::START));
}

TEST_CASE("SnarlDistanceIndex follow_net_edges() going right undoes going left from a chain node",
          "[snarl_distance_interface]") {
    // The chain is nodes 1, 2 and 3 in a row. An edge from the start of 2
    // back into the start of 2 makes the index store 2 in a different record
    // from 1.
    bdsg::HashGraph graph;
    handle_t n1 = graph.create_handle("A");
    handle_t n2 = graph.create_handle("C");
    handle_t n3 = graph.create_handle("G");
    graph.create_edge(n1, n2);
    graph.create_edge(n2, n3);
    graph.create_edge(graph.flip(n2), n2);
    SnarlDistanceIndex index;
    index_graph(graph, index);

    net_handle_t chain = chain_of_node(index, graph.get_id(n1));
    index.for_each_child(chain, [&](const net_handle_t& child) {
        for (const net_handle_t& here : {child, index.flip(child)}) {
            index.follow_net_edges(here, &graph, true, [&](const net_handle_t& left) {
                INFO("going left from " << index.net_handle_as_string(here) << " gives "
                     << index.net_handle_as_string(left));
                bool comes_back = false;
                index.follow_net_edges(left, &graph, false, [&](const net_handle_t& right) {
                    comes_back = comes_back || right == here;
                });
                REQUIRE(comes_back);
            });
        }
    });
}


TEST_CASE("SnarlDistanceIndex get_parent_traversal() of a trivial chain's bounds gives the trivial chain START_END",
          "[snarl_distance_interface]") {
    // The snarl from 1 to 4 holds nodes 2 and 3, each a chain by itself.
    bdsg::HashGraph graph;
    handle_t n1 = graph.create_handle("A");
    handle_t n2 = graph.create_handle("C");
    handle_t n3 = graph.create_handle("G");
    handle_t n4 = graph.create_handle("T");
    graph.create_edge(n1, n2);
    graph.create_edge(n1, n3);
    graph.create_edge(n2, n4);
    graph.create_edge(n3, n4);
    SnarlDistanceIndex index;
    index_graph(graph, index);

    net_handle_t trivial_chain = index.get_parent(index.get_node_net_handle(graph.get_id(n2)));
    REQUIRE(index.is_chain(trivial_chain));
    net_handle_t forward = index.get_parent_traversal(index.get_bound(trivial_chain, false, true),
                                                      index.get_bound(trivial_chain, true, false));
    REQUIRE(index.starts_at(forward) == SnarlDecomposition::START);
    REQUIRE(index.ends_at(forward) == SnarlDecomposition::END);
    REQUIRE(index.canonical(forward) == index.canonical(trivial_chain));
}


TEST_CASE("SnarlDistanceIndex get_parent() of a sentinel gives its snarl START_END",
          "[snarl_distance_interface]") {
    // The snarl from 1 to 4 holds nodes 2 and 3.
    bdsg::HashGraph graph;
    handle_t n1 = graph.create_handle("A");
    handle_t n2 = graph.create_handle("C");
    handle_t n3 = graph.create_handle("G");
    handle_t n4 = graph.create_handle("T");
    graph.create_edge(n1, n2);
    graph.create_edge(n1, n3);
    graph.create_edge(n2, n4);
    graph.create_edge(n3, n4);
    SnarlDistanceIndex index;
    index_graph(graph, index);

    net_handle_t snarl = index.get_parent(index.get_parent(index.get_node_net_handle(graph.get_id(n2))));
    REQUIRE(index.is_snarl(snarl));
    for (bool get_end : {false, true}) {
        for (bool face_in : {false, true}) {
            INFO("get_end " << get_end << ", face_in " << face_in);
            net_handle_t parent = index.get_parent(index.get_bound(snarl, get_end, face_in));
            REQUIRE(index.starts_at(parent) == SnarlDecomposition::START);
            REQUIRE(index.ends_at(parent) == SnarlDecomposition::END);
        }
    }
}


TEST_CASE("SnarlDistanceIndex follow_net_edges() from a chain node gives each traversal of the next snarl from its start",
          "[snarl_distance_interface]") {
    // The chain is node 1, the snarl from 1 to 4, and node 4. In the snarl,
    // an edge from the end of 2 into the end of 3 lets a walk from 1 turn
    // around, so the snarl has START_END and START_START traversals.
    bdsg::HashGraph graph;
    handle_t n1 = graph.create_handle("A");
    handle_t n2 = graph.create_handle("C");
    handle_t n3 = graph.create_handle("G");
    handle_t n4 = graph.create_handle("T");
    graph.create_edge(n1, n2);
    graph.create_edge(n1, n3);
    graph.create_edge(n2, n4);
    graph.create_edge(n3, n4);
    graph.create_edge(n2, graph.flip(n3));
    SnarlDistanceIndex index;
    index_graph(graph, index);

    net_handle_t chain = chain_of_node(index, graph.get_id(n1));
    REQUIRE(index.get_handle(index.get_bound(chain, false, true), &graph) == n1);
    std::vector<net_handle_t> adjacent;
    index.follow_net_edges(index.get_bound(chain, false, true), &graph, false, [&adjacent](const net_handle_t& next) {
        adjacent.push_back(next);
    });
    REQUIRE(adjacent.size() == 2);
    for (const net_handle_t& next : adjacent) {
        REQUIRE(index.is_snarl(next));
        REQUIRE(index.starts_at(next) == SnarlDecomposition::START);
    }
    REQUIRE(index.ends_at(adjacent[0]) != index.ends_at(adjacent[1]));
}


/// List the start and end endpoints of each realizable traversal of a net
/// graph element, in the order for_each_traversal() gives them.
static std::vector<std::pair<SnarlDecomposition::endpoint_t, SnarlDecomposition::endpoint_t>>
traversal_kinds(const SnarlDistanceIndex& index, const net_handle_t& net) {
    std::vector<std::pair<SnarlDecomposition::endpoint_t, SnarlDecomposition::endpoint_t>> kinds;
    index.for_each_traversal(net, [&](const net_handle_t& traversal) {
        kinds.emplace_back(index.starts_at(traversal), index.ends_at(traversal));
    });
    return kinds;
}

/**
 * Require that two distance indexes of one decomposition agree on a net graph
 * element or the root, and on everything under it.
 *
 * expected_item and actual_item are the same element, or the root, in each
 * index.
 */
static void require_same_traversals(const SnarlDistanceIndex& expected, const net_handle_t& expected_item,
                                    const SnarlDistanceIndex& actual, const net_handle_t& actual_item,
                                    const HandleGraph& graph) {
    if (!expected.is_root(expected_item)) {
        INFO("Element " << expected.net_handle_as_string(expected_item));
        // The element has the same realizable traversals in both indexes.
        REQUIRE(traversal_kinds(actual, actual_item) == traversal_kinds(expected, expected_item));
    }
    if (expected.is_node(expected_item)) {
        // The node has the same graph handle in both indexes.
        REQUIRE(actual.get_handle(actual_item, &graph) == expected.get_handle(expected_item, &graph));
        return;
    }
    std::vector<net_handle_t> expected_children;
    expected.for_each_child(expected_item, [&expected_children](const net_handle_t& child) {
        expected_children.push_back(child);
    });
    std::vector<net_handle_t> actual_children;
    actual.for_each_child(actual_item, [&actual_children](const net_handle_t& child) {
        actual_children.push_back(child);
    });
    // The snarl, chain or root has the same number of children in both
    // indexes. The recursion compares them in order.
    REQUIRE(actual_children.size() == expected_children.size());
    for (size_t i = 0; i < expected_children.size(); i++) {
        require_same_traversals(expected, expected_children[i], actual, actual_children[i], graph);
    }
}

TEST_CASE("SnarlDistanceIndex for_each_traversal() gives the same traversals with or without stored distances",
          "[snarl_distance_interface]") {
    /// A graph and a decomposition of it, written as snarl finder events.
    struct Decomposed {
        bdsg::HashGraph graph;
        std::vector<DecompositionEvent> events;
    };
    // Each section only fills this with the decompositions to compare.
    std::vector<Decomposed> cases;
    using Type = DecompositionEventType;

    SECTION("The same traversals for snarls with tips and turnarounds") {
        // The chain is node 1, the snarl from 1 to 4, node 4, a snarl with no
        // children from 4 to 5, and node 5. In the snarl from 1 to 4, node 6
        // hangs off the end of 3 and the end of 6 is a tip. An edge from the
        // end of 2 into the end of 3 lets a walk turn around. An edge from the
        // end of 4 back into the end of 4 is a self-loop.
        bdsg::HashGraph graph;
        handle_t n1 = graph.create_handle("A", 1);
        handle_t n2 = graph.create_handle("C", 2);
        handle_t n3 = graph.create_handle("G", 3);
        handle_t n4 = graph.create_handle("T", 4);
        handle_t n5 = graph.create_handle("A", 5);
        handle_t n6 = graph.create_handle("C", 6);
        graph.create_edge(n1, n2);
        graph.create_edge(n1, n3);
        graph.create_edge(n2, n4);
        graph.create_edge(n3, n4);
        graph.create_edge(n3, n6);
        graph.create_edge(n2, graph.flip(n3));
        graph.create_edge(n4, n5);
        graph.create_edge(n4, graph.flip(n4));
        cases.push_back({std::move(graph), {
            {Type::BEGIN_CHAIN, 1, false}, {Type::BEGIN_SNARL, 1, false},
            {Type::BEGIN_CHAIN, 2, false}, {Type::END_CHAIN, 2, false},
            {Type::BEGIN_CHAIN, 3, false}, {Type::END_CHAIN, 3, false},
            {Type::BEGIN_CHAIN, 6, false}, {Type::END_CHAIN, 6, false},
            {Type::END_SNARL, 4, false}, {Type::BEGIN_SNARL, 4, false}, {Type::END_SNARL, 5, false},
            {Type::END_CHAIN, 5, false}
        }});
    }

    SECTION("The same traversals for a snarl with a tip in a child chain") {
        // The snarl from 1 to 7 holds the chain of node 2, the snarl from 2 to
        // 5, and node 5. In the snarl from 2 to 5, node 6 hangs off the end of
        // 3, and the end of 6 is a tip.
        bdsg::HashGraph graph;
        handle_t n1 = graph.create_handle("A", 1);
        handle_t n2 = graph.create_handle("C", 2);
        handle_t n3 = graph.create_handle("G", 3);
        handle_t n4 = graph.create_handle("T", 4);
        handle_t n5 = graph.create_handle("A", 5);
        handle_t n6 = graph.create_handle("C", 6);
        handle_t n7 = graph.create_handle("G", 7);
        graph.create_edge(n1, n2);
        graph.create_edge(n2, n3);
        graph.create_edge(n2, n4);
        graph.create_edge(n3, n5);
        graph.create_edge(n4, n5);
        graph.create_edge(n3, n6);
        graph.create_edge(n5, n7);
        graph.create_edge(n1, n7);
        cases.push_back({std::move(graph), {
            {Type::BEGIN_CHAIN, 1, false}, {Type::BEGIN_SNARL, 1, false},
            {Type::BEGIN_CHAIN, 2, false}, {Type::BEGIN_SNARL, 2, false},
            {Type::BEGIN_CHAIN, 3, false}, {Type::END_CHAIN, 3, false},
            {Type::BEGIN_CHAIN, 4, false}, {Type::END_CHAIN, 4, false},
            {Type::BEGIN_CHAIN, 6, false}, {Type::END_CHAIN, 6, false},
            {Type::END_SNARL, 5, false}, {Type::END_CHAIN, 5, false},
            {Type::END_SNARL, 7, false}, {Type::END_CHAIN, 7, false}
        }});
    }

    SECTION("The same traversals for a snarl with a walk between tips in two child chains") {
        // The snarl from 1 to 10 holds two chains. The first is node 2, the
        // snarl from 2 to 4, and node 4. In it, node 3 enters the start of 4,
        // and the start of 3 is a tip. The second is node 5, the snarl from 5
        // to 7, and node 7. In it, the end of 5 enters node 8, and the end of
        // 8 is a tip. An edge from the end of 4 to the start of 5 makes a walk
        // from the tip of 3 to the tip of 8.
        bdsg::HashGraph graph;
        handle_t n1 = graph.create_handle("A", 1);
        handle_t n2 = graph.create_handle("C", 2);
        handle_t n3 = graph.create_handle("G", 3);
        handle_t n4 = graph.create_handle("T", 4);
        handle_t n5 = graph.create_handle("A", 5);
        handle_t n7 = graph.create_handle("C", 7);
        handle_t n8 = graph.create_handle("G", 8);
        handle_t n10 = graph.create_handle("T", 10);
        graph.create_edge(n1, n2);
        graph.create_edge(n2, n4);
        graph.create_edge(n3, n4);
        graph.create_edge(n4, n10);
        graph.create_edge(n1, n5);
        graph.create_edge(n5, n7);
        graph.create_edge(n5, n8);
        graph.create_edge(n7, n10);
        graph.create_edge(n4, n5);
        cases.push_back({std::move(graph), {
            {Type::BEGIN_CHAIN, 1, false}, {Type::BEGIN_SNARL, 1, false},
            {Type::BEGIN_CHAIN, 2, false}, {Type::BEGIN_SNARL, 2, false},
            {Type::BEGIN_CHAIN, 3, false}, {Type::END_CHAIN, 3, false},
            {Type::END_SNARL, 4, false}, {Type::END_CHAIN, 4, false},
            {Type::BEGIN_CHAIN, 5, false}, {Type::BEGIN_SNARL, 5, false},
            {Type::BEGIN_CHAIN, 8, false}, {Type::END_CHAIN, 8, false},
            {Type::END_SNARL, 7, false}, {Type::END_CHAIN, 7, false},
            {Type::END_SNARL, 10, false}, {Type::END_CHAIN, 10, false}
        }});
    }

    SECTION("The same traversals for a looping chain") {
        // The chain is node 1, the snarl from 1 to 4, and node 4, and an edge
        // from the end of 4 to the start of 1 closes the loop.
        bdsg::HashGraph graph;
        handle_t n1 = graph.create_handle("A");
        handle_t n2 = graph.create_handle("C");
        handle_t n3 = graph.create_handle("G");
        handle_t n4 = graph.create_handle("T");
        graph.create_edge(n1, n2);
        graph.create_edge(n1, n3);
        graph.create_edge(n2, n4);
        graph.create_edge(n3, n4);
        graph.create_edge(n4, n1);
        IntegratedSnarlFinder finder(graph);
        std::vector<DecompositionEvent> events = capture_events(finder, graph);
        cases.push_back({std::move(graph), std::move(events)});
    }

    SECTION("The same traversals for random graphs") {
        std::default_random_engine generator(test_seed_source());
        for (size_t repeat = 0; repeat < 100; repeat++) {
            bdsg::HashGraph graph = random_flipped_graph(generator);
            std::vector<DecompositionEvent> events = fuzzed_decomposition(graph, 0.5, generator);
            cases.push_back({std::move(graph), std::move(events)});
        }
    }

    for (const Decomposed& decomposed : cases) {
        const HandleGraph& graph = decomposed.graph;
        SnarlDistanceIndex with_distances;
        ReplaySnarlFinder finder(&graph, decomposed.events);
        fill_in_distance_index(&with_distances, &graph, &finder);
        // Compare indexes built without stored distances, with a size limit
        // that leaves snarls oversized, and with distances only for top-level
        // chains.
        for (auto [size_limit, only_top_level] : {std::pair<size_t, bool>(0, false), std::pair<size_t, bool>(1, false),
                                                  std::pair<size_t, bool>(DEFAULT_SNARL_LIMIT, true)}) {
            INFO("Size limit " << size_limit << (only_top_level ? ", top-level chain distances only" : ""));
            SnarlDistanceIndex index;
            ReplaySnarlFinder replay(&graph, decomposed.events);
            fill_in_distance_index(&index, &graph, &replay, size_limit, only_top_level);
            require_same_traversals(with_distances, with_distances.get_root(), index, index.get_root(), graph);
        }
    }
}

}
