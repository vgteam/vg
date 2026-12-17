/// \file unittest/collapse_affixes.cpp
///
/// Tests for collapse_affixes()

#include "../algorithms/collapse_affixes.hpp"
#include "../utility.hpp"
#include "randomness.hpp"

#include <bdsg/hash_graph.hpp>
#include <bdsg/packed_graph.hpp>

#include <map>
#include <random>
#include <set>
#include <sstream>

#include "catch.hpp"

namespace vg {
namespace unittest {

using namespace std;

namespace {

bool is_ref(const string& path_name) {
    return path_name.compare(0, 3, "ref") == 0;
}

map<string, string> path_sequences(const PathHandleGraph& graph) {
    map<string, string> sequences;
    graph.for_each_path_handle([&](const path_handle_t& path) {
        string& sequence = sequences[graph.get_path_name(path)];
        graph.for_each_step_in_path(path, [&](const step_handle_t& step) {
            sequence += graph.get_sequence(graph.get_handle_of_step(step));
        });
        if (graph.get_is_circular(path)) {
            sequence += " (circular)";
        }
    });
    return sequences;
}

/// Each step of the path as ID, strand and sequence
vector<tuple<nid_t, bool, string>> path_steps(const PathHandleGraph& graph, const string& path_name) {
    vector<tuple<nid_t, bool, string>> steps;
    graph.for_each_step_in_path(graph.get_path_handle(path_name), [&](const step_handle_t& step) {
        handle_t h = graph.get_handle_of_step(step);
        steps.emplace_back(graph.get_id(h), graph.get_is_reverse(h), graph.get_sequence(h));
    });
    return steps;
}

/// Is every step of every path joined to the next by an edge?
bool paths_follow_edges(const PathHandleGraph& graph) {
    bool good = true;
    graph.for_each_path_handle([&](const path_handle_t& path) {
        vector<handle_t> visits;
        graph.for_each_step_in_path(path, [&](const step_handle_t& step) {
            visits.push_back(graph.get_handle_of_step(step));
        });
        for (size_t i = 1; i < visits.size(); ++i) {
            good = good && graph.has_edge(visits[i - 1], visits[i]);
        }
        if (graph.get_is_circular(path) && !visits.empty()) {
            good = good && graph.has_edge(visits.back(), visits.front());
        }
    });
    return good;
}

/// The whole graph as text, to tell whether two graphs are the same
string describe(const PathHandleGraph& graph) {
    set<string> lines;
    graph.for_each_handle([&](const handle_t& h) {
        lines.insert("S " + to_string(graph.get_id(h)) + " " + graph.get_sequence(h));
    });
    graph.for_each_edge([&](const edge_t& e) {
        // the same edge in its two orientations
        string a = to_string(graph.get_id(e.first)) + (graph.get_is_reverse(e.first) ? "-" : "+") + " "
            + to_string(graph.get_id(e.second)) + (graph.get_is_reverse(e.second) ? "-" : "+");
        string b = to_string(graph.get_id(e.second)) + (graph.get_is_reverse(e.second) ? "+" : "-") + " "
            + to_string(graph.get_id(e.first)) + (graph.get_is_reverse(e.first) ? "+" : "-");
        lines.insert("L " + min(a, b));
    });
    graph.for_each_path_handle([&](const path_handle_t& path) {
        string line = "P " + graph.get_path_name(path) + (graph.get_is_circular(path) ? " circular" : "");
        graph.for_each_step_in_path(path, [&](const step_handle_t& step) {
            handle_t h = graph.get_handle_of_step(step);
            line += " " + to_string(graph.get_id(h)) + (graph.get_is_reverse(h) ? "-" : "+");
        });
        lines.insert(line);
    });
    stringstream ss;
    for (auto& line : lines) {
        ss << line << "\n";
    }
    return ss.str();
}

set<string> node_sequences(const HandleGraph& graph) {
    set<string> sequences;
    graph.for_each_handle([&](const handle_t& h) {
        sequences.insert(graph.get_sequence(h));
    });
    return sequences;
}

void add_path(MutablePathMutableHandleGraph& graph, const string& name, const vector<handle_t>& visits,
              bool circular = false) {
    path_handle_t path = graph.create_path_handle(name, circular);
    for (auto& h : visits) {
        graph.append_step(path, h);
    }
}

/// Collapse, check what must hold whatever the graph, and return the stats
template<typename Graph>
algorithms::AffixCollapseStats collapse_and_check(Graph& graph) {
    auto sequences_before = path_sequences(graph);
    map<string, vector<tuple<nid_t, bool, string>>> ref_steps_before;
    graph.for_each_path_handle([&](const path_handle_t& path) {
        string name = graph.get_path_name(path);
        if (is_ref(name)) {
            ref_steps_before[name] = path_steps(graph, name);
        }
    });
    size_t length_before = graph.get_total_length();

    auto stats = algorithms::collapse_affixes(&graph, is_ref);

    // every path spells what it did
    REQUIRE(path_sequences(graph) == sequences_before);
    // and follows edges
    REQUIRE(paths_follow_edges(graph));
    // protected paths have the same steps, on the same nodes, with the same sequences
    for (auto& name_and_steps : ref_steps_before) {
        REQUIRE(path_steps(graph, name_and_steps.first) == name_and_steps.second);
    }
    REQUIRE(graph.get_total_length() + stats.bp_removed == length_before);

    // and it is a fixpoint
    string described = describe(graph);
    auto again = algorithms::collapse_affixes(&graph, is_ref);
    REQUIRE(again.collapses == 0);
    REQUIRE(describe(graph) == described);
    return stats;
}

/// A chain of sites, each with a few alleles that often share a prefix or suffix with the reference
/// allele, each allele a node or two stored on either strand, with a reference path and haplotype paths
template<typename Graph>
void build_random_graph(Graph& graph, default_random_engine& generator) {
    const string bases = "ACGT";
    auto random_sequence = [&](size_t length) {
        string sequence;
        for (size_t i = 0; i < length; ++i) {
            sequence.push_back(bases[uniform_int_distribution<int>(0, 3)(generator)]);
        }
        return sequence;
    };
    size_t site_count = uniform_int_distribution<size_t>(1, 8)(generator);
    size_t haplotype_count = uniform_int_distribution<size_t>(1, 6)(generator);
    vector<vector<handle_t>> walks(haplotype_count + 1);
    vector<handle_t> previous_ends{graph.create_handle(random_sequence(3))};
    for (auto& walk : walks) {
        walk.push_back(previous_ends.front());
    }
    for (size_t site = 0; site < site_count; ++site) {
        string ref_allele = random_sequence(uniform_int_distribution<size_t>(1, 6)(generator));
        size_t allele_count = uniform_int_distribution<size_t>(1, 4)(generator);
        vector<vector<handle_t>> alleles;
        for (size_t a = 0; a < allele_count; ++a) {
            string allele = ref_allele;
            if (a > 0) {
                switch (uniform_int_distribution<int>(0, 3)(generator)) {
                case 0:
                    allele = ref_allele.substr(0, uniform_int_distribution<size_t>(0, ref_allele.size())(generator))
                        + random_sequence(uniform_int_distribution<size_t>(0, 3)(generator));
                    break;
                case 1:
                    allele = random_sequence(uniform_int_distribution<size_t>(0, 3)(generator))
                        + ref_allele.substr(uniform_int_distribution<size_t>(0, ref_allele.size())(generator));
                    break;
                case 2:
                    // the same as the reference, in other nodes
                    break;
                default:
                    allele = random_sequence(uniform_int_distribution<size_t>(1, 6)(generator));
                }
                if (allele.empty()) {
                    allele = random_sequence(1);
                }
            }
            vector<handle_t> nodes;
            size_t cut = uniform_int_distribution<size_t>(0, allele.size() - 1)(generator);
            for (const string& piece : {allele.substr(0, cut), allele.substr(cut)}) {
                if (piece.empty()) {
                    continue;
                }
                if (uniform_int_distribution<int>(0, 1)(generator)) {
                    nodes.push_back(graph.flip(graph.create_handle(reverse_complement(piece))));
                } else {
                    nodes.push_back(graph.create_handle(piece));
                }
            }
            for (size_t i = 1; i < nodes.size(); ++i) {
                graph.create_edge(nodes[i - 1], nodes[i]);
            }
            alleles.push_back(nodes);
        }
        handle_t next = graph.create_handle(random_sequence(uniform_int_distribution<size_t>(1, 3)(generator)));
        for (auto& allele : alleles) {
            for (auto& end : previous_ends) {
                graph.create_edge(end, allele.front());
            }
            graph.create_edge(allele.back(), next);
        }
        for (size_t w = 0; w < walks.size(); ++w) {
            // walk 0 is the reference, on allele 0
            size_t a = w == 0 ? 0 : uniform_int_distribution<size_t>(0, alleles.size() - 1)(generator);
            walks[w].insert(walks[w].end(), alleles[a].begin(), alleles[a].end());
            walks[w].push_back(next);
        }
        previous_ends = {next};
        if (uniform_int_distribution<int>(0, 4)(generator) == 0) {
            // sometimes a site can be skipped, so not all siblings have the same parents
            handle_t skip = graph.create_handle(random_sequence(1));
            graph.create_edge(walks[0][walks[0].size() - 2 - alleles[0].size()], skip);
            graph.create_edge(skip, next);
        }
    }
    for (size_t w = 0; w < walks.size(); ++w) {
        if (w > 0 && uniform_int_distribution<int>(0, 3)(generator) == 0) {
            // a haplotype on the other strand
            reverse(walks[w].begin(), walks[w].end());
            for (auto& h : walks[w]) {
                h = graph.flip(h);
            }
        }
        add_path(graph, w == 0 ? "ref" : "hap" + to_string(w), walks[w]);
    }
    if (uniform_int_distribution<int>(0, 3)(generator) == 0) {
        // a loop back to the start, and a haplotype that goes round twice
        graph.create_edge(walks[0].back(), walks[0].front());
        vector<handle_t> twice = walks[0];
        twice.insert(twice.end(), walks[0].begin(), walks[0].end());
        add_path(graph, "loop", twice);
    }
}

}

TEMPLATE_TEST_CASE("collapse_affixes() collapses a shared prefix of two siblings", "[collapse_affixes]",
                   bdsg::HashGraph, bdsg::PackedGraph) {
    TestType graph;
    handle_t h1 = graph.create_handle("GAT");
    handle_t h2 = graph.create_handle("ACGT");
    handle_t h3 = graph.create_handle("ACCA");
    handle_t h4 = graph.create_handle("T");
    graph.create_edge(h1, h2);
    graph.create_edge(h1, h3);
    graph.create_edge(h2, h4);
    graph.create_edge(h3, h4);
    add_path(graph, "x", {h1, h2, h4});
    add_path(graph, "y", {h1, h3, h4});

    auto stats = collapse_and_check(graph);
    REQUIRE(stats.collapses == 1);
    REQUIRE(stats.bubbles == 0);
    REQUIRE(stats.bp_removed == 2);
    REQUIRE(node_sequences(graph) == set<string>{"GAT", "AC", "GT", "CA", "T"});
}

TEMPLATE_TEST_CASE("collapse_affixes() merges identical siblings into one node", "[collapse_affixes]",
                   bdsg::HashGraph, bdsg::PackedGraph) {
    TestType graph;
    handle_t h1 = graph.create_handle("GAT");
    handle_t h2 = graph.create_handle("AC");
    handle_t h3 = graph.create_handle("AC");
    handle_t h4 = graph.create_handle("AC");
    handle_t h5 = graph.create_handle("T");
    for (auto& h : {h2, h3, h4}) {
        graph.create_edge(h1, h);
        graph.create_edge(h, h5);
    }
    add_path(graph, "x", {h1, h2, h5});
    add_path(graph, "y", {h1, h3, h5});
    add_path(graph, "z", {h1, h3, h5});
    add_path(graph, "w", {h1, h4, h5});

    auto stats = collapse_and_check(graph);
    REQUIRE(stats.collapses == 1);
    REQUIRE(stats.bubbles == 1);
    REQUIRE(graph.get_node_count() == 3);
    // the node with the most steps is kept
    REQUIRE(graph.has_node(graph.get_id(h3)));
}

TEMPLATE_TEST_CASE("collapse_affixes() collapses shared suffixes", "[collapse_affixes]",
                   bdsg::HashGraph, bdsg::PackedGraph) {
    TestType graph;
    handle_t h1 = graph.create_handle("GAT");
    handle_t h2 = graph.create_handle("TTG");
    handle_t h3 = graph.create_handle("CAG");
    handle_t h4 = graph.create_handle("T");
    graph.create_edge(h1, h2);
    graph.create_edge(h1, h3);
    graph.create_edge(h2, h4);
    graph.create_edge(h3, h4);
    add_path(graph, "x", {h1, h2, h4});
    add_path(graph, "y", {h1, h3, h4});

    auto stats = collapse_and_check(graph);
    REQUIRE(stats.collapses == 1);
    REQUIRE(stats.bp_removed == 1);
    REQUIRE(graph.get_node_count() == 5);
}

TEMPLATE_TEST_CASE("collapse_affixes() follows a collapse with the next one", "[collapse_affixes]",
                   bdsg::HashGraph, bdsg::PackedGraph) {
    // the shared prefix runs on past the end of one node into the next
    TestType graph;
    handle_t h1 = graph.create_handle("GAT");
    handle_t h2 = graph.create_handle("AC");
    handle_t h3 = graph.create_handle("GTA");
    handle_t h4 = graph.create_handle("ACGTT");
    handle_t h5 = graph.create_handle("C");
    graph.create_edge(h1, h2);
    graph.create_edge(h2, h3);
    graph.create_edge(h3, h5);
    graph.create_edge(h1, h4);
    graph.create_edge(h4, h5);
    add_path(graph, "x", {h1, h2, h3, h5});
    add_path(graph, "y", {h1, h4, h5});

    auto stats = collapse_and_check(graph);
    REQUIRE(stats.collapses == 2);
    REQUIRE(stats.bp_removed == 4);
    REQUIRE(node_sequences(graph) == set<string>{"GAT", "AC", "GT", "A", "T", "C"});
}

TEMPLATE_TEST_CASE("collapse_affixes() leaves siblings with different parents alone", "[collapse_affixes]",
                   bdsg::HashGraph, bdsg::PackedGraph) {
    TestType graph;
    handle_t h1 = graph.create_handle("GAT");
    handle_t h2 = graph.create_handle("C");
    handle_t h3 = graph.create_handle("ACG");
    handle_t h4 = graph.create_handle("ACT");
    graph.create_edge(h1, h3);
    graph.create_edge(h1, h4);
    graph.create_edge(h2, h4);
    add_path(graph, "x", {h1, h3});
    add_path(graph, "y", {h1, h4});
    add_path(graph, "z", {h2, h4});
    string before = describe(graph);

    auto stats = collapse_and_check(graph);
    REQUIRE(stats.collapses == 0);
    REQUIRE(describe(graph) == before);
}

TEMPLATE_TEST_CASE("collapse_affixes() only collapses A, C, G and T, matching case", "[collapse_affixes]",
                   bdsg::HashGraph) {
    // a PackedGraph keeps only upper case ACGTN, so this is for graphs that keep the case
    TestType graph;
    handle_t h1 = graph.create_handle("GAT");
    handle_t n1 = graph.create_handle("NAC");
    handle_t n2 = graph.create_handle("NAG");
    handle_t a1 = graph.create_handle("ANA");
    handle_t a2 = graph.create_handle("ANC");
    handle_t l1 = graph.create_handle("acgt");
    handle_t l2 = graph.create_handle("acga");
    handle_t m1 = graph.create_handle("CCGT");
    handle_t m2 = graph.create_handle("Ccga");
    handle_t u1 = graph.create_handle("tGG");
    handle_t u2 = graph.create_handle("TGG");
    for (auto& h : {n1, n2, a1, a2, l1, l2, m1, m2, u1, u2}) {
        graph.create_edge(h1, h);
        add_path(graph, "p" + to_string(graph.get_id(h)), {h1, h});
    }

    auto stats = collapse_and_check(graph);
    REQUIRE(stats.collapses == 3);
    REQUIRE(stats.bp_removed == 1 + 3 + 1);
    REQUIRE(node_sequences(graph) == set<string>{"GAT", "NAC", "NAG", "A", "NA", "NC", "acg", "t", "a",
                                                 "C", "CGT", "cga", "tGG", "TGG"});
}

TEMPLATE_TEST_CASE("collapse_affixes() merges into a protected node that is the whole prefix", "[collapse_affixes]",
                   bdsg::HashGraph, bdsg::PackedGraph) {
    TestType graph;
    handle_t h1 = graph.create_handle("GAT");
    handle_t h2 = graph.create_handle("AC");
    handle_t h3 = graph.create_handle("ACGT");
    handle_t h4 = graph.create_handle("ACGA");
    handle_t h5 = graph.create_handle("T");
    for (auto& h : {h2, h3, h4}) {
        graph.create_edge(h1, h);
        graph.create_edge(h, h5);
    }
    add_path(graph, "ref", {h1, h2, h5});
    add_path(graph, "x", {h1, h3, h5});
    add_path(graph, "y", {h1, h4, h5});

    auto stats = collapse_and_check(graph);
    // AC into the reference node, then G
    REQUIRE(stats.collapses == 2);
    REQUIRE(stats.protected_kept == 0);
    REQUIRE(graph.get_sequence(graph.get_handle(graph.get_id(h2))) == "AC");
    REQUIRE(node_sequences(graph) == set<string>{"GAT", "AC", "G", "T", "A"});
}

TEMPLATE_TEST_CASE("collapse_affixes() never divides a protected node", "[collapse_affixes]",
                   bdsg::HashGraph, bdsg::PackedGraph) {
    TestType graph;
    handle_t h1 = graph.create_handle("GAT");
    handle_t h2 = graph.create_handle("ACGA");
    handle_t h3 = graph.create_handle("ACGT");
    handle_t h5 = graph.create_handle("T");
    for (auto& h : {h2, h3}) {
        graph.create_edge(h1, h);
        graph.create_edge(h, h5);
    }
    add_path(graph, "ref", {h1, h2, h5});
    add_path(graph, "x", {h1, h3, h5});

    SECTION("a protected node and one other are left alone") {
        string before = describe(graph);
        auto stats = collapse_and_check(graph);
        REQUIRE(stats.collapses == 0);
        REQUIRE(stats.protected_kept == 1);
        REQUIRE(describe(graph) == before);
    }

    SECTION("the others are collapsed without the protected node") {
        handle_t h4 = graph.create_handle("ACGC");
        graph.create_edge(h1, h4);
        graph.create_edge(h4, h5);
        add_path(graph, "y", {h1, h4, h5});
        auto stats = collapse_and_check(graph);
        REQUIRE(stats.collapses == 1);
        REQUIRE(stats.bp_removed == 3);
        REQUIRE(stats.protected_kept == 1);
        REQUIRE(node_sequences(graph) == set<string>{"GAT", "ACGA", "ACG", "T", "C"});
    }
}

TEMPLATE_TEST_CASE("collapse_affixes() never merges two protected nodes", "[collapse_affixes]",
                   bdsg::HashGraph, bdsg::PackedGraph) {
    TestType graph;
    handle_t h1 = graph.create_handle("GAT");
    handle_t h2 = graph.create_handle("A");
    handle_t h3 = graph.create_handle("A");
    handle_t h5 = graph.create_handle("T");
    for (auto& h : {h2, h3}) {
        graph.create_edge(h1, h);
        graph.create_edge(h, h5);
    }
    add_path(graph, "ref1", {h1, h2, h5});
    add_path(graph, "ref2", {h1, h3, h5});

    SECTION("two protected nodes are left alone") {
        string before = describe(graph);
        auto stats = collapse_and_check(graph);
        REQUIRE(stats.collapses == 0);
        // they share a prefix and a suffix
        REQUIRE(stats.protected_kept == 2);
        REQUIRE(describe(graph) == before);
    }

    SECTION("another node is merged into one of them") {
        handle_t h4 = graph.create_handle("AG");
        graph.create_edge(h1, h4);
        graph.create_edge(h4, h5);
        add_path(graph, "x", {h1, h4, h5});
        auto stats = collapse_and_check(graph);
        REQUIRE(stats.collapses == 1);
        REQUIRE(stats.protected_kept == 1);
        REQUIRE(graph.has_node(graph.get_id(h2)));
        REQUIRE(graph.has_node(graph.get_id(h3)));
        REQUIRE(graph.get_node_count() == 5);
    }
}

TEMPLATE_TEST_CASE("collapse_affixes() works on a node visited on its other strand", "[collapse_affixes]",
                   bdsg::HashGraph, bdsg::PackedGraph) {
    // an inversion: AAGG is stored as CCTT
    TestType graph;
    handle_t h1 = graph.create_handle("GAT");
    handle_t h2 = graph.create_handle("AACC");
    handle_t h3 = graph.create_handle("CCTT");
    handle_t h4 = graph.create_handle("T");
    graph.create_edge(h1, h2);
    graph.create_edge(h1, graph.flip(h3));
    graph.create_edge(h2, h4);
    graph.create_edge(graph.flip(h3), h4);
    add_path(graph, "x", {h1, h2, h4});
    add_path(graph, "y", {h1, graph.flip(h3), h4});
    add_path(graph, "z", {graph.flip(h4), h3, graph.flip(h1)});

    auto stats = collapse_and_check(graph);
    REQUIRE(stats.collapses == 1);
    REQUIRE(stats.bp_removed == 2);
    REQUIRE(graph.get_node_count() == 5);
}

TEMPLATE_TEST_CASE("collapse_affixes() skips a group with a node in it on both strands", "[collapse_affixes]",
                   bdsg::HashGraph, bdsg::PackedGraph) {
    // AT is its own reverse complement, and both strands of it follow GAT
    TestType graph;
    handle_t h1 = graph.create_handle("GAT");
    handle_t h2 = graph.create_handle("AT");
    graph.create_edge(h1, h2);
    graph.create_edge(h1, graph.flip(h2));
    add_path(graph, "x", {h1, h2});
    add_path(graph, "y", {h1, graph.flip(h2)});
    string before = describe(graph);

    auto stats = collapse_and_check(graph);
    REQUIRE(stats.collapses == 0);
    REQUIRE(stats.both_strands_kept == 1);
    REQUIRE(describe(graph) == before);
}

TEMPLATE_TEST_CASE("collapse_affixes() works with self loops", "[collapse_affixes]",
                   bdsg::HashGraph, bdsg::PackedGraph) {
    TestType graph;
    handle_t h1 = graph.create_handle("GAT");
    handle_t h2 = graph.create_handle("AC");
    handle_t h3 = graph.create_handle("AG");
    handle_t h4 = graph.create_handle("T");

    SECTION("a self loop on a node that is merged") {
        // 2 and 3 both follow 1 and 2
        graph.create_edge(h1, h2);
        graph.create_edge(h1, h3);
        graph.create_edge(h2, h2);
        graph.create_edge(h2, h3);
        graph.create_edge(h2, h4);
        graph.create_edge(h3, h4);
        add_path(graph, "x", {h1, h2, h2, h3, h4});
        add_path(graph, "y", {h1, h3, h4});
        add_path(graph, "z", {h1, h2, h2, h2, h4});
        auto stats = collapse_and_check(graph);
        REQUIRE(stats.collapses >= 1);
    }

    SECTION("a reversing self loop") {
        graph.create_edge(h1, h2);
        graph.create_edge(h1, h3);
        graph.create_edge(h2, graph.flip(h2));
        graph.create_edge(h3, h4);
        graph.create_edge(graph.flip(h1), h1);
        add_path(graph, "x", {h1, h2, graph.flip(h2), graph.flip(h1), h1, h3, h4});
        add_path(graph, "y", {h1, h3, h4});
        auto stats = collapse_and_check(graph);
        REQUIRE(stats.collapses == 1);
    }

    SECTION("a reversing self loop on a protected node") {
        graph.create_edge(h1, h2);
        graph.create_edge(h1, h3);
        graph.create_edge(h2, graph.flip(h2));
        graph.create_edge(h3, h4);
        add_path(graph, "ref", {h1, h2, graph.flip(h2), graph.flip(h1)});
        add_path(graph, "y", {h1, h3, h4});
        auto stats = collapse_and_check(graph);
        REQUIRE(stats.collapses == 0);
        REQUIRE(stats.protected_kept == 1);
    }
}

TEMPLATE_TEST_CASE("collapse_affixes() keeps circular paths where they start", "[collapse_affixes]",
                   bdsg::HashGraph, bdsg::PackedGraph) {
    TestType graph;
    handle_t h1 = graph.create_handle("T");
    handle_t h2 = graph.create_handle("A");
    handle_t h3 = graph.create_handle("A");
    handle_t h4 = graph.create_handle("G");
    graph.create_edge(h1, h2);
    graph.create_edge(h1, h3);
    graph.create_edge(h2, h4);
    graph.create_edge(h3, h4);
    graph.create_edge(h4, h1);
    // 2 is kept, as it has the lower ID, so x's last step moves
    add_path(graph, "x", {h4, h1, h3}, true);
    add_path(graph, "y", {h1, h2, h4});

    auto stats = collapse_and_check(graph);
    REQUIRE(stats.collapses == 1);
    REQUIRE(graph.get_is_circular(graph.get_path_handle("x")));
    REQUIRE(get<0>(path_steps(graph, "x").front()) == graph.get_id(h4));
}

TEMPLATE_TEST_CASE("collapse_affixes() keeps paths and protected nodes on random graphs", "[collapse_affixes]",
                   bdsg::HashGraph, bdsg::PackedGraph) {
    default_random_engine seeds(test_seed_source());
    for (size_t trial = 0; trial < 200; ++trial) {
        auto seed = seeds();
        TestType graph;
        default_random_engine generator(seed);
        build_random_graph(graph, generator);
        collapse_and_check(graph);

        // it does the same thing each time
        TestType again;
        default_random_engine same_generator(seed);
        build_random_graph(again, same_generator);
        collapse_and_check(again);
        REQUIRE(describe(graph) == describe(again));
    }
}

TEST_CASE("collapse_affixes() moves many steps in linear time", "[collapse_affixes]") {
    // Two siblings on a cycle that a path goes round many times
    bdsg::PackedGraph graph;
    handle_t h1 = graph.create_handle("GAT");
    handle_t h2 = graph.create_handle("ACGT");
    handle_t h3 = graph.create_handle("ACGA");
    graph.create_edge(h1, h2);
    graph.create_edge(h1, h3);
    graph.create_edge(h2, h1);
    graph.create_edge(h3, h1);
    path_handle_t path = graph.create_path_handle("x");
    size_t laps = 50000;
    for (size_t i = 0; i < laps; ++i) {
        graph.append_step(path, h1);
        graph.append_step(path, i % 2 ? h2 : h3);
    }
    auto stats = algorithms::collapse_affixes(&graph);
    REQUIRE(stats.collapses == 1);
    REQUIRE(graph.get_step_count(path) == laps * 3);
    REQUIRE(paths_follow_edges(graph));
}

}
}
