/// \file unittest/gfa_path_threads.cpp
///
/// Unit tests for writing GFA paths with several threads.

#include <sstream>
#include <string>
#include <vector>

#include "../../src/unittest/catch.hpp"
#include "../../src/gfa.hpp"

#include <bdsg/hash_graph.hpp>

namespace vg {
namespace unittest {

using namespace std;

/// Make a graph of nodes in a row, each joined to the next, with paths that
/// become P lines and paths that become W lines.
static bdsg::HashGraph make_graph_with_paths() {
    bdsg::HashGraph graph;
    vector<handle_t> nodes;
    for (size_t i = 0; i < 10; i++) {
        nodes.push_back(graph.create_handle(string(1 + i % 3, "ACGT"[i % 4])));
        if (i > 0) {
            graph.create_edge(nodes[i - 1], nodes[i]);
        }
    }

    // P lines: generic paths with 0 to 9 steps.
    for (size_t i = 0; i < 10; i++) {
        path_handle_t path = graph.create_path(PathSense::GENERIC, PathMetadata::NO_SAMPLE_NAME,
            "gene" + to_string(i), PathMetadata::NO_HAPLOTYPE, PathMetadata::NO_PHASE_BLOCK,
            PathMetadata::NO_SUBRANGE);
        for (size_t j = 0; j < i; j++) {
            graph.append_step(path, nodes[j]);
        }
    }

    // W line: a reference path over all nodes.
    path_handle_t reference = graph.create_path(PathSense::REFERENCE, "GRCh38", "chr1",
        PathMetadata::NO_HAPLOTYPE, PathMetadata::NO_PHASE_BLOCK, PathMetadata::NO_SUBRANGE);
    for (handle_t node : nodes) {
        graph.append_step(reference, node);
    }

    for (const string& sample : {"HG002", "HG003"}) {
        for (size_t haplotype = 1; haplotype <= 2; haplotype++) {
            // W line: a haplotype path over all nodes in reverse.
            path_handle_t walk = graph.create_path(PathSense::HAPLOTYPE, sample, "chr1",
                haplotype, 0, PathMetadata::NO_SUBRANGE);
            for (size_t j = nodes.size(); j > 0; j--) {
                graph.append_step(walk, graph.flip(nodes[j - 1]));
            }
            // P line: a haplotype path in a nonzero phase block.
            path_handle_t phased = graph.create_path(PathSense::HAPLOTYPE, sample, "chr2",
                haplotype, 1, PathMetadata::NO_SUBRANGE);
            for (size_t j = haplotype; j < haplotype + 4; j++) {
                graph.append_step(phased, nodes[j]);
            }
        }
    }

    return graph;
}

/// Write the paths of the graph as GFA lines and return them.
static string paths_as_gfa(const PathHandleGraph& graph, size_t threads, bool use_w_lines) {
    stringstream out;
    write_gfa_paths(&graph, out, {}, false, use_w_lines, threads);
    return out.str();
}

/// Return the number of lines of the given type, such as 'P' or 'W'.
static size_t count_lines(const string& gfa, char type) {
    size_t count = 0;
    stringstream in(gfa);
    string line;
    while (getline(in, line)) {
        if (!line.empty() && line[0] == type) {
            count++;
        }
    }
    return count;
}

TEST_CASE("Writing GFA paths with several threads gives the same lines as one thread", "[gfa][gfa_path_threads]") {
    bdsg::HashGraph graph = make_graph_with_paths();

    SECTION("With W lines") {
        string single = paths_as_gfa(graph, 1, true);
        // 10 generic and 4 phased paths, and the reference and 4 haplotypes.
        REQUIRE(count_lines(single, 'P') == 14);
        REQUIRE(count_lines(single, 'W') == 5);
        for (size_t threads : {2, 4}) {
            REQUIRE(paths_as_gfa(graph, threads, true) == single);
        }
    }

    SECTION("With P lines only") {
        string single = paths_as_gfa(graph, 1, false);
        REQUIRE(count_lines(single, 'P') == 19);
        for (size_t threads : {2, 4}) {
            REQUIRE(paths_as_gfa(graph, threads, false) == single);
        }
    }
}

}
}
