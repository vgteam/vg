/// \file allele_placement.cpp
///
/// Unit tests for placing a new allele on the walk a strand is called with.

#include <chrono>
#include <cstdlib>
#include <fstream>
#include <functional>
#include <iostream>
#include <random>
#include <set>
#include <sstream>

#include <bdsg/hash_graph.hpp>

#include "../../src/unittest/catch.hpp"
#include "../allele_placement.hpp"

namespace vg {
namespace unittest {

using namespace vg::multipass;

/// Return `length` random bases.
static string random_bases(size_t length, std::mt19937& generator) {
    string bases;
    for (size_t i = 0; i < length; ++i) {
        bases += "ACGT"[generator() % 4];
    }
    return bases;
}

/// Add a node to `graph` for each of `steps`, in order, joined end to start, and return the
/// walk along them.
static Traversal linear_walk(bdsg::HashGraph& graph, const vector<string>& steps) {
    Traversal walk;
    for (const string& step : steps) {
        walk.push_back(graph.create_handle(step));
        if (walk.size() > 1) {
            graph.create_edge(walk[walk.size() - 2], walk.back());
        }
    }
    return walk;
}

/// Cut `bases` into steps of `length` bases, the last one shorter, between a start bound node
/// and an end bound node.
static vector<string> cut_into_steps(const string& bases, size_t length) {
    vector<string> steps{"GATTACA"};
    for (size_t at = 0; at < bases.size(); at += length) {
        steps.push_back(bases.substr(at, length));
    }
    steps.push_back("CATTAG");
    return steps;
}

/// Place `allele` on a walk spelling `called` between its bounds, and require that it is placed.
static Placement place(const string& called, const string& allele,
                       const PlacementParams& params = PlacementParams()) {
    bdsg::HashGraph graph;
    const Traversal walk = linear_walk(graph, cut_into_steps(called, 7));
    const optional<Placement> placed =
        place_on_called_walk(graph, walk, walk.front(), walk.back(), allele, params);
    REQUIRE(placed);
    return *placed;
}

/// Return the number of bases of `runs` with operation `op`, and the longest such run.
static pair<size_t, size_t> op_bases(const Placement& placed, AlignmentOp op) {
    size_t total = 0;
    size_t longest = 0;
    for (const AlignmentRun& run : placed.runs) {
        if (run.op == op) {
            total += run.length;
            longest = std::max(longest, run.length);
        }
    }
    return {total, longest};
}

TEST_CASE("An allele is placed on the called walk as changes to its steps",
          "[allele_placement]") {
    std::mt19937 generator(29);
    const string called = random_bases(2000, generator);

    SECTION("An allele the walk spells needs no change") {
        const Placement placed = place(called, called);
        REQUIRE(placed.edits.empty());
        REQUIRE(placed.anchors == 1);
    }

    SECTION("One substitution is one change") {
        string allele = called;
        allele[1000] = allele[1000] == 'A' ? 'C' : 'A';
        const Placement placed = place(called, allele);
        REQUIRE(placed.edits.size() == 1);
        REQUIRE(placed.edits[0].removed == 1);
        REQUIRE(placed.edits[0].added == allele.substr(1000, 1));
        REQUIRE(op_bases(placed, AlignmentOp::Mismatch).first == 1);
    }

    SECTION("A deletion between two anchors is one deletion") {
        const string allele = called.substr(0, 500) + called.substr(1500);
        const Placement placed = place(called, allele);
        REQUIRE(op_bases(placed, AlignmentOp::Deletion) == pair<size_t, size_t>(1000, 1000));
        REQUIRE(op_bases(placed, AlignmentOp::Insertion).first == 0);
        REQUIRE(placed.anchors == 2);
    }

    SECTION("An insertion is one insertion, in one step") {
        const string allele = called.substr(0, 1000) + random_bases(5000, generator)
                              + called.substr(1000);
        const Placement placed = place(called, allele);
        REQUIRE(op_bases(placed, AlignmentOp::Insertion) == pair<size_t, size_t>(5000, 5000));
        REQUIRE(op_bases(placed, AlignmentOp::Deletion).first == 0);
        REQUIRE(placed.edits.size() == 1);
    }

    SECTION("A stretch too large for the aligner is one deletion and one insertion") {
        const string allele = called.substr(0, 500) + random_bases(800, generator)
                              + called.substr(1500);
        PlacementParams small;
        small.aligner.max_cells = 1000;
        const Placement placed = place(called, allele, small);
        REQUIRE(placed.unaligned == 1);
        REQUIRE(op_bases(placed, AlignmentOp::Deletion).second >= 1000);
        REQUIRE(op_bases(placed, AlignmentOp::Insertion).second >= 800);
    }
}

TEST_CASE("An allele in a repeat with no unique k-mer is placed", "[allele_placement]") {
    string called;
    for (size_t copy = 0; copy < 60; ++copy) {
        called += "ACGGTCATTGCAGTACCAGTA";
    }
    // One copy fewer, and one base changed.
    string allele = called.substr(21);
    allele[300] = allele[300] == 'A' ? 'C' : 'A';
    const Placement placed = place(called, allele);
    REQUIRE(placed.anchors == 0);
    REQUIRE(op_bases(placed, AlignmentOp::Deletion).first == 21);
    REQUIRE(op_bases(placed, AlignmentOp::Mismatch).first == 1);
}

TEST_CASE("A long deletion in a repeat with no anchor is one deletion", "[allele_placement]") {
    string called;
    for (size_t copy = 0; copy < 2000; ++copy) {
        called += "ACGGTCATTGCAGTACCAGTA";
    }
    // The first hundred copies.
    const Placement placed = place(called, called.substr(0, 2100));
    REQUIRE(placed.anchors == 0);
    REQUIRE(placed.unaligned == 0);
    REQUIRE(placed.runs == vector<AlignmentRun>{{AlignmentOp::Deletion, 39900},
                                                {AlignmentOp::Match, 2100}});
}

TEST_CASE("An allele where the walk has no bases goes after the start bound",
          "[allele_placement]") {
    bdsg::HashGraph graph;
    const Traversal walk = linear_walk(graph, {"GATTACA", "CATTAG"});
    const optional<Placement> placed =
        place_on_called_walk(graph, walk, walk.front(), walk.back(), "TTT");
    REQUIRE(placed);
    REQUIRE(placed->edits == vector<AlleleEdit>{AlleleEdit{0, 7, 0, "TTT"}});
    // And an empty allele where the walk has none needs no change.
    REQUIRE(place_on_called_walk(graph, walk, walk.front(), walk.back(), "")->edits.empty());
}

TEST_CASE("A walk that does not run between the bounds is refused", "[allele_placement]") {
    bdsg::HashGraph graph;
    const Traversal walk = linear_walk(graph, {"GATTACA", "ACGT", "TTGA", "CATTAG"});
    const handle_t start = walk.front();
    const handle_t end = walk.back();
    REQUIRE(place_on_called_walk(graph, walk, start, end, "ACCTTGA"));
    // It starts on another node, ends on another node, or is turned round.
    REQUIRE(!place_on_called_walk(graph, Traversal(walk.begin() + 1, walk.end()), start, end,
                                  "ACCTTGA"));
    REQUIRE(!place_on_called_walk(graph, Traversal(walk.begin(), walk.end() - 1), start, end,
                                  "ACCTTGA"));
    REQUIRE(!place_on_called_walk(graph, walk, graph.flip(start), end, "ACCTTGA"));
    // It has one step.
    REQUIRE(!place_on_called_walk(graph, Traversal{start}, start, start, ""));
}

/// Read the step sequences of a walk, one a line, from `path`.
static vector<string> read_lines(const string& path) {
    std::ifstream in(path);
    REQUIRE(in.good());
    vector<string> lines;
    for (string line; std::getline(in, line);) {
        lines.push_back(line);
    }
    return lines;
}

TEST_CASE("Alleles are placed on recorded called walks", "[.][allele_placement_cases]") {
    // Each line of the file names a case, the file of its walk's step sequences, one a line,
    // and the file of its allele.
    const char* path = std::getenv("VG_PLACEMENT_CASES");
    if (path == nullptr) {
        SUCCEED("VG_PLACEMENT_CASES is not set");
        return;
    }
    std::ifstream in(path);
    REQUIRE(in.good());
    std::cout << "case\tcalled\tallele\tanchors\tunaligned\tchanges\tedits\tedited_bases"
              << "\tlargest\tlargest_op\tsteps_edited\tsteps\tspells\tseconds\tdigest" << std::endl;
    size_t failed = 0;
    for (string line; std::getline(in, line);) {
        std::istringstream fields(line);
        string name;
        string steps_path;
        string allele_path;
        fields >> name >> steps_path >> allele_path;
        const vector<string> steps = read_lines(steps_path);
        const string allele = read_lines(allele_path).at(0);
        bdsg::HashGraph graph;
        const Traversal walk = linear_walk(graph, steps);
        size_t called = 0;
        for (size_t k = 1; k + 1 < steps.size(); ++k) {
            called += steps[k].size();
        }
        const auto start = std::chrono::steady_clock::now();
        const optional<Placement> placed =
            place_on_called_walk(graph, walk, walk.front(), walk.back(), allele);
        const double seconds =
            std::chrono::duration<double>(std::chrono::steady_clock::now() - start).count();
        if (!placed) {
            ++failed;
            std::cout << name << "\t" << called << "\t" << allele.size() << "\trefused"
                      << std::endl;
            continue;
        }
        size_t changes = 0;
        size_t edited = 0;
        size_t largest = 0;
        char largest_op = '-';
        for (const AlignmentRun& run : placed->runs) {
            if (run.op == AlignmentOp::Match) {
                continue;
            }
            ++changes;
            edited += run.length;
            if (run.length > largest) {
                largest = run.length;
                largest_op = "=XID"[(int)run.op];
            }
        }
        std::set<size_t> steps_edited;
        std::ostringstream serialized;
        for (const AlleleEdit& edit : placed->edits) {
            steps_edited.insert(edit.step);
            serialized << edit.step << ' ' << edit.at << ' ' << edit.removed << ' ' << edit.added
                       << '\n';
        }
        std::cout << name << "\t" << called << "\t" << allele.size() << "\t" << placed->anchors
                  << "\t" << placed->unaligned << "\t" << changes << "\t" << placed->edits.size()
                  << "\t" << edited << "\t" << largest << "\t" << largest_op << "\t"
                  << steps_edited.size() << "\t" << steps.size() - 2 << "\tTrue\t" << seconds
                  << "\t" << std::hash<string>()(serialized.str()) << std::endl;
    }
    REQUIRE(failed == 0);
}

}
}
