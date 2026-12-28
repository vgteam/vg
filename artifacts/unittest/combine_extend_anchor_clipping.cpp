/// \file combine_extend_anchor_clipping.cpp
///
/// Unit tests for GraphCombiner cutting each chunk's paths at their anchors before trimming overlap.

#include "../../src/unittest/catch.hpp"
#include "../../src/combine.hpp"

#include <bdsg/hash_graph.hpp>

#include <map>
#include <memory>
#include <string>
#include <vector>

namespace vg {
namespace unittest {
namespace {

using namespace std;
using handlegraph::PathMetadata;
using handlegraph::PathSense;
using handlegraph::subrange_t;

/// A graph holding one node that GRCh38's chr1 reference path visits, covering `subrange`.
GraphCombiner::Input make_input(const string& name, const string& sequence, const subrange_t& subrange) {
    GraphCombiner::Input input;
    input.name = name;
    input.graph = make_unique<bdsg::HashGraph>();
    path_handle_t ref = input.graph->create_path(PathSense::REFERENCE, "GRCh38", "chr1", 0,
                                                 PathMetadata::NO_PHASE_BLOCK, subrange, false);
    input.graph->append_step(ref, input.graph->create_handle(sequence));
    return input;
}

TEST_CASE("GraphCombiner cuts chunks at their anchors before joining them", "[combine]") {
    // Both chunks hold the anchor TT at [4, 6). The left chunk loses GG after it, so the two
    // overlap by the anchor, which is then trimmed off the right chunk.
    GraphCombiner combiner(SeamPolicy::COORD_TRIM, false, false, "test");
    vector<GraphCombiner::Input> inputs;
    inputs.push_back(make_input("left", "AAAATTGG", subrange_t{0, 8}));
    inputs.push_back(make_input("right", "TTGGGGCC", subrange_t{4, 12}));

    SECTION("The anchor is kept once") {
        combiner.set_anchors({{"GRCh38.0", {{"chr1", 4, 6}}}});
        auto combined = combiner.combine(std::move(inputs));
        size_t path_count = 0;
        string sequence;
        combined->for_each_path_handle([&](const path_handle_t& p) {
            ++path_count;
            for (handle_t h : combined->scan_path(p)) {
                sequence += combined->get_sequence(h);
            }
        });
        REQUIRE(path_count == 1);
        REQUIRE(sequence == "AAAATTGGGGCC");
    }

    SECTION("A reference path with no anchors listed is an error") {
        combiner.set_anchors({{"HG002.1", {{"chr1", 4, 6}}}});
        REQUIRE_THROWS_AS(combiner.combine(std::move(inputs)), AnchorError);
    }
}

/// A graph in which GRCh38's and HG002's chr1 paths visit the same nodes, except where `ref` and `hap` differ.
/// Both paths cover `subrange`.
GraphCombiner::Input make_two_path_input(const string& name, const vector<string>& ref, const vector<string>& hap,
                                         const subrange_t& subrange) {
    GraphCombiner::Input input;
    input.name = name;
    input.graph = make_unique<bdsg::HashGraph>();
    path_handle_t ref_path = input.graph->create_path(PathSense::REFERENCE, "GRCh38", "chr1", 0,
                                                      PathMetadata::NO_PHASE_BLOCK, subrange, false);
    path_handle_t hap_path = input.graph->create_path(PathSense::HAPLOTYPE, "HG002", "chr1", 1, 0, subrange, false);
    handle_t last_ref;
    handle_t last_hap;
    for (size_t i = 0; i < ref.size(); ++i) {
        handle_t ref_node = input.graph->create_handle(ref[i]);
        handle_t hap_node = ref[i] == hap[i] ? ref_node : input.graph->create_handle(hap[i]);
        if (i > 0) {
            input.graph->create_edge(last_ref, ref_node);
            input.graph->create_edge(last_hap, hap_node);
        }
        input.graph->append_step(ref_path, ref_node);
        input.graph->append_step(hap_path, hap_node);
        last_ref = ref_node;
        last_hap = hap_node;
    }
    return input;
}

TEST_CASE("GraphCombiner joins chunks at anchors that variants directly follow", "[combine]") {
    // The anchors are TT at [4, 6) and CC at [10, 12). The paths differ in the base right after each one.
    // The middle chunk goes on past both of its anchors, so it is cut at both ends.
    GraphCombiner combiner(SeamPolicy::COORD_TRIM, false, false, "test");
    vector<GraphCombiner::Input> inputs;
    inputs.push_back(make_two_path_input("left", {"AAAA", "TT", "G"}, {"AAAA", "TT", "C"}, subrange_t{0, 7}));
    inputs.push_back(make_two_path_input("middle", {"AA", "TT", "G", "ACA", "CC", "T"},
                                         {"AA", "TT", "C", "ACA", "CC", "A"}, subrange_t{2, 13}));
    inputs.push_back(make_two_path_input("right", {"ACA", "CC", "T", "GGG"}, {"ACA", "CC", "A", "GGG"},
                                         subrange_t{7, 16}));
    vector<GraphCombiner::Anchor> anchors{{"chr1", 4, 6}, {"chr1", 10, 12}};
    combiner.set_anchors({{"GRCh38.0", anchors}, {"HG002.1", anchors}});

    auto combined = combiner.combine(std::move(inputs));
    map<string, string> sequences;
    combined->for_each_path_handle([&](const path_handle_t& p) {
        string& sequence = sequences[combined->get_sample_name(p)];
        for (handle_t h : combined->scan_path(p)) {
            sequence += combined->get_sequence(h);
        }
    });
    REQUIRE(combined->get_path_count() == 2);
    REQUIRE(sequences.at("GRCh38") == "AAAATTGACACCTGGG");
    REQUIRE(sequences.at("HG002") == "AAAATTCACACCAGGG");
}

}
}
}
