/// \file combine_extend_anchor_clipping.cpp
///
/// Unit tests for GraphCombiner cutting each chunk's paths at their anchors before trimming overlap.

#include "../../src/unittest/catch.hpp"
#include "../../src/combine.hpp"

#include <bdsg/hash_graph.hpp>

#include <memory>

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
    // Both chunks hold the anchor TT at [4, 6). The left chunk keeps it and loses GG after it;
    // the right chunk loses it, so the two meet at 6 with no overlap.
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

}
}
}
