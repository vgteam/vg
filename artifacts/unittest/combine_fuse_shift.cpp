/// \file combine_fuse_shift.cpp
///
/// Unit tests for GraphCombiner moving a path's start back when the seam is fused.

#include "../../src/unittest/catch.hpp"
#include "../../src/combine.hpp"

#include <bdsg/hash_graph.hpp>

#include <algorithm>
#include <memory>

namespace vg {
namespace unittest {
namespace {

using namespace std;

/// A GraphCombiner that can join chunks without merging the pieces afterwards.
class FuseShiftCombiner : public GraphCombiner {
public:
    explicit FuseShiftCombiner(bool fuse)
        : GraphCombiner(SeamPolicy::COORD_TRIM, fuse, false, "test") {
    }
    using GraphCombiner::combine_chunks;
    using GraphCombiner::dest;
};

TEST_CASE("combine_chunks moves a path's start back to the fused node's start when it fuses the seam", "[combine]") {
    bool fuse = GENERATE(false, true);
    CAPTURE(fuse);
    vector<GraphCombiner::Input> inputs(2);

    inputs[0].name = "left.pg";
    inputs[0].graph = make_unique<bdsg::HashGraph>();
    handle_t a1 = inputs[0].graph->create_handle("AAAA");
    handle_t a2 = inputs[0].graph->create_handle("CCCC");
    inputs[0].graph->create_edge(a1, a2);
    path_handle_t left = inputs[0].graph->create_path_handle("GRCh38#0#chr1[0-8]");
    inputs[0].graph->append_step(left, a1);
    inputs[0].graph->append_step(left, a2);

    // Overlaps the left chunk by CC, so trimming leaves GGGG at [8-12].
    inputs[1].name = "right.pg";
    inputs[1].graph = make_unique<bdsg::HashGraph>();
    path_handle_t right = inputs[1].graph->create_path_handle("GRCh38#0#chr1[6-12]");
    inputs[1].graph->append_step(right, inputs[1].graph->create_handle("CCGGGG"));

    FuseShiftCombiner combiner(fuse);
    combiner.combine_chunks(inputs);

    // Fusing joins GGGG onto the 4 bp CCCC node, so the right piece now starts where CCCC does.
    string right_name = fuse ? "GRCh38#0#chr1[4-12]" : "GRCh38#0#chr1[8-12]";
    REQUIRE(combiner.dest->has_path(right_name));
    REQUIRE(combiner.dest->has_path("GRCh38#0#chr1[0-8]"));
}

}
}
}
