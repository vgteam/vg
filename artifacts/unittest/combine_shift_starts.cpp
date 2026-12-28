/// \file combine_shift_starts.cpp
///
/// Unit tests for GraphCombiner::shift_coordinates.

#include "../../src/unittest/catch.hpp"
#include "../../src/combine.hpp"

#include <bdsg/hash_graph.hpp>

#include <map>
#include <memory>

namespace vg {
namespace unittest {
namespace {

using namespace std;

/// A GraphCombiner whose shift_coordinates these tests can call.
class ShiftStartsCombiner : public GraphCombiner {
public:
    ShiftStartsCombiner()
        : GraphCombiner(SeamPolicy::COORD_TRIM, false, false, "test") {
    }
    using GraphCombiner::Chunk;
    using GraphCombiner::shift_coordinates;
};

/// Make a chunk holding one path with the given name over one 4 bp node.
ShiftStartsCombiner::Chunk chunk_with_path(const string& path_name) {
    ShiftStartsCombiner::Chunk chunk;
    chunk.name = "right.pg";
    chunk.graph = make_unique<bdsg::HashGraph>();
    handle_t node = chunk.graph->create_handle("ACGT");
    path_handle_t path = chunk.graph->create_path_handle(path_name);
    chunk.graph->append_step(path, node);
    return chunk;
}

TEST_CASE("shift_coordinates moves a path's start back by a negative shift", "[combine]") {
    ShiftStartsCombiner combiner;
    ShiftStartsCombiner::Chunk chunk = chunk_with_path("GRCh38#0#chr1[10-14]");
    path_handle_t path = chunk.graph->get_path_handle("GRCh38#0#chr1[10-14]");
    vector<path_handle_t> shifted = combiner.shift_coordinates(chunk, {{path, -3}});
    REQUIRE(shifted.size() == 1);
    // Only the start moves; the end stays where it was.
    REQUIRE(chunk.graph->get_path_name(shifted[0]) == "GRCh38#0#chr1[7-14]");
    REQUIRE(chunk.graph->get_path_count() == 1);
}

TEST_CASE("shift_coordinates throws if a shift would put a path's start before 0", "[combine]") {
    ShiftStartsCombiner combiner;
    ShiftStartsCombiner::Chunk chunk = chunk_with_path("GRCh38#0#chr1[2-6]");
    path_handle_t path = chunk.graph->get_path_handle("GRCh38#0#chr1[2-6]");
    REQUIRE_THROWS_AS(combiner.shift_coordinates(chunk, {{path, -3}}), ChunkOverlapError);
    REQUIRE_THROWS_WITH(combiner.shift_coordinates(chunk, {{path, -3}}), Catch::Contains("before 0"));
}

}
}
}
