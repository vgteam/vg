/// \file combine_circular_pieces.cpp
///
/// Unit tests for GraphCombiner rejecting a piece of a path that is marked circular.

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

/// A GraphCombiner whose input check these tests can call.
class CircularPieceCombiner : public GraphCombiner {
public:
    explicit CircularPieceCombiner(bool phase_block_is_offset)
        : GraphCombiner(SeamPolicy::RENUMBER, false, phase_block_is_offset, "test") {
    }
    using GraphCombiner::Chunk;
    using GraphCombiner::validate_input;
};

/// Make an input holding one circular path with the given metadata over one node.
CircularPieceCombiner::Chunk circular_input(const PathSense& sense, const string& sample,
                                            size_t haplotype, size_t phase_block,
                                            const subrange_t& subrange) {
    CircularPieceCombiner::Chunk input;
    input.name = "circle.pg";
    input.graph = make_unique<bdsg::HashGraph>();
    handle_t node = input.graph->create_handle("ACGT");
    path_handle_t path = input.graph->create_path(sense, sample, "chrM", haplotype, phase_block,
                                                  subrange, true);
    input.graph->append_step(path, node);
    return input;
}

TEST_CASE("validate_input rejects a circular path with a subrange", "[combine]") {
    CircularPieceCombiner combiner(false);
    auto input = circular_input(PathSense::REFERENCE, "GRCh38", 0, PathMetadata::NO_PHASE_BLOCK,
                                subrange_t{100, 104});
    REQUIRE_THROWS_AS(combiner.validate_input(input), InputConflictError);
    REQUIRE_THROWS_WITH(combiner.validate_input(input),
                        Catch::Contains("is part of a longer path, so it cannot be circular"));
}

TEST_CASE("validate_input rejects a circular haplotype whose phase block is read as its start coordinate", "[combine]") {
    CircularPieceCombiner combiner(true);
    auto input = circular_input(PathSense::HAPLOTYPE, "HG002", 1, 5, PathMetadata::NO_SUBRANGE);
    REQUIRE_THROWS_AS(combiner.validate_input(input), InputConflictError);
    REQUIRE_THROWS_WITH(combiner.validate_input(input), Catch::Contains("HG002#1#chrM#5"));
    REQUIRE_THROWS_WITH(combiner.validate_input(input), Catch::Contains("cannot be circular"));
}

TEST_CASE("validate_input accepts a circular haplotype whose phase block is read as a start coordinate of 0", "[combine]") {
    CircularPieceCombiner combiner(true);
    auto input = circular_input(PathSense::HAPLOTYPE, "HG002", 1, 0, PathMetadata::NO_SUBRANGE);
    REQUIRE_NOTHROW(combiner.validate_input(input));
}

TEST_CASE("validate_input accepts a circular haplotype whose phase block is only a number", "[combine]") {
    CircularPieceCombiner combiner(false);
    auto input = circular_input(PathSense::HAPLOTYPE, "HG002", 1, 0, PathMetadata::NO_SUBRANGE);
    REQUIRE_NOTHROW(combiner.validate_input(input));
}

TEST_CASE("validate_input accepts a whole circular path", "[combine]") {
    CircularPieceCombiner combiner(true);
    auto input = circular_input(PathSense::REFERENCE, "GRCh38", 0, PathMetadata::NO_PHASE_BLOCK,
                                PathMetadata::NO_SUBRANGE);
    REQUIRE_NOTHROW(combiner.validate_input(input));
}

}
}
}
