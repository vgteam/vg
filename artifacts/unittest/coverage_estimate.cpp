/// \file coverage_estimate.cpp
///
/// Unit tests for the estimate of the sample's coverage that the off-panel call bar is scaled by.

#include <sstream>
#include <string>
#include <vector>

#include <bdsg/hash_graph.hpp>
#include <bdsg/overlays/path_position_overlays.hpp>

#include "../../src/unittest/catch.hpp"
#include "../coverage_estimate.hpp"
#include "../in_memory_read_source.hpp"

namespace vg {
namespace unittest {

using namespace std;
using namespace vg::multipass;

/// A path of nodes one sampling interval long, so that each node is sampled once, and its reads.
struct CoverageFixture {
    bdsg::HashGraph graph;
    InMemorySiteReadSource reads;
    vector<handle_t> nodes;
    const string name = "chr1";

    explicit CoverageFixture(size_t n_nodes) {
        const path_handle_t path = graph.create_path_handle(name);
        for (size_t i = 0; i < n_nodes; ++i) {
            nodes.push_back(graph.create_handle(string(COVERAGE_SAMPLE_SPACING, 'A')));
            graph.append_step(path, nodes.back());
        }
    }

    /// Cover the nodes from `first` up to `last` `depth` times, each read on half of one node.
    void cover(size_t first, size_t last, size_t depth) {
        for (size_t i = first; i < last; ++i) {
            for (size_t r = 0; r < 2 * depth; ++r) {
                Alignment aln;
                aln.set_name(to_string(i) + "_" + to_string(r));
                aln.set_mapping_quality(60);
                Mapping* mapping = aln.mutable_path()->add_mapping();
                mapping->mutable_position()->set_node_id(graph.get_id(nodes[i]));
                Edit* edit = mapping->add_edit();
                edit->set_from_length(COVERAGE_SAMPLE_SPACING / 2);
                edit->set_to_length(COVERAGE_SAMPLE_SPACING / 2);
                reads.add(aln);
            }
        }
    }

    CoverageEstimate estimate(int ploidy = 2, const PloidyRegions* regions = nullptr) {
        bdsg::PositionOverlay positions(&graph);
        return estimate_coverage(positions, reads, {name},
                                 ReferencePathTable({name}, {}, {ploidy}), regions);
    }
};

TEST_CASE("The coverage estimate is the median depth of the sampled positions with reads",
          "[coverage_estimate]") {
    CoverageFixture fixture(COVERAGE_MIN_SAMPLES + 40);
    fixture.cover(0, COVERAGE_MIN_SAMPLES, 5);
    // A few collapsed repeats, and nodes with no reads, do not move it.
    fixture.cover(COVERAGE_MIN_SAMPLES, COVERAGE_MIN_SAMPLES + 20, 50);
    const CoverageEstimate estimate = fixture.estimate();
    REQUIRE(estimate.sampled == COVERAGE_MIN_SAMPLES + 40);
    REQUIRE(estimate.covered == COVERAGE_MIN_SAMPLES + 20);
    REQUIRE(estimate.coverage == 5.0);
}

TEST_CASE("There is no coverage estimate from too few positions with reads",
          "[coverage_estimate]") {
    SECTION("A short call") {
        CoverageFixture fixture(COVERAGE_MIN_SAMPLES - 1);
        fixture.cover(0, COVERAGE_MIN_SAMPLES - 1, 5);
        const CoverageEstimate estimate = fixture.estimate();
        REQUIRE(estimate.covered == COVERAGE_MIN_SAMPLES - 1);
        REQUIRE(estimate.coverage == 0.0);
    }
    SECTION("Reads on less than half of the call") {
        CoverageFixture fixture(2 * COVERAGE_MIN_SAMPLES + 1);
        fixture.cover(0, COVERAGE_MIN_SAMPLES, 5);
        const CoverageEstimate estimate = fixture.estimate();
        REQUIRE(estimate.covered == COVERAGE_MIN_SAMPLES);
        REQUIRE(estimate.coverage == 0.0);
    }
}

TEST_CASE("The coverage estimate passes over positions that are not diploid",
          "[coverage_estimate]") {
    // The larger part of the path is haploid, at half the depth.
    CoverageFixture fixture(2 * COVERAGE_MIN_SAMPLES + 50);
    fixture.cover(0, COVERAGE_MIN_SAMPLES, 6);
    fixture.cover(COVERAGE_MIN_SAMPLES, 2 * COVERAGE_MIN_SAMPLES + 50, 3);
    REQUIRE(fixture.estimate().coverage == 3.0);

    istringstream bed("chr1\t" + to_string(COVERAGE_MIN_SAMPLES * COVERAGE_SAMPLE_SPACING) + "\t"
                      + to_string((2 * COVERAGE_MIN_SAMPLES + 50) * COVERAGE_SAMPLE_SPACING)
                      + "\t1\n");
    const PloidyRegions regions(bed, "test");
    const CoverageEstimate estimate = fixture.estimate(2, &regions);
    REQUIRE(estimate.sampled == COVERAGE_MIN_SAMPLES);
    REQUIRE(estimate.coverage == 6.0);

    // A haploid path gives no estimate at all.
    REQUIRE(fixture.estimate(1).sampled == 0);
    REQUIRE(fixture.estimate(1).coverage == 0.0);
}

}
}
