#ifndef VG_COVERAGE_ESTIMATE_HPP_INCLUDED
#define VG_COVERAGE_ESTIMATE_HPP_INCLUDED

/** \file coverage_estimate.hpp
 *
 * Estimates the sample's read coverage before any site is called, from the reads at sampled
 * positions of the reference.
 */

#include <string>
#include <vector>

#include "../src/handle.hpp"
#include "ploidy_regions.hpp"
#include "reference_path_table.hpp"
#include "site_read_source.hpp"

namespace vg::multipass {

using namespace std;

/// The least distance between two sampled positions, in reference bases.
constexpr size_t COVERAGE_SAMPLE_SPACING = 16384;
/// About the most positions sampled. Each is a fetch, and the median of this many is close to the
/// coverage.
constexpr size_t COVERAGE_MAX_SAMPLES = 400;
/// The fewest positions with reads whose median is taken as the coverage.
constexpr size_t COVERAGE_MIN_SAMPLES = 100;

/// A sample's read coverage of a diploid region, both copies together, estimated from its reads.
struct CoverageEstimate {
    /// The estimate, or 0 where there is none.
    double coverage = 0.0;
    /// How many of the sampled positions have reads. The coverage is the median over these.
    size_t covered = 0;
    /// How many positions were sampled.
    size_t sampled = 0;
};

/**
 * Estimate the sample's coverage before any site is called, from the reads at evenly spaced
 * positions of the reference paths `names`.
 *
 * Positions where the ploidy is not 2 are passed over: `paths` gives each path's ploidy and
 * offset, and `regions`, unless null, the ploidy by region. The coverage at a position is the
 * aligned bases of the reads on its node over the node's length. The estimate is the median over
 * the positions with reads. There is none where fewer than COVERAGE_MIN_SAMPLES positions, or
 * fewer than half of those sampled, have reads: the call is then too short, or its reads cover too
 * little of it, for the median to stand for the sample.
 *
 * The reads are fetched uncached and uncounted, so this changes neither the read-start tallies of
 * `reads` nor its off-panel candidates.
 */
CoverageEstimate estimate_coverage(const PathPositionHandleGraph& graph,
                                   const SiteReadSource& reads, const vector<string>& names,
                                   const ReferencePathTable& paths, const PloidyRegions* regions);

}

#endif
