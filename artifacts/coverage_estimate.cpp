#include "coverage_estimate.hpp"

#include <algorithm>
#include <map>

#include "../src/path.hpp"
#include "../src/statistics.hpp"

namespace vg::multipass {

CoverageEstimate estimate_coverage(const PathPositionHandleGraph& graph,
                                   const SiteReadSource& reads, const vector<string>& names,
                                   const ReferencePathTable& paths, const PloidyRegions* regions) {
    size_t total = 0;
    for (const string& name : names) {
        total += graph.get_path_length(graph.get_path_handle(name));
    }
    const size_t spacing = std::max(COVERAGE_SAMPLE_SPACING, total / COVERAGE_MAX_SAMPLES);

    // The spacing runs on from one path to the next, so that short paths are sampled too.
    vector<handle_t> sampled;
    size_t next = spacing / 2;
    for (const string& name : names) {
        const path_handle_t path = graph.get_path_handle(name);
        const size_t length = graph.get_path_length(path);
        for (; next < length; next += spacing) {
            int ploidy = paths.ploidy_of(name);
            if (regions != nullptr) {
                ploidy = regions->ploidy_at(name, (int64_t)next, (int64_t)paths.offset_of(name),
                                            ploidy);
            }
            if (ploidy == 2) {
                sampled.push_back(
                    graph.get_handle_of_step(graph.get_step_at_position(path, next)));
            }
        }
        next -= length;
    }

    vector<double> depths(sampled.size(), 0.0);
#pragma omp parallel for schedule(dynamic, 1)
    for (size_t i = 0; i < sampled.size(); ++i) {
        const nid_t node = graph.get_id(sampled[i]);
        size_t bases = 0;
        reads.for_each_read_uncounted({{node, node}}, [&](const SiteRead& read) {
            for (const Mapping& mapping : read.aln->path().mapping()) {
                if (mapping.position().node_id() == node) {
                    bases += mapping_from_length(mapping);
                }
            }
        });
        depths[i] = (double)bases / (double)graph.get_length(sampled[i]);
    }

    // The number of positions with each depth above 0.
    map<double, size_t> positions_with;
    for (double depth : depths) {
        if (depth > 0.0) {
            ++positions_with[depth];
        }
    }
    CoverageEstimate estimate;
    estimate.sampled = sampled.size();
    const SummaryStatistics statistics = summary_statistics(positions_with);
    estimate.covered = statistics.number_of_values;
    if (estimate.covered >= COVERAGE_MIN_SAMPLES && 2 * estimate.covered >= estimate.sampled) {
        estimate.coverage = statistics.median;
    }
    return estimate;
}

}
