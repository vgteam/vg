/** \file read_rate_windows.cpp
 *
 * The rate at which reads start near a site, counted in windows of the reference or of node
 * IDs, which the depth term expects of the site. Methods of
 * GraphAlignedAlleleLikelihoodCalculator.
 */

#include "allele_likelihood.hpp"

#include <algorithm>
#include <cstdint>
#include <map>
#include <mutex>
#include <unordered_set>
#include <utility>
#include <vector>

namespace vg {

using namespace std;

void GraphAlignedAlleleLikelihoodCalculator::set_rate_reference(
    const PathPositionHandleGraph* position_graph, const vector<path_handle_t>& reference_paths) {
    rate_graph = position_graph;
    rate_paths = reference_paths;
    std::scoped_lock guard(window_bp_mutex);
    ref_bucket_counts.clear();
    ref_window_rate.clear();
}

bool GraphAlignedAlleleLikelihoodCalculator::rate_position(const MaterializedSite& site,
                                                          const vector<nid_t>& fallback_nodes,
                                                          size_t& path_index,
                                                          int64_t& position) const {
    if (rate_graph == nullptr || rate_paths.empty()) {
        return false;
    }
    // Place a boundary node at the earliest step on the first listed reference path that visits
    // it. Path handles, not node IDs, choose among the steps, so the choice survives renumbering.
    auto place = [&](nid_t node_id) {
        if (!rate_graph->has_node(node_id)) {
            return false;
        }
        bool found = false;
        rate_graph->for_each_step_on_handle(rate_graph->get_handle(node_id), [&](const step_handle_t& step) {
            path_handle_t path = rate_graph->get_path_handle_of_step(step);
            for (size_t i = 0; i < rate_paths.size(); ++i) {
                if (rate_paths[i] != path) {
                    continue;
                }
                auto pos = (int64_t)rate_graph->get_position_of_step(step);
                if (!found || i < path_index || (i == path_index && pos < position)) {
                    path_index = i;
                    position = pos;
                    found = true;
                }
                break;
            }
        });
        return found;
    };
    if (place(graph.get_id(site.start)) || place(graph.get_id(site.end))) {
        return true;
    }
    return std::ranges::any_of(fallback_nodes, place);
}

GraphAlignedAlleleLikelihoodCalculator::WindowReadStats
GraphAlignedAlleleLikelihoodCalculator::StartCounts::stats() const {
    WindowReadStats result;
    result.start_rate = (reads <= 0.0 || bp == 0) ? 0.0 : reads / (double)bp;
    result.mean_read_length = length_count > 0 ? length_total / (double)length_count : 0.0;
    return result;
}

GraphAlignedAlleleLikelihoodCalculator::StartCounts
GraphAlignedAlleleLikelihoodCalculator::count_starts(const vector<nid_t>& nodes, size_t bp) const {
    StartCounts counts;
    counts.bp = bp;
    vector<nid_t> sorted(nodes);
    std::ranges::sort(sorted);
    const auto duplicates = std::ranges::unique(sorted);
    sorted.erase(duplicates.begin(), duplicates.end());
    if (sorted.empty()) {
        return counts;
    }

    // Count reads as they are counted at a site. Under `depth_effective_reads` each counts as
    // 1 - e_r, with the same clamps and the same `use_mismap_term` switch. Counting them
    // differently would put a constant factor between N and lambda.
    //
    // 1 - e_r depends on the MAPQ of the read alone, so we tally reads by MAPQ and sum the tallies
    // in MAPQ order. The sum then does not depend on the order the read source returns reads in,
    // which can change with its fetch window. The length total is a sum of whole numbers, exact
    // in a double, so its order does not change it.
    //
    // The read source counts the starts itself, so a source that fetches reads by node-ID window
    // can answer from tallies it made while fetching windows for the sites.
    double& length_total = counts.length_total;
    size_t& length_count = counts.length_count;
    map<int32_t, size_t> by_mapq;
    read_source.for_each_read_start(sorted, [&](int32_t mapq, size_t reads, size_t bases) {
        length_total += (double)bases;
        length_count += reads;
        by_mapq[mapq] += reads;
    });
    for (const auto& [mapq, reads] : by_mapq) {
        if (!params.depth_effective_reads) {
            counts.reads += (double)reads;
            continue;
        }
        double mismap = params.use_mismap_term
                            ? phred_to_prob((double)mapq)
                            : params.min_mismap_prob;
        counts.reads += (double)reads
                        * (1.0 - min(max(mismap, params.min_mismap_prob), params.max_mismap_prob));
    }
    return counts;
}

GraphAlignedAlleleLikelihoodCalculator::StartCounts
GraphAlignedAlleleLikelihoodCalculator::bucket_counts(size_t path_index, int64_t bucket) const {
    path_handle_t path = rate_paths[path_index];
    int64_t lo = bucket * RATE_BUCKET;
    int64_t hi = min((int64_t)rate_graph->get_path_length(path), lo + RATE_BUCKET);
    if (bucket < 0 || lo >= hi) {
        return StartCounts();
    }
    pair<size_t, int64_t> key(path_index, bucket);
    {
        std::scoped_lock guard(window_bp_mutex);
        auto found = ref_bucket_counts.find(key);
        if (found != ref_bucket_counts.end()) {
            return found->second;
        }
    }

    // Take the reference nodes whose step begins in [lo, hi), each once however often the path
    // visits it.
    vector<nid_t> nodes;
    size_t bp = 0;
    unordered_set<nid_t> seen;
    step_handle_t step = rate_graph->get_step_at_position(path, (size_t)lo);
    while (step != rate_graph->path_end(path)) {
        auto start = (int64_t)rate_graph->get_position_of_step(step);
        if (start >= hi) {
            break;
        }
        if (start >= lo) {
            handle_t handle = rate_graph->get_handle_of_step(step);
            nid_t id = rate_graph->get_id(handle);
            if (seen.insert(id).second) {
                nodes.push_back(id);
                bp += rate_graph->get_length(handle);
            }
        }
        step = rate_graph->get_next_step(step);
    }

    StartCounts counts = count_starts(nodes, bp);
    std::scoped_lock guard(window_bp_mutex);
    ref_bucket_counts[key] = counts;
    return counts;
}

GraphAlignedAlleleLikelihoodCalculator::WindowReadStats
GraphAlignedAlleleLikelihoodCalculator::local_read_stats(
    const MaterializedSite& site, const vector<nid_t>& fallback_nodes,
    const vector<pair<nid_t, nid_t>>& site_ranges) const {

    if (site_ranges.empty() || params.depth_ploidy <= 0) {
        return WindowReadStats();
    }
    size_t path_index = 0;
    int64_t position = 0;
    if (!rate_position(site, fallback_nodes, path_index, position)) {
        ++id_fallbacks;
        return id_window_read_stats(site_ranges);
    }
    int64_t bucket = position / RATE_BUCKET;
    pair<size_t, int64_t> key(path_index, bucket);
    {
        std::scoped_lock guard(window_bp_mutex);
        auto found = ref_window_rate.find(key);
        if (found != ref_window_rate.end()) {
            return found->second;
        }
    }

    // Take the site's bucket and one on each side, so that the window reaches at least a bucket
    // past the site in both directions.
    StartCounts counts;
    for (int64_t b = bucket - 1; b <= bucket + 1; ++b) {
        counts.add(bucket_counts(path_index, b));
    }
    WindowReadStats stats = counts.stats();
    std::scoped_lock guard(window_bp_mutex);
    ref_window_rate[key] = stats;
    return stats;
}

GraphAlignedAlleleLikelihoodCalculator::WindowReadStats
GraphAlignedAlleleLikelihoodCalculator::id_window_read_stats(
    const vector<pair<nid_t, nid_t>>& site_ranges) const {

    nid_t lo = site_ranges.front().first;
    for (const auto& [range_start, range_end] : site_ranges) {
        lo = min(lo, range_start);
    }
    auto window_index = (size_t)(lo / RATE_ID_WINDOW);
    {
        std::scoped_lock guard(window_bp_mutex);
        auto found = window_rate.find(window_index);
        if (found != window_rate.end()) {
            return found->second;
        }
    }

    nid_t first = (nid_t)window_index * RATE_ID_WINDOW;
    nid_t last = first + RATE_ID_WINDOW - 1;

    // Ask the graph which IDs are nodes, since node IDs need not be dense.
    vector<nid_t> nodes;
    size_t bp = 0;
    for (nid_t id = first; id <= last; ++id) {
        if (graph.has_node(id)) {
            nodes.push_back(id);
            bp += graph.get_length(graph.get_handle(id));
        }
    }

    WindowReadStats stats = count_starts(nodes, bp).stats();
    std::scoped_lock guard(window_bp_mutex);
    window_rate[window_index] = stats;
    return stats;
}

}
