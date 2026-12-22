#pragma once

/**
 * \file dagify_single_stranded.hpp
 * A faster drop-in for handlegraph::algorithms::dagify_from() on graphs whose
 * edges never change strand, such as a StrandSplitGraph.
 */

#include "../handle.hpp"

#include <unordered_map>
#include <vector>

namespace vg {
namespace algorithms {

/**
 * Do exactly what handlegraph::algorithms::dagify_from() does, producing the
 * same nodes, IDs, edges (in the same order), translation and start handles in
 * the into graph, but with dense arrays in place of most hash tables and
 * without the per-component work for acyclic single nodes.
 *
 * Intended for graphs whose edges all join handles of the same orientation and
 * whose node IDs are reasonably dense. If the graph is not like that, this
 * calls handlegraph::algorithms::dagify_from() instead.
 */
std::pair<std::unordered_map<nid_t, nid_t>, std::vector<handle_t>> dagify_from_single_stranded(
    const HandleGraph* graph,
    const std::vector<handle_t>& start_handles,
    DeletableHandleGraph* into,
    size_t min_preserved_path_length);

}
}
