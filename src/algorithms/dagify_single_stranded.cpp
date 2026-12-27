/**
 * \file dagify_single_stranded.cpp
 *
 * This reproduces handlegraph::algorithms::dagify_from() (and the
 * strongly_connected_components() and single_stranded_orientation() it uses)
 * operation for operation on the into graph, so its output is the same, but
 * keeps per-handle state in vectors indexed by node ID instead of in hash
 * tables, and skips the subgraph and Eades layout for single-node components
 * without a self loop, which are most components when aligning between
 * anchors.
 *
 * Because no edge changes strand, single_stranded_orientation() would put
 * every node forward, so no node is reversed in the canonical orientation.
 */

#include "dagify_single_stranded.hpp"
#include "../subgraph.hpp"

#include <handlegraph/algorithms/dagify.hpp>
#include <handlegraph/algorithms/eades_algorithm.hpp>

#include <limits>
#include <stdexcept>
#include <unordered_set>

namespace vg {
namespace algorithms {

std::pair<std::unordered_map<nid_t, nid_t>, std::vector<handle_t>> dagify_from_single_stranded(
    const HandleGraph* graph,
    const std::vector<handle_t>& start_handles,
    DeletableHandleGraph* into,
    size_t min_preserved_path_length) {

    auto fall_back = [&]() {
        return handlegraph::algorithms::dagify_from(graph, start_handles, into, min_preserved_path_length);
    };

    size_t node_count = graph->get_node_count();
    if (node_count == 0) {
        return fall_back();
    }
    nid_t min_id = graph->min_node_id();
    nid_t max_id = graph->max_node_id();
    if (max_id < min_id || (size_t)(max_id - min_id) >= 4 * node_count + 1024) {
        // IDs too sparse for dense arrays.
        return fall_back();
    }
    size_t id_range = max_id - min_id + 1;

    auto node_index = [&](nid_t id) -> size_t {
        return id - min_id;
    };
    auto handle_index = [&](const handle_t& h) -> size_t {
        return (node_index(graph->get_id(h)) << 1) | (size_t) graph->get_is_reverse(h);
    };

    // Strongly connected components, as in
    // handlegraph::algorithms::strongly_connected_components().

    enum : uint8_t { PRE = 0, CURR, POST };
    std::vector<uint8_t> state(id_range * 2, PRE);
    std::vector<handle_t> roots(id_range * 2);
    std::vector<int64_t> discover_idx(id_range * 2, 0);
    std::vector<bool> on_stack(id_range * 2, false);
    std::vector<bool> already_used(id_range, false);
    std::vector<bool> self_loop(id_range, false);
    int64_t index = 0;
    std::vector<handle_t> stack;

    // Components, flattened; each multi-node one in the iteration order of
    // the unordered_set the library would have built for it.
    std::vector<nid_t> component_nodes;
    std::vector<size_t> component_starts;

    // Edge targets of the handles on the DFS path; a finished handle's are at
    // the end.
    std::vector<handle_t> edge_pool;
    struct Frame {
        handle_t handle;
        size_t start;
        size_t next;
        size_t end;
    };
    std::vector<Frame> frames;
    std::vector<nid_t> popped;
    bool single_stranded = true;

    auto discover = [&](const handle_t& h) {
        size_t hi = handle_index(h);
        state[hi] = CURR;
        size_t start = edge_pool.size();
        bool is_rev = graph->get_is_reverse(h);
        graph->follow_edges(h, false, [&](const handle_t& next) {
            nid_t next_id = graph->get_id(next);
            if (graph->get_is_reverse(next) != is_rev || next_id < min_id || next_id > max_id) {
                single_stranded = false;
                return false;
            }
            if (next == h) {
                self_loop[node_index(next_id)] = true;
            }
            edge_pool.push_back(next);
            return true;
        });
        frames.push_back({h, start, start, edge_pool.size()});
        roots[hi] = h;
        discover_idx[hi] = index++;
        stack.push_back(h);
        on_stack[hi] = true;
    };

    auto finish = [&](const Frame& frame) {
        const handle_t& trav = frame.handle;
        size_t ti = handle_index(trav);
        state[ti] = POST;
        for (size_t k = frame.start; k < frame.end; k++) {
            size_t ni = handle_index(edge_pool[k]);
            if (on_stack[ni]) {
                handle_t node_root = roots[ti];
                handle_t next_root = roots[ni];
                roots[ti] = discover_idx[handle_index(node_root)] < discover_idx[handle_index(next_root)] ?
                    node_root : next_root;
            }
        }
        if (roots[ti] == trav) {
            handle_t other;
            bool is_duplicate = false;
            popped.clear();
            do {
                other = stack.back();
                stack.pop_back();
                on_stack[handle_index(other)] = false;
                nid_t node_id = graph->get_id(other);
                if (already_used[node_index(node_id)]) {
                    is_duplicate = true;
                    break;
                }
                popped.push_back(node_id);
            } while (other != trav);
            if (!is_duplicate) {
                component_starts.push_back(component_nodes.size());
                if (popped.size() == 1) {
                    already_used[node_index(popped.front())] = true;
                    component_nodes.push_back(popped.front());
                } else {
                    std::unordered_set<nid_t> component;
                    for (const auto& id : popped) {
                        component.insert(id);
                    }
                    already_used[node_index(*component.begin())] = true;
                    component_nodes.insert(component_nodes.end(), component.begin(), component.end());
                }
            }
        }
    };

    auto dfs_single_source = [&](const handle_t& root) {
        if (state[handle_index(root)] != PRE) {
            return;
        }
        discover(root);
        while (!frames.empty() && single_stranded) {
            Frame& frame = frames.back();
            if (frame.next < frame.end) {
                handle_t target = edge_pool[frame.next++];
                if (state[handle_index(target)] == PRE) {
                    discover(target);
                }
            } else {
                Frame done = frame;
                frames.pop_back();
                finish(done);
                edge_pool.resize(done.start);
            }
        }
    };

    graph->for_each_handle([&](const handle_t& handle_fwd) {
        nid_t id = graph->get_id(handle_fwd);
        if (id < min_id || id > max_id) {
            single_stranded = false;
            return false;
        }
        dfs_single_source(handle_fwd);
        if (single_stranded) {
            dfs_single_source(graph->flip(handle_fwd));
        }
        return single_stranded;
    });
    if (!single_stranded) {
        // Nothing has been written to into yet.
        return fall_back();
    }
    component_starts.push_back(component_nodes.size());
    // Free the search state before building.
    std::vector<uint8_t>().swap(state);
    std::vector<handle_t>().swap(roots);
    std::vector<int64_t>().swap(discover_idx);
    std::vector<handle_t>().swap(edge_pool);

    // Duplicate the components, as in handlegraph's dagify_internal().
    //
    // The library's SCC routine can leave handles on its stack when it drops
    // a repeated component, and they can then join a later component, so a
    // node can be in more than one component. The library's injector, from
    // each handle to its copies in order, then collects copies from each, and
    // component_of keeps the last. We keep the same per-handle copy lists.

    std::unordered_map<nid_t, nid_t> translator;
    translator.reserve(node_count);
    std::vector<size_t> component_of(id_range, std::numeric_limits<size_t>::max());
    // Per handle: its list of copies (indexes into created).
    constexpr uint32_t NONE = std::numeric_limits<uint32_t>::max();
    std::vector<uint32_t> list_head(id_range * 2, NONE);
    std::vector<uint32_t> list_tail(id_range * 2, NONE);
    std::vector<uint32_t> list_size(id_range * 2, 0);
    // Per copy: the handle in the into graph, and the neighbours in its list.
    std::vector<handle_t> created;
    std::vector<uint32_t> list_next;
    std::vector<uint32_t> list_prev;
    created.reserve(node_count);

    auto copies = [&](const handle_t& h) -> size_t {
        return list_size[handle_index(h)];
    };
    auto first_copy = [&](const handle_t& h) -> handle_t {
        return created[list_head[handle_index(h)]];
    };
    auto last_copy = [&](const handle_t& h) -> handle_t {
        return created[list_tail[handle_index(h)]];
    };
    auto second_last_copy = [&](const handle_t& h) -> handle_t {
        return created[list_prev[list_tail[handle_index(h)]]];
    };
    auto make_copy = [&](const handle_t& original_handle) {
        handle_t new_handle = into->create_handle(graph->get_sequence(graph->forward(original_handle)));
        if (graph->get_is_reverse(original_handle)) {
            new_handle = into->flip(new_handle);
        }
        translator[into->get_id(new_handle)] = graph->get_id(original_handle);
        uint32_t k = created.size();
        created.push_back(new_handle);
        size_t hi = handle_index(original_handle);
        list_next.push_back(NONE);
        list_prev.push_back(list_tail[hi]);
        if (list_tail[hi] == NONE) {
            list_head[hi] = k;
        } else {
            list_next[list_tail[hi]] = k;
        }
        list_tail[hi] = k;
        list_size[hi]++;
    };

    std::vector<handle_t> layout;
    // Layout position of each node in the current component, and whether that
    // node is reversed in the layout.
    std::vector<uint32_t> layout_pos(id_range, 0);
    std::vector<bool> layout_rev(id_range, false);
    size_t component_count = component_starts.size() - 1;
    for (size_t i = 0; i < component_count; i++) {
        size_t begin = component_starts[i];
        size_t end = component_starts[i + 1];
        for (size_t k = begin; k < end; k++) {
            component_of[node_index(component_nodes[k])] = i;
        }

        if (end - begin == 1 && !self_loop[node_index(component_nodes[begin])]) {
            // The layout is the forward node with no edges inside the
            // component, so there is just the first copy, if not made yet.
            handle_t h = graph->get_handle(component_nodes[begin], false);
            if (copies(h) == 0) {
                make_copy(h);
            }
            continue;
        }

        SubHandleGraph subgraph(graph);
        for (size_t k = begin; k < end; k++) {
            subgraph.add_handle(graph->get_handle(component_nodes[k]));
        }
        layout = handlegraph::algorithms::eades_algorithm(&subgraph);
        if (graph->get_is_reverse(layout.front())) {
            for (int64_t a = 0, b = layout.size() - 1; a < b; a++, b--) {
                auto tmp = layout[a];
                layout[a] = subgraph.flip(layout[b]);
                layout[b] = subgraph.flip(tmp);
            }
            if (layout.size() % 2) {
                layout[layout.size() / 2] = subgraph.flip(layout[layout.size() / 2]);
            }
        }
        for (size_t p = 0; p < layout.size(); p++) {
            size_t n = node_index(graph->get_id(layout[p]));
            layout_pos[n] = p;
            layout_rev[n] = graph->get_is_reverse(layout[p]);
        }
        auto in_layout = [&](const handle_t& h) {
            return layout_rev[node_index(graph->get_id(h))] == graph->get_is_reverse(h);
        };
        auto ordering = [&](const handle_t& h) -> size_t {
            if (!in_layout(h)) {
                throw std::runtime_error("dagify_from_single_stranded: edge leaves component layout");
            }
            return layout_pos[node_index(graph->get_id(h))];
        };

        std::vector<std::vector<size_t>> forward_edges(layout.size());
        std::vector<std::pair<size_t, size_t>> backward_edges;
        subgraph.for_each_edge([&](const edge_t& edge) {
            size_t a, b;
            if (in_layout(edge.first)) {
                a = ordering(edge.first);
                b = ordering(edge.second);
            } else {
                a = ordering(subgraph.flip(edge.second));
                b = ordering(subgraph.flip(edge.first));
            }
            if (a < b) {
                forward_edges[a].push_back(b);
            } else {
                backward_edges.emplace_back(a, b);
            }
            return true;
        });

        std::vector<int64_t> distances(layout.size(), std::numeric_limits<int64_t>::max());
        std::vector<int64_t> next_distances(layout.size(), std::numeric_limits<int64_t>::max());
        for (const auto& bwd_edge : backward_edges) {
            distances[bwd_edge.first] = -subgraph.get_length(layout[bwd_edge.first]);
        }
        int64_t min_relaxed_dist = -1;
        for (size_t copy_num = 0; min_relaxed_dist < int64_t(min_preserved_path_length); copy_num++) {
            if (copy_num == copies(layout.front())) {
                for (const handle_t& original_handle : layout) {
                    make_copy(original_handle);
                }
                for (size_t a = 0; a < forward_edges.size(); a++) {
                    handle_t from = last_copy(layout[a]);
                    for (const size_t& b : forward_edges[a]) {
                        into->create_edge(from, last_copy(layout[b]));
                    }
                }
                if (copy_num > 0) {
                    for (const auto& bwd_edge : backward_edges) {
                        into->create_edge(second_last_copy(layout[bwd_edge.first]),
                                          last_copy(layout[bwd_edge.second]));
                    }
                }
            }
            for (size_t a = 0; a < distances.size(); a++) {
                if (distances[a] == std::numeric_limits<int64_t>::max()) {
                    continue;
                }
                int64_t dist_thru = distances[a] + subgraph.get_length(layout[a]);
                for (const size_t& b : forward_edges[a]) {
                    distances[b] = std::min(distances[b], dist_thru);
                }
            }
            min_relaxed_dist = std::numeric_limits<int64_t>::max();
            for (const auto& bwd_edge : backward_edges) {
                if (distances[bwd_edge.first] == std::numeric_limits<int64_t>::max()) {
                    continue;
                }
                int64_t dist_thru = distances[bwd_edge.first] + subgraph.get_length(layout[bwd_edge.first]);
                if (dist_thru < next_distances[bwd_edge.second]) {
                    next_distances[bwd_edge.second] = dist_thru;
                    min_relaxed_dist = std::min(min_relaxed_dist, dist_thru);
                }
            }
            distances = std::move(next_distances);
            next_distances.assign(distances.size(), std::numeric_limits<int64_t>::max());
        }
    }

    // Edges between components.
    graph->for_each_edge([&](const edge_t& canonical_edge) {
        if (component_of[node_index(graph->get_id(canonical_edge.first))] !=
            component_of[node_index(graph->get_id(canonical_edge.second))]) {
            edge_t edge = graph->get_is_reverse(canonical_edge.first) ?
                edge_t(graph->flip(canonical_edge.second), graph->flip(canonical_edge.first)) :
                canonical_edge;
            if (copies(edge.first) == 0) {
                throw std::runtime_error("dagify_from_single_stranded: edge source has no copies");
            }
            handle_t from = last_copy(edge.first);
            for (uint32_t k = list_head[handle_index(edge.second)]; k != NONE; k = list_next[k]) {
                into->create_edge(from, created[k]);
            }
        }
        return true;
    });

    // As in dagify_from(): translate the start handles and keep only what
    // oriented walks from them reach.
    std::vector<handle_t> into_start_handles;
    into_start_handles.reserve(start_handles.size());
    for (auto& h : start_handles) {
        if (copies(h) > 0) {
            into_start_handles.push_back(first_copy(h));
        } else {
            handle_t flipped = graph->flip(h);
            if (copies(flipped) == 0) {
                throw std::runtime_error("dagify_from_single_stranded: start handle has no copies");
            }
            into_start_handles.push_back(into->flip(last_copy(flipped)));
        }
    }

    nid_t into_min = into->min_node_id();
    nid_t into_max = into->max_node_id();
    size_t into_count = into->get_node_count();
    bool dense_into = into_count > 0 && into_max >= into_min && (size_t)(into_max - into_min) < 4 * into_count + 1024;
    std::vector<bool> reached_dense;
    std::unordered_set<handle_t> reached_sparse;
    if (dense_into) {
        reached_dense.resize((into_max - into_min + 1) * 2, false);
    }
    auto into_index = [&](const handle_t& h) -> size_t {
        return ((size_t)(into->get_id(h) - into_min) << 1) | (size_t) into->get_is_reverse(h);
    };
    auto mark = [&](const handle_t& h) -> bool {
        if (dense_into) {
            size_t k = into_index(h);
            if (reached_dense[k]) {
                return false;
            }
            reached_dense[k] = true;
            return true;
        }
        return reached_sparse.insert(h).second;
    };
    auto node_reached = [&](const handle_t& h) -> bool {
        if (dense_into) {
            size_t k = into_index(into->forward(h));
            return reached_dense[k] || reached_dense[k | 1];
        }
        return reached_sparse.count(into->forward(h)) || reached_sparse.count(into->flip(into->forward(h)));
    };
    std::vector<handle_t> to_visit;
    for (const auto& h : into_start_handles) {
        if (mark(h)) {
            to_visit.push_back(h);
        }
    }
    while (!to_visit.empty()) {
        handle_t h = to_visit.back();
        to_visit.pop_back();
        into->follow_edges(h, false, [&](const handle_t& next) {
            if (mark(next)) {
                to_visit.push_back(next);
            }
        });
    }

    std::vector<handle_t> to_remove;
    into->for_each_handle([&](const handle_t& h) {
        if (!node_reached(h)) {
            to_remove.push_back(h);
            translator.erase(into->get_id(h));
        }
    });
    for (const auto& h : to_remove) {
        into->destroy_handle(h);
    }

    return {std::move(translator), std::move(into_start_handles)};
}

}
}
