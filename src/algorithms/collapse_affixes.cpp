/**
 * \file collapse_affixes.cpp
 *
 * Collapse shared affixes of sibling nodes without adding or removing walks, in place.
 */

#include "collapse_affixes.hpp"

#include <algorithm>
#include <deque>
#include <limits>
#include <map>
#include <stdexcept>
#include <unordered_set>

namespace vg {
namespace algorithms {

using namespace std;

namespace {

inline bool is_acgt(char c) {
    switch (c) {
    case 'A': case 'C': case 'G': case 'T':
    case 'a': case 'c': case 'g': case 't':
        return true;
    default:
        return false;
    }
}

inline bool handle_less(const handle_t& a, const handle_t& b) {
    return handlegraph::as_integer(a) < handlegraph::as_integer(b);
}

/// Length of the longest prefix that the handles' sequences share exactly, and that is all A, C, G
/// and T. Reads the sequences a chunk at a time, so that long nodes cost little when they differ early.
size_t shared_prefix_length(const HandleGraph* graph, const vector<handle_t>& handles) {
    size_t max_length = numeric_limits<size_t>::max();
    for (auto& h : handles) {
        max_length = min(max_length, graph->get_length(h));
    }
    size_t length = 0;
    size_t chunk = 64;
    while (length < max_length) {
        size_t n = min(chunk, max_length - length);
        string first = graph->get_subsequence(handles.front(), length, n);
        size_t matched = 0;
        while (matched < n && is_acgt(first[matched])) {
            ++matched;
        }
        for (size_t i = 1; i < handles.size() && matched > 0; ++i) {
            string other = graph->get_subsequence(handles[i], length, matched);
            size_t j = 0;
            while (j < matched && other[j] == first[j]) {
                ++j;
            }
            matched = j;
        }
        length += matched;
        if (matched < n) {
            break;
        }
        chunk *= 2;
    }
    return length;
}

/// The handles on the left of h, sorted and without duplicates
vector<handle_t> sorted_parents(const HandleGraph* graph, const handle_t& h) {
    vector<handle_t> parents;
    graph->follow_edges(h, true, [&](const handle_t& p) {
        parents.push_back(p);
    });
    sort(parents.begin(), parents.end(), handle_less);
    parents.erase(unique(parents.begin(), parents.end()), parents.end());
    return parents;
}

/// The IDs of the nodes on protected paths, sorted
struct ProtectedNodes {
    vector<nid_t> ids;
    bool contains(nid_t id) const {
        return binary_search(ids.begin(), ids.end(), id);
    }
};

/// Children of one parent that have the same parents and share a prefix of the given length.
/// The first child is the one the others are merged into.
struct Group {
    vector<handle_t> children;
    vector<handle_t> parents;
    size_t length;
};

/// Divide off the first length bases of each of the group's children and merge them into the first
/// child's piece, moving edges and path steps onto it. Returns the merged node.
handle_t collapse_group(handlegraph::MutablePathDeletableHandleGraph* graph, const Group& group,
                        const ProtectedNodes& protected_nodes) {
    vector<handle_t> pieces;
    pieces.reserve(group.children.size());
    for (size_t i = 0; i < group.children.size(); ++i) {
        const handle_t& child = group.children[i];
        bool is_protected = protected_nodes.contains(graph->get_id(child));
        if (is_protected && (i != 0 || graph->get_length(child) != group.length)) {
            // find_groups() makes sure this can't happen
            throw runtime_error("collapse_affixes: would change node " + to_string(graph->get_id(child))
                                + " of a protected path");
        }
        if (graph->get_length(child) > group.length) {
            pieces.push_back(graph->divide_handle(child, vector<size_t>{group.length}).front());
        } else {
            pieces.push_back(child);
        }
    }

    handle_t merged = pieces.front();
    unordered_set<handle_t> others(pieces.begin() + 1, pieces.end());
    auto translate = [&](const handle_t& h) {
        if (others.count(h)) {
            return merged;
        } else if (others.count(graph->flip(h))) {
            return graph->flip(merged);
        }
        return h;
    };

    // give the merged node the edges of the others, in a fixed order so the result doesn't depend
    // on how a hash table iterates
    vector<edge_t> edges;
    for (size_t i = 1; i < pieces.size(); ++i) {
        graph->follow_edges(pieces[i], false, [&](const handle_t& next) {
            edges.push_back(graph->edge_handle(merged, translate(next)));
        });
        graph->follow_edges(pieces[i], true, [&](const handle_t& prev) {
            edges.push_back(graph->edge_handle(translate(prev), merged));
        });
    }
    sort(edges.begin(), edges.end(), [](const edge_t& a, const edge_t& b) {
        return make_pair(handlegraph::as_integer(a.first), handlegraph::as_integer(a.second))
            < make_pair(handlegraph::as_integer(b.first), handlegraph::as_integer(b.second));
    });
    edges.erase(unique(edges.begin(), edges.end()), edges.end());
    for (auto& edge : edges) {
        if (!graph->has_edge(edge)) {
            graph->create_edge(edge);
        }
    }

    // move the others' path steps onto the merged node and delete them
    vector<step_handle_t> steps;
    for (size_t i = 1; i < pieces.size(); ++i) {
        const handle_t& other = pieces[i];
        // In a PackedGraph, rewrite_segment() looks for the step in the node's list of steps, and
        // this is the order of that list, so each step is found first.
        steps.clear();
        graph->for_each_step_on_handle(other, [&](const step_handle_t& step) {
            steps.push_back(step);
        });
        for (auto& step : steps) {
            bool same_strand = graph->get_is_reverse(graph->get_handle_of_step(step)) == graph->get_is_reverse(other);
            graph->rewrite_segment(step, graph->get_next_step(step),
                                   vector<handle_t>{same_strand ? merged : graph->flip(merged)});
        }
        graph->destroy_handle(other);
    }
    return merged;
}

}

AffixCollapseStats collapse_affixes(handlegraph::MutablePathDeletableHandleGraph* graph,
                                    const function<bool(const string&)>& is_protected_path) {
    AffixCollapseStats stats;

    // Rewriting the last step of a circular path would make the new step its first, so work on
    // linear paths and close them again at the end.
    vector<path_handle_t> circular_paths;
    graph->for_each_path_handle([&](const path_handle_t& path) {
        if (graph->get_is_circular(path)) {
            circular_paths.push_back(path);
        }
    });
    for (auto& path : circular_paths) {
        graph->set_circularity(path, false);
    }

    // The nodes of protected paths. None of them is ever divided or deleted, so the set doesn't change.
    ProtectedNodes protected_nodes;
    if (is_protected_path) {
        graph->for_each_path_handle([&](const path_handle_t& path) {
            if (is_protected_path(graph->get_path_name(path))) {
                graph->for_each_step_in_path(path, [&](const step_handle_t& step) {
                    protected_nodes.ids.push_back(graph->get_id(graph->get_handle_of_step(step)));
                });
            }
        });
        sort(protected_nodes.ids.begin(), protected_nodes.ids.end());
        protected_nodes.ids.erase(unique(protected_nodes.ids.begin(), protected_nodes.ids.end()),
                                  protected_nodes.ids.end());
        protected_nodes.ids.shrink_to_fit();
    }
    stats.protected_nodes = protected_nodes.ids.size();
    auto is_protected = [&](const handle_t& h) {
        return protected_nodes.contains(graph->get_id(h));
    };

    // Find the groups of v's children whose shared prefix can be collapsed. No node is in two groups.
    auto find_groups = [&](const handle_t& v) {
        map<pair<char, vector<uint64_t>>, pair<vector<handle_t>, vector<handle_t>>> by_key;
        graph->follow_edges(v, false, [&](const handle_t& u) {
            if (graph->get_length(u) == 0) {
                return;
            }
            char first_base = graph->get_base(u, 0);
            if (!is_acgt(first_base)) {
                return;
            }
            vector<handle_t> parents = sorted_parents(graph, u);
            vector<uint64_t> key;
            key.reserve(parents.size());
            for (auto& p : parents) {
                key.push_back(handlegraph::as_integer(p));
            }
            auto& entry = by_key[make_pair(first_base, std::move(key))];
            if (entry.first.empty()) {
                entry.second = std::move(parents);
            }
            entry.first.push_back(u);
        });

        vector<Group> groups;
        unordered_set<nid_t> grouped;
        for (auto& key_and_entry : by_key) {
            vector<handle_t>& children = key_and_entry.second.first;
            vector<handle_t>& parents = key_and_entry.second.second;
            // a reversing self loop can show the same child twice
            sort(children.begin(), children.end(), handle_less);
            children.erase(unique(children.begin(), children.end()), children.end());
            if (children.size() < 2) {
                continue;
            }
            // Every group is found from each of its parents; count what is left once, from the first.
            bool counting = v == parents.front();

            unordered_set<nid_t> ids;
            bool both_strands = false;
            for (auto& u : children) {
                both_strands = both_strands || !ids.insert(graph->get_id(u)).second;
            }
            if (both_strands) {
                stats.both_strands_kept += counting;
                continue;
            }

            vector<handle_t> unprotected;
            vector<handle_t> protected_children;
            for (auto& u : children) {
                (is_protected(u) ? protected_children : unprotected).push_back(u);
            }
            if (unprotected.empty()) {
                stats.protected_kept += counting;
                continue;
            }
            size_t unprotected_length = shared_prefix_length(graph, unprotected);

            Group group;
            group.parents = std::move(parents);
            // A protected child can take part only if its whole sequence is the shared prefix, so it
            // isn't divided. Then it is the one the others are merged into. Take the longest.
            handle_t best_protected;
            size_t best_length = 0;
            for (auto& p : protected_children) {
                size_t length = graph->get_length(p);
                if (length <= unprotected_length && length > best_length
                    && shared_prefix_length(graph, {p, unprotected.front()}) == length) {
                    best_protected = p;
                    best_length = length;
                }
            }
            if (best_length > 0) {
                group.children.push_back(best_protected);
                group.children.insert(group.children.end(), unprotected.begin(), unprotected.end());
                group.length = best_length;
            } else if (unprotected.size() >= 2) {
                // Merge into the one with the most steps, so the fewest steps move, then the lowest ID.
                vector<pair<size_t, handle_t>> by_steps;
                for (auto& u : unprotected) {
                    by_steps.emplace_back(graph->get_step_count(u), u);
                }
                stable_sort(by_steps.begin(), by_steps.end(), [&](const pair<size_t, handle_t>& a,
                                                                  const pair<size_t, handle_t>& b) {
                    return a.first > b.first || (a.first == b.first && graph->get_id(a.second) < graph->get_id(b.second));
                });
                for (auto& s : by_steps) {
                    group.children.push_back(s.second);
                }
                group.length = unprotected_length;
            } else {
                stats.protected_kept += counting;
                continue;
            }

            bool overlaps = false;
            for (auto& u : group.children) {
                overlaps = overlaps || grouped.count(graph->get_id(u));
            }
            if (overlaps) {
                continue;
            }
            for (auto& u : group.children) {
                grouped.insert(graph->get_id(u));
            }
            groups.emplace_back(std::move(group));
        }
        return groups;
    };

    // A group found earlier is still good if its children are all there, with the same parents, and
    // still share the prefix. An earlier collapse can change that when the graph has cycles.
    auto still_good = [&](const Group& group) {
        for (auto& u : group.children) {
            if (!graph->has_node(graph->get_id(u)) || sorted_parents(graph, u) != group.parents) {
                return false;
            }
        }
        return shared_prefix_length(graph, group.children) == group.length;
    };

    size_t collapses_before;
    do {
        collapses_before = stats.collapses;
        stats.passes++;
        stats.protected_kept = 0;
        stats.both_strands_kept = 0;

        // Visit every node forward, then every node backward, then whatever those visits queued up.
        vector<nid_t> ids;
        ids.reserve(graph->get_node_count());
        graph->for_each_handle([&](const handle_t& h) {
            ids.push_back(graph->get_id(h));
        });
        deque<handle_t> queue;
        auto visit = [&](const handle_t& v) {
            for (auto& group : find_groups(v)) {
                if (!still_good(group)) {
                    // look at the children again from wherever they hang now
                    for (auto& u : group.children) {
                        if (graph->has_node(graph->get_id(u))) {
                            graph->follow_edges(u, true, [&](const handle_t& p) {
                                queue.push_back(p);
                            });
                        }
                    }
                    continue;
                }
                bool bubble = true;
                for (auto& u : group.children) {
                    bubble = bubble && graph->get_length(u) == group.length;
                }
                handle_t merged = collapse_group(graph, group, protected_nodes);
                stats.collapses++;
                stats.bubbles += bubble;
                stats.bp_removed += group.length * (group.children.size() - 1);
                // the merged node can have shared affixes on either side now
                queue.push_back(merged);
                queue.push_back(graph->flip(merged));
            }
        };
        for (bool is_reverse : {false, true}) {
            for (auto& id : ids) {
                if (graph->has_node(id)) {
                    visit(graph->get_handle(id, is_reverse));
                }
            }
        }
        ids.clear();
        ids.shrink_to_fit();
        while (!queue.empty()) {
            handle_t v = queue.front();
            queue.pop_front();
            if (graph->has_node(graph->get_id(v))) {
                visit(v);
            }
        }
    } while (stats.collapses != collapses_before);

    for (auto& path : circular_paths) {
        graph->set_circularity(path, true);
    }
    return stats;
}

}
}
