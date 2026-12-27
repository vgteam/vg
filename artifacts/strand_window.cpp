#include "strand_window.hpp"
#include "assembly_proposer_internal.hpp"
#include "assembly_job_dispatcher.hpp"
#include "materialized_site.hpp"
#include "repeat_content.hpp"

#include <algorithm>
#include <array>
#include <cstdint>
#include <functional>
#include <optional>
#include <string>
#include <unordered_map>
#include <unordered_set>
#include <utility>
#include <vector>

namespace vg::multipass {

using namespace std;

/// Return the bases strand `strand` calls on `node`, read as `node` reads it, where a walk gives
/// it `bases`: the node's own bases with the changes the strand carries at the top-level edit
/// sites on it, or `bases` where they are not the node's own (a site under the walk's site
/// changes them). Every bases a strand is given on a node come from here, whichever walk reaches
/// the node and whichever way it is read.
static string called_on(const HandleGraph& graph, const AlleleSplicer& splicer,
                        const unordered_map<nid_t, vector<const StagedSite*>>& edits_on,
                        handle_t node, string bases, int strand) {
    const auto on_node = edits_on.find(graph.get_id(node));
    if (on_node == edits_on.end() || bases != graph.get_sequence(node)) {
        return bases;
    }
    return splicer.node_sequence(node, on_node->second, strand);
}

void walk_on(const PathPositionHandleGraph& graph, const AlleleSplicer& splicer,
             const unordered_map<handle_t, pair<const StagedSite*, bool>>& entered,
             const unordered_map<nid_t, vector<const StagedSite*>>& edits_on, path_handle_t path,
             handle_t from, int strand, const StagedSite* left,
             const function<bool(handle_t, const string&)>& visit, bool* off_walk) {
    handle_t at = from;
    while (true) {
        const auto entering = entered.find(at);
        Traversal walk;
        StepSequences steps;
        const bool entered_site = entering != entered.end() && entering->second.first != left;
        if (entered_site && splicer.strand_walk(*entering->second.first, strand, walk, steps)
            && walk.size() >= 2) {
            // Cross the site along the strand's walk, from its second step to its last.
            const bool backwards = entering->second.second;
            const size_t count = walk.size();
            for (size_t k = 1; k < count; ++k) {
                const size_t i = backwards ? count - 1 - k : k;
                const handle_t node = backwards ? graph.flip(walk[i]) : walk[i];
                string bases =
                    called_on(graph, splicer, edits_on, walk[i],
                              steps.empty() ? graph.get_sequence(walk[i]) : steps[i], strand);
                if (backwards) {
                    bases = reverse_complement(bases);
                }
                if (!visit(node, bases)) {
                    return;
                }
                at = node;
            }
            left = entering->second.first;
            continue;
        }
        if (entered_site && off_walk != nullptr) {
            *off_walk = true;
        }
        // Follow the reference path one step.
        optional<step_handle_t> on_path;
        graph.for_each_step_on_handle(at, [&](const step_handle_t& step) {
            if (graph.get_path_handle_of_step(step) == path) {
                on_path = step;
                return false;
            }
            return true;
        });
        if (!on_path) {
            return;
        }
        const bool along = graph.get_is_reverse(graph.get_handle_of_step(*on_path))
                           == graph.get_is_reverse(at);
        if (along ? !graph.has_next_step(*on_path) : !graph.has_previous_step(*on_path)) {
            return;
        }
        const handle_t step_node = graph.get_handle_of_step(
            along ? graph.get_next_step(*on_path) : graph.get_previous_step(*on_path));
        const handle_t node = along ? step_node : graph.flip(step_node);
        if (!visit(node, called_on(graph, splicer, edits_on, node, graph.get_sequence(node),
                                   strand))) {
            return;
        }
        at = node;
        left = nullptr;
    }
}

optional<AssemblyProposer::Window> AssemblyProposer::window_of(const Parts& parts,
                                                               const AlleleSplicer& splicer,
                                                               const StrandWalks& walks,
                                                               const StagedSite& site,
                                                               int strand) const {
    const PathPositionHandleGraph& graph = *parts.graph;
    Window window;
    StepSequences steps;
    if (!splicer.strand_walk(site, strand, window.walk, steps) || window.walk.size() < 2) {
        return std::nullopt;
    }
    for (const handle_t& node : window.walk) {
        window.nodes.push_back(graph.get_id(node));
    }
    window.near = window.nodes;
    // The strand's bases on each step, as `walk_on` gives them on every node it reaches.
    for (size_t k = 0; k < window.walk.size(); ++k) {
        window.steps.push_back(called_on(
            graph, splicer, walks.edits_on, window.walk[k],
            steps.empty() ? graph.get_sequence(window.walk[k]) : steps[k], strand));
    }
    auto step_length = [&](size_t i) { return window.steps[i].size(); };
    auto step_bases = [&](size_t i) { return window.steps[i]; };
    window.before = step_bases(0);
    window.after = step_bases(window.walk.size() - 1);
    window.start_bound = window.before.size();
    window.end_bound = window.after.size();
    window.guide_before = window.before;
    window.guide_after = window.after;
    if (!graph.has_path(site.reference.path_name)) {
        return window;
    }
    const path_handle_t path = graph.get_path_handle(site.reference.path_name);
    const int64_t flank = flank_bases;
    const int64_t near = realign_flank;
    // Whether `node`, as the walk reads it, is a bound node of a top-level site the walk enters
    // at `entering`, and the guide spells it as the node's own bases.
    auto bound_spelled = [&](const handle_t& entering, const handle_t& node, const string& bases) {
        return walks.entered.contains(entering) && bases == graph.get_sequence(node);
    };
    // After the end bound: the nodes that start fewer than `flank` bases after it starts. The
    // guide goes on as far as the strand's called walk does.
    bool off_walk = false;
    int64_t at = (int64_t)step_length(window.walk.size() - 1);
    walk_on(graph, splicer, walks.entered, walks.edits_on, path, window.walk.back(), strand,
            &site, [&](handle_t node, const string& bases) {
                if (window.after.size() < realign_flank) {
                    window.after += bases;
                }
                const bool guiding = !off_walk && window.guide_after.size() < flank_bases;
                if (guiding) {
                    if (bound_spelled(graph.flip(node), node, bases)) {
                        window.end_starts.emplace(node, window.guide_after.size());
                    }
                    window.guide_after += bases;
                }
                if (at >= flank) {
                    return window.after.size() < realign_flank
                           || (!off_walk && window.guide_after.size() < flank_bases);
                }
                window.nodes.push_back(graph.get_id(node));
                if (at < near) {
                    window.near.push_back(graph.get_id(node));
                }
                at += (int64_t)bases.size();
                return true;
            }, &off_walk);
    // Before the start bound: the nodes that start no more than `flank` bases before it ends.
    // The bases before it are gathered read leftwards, and turned at the end.
    off_walk = false;
    at = -(int64_t)step_length(0);
    string leftwards;
    string guide_leftwards;
    // The start bound nodes on the guide, read forwards, and the guide bases after their ends.
    vector<pair<handle_t, size_t>> start_ends;
    walk_on(graph, splicer, walks.entered, walks.edits_on, path, graph.flip(window.walk.front()),
            strand, &site, [&](handle_t node, const string& bases) {
                if (leftwards.size() + window.start_bound < realign_flank) {
                    leftwards += bases;
                }
                const bool guiding =
                    !off_walk && guide_leftwards.size() + window.start_bound < flank_bases;
                if (guiding) {
                    if (bound_spelled(graph.flip(node), node, bases)) {
                        start_ends.emplace_back(graph.flip(node),
                                                guide_leftwards.size() + window.start_bound);
                    }
                    guide_leftwards += bases;
                }
                if (at - (int64_t)bases.size() < -flank) {
                    return leftwards.size() + window.start_bound < realign_flank
                           || (!off_walk
                               && guide_leftwards.size() + window.start_bound < flank_bases);
                }
                window.nodes.push_back(graph.get_id(node));
                if (at - (int64_t)bases.size() >= -near) {
                    window.near.push_back(graph.get_id(node));
                }
                at -= (int64_t)bases.size();
                return true;
            }, &off_walk);
    window.before = reverse_complement(leftwards) + window.before;
    if (window.before.size() > realign_flank) {
        window.before.erase(0, window.before.size() - realign_flank);
    }
    window.after.resize(std::min(window.after.size(), realign_flank));
    window.guide_before = reverse_complement(guide_leftwards) + window.guide_before;
    if (window.guide_before.size() > flank_bases) {
        window.guide_before.erase(0, window.guide_before.size() - flank_bases);
    }
    window.guide_after.resize(std::min(window.guide_after.size(), flank_bases));
    // Only the bound nodes wholly on the guide are kept.
    for (const auto& [node, after_end] : start_ends) {
        if (after_end + graph.get_length(node) <= window.guide_before.size()) {
            window.start_ends.emplace(node, window.guide_before.size() - after_end);
        }
    }
    std::erase_if(window.end_starts, [&](const auto& found) {
        return found.second + graph.get_length(found.first) > window.guide_after.size();
    });
    return window;
}

string reference_stretch(const PathPositionHandleGraph& graph, path_handle_t path,
                         const unordered_set<nid_t>& nodes) {
    // The first and the last step of the path on the nodes, each with where it starts on the path.
    optional<pair<size_t, step_handle_t>> first;
    optional<pair<size_t, step_handle_t>> last;
    for (const nid_t id : nodes) {
        graph.for_each_step_on_handle(graph.get_handle(id), [&](const step_handle_t& step) {
            if (graph.get_path_handle_of_step(step) != path) {
                return true;
            }
            const size_t start = graph.get_position_of_step(step);
            if (!first || start < first->first) {
                first.emplace(start, step);
            }
            if (!last || start > last->first) {
                last.emplace(start, step);
            }
            return false;
        });
    }
    string bases;
    if (!first) {
        return bases;
    }
    for (step_handle_t step = first->second; step != graph.path_end(path);
         step = graph.get_next_step(step)) {
        bases += graph.get_sequence(graph.get_handle_of_step(step));
        if (step == last->second) {
            break;
        }
    }
    return bases;
}

WindowFootprint AssemblyProposer::footprint(const Parts& parts, const StagedSite& site,
                                            const Unit& unit) const {
    const PathPositionHandleGraph& graph = *parts.graph;
    unordered_set<nid_t> nodes;
    auto add = [&nodes](const optional<Window>& strand) {
        if (strand) {
            nodes.insert(strand->nodes.begin(), strand->nodes.end());
        }
    };
    for (const array<optional<Window>, 2>& both : unit.windows) {
        std::ranges::for_each(both, add);
    }
    if (unit.span) {
        std::ranges::for_each(unit.span->windows, add);
    }
    WindowFootprint found;
    for (const nid_t id : nodes) {
        found.window_bases += (double)graph.get_length(graph.get_handle(id));
    }
    const string& path_name = site.reference.path_name;
    if (graph.has_path(path_name)) {
        const string bases = reference_stretch(graph, graph.get_path_handle(path_name), nodes);
        found.span_bases = (double)bases.size();
        found.repeats = RepeatContent::of(bases);
    }
    return found;
}

string called_bases(const StepSequences& steps) {
    string called;
    for (size_t step = 1; step + 1 < steps.size(); ++step) {
        called += steps[step];
    }
    return called;
}

}
