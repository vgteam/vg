#include "called_paths.hpp"

#include <algorithm>
#include <cstdint>
#include <iterator>
#include <span>
#include <string>
#include <unordered_set>
#include <utility>
#include <vector>

namespace vg::multipass {

using namespace std;

vector<PathStretch> cut_into_stretches(const vector<size_t>& step_fragment,
                                       const vector<PathCut>& cuts) {
    vector<PathStretch> stretches;
    const size_t no_phase = PathCut::NO_PHASE;
    // A stretch runs over steps [from, to]. One with no PS yet takes that of the next phased
    // site, and is dropped where none follows in its fragment.
    size_t from = 0;
    size_t open_ps = no_phase;
    // A stretch's phase block is its PS if it is the first stretch of its phase set, and otherwise
    // the position of its first phased site, so that no two stretches of a strand share a name.
    size_t open_block = 0;
    std::unordered_set<size_t> named;
    auto open = [&](const PathCut& at) {
        open_ps = at.phase_set;
        open_block = named.insert(open_ps).second ? open_ps : at.position;
    };
    auto close = [&](size_t to) {
        if (open_ps != no_phase && to >= from && to < step_fragment.size()) {
            stretches.push_back(PathStretch{from, to, open_ps, open_block});
        }
        open_ps = no_phase;
    };
    auto cut = cuts.begin();
    for (size_t step = 0; step < step_fragment.size(); ++step) {
        if (step > 0 && step_fragment[step] != step_fragment[step - 1]) {
            close(step - 1);
            from = step;
        }
        for (; cut != cuts.end() && cut->start_step <= step; ++cut) {
            if (cut->start_step != step) {
                continue;
            }
            if (cut->phase_set == no_phase) {
                close(step);
                from = cut->end_step;
            } else if (open_ps == no_phase) {
                open(*cut);
            } else if (open_ps != cut->phase_set) {
                close(step);
                from = step;
                open(*cut);
            }
        }
    }
    if (!step_fragment.empty()) {
        close(step_fragment.size() - 1);
    }
    return stretches;
}

bool StrandAlleles::add_site(const HandleGraph& graph, size_t record_key, int strand,
                             const Traversal& walk, const StepSequences& steps) {
    vector<StepBases> changed;
    for (size_t i = 0; i < steps.size(); ++i) {
        const string own = graph.get_sequence(walk[i]);
        const bool last = i + 1 == steps.size();
        // Whether the strand goes on to the next step without an edge of the graph, as where
        // an allele built from the reads joins the two bound nodes of its site.
        const bool joined = !last && !graph.has_edge(walk[i], walk[i + 1]);
        const bool kept = steps[i].starts_with(own);
        if (steps[i] == own && !joined) {
            continue;
        }
        // A bound node keeps its bases. Only the start bound can have bases put after it.
        if ((i == 0 || last) && (last || !kept)) {
            ++bound_changed;
            return false;
        }
        StepBases& entry = changed.emplace_back(StepBases{(uint32_t)i, {}, {}});
        if (!kept) {
            entry.bases = steps[i];
        }
        if (joined || (kept && steps[i].size() > own.size())) {
            entry.after = kept ? steps[i].substr(own.size()) : string();
        }
    }
    SiteEntry& entry = sites[record_key];
    entry.walk[strand] = Slice{nodes.size(), walk.size()};
    for (const handle_t& step : walk) {
        nodes.push_back(gbwt::Node::encode(graph.get_id(step), graph.get_is_reverse(step)));
    }
    entry.changed[strand] = Slice{step_bases.size(), changed.size()};
    std::ranges::move(changed, std::back_inserter(step_bases));
    return true;
}

void StrandAlleles::add_edit_site(const HandleGraph& graph, size_t record_key, int strand,
                                  const Traversal& walk, const vector<AlleleEdit>& edits) {
    Slice& kept = edit_sites[record_key][strand];
    kept.at = node_changes.size();
    for (const AlleleEdit& edit : edits) {
        if (edit.step >= walk.size()) {
            continue;
        }
        const handle_t visited = walk[edit.step];
        const size_t length = graph.get_length(visited);
        if (edit.at + edit.removed > length) {
            continue;
        }
        // The walk may read the node backwards, and so may another site that changes the same
        // node, so the change is kept along the node's forward strand.
        const bool reversed = graph.get_is_reverse(visited);
        node_changes.push_back(NodeChange{
            graph.get_id(visited), reversed ? length - edit.at - edit.removed : edit.at,
            edit.removed, reversed ? reverse_complement(edit.added) : edit.added});
    }
    kept.size = node_changes.size() - kept.at;
}

bool StrandAlleles::find(size_t record_key, int strand, Allele& out) const {
    const auto found = sites.find(record_key);
    if (found == sites.end() || found->second.walk[strand].size == 0) {
        return false;
    }
    const SiteEntry& entry = found->second;
    out.walk = std::span(nodes).subspan(entry.walk[strand].at, entry.walk[strand].size);
    out.changed = std::span(step_bases).subspan(entry.changed[strand].at,
                                                entry.changed[strand].size);
    return true;
}

std::span<const StrandAlleles::NodeChange> StrandAlleles::changes_of(size_t record_key,
                                                                     int strand) const {
    const auto found = edit_sites.find(record_key);
    if (found == edit_sites.end()) {
        return {};
    }
    return std::span(node_changes).subspan(found->second[strand].at, found->second[strand].size);
}

}
