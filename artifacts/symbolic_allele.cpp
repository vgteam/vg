#include "symbolic_allele.hpp"

#include <algorithm>
#include <cstdint>

#include <unordered_map>

namespace vg {

/// Index the positions in the walk at which each node ID appears, in increasing order.
///
/// Finding where a walk leaves a chain is then a lookup rather than a scan of the walk.
static unordered_map<nid_t, vector<int>> index_positions(const HandleGraph& graph,
                                                          const Traversal& walk) {
    unordered_map<nid_t, vector<int>> at;
    for (int i = 0; i < (int)walk.size(); ++i) {
        at[graph.get_id(walk[i])].push_back(i);
    }
    return at;
}

/**
 * Find where a walk leaves a chain it enters at position `i`, by visiting node `node`.
 *
 * The walk leaves at its next visit, after `i`, to whichever of the chain's bounds other than
 * `node` comes first. A chain can be crossed in either direction, so both bounds are candidates.
 *
 * @return The position of the leaving visit, or -1 if the walk never leaves.
 */
static int chain_exit(const unordered_map<nid_t, vector<int>>& at,
                      const pair<nid_t, nid_t>& bounds, nid_t node, int i) {
    int exit = -1;
    for (nid_t boundary : {bounds.second, bounds.first}) {
        if (boundary == node) {
            continue;
        }
        auto found = at.find(boundary);
        if (found == at.end()) {
            continue;
        }
        // The first visit past i is the nearest exit. A node can recur thousands of times in one
        // walk through a satellite repeat, so find it by binary search.
        auto it = std::ranges::upper_bound(found->second, i);
        if (it != found->second.end() && (exit < 0 || *it < exit)) {
            exit = *it;
        }
    }
    return exit;
}

SymbolicAllele symbolic_allele(const HandleGraph& graph, const Traversal& walk,
                               const multipass::SiteChildren& children,
                               vector<pair<int, int>>* out_visit_ranges) {
    SymbolicAllele out;
    if (out_visit_ranges != nullptr) {
        out_visit_ranges->clear();
    }
    unordered_map<nid_t, vector<int>> at = index_positions(graph, walk);

    int i = 0;
    while (i < (int)walk.size()) {
        const nid_t node = graph.get_id(walk[i]);
        const bool backward = graph.get_is_reverse(walk[i]);
        // Find the chain of the child site this handle enters, if any. Only a child of this site
        // may become a symbol. Comparing a chain's bounds with the site's would not do, since a
        // site that is itself in a longer chain would collapse its own interior into one symbol,
        // making all its alleles equal.
        const multipass::ChildChain* chain = children.entered_by(node, backward);
        int exit = -1;
        pair<nid_t, nid_t> bounds;
        if (chain != nullptr) {
            bounds = {graph.get_id(chain->start), graph.get_id(chain->end)};
            exit = chain_exit(at, bounds, node, i);
        }

        if (exit > i) {
            SymbolicStep step;
            step.id = bounds.first;
            step.end_id = bounds.second;
            // The walk reads the chain backward when it enters at the chain's end.
            step.backward = (node == bounds.second);
            out.push_back(step);
            if (out_visit_ranges != nullptr) {
                out_visit_ranges->emplace_back(i, exit);
            }
            // Resume at the exit bound, which belongs to both the chain and whatever follows it.
            i = exit;
        } else {
            SymbolicStep step;
            step.id = node;
            step.backward = backward;
            out.push_back(step);
            if (out_visit_ranges != nullptr) {
                out_visit_ranges->emplace_back(i, i + 1);
            }
            ++i;
        }
    }
    return out;
}

bool symbolically_equal(const HandleGraph& graph, const Traversal& a, const Traversal& b,
                        const multipass::SiteChildren& children) {
    return symbolic_allele(graph, a, children) == symbolic_allele(graph, b, children);
}

vector<int> candidate_groups(const HandleGraph& graph, const vector<Traversal>& walks,
                             const multipass::SiteChildren& children) {
    // Number the groups in the order of their first walks. A walk whose symbolic allele is new
    // starts the next group.
    unordered_map<SymbolicAllele, int> numbered;
    vector<int> group_of;
    group_of.reserve(walks.size());
    for (const Traversal& walk : walks) {
        const auto next = (int)numbered.size();
        group_of.push_back(numbered.try_emplace(symbolic_allele(graph, walk, children), next)
                               .first->second);
    }
    if (numbered.size() == walks.size()) {
        return {};
    }
    return group_of;
}

ostream& operator<<(ostream& out, const SymbolicAllele& allele) {
    for (const SymbolicStep& s : allele) {
        out << (s.backward ? '<' : '>');
        if (s.is_chain()) {
            out << "C" << s.id << "_" << s.end_id;
        } else {
            out << s.id;
        }
    }
    return out;
}

}
