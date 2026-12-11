#ifndef VG_ALGORITHMS_COLLAPSE_AFFIXES_HPP_INCLUDED
#define VG_ALGORITHMS_COLLAPSE_AFFIXES_HPP_INCLUDED

/**
 * \file collapse_affixes.hpp
 *
 * Collapse shared affixes of sibling nodes without adding or removing walks, in place, the way
 * GFAffix (github.com/codialab/GFAffix) does on a GFA file.
 */

#include "../handle.hpp"
#include <handlegraph/mutable_path_deletable_handle_graph.hpp>

#include <functional>
#include <string>

namespace vg {
namespace algorithms {

using namespace std;

/// What collapse_affixes() did
struct AffixCollapseStats {
    /// Passes over the whole graph; the last one collapsed nothing
    size_t passes = 0;
    /// Shared prefixes collapsed
    size_t collapses = 0;
    /// Of those, the ones where every node was the whole shared prefix (so no node was divided)
    size_t bubbles = 0;
    /// Bases of sequence removed from the graph
    size_t bp_removed = 0;
    /// Number of nodes on protected paths, none of which was changed
    size_t protected_nodes = 0;
    /// Groups left with a shared prefix because collapsing it would divide a protected node or
    /// merge two protected nodes (counted in the last pass, so it is what remains)
    size_t protected_kept = 0;
    /// Groups left with a shared prefix because a node is in the group on both strands
    /// (counted in the last pass)
    size_t both_strands_kept = 0;
};

/**
 * Collapse shared affixes of sibling nodes, as GFAffix does, without adding or removing any walk.
 *
 * For each oriented node v, the nodes on its right (its children) are grouped by their first base
 * and their exact set of left neighbours (parents). When a group has two or more children, the
 * longest prefix that they all share, made of A, C, G and T only (matched exactly, so case counts),
 * is split off each child and the pieces are merged into one node. As the children of a group have
 * the same parents, no walk is added or removed. Collapsing the suffixes of nodes is the same
 * thing seen from their other strand. Each merged node is then visited on both sides, and passes
 * over the whole graph repeat until one collapses nothing, so the result is a fixpoint: running
 * this again changes nothing.
 *
 * Nodes visited by a path whose name is_protected_path accepts are never divided, merged away or
 * renumbered, so every protected path keeps exactly the steps it had. A protected node only joins
 * a group when its whole sequence is the shared prefix; it then keeps its ID and the others' prefixes
 * are merged into it. Two protected nodes are never merged. Otherwise protected children are left
 * out and the rest of the group, if two or more, is collapsed without them.
 *
 * The node that the others in a group are merged into is the protected one if there is one, else the
 * one with the most path steps (the fewest steps to move), then the one with the lowest ID.
 *
 * Every path spells the same sequence as before. Paths are rewritten as nodes are divided and
 * merged; a circular path is the same cycle, starting at the same place. Leaves nodes that unchop
 * could join (the pieces of divided nodes), so follow with handlealgs::unchop() if wanted.
 *
 * Unlike GFAffix, this does not collapse blunt ends (a node with no left edges whose sequence ends
 * another node's), as that adds walks.
 *
 * Moving a path step onto the merged node takes constant time in a PackedGraph. In a HashGraph it
 * takes time linear in the number of steps on the node, so merging nodes that paths visit very many
 * times is slow there.
 */
AffixCollapseStats collapse_affixes(handlegraph::MutablePathDeletableHandleGraph* graph,
                                    const function<bool(const string&)>& is_protected_path = nullptr);

}
}

#endif
