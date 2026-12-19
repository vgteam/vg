#ifndef VG_SYMBOLIC_ALLELE_HPP_INCLUDED
#define VG_SYMBOLIC_ALLELE_HPP_INCLUDED

/**
 * \file symbolic_allele.hpp
 *
 * Symbolic alleles, which are walks through a site with each stretch inside a child chain replaced
 * by one symbol for that chain.
 *
 * Two walks that differ only inside a child chain have equal symbolic alleles, since they take the
 * same route at this level of the snarl tree. A walk whose symbolic allele equals the reference
 * walk's is the reference allele at this site, and the child chain's own records report its
 * differences. A walk that skips a chain, or crosses different ones, differs at this level, so a
 * deletion of a chain is still a deletion here.
 */

#include <functional>
#include <utility>
#include <ostream>
#include <vector>

#include "../src/handle.hpp"
#include "site_values.hpp"

namespace vg {

using namespace std;

/**
 * One step of a symbolic allele, which is a node or a whole child chain.
 *
 * A chain symbol names the chain by its own boundary nodes, so two walks that enter and leave a
 * chain through the same boundaries carry the same symbol, however they cross it.
 */
struct SymbolicStep {
    /// The node ID of a node step, or the start node of a chain symbol.
    nid_t id = 0;
    /// The end node of a chain symbol, or 0 for a node step.
    nid_t end_id = 0;
    /// Whether the walk reads the node or chain backward.
    bool backward = false;

    /// Return true if the step is a chain symbol.
    bool is_chain() const { return end_id != 0; }

    bool operator==(const SymbolicStep& o) const = default;
};

/// A traversal with child chains collapsed to symbols.
using SymbolicAllele = vector<SymbolicStep>;

/**
 * Make the symbolic allele of a walk through a site, given the site's `children`.
 *
 * Wherever the walk enters a child site, emit one symbol for that site's chain, and resume at the
 * handle that leaves the chain.
 *
 * If the walk enters a chain and never leaves it, emit the entering handle as a node step and go
 * on. Dropping the rest of the walk could make different alleles compare equal.
 *
 * @param out_visit_ranges If not null, filled with the half-open range of the walk's handles that
 * each emitted step covers. The ranges partition [0, walk.size()) in order, so the sequence of a
 * step is that of its handles. The range of a chain symbol is [entry, exit). The exit bound
 * belongs to the next step, since the chain shares it with what follows.
 */
SymbolicAllele symbolic_allele(const HandleGraph& graph, const Traversal& walk,
                               const multipass::SiteChildren& children,
                               vector<pair<int, int>>* out_visit_ranges = nullptr);

/// Return true if the two walks take the same route through the site at this level of the snarl
/// tree.
bool symbolically_equal(const HandleGraph& graph, const Traversal& a, const Traversal& b,
                        const multipass::SiteChildren& children);

/**
 * Group the walks through a site that differ only inside child chains.
 *
 * Two walks share a group when they have the same symbolic allele over `children`, the child chains
 * of the site.
 *
 * @return The group of each walk, with the groups numbered in the order of their first walks.
 * Empty where each walk is a group of its own.
 */
vector<int> candidate_groups(const HandleGraph& graph, const vector<Traversal>& walks,
                             const multipass::SiteChildren& children);

/// Print a symbolic allele in a readable form.
ostream& operator<<(ostream& out, const SymbolicAllele& allele);

}

namespace std {
/// Hash a symbolic allele with FNV-1a over the fields of its steps.
template<> struct hash<vg::SymbolicAllele> {
    size_t operator()(const vg::SymbolicAllele& a) const {
        size_t h = 1469598103934665603ULL;
        for (const auto& s : a) {
            for (uint64_t part : {(uint64_t)s.id, (uint64_t)s.end_id, (uint64_t)s.backward}) {
                h ^= part;
                h *= 1099511628211ULL;
            }
        }
        return h;
    }
};
}

#endif
