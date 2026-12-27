#ifndef VG_CALLED_PATHS_HPP_INCLUDED
#define VG_CALLED_PATHS_HPP_INCLUDED

/** \file called_paths.hpp
 *
 * The called strands as paths through the graph: the walk and bases of each phased stretch, how
 * such a path is cut where the graph lacks a step or a base, and the alleles that each strand
 * carries at each site, from which the paths are spelled.
 */

#include <algorithm>
#include <array>
#include <cstdint>
#include <limits>
#include <optional>
#include <span>
#include <string>
#include <unordered_map>
#include <vector>

#include "materialized_site.hpp"
#include "../src/handle.hpp"

namespace vg::multipass {

using namespace std;

/**
 * One phased stretch of one strand, as the mosaic rebuilds the strand: a walk with the
 * bases of its steps. It is a path of the called sample in the output graph.
 */
struct CalledPath {
    /// One step of the walk.
    struct Step {
        /// The oriented node.
        gbwt::node_type node = 0;
        /// Whether `bases` replaces the node's bases, read along the step.
        bool changed = false;
        string bases;
        /// Bases that lie after the step on no node, before the next step.
        string after;
    };
    string contig;
    /// The strand, 0 or 1.
    int strand = 0;
    /// The VCF `PS` of the stretch.
    size_t phase_set = 0;
    /// The stretch's phase block: its `PS` for the first stretch of its phase set on its strand,
    /// and otherwise the position of its first phased site.
    size_t phase_block = 0;
    vector<Step> steps;
};

/// A top-level site on a strand's steps, where the steps are cut into called paths: the steps of
/// its start and end bound nodes, its `PS`, or `NO_PHASE` to leave it out of every path, and its
/// position.
struct PathCut {
    static constexpr size_t NO_PHASE = std::numeric_limits<size_t>::max();
    size_t start_step;
    size_t end_step;
    size_t phase_set;
    size_t position;
};

/// A stretch of a strand's steps, [from, to], that is a called path, with its `PS` and its phase
/// block (see `CalledPath`).
struct PathStretch {
    size_t from;
    size_t to;
    size_t phase_set;
    size_t phase_block;
};

/**
 * Cut a strand's steps, each on fragment `step_fragment[i]`, into the stretches that are its
 * called paths, at `cuts`, in step order. A stretch is cut at the start bound of a site whose PS
 * differs from the one before it, which both stretches take; around a site left out, the stretch
 * before it ending at its start bound and the next starting at its end bound; and where the
 * fragment changes. A stretch takes the PS of its first phased site, and one with none is left
 * out. Its phase block is its PS where it is the first stretch of its PS, and otherwise the
 * position of its first phased site.
 */
vector<PathStretch> cut_into_stretches(const vector<size_t>& step_fragment,
                                       const vector<PathCut>& cuts);

/**
 * What each strand carries at each top-level site, as the records spell it. The mosaic's `A`
 * rows are written from these.
 *
 * A site's alleles are freed once its record is rendered, and the mosaic is written after every
 * record, so the strands are copied here before the render.
 */
class StrandAlleles {
public:
    /// What one step of a walk spells, where its bases are not those of its node, or no edge of
    /// the graph leads to the next step.
    struct StepBases {
        /// The index of the step in the walk.
        uint32_t step;
        /// The bases in place of the node's, read along the step, if they are changed.
        optional<string> bases;
        /// The bases after the step on no node, which can be none, if the strand leaves the graph
        /// before the next step.
        optional<string> after;

        /// Return the entry of the step in an `A` row's bases.
        string entry() const { return bases.value_or("*") + (after ? "+" + *after : string()); }
    };

    /// One strand at a top-level snarl.
    struct Allele {
        /// The strand's walk, from the site's start bound node to its end bound node, as
        /// oriented GBWT nodes.
        std::span<const gbwt::node_type> walk;
        /// The steps of the walk that do not just spell their node, in walk order.
        std::span<const StepBases> changed;
    };

    /// A change that one strand makes to the bases of a node at a top-level edit site, along the
    /// forward strand of the node: `removed` bases from offset `at` on become `added`.
    struct NodeChange {
        nid_t node;
        size_t at;
        size_t removed;
        string added;
    };

    /**
     * Keep the walk of strand `strand` at the top-level snarl with `record_key`, and the bases
     * of its steps.
     *
     * @param steps The bases of each step of `walk`, or empty where each has those of its node.
     * @return False, keeping nothing, if the strand changes the bases of a bound node of the
     * site, which no row could say. Bases put after the start bound node are not such a change.
     */
    bool add_site(const HandleGraph& graph, size_t record_key, int strand, const Traversal& walk,
                  const StepSequences& steps);

    /// Keep the changes `edits` that strand `strand` makes to the nodes of `walk` at the
    /// top-level edit site with `record_key`.
    void add_edit_site(const HandleGraph& graph, size_t record_key, int strand,
                       const Traversal& walk, const vector<AlleleEdit>& edits);

    /// Get what strand `strand` carries at the top-level snarl with `record_key`. Return false
    /// if nothing was kept.
    bool find(size_t record_key, int strand, Allele& out) const;

    /// Get the changes strand `strand` makes at the top-level edit site with `record_key`.
    std::span<const NodeChange> changes_of(size_t record_key, int strand) const;

    /// The top-level sites that have sites under them and no phase, so that no row says what a
    /// strand carries at them or under them.
    size_t unphased_parents = 0;
    /// The strands that `add_site` refused.
    size_t bound_changed = 0;

private:
    /// A stretch of one of the vectors below.
    struct Slice {
        size_t at = 0;
        size_t size = 0;
    };
    /// Where the walk and the changed steps of each strand of a snarl are.
    struct SiteEntry {
        Slice walk[2];
        Slice changed[2];
    };
    unordered_map<size_t, SiteEntry> sites;
    /// Where the changes of each strand of an edit site are in `node_changes`.
    unordered_map<size_t, array<Slice, 2>> edit_sites;
    /// The walks of every strand, one after another.
    vector<gbwt::node_type> nodes;
    vector<StepBases> step_bases;
    vector<NodeChange> node_changes;
};

}

#endif
