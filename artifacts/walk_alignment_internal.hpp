#ifndef VG_WALK_ALIGNMENT_INTERNAL_HPP_INCLUDED
#define VG_WALK_ALIGNMENT_INTERNAL_HPP_INCLUDED

/** \file walk_alignment_internal.hpp
 *
 * The cursor over a read's walk that the walk alignment and the counting of off-panel
 * candidates share, and that no other module needs.
 */

#include <algorithm>
#include <cctype>
#include <cstdint>
#include <functional>
#include <string>
#include <vector>

#include <vg/vg.pb.h>

#include "walk_alignment.hpp"
#include "../src/alignment.hpp"
#include "../src/handle.hpp"

namespace vg {

using namespace std;

/// Whether every node the read's path visits is in the graph. A read aligned to a larger graph
/// can leave this one; such a read cannot be walked, so it adds no off-panel evidence.
bool path_in_graph(const HandleGraph& graph, const Alignment& aln);

/// Whether read base `r` has quality at least `min_q`. A read with no qualities passes.
inline bool base_quality_ok(const string& qual, size_t r, int min_q) {
    return qual.empty() || (r < qual.size() && (int)(uint8_t)qual[r] >= min_q);
}

/// A cursor over one read's walk through the graph at a time: its mappings, read so that the first
/// reads its node forward, the walk base each mapping's node starts at, and its alignment along the
/// walk, indels left-aligned.
///
/// Walk bases count from the first base of the first mapping's node. Each `load` replaces the walk.
class ReadWalk {
public:
    explicit ReadWalk(const HandleGraph& graph) : graph(graph) {}
    // `base_fn` captures `this`, so a copy would read the original's walk.
    ReadWalk(const ReadWalk&) = delete;
    ReadWalk& operator=(const ReadWalk&) = delete;

    /// Load the read's walk. Returns false, loading nothing, for a read whose path leaves the
    /// graph.
    bool load(const Alignment& aln) {
        if (!path_in_graph(graph, aln)) {
            return false;
        }
        const Alignment* use = &aln;
        if (aln.path().mapping_size() > 0 && aln.path().mapping(0).position().is_reverse()) {
            // Copied into `flipped` and reversed there. The copy fills the mappings and edits
            // `flipped` holds from the read before, where a reverse complement made afresh
            // copies each of them several times over and frees them all again.
            flipped = aln;
            reverse_complement_alignment_in_place(&flipped, [&](nid_t id) {
                return (int64_t)graph.get_length(graph.get_handle(id));
            });
            use = &flipped;
        }
        loaded = use;
        mappings.clear();
        walk_handles.clear();
        starts.clear();
        int64_t at = 0;
        for (const Mapping& m : use->path().mapping()) {
            const handle_t h = graph.get_handle(m.position().node_id(), m.position().is_reverse());
            mappings.push_back(&m);
            walk_handles.push_back(h);
            starts.push_back(at);
            at += (int64_t)graph.get_length(h);
        }
        starts.push_back(at);
        walked = walk_alignment(mappings, starts, 0, use->sequence());
        left_align(walked, base_fn);
        return true;
    }

    /// The read loaded, as its walk reads it.
    const Alignment& read() const {
        return *loaded;
    }

    /// The handle of each mapping's node, oriented as the walk reads it.
    const vector<handle_t>& handles() const {
        return walk_handles;
    }

    /// The walk base each mapping's node starts at, then the walk's length.
    const vector<int64_t>& node_start() const {
        return starts;
    }

    /// The read's alignment along the walk, indels left-aligned.
    const WalkAlignment& alignment() const {
        return walked;
    }

    /// The mapping holding walk base `x`.
    size_t mapping_at(int64_t x) const {
        return (size_t)(std::ranges::upper_bound(starts, x) - starts.begin()) - 1;
    }

    /// The walk's base at `x`, upper-cased.
    char base(int64_t x) const {
        const size_t i = mapping_at(x);
        return (char)toupper(graph.get_base(walk_handles[i], (size_t)(x - starts[i])));
    }

    /// Return `base` as a `std::function`, the form `left_align` and `tract_end` take.
    const function<char(int64_t)>& base_function() const {
        return base_fn;
    }

    /// A hash of the nodes, with their orientations, of mappings `first` to `last`, or 0 if any
    /// reads its node backward.
    uint64_t walk_hash(size_t first, size_t last) const {
        uint64_t h = 1469598103934665603ULL;
        for (size_t i = first; i <= last; ++i) {
            if (graph.get_is_reverse(walk_handles[i])) {
                return 0;
            }
            h = (h ^ (uint64_t)graph.get_id(walk_handles[i])) * 1099511628211ULL;
        }
        return h == 0 ? 1 : h;
    }

    /// Whether the read base on walk base `x`, if one is, has quality at least `min_q`.
    bool quality_ok(int64_t x, int min_q) const {
        const int64_t r = walked.read_offset_at(x);
        return r < 0 || base_quality_ok(loaded->quality(), (size_t)r, min_q);
    }

private:
    const HandleGraph& graph;
    /// The read reverse-complemented, when its first mapping reads its node backward.
    Alignment flipped;
    /// The read loaded: the caller's, or `flipped`.
    const Alignment* loaded = nullptr;
    vector<const Mapping*> mappings;
    vector<handle_t> walk_handles;
    vector<int64_t> starts;
    WalkAlignment walked;
    /// Calls `base` on this walk.
    const function<char(int64_t)> base_fn = [this](int64_t x) { return base(x); };
};

}

#endif
