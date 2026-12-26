#ifndef VG_PANEL_WALKER_HPP_INCLUDED
#define VG_PANEL_WALKER_HPP_INCLUDED

/** \file panel_walker.hpp
 *
 * The walk of a panel haplotype between two sites of a contig, read from the graph.
 */

#include <cstdint>
#include <unordered_map>
#include <vector>

#include "panel_lookup.hpp"

namespace vg::multipass {

using namespace std;

/// Finds and follows panel haplotypes in the GBWT, for one contig of a mosaic. Each contig is
/// written by one thread with its own walker, so its caches need no locking.
class PanelWalker {
public:
    explicit PanelWalker(const PanelLookup& panel)
        : index(panel.gbwt()), haplotype_of_sequence(panel.sequence_to_haplotype()) {}

    /// The GBWT, or null when there is no panel.
    const gbwt::GBWT* gbwt() const { return index; }

    /// Where `hap` sits at one oriented node, or invalid.
    gbwt::edge_type position_at(gbwt::node_type node, size_t hap) {
        if (index == nullptr || haplotype_of_sequence == nullptr) {
            return gbwt::invalid_edge();
        }
        // Finding a position costs a `locate` for each sequence in the node's range, far more
        // than an LF step, and the same (node, haplotype) is asked for repeatedly, so positions
        // are cached. A node's range is scanned once in all: a search goes on from where the last
        // one at the node stopped, and caches every haplotype it passes at that haplotype's first
        // position, which is the one a search for it would have returned.
        if (hap >= POSITION_KEY_HAPLOTYPES) {
            return search_uncached(node, hap);
        }
        const uint64_t key = position_key(node, hap);
        if (auto hit = position_cache.find(key); hit != position_cache.end()) {
            return hit->second;
        }
        Scan& scan = scans[node];
        if (!scan.started) {
            gbwt::SearchState state = index->find(node);
            scan.started = true;
            scan.next = state.range.first;
            scan.end = state.empty() ? state.range.first : state.range.second + 1;
        }
        while (scan.next < scan.end) {
            const gbwt::edge_type here(node, scan.next++);
            const gbwt::size_type seq = sequence_at(here);
            if (seq < haplotype_of_sequence->size()) {
                const size_t found = (*haplotype_of_sequence)[seq];
                if (found < POSITION_KEY_HAPLOTYPES) {
                    position_cache.emplace(position_key(node, found), here);
                }
                if (found == hap) {
                    return here;
                }
            }
        }
        position_cache[key] = gbwt::invalid_edge();
        return gbwt::invalid_edge();
    }

    /// The GBWT sequence at a position, as `locate` gives it, remembered: positions are compared
    /// by sequence again and again, and most of them were located while a node was scanned.
    gbwt::size_type sequence_at(gbwt::edge_type position) {
        const bool cacheable = position.second < (1u << 24);
        const uint64_t key = ((uint64_t)position.first << 24) | (uint64_t)position.second;
        if (cacheable) {
            auto hit = sequence_cache.find(key);
            if (hit != sequence_cache.end()) {
                return hit->second;
            }
        }
        const gbwt::size_type seq = index->locate(position);
        if (cacheable) {
            sequence_cache.emplace(key, seq);
        }
        return seq;
    }

    /// Follow the haplotype at `start` to `to_node`, and report where it arrives.
    ///
    /// The caller gives the direction. A GBWT stores each path in both orientations, so where a
    /// haplotype visits a node has two answers, while where it gets to along a known walk has one.
    /// Given the oriented node, `position_at` finds the position, and `LF` continues in the same
    /// direction. A local guess at the direction, such as the node's forward orientation, assumes
    /// the walk advances in reference order, which fails where the sample's walk does not follow
    /// the reference, as at large balanced structural variants.
    bool follow(gbwt::edge_type start, int64_t to_node, gbwt::node_type* out_end) const {
        if (index == nullptr || start == gbwt::invalid_edge()) {
            return false;
        }
        // Finding a position is far more costly than an LF step, so the caller passes the
        // position in, and the walk itself is cheap.
        if ((int64_t)gbwt::Node::id(start.first) == to_node) {
            if (out_end != nullptr) *out_end = start.first;
            return true;
        }
        // The walk runs until it reaches the node or the haplotype ends. A GBWT path is finite,
        // so a walk that never reaches the node stops at the path's end; any shorter bound
        // could cut off a row as long as a large assembled site.
        gbwt::edge_type at = start;
        while (true) {
            at = index->LF(at);
            if (at == gbwt::invalid_edge() || at.first == gbwt::ENDMARKER) {
                return false;
            }
            if ((int64_t)gbwt::Node::id(at.first) == to_node) {
                if (out_end != nullptr) *out_end = at.first;
                return true;
            }
        }
    }

    /// Append the oriented nodes the haplotype at `start` visits, from there to where `follow`
    /// stops for the node of `end`, to `out`. Return false, appending nothing, where `follow`
    /// would fail.
    bool nodes_to(gbwt::edge_type start, gbwt::node_type end,
                  vector<gbwt::node_type>& out) const {
        if (index == nullptr || start == gbwt::invalid_edge()) {
            return false;
        }
        const size_t before = out.size();
        out.push_back(start.first);
        gbwt::edge_type at = start;
        while (gbwt::Node::id(at.first) != gbwt::Node::id(end)) {
            at = index->LF(at);
            if (at == gbwt::invalid_edge() || at.first == gbwt::ENDMARKER) {
                out.resize(before);
                return false;
            }
            out.push_back(at.first);
        }
        return true;
    }

    /// Where `hap` sits at a node in either orientation, forward first, or invalid.
    ///
    /// Forward first, since snarl boundaries are stored oriented along the reference, so the
    /// reverse orientation is the exception. The answer is ambiguous, since a GBWT stores each
    /// path in both orientations. It serves only callers with no direction to work from, which ask
    /// whether the haplotype is at the node at all; a position on a walk comes from `follow`.
    gbwt::edge_type gbwt_position(int64_t node_id, size_t hap) {
        for (int orientation = 0; orientation < 2; ++orientation) {
            const gbwt::edge_type at =
                position_at(gbwt::Node::encode(node_id, orientation == 1), hap);
            if (at != gbwt::invalid_edge()) {
                return at;
            }
        }
        return gbwt::invalid_edge();
    }

private:
    /// The number of haplotypes `position_key` can tell apart. Positions of later haplotypes are
    /// not cached.
    static constexpr size_t POSITION_KEY_HAPLOTYPES = (size_t)1 << 20;

    /// Return the key of a (node, haplotype) pair in `position_cache`.
    ///
    /// @pre `hap` is less than POSITION_KEY_HAPLOTYPES.
    static uint64_t position_key(gbwt::node_type node, size_t hap) {
        return ((uint64_t)node << 20) | (uint64_t)hap;
    }

    /// Return the first position of `hap` at an oriented node, or invalid, scanning the whole
    /// range of the node.
    ///
    /// A haplotype too large for `position_key` needs this. The incremental scan in
    /// `position_at` would already have passed it without caching it.
    gbwt::edge_type search_uncached(gbwt::node_type node, size_t hap) {
        gbwt::SearchState state = index->find(node);
        if (state.empty()) {
            return gbwt::invalid_edge();
        }
        for (gbwt::size_type offset = state.range.first; offset <= state.range.second; ++offset) {
            const gbwt::edge_type here(node, offset);
            const gbwt::size_type seq = sequence_at(here);
            if (seq < haplotype_of_sequence->size() && (*haplotype_of_sequence)[seq] == hap) {
                return here;
            }
        }
        return gbwt::invalid_edge();
    }

    /// How far a node's range has been scanned: offsets [next, end) are still to be located.
    struct Scan {
        bool started = false;
        gbwt::size_type next = 0;
        gbwt::size_type end = 0;
    };

    const gbwt::GBWT* index;
    const vector<size_t>* haplotype_of_sequence;
    /// (oriented node, haplotype) -> GBWT position.
    unordered_map<uint64_t, gbwt::edge_type> position_cache;
    /// Oriented node -> how far its range has been scanned.
    unordered_map<gbwt::node_type, Scan> scans;
    /// GBWT position -> its sequence.
    unordered_map<uint64_t, gbwt::size_type> sequence_cache;
};

}

#endif
