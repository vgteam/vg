/** \file shift_equivalence.cpp
 *
 * Groups the alleles of a site that spell the same sequence when one is shifted along a repeat.
 * Methods of GraphAlignedAlleleLikelihoodCalculator.
 */

#include "allele_likelihood.hpp"
#include "allele_likelihood_internal.hpp"

#include <algorithm>
#include <cstdint>
#include <numeric>
#include <string>
#include <vector>

namespace vg {

using namespace std;

vector<size_t> GraphAlignedAlleleLikelihoodCalculator::shift_equivalent_classes(
    const Alignment& aln, const vector<ReadStep>& steps, bool flipped,
    const EndPieces& pieces) const {
    const size_t count = pieces.after_entry[0].size();
    vector<size_t> rep(count);
    std::iota(rep.begin(), rep.end(), 0);
    if (steps.empty()) {
        return rep;
    }
    auto find = [&](size_t a) {
        while (rep[a] != a) {
            a = rep[a] = rep[rep[a]];
        }
        return a;
    };
    const Path& path = aln.path();
    // The bounds in the read's direction.
    const nid_t entry = flipped ? pieces.end : pieces.start;
    const nid_t exit = flipped ? pieces.start : pieces.end;

    // Join the alleles whose `pieces`, each followed by the read path's bases from mapping
    // `next` on in direction `dir`, agree over the window: the read's `bases`, or the graph
    // bases its alignment covers from mapping `cover_next` on in direction `dir`, whichever is
    // more. A read with deletions there tells apart alleles that differ beyond its bases.
    auto join = [&](const vector<string>& allele_pieces, const vector<bool>& known, int64_t next,
                    int dir, size_t bases, int64_t cover_next) {
        // Whether the read's alignment covers graph base `i` past the bound. The covered bases
        // are counted only as far as a comparison reaches, since a long read covers far more
        // than any site needs.
        size_t cover = 0;
        const int64_t cover_first = cover_next;
        auto covers = [&](size_t i) {
            while (cover <= i && cover_next >= 0 && cover_next < path.mapping_size()) {
                cover += (size_t)mapping_from_length(path.mapping((int)cover_next));
                cover_next += dir;
            }
            return i < cover;
        };
        // Whether base `i` is inside the window.
        auto within = [&](size_t i) { return i < bases || covers(i); };
        string rest;
        auto rest_at = [&](size_t i, char& c) {
            while (rest.size() <= i && next >= 0 && next < path.mapping_size()) {
                const Position& position = path.mapping((int)next).position();
                string node = graph.get_sequence(
                    graph.get_handle(position.node_id(), position.is_reverse()));
                if (dir < 0) {
                    std::reverse(node.begin(), node.end());
                }
                rest += node;
                next += dir;
            }
            if (rest.size() <= i) {
                return false;
            }
            c = rest[i];
            return true;
        };
        // Whether the read's alignment ends in a soft clip on this side: whether the edit at
        // that end of the read's whole alignment, beyond the site or not, adds read bases
        // without covering graph bases. vg writes a terminal insertion and a soft clip alike, so
        // either counts as a clip.
        const Mapping& far_mapping = path.mapping(dir > 0 ? path.mapping_size() - 1 : 0);
        bool far_clipped = false;
        if (far_mapping.edit_size() > 0) {
            const Edit& far_edit = far_mapping.edit(dir > 0 ? far_mapping.edit_size() - 1 : 0);
            far_clipped = far_edit.from_length() == 0 && far_edit.to_length() > 0;
        }
        // Whether pieces `x` and `y`, which first differ at base `i` (each followed by the read's
        // path), still explain a read clipped on this side identically. Where the clip starts is
        // the mapper's choice, so the read cannot tell them apart if under the other allele the
        // clip could start at `i` and leave the read's aligned bases placed the same way: the
        // aligned bases end no more than the pieces' length difference after `i`, the graph bases
        // they cover spell one of the two pieces, and every covered base from `i` on repeats the
        // covered base the length difference before it, a tandem copy rather than an insertion's
        // own sequence or the flank past a shorter allele. A difference inside the clip, at or
        // past the end of the aligned bases, does not tell them apart either.
        auto clip_absorbs = [&](size_t i, const string& x, const string& y) {
            const size_t difference =
                x.size() > y.size() ? x.size() - y.size() : y.size() - x.size();
            if (!far_clipped || covers(i + difference)) {
                return false;
            }
            // Every covered base is now counted, and the read's path ends within them: spell
            // them in the pieces' direction.
            string covered;
            for (int64_t m = cover_first; m >= 0 && m < path.mapping_size(); m += dir) {
                const Mapping& mapping = path.mapping((int)m);
                const Position& position = mapping.position();
                string node = graph.get_sequence(
                    graph.get_handle(position.node_id(), position.is_reverse()));
                string spelled =
                    node.substr((size_t)position.offset(), (size_t)mapping_from_length(mapping));
                if (dir < 0) {
                    std::reverse(spelled.begin(), spelled.end());
                }
                covered += spelled;
            }
            // Whether the covered bases spell piece `z` followed by the read's path, so that they
            // and the piece share one frame.
            auto follows = [&](const string& z) {
                for (size_t k = 0; k < covered.size(); ++k) {
                    char c;
                    if (k < z.size()) {
                        c = z[k];
                    } else if (!rest_at(k - z.size(), c)) {
                        return false;
                    }
                    if (c != covered[k]) {
                        return false;
                    }
                }
                return true;
            };
            if (!follows(x) && !follows(y)) {
                return false;
            }
            for (size_t k = i; k < covered.size(); ++k) {
                if (k < difference || covered[k] != covered[k - difference]) {
                    return false;
                }
            }
            return true;
        };
        // Two alleles whose pieces are identical are joined, even if they are shorter than the
        // window. Otherwise two alleles are joined only if each, followed by the read's path,
        // holds every base of the window and they agree on all of them, or the first base where
        // they do not lies where the read's clip on this side could start.
        auto agree = [&](const string& x, const string& y) {
            if (x == y) {
                return true;
            }
            for (size_t i = 0; within(i); ++i) {
                char cx;
                char cy;
                if (i < x.size()) {
                    cx = x[i];
                } else if (!rest_at(i - x.size(), cx)) {
                    return clip_absorbs(i, x, y);
                }
                if (i < y.size()) {
                    cy = y[i];
                } else if (!rest_at(i - y.size(), cy)) {
                    return clip_absorbs(i, x, y);
                }
                if (cx != cy) {
                    return clip_absorbs(i, x, y);
                }
            }
            return true;
        };
        for (size_t a = 0; a < count; ++a) {
            for (size_t b = a + 1; b < count; ++b) {
                if (known[a] && known[b] && find(a) != find(b)
                    && agree(allele_pieces[a], allele_pieces[b])) {
                    rep[find(b)] = find(a);
                }
            }
        }
    };
    const int strand = flipped ? 1 : 0;
    if (steps.front().node_id == entry) {
        // The read past the entry bound, against each allele past it and then the read's path
        // beyond the site, if it leaves through the exit bound.
        const size_t after =
            aln.sequence().size() - (steps.front().read_offset + steps.front().read_length);
        const int64_t beyond = steps.back().node_id == exit
                                   ? steps.back().mapping_index + 1
                                   : path.mapping_size();
        join(pieces.after_entry[strand], pieces.entry_known[strand], beyond, 1, after,
             steps.front().mapping_index + 1);
    }
    if (steps.back().node_id == exit) {
        // The read before the exit bound, likewise, last base first.
        const size_t before = steps.back().read_offset;
        const int64_t beyond = steps.front().node_id == entry
                                   ? steps.front().mapping_index - 1
                                   : -1;
        join(pieces.before_exit_reversed[strand], pieces.exit_known[strand], beyond, -1, before,
             steps.back().mapping_index - 1);
    }
    for (size_t a = 0; a < count; ++a) {
        rep[a] = find(a);
    }
    return rep;
}

}
