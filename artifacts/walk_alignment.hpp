#ifndef VG_WALK_ALIGNMENT_HPP_INCLUDED
#define VG_WALK_ALIGNMENT_HPP_INCLUDED

/** \file walk_alignment.hpp
 *
 * A read laid along one walk of the graph: its indels against the walk, where an indel can
 * slide to in a repeat, and what the read says about an indel of an allele.
 */

#include <cstdint>
#include <functional>
#include <string>
#include <string_view>
#include <vector>

#include <vg/vg.pb.h>

namespace vg {

using namespace std;

/// The shortest indel allele that is large: matched to the reads loosely, since they rarely spell
/// it alike.
constexpr uint32_t LARGE_INDEL_MIN_LENGTH = 50;

/// How the reads are matched to an indel allele of `LARGE_INDEL_MIN_LENGTH` bases or more. Long
/// reads show one as an indel inside the read, placed and sized a little differently by each read's
/// errors; short reads mostly as clips where the read crosses a deletion's ends. A read's indels of
/// the same kind near the breakpoint are summed, so that one the aligner split counts whole.
struct LargeIndelParams {
    /// How far from the breakpoint, in bases, a read's indel or clip may lie and still match.
    int64_t slop = 10;
    /// How far, as a share of the length, a read's indel may differ in length and still match.
    double length_ratio = 0.2;
    /// A read is REF if it spans a breakpoint by at least this many aligned bases on each side,
    /// with no clip and no matching indel there.
    int64_t flank = 20;
    /// The shortest clip counted.
    uint32_t min_clip = 20;
};

/// An insertion or deletion along a walk, in walk coordinates, the bases counted from the walk's
/// first: `deleted` bases removed from `at` on, or `inserted` placed before the base at `at`.
struct WalkIndel {
    int64_t at = 0;
    uint32_t deleted = 0;
    string inserted;

    bool operator==(const WalkIndel& other) const = default;
    /// Its length.
    uint32_t length() const {
        return deleted > 0 ? deleted : (uint32_t)inserted.size();
    }
};

/// A read's alignment along a walk: the walk bases it covers, its indels in walk order, and where
/// its aligned bases lie in the read.
struct WalkAlignment {
    /// The walk bases [begin, end) from the read's first aligned base to its last.
    int64_t begin = 0;
    int64_t end = 0;
    vector<WalkIndel> indels;
    /// A run of aligned bases: its first walk base, its first read base, and its length.
    struct Block {
        int64_t walk;
        size_t read;
        size_t length;
    };
    vector<Block> blocks;
    /// The read bases inserted before the first aligned base and after the last: the read's
    /// clips, where these mappings begin and end the read.
    size_t clip_begin = 0;
    size_t clip_end = 0;

    /// The read offset of the base aligned to walk base `x`, or -1 where none is.
    int64_t read_offset_at(int64_t x) const;
};

/// The alignment along a walk of the consecutive mappings `mappings`, the i-th on a node read the
/// way the walk reads it and starting at walk base `node_start[i]`, the first mapping's first base
/// at read offset `read_offset`. Deletions that meet are stitched into one, across mappings too.
/// Insertions before the first aligned base or after the last, which are clips, are left out. The
/// indels are where the aligner put them; see `left_align`.
WalkAlignment walk_alignment(const vector<const Mapping*>& mappings,
                             const vector<int64_t>& node_start, size_t read_offset,
                             string_view sequence);

/// Move `indel` as far left as it stays the same change, keeping it at or after `floor`. `base(x)`
/// is the walk's base at x.
void left_align(WalkIndel& indel, int64_t floor, const function<char(int64_t)>& base);

/// `left_align` each of `aln`'s indels, keeping a base before each that the read covers and that
/// no earlier indel deletes, so that each has an anchor.
void left_align(WalkAlignment& aln, const function<char(int64_t)>& base);

/// The first walk base after the repeat tract of the left-aligned `indel`: the base after it once
/// moved as far right as it stays the same change, no further than `limit`, the end of the bases
/// known.
int64_t tract_end(const WalkIndel& indel, int64_t limit, const function<char(int64_t)>& base);

/// What a read says about an indel.
enum class IndelObservation { NONE, REF, ALT, OTHER };

/// What the left-aligned alignment `aln` says about the left-aligned `indel`, whose tract ends at
/// walk base `after`: NONE if the read does not cover the anchor (`indel.at - 1`) through `after`,
/// ALT if its one indel touching that stretch is `indel`, REF if it has none, and OTHER if it has
/// another. `touching`, if given, receives the indels touching the stretch.
IndelObservation observe_indel(const WalkAlignment& aln, const WalkIndel& indel, int64_t after,
                               vector<const WalkIndel*>* touching = nullptr);

/// What the left-aligned alignment `aln` says about the left-aligned indel `indel` of
/// `LARGE_INDEL_MIN_LENGTH` bases or more, whose tract ends at walk base `after`, matched as
/// `params` says. A merged change's ALT can be such an indel. ALT if the read's indels of its kind
/// within `slop` of the tract sum to its length within `length_ratio`, or, for a deletion, if the
/// read is clipped by `min_clip` bases or more at either of its ends; REF if the read spans either
/// end by `flank` bases each side with neither; OTHER if it spans one with something else; and NONE
/// if it spans neither. The read reaches from walk base `reach_begin` to `reach_end`, which may lie
/// past the bases `aln` covers where the read carries on beyond the walk. `by_clip`, if given, is
/// set to 1 for an ALT that was a clip at the deletion's left end, 2 for one at its right end, and
/// 0 otherwise.
IndelObservation observe_large_indel(const WalkAlignment& aln, const WalkIndel& indel,
                                     int64_t after, const LargeIndelParams& params,
                                     int64_t reach_begin, int64_t reach_end,
                                     int* by_clip = nullptr);

}

#endif
