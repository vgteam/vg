#include "walk_alignment.hpp"
#include "walk_alignment_internal.hpp"
#include "../src/utility.hpp"
#include "../src/alignment.hpp"

#include <algorithm>
#include <cctype>
#include <cmath>
#include <cstdint>
#include <functional>
#include <string>
#include <string_view>
#include <utility>
#include <vector>

namespace vg {

using namespace std;

bool path_in_graph(const HandleGraph& graph, const Alignment& aln) {
    return std::ranges::all_of(aln.path().mapping(), [&](const Mapping& m) {
        return graph.has_node(m.position().node_id());
    });
}

int64_t WalkAlignment::read_offset_at(int64_t x) const {
    auto it = std::ranges::upper_bound(blocks, x, {}, &Block::walk);
    if (it == blocks.begin()) {
        return -1;
    }
    --it;
    if (x >= it->walk + (int64_t)it->length) {
        return -1;
    }
    return (int64_t)it->read + (x - it->walk);
}

namespace {

/// A builder of a read's `WalkAlignment`, fed the read's edits in walk order.
///
/// Indels wait for an aligned base after them, so that the insertion of a trailing clip is left
/// out. Indels before the first aligned base are left out too, as part of the leading clip.
class WalkAlignmentBuilder {
public:
    /// Start a read whose first edit's first base is at read offset `read_offset` in `sequence`.
    WalkAlignmentBuilder(size_t read_offset, string_view sequence)
        : read_offset(read_offset), sequence(sequence), read_pos(read_offset),
          read_after_aligned(read_offset) {}

    /// Add `length` aligned bases from walk base `walk_pos`.
    void aligned(int64_t walk_pos, size_t length) {
        if (!started) {
            out.begin = walk_pos;
            out.clip_begin = read_pos - read_offset;
            started = true;
        }
        read_after_aligned = read_pos + length;
        for (WalkIndel& p : pending) {
            out.indels.push_back(std::move(p));
        }
        pending.clear();
        if (!out.blocks.empty()
            && out.blocks.back().walk + (int64_t)out.blocks.back().length == walk_pos
            && out.blocks.back().read + out.blocks.back().length == read_pos) {
            out.blocks.back().length += length;
        } else {
            out.blocks.emplace_back(walk_pos, read_pos, length);
        }
        out.end = walk_pos + (int64_t)length;
        read_pos += length;
    }

    /// Add a deletion of the `length` walk bases from walk base `walk_pos`, stitched onto a
    /// pending deletion that ends there.
    void deleted(int64_t walk_pos, size_t length) {
        if (!started) {
            return;
        }
        if (!pending.empty() && pending.back().deleted > 0
            && pending.back().at + (int64_t)pending.back().deleted == walk_pos) {
            pending.back().deleted += (uint32_t)length;
        } else {
            WalkIndel d;
            d.at = walk_pos;
            d.deleted = (uint32_t)length;
            pending.push_back(std::move(d));
        }
    }

    /// Add an insertion of the next `length` read bases before walk base `walk_pos`, joined onto a
    /// pending insertion there.
    void inserted(int64_t walk_pos, size_t length) {
        if (started) {
            // Bases past the end of the sequence are left empty.
            string bases = read_pos + length <= sequence.size()
                               ? string(sequence.substr(read_pos, length))
                               : string();
            for (char& b : bases) {
                b = (char)toupper(b);
            }
            if (!pending.empty() && pending.back().deleted == 0
                && pending.back().at == walk_pos) {
                pending.back().inserted += bases;
            } else {
                WalkIndel ins;
                ins.at = walk_pos;
                ins.inserted = std::move(bases);
                pending.push_back(std::move(ins));
            }
        }
        read_pos += length;
    }

    /// Return the alignment, with its trailing clip measured.
    WalkAlignment finish() {
        if (started) {
            out.clip_end = read_pos - read_after_aligned;
        }
        return std::move(out);
    }

private:
    const size_t read_offset;
    const string_view sequence;
    WalkAlignment out;
    /// The read offset of the next edit's first base.
    size_t read_pos;
    /// Whether an aligned base has been added.
    bool started = false;
    /// The indels since the last aligned base.
    vector<WalkIndel> pending;
    /// The read offset after the last aligned base.
    size_t read_after_aligned;
};

} // namespace

WalkAlignment walk_alignment(const vector<const Mapping*>& mappings,
                             const vector<int64_t>& node_start, size_t read_offset,
                             string_view sequence) {
    WalkAlignmentBuilder builder(read_offset, sequence);
    for (size_t i = 0; i < mappings.size(); ++i) {
        const Mapping& m = *mappings[i];
        int64_t walk_pos = node_start[i] + (int64_t)m.position().offset();
        for (const Edit& e : m.edit()) {
            auto from = (size_t)e.from_length();
            auto to = (size_t)e.to_length();
            if (const size_t both = std::min(from, to); both > 0) {
                builder.aligned(walk_pos, both);
                walk_pos += (int64_t)both;
                from -= both;
                to -= both;
            }
            if (from > 0) {
                builder.deleted(walk_pos, from);
                walk_pos += (int64_t)from;
            } else if (to > 0) {
                builder.inserted(walk_pos, to);
            }
        }
    }
    return builder.finish();
}

void left_align(WalkIndel& indel, int64_t floor, const function<char(int64_t)>& base) {
    if (indel.deleted > 0) {
        while (indel.at > floor && base(indel.at - 1) == base(indel.at + indel.deleted - 1)) {
            --indel.at;
        }
    } else if (!indel.inserted.empty()) {
        while (indel.at > floor && base(indel.at - 1) == indel.inserted.back()) {
            indel.inserted.pop_back();
            indel.inserted.insert(indel.inserted.begin(), base(indel.at - 1));
            --indel.at;
        }
    }
}

void left_align(WalkAlignment& aln, const function<char(int64_t)>& base) {
    int64_t floor = aln.begin + 1;
    for (WalkIndel& indel : aln.indels) {
        if (indel.at > floor) {
            left_align(indel, floor, base);
        }
        floor = std::max(floor, indel.at + (int64_t)indel.deleted + 1);
    }
}

int64_t tract_end(const WalkIndel& indel, int64_t limit, const function<char(int64_t)>& base) {
    if (indel.deleted > 0) {
        int64_t p = indel.at;
        while (p + (int64_t)indel.deleted < limit && base(p) == base(p + indel.deleted)) {
            ++p;
        }
        return p + (int64_t)indel.deleted;
    }
    string moving = indel.inserted;
    int64_t p = indel.at;
    while (!moving.empty() && p < limit && base(p) == moving[0]) {
        moving.erase(moving.begin());
        moving.push_back(base(p));
        ++p;
    }
    return p;
}

IndelObservation observe_indel(const WalkAlignment& aln, const WalkIndel& indel, int64_t after,
                               vector<const WalkIndel*>* touching) {
    const int64_t anchor = indel.at - 1;
    if (touching != nullptr) {
        touching->clear();
    }
    if (anchor < aln.begin || after >= aln.end) {
        return IndelObservation::NONE;
    }
    // Find the first indel ending after the anchor. The indels are in walk order and do not
    // overlap, so their ends are in order too.
    auto it = std::ranges::lower_bound(aln.indels, anchor + 1, {}, [](const WalkIndel& d) {
        return d.at + (int64_t)std::max<uint32_t>(d.deleted, 1);
    });
    size_t count = 0;
    const WalkIndel* only = nullptr;
    for (; it != aln.indels.end() && it->at <= after; ++it) {
        const bool touches = it->deleted > 0 ? it->at + (int64_t)it->deleted > anchor
                                             : it->at > anchor;
        if (touches) {
            ++count;
            only = std::to_address(it);
            if (touching != nullptr) {
                touching->push_back(only);
            }
        }
    }
    if (count == 0) {
        return IndelObservation::REF;
    }
    return count == 1 && *only == indel ? IndelObservation::ALT : IndelObservation::OTHER;
}

namespace {

/// Return the number of bases of the indels of `aln` that are of the kind `deletion` says and lie
/// near the walk bases [lo, hi]. A deletion is near if it ends at or after `lo`, and an insertion
/// if it is at or after `lo`, and either if it starts no later than `hi`.
int64_t near_indel_bases(const WalkAlignment& aln, bool deletion, int64_t lo, int64_t hi) {
    int64_t near = 0;
    for (const WalkIndel& d : aln.indels) {
        if (d.at > hi) {
            break;
        }
        if (deletion && d.deleted > 0 && d.at + (int64_t)d.deleted >= lo) {
            near += d.deleted;
        } else if (!deletion && d.deleted == 0 && d.at >= lo) {
            near += (int64_t)d.inserted.size();
        }
    }
    return near;
}

/// Return which end of a deletion the read `aln` is clipped at: 1 if its aligned bases end at the
/// deletion's left end `left`, 2 if they start at its right end `right`, and 0 if neither. The
/// clip must be `min_clip` bases or more, and the aligned bases must meet the end within `slop`,
/// or `room` bases further right, as far as the deletion's tract lets it slide.
int deletion_clip_end(const WalkAlignment& aln, int64_t left, int64_t right, int64_t room,
                      const LargeIndelParams& params) {
    if (aln.clip_end >= params.min_clip && aln.end >= left - params.slop
        && aln.end <= left + room + params.slop) {
        return 1;
    }
    if (aln.clip_begin >= params.min_clip && aln.begin >= right - params.slop
        && aln.begin <= right + room + params.slop) {
        return 2;
    }
    return 0;
}

} // namespace

IndelObservation observe_large_indel(const WalkAlignment& aln, const WalkIndel& indel,
                                     int64_t after, const LargeIndelParams& params,
                                     int64_t reach_begin, int64_t reach_end, int* by_clip) {
    if (by_clip != nullptr) {
        *by_clip = 0;
    }
    const bool deletion = indel.deleted > 0;
    const auto length = (int64_t)indel.length();
    // The change's two ends, the bases after the anchor and after the deleted bases, and how far
    // its tract lets it slide right.
    const int64_t left = indel.at;
    const int64_t right = deletion ? indel.at + length : indel.at;
    const int64_t room = std::max<int64_t>(0, after - right);
    const int64_t lo = left - 1 - params.slop;
    const int64_t hi = after + params.slop;
    const int64_t near = near_indel_bases(aln, deletion, lo, hi);
    const double tolerance = params.length_ratio * (double)length;
    if (std::abs((double)(near - length)) <= tolerance) {
        return IndelObservation::ALT;
    }
    // A deletion's read can be clipped where its aligned bases meet one end, the rest of the read
    // being the bases past the other end.
    if (deletion) {
        if (const int end = deletion_clip_end(aln, left, right, room, params); end != 0) {
            if (by_clip != nullptr) {
                *by_clip = end;
            }
            return IndelObservation::ALT;
        }
    }
    auto spans = [&](int64_t from, int64_t to) {
        return reach_begin <= from - params.flank && reach_end >= to + params.flank;
    };
    if (!spans(left, left + room) && !(deletion && spans(right, right + room))) {
        return IndelObservation::NONE;
    }
    const bool clip_before = aln.clip_end > 0 && aln.end >= lo && aln.end <= hi;
    const bool clip_after = aln.clip_begin > 0 && aln.begin >= lo && aln.begin <= hi;
    if ((double)near < tolerance && !clip_before && !clip_after) {
        return IndelObservation::REF;
    }
    return IndelObservation::OTHER;
}

}
