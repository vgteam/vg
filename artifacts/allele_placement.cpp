#include "allele_placement.hpp"

#include <algorithm>
#include <cstdint>
#include <omp.h>
#include <utility>

#include "site_values.hpp"

namespace vg::multipass {

using namespace std;

/// The k-mers that anchor an allele's alignment to a walk, and those that anchor it where the ones
/// before find no anchor.
static const vector<AnchorPass> placement_passes{{31, 1}, {15, 1}, {15, 4}};
/// The aligner of the bases between two anchors. The costs, and the most cells of a band, are
/// those the flat-record writer aligns with (see `BlockRecordWriter::flat_aligner` and
/// `BlockRecordWriter::flat_wide_cells`).
static const StringAlignerParams placement_aligner{.mismatch = 40,
                                                   .gap_open = 78,
                                                   .gap_extend = 7,
                                                   .long_gap_open = 162,
                                                   .long_gap_extend = 3,
                                                   .max_cells = (size_t)1 << 29};
/// The most threads that align the stretches between the anchors of one alignment at once. Each
/// can hold `max_cells` bytes of one band.
static constexpr int placement_threads = 16;

/// Return the 2-bit code of `base`, or 4 for a base that is not A, C, G or T.
static uint64_t base_code(char base) {
    switch (base) {
    case 'A':
        return 0;
    case 'C':
        return 1;
    case 'G':
        return 2;
    case 'T':
        return 3;
    default:
        return 4;
    }
}

/// Return each k-mer of length `k` that occurs in `bases` at most `most` times, as its code and
/// its offset, in the order of the codes and then the offsets. A k-mer with a base other than A,
/// C, G or T is left out.
static vector<pair<uint64_t, uint32_t>> rare_kmers(const string& bases, size_t k, size_t most) {
    vector<pair<uint64_t, uint32_t>> kmers;
    if (bases.size() < k) {
        return kmers;
    }
    kmers.reserve(bases.size() - k + 1);
    const uint64_t mask = k == 32 ? ~(uint64_t)0 : ((uint64_t)1 << (2 * k)) - 1;
    uint64_t code = 0;
    size_t valid = 0;
    for (size_t i = 0; i < bases.size(); ++i) {
        const uint64_t base = base_code(bases[i]);
        if (base == 4) {
            valid = 0;
            continue;
        }
        code = ((code << 2) | base) & mask;
        if (++valid >= k) {
            kmers.emplace_back(code, (uint32_t)(i + 1 - k));
        }
    }
    std::ranges::sort(kmers);
    size_t kept = 0;
    for (size_t i = 0; i < kmers.size();) {
        size_t end = i + 1;
        while (end < kmers.size() && kmers[end].first == kmers[i].first) {
            ++end;
        }
        if (end - i <= most) {
            for (; i < end; ++i) {
                kmers[kept++] = kmers[i];
            }
        }
        i = end;
    }
    kmers.resize(kept);
    return kmers;
}

/// Return the offsets in `first` and `second` of the matches of the k-mers of `pass` that both
/// have, as the longest chain of them that goes forward in both, in order.
vector<pair<uint32_t, uint32_t>> chained_matches(const string& first, const string& second,
                                                 const AnchorPass& pass) {
    vector<pair<uint32_t, uint32_t>> matches;
    {
        const vector<pair<uint64_t, uint32_t>> in_first = rare_kmers(first, pass.kmer, pass.most);
        const vector<pair<uint64_t, uint32_t>> in_second =
            rare_kmers(second, pass.kmer, pass.most);
        for (size_t i = 0, j = 0; i < in_first.size() && j < in_second.size();) {
            if (in_first[i].first < in_second[j].first) {
                ++i;
            } else if (in_second[j].first < in_first[i].first) {
                ++j;
            } else {
                // Each occurrence in `first` matches each in `second`.
                size_t i_end = i;
                size_t j_end = j;
                while (i_end < in_first.size() && in_first[i_end].first == in_first[i].first) {
                    ++i_end;
                }
                while (j_end < in_second.size() && in_second[j_end].first == in_second[j].first) {
                    ++j_end;
                }
                for (size_t a = i; a < i_end; ++a) {
                    for (size_t b = j; b < j_end; ++b) {
                        matches.emplace_back(in_first[a].second, in_second[b].second);
                    }
                }
                i = i_end;
                j = j_end;
            }
        }
    }
    // By offset in `first`, and the greatest offset in `second` first among those at one offset,
    // so that a chain takes at most one of them.
    std::ranges::sort(matches, [](const auto& a, const auto& b) {
        return a.first != b.first ? a.first < b.first : a.second > b.second;
    });
    // The longest chain whose offsets in `second` increase, as the offsets in `first` do: `tails`
    // holds, for each chain length, the match ending the chain of that length with the least
    // offset in `second`.
    vector<size_t> tails;
    vector<size_t> before(matches.size());
    for (size_t m = 0; m < matches.size(); ++m) {
        auto place = std::ranges::lower_bound(tails, matches[m].second, {},
                                              [&](size_t t) { return matches[t].second; });
        before[m] = place == tails.begin() ? SIZE_MAX : *(place - 1);
        if (place == tails.end()) {
            tails.push_back(m);
        } else {
            *place = m;
        }
    }
    vector<pair<uint32_t, uint32_t>> chain;
    for (size_t m = tails.empty() ? SIZE_MAX : tails.back(); m != SIZE_MAX; m = before[m]) {
        chain.push_back(matches[m]);
    }
    std::ranges::reverse(chain);
    return chain;
}

/// Add a run of `length` bases of `op` to `runs`, joining it to the last run if that has the
/// same operation.
static void append_run(vector<AlignmentRun>& runs, AlignmentOp op, size_t length) {
    if (length == 0) {
        return;
    }
    if (!runs.empty() && runs.back().op == op) {
        runs.back().length += length;
    } else {
        runs.push_back(AlignmentRun{op, length});
    }
}

/// The anchors of an alignment, as their starts in the two strings and their lengths. Each starts
/// past the end of the one before in both strings.
struct WalkAnchor {
    size_t first;
    size_t second;
    size_t length;
};

/// Return the anchors of `first` and `second` made of the chained matches of the k-mers of
/// `pass`. Matches that touch or overlap on one diagonal are one anchor, and a match that
/// overlaps the anchor before it on another diagonal is cut to start past it.
static vector<WalkAnchor> find_anchors(const string& first, const string& second,
                                   const AnchorPass& pass) {
    const size_t k = pass.kmer;
    vector<WalkAnchor> anchors;
    for (const auto& [i, j] : chained_matches(first, second, pass)) {
        if (anchors.empty()) {
            anchors.push_back(WalkAnchor{i, j, k});
            continue;
        }
        WalkAnchor& last = anchors.back();
        const size_t last_first = last.first + last.length;
        const size_t last_second = last.second + last.length;
        const bool same_diagonal =
            (int64_t)i - (int64_t)last.first == (int64_t)j - (int64_t)last.second;
        if (same_diagonal && i <= last_first) {
            last.length = i + k - last.first;
            continue;
        }
        const size_t overlap = std::max({last_first > i ? last_first - i : 0,
                                         last_second > j ? last_second - j : 0});
        if (overlap < k) {
            anchors.push_back(WalkAnchor{i + overlap, j + overlap, k - overlap});
        }
    }
    return anchors;
}

/// Add to `runs` the alignment of `first` to `second` with `aligner`, and return false, adding
/// nothing, if it does not fit the aligner's limits.
static bool add_aligned(const string& first, const string& second,
                        const StringAlignerParams& aligner, vector<AlignmentRun>& runs) {
    if (first.empty() && second.empty()) {
        return true;
    }
    const optional<StringAlignment> aligned = align_global(first, second, aligner);
    if (!aligned) {
        return false;
    }
    for (const AlignmentRun& run : aligned->runs) {
        append_run(runs, run.op, run.length);
    }
    return true;
}

/**
 * Add to `runs` an alignment of `first` to `second` that has the bases of the longer string past
 * a window at one of its ends as one gap, and return false, adding nothing, if neither end's fits
 * the aligner.
 *
 * The window holds twice as many bases as the shorter string, and is aligned to all of it. The
 * end whose alignment costs less is taken, the start where the two cost the same.
 */
static bool add_at_one_end(const string& first, const string& second,
                           const StringAlignerParams& aligner, vector<AlignmentRun>& runs) {
    const bool deletion = first.size() > second.size();
    const string& longer = deletion ? first : second;
    const string& shorter = deletion ? second : first;
    const size_t window = std::min(longer.size(), 2 * shorter.size());
    if (shorter.empty() || window == longer.size()) {
        return false;
    }
    const AlignmentOp gap = deletion ? AlignmentOp::Deletion : AlignmentOp::Insertion;
    auto align_window = [&](size_t from) {
        const string part = longer.substr(from, window);
        return deletion ? align_global(part, shorter, aligner)
                        : align_global(shorter, part, aligner);
    };
    const optional<StringAlignment> at_start = align_window(0);
    const optional<StringAlignment> at_end = align_window(longer.size() - window);
    if (!at_start && !at_end) {
        return false;
    }
    const bool start = at_start && (!at_end || at_start->cost <= at_end->cost);
    if (!start) {
        append_run(runs, gap, longer.size() - window);
    }
    for (const AlignmentRun& run : (start ? at_start : at_end)->runs) {
        append_run(runs, run.op, run.length);
    }
    if (start) {
        append_run(runs, gap, longer.size() - window);
    }
    return true;
}

/**
 * Add to `runs` an alignment of `first` to `second` anchored by the k-mers of anchoring pass
 * `pass`.
 *
 * Each stretch between two anchors, or before the first or after the last, is aligned with the
 * aligner, and where that does not fit, anchored again, from the first pass. Where two strings
 * have no anchor, they are aligned with the aligner, unless `tried` says that did not fit, then
 * anchored by the next pass of unique k-mers. Where none is left, the shorter is aligned at one
 * end of the longer (see `add_at_one_end`), and where that does not fit, they are anchored by the
 * next pass of repeated k-mers, and are otherwise one deletion and one insertion.
 */
static void add_anchored(const string& first, const string& second, size_t pass, bool tried,
                         vector<AlignmentRun>& runs) {
    const StringAlignerParams& aligner = placement_aligner;
    const vector<WalkAnchor> anchors = find_anchors(first, second, placement_passes[pass]);
    if (anchors.empty()) {
        if (!tried && add_aligned(first, second, aligner, runs)) {
            return;
        }
        const size_t next = pass + 1;
        const bool more = next < placement_passes.size();
        if (more && placement_passes[next].most == 1) {
            add_anchored(first, second, next, true, runs);
            return;
        }
        if (add_at_one_end(first, second, aligner, runs)) {
            return;
        }
        if (more) {
            add_anchored(first, second, next, true, runs);
            return;
        }
        append_run(runs, AlignmentOp::Deletion, first.size());
        append_run(runs, AlignmentOp::Insertion, second.size());
        return;
    }
    // The stretches before each anchor and after the last, which are aligned apart from one
    // another: on threads, where this is not already one of several, and then joined in order.
    struct Stretch {
        size_t first;
        size_t first_end;
        size_t second;
        size_t second_end;
    };
    vector<Stretch> stretches;
    stretches.reserve(anchors.size() + 1);
    size_t i = 0;
    size_t j = 0;
    for (const WalkAnchor& anchor : anchors) {
        stretches.push_back(Stretch{i, anchor.first, j, anchor.second});
        i = anchor.first + anchor.length;
        j = anchor.second + anchor.length;
    }
    stretches.push_back(Stretch{i, first.size(), j, second.size()});
    vector<vector<AlignmentRun>> aligned(stretches.size());
    auto align_stretch = [&](size_t s) {
        const Stretch& stretch = stretches[s];
        const string part_first = first.substr(stretch.first, stretch.first_end - stretch.first);
        const string part_second =
            second.substr(stretch.second, stretch.second_end - stretch.second);
        if (!add_aligned(part_first, part_second, aligner, aligned[s])) {
            add_anchored(part_first, part_second, 0, true, aligned[s]);
        }
    };
    const int threads = omp_in_parallel() ? 1 : std::min(omp_get_max_threads(), placement_threads);
#pragma omp parallel for num_threads(threads) schedule(dynamic, 1) if(threads > 1)
    for (size_t s = 0; s < stretches.size(); ++s) {
        align_stretch(s);
    }
    for (size_t s = 0; s < stretches.size(); ++s) {
        for (const AlignmentRun& run : aligned[s]) {
            append_run(runs, run.op, run.length);
        }
        if (s < anchors.size()) {
            append_run(runs, AlignmentOp::Match, anchors[s].length);
        }
    }
}

/**
 * Align all of `first` to all of `second`, for strings too long for one alignment.
 *
 * The k-mers of the first anchoring pass that both strings have are matched, and the longest
 * chain of the matches in the order of both strings is kept. Matches that touch or overlap on one
 * diagonal are one anchor. The bases between two anchors, and before the first and after the
 * last, are aligned with the placement aligner. A stretch whose alignment does not fit the
 * aligner's limits is anchored again by the k-mers within it. Two strings with no anchor are
 * aligned with the aligner, or anchored by the next pass of k-mers that occur once. Where none is
 * left, the shorter is aligned at one end of the longer, the rest of the longer being one gap;
 * where that does not fit they are anchored by the next pass, of k-mers that can occur more than
 * once, and otherwise they are a deletion of the bases of `first` and an insertion of those of
 * `second`. Gaps are then moved left (see `left_align_gaps`).
 */
static vector<AlignmentRun> align_anchored(const string& first, const string& second) {
    vector<AlignmentRun> runs;
    add_anchored(first, second, 0, false, runs);
    left_align_gaps(first, second, runs);
    return runs;
}

optional<Placement> place_on_called_walk(const HandleGraph& graph, const Traversal& walk,
                                         const handle_t& start, const handle_t& end,
                                         const string& allele) {
    if (walk.size() < 2 || walk.front() != start || walk.back() != end
        || graph.get_id(start) == graph.get_id(end)) {
        return std::nullopt;
    }
    // The first base of each step in the bases the walk spells.
    vector<size_t> starts;
    string spelled;
    for (const handle_t& step : walk) {
        starts.push_back(spelled.size());
        spelled += graph.get_sequence(step);
    }
    const size_t before = starts[1];
    const string called = spelled.substr(before, starts.back() - before);
    Placement placed;
    placed.runs = align_anchored(called, allele);
    placed.edits = walk_edits(starts, allele, placed.runs);
    // Spell the walk with the changes, as the commit will.
    CandidateAlleles check;
    check.walks.push_back(walk);
    check.edits.push_back(placed.edits);
    string with_changes;
    for (const string& step : check.step_sequences(graph, 0)) {
        with_changes += step;
    }
    if (placed.edits.empty()) {
        with_changes = std::move(spelled);
    }
    const size_t after = graph.get_length(end);
    if (with_changes.size() != before + allele.size() + after
        || with_changes.compare(before, allele.size(), allele) != 0) {
        return std::nullopt;
    }
    return placed;
}

}
