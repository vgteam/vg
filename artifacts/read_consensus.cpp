/** \file
 * Implements the consensus of reads that span one window.
 */

#include "read_consensus.hpp"
#include "plegma_consensus.hpp"

#include <algorithm>
#include <array>
#include <cstdlib>
#include <limits>
#include <numeric>

namespace vg {

namespace {

/// The votes a base of the backbone can get: the four bases, any other character, a deletion.
constexpr size_t VOTES = 6;
constexpr size_t DELETION_VOTE = 5;

/// Return the vote that a read with `base` casts.
size_t vote_of(char base) {
    switch (base) {
    case 'A': return 0;
    case 'C': return 1;
    case 'G': return 2;
    case 'T': return 3;
    default: return 4;
    }
}

/// Return the base that vote `vote` stands for.
char base_of(size_t vote) {
    return "ACGTN"[vote];
}

/// Return the indexes of at most `limit` of `strings`, those whose lengths are nearest the
/// median length, in the order of the vector.
vector<size_t> nearest_median_length(const vector<const string*>& strings, size_t limit) {
    vector<size_t> order(strings.size());
    std::iota(order.begin(), order.end(), 0);
    if (strings.size() <= limit) {
        return order;
    }
    vector<size_t> lengths;
    lengths.reserve(strings.size());
    for (const string* s : strings) {
        lengths.push_back(s->size());
    }
    std::ranges::nth_element(lengths, lengths.begin() + (ptrdiff_t)(lengths.size() / 2));
    const auto median = (int64_t)lengths[lengths.size() / 2];
    std::ranges::stable_sort(order, [&](size_t a, size_t b) {
        return std::llabs((int64_t)strings[a]->size() - median)
               < std::llabs((int64_t)strings[b]->size() - median);
    });
    order.resize(limit);
    std::ranges::sort(order);
    return order;
}

/// The medoid of some strings, and the sum of its edit distances to the others.
struct Medoid {
    size_t index = 0;
    int64_t distance = 0;
};

/// Return the first of `strings` with the least summed edit distance to the others, or nothing
/// if an edit distance is not found. A string that more than half of them equal is the medoid,
/// and is found without aligning.
optional<Medoid> medoid_of(const vector<const string*>& strings, bool need_distance) {
    if (!need_distance) {
        for (size_t i = 0; i < strings.size(); ++i) {
            size_t same = 0;
            for (const string* other : strings) {
                same += *other == *strings[i];
            }
            if (same * 2 > strings.size()) {
                return Medoid{i, 0};
            }
        }
    }
    vector<int64_t> sums(strings.size(), 0);
    for (size_t i = 0; i < strings.size(); ++i) {
        for (size_t j = i + 1; j < strings.size(); ++j) {
            const optional<int64_t> distance = edit_distance(*strings[i], *strings[j]);
            if (!distance) {
                return std::nullopt;
            }
            sums[i] += *distance;
            sums[j] += *distance;
        }
    }
    const size_t best = (size_t)(std::ranges::min_element(sums) - sums.begin());
    return Medoid{best, sums[best]};
}

/// Return one round (see `consensus_round`).
optional<string> vote(const vector<const string*>& reads, const string& backbone,
                      const ReadConsensusParams& params, bool settle = false) {
    vector<std::array<uint32_t, VOTES>> columns(backbone.size(), std::array<uint32_t, VOTES>{});
    // The strings the reads insert before each base of the backbone, and after the last.
    vector<vector<string>> inserted(backbone.size() + 1);
    auto settled = [&](size_t left) {
        for (size_t i = 0; i < backbone.size(); ++i) {
            const size_t own = vote_of(backbone[i]);
            for (size_t v = 0; v < VOTES; ++v) {
                if (v != own && columns[i][v] + left > columns[i][own]) {
                    return false;
                }
            }
        }
        return std::ranges::all_of(inserted, [&](const vector<string>& at) {
            return (at.size() + left) * 2 <= reads.size();
        });
    };
    for (size_t aligned = 0; aligned < reads.size(); ++aligned) {
        const string* read = reads[aligned];
        if (settle && 2 * aligned > reads.size() && settled(reads.size() - aligned)) {
            return backbone;
        }
        optional<StringAlignment> alignment = align_global(backbone, *read, params.aligner);
        if (!alignment) {
            return std::nullopt;
        }
        left_align_gaps(backbone, *read, alignment->runs);
        size_t i = 0;
        size_t j = 0;
        for (const AlignmentRun& run : alignment->runs) {
            switch (run.op) {
            case AlignmentOp::Match:
            case AlignmentOp::Mismatch:
                for (size_t k = 0; k < run.length; ++k) {
                    ++columns[i++][vote_of((*read)[j++])];
                }
                break;
            case AlignmentOp::Deletion:
                for (size_t k = 0; k < run.length; ++k) {
                    ++columns[i++][DELETION_VOTE];
                }
                break;
            case AlignmentOp::Insertion:
                inserted[i].push_back(read->substr(j, run.length));
                j += run.length;
                break;
            }
        }
    }

    string result;
    result.reserve(backbone.size());
    for (size_t i = 0; i <= backbone.size(); ++i) {
        if (inserted[i].size() * 2 > reads.size()) {
            vector<const string*> all;
            for (const string& s : inserted[i]) {
                all.push_back(&s);
            }
            vector<const string*> compared;
            for (size_t index : nearest_median_length(all, params.max_medoid)) {
                compared.push_back(all[index]);
            }
            const optional<Medoid> medoid = medoid_of(compared, false);
            if (!medoid) {
                return std::nullopt;
            }
            result += *compared[medoid->index];
        }
        if (i == backbone.size()) {
            break;
        }
        const size_t own = vote_of(backbone[i]);
        size_t best = own;
        for (size_t v = 0; v < VOTES; ++v) {
            if (columns[i][v] > columns[i][best]) {
                best = v;
            }
        }
        if (best == own) {
            result += backbone[i];
        } else if (best != DELETION_VOTE) {
            result += base_of(best);
        }
    }
    return result;
}

/// Return true if every base of `bases` is `base`.
bool all_are(const string& bases, size_t from, size_t length, char base) {
    for (size_t k = 0; k < length; ++k) {
        if (bases[from + k] != base) {
            return false;
        }
    }
    return true;
}

/// Return a suffix of `before` of at least `min_flank` bases for plegma, extending past any
/// homopolymer run straddling the cut plus one anchor base (capped at 64 bases).
string plegma_flank_left(const string& before, size_t min_flank) {
    if (min_flank == 0 || before.empty()) {
        return "";
    }
    constexpr size_t MAX_FLANK = 64;
    const size_t cap = std::min(before.size(), MAX_FLANK);
    size_t len = std::min(cap, min_flank);
    const char run_base = before[before.size() - len];
    while (len < cap && before[before.size() - len - 1] == run_base) {
        ++len;
    }
    if (len < cap && before[before.size() - len] == run_base) {
        ++len;
    }
    return before.substr(before.size() - len);
}

/// Return a prefix of `after` of at least `min_flank` bases for plegma, extending past any
/// homopolymer run straddling the cut plus one anchor base (capped at 64 bases).
string plegma_flank_right(const string& after, size_t min_flank) {
    if (min_flank == 0 || after.empty()) {
        return "";
    }
    constexpr size_t MAX_FLANK = 64;
    const size_t cap = std::min(after.size(), MAX_FLANK);
    size_t len = std::min(cap, min_flank);
    const char run_base = after[len - 1];
    while (len < cap && after[len] == run_base) {
        ++len;
    }
    if (len < cap && after[len - 1] == run_base) {
        ++len;
    }
    return after.substr(0, len);
}

}

optional<string> consensus_round(const vector<string>& reads, const string& backbone,
                                 const ReadConsensusParams& params, bool settle) {
    vector<const string*> all;
    all.reserve(reads.size());
    for (const string& read : reads) {
        all.push_back(&read);
    }
    return vote(all, backbone, params, settle);
}

optional<int64_t> edit_distance(const string& first, const string& second) {
    StringAlignerParams unit;
    unit.mismatch = 1;
    unit.gap_open = 0;
    unit.gap_extend = 1;
    unit.long_gaps = false;
    unit.wavefront = true;
    const optional<StringAlignment> alignment = align_global(first, second, unit);
    if (!alignment) {
        return std::nullopt;
    }
    return alignment->cost;
}

optional<string> keep_homopolymer_lengths(const string& sequence, const string& backbone,
                                          const StringAlignerParams& aligner, size_t min_run) {
    optional<StringAlignment> alignment = align_global(backbone, sequence, aligner);
    if (!alignment) {
        return std::nullopt;
    }
    vector<AlignmentRun>& runs = alignment->runs;
    left_align_gaps(backbone, sequence, runs);
    string result;
    result.reserve(sequence.size());
    size_t i = 0;
    size_t j = 0;
    for (size_t r = 0; r < runs.size(); ++r) {
        const AlignmentRun& run = runs[r];
        if (run.op == AlignmentOp::Match || run.op == AlignmentOp::Mismatch) {
            result.append(sequence, j, run.length);
            i += run.length;
            j += run.length;
            continue;
        }
        const bool insertion = run.op == AlignmentOp::Insertion;
        const char base = insertion ? sequence[j] : backbone[i];
        // The gap changes the length of a run if its bases are all one base and the matched
        // base before or after it is that base too.
        bool in_run = all_are(insertion ? sequence : backbone, insertion ? j : i, run.length, base);
        if (in_run) {
            const bool before = r > 0 && runs[r - 1].op == AlignmentOp::Match
                                && backbone[i - 1] == base;
            const size_t next = insertion ? i : i + run.length;
            const bool after = r + 1 < runs.size() && runs[r + 1].op == AlignmentOp::Match
                               && backbone[next] == base;
            in_run = before || after;
        }
        if (in_run) {
            // The run in the backbone that the gap lengthens or shortens.
            size_t first = i;
            while (first > 0 && backbone[first - 1] == base) {
                --first;
            }
            size_t past = i;
            while (past < backbone.size() && backbone[past] == base) {
                ++past;
            }
            in_run = past - first >= min_run;
        }
        if (insertion) {
            if (!in_run) {
                result.append(sequence, j, run.length);
            }
            j += run.length;
        } else {
            if (in_run) {
                result.append(backbone, i, run.length);
            }
            i += run.length;
        }
    }
    return result;
}

optional<string> read_consensus(const vector<string>& reads, const string& backbone,
                                const ReadConsensusParams& params, const string& before,
                                const string& after, const vector<bool>& is_reverse) {
    if (reads.size() < std::max<size_t>(params.min_reads, 1)) {
        return std::nullopt;
    }
    // A run of one base is measured through the window's ends: with the bases beside the window,
    // as many as the shortest run kept.
    const string left = before.substr(before.size() - std::min(before.size(),
                                                               params.homopolymer_min_run));
    const string right = after.substr(0, params.homopolymer_min_run);
    auto keep_lengths = [&](const string& sequence) -> optional<string> {
        optional<string> kept = keep_homopolymer_lengths(left + sequence + right,
                                                         left + backbone + right, params.aligner,
                                                         params.homopolymer_min_run);
        if (!kept || !kept->starts_with(left) || !kept->ends_with(right)
            || kept->size() < left.size() + right.size()) {
            // A gap left in the bases beside the window: the window alone is measured.
            return keep_homopolymer_lengths(sequence, backbone, params.aligner,
                                            params.homopolymer_min_run);
        }
        return kept->substr(left.size(), kept->size() - left.size() - right.size());
    };
    vector<const string*> all;
    all.reserve(reads.size());
    for (const string& read : reads) {
        all.push_back(&read);
    }
    const vector<size_t> selected = nearest_median_length(all, params.max_reads);
    vector<const string*> used;
    used.reserve(selected.size() + 1);
    for (size_t index : selected) {
        used.push_back(all[index]);
    }

    const bool keep_hp = params.keep_homopolymer_lengths && params.homopolymer_min_run > 0;
    if (params.method == ConsensusMethod::plegma) {
        // Optionally include the backbone as one more sequence beside the reads.
        if (params.plegma_include_backbone) {
            used.insert(used.begin(), &backbone);
        }
        vector<int32_t> strands;
        const vector<int32_t>* strands_ptr = nullptr;
        if (params.hp_model != nullptr) {
            strands.reserve(used.size());
            if (params.plegma_include_backbone) {
                strands.push_back(PLEGMA_READ_STRAND_UNKNOWN);
            }
            const bool have_strands = is_reverse.size() == reads.size();
            for (size_t index : selected) {
                strands.push_back(have_strands ? (is_reverse[index] ? PLEGMA_READ_STRAND_REVERSE
                                                                    : PLEGMA_READ_STRAND_FORWARD)
                                               : PLEGMA_READ_STRAND_UNKNOWN);
            }
            strands_ptr = &strands;
        }
        const string flank_left = plegma_flank_left(before, params.plegma_flank);
        const string flank_right = plegma_flank_right(after, params.plegma_flank);
        optional<string> built;
        if (!flank_left.empty() || !flank_right.empty()) {
            vector<string> padded;
            vector<const string*> padded_ptrs;
            padded.reserve(used.size());
            padded_ptrs.reserve(used.size());
            for (const string* seq : used) {
                string full;
                full.reserve(flank_left.size() + seq->size() + flank_right.size());
                full += flank_left;
                full += *seq;
                full += flank_right;
                padded.push_back(std::move(full));
            }
            for (const string& seq : padded) {
                padded_ptrs.push_back(&seq);
            }
            optional<string> padded_built =
                plegma_consensus(padded_ptrs, strands_ptr, params.hp_model.get());
            if (padded_built && padded_built->size() >= flank_left.size() + flank_right.size()
                && padded_built->starts_with(flank_left) && padded_built->ends_with(flank_right)) {
                built = padded_built->substr(
                    flank_left.size(),
                    padded_built->size() - flank_left.size() - flank_right.size());
            }
        }
        if (!built) {
            built = plegma_consensus(used, strands_ptr, params.hp_model.get());
        }
        if (!built || !keep_hp) {
            return built;
        }
        return keep_lengths(*built);
    }

    // One round from the backbone. The backbone is the consensus where that round changes
    // nothing, or only what `keep_homopolymer_lengths` undoes, and the reads are neither all
    // longer than the backbone nor all shorter.
    // The first round is cut short where it cannot change the backbone, which is then the
    // consensus if the reads are neither all longer nor all shorter.
    const auto [shortest, longest] = std::ranges::minmax_element(
        used, {}, [](const string* read) { return read->size(); });
    const bool within = (*shortest)->size() <= backbone.size()
                        && backbone.size() <= (*longest)->size();
    optional<string> first = vote(used, backbone, params, within);
    if (!first) {
        return std::nullopt;
    }
    if (within
        && (*first == backbone
            || (keep_hp && keep_lengths(*first) == backbone))) {
        return backbone;
    }

    string current = backbone;
    bool seeded = false;
    if (params.seed_from_reads) {
        // Start from the medoid read where the backbone is further from the compared reads
        // than it is.
        vector<const string*> compared;
        for (size_t index : nearest_median_length(used, params.max_medoid)) {
            compared.push_back(used[index]);
        }
        const optional<Medoid> medoid = medoid_of(compared, true);
        if (!medoid) {
            return std::nullopt;
        }
        int64_t backbone_distance = 0;
        for (size_t k = 0; k < compared.size(); ++k) {
            if (k == medoid->index) {
                continue;
            }
            const optional<int64_t> distance = edit_distance(backbone, *compared[k]);
            if (!distance) {
                return std::nullopt;
            }
            backbone_distance += *distance;
        }
        if (backbone_distance > medoid->distance) {
            current = *compared[medoid->index];
            seeded = true;
        }
    }

    // The first round from the backbone is done, unless the rounds start from a read.
    size_t round = 0;
    if (!seeded) {
        round = *first == backbone ? params.max_rounds : 1;
        current = std::move(*first);
    }
    for (; round < params.max_rounds; ++round) {
        optional<string> next = vote(used, current, params);
        if (!next) {
            return std::nullopt;
        }
        if (*next == current) {
            break;
        }
        current = std::move(*next);
    }
    if (keep_hp) {
        return keep_lengths(current);
    }
    return current;
}

}
