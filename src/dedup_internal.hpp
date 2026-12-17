#ifndef VG_DEDUP_INTERNAL_HPP_INCLUDED
#define VG_DEDUP_INTERNAL_HPP_INCLUDED

/**
 * \file dedup_internal.hpp
 *
 * Internal tools for content-aware node chopping (see dedup.hpp).
 */

#include "dedup.hpp"

#include <cstddef>
#include <cstdint>
#include <string_view>
#include <vector>

namespace vg {

//------------------------------------------------------------------------------

/// A k-mer with a locally minimal hash. A candidate position for chopping.
struct KmerAnchor {
    /// Starting offset of the k-mer in the sequence.
    size_t offset;
    /// The k-mer encoded using 2 bits/base, with the last base in the low bits.
    std::uint64_t kmer;
};

/**
 * Returns the k-mers of the sequence whose hash is strictly smaller than the
 * hash of every other k-mer starting at most `radius` bases away, in sequence
 * order. Hashing is case insensitive and only considers the bases
 * A, C, G and T.
 *
 * Similar to finding forward strand minimizers with window length
 * `2 * radius + 1`.
 *
 * @pre `kmer_length` is between 1 and 32.
 */
std::vector<KmerAnchor> find_anchors(std::string_view sequence, size_t kmer_length, size_t radius);

//------------------------------------------------------------------------------

/**
 * Returns the fingerprint of the sequence.
 *
 * The fingerprint of a sequence `s` of length `n` is the polynomial
 * `s[0] * B^(n-1) + ... + s[n-1]` modulo the prime `2^61 - 1`, for a fixed
 * base `B`. Two different sequences of length at most `n` have the same
 * fingerprint with probability at most `n / 2^61`.
 */
std::uint64_t sequence_fingerprint(std::string_view sequence);

//------------------------------------------------------------------------------

/// A set of candidate positions for chopping. The set consists of candidates
/// returned by `find_anchors()`, with filler positions every `max_node_length`
/// bases if the gap would be longer than that.
///
/// The set also computes the fingerprint of each segment, which equals
/// `sequence_fingerprint()` of its sequence. A segment is a substring between
/// two candidates at most the maximum segment length apart.
class CutCandidateSet {
public:
    /// Finds the candidate positions in the sequence.
    CutCandidateSet(std::string_view sequence, const ContentChopParameters& parameters);

    /// Returns the candidate positions, including sentinels at the start and
    /// end of the sequence.
    const std::vector<size_t>& offsets() const { return this->cut_offsets; }

    /// Return the maximum length of a segment.
    size_t max_segment_length() const { return this->max_length; }

    /// Returns the fingerprint of the segment between candidates `from` and
    /// `to`, given as indexes into `offsets()`.
    ///
    /// @pre `from < to`, and the candidates are at most the maximum segment
    /// length apart.
    std::uint64_t segment_fingerprint(size_t from, size_t to) const;

    /// Calls `visit(from, to)` for each segment, where `from < to`
    /// are indexes into `offsets()` at most `max_segment_length()` apart.
    template<typename Visitor>
    void for_each_segment(const Visitor& visit) const {
        for (size_t from = 0; from < this->cut_offsets.size(); from++) {
            for (size_t to = from + 1;
                 to < this->cut_offsets.size() && this->cut_offsets[to] - this->cut_offsets[from] <= this->max_length;
                 to++) {
                visit(from, to);
            }
        }
    }

private:
    std::vector<size_t> cut_offsets;
    size_t max_length;

    /// The fingerprint of the prefix of the sequence that ends at each
    /// candidate.
    std::vector<std::uint64_t> prefix_fingerprints;
    /// `B^i` modulo the prime of the fingerprint, for each `i` up to the
    /// maximum segment length.
    std::vector<std::uint64_t> base_powers;
};

//------------------------------------------------------------------------------

/// A map from the fingerprints of the segments that occur at least twice to
/// their occurrence counts.
///
/// Most segments occur once, and the table leaves them out to save memory.
class SegmentCountTable {
public:
    /// Builds the table from lists of fingerprints in any order, using OpenMP
    /// threads. Each list is sorted by a single thread.
    explicit SegmentCountTable(std::vector<std::vector<std::uint64_t>> fingerprints);

    /// Returns the number of occurrences of the segment with this fingerprint,
    /// if it occurs at least twice, or 0 otherwise.
    size_t count(std::uint64_t fingerprint) const;

    /// Returns the number of fingerprints that occur at least twice.
    size_t size() const { return this->entries.size(); }

    /// A fingerprint and its number of occurrences.
    struct Entry {
        std::uint64_t fingerprint;
        size_t count;
    };

private:
    /// One entry for each fingerprint that occurs at least twice, in sorted
    /// order.
    std::vector<Entry> entries;
};

/**
 * Selects chopping positions from `candidates`, in sorted order. Returned
 * offsets do not include the sentinels at the start and end of the sequence.
 *
 * The cost of a segment is `piece_weight + length / occurrences`, where a
 * segment without a count in `counts` occurs once. Since the number of
 * occurrences is based on fingerprints, rare collisions may lead to
 * suboptimal choices.
 *
 * NOTE: Dynamic programming prioritizes the leftmost minimum-cost chopping.
 * In particular, if we have a long node with unique sequence, the first piece
 * may be below max length, while subsequent pieces are max length. Chopping
 * with vg mod --chop does the opposite.
 */
std::vector<size_t> choose_cuts(
    const CutCandidateSet& candidates,
    const SegmentCountTable& counts,
    double piece_weight
);

//------------------------------------------------------------------------------

}

#endif
