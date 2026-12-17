#include "dedup_internal.hpp"

#include <handlegraph/algorithms/chop.hpp>

#include <algorithm>
#include <cmath>
#include <deque>
#include <functional>
#include <limits>
#include <numeric>
#include <optional>
#include <queue>
#include <stdexcept>
#include <unordered_map>

#include <omp.h>

namespace vg {

using handlegraph::handle_t;
using handlegraph::HandleGraph;
using handlegraph::nid_t;

//------------------------------------------------------------------------------

void ContentChopParameters::validate() const {
    if (max_node_length == 0) {
        throw std::invalid_argument("ContentChopParameters: maximum node length must be positive");
    }
    if (!std::isfinite(piece_weight) || piece_weight < 0.0) {
        throw std::invalid_argument("ContentChopParameters: piece weight must be finite and non-negative");
    }
    if (kmer_length == 0 || kmer_length > 32) {
        throw std::invalid_argument("ContentChopParameters: k-mer length must be between 1 and 32");
    }
}

//------------------------------------------------------------------------------

namespace {

std::uint64_t base_code(char c) {
    switch (c) {
    case 'A': case 'a': return 0;
    case 'C': case 'c': return 1;
    case 'G': case 'g': return 2;
    case 'T': case 't': return 3;
    default: return 4;
    }
}

// MurmurHash3 finalizer is a bijection, so distinct k-mers have distinct hashes.
std::uint64_t kmer_hash(std::uint64_t kmer) {
    kmer ^= kmer >> 33;
    kmer *= 0xFF51AFD7ED558CCDULL;
    kmer ^= kmer >> 33;
    kmer *= 0xC4CEB9FE1A85EC53ULL;
    kmer ^= kmer >> 33;
    return kmer;
}

/// Returns true if the node ID is a 32-bit unsigned integer.
bool is_32bit_id(nid_t id) {
    return id >= 0 && id <= static_cast<nid_t>(std::numeric_limits<std::uint32_t>::max());
}

/// Returns true if the value fits in a 32-bit unsigned integer.
bool is_32bit_length(size_t length) {
    return length <= std::numeric_limits<std::uint32_t>::max();
}

/// Frees the memory used by a container.
template<typename Container>
void release(Container& container) {
    Container().swap(container);
}

}

std::vector<KmerAnchor> find_anchors(std::string_view sequence, size_t kmer_length, size_t radius) {
    // Find the anchors in one pass over the k-mers, with memory proportional to
    // the radius. A k-mer is an anchor if no other k-mer within the radius has
    // a smaller or equal hash. We compare each k-mer with the k-mers on its
    // left when we reach it, and with those on its right as we reach them.
    struct HashedKmer {
        size_t offset;
        std::uint64_t kmer;
        std::uint64_t hash;
    };
    std::vector<KmerAnchor> anchors;

    // The k-mers before the current one, within the radius, whose hash is at
    // most that of every later k-mer seen so far. Their hashes increase from
    // front to back.
    std::deque<HashedKmer> left;

    // A k-mer whose hash is smaller than that of every k-mer within the radius
    // on its left. It is an anchor if no k-mer within the radius on its right
    // has a smaller or equal hash. One candidate at a time is enough. Of two
    // candidates within the radius of each other, the later one has the
    // smaller hash and rules out the earlier one.
    std::optional<HashedKmer> candidate;

    const std::uint64_t mask = (kmer_length >= 32 ? ~std::uint64_t(0) : (std::uint64_t(1) << (2 * kmer_length)) - 1);
    std::uint64_t packed = 0;
    size_t bases_in_a_row = 0;
    for (size_t i = 0; i < sequence.size(); i++) {
        std::uint64_t code = base_code(sequence[i]);
        if (code > 3) {
            bases_in_a_row = 0;
            continue;
        }
        packed = ((packed << 2) | code) & mask;
        bases_in_a_row++;
        if (bases_in_a_row < kmer_length) {
            continue;
        }
        HashedKmer current { i + 1 - kmer_length, packed, kmer_hash(packed) };

        // The current k-mer is beyond the radius of the candidate, so nothing
        // ruled the candidate out.
        if (candidate && current.offset - candidate->offset > radius) {
            anchors.push_back({ candidate->offset, candidate->kmer });
            candidate.reset();
        }
        // The current k-mer rules out the candidate.
        if (candidate && current.hash <= candidate->hash) {
            candidate.reset();
        }

        // Remove the k-mers with a larger hash than the current one, and those
        // beyond the radius. If none remain, the hash of the current k-mer is
        // smaller than that of every k-mer within the radius on its left.
        while (!left.empty() && left.back().hash > current.hash) {
            left.pop_back();
        }
        while (!left.empty() && current.offset - left.front().offset > radius) {
            left.pop_front();
        }
        if (left.empty()) {
            candidate = current;
        }
        left.push_back(current);
    }
    if (candidate) {
        anchors.push_back({ candidate->offset, candidate->kmer });
    }

    return anchors;
}

//------------------------------------------------------------------------------

namespace {

/// The prime modulus of the fingerprints, 2^61 - 1.
constexpr std::uint64_t FINGERPRINT_PRIME = (std::uint64_t(1) << 61) - 1;

/// The base of the fingerprint polynomial.
constexpr std::uint64_t FINGERPRINT_BASE = 0x0123456789ABCDEFULL;

/// Return `x` modulo the prime, for `x < 2^64`. Since `2^61` is 1 modulo the prime, the bits
/// above the lowest 61 can be added to them.
std::uint64_t reduce_fingerprint(std::uint64_t x) {
    x = (x & FINGERPRINT_PRIME) + (x >> 61);
    return (x >= FINGERPRINT_PRIME ? x - FINGERPRINT_PRIME : x);
}

/// Return `a * b` modulo the prime, for `a` and `b` less than the prime.
std::uint64_t multiply_fingerprints(std::uint64_t a, std::uint64_t b) {
    __uint128_t product = static_cast<__uint128_t>(a) * b;
    std::uint64_t low = static_cast<std::uint64_t>(product) & FINGERPRINT_PRIME;
    std::uint64_t high = static_cast<std::uint64_t>(product >> 61);
    return reduce_fingerprint(low + high);
}

/// Return the fingerprint of the string `s + c`, given the fingerprint of `s`.
std::uint64_t extend_fingerprint(std::uint64_t fingerprint, char c) {
    return reduce_fingerprint(multiply_fingerprints(fingerprint, FINGERPRINT_BASE) + static_cast<unsigned char>(c));
}

}

std::uint64_t sequence_fingerprint(std::string_view sequence) {
    std::uint64_t result = 0;
    for (char c : sequence) {
        result = extend_fingerprint(result, c);
    }
    return result;
}

//------------------------------------------------------------------------------

CutCandidateSet::CutCandidateSet(std::string_view sequence, const ContentChopParameters& parameters) :
    max_length(parameters.max_node_length) {
    // Add the candidate and any necessary filler positions.
    auto add_candidate = [&](size_t offset) {
        if (offset == this->cut_offsets.back()) {
            return;
        }
        while (offset - this->cut_offsets.back() > this->max_length) {
            this->cut_offsets.push_back(this->cut_offsets.back() + this->max_length);
        }
        this->cut_offsets.push_back(offset);
    };

    this->cut_offsets.push_back(0);
    for (const KmerAnchor& anchor : find_anchors(sequence, parameters.kmer_length, parameters.anchor_radius)) {
        add_candidate(anchor.offset);
    }
    add_candidate(sequence.size());

    // Fingerprint the prefixes ending at the candidates in one pass. The
    // candidates are distinct and in increasing order.
    this->prefix_fingerprints.reserve(this->cut_offsets.size());
    std::uint64_t fingerprint = 0;
    size_t offset = 0;
    for (size_t cut_offset : this->cut_offsets) {
        for (; offset < cut_offset; offset++) {
            fingerprint = extend_fingerprint(fingerprint, sequence[offset]);
        }
        this->prefix_fingerprints.push_back(fingerprint);
    }

    this->base_powers.resize(std::min(this->max_length, sequence.size()) + 1, 1);
    for (size_t i = 1; i < this->base_powers.size(); i++) {
        this->base_powers[i] = multiply_fingerprints(this->base_powers[i - 1], FINGERPRINT_BASE);
    }
}

std::uint64_t CutCandidateSet::segment_fingerprint(size_t from, size_t to) const {
    // The prefix ending at `to` is the prefix ending at `from` times `B^length`,
    // plus the segment.
    size_t length = this->cut_offsets[to] - this->cut_offsets[from];
    std::uint64_t shifted = multiply_fingerprints(this->prefix_fingerprints[from], this->base_powers[length]);
    return reduce_fingerprint(this->prefix_fingerprints[to] + FINGERPRINT_PRIME - shifted);
}

//------------------------------------------------------------------------------

namespace {

/// Merges the fingerprints with values in [low, high) from sorted lists. An
/// empty `high` means no upper bound. Appends each fingerprint that occurs at
/// least twice to `repeated`, with its count.
void merge_repeated(
    const std::vector<std::vector<std::uint64_t>>& lists, std::uint64_t low, std::optional<std::uint64_t> high,
    std::vector<SegmentCountTable::Entry>& repeated
) {
    // For each list, the positions of its next fingerprint and of the end of the range.
    std::vector<std::pair<size_t, size_t>> spans(lists.size());
    // Each heap entry is the next fingerprint of a list and the index of the list.
    using Head = std::pair<std::uint64_t, size_t>;
    std::priority_queue<Head, std::vector<Head>, std::greater<Head>> heads;
    for (size_t i = 0; i < lists.size(); i++) {
        const std::vector<std::uint64_t>& list = lists[i];
        size_t begin = std::lower_bound(list.begin(), list.end(), low) - list.begin();
        size_t end = (high ? std::lower_bound(list.begin(), list.end(), *high) - list.begin() : list.size());
        if (begin < end) {
            heads.push({ list[begin], i });
            spans[i] = { begin + 1, end };
        }
    }

    std::uint64_t run_fingerprint = 0;
    size_t run_length = 0;
    auto end_run = [&]() {
        if (run_length >= 2) {
            repeated.push_back({ run_fingerprint, run_length });
        }
    };
    while (!heads.empty()) {
        auto [fingerprint, list] = heads.top();
        heads.pop();
        auto& [next, end] = spans[list];
        if (next < end) {
            heads.push({ lists[list][next], list });
            next++;
        }
        if (run_length > 0 && fingerprint == run_fingerprint) {
            run_length++;
        } else {
            end_run();
            run_fingerprint = fingerprint;
            run_length = 1;
        }
    }
    end_run();
}

}

SegmentCountTable::SegmentCountTable(std::vector<std::vector<std::uint64_t>> fingerprints) {
    std::uint64_t max_fingerprint = 0;
    #pragma omp parallel for schedule(dynamic, 1) reduction(max:max_fingerprint)
    for (size_t i = 0; i < fingerprints.size(); i++) {
        std::sort(fingerprints[i].begin(), fingerprints[i].end());
        if (!fingerprints[i].empty()) {
            max_fingerprint = std::max(max_fingerprint, fingerprints[i].back());
        }
    }

    // Merge the lists over ranges of fingerprints of equal width in parallel.
    // Fingerprints are close to uniform, so the ranges hold similar numbers of
    // them.
    size_t range_count = 4 * static_cast<size_t>(omp_get_max_threads());
    std::uint64_t range_width = max_fingerprint / range_count + 1;
    std::vector<std::vector<Entry>> range_entries(range_count);
    #pragma omp parallel for schedule(dynamic, 1)
    for (size_t range = 0; range < range_count; range++) {
        std::optional<std::uint64_t> high;
        if (range + 1 < range_count) {
            high = (range + 1) * range_width;
        }
        merge_repeated(fingerprints, range * range_width, high, range_entries[range]);
    }
    release(fingerprints);

    // The ranges are in increasing order, so the concatenated entries are sorted.
    size_t total = 0;
    for (const std::vector<Entry>& range : range_entries) {
        total += range.size();
    }
    this->entries.reserve(total);
    for (std::vector<Entry>& range : range_entries) {
        this->entries.insert(this->entries.end(), range.begin(), range.end());
        release(range);
    }
}

size_t SegmentCountTable::count(std::uint64_t fingerprint) const {
    auto iter = std::lower_bound(this->entries.begin(), this->entries.end(), fingerprint, [](const Entry& entry, std::uint64_t value) {
        return entry.fingerprint < value;
    });
    return (iter != this->entries.end() && iter->fingerprint == fingerprint ? iter->count : 0);
}

//------------------------------------------------------------------------------

std::vector<size_t> choose_cuts(
    const CutCandidateSet& candidates,
    const SegmentCountTable& counts,
    double piece_weight
) {
    const std::vector<size_t>& offsets = candidates.offsets();
    size_t max_length = candidates.max_segment_length();

    // Dynamic programming over the offsets to find the least-cost chopping of the sequence.
    std::vector<double> best_cost(offsets.size(), std::numeric_limits<double>::infinity());
    std::vector<size_t> piece_start(offsets.size(), 0); // Previous offset in the best path to this offset.
    best_cost[0] = 0.0;
    size_t first_in_reach = 0;
    for (size_t to = 1; to < offsets.size(); to++) {
        while (offsets[to] - offsets[first_in_reach] > max_length) {
            // We are guaranteed to have a candidate within max_length.
            first_in_reach++;
        }
        for (size_t from = first_in_reach; from < to; from++) {
            size_t occurrences = std::max<size_t>(counts.count(candidates.segment_fingerprint(from, to)), 1);
            double length = static_cast<double>(offsets[to] - offsets[from]);
            double cost = best_cost[from] + piece_weight + length / static_cast<double>(occurrences);
            if (cost < best_cost[to]) {
                best_cost[to] = cost;
                piece_start[to] = from;
            }
        }
    }

    std::vector<size_t> cuts;
    for (size_t at = offsets.size() - 1; at > 0 && piece_start[at] > 0; at = piece_start[at]) {
        cuts.push_back(offsets[piece_start[at]]);
    }
    std::reverse(cuts.begin(), cuts.end());
    return cuts;
}

//------------------------------------------------------------------------------

const PieceLocation* ChoppingPlan::find_piece(nid_t node, size_t node_offset) const {
    auto iter = std::lower_bound(
        this->pieces.begin(), this->pieces.end(), std::make_pair(node, node_offset),
        [](const PieceLocation& piece, const std::pair<nid_t, size_t>& key
    ) {
        return std::make_pair(static_cast<nid_t>(piece.node), static_cast<size_t>(piece.node_offset)) < key;
    });
    if (iter == this->pieces.end() || iter->node != node || iter->node_offset != node_offset) {
        return nullptr;
    }
    return &*iter;
}

std::string_view ChoppingPlan::piece_sequence(const PieceLocation& piece) const {
    return std::string_view(this->strings[piece.string_id]).substr(piece.string_offset, piece.length);
}

size_t ChoppingPlan::stored_length() const {
    size_t total = 0;
    for (const std::string& s : this->strings) {
        total += s.size();
    }
    return total;
}

//------------------------------------------------------------------------------

namespace {

/// A place in the forward sequence of a node.
struct ForwardPosition {
    std::uint32_t node;
    std::uint32_t offset;
};

/// A structure for finding common superstrings of the sequences corresponding
/// to chopped pieces.
///
/// The packer stores node IDs, offsets, lengths and piece IDs as 32-bit
/// integers to save memory.
class PiecePacker {
public:
    /// Create a packer that reads node sequences from the graph.
    PiecePacker(const HandleGraph& graph, const ContentChopParameters& parameters);

    /// Packs the sequences for the pieces corresponding to the chop points in
    /// the plan. Stores the strings and the piece locations in the plan.
    ///
    /// @pre Chop points are sorted by node ID and offset in strictly
    /// increasing order. All chop points are strictly inside their nodes.
    /// Node IDs and lengths are 32-bit unsigned integers.
    ///
    /// @throws `std::runtime_error` if there are 2^32 or more pieces.
    void pack(ChoppingPlan& plan);

private:
    /// A piece with information on how the sequence is stored.
    struct PackedPiece {
        std::uint32_t node;
        std::uint32_t offset;
        std::uint32_t length;
        /// True if we have placed the piece.
        bool placed = false;
        /// True if we have chosen to store this piece directly.
        bool stored = false;
        /// Fingerprint of the sequence of the piece.
        std::uint64_t fingerprint = 0;
        /// Start position of a stored piece with matching sequence.
        ForwardPosition source = { 0, 0 };
    };

    /// Collects the pieces that the chop points in the plan cut the nodes into.
    /// Drops the results of any earlier packing.
    void collect_pieces(const ChoppingPlan& plan);

    /// Computes the fingerprint of each piece and sorts the piece IDs by them.
    void index_fingerprints();

    /// Places a piece by:
    /// 1. Finding an already placed piece with identical sequence.
    /// 2. Finding the sequence as a substring of a run of stored pieces.
    /// 3. Storing the piece explicitly.
    void place(std::uint32_t piece_id);

    /// Returns true and sets the source of the piece if we have already placed
    /// a piece with identical sequence.
    bool find_equal_piece(PackedPiece& piece, const std::string& sequence);

    // TODO: We currently cannot find occurrences in a run of stored pieces.
    /// Returns true and sets the source of the piece if we can find a run of
    /// stored pieces with this piece as a substring.
    bool find_in_stored_pieces(PackedPiece& piece, const std::string& sequence) const;

    /// Returns true if stored pieces cover interval [begin, end) of the node.
    bool is_stored(std::uint32_t node, size_t begin, size_t end) const;

    /// Stores the piece explicitly.
    void store(PackedPiece& piece);

    /// Returns the index of the piece of the node that contains the offset,
    /// or the number of pieces if there is none.
    size_t piece_containing(std::uint32_t node, size_t offset) const;

    /// Returns the sequence of an interval of a node.
    std::string node_sequence(std::uint32_t node, size_t offset, size_t length) const;

    /// Maximum number of seed occurrences to extend.
    static constexpr size_t MAX_TRIED_PLACES = 32;

    const HandleGraph& graph;
    size_t kmer_length;
    size_t anchor_radius;

    /// The pieces, ordered by node and offset. The ID of a piece is its index.
    std::vector<PackedPiece> pieces;

    /// Piece IDs ordered by fingerprint and then by ID, for finding the pieces
    /// with a given fingerprint.
    std::vector<std::uint32_t> by_fingerprint;

    /// Stored pieces indexed by anchors in them.
    std::unordered_map<std::uint64_t, std::vector<ForwardPosition>> stored_anchors;
};

PiecePacker::PiecePacker(const HandleGraph& graph, const ContentChopParameters& parameters) :
    graph(graph), kmer_length(parameters.kmer_length), anchor_radius(parameters.anchor_radius) {
}

void PiecePacker::pack(ChoppingPlan& plan) {
    this->collect_pieces(plan);
    this->index_fingerprints();

    // Place long pieces first and hope that we can find short pieces as their substrings.
    // Pieces of the same length are placed in the order of their IDs, which is the
    // order of node and offset.
    std::vector<std::uint32_t> order(this->pieces.size());
    std::iota(order.begin(), order.end(), 0);
    std::sort(order.begin(), order.end(), [&](std::uint32_t a, std::uint32_t b) {
        return std::make_pair(this->pieces[b].length, a) < std::make_pair(this->pieces[a].length, b);
    });
    for (std::uint32_t piece_id : order) {
        this->place(piece_id);
    }

    // Free the indexes before building the strings, which may be long. Only
    // the pieces are needed from now on.
    release(order);
    release(this->by_fingerprint);
    release(this->stored_anchors);

    // Create a string for each run of consecutive pieces that we have chosen to store.
    // We process the pieces in sorted order by node and offset.
    struct StoredRun {
        std::uint32_t node;
        std::uint32_t start_offset;
        std::uint32_t end_offset;
    };
    std::vector<StoredRun> runs;
    for (const PackedPiece& piece : this->pieces) {
        if (!piece.stored) {
            continue;
        }
        if (!runs.empty() && runs.back().node == piece.node && runs.back().end_offset == piece.offset) {
            runs.back().end_offset += piece.length;
        } else {
            runs.push_back({ piece.node, piece.offset, piece.offset + piece.length });
        }
    }
    plan.strings.clear();
    plan.strings.reserve(runs.size());
    for (const StoredRun& run : runs) {
        plan.strings.push_back(this->node_sequence(run.node, run.start_offset, run.end_offset - run.start_offset));
    }

    plan.pieces.clear();
    plan.pieces.reserve(this->pieces.size());
    for (const PackedPiece& piece : this->pieces) {
        // The run that contains the source is the last one starting at or before it.
        auto iter = std::upper_bound(runs.begin(), runs.end(), piece.source, [](const ForwardPosition& pos, const StoredRun& run) {
            return std::make_pair(pos.node, pos.offset) < std::make_pair(run.node, run.start_offset);
        });
        --iter;
        // There are at most as many runs as pieces.
        std::uint32_t string_id = static_cast<std::uint32_t>(iter - runs.begin());
        plan.pieces.push_back({ piece.node, piece.offset, string_id, piece.source.offset - iter->start_offset, piece.length });
    }
    release(this->pieces);
}

void PiecePacker::collect_pieces(const ChoppingPlan& plan) {
    release(this->pieces);
    release(this->by_fingerprint);
    release(this->stored_anchors);

    // Each node is cut into one more piece than it has cuts.
    size_t piece_count = 0;
    for (const auto& node_cuts : plan.chop_points) {
        piece_count += node_cuts.second.size() + 1;
    }
    if (!is_32bit_length(piece_count)) {
        throw std::runtime_error("PiecePacker: " + std::to_string(piece_count) + " pieces do not have 32-bit IDs");
    }

    this->pieces.reserve(piece_count);
    for (const auto& [node, node_cuts] : plan.chop_points) {
        std::uint32_t id = static_cast<std::uint32_t>(node);
        std::uint32_t length = static_cast<std::uint32_t>(this->graph.get_length(this->graph.get_handle(node)));
        std::uint32_t start = 0;
        for (size_t cut : node_cuts) {
            std::uint32_t end = static_cast<std::uint32_t>(cut);
            this->pieces.push_back({ id, start, end - start });
            start = end;
        }
        this->pieces.push_back({ id, start, length - start });
    }
}

void PiecePacker::index_fingerprints() {
    #pragma omp parallel for schedule(dynamic, 1024)
    for (size_t i = 0; i < this->pieces.size(); i++) {
        PackedPiece& piece = this->pieces[i];
        piece.fingerprint = sequence_fingerprint(this->node_sequence(piece.node, piece.offset, piece.length));
    }

    this->by_fingerprint.resize(this->pieces.size());
    std::iota(this->by_fingerprint.begin(), this->by_fingerprint.end(), 0);
    std::sort(this->by_fingerprint.begin(), this->by_fingerprint.end(), [&](std::uint32_t a, std::uint32_t b) {
        return std::make_pair(this->pieces[a].fingerprint, a) < std::make_pair(this->pieces[b].fingerprint, b);
    });
}

void PiecePacker::place(std::uint32_t piece_id) {
    PackedPiece& piece = this->pieces[piece_id];
    std::string sequence = this->node_sequence(piece.node, piece.offset, piece.length);
    if (!this->find_equal_piece(piece, sequence) && !this->find_in_stored_pieces(piece, sequence)) {
        this->store(piece);
    }
    piece.placed = true;
}

bool PiecePacker::find_equal_piece(PackedPiece& piece, const std::string& sequence) {
    auto iter = std::lower_bound(
        this->by_fingerprint.begin(), this->by_fingerprint.end(), piece.fingerprint,
        [&](std::uint32_t id, std::uint64_t value) {
            return this->pieces[id].fingerprint < value;
        }
    );
    // All placed pieces with this sequence have the same source. The first of
    // them to be placed chose it, and the others copied it. So the first match
    // will do.
    for (; iter != this->by_fingerprint.end() && this->pieces[*iter].fingerprint == piece.fingerprint; ++iter) {
        const PackedPiece& other = this->pieces[*iter];
        // Equal fingerprints almost always mean equal sequences, but we make sure.
        if (other.placed && other.length == piece.length
            && this->node_sequence(other.node, other.offset, other.length) == sequence) {
            piece.source = other.source;
            return true;
        }
    }
    return false;
}

bool PiecePacker::find_in_stored_pieces(PackedPiece& piece, const std::string& sequence) const {
    // Find stored pieces by anchors in this piece and select the rarest anchor as a seed.
    const std::vector<ForwardPosition>* rarest_places = nullptr;
    size_t rarest_offset = 0;
    for (const KmerAnchor& anchor : find_anchors(sequence, kmer_length, anchor_radius)) {
        if (anchor.offset < anchor_radius || anchor.offset + anchor_radius + kmer_length > sequence.size()) {
            // If the entire window is not in the sequence, we could end up with a
            // different anchor in a full window.
            continue;
        }
        auto iter = this->stored_anchors.find(anchor.kmer);
        if (iter == this->stored_anchors.end()) {
            // All anchors must be present if this is a substring of a stored piece.
            return false;
        }
        if (rarest_places == nullptr || iter->second.size() < rarest_places->size()) {
            rarest_places = &iter->second;
            rarest_offset = anchor.offset;
        }
    }
    if (rarest_places == nullptr) {
        // The piece is too short or too repetitive to have anchors far enough from its ends.
        return false;
    }

    // Try to extend the seed to a full match.
    size_t places_to_try = std::min(rarest_places->size(), MAX_TRIED_PLACES);
    for (size_t i = 0; i < places_to_try; i++) {
        const ForwardPosition& place = (*rarest_places)[i];
        if (place.offset < rarest_offset) {
            // The seed is too close to the start of other node.
            continue;
        }
        size_t begin = place.offset - rarest_offset;
        if (!is_stored(place.node, begin, begin + sequence.size())) {
            // Stored pieces do not cover the entire interval.
            continue;
        }
        if (this->node_sequence(place.node, begin, sequence.size()) == sequence) {
            piece.source = { place.node, static_cast<std::uint32_t>(begin) };
            return true;
        }
    }
    return false;
}

bool PiecePacker::is_stored(std::uint32_t node, size_t begin, size_t end) const {
    size_t i = this->piece_containing(node, begin);
    while (begin < end) {
        if (i >= this->pieces.size() || this->pieces[i].node != node || !this->pieces[i].stored) {
            return false;
        }
        begin = static_cast<size_t>(this->pieces[i].offset) + this->pieces[i].length;
        i++;
    }
    return true;
}

void PiecePacker::store(PackedPiece& piece) {
    piece.stored = true;
    piece.source = { piece.node, piece.offset };

    // Index the piece by anchors of the underlying node such that the anchor starts
    // within the piece.
    size_t node_length = this->graph.get_length(this->graph.get_handle(piece.node));
    size_t piece_begin = piece.offset;
    size_t piece_end = piece_begin + piece.length;
    size_t window_begin = (piece_begin > anchor_radius ? piece_begin - anchor_radius : 0);
    size_t window_end = std::min(piece_end + anchor_radius + kmer_length - 1, node_length);
    std::string window = this->node_sequence(piece.node, window_begin, window_end - window_begin);
    for (const KmerAnchor& anchor : find_anchors(window, kmer_length, anchor_radius)) {
        size_t offset = window_begin + anchor.offset;
        if (offset >= piece_begin && offset < piece_end) {
            stored_anchors[anchor.kmer].push_back({ piece.node, static_cast<std::uint32_t>(offset) });
        }
    }
}

size_t PiecePacker::piece_containing(std::uint32_t node, size_t offset) const {
    // The piece containing the offset is the last one starting at or before it.
    auto iter = std::upper_bound(
        this->pieces.begin(), this->pieces.end(), std::make_pair(node, offset),
        [](const std::pair<std::uint32_t, size_t>& key, const PackedPiece& piece) {
            return key < std::make_pair(piece.node, static_cast<size_t>(piece.offset));
        }
    );
    if (iter == this->pieces.begin()) {
        return this->pieces.size();
    }
    --iter;
    if (iter->node != node || offset >= static_cast<size_t>(iter->offset) + iter->length) {
        return this->pieces.size();
    }
    return iter - this->pieces.begin();
}

std::string PiecePacker::node_sequence(std::uint32_t node, size_t offset, size_t length) const {
    return this->graph.get_subsequence(this->graph.get_handle(node), offset, length);
}

//------------------------------------------------------------------------------

/// Returns the IDs of the nodes longer than the maximum node length, in
/// sorted order.
///
/// @throws `std::runtime_error` if the ID or the length of such a node is not
/// a 32-bit unsigned integer.
std::vector<nid_t> find_long_nodes(const HandleGraph& graph, const ContentChopParameters& parameters) {
    std::vector<nid_t> long_nodes;
    graph.for_each_handle([&](const handle_t& handle) {
        size_t length = graph.get_length(handle);
        if (length <= parameters.max_node_length) {
            return;
        }
        nid_t id = graph.get_id(handle);
        if (!is_32bit_id(id) || !is_32bit_length(length)) {
            throw std::runtime_error(
                "plan_content_chopping(): node " + std::to_string(id) + " of length " + std::to_string(length)
                + " does not have a 32-bit ID and length"
            );
        }
        long_nodes.push_back(id);
    });
    std::sort(long_nodes.begin(), long_nodes.end());
    return long_nodes;
}

/// Counts the segments of the long nodes.
SegmentCountTable count_segments(
    const HandleGraph& graph, const std::vector<nid_t>& long_nodes, const ContentChopParameters& parameters
) {
    // Collect the fingerprints in blocks reserved to `BLOCK_SIZE`, so a block
    // never reallocates as it grows. The fingerprints take most of the memory
    // used for planning.
    constexpr size_t BLOCK_SIZE = size_t(1) << 20;
    std::vector<std::vector<std::uint64_t>> blocks;
    #pragma omp parallel
    {
        std::vector<std::uint64_t> block;
        block.reserve(BLOCK_SIZE);
        auto finish_block = [&]() {
            #pragma omp critical
            {
                blocks.push_back(std::move(block));
            }
            block = std::vector<std::uint64_t>();
            block.reserve(BLOCK_SIZE);
        };
        #pragma omp for schedule(dynamic, 1)
        for (size_t i = 0; i < long_nodes.size(); i++) {
            std::string sequence = graph.get_sequence(graph.get_handle(long_nodes[i]));
            CutCandidateSet candidates(sequence, parameters);
            candidates.for_each_segment([&](size_t from, size_t to) {
                if (block.size() == BLOCK_SIZE) {
                    finish_block();
                }
                block.push_back(candidates.segment_fingerprint(from, to));
            });
        }
        if (!block.empty()) {
            finish_block();
        }
    }
    return SegmentCountTable(std::move(blocks));
}

/// Chooses the chop points of the long nodes. Leaves out the nodes that need
/// no cuts.
std::vector<std::pair<nid_t, std::vector<size_t>>> choose_chop_points(
    const HandleGraph& graph, const std::vector<nid_t>& long_nodes,
    const SegmentCountTable& counts, const ContentChopParameters& parameters
) {
    std::vector<std::vector<size_t>> cuts(long_nodes.size());
    #pragma omp parallel for schedule(dynamic, 1)
    for (size_t i = 0; i < long_nodes.size(); i++) {
        std::string sequence = graph.get_sequence(graph.get_handle(long_nodes[i]));
        // We could in principle reuse the candidate sets from the counting step,
        // but recomputing them is cheap enough.
        CutCandidateSet candidates(sequence, parameters);
        cuts[i] = choose_cuts(candidates, counts, parameters.piece_weight);
    }

    std::vector<std::pair<nid_t, std::vector<size_t>>> chop_points;
    for (size_t i = 0; i < long_nodes.size(); i++) {
        if (!cuts[i].empty()) {
            chop_points.emplace_back(long_nodes[i], std::move(cuts[i]));
        }
    }
    return chop_points;
}

}

//------------------------------------------------------------------------------

ChoppingPlan plan_content_chopping(const HandleGraph& graph, const ContentChopParameters& parameters) {
    parameters.validate();

    // Ignore nodes that are already short enough.
    std::vector<nid_t> long_nodes = find_long_nodes(graph, parameters);

    // The segment counts are freed at the end of the statement, before packing.
    ChoppingPlan plan;
    plan.chop_points = choose_chop_points(graph, long_nodes, count_segments(graph, long_nodes, parameters), parameters);

    // Build the stored strings and the piece locations.
    PiecePacker packer(graph, parameters);
    packer.pack(plan);

    return plan;
}

//------------------------------------------------------------------------------

PieceDirectory::PieceDirectory(std::vector<Entry> entries) : entries(std::move(entries)) {
    std::sort(this->entries.begin(), this->entries.end(), [](const Entry& a, const Entry& b) {
        return a.node < b.node;
    });
    for (size_t i = 1; i < this->entries.size(); i++) {
        if (this->entries[i].node == this->entries[i - 1].node) {
            throw std::runtime_error(
                "PieceDirectory: node " + std::to_string(this->entries[i].node) + " has more than one entry"
            );
        }
    }
}

const PieceLocation* PieceDirectory::find(nid_t node) const {
    if (!is_32bit_id(node)) {
        return nullptr;
    }
    std::uint32_t key = static_cast<std::uint32_t>(node);
    auto iter = std::lower_bound(this->entries.begin(), this->entries.end(), key, [](const Entry& entry, std::uint32_t value) {
        return entry.node < value;
    });
    return (iter == this->entries.end() || iter->node != key ? nullptr : &iter->piece);
}

size_t PieceDirectory::size() const {
    return this->entries.size();
}

//------------------------------------------------------------------------------

PieceDirectory chop_by_plan(handlegraph::MutablePathDeletableHandleGraph& graph, const ChoppingPlan& plan) {
    std::vector<PieceDirectory::Entry> entries;
    entries.reserve(plan.pieces.size());
    // chop() reports each new node with the ID of its original node and the
    // forward offset where it starts in that node. It also reports unchopped
    // nodes that got a new ID, and the plan has no pieces for those.
    handlegraph::algorithms::chop(graph, plan.chop_points, [&](nid_t old_id, size_t offset, size_t, handle_t new_handle) {
        const PieceLocation* piece = plan.find_piece(old_id, offset);
        if (piece == nullptr) {
            return;
        }
        if (graph.get_length(new_handle) != piece->length) {
            throw std::runtime_error(
                "chop_by_plan(): piece at offset " + std::to_string(offset) + " of node " + std::to_string(old_id)
                + " has length " + std::to_string(graph.get_length(new_handle))
                + " in the chopped graph and length " + std::to_string(piece->length) + " in the plan"
            );
        }
        nid_t new_id = graph.get_id(new_handle);
        if (!is_32bit_id(new_id)) {
            throw std::runtime_error(
                "chop_by_plan(): piece at offset " + std::to_string(offset) + " of node " + std::to_string(old_id)
                + " has ID " + std::to_string(new_id) + " in the chopped graph, which is not a 32-bit unsigned integer"
            );
        }
        entries.push_back({ static_cast<std::uint32_t>(new_id), *piece });
    });
    PieceDirectory directory(std::move(entries));
    if (directory.size() != plan.pieces.size()) {
        throw std::runtime_error(
            "chop_by_plan(): the chopped graph has " + std::to_string(directory.size())
            + " of the " + std::to_string(plan.pieces.size()) + " pieces in the plan"
        );
    }
    return directory;
}

//------------------------------------------------------------------------------

}
