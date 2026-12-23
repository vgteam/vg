/** \file sharded_frequent_kmers.cpp
 * Finds the kmers with many hits in a GBWTGraph, using all threads to count.
 */

#include "sharded_frequent_kmers.hpp"

#include <algorithm>
#include <bit>
#include <compare>
#include <iostream>
#include <limits>
#include <memory>
#include <mutex>
#include <ranges>
#include <string>

#include <gbwt/utils.h>
#include <gbwtgraph/index.h>
#include <gbwtgraph/utils.h>
#include <omp.h>

namespace vg {

namespace {

using key_type = gbwtgraph::Key64;
using handlegraph::handle_t;

/// A kmer at one graph position where it starts.
struct KmerOccurrence {
    /// The hash of the kmer.
    size_t hash;
    /// The kmer.
    key_type key;
    /// The graph position where the kmer starts.
    gbwtgraph::Position pos;

    KmerOccurrence(size_t kmer_hash, key_type kmer, gbwtgraph::Position start)
        : hash(kmer_hash), key(kmer), pos(start) {}

    /// Order occurrences by hash, then by kmer, then by position. The return type is written out
    /// because the kmer and the position have only `<` and `==` to build the comparison from.
    std::strong_ordering operator<=>(const KmerOccurrence& another) const = default;
};

/**
 * A hash table of kmers and their hits that many threads can add to at the same time.
 *
 * The table holds each kmer added to it with its hits, the distinct graph positions it was added
 * at. It keeps at most one hit more than the threshold, because a kmer with more hits than the
 * threshold is frequent whatever is added later.
 *
 * The cells of the table are split among shards. A shard is a hash table with a lock. The high
 * bits of the hash of a kmer choose its shard, so all the hits of a kmer are in one shard. A
 * thread locks one shard at a time, so two threads wait for each other only when both add to the
 * same shard.
 */
class ShardedKmerTable {
public:
    /// Make an empty table with `cells` cells, for finding the kmers with more than
    /// `hit_threshold` hits.
    ShardedKmerTable(size_t cells, size_t hit_threshold);

    /// Free the shards on all threads. A shard frees a separate array for each kmer with two or more
    /// hits, which is slow on one thread.
    ~ShardedKmerTable();

    ShardedKmerTable(const ShardedKmerTable&) = delete;
    ShardedKmerTable& operator=(const ShardedKmerTable&) = delete;
    ShardedKmerTable(ShardedKmerTable&&) = delete;
    ShardedKmerTable& operator=(ShardedKmerTable&&) = delete;

    /// Add a batch of occurrences to the table, and leave the batch empty. Several threads can each
    /// add a batch of their own at the same time.
    void add_batch(std::vector<KmerOccurrence>& batch);

    /// Return the kmers that have more hits than the threshold so far, in no particular order.
    std::vector<key_type> frequent_kmers() const;

private:
    using index_type = gbwtgraph::KmerIndex<key_type>;

    /// One shard, a hash table with its lock. It has cache lines of its own, so that threads working
    /// on different shards do not slow each other.
    struct alignas(gbwtgraph::CACHE_LINE_SIZE) Shard {
        /// Held by the thread that reads or changes `index`.
        std::mutex mutex;
        /// The kmers of this shard and their hits.
        index_type index;

        explicit Shard(size_t cells) : index(cells, 0) {}
    };

    /// The largest `shard_bits`. With 2^10 shards, dozens of threads rarely add to the same shard at
    /// the same time.
    static constexpr size_t MAX_SHARD_BITS = 10;

    /// Return the index in `shards` of the shard that holds the kmers with this hash.
    size_t shard_of(size_t hash) const;

    /// A kmer with more hits than this gets no further hits.
    size_t threshold;
    /// The number of high bits of a hash that choose the shard. There are 2^shard_bits shards.
    size_t shard_bits = 0;
    /// The shards, indexed by the high bits of the hash.
    std::vector<std::unique_ptr<Shard>> shards;
};

ShardedKmerTable::ShardedKmerTable(size_t cells, size_t hit_threshold) : threshold(hit_threshold) {
    // A shard is a `gbwtgraph::KmerIndex`, whose number of cells must be a power of 2 and at least
    // `INITIAL_CAPACITY`. We make as many shards as leave every shard that many cells, up to
    // 2^MAX_SHARD_BITS. If `cells` is not a power of 2 or is below `INITIAL_CAPACITY`, we make one
    // shard, and `KmerIndex` prints a warning and starts with `INITIAL_CAPACITY` cells.
    if (std::has_single_bit(cells)) {
        shard_bits = MAX_SHARD_BITS;
        while (shard_bits > 0 && (cells >> shard_bits) < index_type::INITIAL_CAPACITY) {
            shard_bits--;
        }
    }
    shards.resize(size_t(1) << shard_bits);
    const size_t shard_cells = cells >> shard_bits;
    // Making a hash table writes all of its cells, so we make the shards on all threads.
    #pragma omp parallel for schedule(dynamic, 1)
    for (size_t i = 0; i < shards.size(); i++) {
        shards[i] = std::make_unique<Shard>(shard_cells);
    }
}

ShardedKmerTable::~ShardedKmerTable() {
    #pragma omp parallel for schedule(dynamic, 1)
    for (size_t i = 0; i < shards.size(); i++) {
        shards[i].reset();
    }
}

size_t ShardedKmerTable::shard_of(size_t hash) const {
    // A hash table finds the cell of a kmer from the low bits of its hash, so the high bits are free
    // to choose the shard. Shifting a hash by all of its bits is undefined, so one shard is its own
    // case.
    if (shard_bits == 0) {
        return 0;
    }
    return hash >> (std::numeric_limits<size_t>::digits - shard_bits);
}

void ShardedKmerTable::add_batch(std::vector<KmerOccurrence>& batch) {
    // Sorting by hash puts the occurrences that go to one shard next to each other, so we lock each
    // shard once.
    std::ranges::sort(batch);
    const auto duplicates = std::ranges::unique(batch);
    batch.erase(duplicates.begin(), duplicates.end());

    auto next = batch.cbegin();
    while (next != batch.cend()) {
        const size_t shard_index = shard_of(next->hash);
        const auto shard_end = std::find_if(next, batch.cend(), [this, shard_index](const KmerOccurrence& occurrence) {
            return shard_of(occurrence.hash) != shard_index;
        });
        Shard& shard = *shards[shard_index];
        std::lock_guard lock(shard.mutex);
        for (const KmerOccurrence& occurrence : std::ranges::subrange(next, shard_end)) {
            // A kmer with more hits than the threshold is frequent already, so we skip the hit and
            // release the lock sooner.
            if (shard.index.count(occurrence.key, occurrence.hash) <= threshold) {
                shard.index.insert(occurrence.key, gbwtgraph::KmerEncoding::value_type(occurrence.pos, nullptr),
                                   occurrence.hash);
            }
        }
        next = shard_end;
    }
    batch.clear();
}

std::vector<key_type> ShardedKmerTable::frequent_kmers() const {
    std::vector<std::vector<key_type>> found(shards.size());
    #pragma omp parallel for schedule(dynamic, 1)
    for (size_t i = 0; i < shards.size(); i++) {
        std::vector<key_type>& keys = found[i];
        std::lock_guard lock(shards[i]->mutex);
        shards[i]->index.for_each_kmer([this, &keys](key_type key, gbwtgraph::KmerEncoding::multi_value_type hits) {
            if (hits.second > threshold) {
                keys.push_back(key);
                // The hash table marks the key of a kmer that has two or more hits. The mark is not
                // part of the kmer.
                keys.back().clear_pointer();
            }
        });
    }

    std::vector<key_type> result;
    for (const std::vector<key_type>& keys : found) {
        result.insert(result.end(), keys.begin(), keys.end());
    }
    return result;
}

/// The number of occurrences that a thread collects before it adds them to the table. With all
/// 2^10 shards, a batch holds about 32 occurrences for each shard, so that taking the lock of a
/// shard is a small part of the work on it.
constexpr size_t BATCH_SIZE = 32 * 1024;

/**
 * Append the occurrences of the kmers of a walk that have `middle_base` in the middle.
 *
 * @param graph The graph that the walk is in.
 * @param walk The handles of the walk, in order.
 * @param sequence The sequence of the walk, from the first base of its first handle. It can end
 * inside the last handle.
 * @param k The length of a kmer.
 * @param middle_base The base at offset `k / 2` of the kmers we want.
 * @param occurrences Where the occurrences go.
 */
void append_occurrences(const gbwtgraph::GBWTGraph& graph, const std::vector<handle_t>& walk,
                        const std::string& sequence, size_t k, char middle_base,
                        std::vector<KmerOccurrence>& occurrences) {
    // The kmers come ordered by their offset in the sequence, so we find the handle of each kmer by
    // moving forward along the walk.
    auto handle = walk.begin();
    size_t handle_start = 0;
    for (const gbwtgraph::Kmer<key_type>& kmer : gbwtgraph::canonical_kmers<key_type>(sequence, k)) {
        if (kmer.empty() || kmer.key.access(k, k / 2) != middle_base) {
            continue;
        }
        size_t handle_length = graph.get_length(*handle);
        while (handle_start + handle_length <= kmer.offset) {
            handle_start += handle_length;
            ++handle;
            handle_length = graph.get_length(*handle);
        }
        gbwtgraph::pos_t pos { graph.get_id(*handle), graph.get_is_reverse(*handle), kmer.offset - handle_start };
        if (kmer.is_reverse) {
            // The key is the reverse complement of the sequence, and the offset is that of its last
            // base in the sequence. The kmer starts at that base on the other strand.
            pos = gbwtgraph::reverse_base_pos(pos, handle_length);
        }
        occurrences.emplace_back(kmer.hash, kmer.key, gbwtgraph::Position(pos));
    }
}

/// Return the kmers in the haplotypes that have `middle_base` in the middle and more than
/// `threshold` hits in the graph, in no particular order. The count starts with `cells` hash table
/// cells.
std::vector<key_type> frequent_kmers_with_middle_base(const gbwtgraph::GBWTGraph& graph, size_t k, char middle_base,
                                                      size_t threshold, size_t cells) {
    ShardedKmerTable table(cells, threshold);

    // Each thread collects occurrences in a batch of its own. A batch has cache lines of its own, so
    // that the threads do not slow each other.
    struct alignas(gbwtgraph::CACHE_LINE_SIZE) Batch {
        std::vector<KmerOccurrence> occurrences;
    };
    const int threads = omp_get_max_threads();
    std::vector<Batch> batches(threads);

    auto count_window = [&graph, &table, &batches, threads, k, middle_base](const std::vector<handle_t>& walk,
                                                                          const std::string& sequence) {
        // With one thread, the calling thread counts into the only batch. Its thread number can be
        // above 0, when the caller is inside a parallel region.
        std::vector<KmerOccurrence>& batch = batches[threads > 1 ? omp_get_thread_num() : 0].occurrences;
        append_occurrences(graph, walk, sequence, k, middle_base, batch);
        if (batch.size() >= BATCH_SIZE) {
            table.add_batch(batch);
        }
    };
    gbwtgraph::for_each_haplotype_window(graph, k, count_window, threads > 1);

    #pragma omp parallel for schedule(dynamic, 1)
    for (int thread = 0; thread < threads; thread++) {
        table.add_batch(batches[thread].occurrences);
    }
    return table.frequent_kmers();
}

}

std::vector<gbwtgraph::Key64> sharded_frequent_kmers(const gbwtgraph::GBWTGraph& graph, size_t k,
                                                     size_t threshold, size_t hash_table_size,
                                                     bool progress) {
    std::vector<key_type> result;
    for (char middle_base : { 'A', 'C', 'G', 'T' }) {
        const double start = gbwt::readTimer();
        const std::vector<key_type> found = frequent_kmers_with_middle_base(graph, k, middle_base, threshold,
                                                                            hash_table_size);
        result.insert(result.end(), found.begin(), found.end());
        if (progress) {
            std::cerr << "Middle base " << middle_base << ": " << found.size() << " kmers with more than "
                      << threshold << " hits in " << (gbwt::readTimer() - start) << " seconds" << std::endl;
        }
    }
    gbwt::parallelQuickSort(result.begin(), result.end());
    return result;
}

}
