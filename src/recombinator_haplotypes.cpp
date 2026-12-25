#include "recombinator_haplotypes.hpp"

#include "kff.hpp"

#include <array>
#include <atomic>
#include <thread>
#include <cmath>

//#define debug_selected_haplotypes

namespace vg {

//------------------------------------------------------------------------------

// Numerical class constants.

constexpr size_t Haplotypes::SUBCHAIN_LENGTH;
constexpr size_t Haplotypes::KFF_BLOCK_SIZE;

constexpr std::uint32_t Haplotypes::Header::MAGIC_NUMBER;
constexpr std::uint32_t Haplotypes::Header::VERSION;
constexpr std::uint32_t Haplotypes::Header::COPIES_VERSION;
constexpr std::uint32_t Haplotypes::Header::COMPRESSED_VERSION;
constexpr std::uint32_t Haplotypes::Header::VERSION_WITH_TAGS;
constexpr std::uint32_t Haplotypes::Header::MIN_VERSION;
constexpr std::uint64_t Haplotypes::Header::DEFAULT_K;
constexpr size_t Haplotypes::Subchain::MAX_COPIES;

//------------------------------------------------------------------------------

namespace {

// Returns the Hamming distance between the given rows of an uncompressed matrix.
// Stops as soon as the distance exceeds `limit` and returns a value greater than
// `limit` in that case.
size_t row_distance(
    const sdsl::bit_vector& matrix, size_t num_kmers,
    size_t row_a, size_t row_b, size_t limit
) {
    size_t start_a = row_a * num_kmers, start_b = row_b * num_kmers;
    size_t result = 0;
    for (size_t kmer_id = 0; kmer_id < num_kmers && result <= limit; kmer_id += 64) {
        size_t bits = std::min(static_cast<size_t>(64), num_kmers - kmer_id);
        std::uint64_t word_a = matrix.get_int(start_a + kmer_id, bits);
        std::uint64_t word_b = matrix.get_int(start_b + kmer_id, bits);
        result += sdsl::bits::cnt(word_a ^ word_b);
    }
    return result;
}

/*
    Returns the largest Hamming distance `d` for which it is worth storing a sequence
    as a child instead of a parent.

    An Elias-Fano encoded bitvector uses around `log2(gap) + 2.5` bits per set bit, and
    the average gap between the flipped bits in a child is around `num_kmers / d`. But
    because we concatenate the child bitvectors, the relevant gap measure is the
    average over all children in all clusters.

    TODO: In some situations, we could get better compression with a lower max distance
    and more clusters. Does that happen in practice and is the effect significant?
    Maybe we could expose a threshold multiplier as a parameter.

    NOTE: We could also improve compression a bit by selecting the final parents only
    after we have determined the clusters.
*/
size_t max_child_distance(size_t num_kmers) {
    if (num_kmers == 0) {
        return 0;
    }
    auto worth_it = [num_kmers](size_t d) -> bool {
        if (d == 0) {
            return true;
        }
        double cost = d * (std::log2(static_cast<double>(num_kmers) / d) + 2.5);
        return (cost <= static_cast<double>(num_kmers));
    };

    // Invariant: `worth_it(low)` is true and `worth_it(high)` is false.
    size_t low = 0, high = num_kmers + 1;
    while (high - low > 1) {
        size_t mid = low + (high - low) / 2;
        if (worth_it(mid)) { low = mid; } else { high = mid; }
    }
    return low;
}

} // anonymous namespace

KmerPresenceMatrix::KmerPresenceMatrix() : num_kmers(0) {
}

KmerPresenceMatrix::KmerPresenceMatrix(size_t num_sequences, size_t num_kmers, sdsl::bit_vector&& matrix) :
    num_kmers(num_kmers),
    parent_rank(num_sequences, 0, sdsl::bits::length((num_sequences == 0 ? 0 : num_sequences - 1)))
{
    if (matrix.size() != this->parent_rank.size() * num_kmers) {
        throw std::runtime_error("KmerPresenceMatrix: inconsistent matrix size");
    }
    if (this->parent_rank.size() == 0) {
        this->num_kmers = 0;
    }

    for (size_t i = 0; i < this->parent_rank.size(); i++) {
        this->parent_rank[i] = i;
    }
    this->parents = std::move(matrix);
    this->children = sdsl::sd_vector<>();
    return;
}

KmerPresenceMatrix::KmerPresenceMatrix(
    const std::vector<sequence_type>& sequences, std::vector<compact_sequence_type>& reordered_sequences,
    size_t num_kmers, const sdsl::bit_vector& matrix
) :
    num_kmers(num_kmers),
    parent_rank(sequences.size(), 0, sdsl::bits::length((sequences.size() == 0 ? 0 : sequences.size() - 1)))
{
    if (matrix.size() != sequences.size() * num_kmers) {
        throw std::runtime_error("KmerPresenceMatrix: inconsistent matrix size");
    }
    if (sequences.size() == 0) {
        this->num_kmers = 0;
    }

    // Assign each sequence to the closest existing parent within the distance threshold.
    size_t threshold = max_child_distance(this->num_kmers);
    std::vector<size_t> parent_of_cluster;
    std::vector<std::vector<size_t>> children_of_cluster;
    size_t total_flips = 0;
    for (size_t sequence = 0; sequence < sequences.size(); sequence++) {
        size_t best_cluster = parent_of_cluster.size(), best_distance = threshold + 1;
        for (size_t cluster = 0; cluster < parent_of_cluster.size(); cluster++) {
            size_t distance = row_distance(
                matrix, this->num_kmers, sequence, parent_of_cluster[cluster], best_distance - 1
            );
            if (distance < best_distance) {
                best_cluster = cluster; best_distance = distance;
                if (distance == 0) { break; }
            }
        }
        if (best_cluster >= parent_of_cluster.size()) {
            parent_of_cluster.push_back(sequence);
            children_of_cluster.emplace_back();
        } else {
            children_of_cluster[best_cluster].push_back(sequence);
            total_flips += best_distance;
        }
    }
    size_t num_parents = parent_of_cluster.size();
    size_t num_children = sequences.size() - num_parents;

    // Store the sequences in cluster order, with the parent of each cluster first.
    // Reorder the sequences to the output vector.
    size_t rank = 0;
    this->parent_rank = sdsl::int_vector<0>(sequences.size(), 0, sdsl::bits::length((num_parents == 0 ? 0 : num_parents - 1)));
    reordered_sequences = std::vector<compact_sequence_type>(sequences.size());
    for (size_t cluster = 0; cluster < num_parents; cluster++) {
        this->parent_rank[rank] = cluster;
        reordered_sequences[rank++] = compact_sequence_type{
            static_cast<std::uint32_t>(sequences[parent_of_cluster[cluster]].first),
            static_cast<std::uint32_t>(sequences[parent_of_cluster[cluster]].second)
        };
        for (size_t sequence : children_of_cluster[cluster]) {
            this->parent_rank[rank] = cluster;
            reordered_sequences[rank++] = compact_sequence_type{
                static_cast<std::uint32_t>(sequences[sequence].first),
                static_cast<std::uint32_t>(sequences[sequence].second)
            };
        }
    }

    // Copy the parents.
    this->parents = sdsl::bit_vector(num_parents * this->num_kmers, 0);
    for (size_t cluster = 0; cluster < num_parents; cluster++) {
        size_t from = parent_of_cluster[cluster] * this->num_kmers;
        size_t to = cluster * this->num_kmers;
        for (size_t kmer_id = 0; kmer_id < this->num_kmers; kmer_id += 64) {
            size_t bits = std::min(static_cast<size_t>(64), this->num_kmers - kmer_id);
            this->parents.set_int(to + kmer_id, matrix.get_int(from + kmer_id, bits), bits);
        }
    }

    // Build the children by marking the bits that differ from the parent.
    if (num_children == 0 || this->num_kmers == 0) {
        this->children = sdsl::sd_vector<>();
        return;
    }
    sdsl::sd_vector_builder builder(num_children * this->num_kmers, total_flips);
    size_t child = 0;
    for (size_t cluster = 0; cluster < num_parents; cluster++) {
        size_t parent_start = parent_of_cluster[cluster] * this->num_kmers;
        for (size_t sequence : children_of_cluster[cluster]) {
            size_t child_start = child * this->num_kmers;
            size_t sequence_start = sequence * this->num_kmers;
            for (size_t kmer_id = 0; kmer_id < this->num_kmers; kmer_id += 64) {
                size_t bits = std::min(static_cast<size_t>(64), this->num_kmers - kmer_id);
                std::uint64_t word = matrix.get_int(sequence_start + kmer_id, bits)
                    ^ matrix.get_int(parent_start + kmer_id, bits);
                while (word != 0) {
                    size_t offset = sdsl::bits::lo(word);
                    builder.set_unsafe(child_start + kmer_id + offset);
                    word &= word - 1; // Clear the lowest set bit.
                }
            }
            child++;
        }
    }
    this->children = sdsl::sd_vector<>(builder);
}

bool KmerPresenceMatrix::operator==(const KmerPresenceMatrix& other) const {
    if (this->num_kmers != other.num_kmers) {
        return false;
    }
    if (this->parent_rank != other.parent_rank) {
        return false;
    }
    if (this->parents != other.parents) {
        return false;
    }
    if (this->children != other.children) {
        return false;
    }
    return true;
}

size_t KmerPresenceMatrix::get_num_present(size_t sequence) const {
    if (sequence >= this->get_num_sequences() || this->num_kmers == 0) {
        return 0;
    }

    size_t parent = this->parent(sequence);
    size_t parent_start = parent * this->num_kmers;
    size_t result = 0;

    // First count the number of present kmers in the parent.
    for (size_t kmer_id = 0; kmer_id < this->num_kmers; kmer_id += 64) {
        size_t bits = std::min(static_cast<size_t>(64), this->num_kmers - kmer_id);
        std::uint64_t word = this->parents.get_int(parent_start + kmer_id, bits);
        result += sdsl::bits::cnt(word);
    }

    // Then handle the bits that are different in the child.
    if (!this->is_parent(sequence)) {
        ChildIterator child_iter(*this, sequence);
        while (!child_iter.end()) {
            size_t kmer_id = child_iter.kmer_id();
            if (this->parents[parent_start + kmer_id]) {
                result -= 1;
            } else {
                result += 1;
            }
            ++child_iter;
        }
    }

    return result;
}

size_t KmerPresenceMatrix::get_total_present() const {
    size_t result = 0;
    size_t parent_start = 0;
    size_t parent_present = 0;

    // This duplicates the logic in `get_num_present` to avoid redundant work.
    for (size_t rank = 0; rank < this->get_num_sequences(); rank++) {
        if (this->is_parent(rank)) {
            parent_start = this->parent(rank) * this->num_kmers;
            parent_present = 0;
            for (size_t kmer_id = 0; kmer_id < this->num_kmers; kmer_id += 64) {
                size_t bits = std::min(static_cast<size_t>(64), this->num_kmers - kmer_id);
                std::uint64_t word = this->parents.get_int(parent_start + kmer_id, bits);
                parent_present += sdsl::bits::cnt(word);
            }
            result += parent_present;
        } else {
            result += parent_present;
            ChildIterator child_iter(*this, rank);
            while (!child_iter.end()) {
                size_t kmer_id = child_iter.kmer_id();
                if (this->parents[parent_start + kmer_id]) {
                    result -= 1;
                } else {
                    result += 1;
                }
                ++child_iter;
            }
        }
    }

    return result;
}

void KmerPresenceMatrix::for_each_kmer(size_t sequence, const std::function<void(size_t, bool)>& callback) const {
    Iterator iter(*this, sequence);
    while (!iter.end()) {
        callback(iter.kmer_id, iter.is_present);
        ++iter;
    }
}

void KmerPresenceMatrix::presence_row(size_t sequence, std::vector<std::uint64_t>& row) const {
    size_t words = (this->num_kmers + 63) / 64;
    row.assign(words, 0);
    size_t parent_start = this->parent(sequence) * this->num_kmers;
    for (size_t word = 0; word < words; word++) {
        size_t width = std::min(size_t(64), this->num_kmers - 64 * word);
        row[word] = this->parents.get_int(parent_start + 64 * word, static_cast<std::uint8_t>(width));
    }
    // A child differs from its parent at the kmers listed for it.
    if (!this->is_parent(sequence)) {
        for (ChildIterator iter(*this, sequence); !iter.end(); ++iter) {
            size_t kmer_id = iter.kmer_id();
            row[kmer_id / 64] ^= std::uint64_t(1) << (kmer_id % 64);
        }
    }
}

// Calls `task(i)` for each `i` in `[0, n)` with the given number of threads.
template<class Task>
static void parallel_tasks(size_t n, size_t threads, Task task) {
    std::atomic<size_t> next(0);
    auto worker = [&]() {
        for (size_t i = next++; i < n; i = next++) {
            task(i);
        }
    };
    std::vector<std::thread> pool;
    for (size_t t = 1; t < std::min(threads, n); t++) {
        pool.emplace_back(worker);
    }
    worker();
    for (std::thread& thread : pool) {
        thread.join();
    }
}

std::vector<double> KmerPresenceMatrix::parent_scores(
    const std::vector<std::pair<KmerPresenceMatrix::kmer_classification, double>>& kmers, size_t threads
) const {
    std::vector<double> result;
    size_t num_parents = this->get_num_parents();
    if (threads <= 1 || num_parents == 0) {
        return result;
    }
    result.resize(num_parents);
    parallel_tasks(num_parents, threads, [&](size_t parent) {
        result[parent] = this->parent_score(parent * this->num_kmers, kmers);
    });
    return result;
}

void KmerPresenceMatrix::score_sequences(
    const std::vector<std::pair<KmerPresenceMatrix::kmer_classification, double>>& kmers,
    const std::function<void(size_t, double)>& sequence_score, size_t threads
) const {
    std::vector<double> parent_scores = this->parent_scores(kmers, threads);
    if (!parent_scores.empty()) {
        // Each child is scored from its parent as below, in parallel.
        std::vector<double> scores(this->get_num_sequences());
        parallel_tasks(scores.size(), threads, [&](size_t rank) {
            double parent_score = parent_scores[this->parent(rank)];
            scores[rank] = (this->is_parent(rank) ? parent_score :
                this->add_child_differences(rank, this->parent(rank) * this->num_kmers, parent_score, kmers));
        });
        for (size_t rank = 0; rank < scores.size(); rank++) {
            sequence_score(rank, scores[rank]);
        }
        return;
    }
    size_t parent_start = 0;
    double parent_score = 0.0;

    for (size_t rank = 0; rank < this->get_num_sequences(); rank++) {
        if (this->is_parent(rank)) {
            parent_start = this->parent(rank) * this->num_kmers;
            parent_score = (parent_scores.empty() ? this->parent_score(parent_start, kmers) : parent_scores[this->parent(rank)]);
            sequence_score(rank, parent_score);
        } else {
            sequence_score(rank, this->add_child_differences(rank, parent_start, parent_score, kmers));
        }
    }
}

double KmerPresenceMatrix::score_sequence(
    size_t sequence, const std::vector<std::pair<KmerPresenceMatrix::kmer_classification, double>>& kmers
) const {
    size_t parent_start = this->parent(sequence) * this->num_kmers;
    double score = this->parent_score(parent_start, kmers);
    if (!this->is_parent(sequence)) {
        score = this->add_child_differences(sequence, parent_start, score, kmers);
    }
    return score;
}

std::optional<KmerPresenceMatrix::ScoringPlan> KmerPresenceMatrix::scoring_plan(size_t max_differences) const {
    if (this->num_kmers > size_t(std::numeric_limits<std::int32_t>::max())) {
        return std::nullopt;
    }
    ScoringPlan plan;
    plan.list_of.assign(this->get_num_sequences(), ScoringPlan::PARENT);
    // The lists of the children of the current parent, by hash.
    std::unordered_map<size_t, std::vector<std::uint32_t>> parent_lists;
    size_t parent_start = 0;
    std::vector<std::int32_t> list;
    for (size_t rank = 0; rank < this->get_num_sequences(); rank++) {
        if (this->is_parent(rank)) {
            parent_start = this->parent(rank) * this->num_kmers;
            parent_lists.clear();
            continue;
        }
        list.clear();
        size_t hash = 0;
        for (ChildIterator child_iter(*this, rank); !child_iter.end(); ++child_iter) {
            auto kmer_id = static_cast<std::int32_t>(child_iter.kmer_id());
            std::int32_t difference = (this->parents[parent_start + kmer_id] ? -1 - kmer_id : kmer_id);
            list.push_back(difference);
            hash = (hash ^ std::hash<std::int32_t>()(difference)) * 0x100000001B3;
        }
        std::vector<std::uint32_t>& same_hash = parent_lists[hash];
        for (std::uint32_t candidate : same_hash) {
            auto [first, last] = plan.lists[candidate];
            if (std::equal(list.begin(), list.end(), plan.differences.begin() + first, plan.differences.begin() + last)) {
                plan.list_of[rank] = candidate;
                break;
            }
        }
        if (plan.list_of[rank] == ScoringPlan::PARENT) {
            if (plan.differences.size() + list.size() > max_differences) {
                return std::nullopt;
            }
            plan.list_of[rank] = static_cast<std::uint32_t>(plan.lists.size());
            same_hash.push_back(plan.list_of[rank]);
            plan.lists.emplace_back(plan.differences.size(), plan.differences.size() + list.size());
            if (plan.differences.size() + list.size() > plan.differences.capacity()) {
                // Grow as a vector would, but never past the limit.
                plan.differences.reserve(std::min(std::max(2 * plan.differences.capacity(), plan.differences.size() + list.size()), max_differences));
            }
            plan.differences.insert(plan.differences.end(), list.begin(), list.end());
        }
    }
    return plan;
}

// The score of a child with the list of differences, given the score of its parent: the
// same additions as in `add_child_differences()`, -2 if the kmer is present in the parent
// and +2 if it is absent.
static double score_list(
    const KmerPresenceMatrix::ScoringPlan& plan, size_t list, double parent_score,
    const std::vector<std::pair<KmerPresenceMatrix::kmer_classification, double>>& kmers
) {
    double score = parent_score;
    auto [first, last] = plan.lists[list];
    for (size_t i = first; i < last; i++) {
        std::int32_t difference = plan.differences[i];
        if (difference < 0) {
            score += -2.0 * kmers[-1 - difference].second;
        } else {
            score += 2.0 * kmers[difference].second;
        }
    }
    return score;
}

void KmerPresenceMatrix::score_sequences(
    const std::vector<std::pair<KmerPresenceMatrix::kmer_classification, double>>& kmers, const ScoringPlan& plan,
    const std::function<void(size_t, double)>& sequence_score, size_t threads
) const {
    std::vector<double> parent_scores = this->parent_scores(kmers, threads);
    // The score of each list of differences, computed when first needed for the
    // current parent; a list belongs to the children of one parent.
    std::vector<double> list_scores(plan.lists.size());
    std::vector<bool> scored(plan.lists.size(), false);
    if (!parent_scores.empty() && !plan.lists.empty()) {
        // Score the lists in parallel from the scores of their parents.
        std::vector<size_t> list_parent(plan.lists.size(), 0);
        for (size_t rank = 0; rank < this->get_num_sequences(); rank++) {
            if (plan.list_of[rank] != ScoringPlan::PARENT) {
                list_parent[plan.list_of[rank]] = this->parent(rank);
            }
        }
        parallel_tasks(plan.lists.size(), threads, [&](size_t list) {
            list_scores[list] = score_list(plan, list, parent_scores[list_parent[list]], kmers);
        });
        scored.assign(plan.lists.size(), true);
    }
    double parent_score = 0.0;
    for (size_t rank = 0; rank < this->get_num_sequences(); rank++) {
        std::uint32_t list = plan.list_of[rank];
        if (list == ScoringPlan::PARENT) {
            parent_score = (parent_scores.empty() ? this->parent_score(this->parent(rank) * this->num_kmers, kmers) : parent_scores[this->parent(rank)]);
            sequence_score(rank, parent_score);
            continue;
        }
        if (!scored[list]) {
            list_scores[list] = score_list(plan, list, parent_score, kmers);
            scored[list] = true;
        }
        sequence_score(rank, list_scores[list]);
    }
}

double KmerPresenceMatrix::parent_score(
    size_t parent_start, const std::vector<std::pair<KmerPresenceMatrix::kmer_classification, double>>& kmers
) const {
    // +1 x the kmer score if the kmer is present and -1 x it if it is absent, added in
    // kmer order. The bits are read a word at a time.
    double score = 0.0;
    for (size_t kmer_id = 0; kmer_id < this->num_kmers; kmer_id += 64) {
        size_t width = std::min(size_t(64), this->num_kmers - kmer_id);
        std::uint64_t word = this->parents.get_int(parent_start + kmer_id, static_cast<std::uint8_t>(width));
        for (size_t i = 0; i < width; i++) {
            double value = kmers[kmer_id + i].second;
            score += ((word >> i) & 1 ? value : -value);
        }
    }
    return score;
}

double KmerPresenceMatrix::add_child_differences(
    size_t rank, size_t parent_start, double score,
    const std::vector<std::pair<KmerPresenceMatrix::kmer_classification, double>>& kmers
) const {
    ChildIterator child_iter(*this, rank);
    while (!child_iter.end()) {
        size_t kmer_id = child_iter.kmer_id();
        auto was_present = this->parents[parent_start + kmer_id];
        // -2 if the kmer is present in the parent and +2 if it is absent.
        double multiplier = 2.0 - 4.0 * was_present;
        score += multiplier * kmers[kmer_id].second;
        ++child_iter;
    }
    return score;
}

void KmerPresenceMatrix::simple_sds_serialize(std::ostream& out) const {
    // Since the dimensions are redundant, we do not store them.
    this->parent_rank.simple_sds_serialize(out);
    this->parents.simple_sds_serialize(out);
    this->children.simple_sds_serialize(out);
}

void KmerPresenceMatrix::simple_sds_load(std::istream& in) {
    this->parent_rank.simple_sds_load(in);
    this->parents.simple_sds_load(in);
    this->children.simple_sds_load(in);

    if (this->parent_rank.size() == 0) {
        this->num_kmers = 0;
    } else {
        this->num_kmers = (this->parents.size() + this->children.size()) / this->get_num_sequences();
    }
    if (this->parents.size() + this->children.size() != this->num_kmers * this->get_num_sequences()) {
        throw sdsl::simple_sds::InvalidData("KmerPresenceMatrix: inconsistent matrix size");
    }
    if (this->get_num_parents() * this->num_kmers != this->parents.size()) {
        throw sdsl::simple_sds::InvalidData("KmerPresenceMatrix: inconsistent number of parents");
    }
}

size_t KmerPresenceMatrix::simple_sds_size() const {
    return this->parent_rank.simple_sds_size() + this->parents.simple_sds_size() + this->children.simple_sds_size();
}

KmerPresenceMatrix::Iterator::Iterator(const KmerPresenceMatrix& matrix, size_t sequence) :
    matrix(matrix),
    parent_start(0), child_start(0), child_iter(matrix.children.one_end()),
    kmer_id(0), is_present(false)
{
    if (sequence >= this->matrix.get_num_sequences()) {
        // Create an iterator that is already at the end.
        this->kmer_id = this->matrix.num_kmers;
        return;
    }

    this->parent_start = this->matrix.parent(sequence) * this->matrix.num_kmers;
    if (!this->matrix.is_parent(sequence)) {
        this->child_start = this->matrix.child_rank(sequence) * this->matrix.num_kmers;
        this->child_iter = this->matrix.children.successor(this->child_start);
    }

    this->update_is_present();
}

void KmerPresenceMatrix::Iterator::update_is_present() {
    if (!this->end()) {
        this->is_present = this->matrix.parents[this->parent_start + this->kmer_id];
        if (this->child_iter != this->matrix.children.one_end() && this->child_iter->second == this->child_start + this->kmer_id) {
            this->is_present = !this->is_present;
            ++this->child_iter;
        }
    }
}

KmerPresenceMatrix::ChildIterator::ChildIterator(const KmerPresenceMatrix& matrix, size_t rank) :
    matrix(matrix)
{
    this->start = this->matrix.child_rank(rank) * this->matrix.num_kmers;
    this->iter = this->matrix.children.successor(this->start);
}

//------------------------------------------------------------------------------

hash_map<Haplotypes::Subchain::kmer_type, size_t>::iterator
find_kmer(hash_map<Haplotypes::Subchain::kmer_type, size_t>& counts, Haplotypes::Subchain::kmer_type kmer, size_t k) {
    Haplotypes::Subchain::kmer_type rc = minimizer_reverse_complement(kmer, k);
    auto forward = counts.find(kmer);
    auto reverse = counts.find(rc);
    return (forward != counts.end() ? forward : reverse);
}

hash_map<Haplotypes::Subchain::kmer_type, size_t> Haplotypes::kmer_counts(const std::string& kff_file, Verbosity verbosity) const {
    double start = gbwt::readTimer();
    if (verbosity >= verbosity_basic) {
        std::cerr << "Reading kmer counts" << std::endl;
    }

    // Open and validate the kmer count file.
    ParallelKFFReader reader(kff_file);

    // Populate the map with the kmers we are interested in.
    double checkpoint = gbwt::readTimer();
    hash_map<Subchain::kmer_type, size_t> result;
    result.reserve(this->header.total_kmers);
    for (size_t chain_id = 0; chain_id < this->chains.size(); chain_id++) {
        const TopLevelChain& chain = this->chains[chain_id];
        for (size_t subchain_id = 0; subchain_id < chain.subchains.size(); subchain_id++) {
            const Subchain& subchain = chain.subchains[subchain_id];
            for (size_t kmer_id = 0; kmer_id < subchain.kmers.size(); kmer_id++) {
                result[subchain.kmers[kmer_id]] = 0;
            }
        }
    }
    if (verbosity >= verbosity_detailed) {
        double seconds = gbwt::readTimer() - checkpoint;
        std::cerr << "Initialized the hash map with " << result.size() << " kmers in " << seconds << " seconds" << std::endl;
    }

    // Read the KFF file and add the counts using multiple threads. An exception cannot
    // leave a task, so a task keeps the first error, and it is thrown after the tasks.
    checkpoint = gbwt::readTimer();
    size_t kmer_count = 0;
    std::exception_ptr error;
    #pragma omp parallel
    {
        #pragma omp task
        try {
            while (true) {
                std::vector<std::pair<ParallelKFFReader::kmer_type, size_t>> block = reader.read(KFF_BLOCK_SIZE);
                if (block.empty()) {
                    break;
                }
                std::vector<std::pair<hash_map<Subchain::kmer_type, size_t>::iterator, size_t>> buffer;
                for (auto kmer : block) {
                    auto iter = find_kmer(result, kmer.first, this->k());
                    if (iter != result.end()) {
                        buffer.push_back({ iter, kmer.second });
                    }
                }
                #pragma omp critical
                {
                    for (auto to_update : buffer) {
                        to_update.first->second += to_update.second;
                    }
                    kmer_count += block.size();
                }
            }
        } catch (...) {
            #pragma omp critical (kmer_count_error)
            if (!error) {
                error = std::current_exception();
            }
        }
    }
    if (error) {
        std::rethrow_exception(error);
    }
    if (verbosity >= verbosity_detailed) {
        double seconds = gbwt::readTimer() - checkpoint;
        std::cerr << "Read " << kmer_count << " kmers in " << seconds << " seconds" << std::endl;
    }

    if (verbosity >= verbosity_basic) {
        double seconds = gbwt::readTimer() - start;
        std::cerr << "Read the kmer counts in " << seconds << " seconds" << std::endl;
    }
    return result;
}

namespace {

// When kmers are counted for two `Haplotypes` objects, the high bits of a value in the
// hash map tell which objects have the kmer, and the low bits are the count, which
// cannot reach the flags with any real KFF file. While the counts are added, other
// threads read the flags of the same values, so the values are read and updated
// atomically.
constexpr size_t KMER_IN_THIS = size_t(1) << 62;
constexpr size_t KMER_IN_EXTRA = size_t(1) << 61;
constexpr size_t KMER_FLAGS = KMER_IN_THIS | KMER_IN_EXTRA;

using kmer_map_type = hash_map<Haplotypes::Subchain::kmer_type, size_t>;

// Adds the kmers of the subchains of `haplotypes` to the map, with the flag set.
void add_flagged_kmers(kmer_map_type& result, const Haplotypes& haplotypes, size_t flag) {
    for (const Haplotypes::TopLevelChain& chain : haplotypes.chains) {
        for (const Haplotypes::Subchain& subchain : chain.subchains) {
            for (Haplotypes::Subchain::kmer_type kmer : subchain.kmers) {
                result[kmer] |= flag;
            }
        }
    }
}

// Returns true if the kmer at the iterator has the flag.
bool has_flag(kmer_map_type::iterator iter, size_t flag) {
    return (__atomic_load_n(&iter->second, __ATOMIC_RELAXED) & flag) != 0;
}

// Returns the first of the kmer at `forward` and its reverse complement at `reverse`
// that has the flag, or `result.end()` if neither has it. Either may be `result.end()`.
kmer_map_type::iterator first_with_flag(
    kmer_map_type& result, kmer_map_type::iterator forward, kmer_map_type::iterator reverse, size_t flag
) {
    for (kmer_map_type::iterator iter : { forward, reverse }) {
        if (iter != result.end() && has_flag(iter, flag)) {
            return iter;
        }
    }
    return result.end();
}

// Removes the flags from the values of the map, leaving the counts, and sets the
// histogram to the number of kmers with each count above 1, among those flagged with
// `KMER_IN_THIS`.
void remove_kmer_flags(kmer_map_type& result, std::map<size_t, size_t>& histogram) {
    histogram.clear();
    for (auto& [kmer, value] : result) {
        size_t count = value & ~KMER_FLAGS;
        if ((value & KMER_IN_THIS) && count > 1) {
            histogram[count]++;
        }
        value = count;
    }
}

} // anonymous namespace

hash_map<Haplotypes::Subchain::kmer_type, size_t> Haplotypes::kmer_counts(
    const std::string& kff_file, Verbosity verbosity, const Haplotypes& extra, std::map<size_t, size_t>& histogram
) const {
    double start = gbwt::readTimer();
    if (verbosity >= verbosity_basic) {
        std::cerr << "Reading kmer counts" << std::endl;
    }
    ParallelKFFReader reader(kff_file);

    double checkpoint = gbwt::readTimer();
    kmer_map_type result;
    result.reserve(this->header.total_kmers + extra.header.total_kmers);
    add_flagged_kmers(result, *this, KMER_IN_THIS);
    add_flagged_kmers(result, extra, KMER_IN_EXTRA);
    if (verbosity >= verbosity_detailed) {
        double seconds = gbwt::readTimer() - checkpoint;
        std::cerr << "Initialized the hash map with " << result.size() << " kmers in " << seconds << " seconds" << std::endl;
    }

    // A kmer is counted for the first of itself and its reverse complement that this
    // object has, and for the first of them that `extra` has, if this object does not
    // have that one.
    checkpoint = gbwt::readTimer();
    size_t kmer_count = 0;
    std::exception_ptr error;
    #pragma omp parallel
    {
        #pragma omp task
        try {
            while (true) {
                std::vector<std::pair<ParallelKFFReader::kmer_type, size_t>> block = reader.read(KFF_BLOCK_SIZE);
                if (block.empty()) {
                    break;
                }
                std::vector<std::pair<kmer_map_type::iterator, size_t>> buffer;
                for (const auto& [kmer, count] : block) {
                    auto forward = result.find(kmer);
                    auto reverse = result.find(minimizer_reverse_complement(kmer, this->k()));
                    if (auto in_this = first_with_flag(result, forward, reverse, KMER_IN_THIS); in_this != result.end()) {
                        buffer.emplace_back(in_this, count);
                    }
                    auto in_extra = first_with_flag(result, forward, reverse, KMER_IN_EXTRA);
                    if (in_extra != result.end() && !has_flag(in_extra, KMER_IN_THIS)) {
                        buffer.emplace_back(in_extra, count);
                    }
                }
                #pragma omp critical
                {
                    for (const auto& [iter, count] : buffer) {
                        __atomic_fetch_add(&iter->second, count, __ATOMIC_RELAXED);
                    }
                    kmer_count += block.size();
                }
            }
        } catch (...) {
            #pragma omp critical (kmer_count_error)
            if (!error) {
                error = std::current_exception();
            }
        }
    }
    if (error) {
        std::rethrow_exception(error);
    }
    remove_kmer_flags(result, histogram);
    if (verbosity >= verbosity_detailed) {
        double seconds = gbwt::readTimer() - checkpoint;
        std::cerr << "Read " << kmer_count << " kmers in " << seconds << " seconds" << std::endl;
    }
    if (verbosity >= verbosity_basic) {
        double seconds = gbwt::readTimer() - start;
        std::cerr << "Read the kmer counts in " << seconds << " seconds" << std::endl;
    }
    return result;
}

//------------------------------------------------------------------------------

std::string Haplotypes::Subchain::to_string() const {
    std::string result;
    switch (this->type) {
    case normal:
        result.append("normal");
        break;
    case prefix:
        result.append("prefix");
        break;
    case suffix:
        result.append("suffix");
        break;
    case full_haplotype:
        result.append("full");
        break;
    default:
        result.append("invalid");
        break;
    }

    result.append(" from ");
    result.append(to_string_gbwtgraph(this->start));
    result.append(" to ");
    result.append(to_string_gbwtgraph(this->end));

    return result;
}

size_t Haplotypes::Subchain::distance(const gbwtgraph::GBZ& gbz, size_t i) const {
    if (this->type != normal || i >= this->sequences.size()) {
        return 0;
    }

    size_t result = 1;
    gbwt::edge_type curr(this->start, this->sequences[i].second);
    while (true) {
        curr = gbz.index.LF(curr);
        if (curr.first == gbwt::ENDMARKER || curr.first == this->end) {
            break;
        }
        result += gbz.graph.get_length(gbwtgraph::GBWTGraph::node_to_handle(curr.first));
    }

    return result;
}

// TODO: What is the right formula? Should subchain length be a parameter?
double Haplotypes::Subchain::badness(const gbwtgraph::GBZ& gbz) const {
    double result = 0.0;

    // Factor 1: Subchain length, ideally over a reference path.
    if (this->type == normal) {
        size_t selected = 0;
        for (size_t i = 0; i < this->sequences.size(); i++) {
            gbwt::size_type path_id = gbwt::Path::id(this->sequences[i].first);
            auto found = gbz.graph.id_to_path.find(path_id);
            if (found != gbz.graph.id_to_path.end()) {
                selected = i; break;
            }
        }
        size_t length = this->distance(gbz, selected);
        if (length > SUBCHAIN_LENGTH) {
            result += std::log(static_cast<double>(length) / static_cast<double>(SUBCHAIN_LENGTH));
        }
    }

    // Factor 2: Number of haplotypes relative to the expected number.
    size_t expected_haplotypes = gbz.index.metadata.haplotypes();
    size_t haplotypes = this->sequences.size();
    if (haplotypes < expected_haplotypes) {
        result += std::log(static_cast<double>(expected_haplotypes) / static_cast<double>(haplotypes));
    }

    // Factor 3: Information content of the kmers.
    // Disabled for the moment.
    /* double expected_entropy = 4.0 * std::log(static_cast<double>(haplotypes));
    double entropy = 0.0;
    for (size_t i = 0; i < this->kmer_counts.size(); i++) {
        double p = static_cast<double>(this->kmer_counts[i]) / static_cast<double>(haplotypes);
        entropy -= p * std::log(p);
    }
    if (entropy < expected_entropy) {
        result += expected_entropy - entropy;
    } */

    return result;
}

void Haplotypes::Subchain::simple_sds_serialize(std::ostream& out) const {
    sdsl::simple_sds::serialize_value<std::uint64_t>(this->type, out);
    sdsl::simple_sds::serialize_value<gbwt::node_type>(this->start, out);
    sdsl::simple_sds::serialize_value<gbwt::node_type>(this->end, out);
    sdsl::simple_sds::serialize_value<size_t>(this->placeholder, out);
    sdsl::simple_sds::serialize_vector(this->kmers, out);
    this->kmer_counts.simple_sds_serialize(out);
    sdsl::simple_sds::serialize_vector(this->sequences, out);
    this->kmers_present.simple_sds_serialize(out);
    this->copy_offsets.simple_sds_serialize(out);
    this->copy_kmers.simple_sds_serialize(out);
    this->copy_values.simple_sds_serialize(out);
    sdsl::simple_sds::serialize_value<double>(this->median_walk_bases, out);
    this->walk_n_bases.simple_sds_serialize(out);
}

void load_subchain_header(Haplotypes::Subchain& subchain, std::istream& in, std::uint32_t version) {
    std::uint64_t temp = sdsl::simple_sds::load_value<std::uint64_t>(in);
    switch (temp) {
    case Haplotypes::Subchain::normal: // Fall through.
    case Haplotypes::Subchain::prefix: // Fall through.
    case Haplotypes::Subchain::suffix: // Fall through.
    case Haplotypes::Subchain::full_haplotype:
        subchain.type = static_cast<Haplotypes::Subchain::subchain_t>(temp);
        break;
    default:
        throw sdsl::simple_sds::InvalidData("Invalid subchain type: " + std::to_string(temp));
    }

    subchain.start = sdsl::simple_sds::load_value<gbwt::node_type>(in);
    subchain.end = sdsl::simple_sds::load_value<gbwt::node_type>(in);
    bool should_have_start = (subchain.type == Haplotypes::Subchain::normal || subchain.type == Haplotypes::Subchain::suffix);
    bool should_have_end = (subchain.type == Haplotypes::Subchain::normal || subchain.type == Haplotypes::Subchain::prefix);
    if ((subchain.start != gbwt::ENDMARKER) != should_have_start) {
        throw sdsl::simple_sds::InvalidData("Subchain start node " + std::to_string(subchain.start) + " does not match type " + std::to_string(temp));
    }
    if ((subchain.end != gbwt::ENDMARKER) != should_have_end) {
        throw sdsl::simple_sds::InvalidData("Subchain end node " + std::to_string(subchain.end) + " does not match type" + std::to_string(temp));
    }

    if (version >= Haplotypes::Header::COMPRESSED_VERSION) {
        subchain.placeholder = sdsl::simple_sds::load_value<size_t>(in);
    } else {
        subchain.placeholder = 0; // Placeholder for the default scoring model.
    }
}

void Haplotypes::Subchain::check_copies() const {
    if (this->copy_offsets.size() != this->sequences.size() + 1 || this->copy_kmers.size() != this->copy_values.size() ||
        this->copy_offsets[this->sequences.size()] != this->copy_kmers.size()) {
        throw sdsl::simple_sds::InvalidData("Subchain kmer copies do not match the sequences");
    }
    for (size_t i = 0; i < this->sequences.size(); i++) {
        if (this->copy_offsets[i] > this->copy_offsets[i + 1]) {
            throw sdsl::simple_sds::InvalidData("Subchain kmer copy offsets decrease");
        }
        for (size_t j = this->copy_offsets[i]; j < this->copy_offsets[i + 1]; j++) {
            if (bool increasing = (j == this->copy_offsets[i] || this->copy_kmers[j] > this->copy_kmers[j - 1]);
                this->copy_kmers[j] >= this->kmers.size() || !increasing) {
                throw sdsl::simple_sds::InvalidData("Subchain kmer copies list invalid kmers");
            }
            if (this->copy_values[j] < 2 || this->copy_values[j] > MAX_COPIES) {
                throw sdsl::simple_sds::InvalidData("Subchain kmer copies are out of range");
            }
        }
    }
}

void Haplotypes::Subchain::set_copies(const std::vector<kmer_copies_type>& copies) {
    size_t total = 0;
    size_t kmer_bound = this->kmers.size();
    size_t value_bound = MAX_COPIES;
    for (const kmer_copies_type& list : copies) {
        total += list.size();
        for (const auto& [kmer, value] : list) {
            kmer_bound = std::max(kmer_bound, size_t(kmer));
            value_bound = std::max(value_bound, size_t(value));
        }
    }
    this->copy_offsets = sdsl::int_vector<0>(copies.size() + 1, 0, static_cast<std::uint8_t>(sdsl::bits::length(total)));
    this->copy_kmers = sdsl::int_vector<0>(total, 0, static_cast<std::uint8_t>(sdsl::bits::length(kmer_bound)));
    this->copy_values = sdsl::int_vector<0>(total, 0, static_cast<std::uint8_t>(sdsl::bits::length(value_bound)));
    size_t offset = 0;
    for (size_t i = 0; i < copies.size(); i++) {
        this->copy_offsets[i] = offset;
        for (const auto& [kmer, value] : copies[i]) {
            this->copy_kmers[offset] = kmer;
            this->copy_values[offset] = value;
            offset++;
        }
    }
    this->copy_offsets[copies.size()] = offset;
}

void Haplotypes::Subchain::set_walk_bases(double median, const std::vector<size_t>& n_bases) {
    if (n_bases.size() != this->sequences.size()) {
        throw std::invalid_argument("Haplotypes::Subchain::set_walk_bases(): N bases do not match the sequences");
    }
    this->median_walk_bases = median;
    size_t largest = (n_bases.empty() ? 0 : *std::ranges::max_element(n_bases));
    this->walk_n_bases = sdsl::int_vector<0>(n_bases.size(), 0, static_cast<std::uint8_t>(sdsl::bits::length(largest)));
    for (size_t i = 0; i < n_bases.size(); i++) {
        this->walk_n_bases[i] = n_bases[i];
    }
}

void Haplotypes::Subchain::simple_sds_load(std::istream& in, std::uint32_t version) {
    load_subchain_header(*this, in, version);

    this->kmers = sdsl::simple_sds::load_vector<kmer_type>(in);
    this->kmer_counts.simple_sds_load(in);
    this->sequences = sdsl::simple_sds::load_vector<compact_sequence_type>(in);

    if (version >= Header::COMPRESSED_VERSION) {
        this->kmers_present.simple_sds_load(in);
    } else {
        // Use the uncompressed matrix directly.
        sdsl::bit_vector matrix;
        matrix.simple_sds_load(in);
        this->kmers_present = KmerPresenceMatrix(this->sequences.size(), this->kmers.size(), std::move(matrix));
    }
    if (this->kmer_counts.size() != this->kmers.size() || this->kmers_present.get_num_sequences() != this->sequences.size() ||
        (!this->sequences.empty() && this->kmers_present.get_num_kmers() != this->kmers.size())) {
        throw sdsl::simple_sds::InvalidData("Subchain kmer presence does not match the kmers and the sequences");
    }

    if (version >= Header::COPIES_VERSION) {
        this->copy_offsets.simple_sds_load(in);
        this->copy_kmers.simple_sds_load(in);
        this->copy_values.simple_sds_load(in);
        this->median_walk_bases = sdsl::simple_sds::load_value<double>(in);
        this->walk_n_bases.simple_sds_load(in);
        if (this->has_copies()) {
            this->check_copies();
            if (this->walk_n_bases.size() != this->sequences.size()) {
                throw sdsl::simple_sds::InvalidData("Subchain walk N bases do not match the sequences");
            }
        }
    } else {
        this->copy_offsets = sdsl::int_vector<0>();
        this->copy_kmers = sdsl::int_vector<0>();
        this->copy_values = sdsl::int_vector<0>();
        this->median_walk_bases = 0.0;
        this->walk_n_bases = sdsl::int_vector<0>();
    }
}

size_t Haplotypes::Subchain::simple_sds_size() const {
    size_t result = sdsl::simple_sds::value_size<std::uint64_t>() + 2 * sdsl::simple_sds::value_size<gbwt::node_type>();
    result += sdsl::simple_sds::value_size<size_t>(); // placeholder
    result += sdsl::simple_sds::vector_size(this->kmers);
    result += this->kmer_counts.simple_sds_size();
    result += sdsl::simple_sds::vector_size(this->sequences);
    result += this->kmers_present.simple_sds_size();
    result += this->copy_offsets.simple_sds_size() + this->copy_kmers.simple_sds_size() + this->copy_values.simple_sds_size();
    result += sdsl::simple_sds::value_size<double>() + this->walk_n_bases.simple_sds_size();
    return result;
}

void Haplotypes::TopLevelChain::simple_sds_serialize(std::ostream& out) const {
    sdsl::simple_sds::serialize_value<size_t>(this->offset, out);
    sdsl::simple_sds::serialize_value<size_t>(this->job_id, out);
    sdsl::simple_sds::serialize_value<size_t>(this->placeholder, out);
    sdsl::simple_sds::serialize_string(this->contig_name, out);
    sdsl::simple_sds::serialize_value<size_t>(this->subchains.size(), out);
    for (auto& subchain : this->subchains) {
        subchain.simple_sds_serialize(out);
    }
}

void Haplotypes::TopLevelChain::simple_sds_load(std::istream& in, std::uint32_t version) {
    this->offset = sdsl::simple_sds::load_value<size_t>(in);
    this->job_id = sdsl::simple_sds::load_value<size_t>(in);
    if (version >= Header::COMPRESSED_VERSION) {
        this->placeholder = sdsl::simple_sds::load_value<size_t>(in);
    } else {
        this->placeholder = 0; // Placeholder for the default scoring model.
    }
    this->contig_name = sdsl::simple_sds::load_string(in);
    size_t subchain_count = sdsl::simple_sds::load_value<size_t>(in);
    this->subchains.resize(subchain_count);
    for (size_t i = 0; i < subchain_count; i++) {
        this->subchains[i].simple_sds_load(in, version);
    }
}

size_t Haplotypes::TopLevelChain::simple_sds_size() const {
    size_t result = 4 * sdsl::simple_sds::value_size<size_t>();
    result += sdsl::simple_sds::string_size(this->contig_name);
    for (auto& subchain : this->subchains) {
        result += subchain.simple_sds_size();
    }
    return result;
}

bool Haplotypes::has_copies() const {
    for (const TopLevelChain& chain : this->chains) {
        for (const Subchain& subchain : chain.subchains) {
            if (subchain.has_copies()) {
                return true;
            }
        }
    }
    return false;
}

void Haplotypes::simple_sds_serialize(std::ostream& out) const {
    sdsl::simple_sds::serialize_value<Header>(this->header, out);
    this->tags.simple_sds_serialize(out);
    sdsl::simple_sds::serialize_vector(this->jobs_for_paths, out);
    for (auto& chain : this->chains) {
        chain.simple_sds_serialize(out);
    }
}

void Haplotypes::serialize_to(const std::string& filename) const {
    try {
        sdsl::simple_sds::serialize_to(*this, filename);
    } catch (const std::runtime_error& e) {
        std::cerr << "error: [Haplotypes] Serialization to " << filename << " failed: " << e.what() << std::endl;
        std::exit(EXIT_FAILURE);
    }
}

void Haplotypes::simple_sds_load(std::istream& in) {
    this->header = sdsl::simple_sds::load_value<Header>(in);
    if (this->header.magic_number != Header::MAGIC_NUMBER) {
        throw sdsl::simple_sds::InvalidData("Haplotypes::simple_sds_load(): Expected magic number " + std::to_string(Header::MAGIC_NUMBER) +
            ", got " + std::to_string(this->header.magic_number));
    }
    if (this->header.version < Header::MIN_VERSION || this->header.version > Header::VERSION) {
        std::string msg = "Haplotypes::simple_sds_load(): Expected version " + std::to_string(Header::MIN_VERSION)
            + " to " + std::to_string(Header::VERSION) + ", got version " + std::to_string(this->header.version);
        throw sdsl::simple_sds::InvalidData(msg);
    }

    // Tags are present from version 6 onwards.
    if (this->header.version >= Header::VERSION_WITH_TAGS) {
        this->tags.simple_sds_load(in);
    }

    this->jobs_for_paths = sdsl::simple_sds::load_vector<size_t>(in);

    this->chains.resize(this->header.top_level_chains);
    for (auto& chain : this->chains) {
        chain.simple_sds_load(in, this->header.version);
    }

    // Update to the current version.
    this->header.version = Header::VERSION;
}

void Haplotypes::load_from(const std::string& filename) {
    try {
        sdsl::simple_sds::load_from(*this, filename);
    } catch (const std::runtime_error& e) {
        std::cerr << "error: [Haplotypes] Loading from " << filename << " failed: " << e.what() << std::endl;
        std::exit(EXIT_FAILURE);
    }
}

size_t Haplotypes::simple_sds_size() const {
    size_t result = sdsl::simple_sds::value_size<Header>();
    result += sdsl::simple_sds::vector_size(this->jobs_for_paths);
    for (auto& chain : this->chains) {
        result += chain.simple_sds_size();
    }
    return result;
}

std::vector<size_t> Haplotypes::assign_reference_paths(const gbwtgraph::GBZ& gbz, Verbosity verbosity) const {
    if (verbosity >= verbosity_basic) {
        std::cerr << "Assigning reference paths to GBWT construction jobs" << std::endl;
    }
    double start = gbwt::readTimer();

    if (this->jobs_for_paths.size() != gbz.index.metadata.paths()) {
        std::string msg = "Haplotypes::assign_reference_paths(): Haplotype information was built for "
            + std::to_string(this->jobs_for_paths.size()) + " paths, but the graph contains "
            + std::to_string(gbz.index.metadata.paths()) + " paths";
        throw std::runtime_error(msg);
    }

    // All paths are initially unassigned.
    std::vector<size_t> result (gbz.named_paths(), this->jobs());
    size_t unassigned = 0;
    for (size_t i = 0; i < gbz.named_paths(); i++) {
        gbwt::size_type path_id = gbz.graph.named_paths[i].id;
        result[i] = this->jobs_for_paths[path_id];
        if (result[i] >= this->jobs()) {
            unassigned++;
        }
    }

    if (verbosity >= verbosity_basic) {
        double seconds = gbwt::readTimer() - start;
        std::cerr << "Assigned " << (result.size() - unassigned) << " reference paths (" << unassigned << " unassigned) in " << seconds << " seconds" << std::endl;
    }
    return result;
}

void Haplotypes::set_graph_name(const gbwtgraph::GBZ& gbz) {
    gbwtgraph::GraphName name = gbz.graph_name();
    name.set_tags(this->tags);
}

//------------------------------------------------------------------------------

} // namespace vg
