#ifndef VG_RECOMBINATOR_HAPLOTYPES_HPP_INCLUDED
#define VG_RECOMBINATOR_HAPLOTYPES_HPP_INCLUDED

/** \file recombinator_haplotypes.hpp
 * Haplotype information files used in haplotype sampling.
 */

#include "gbwt_helper.hpp"
#include "gbwtgraph_helper.hpp"
#include "hash_map.hpp"

#include <functional>
#include <iostream>
#include <limits>
#include <map>
#include <optional>

namespace vg {

//------------------------------------------------------------------------------

/**
 * A compressed binary matrix with haplotype sequences as rows and k-mers as columns.
 * Set bits indicate k-mers that are present in the corresponding sequence.
 *
 * The compression assumes that the matrix consists of clusters of similar sequences.
 * We choose one sequence from each cluster as a parent and store it explicitly.
 * For the other sequences (children), we only store the symmetric difference
 * with their parent sequence. The internal representation reorders the sequences so
 * that the parent of each cluster appears first, followed by its children.
 */
class KmerPresenceMatrix {
public:
    /// Kmer classification.
    enum kmer_classification : size_t { absent = 0, heterozygous = 1, present = 2, frequent = 3, ignored = 4 };

    /// A GBWT sequence as (sequence identifier, offset in a node).
    typedef std::pair<gbwt::size_type, gbwt::size_type> sequence_type;

    /// A more space-efficient representation of `sequence_type`.
    typedef std::pair<std::uint32_t, std::uint32_t> compact_sequence_type;

    /// Default constructor that creates an empty k-mer presence matrix.
    KmerPresenceMatrix();

    /// Constructor that creates an uncompressed k-mer presence matrix
    /// by taking ownership of the given matrix. See below for the
    /// semantics of the matrix. Throws `std::runtime_error` if the
    /// dimensions do not match.
    KmerPresenceMatrix(size_t num_sequences, size_t num_kmers, sdsl::bit_vector&& matrix);

    /// Constructor from a given uncompressed matrix, where sequence `i`
    /// contains kmer `j` if and only if `matrix[i * num_kmers + j] == 1`.
    /// Throws `std::runtime_error` if the dimensions do not match.
    /// Reorders the sequences to `reordered_sequences` to match the
    /// internal representation.
    KmerPresenceMatrix(
        const std::vector<sequence_type>& sequences, std::vector<compact_sequence_type>& reordered_sequences,
        size_t num_kmers, const sdsl::bit_vector& matrix
    );

    KmerPresenceMatrix(const KmerPresenceMatrix& other) = default;
    KmerPresenceMatrix(KmerPresenceMatrix&& other) noexcept = default;
    KmerPresenceMatrix& operator=(const KmerPresenceMatrix& other) = default;
    KmerPresenceMatrix& operator=(KmerPresenceMatrix&& other) noexcept = default;

    bool operator==(const KmerPresenceMatrix& other) const;
    bool operator!=(const KmerPresenceMatrix& other) const {
        return !(*this == other);
    }

    /// Returns the size of the matrix (the number of cells in it).
    size_t size() const {
        return this->parent_rank.size() * this->num_kmers;
    }

    /// Returns `true` if the matrix is empty.
    bool empty() const {
        return (this->size() == 0);
    }

    /// Returns the number of sequences (rows) in the matrix.
    size_t get_num_sequences() const {
        return this->parent_rank.size();
    }

    /// Returns the number of kmers (columns) in the matrix.
    size_t get_num_kmers() const {
        return this->num_kmers;
    }

    /// Returns the number of clusters, which is also the number of sequences
    /// stored explicitly as parents.
    size_t get_num_parents() const {
        if (this->parent_rank.size() == 0) {
            return 0;
        }
        return this->parent(this->parent_rank.size() - 1) + 1;
    }

    /// Returns the number of present kmers in the given sequence.
    size_t get_num_present(size_t sequence) const;

    /// Returns the the total number of present kmers in the sequences.
    size_t get_total_present() const;

    /// Calls `callback(kmer_index, is_present)` for each kmer in the given sequence,
    /// ordered by their indices.
    void for_each_kmer(size_t sequence, const std::function<void(size_t, bool)>& callback) const;

    /// Set `row` to the kmer presence bits of the given sequence: kmer `i` is bit
    /// `i % 64` of word `i / 64`, and there are `ceil(get_num_kmers() / 64)` words.
    void presence_row(size_t sequence, std::vector<std::uint64_t>& row) const;

    /// Scores every sequence in the subchain. The score of a sequence is the sum of
    /// `(present : 1 : -1) * kmer.second` over `kmers`. It is reported by calling
    /// `sequence_score(sequence, score)` in an arbitrary order.
    ///
    /// NOTE: Because we reuse the score of a parent when scoring its children, the
    /// scores are often different from what we would get by scoring each sequence
    /// independently. This is due to numerical instability with floating point arithmetic.
    void score_sequences(
        const std::vector<std::pair<kmer_classification, double>>& kmers,
        const std::function<void(size_t, double)>& sequence_score, size_t threads = 1
    ) const;

    /// Scores one sequence, with the same floating point additions in the same order
    /// as `score_sequences()`, so the score is the same.
    double score_sequence(size_t sequence, const std::vector<std::pair<kmer_classification, double>>& kmers) const;

    /// The differences of the child sequences from their parents, decoded once for
    /// scoring the sequences many times. Children of the same parent with the same
    /// differences share a list, and their score is computed once.
    struct ScoringPlan {
        /// For each sequence, its list of differences, or `PARENT` for a parent.
        std::vector<std::uint32_t> list_of;

        /// For each list, the range of `differences` it takes.
        std::vector<std::pair<size_t, size_t>> lists;

        /// The kmer ids where the children differ from their parents, in increasing
        /// order within a list. A kmer the parent has is stored as `-1 - id`.
        std::vector<std::int32_t> differences;

        constexpr static std::uint32_t PARENT = std::numeric_limits<std::uint32_t>::max();
    };

    /// Returns the scoring plan of the matrix, or nothing if the plan would have more
    /// than `max_differences` differences or a kmer id does not fit in a plan entry.
    std::optional<ScoringPlan> scoring_plan(size_t max_differences) const;

    /// Scores every sequence as `score_sequences()` does, giving the same scores, with
    /// the plan of this matrix. With `threads > 1`, the parents are scored in parallel.
    void score_sequences(
        const std::vector<std::pair<kmer_classification, double>>& kmers, const ScoringPlan& plan,
        const std::function<void(size_t, double)>& sequence_score, size_t threads = 1
    ) const;

    /// Serializes the object to a stream in the Simple-SDS format.
    void simple_sds_serialize(std::ostream& out) const;

    /// Loads the object from a stream in the Simple-SDS format.
    void simple_sds_load(std::istream& in);

    /// Returns the size of the object in elements.
    size_t simple_sds_size() const;
    
private:
    size_t num_kmers;

    // The rank of the parent of each sequence in `parents`.
    sdsl::int_vector<> parent_rank;

    // Concatenated parent bitvectors for each cluster.
    sdsl::bit_vector parents;

    // Concatenated child bitvectors for each cluster.
    sdsl::sd_vector<> children;

    // Transforms the overall rank into the rank of the parent in `parents`.
    size_t parent(size_t rank) const {
        return this->parent_rank[rank];
    }

    // Transforms the overall rank into the rank in `children`, assuming that this is a child.
    size_t child_rank(size_t rank) const {
        return rank - this->parent(rank) - 1;
    }

    // The first sequence in a cluster is the parent that is stored explicitly.
    bool is_parent(size_t rank) const {
        if(rank == 0) {
            return true;
        }
        return (this->parent(rank) != this->parent(rank - 1));
    }

    // Returns the score of the parent stored from `parent_start` in `parents`.
    double parent_score(size_t parent_start, const std::vector<std::pair<kmer_classification, double>>& kmers) const;

    // Returns the scores of the parents, computed in parallel, or nothing with one thread.
    std::vector<double> parent_scores(const std::vector<std::pair<kmer_classification, double>>& kmers, size_t threads) const;

    // Returns `score` plus the score changes of the kmers in which the child sequence
    // differs from its parent, which is stored from `parent_start` in `parents`.
    double add_child_differences(
        size_t rank, size_t parent_start, double score, const std::vector<std::pair<kmer_classification, double>>& kmers
    ) const;

    // An iterator over all kmers in a sequence.
    // If the sequence is a parent, `child_iter` is at the end and never matches.
    struct Iterator {
        const KmerPresenceMatrix& matrix;
        size_t parent_start;
        size_t child_start;
        sdsl::sd_vector<>::one_iterator child_iter;
        size_t kmer_id;
        bool is_present;

        Iterator(const KmerPresenceMatrix& matrix, size_t sequence);

        void operator++() {
            this->kmer_id++;
            this->update_is_present();
        }

        bool end() const {
            return (this->kmer_id >= this->matrix.num_kmers);
        }

    private:
        void update_is_present();
    };

    // An iterator over flipped bits in a child sequence.
    struct ChildIterator {
        const KmerPresenceMatrix& matrix;
        size_t start;
        sdsl::sd_vector<>::one_iterator iter;

        ChildIterator(const KmerPresenceMatrix& matrix, size_t rank);

        void operator++() {
            ++this->iter;
        }

        size_t kmer_id() const {
            return this->iter->second - this->start;
        }

        bool end() const {
            return (this->iter == this->matrix.children.one_end() || this->iter->second >= this->start + this->matrix.num_kmers);
        }
    };
};

//------------------------------------------------------------------------------

// FIXME: version 7: each top-level chain should know the default scoring model for that chain

/**
 * A representation of the haplotypes in a graph.
 *
 * The graph is partitioned into top-level chains, which are further partitioned
 * into subchains. Each subchain contains a set of kmers and a collection of
 * sequences. Each sequence is defined by a bitvector marking the kmers that are
 * present.
 *
 * By default, the kmers are minimizers with a single occurrence in the graph.
 * The requirement is that each kmer is specific to a single subchain and does
 * not occur anywhere else in either orientation. (If no haplotype crosses a
 * snarl, that snarl is broken into a suffix and a prefix, and those subchains
 * may share kmers.)
 *
 * An index built with subchain kmers instead uses the minimizers whose every
 * occurrence in the graph is on a node that the haplotypes crossing the subchain
 * visit. Such a kmer may occur more than once in a haplotype, and the subchain
 * stores the number of copies of each kmer in each sequence.
 *
 * NOTE: This assumes that the top-level chains are linear, not cyclical.
 *
 * Versions:
 *
 * * Version 8: Subchains store the number of copies of each kmer in each
 *   sequence, the median bases of the walks of the sequences through the
 *   subchain, and the N bases of each walk. In an index built without subchain
 *   kmers, the copies and the N bases are empty and the median is 0. Versions 5
 *   to 7 can still be read.
 *
 * * Version 7: Work in progress.
 *   Compressed kmer presence matrices, with faster haplotype scoring by
 *   taking advantage of the compression.
 *   Versions 5 and 6 can still be read.
 *
 * * Version 6: Tags for storing metadata, such as graph names. Version 5 can
 *   still be read.
 *
 * * Version 5: Every path in the graph is assigned to a construction job.
 *   This allows including reference paths that do not visit any snarls in the
 *   sampled graph. Earlier versions cannot be used anymore.
 *
 * * Version 4: Subchains can have fragmented haplotypes instead of a single
 *   GBWT sequence always crossing from start to end. Versions 1 to 3 can still
 *   be read.
 *
 * * Version 3: Subchains use smaller integers when possible. Versions 1 and 2
 *   can still be read.
 *
 * * Version 2: Top-level chains include a contig name. Version 1 can still be
 *   read.
 *
 * * Version 1: Initial version.
 */
class Haplotypes {
public:
    /// Default target length of a subchain.
    constexpr static size_t SUBCHAIN_LENGTH = 10000;

    /// Block size (in kmers) for reading KFF files.
    constexpr static size_t KFF_BLOCK_SIZE = 1000000;

    /// The amount of progress information that should be printed to stderr.
    enum Verbosity : size_t {
        /// No progress information.
        verbosity_silent = 0,

        /// Basic information.
        verbosity_basic = 1,

        /// Basic information and detailed statistics.
        verbosity_detailed = 2,

        /// Basic information, detailed statistics, and debug information.
        verbosity_debug = 3,

        /// Hidden level; potentially tens of thousands of lines of debugging information.
        verbosity_extra_debug = 4
    };

    /// Header of the serialized file.
    struct Header {
        constexpr static std::uint32_t MAGIC_NUMBER = 0x4C504148; // "HAPL"
        constexpr static std::uint32_t VERSION = 8;
        constexpr static std::uint32_t COPIES_VERSION = 8;
        constexpr static std::uint32_t COMPRESSED_VERSION = 7;
        constexpr static std::uint32_t VERSION_WITH_TAGS = 6;
        constexpr static std::uint32_t MIN_VERSION = 5;
        constexpr static std::uint64_t DEFAULT_K = 29;

        /// A magic number that identifies the file.
        std::uint32_t magic_number = MAGIC_NUMBER;

        /// Version of the file.
        std::uint32_t version = VERSION;

        /// Number of top-level chains in the graph.
        std::uint64_t top_level_chains = 0;

        /// Number of GBWT construction jobs for the chains.
        std::uint64_t construction_jobs = 0;

        /// Total number of subchains in all chains.
        std::uint64_t total_subchains = 0;

        /// Total number of kmers in all subchains.
        std::uint64_t total_kmers = 0;

        /// Length of the kmers.
        std::uint64_t k = DEFAULT_K;
    };

    /// A GBWT sequence as (sequence identifier, offset in a node).
    typedef KmerPresenceMatrix::sequence_type sequence_type;

    /// A more space-efficient representation of `sequence_type`.
    typedef KmerPresenceMatrix::compact_sequence_type compact_sequence_type;

    /// Representation of a subchain.
    /// The subchain contains `num_sequences()` haplotype sequences and `num_kmers()` kmers.
    struct Subchain {
        /// Subchain types.
        enum subchain_t : std::uint64_t {
            /// Normal subchain with two boundary nodes.
            normal = 0,

            /// A prefix with only an end node.
            prefix = 1,

            /// A suffix with only a start node.
            suffix = 2,

            /// A full haplotype with no boundary nodes.
            full_haplotype = 3
        };

        /// An encoded kmer.
        typedef gbwtgraph::Key64::value_type kmer_type;

        /// The type of this subchain.
        subchain_t type;

        /// Boundary nodes, or `gbwt::ENDMARKER` if not present.
        gbwt::node_type start, end;

        /// Placeholder for a scoring model override.
        size_t placeholder;

        /// A vector of distinct kmers. For each kmer, list the kmer itself and the number
        /// of sequences it appears in.
        std::vector<kmer_type> kmers;

        /// Number of sequences each kmer appears in.
        sdsl::int_vector<0> kmer_counts;

        /// Sequences as (GBWT sequence id, offset in the relevant node).
        std::vector<compact_sequence_type> sequences;

        /// A matrix indicating which kmers are present in which sequences.
        KmerPresenceMatrix kmers_present;

        /// The kmers with more than one copy in a sequence, as (kmer id, copies) ordered
        /// by kmer id. A present kmer that is not listed has one copy.
        typedef std::vector<std::pair<std::uint32_t, std::uint32_t>> kmer_copies_type;

        /// The number of copies of the kmers that occur more than once in a sequence,
        /// in an index built with subchain kmers; empty otherwise. For sequence `i`,
        /// entries `copy_offsets[i]` to `copy_offsets[i + 1] - 1` of `copy_kmers`
        /// (kmer ids in increasing order) and `copy_values` (numbers of copies, at most
        /// `MAX_COPIES`) list those kmers. A present kmer that is not listed has one copy.
        sdsl::int_vector<0> copy_offsets = sdsl::int_vector<0>();
        sdsl::int_vector<0> copy_kmers = sdsl::int_vector<0>();
        sdsl::int_vector<0> copy_values = sdsl::int_vector<0>();

        /// The largest number of copies of a kmer that is stored.
        constexpr static size_t MAX_COPIES = 5;

        /// The median bases over the walks of the sequences through the subchain
        /// (`SubchainWalk`), where the bases of a walk are those of the distinct nodes it
        /// visits, boundary nodes included. Set when the subchain has copies, and 0 otherwise.
        double median_walk_bases = 0.0;

        /// For each sequence, the N bases in its walk through the subchain. Set when the
        /// subchain has copies, and empty otherwise.
        sdsl::int_vector<0> walk_n_bases = sdsl::int_vector<0>();

        /// Return `true` if the subchain stores the number of copies of its kmers.
        bool has_copies() const { return !this->copy_offsets.empty(); }

        /// Set the median bases of the walks and the N bases of each walk, in the order
        /// of the sequences. Throws `std::invalid_argument` unless there are N bases for
        /// each sequence.
        void set_walk_bases(double median, const std::vector<size_t>& n_bases);

        /// Throw `sdsl::simple_sds::InvalidData` unless the copies match the subchain:
        /// the offsets do not decrease, each sequence lists kmer ids of the subchain in
        /// increasing order, and each number of copies is from 2 to `MAX_COPIES`.
        void check_copies() const;

        /// Set the copies of the kmers in each sequence. The values are stored as given,
        /// in fields wide enough for them and for the kmers of the subchain, and they
        /// are not checked (see `check_copies()`).
        void set_copies(const std::vector<kmer_copies_type>& copies);

        /// Return (kmer id, copies) for each kmer with more than one copy in the given
        /// sequence, ordered by kmer id.
        kmer_copies_type get_copies(size_t sequence) const {
            kmer_copies_type result;
            if (!this->has_copies()) {
                return result;
            }
            for (size_t i = this->copy_offsets[sequence]; i < this->copy_offsets[sequence + 1]; i++) {
                result.emplace_back(this->copy_kmers[i], this->copy_values[i]);
            }
            return result;
        }

        /// Calls `callback(kmer_id, is_present)` for each kmer in the given sequence,
        /// ordered by their indices.
        void for_each_kmer(size_t sequence, const std::function<void(size_t, bool)>& callback) const {
            this->kmers_present.for_each_kmer(sequence, callback);
        }

        /// Set `row` to the kmer presence bits of the given sequence: kmer `i` is
        /// bit `i % 64` of word `i / 64`.
        void presence_row(size_t sequence, std::vector<std::uint64_t>& row) const {
            this->kmers_present.presence_row(sequence, row);
        }

        /// Scores every sequence in the subchain. The score of a sequence is the sum of
        /// `(present : 1 : -1) * kmer.second` over `kmers`. It is reported by calling
        /// `sequence_score(sequence, score)` in an arbitrary order.
        void score_sequences(
            const std::vector<std::pair<KmerPresenceMatrix::kmer_classification, double>>& kmers,
            const std::function<void(size_t, double)>& haplotype_score, size_t threads = 1
        ) const {
            this->kmers_present.score_sequences(kmers, haplotype_score, threads);
        }

        /// Returns the scoring plan of the kmer presence matrix, or nothing if it is too large.
        std::optional<KmerPresenceMatrix::ScoringPlan> scoring_plan(size_t max_differences) const {
            return this->kmers_present.scoring_plan(max_differences);
        }

        /// Scores every sequence in the subchain with the scoring plan of the subchain,
        /// giving the scores `score_sequences()` gives.
        void score_sequences(
            const std::vector<std::pair<KmerPresenceMatrix::kmer_classification, double>>& kmers,
            const KmerPresenceMatrix::ScoringPlan& plan,
            const std::function<void(size_t, double)>& haplotype_score, size_t threads = 1
        ) const {
            this->kmers_present.score_sequences(kmers, plan, haplotype_score, threads);
        }

        /// Scores one sequence in the subchain, giving the score `score_sequences()` gives.
        double score_sequence(
            size_t sequence, const std::vector<std::pair<KmerPresenceMatrix::kmer_classification, double>>& kmers
        ) const {
            return this->kmers_present.score_sequence(sequence, kmers);
        }

        /// Returns the number of haplotype sequences in the subchain.
        size_t num_sequences() const { return this->sequences.size(); }

        /// Returns the number of kmers in the subchain.
        size_t num_kmers() const { return this->kmers.size(); }

        /// Returns the number of kmers present in the given sequence.
        size_t num_present(size_t i) const {
            return this->kmers_present.get_num_present(i);
        }

        /// Returns the size of the kmer presence matrix.
        size_t total_kmers() const { return this->kmers_present.size(); }

        /// Returns the total number of kmers present in the sequences.
        size_t total_present() const {
            return this->kmers_present.get_total_present();
        }

        /// Returns the start node as a GBWTGraph handle.
        handle_t start_handle() const { return gbwtgraph::GBWTGraph::node_to_handle(this->start); }

        /// Returns the end node as a GBWTGraph handle.
        handle_t end_handle() const { return gbwtgraph::GBWTGraph::node_to_handle(this->end); }

        /// Returns `true` if the subchain has a start node.
        bool has_start() const { return (this->type == normal || this->type == suffix); }

        /// Returns `true` if the subchain has an end node.
        bool has_end() const { return (this->type == normal || this->type == prefix); }

        /// Returns a string representation of the type and the boundary nodes.
        std::string to_string() const;

        /// Returns (sequence identifier, offset in a node) for the given sequence.
        sequence_type get_sequence(size_t i) const {
            return { this->sequences[i].first, this->sequences[i].second };
        }

        /// Returns the distance from the last base of `start` to the first base of
        /// `end` over the given sequence. Returns 0 if the subchain is not normal or
        /// if the sequence does not exist.
        size_t distance(const gbwtgraph::GBZ& gbz, size_t i) const;

        /// Returns an estimate of the badness of the subchain.
        /// The ideal value is 0.0, and higher values indicate worse subchains.
        /// The estimate is based on the following factors:
        /// * Length of the subchain.
        /// * Number of haplotypes relative to the expected number.
        /// * Information content of the kmers (disabled).
        double badness(const gbwtgraph::GBZ& gbz) const;

        /// Serializes the object to a stream in the Simple-SDS format.
        void simple_sds_serialize(std::ostream& out) const;

        /// Loads the object from a stream in the Simple-SDS format.
        /// As there is no header, the expected version must be provided.
        void simple_sds_load(std::istream& in, std::uint32_t version = Header::VERSION);

        /// Returns the size of the object in elements.
        size_t simple_sds_size() const;
    };

    /// Representation of a top-level chain.
    struct TopLevelChain {
        /// Offset in the child list of the root snarl.
        size_t offset;

        /// GBWT construction job for this chain.
        size_t job_id;

        /// Placeholder for the default scoring model.
        size_t placeholder;

        /// Contig name corresponding to the chain.
        std::string contig_name;

        /// Subchains in the order they appear in.
        std::vector<Subchain> subchains;

        /// Returns `true` if the chain is one subchain of full haplotypes, as a chain
        /// without snarls is.
        bool has_full_haplotypes() const {
            return this->subchains.size() == 1 && this->subchains.front().type == Subchain::full_haplotype;
        }

        /// Serializes the object to a stream in the Simple-SDS format.
        void simple_sds_serialize(std::ostream& out) const;

        /// Loads the object from a stream in the Simple-SDS format.
        /// As there is no header, the expected version must be provided.
        void simple_sds_load(std::istream& in, std::uint32_t version = Header::VERSION);

        /// Returns the size of the object in elements.
        size_t simple_sds_size() const;
    };

    /// Returns the number of weakly connected components.
    size_t components() const { return this->header.top_level_chains; }

    /// Returns the number of GBWT construction jobs.
    size_t jobs() const { return this->header.construction_jobs; }

    /// Returns the length of the kmers.
    size_t k() const { return this->header.k; }

    /// Returns the number of kmers in the subchains.
    size_t kmers() const { return this->header.total_kmers; }

    Header header;

    // Tags for storing metadata, such as graph names.
    gbwt::Tags tags;

    // Job ids for each path in the GBWTGraph, or `jobs()` if the path is empty.
    std::vector<size_t> jobs_for_paths;

    std::vector<TopLevelChain> chains;

    /**
      * Returns a mapping from kmers to their counts in the given KFF file.
      * The counts include both the kmer and the reverse complement.
      *
      * Reads the KFF file using OpenMP threads. Exits with `std::exit()` if
      * the file cannot be opened and throws `std::runtime_error` if the kmer
      * counts cannot be used.
     */
    hash_map<Subchain::kmer_type, size_t> kmer_counts(const std::string& kff_file, Verbosity verbosity) const;

    /**
      * As `kmer_counts()`, but with the kmers of `extra` as well, in one pass over the
      * KFF file. Each count is the one `kmer_counts()` of this object would give for a
      * kmer of this object, and the one `extra.kmer_counts()` would give for the other
      * kmers. Sets `histogram` to the number of kmers of this object with each count
      * above 1.
     */
    hash_map<Subchain::kmer_type, size_t> kmer_counts(
        const std::string& kff_file, Verbosity verbosity, const Haplotypes& extra, std::map<size_t, size_t>& histogram
    ) const;

    /// Returns `true` if a subchain stores kmer copies, which an index built with
    /// subchain kmers does.
    bool has_copies() const;

    /// Serializes the object to a stream in the Simple-SDS format.
    /// I/O errors can be detected by checking the stream state.
    void simple_sds_serialize(std::ostream& out) const;

    /// Serializes the object to a file in the Simple-SDS format.
    /// Prints an error message and exits the program on failure.
    void serialize_to(const std::string& filename) const;

    /// Loads the object from a stream in the Simple-SDS format.
    /// I/O errors can be detected by checking the stream state.
    /// Throws `sdsl::simple_sds::InvalidData` if data is unacceptable.
    void simple_sds_load(std::istream& in);

    /// Loads the object from a file in the Simple-SDS format.
    /// Prints an error message and exits the program on failure.
    void load_from(const std::string& filename);

    /// Returns the size of the object in elements.
    size_t simple_sds_size() const;

    /**
     * Assigns each reference and generic path in the graph to a GBWT construction job.
     *
     * For each path handle from 0 to gbz.named_paths() - 1, we assign the path to
     * the given construction job, or jobs() if the path is empty.
     */
    std::vector<size_t> assign_reference_paths(const gbwtgraph::GBZ& gbz, Verbosity verbosity) const;

    /**
     * Sets graph name (pggname) information based on the given GBZ graph.
     */
    void set_graph_name(const gbwtgraph::GBZ& gbz);

    /**
     * Returns the graph name (pggname) information stored in the tags.
     */
    gbwtgraph::GraphName graph_name() const { return gbwtgraph::GraphName(this->tags); }
};

//------------------------------------------------------------------------------

} // namespace vg

#endif // VG_RECOMBINATOR_HAPLOTYPES_HPP_INCLUDED
