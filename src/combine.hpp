#ifndef VG_COMBINE_HPP_INCLUDED
#define VG_COMBINE_HPP_INCLUDED

/** \file combine.hpp
 *
 * Combining graphs whose paths are pieces of the same paths, told apart by
 * subrange, and merging the pieces back into whole paths.
 *
 * Path: a whole path, which the inputs hold in pieces; the pieces of one path share
 *       its sense, sample, locus and haplotype, and its phase block unless the phase
 *       block is read as a start offset.
 * Piece: one path stored in one graph, holding part or all of a path.
 * Base path: the whole contig a reference path is a piece of.
 * Chunk: an input graph, plus where its one reference path lies on the base path.
 * Anchor: a DNA segment shared by all haplotypes in the graph, where neighbouring chunks are cut apart.
 * Seam: where two neighbouring chunks are joined, after their overlap is trimmed off.
 * Seam nodes: at a seam, the last node of each path's piece in the left chunk, and its first node in the right chunk after trimming.
 * Run: pieces of one path that follow each other with no gap between them; each run is merged into one path.
 */

#include <map>
#include <memory>
#include <optional>
#include <set>
#include <stdexcept>
#include <string>
#include <tuple>
#include <utility>
#include <vector>

#include "handle.hpp"
#include "log.hpp"
#include "types.hpp"

namespace vg {

/// How overlap between the inputs is resolved.
enum class SeamPolicy {
    RENUMBER,    ///< Inputs don't overlap; node IDs are shifted to avoid collisions.
    SHARED_IDS,  ///< Nodes with the same ID are the same node.
    COORD_TRIM   ///< Each path's overlap with the input to its left is trimmed off.
};

/// Thrown when GraphCombiner's inputs cannot be combined.
class CombineError : public std::runtime_error {
public:
    using std::runtime_error::runtime_error;
};

/// An input's reference path is missing, ambiguous, or cannot be trimmed at.
class ReferencePathError : public CombineError {
public:
    using CombineError::CombineError;
};

/// Neighbouring chunks of a base path do not fit together where they meet.
class ChunkOverlapError : public CombineError {
public:
    using CombineError::CombineError;
};

/// Inputs contradict each other, or one input contradicts itself.
class InputConflictError : public CombineError {
public:
    using CombineError::CombineError;
};

/// Pieces of one path cannot be merged into a single path.
class PieceMergeError : public CombineError {
public:
    using CombineError::CombineError;
};

/// A path's subrange claims a different end than its sequence gives it.
class PathLengthMismatchError : public CombineError {
public:
    using CombineError::CombineError;
};

/// The anchors given for a haplotype do not fit a chunk, or a haplotype has none given.
class AnchorError : public CombineError {
public:
    using CombineError::CombineError;
};

/// Combine chunked graphs into a whole graph.
class GraphCombiner {
public:
    /// A graph to combine.
    struct Input {
        std::string name;  ///< Identifies the graph in error messages, usually the original filename.
        std::unique_ptr<MutablePathDeletableHandleGraph> graph;  ///< The graph itself.
    };

    /// Make a combiner.
    /// @param seam_policy How overlap between the inputs is resolved.
    /// @param fuse Whether to fuse the seam nodes.
    /// @param phase_block_is_offset Whether a path's phase block is read as its start offset.
    /// @param log_context Prefix for progress messages.
    GraphCombiner(SeamPolicy seam_policy, bool fuse, bool phase_block_is_offset,
                  const std::string& log_context);

    /// The position of an anchor in one haplotype, in the haplotype's own coordinates.
    struct Anchor {
        std::string contig;            ///< The contig, matched against a path's locus.
        handlegraph::offset_t start;   ///< 0-based start.
        handlegraph::offset_t end;     ///< End, exclusive.
    };

    /// Each haplotype's anchors in file order, by "sample.haplotype", or just "sample" for a path with no haplotype number.
    using AnchorTable = std::map<std::string, std::vector<Anchor>>;

    /// Set the list of anchors for each haplotype, where its paths are cut before trimming overlap.
    void set_anchors(AnchorTable anchors);

    /// Set lenient mode: paths need not all cross a seam at the same node.
    void set_lenient(bool lenient);

    /// Combine the input graphs into one, which is empty if there are none, or throw a
    /// CombineError if they cannot be combined.
    std::unique_ptr<MutablePathDeletableHandleGraph> combine(std::vector<Input>&& inputs);

protected:
    /// Identity of a base path: sample, locus, haplotype.
    using BasePathKey = std::tuple<std::string, std::string, size_t>;

    /// A path's identity as a comparable tuple: sense, sample, locus, haplotype, phase block.
    using PathKey = std::tuple<handlegraph::PathSense, std::string, std::string,
                               size_t, size_t>;

    /// Metadata about a chunk's reference path.
    struct ReferenceDescription {
        std::string path_name;                   ///< Name of the chunk's reference path, such as GRCh38#0#chr1[100-200].
        BasePathKey base_path_key;               ///< The base path that the reference path is a piece of.
        handle_t start_handle;                   ///< First node of the reference path, in the chunk's graph.
        handle_t end_handle;                     ///< Last node of the reference path, in the chunk's graph.
        handlegraph::offset_t start_offset = 0;  ///< Where the reference path starts on the base path.
        handlegraph::offset_t end_offset = 0;    ///< Where the reference path ends on the base path.
    };

    /// For SeamPolicy::COORD_TRIM: an input, plus a description of its reference path.
    struct Chunk : Input {
        ReferenceDescription ref;
    };

    /// Build a path's PathKey.
    PathKey path_key(const PathHandleGraph& graph, const path_handle_t& path) const;

    /// Return where a piece starts on its path.
    handlegraph::offset_t piece_start_offset(const handlegraph::subrange_t& subrange,
                                            size_t phase_block) const;
    /// Increase the graph's node IDs so that they all come after the node IDs already in the graph combined so far. Return the amount added.
    static int64_t shift_ids_above(MutableHandleGraph* graph, int64_t above);
    /// Read up to `length` bp off the front of a path.
    static std::string path_prefix(const PathHandleGraph& graph, const path_handle_t& path,
                                   size_t length);
    /// Read up to `length` bp off the back of a path.
    static std::string path_suffix(const PathHandleGraph& graph, const path_handle_t& path,
                                   size_t length);

    /// Ensure each path's subrange length matches its actual sequence length, and reject a circular path that is part of a longer path.
    void validate_input(const Input& input) const;
    /// Ensure chunks can be trimmed and joined end to end.
    /// The chunks must already be grouped by base path and sorted by start offset.
    void validate_chunks(const std::vector<Chunk>& chunks) const;

    /// Ensure the overlap between two neighbouring chunks can be cut off the right chunk without changing any path's sequence.
    void check_overlap_between_chunks(const Chunk& left, const Chunk& right) const;
    /// Ensure one path's overlap can be cut off the right chunk without changing its sequence.
    void check_path_overlap(const Chunk& left, const Chunk& right, const path_handle_t& p,
                            const std::vector<path_handle_t>& pieces) const;

    /// Return every piece of each path.
    std::map<PathKey, std::vector<path_handle_t>> pieces_by_path(const PathHandleGraph& graph) const;

    /// Return each path's piece that ends last.
    std::map<PathKey, path_handle_t> last_pieces(const Chunk& chunk) const;
    /// Return the handle of each named path in the graph combined so far, leaving out paths that are empty.
    std::map<PathKey, path_handle_t> find_paths_in_dest(const std::map<PathKey, std::string>& names) const;

    /// For SeamPolicy::COORD_TRIM: join the chunks end to end along their base paths, cutting off each chunk's overlap with the one before it.
    void combine_chunks(std::vector<Input>& inputs);
    /// Describe the chunk's reference path. The chunk must hold exactly one non-empty reference path
    /// that visits its first and last nodes forward.
    ReferenceDescription describe_reference(const Input& input) const;
    /// Group each base path's chunks together and sort them by start position.
    void sort_by_base_path_offset(std::vector<Chunk>& chunks);

    /// Trim the sequence outside the anchors off both ends of the haplotype and reference paths.
    void clip_to_anchors(Chunk& chunk, bool is_first, bool is_last) const;

    /// Calculate the sequence length outside the anchors at the front and back of each haplotype and reference path.
    std::pair<std::map<path_handle_t, int64_t>, std::map<path_handle_t, int64_t>>
    calculate_anchor_clips(const Chunk& chunk, bool is_first, bool is_last) const;

    /// The locations to divide each node at.
    using NodeCuts = std::map<handlegraph::nid_t, std::set<size_t>>;

    /// Find where to divide nodes so that each path can be cut at its given offsets between nodes, not inside one.
    static NodeCuts find_cuts(const PathHandleGraph& graph,
                              const std::vector<std::pair<path_handle_t, size_t>>& path_offsets);

    /// Divide each node at all of its cuts.
    static void divide_nodes(MutableHandleGraph& graph, const NodeCuts& cuts);

    /// Calculate the overlap of each path that crosses the seam.
    std::map<path_handle_t, int64_t> path_overlaps(const Chunk& chunk, const std::map<PathKey, path_handle_t>& left_pieces) const;

    /// Trim the steps and nodes in the overlap at the front and back of each path, without changing the path's coordinates.
    /// Every path in `back` must also be in `front`. A path left with nothing is destroyed and removed from `front`.
    static void trim_overlap(Chunk& chunk, std::map<path_handle_t, int64_t>& front,
                             const std::map<path_handle_t, int64_t>& back = {});

    /// Divide nodes where each path's overlap at its start ends, and where its overlap at its end begins.
    static void cut_at_overlap_ends(Chunk& chunk, const std::map<path_handle_t, int64_t>& front,
                                    const std::map<path_handle_t, int64_t>& back = {});

    /// Unless lenient, check that all paths cross the seam between this chunk and the previous one at the same node.
    void check_strict_seam(const Chunk& chunk, const std::map<PathKey, path_handle_t>& left_pieces,
                           const std::string& left_name,
                           const std::map<path_handle_t, int64_t>& overlaps) const;

    /// For the last base of a path's overlap, find its position in the graph.
    static std::optional<pos_t> overlap_end_position(const PathHandleGraph& graph, const path_handle_t& path,
                                                     size_t overlap);

    /// Remove each path's steps in its overlap at either end, and return the IDs of the nodes those steps visited.
    static std::set<handlegraph::nid_t> pop_overlap(Chunk& chunk, std::map<path_handle_t, int64_t>& front,
                                                    const std::map<path_handle_t, int64_t>& back = {});

    /// Destroy each of `nodes` that no path visits any more.
    /// A node that no path ever visited has no coordinates, so it cannot be told to lie in the overlap and is kept.
    static void destroy_unvisited(Chunk& chunk, const std::set<handlegraph::nid_t>& nodes);

    /// Return whether the seam can be joined by fusing its two seam nodes without changing any path's sequence or dropping an edge.
    bool decide_fusing(const Chunk& chunk, const std::map<PathKey, path_handle_t>& left_pieces,
                       const std::vector<path_handle_t>& crossing_paths) const;

    /// Shift each path's start forward by `front` bp and its end back by `back` bp, and return the paths' new handles.
    std::vector<path_handle_t> shift_coordinates(Chunk& chunk, const std::map<path_handle_t, int64_t>& front,
                                                 const std::map<path_handle_t, int64_t>& back = {}) const;

    /// Return where a piece ends on its path.
    handlegraph::offset_t piece_end_offset(const PathHandleGraph& graph, const path_handle_t& path) const;

    /// Ensure no path has two pieces that cross the seam.
    void check_one_piece_crosses(const Chunk& chunk, const std::map<path_handle_t, int64_t>& overlaps) const;

    /// Copy the input into the graph combined so far, and free its graph.
    void ingest(Input& input);
    /// Copy the input's nodes and edges into the graph combined so far, treating nodes with the same ID as one node,
    /// which must have the same sequence.
    void share_nodes_by_id(Input& input);
    /// Copy the input's paths into the graph combined so far, which must not already hold a path of the same name.
    void copy_paths_checked(Input& input);

    /// Join the chunk onto its base path at the seam.
    void connect_seam(const std::map<PathKey, path_handle_t>& left_pieces,
                      const std::vector<std::string>& crossing_path_names, bool fusing);

    /// Merge each path's pieces into one path per run.
    void merge_pieces();

    /// Split one path's pieces into runs, each sorted by start.
    std::vector<std::vector<path_handle_t>> split_into_runs(const PathKey& key, std::vector<path_handle_t> pieces) const;

    /// Merge the run's pieces into one path.
    void merge_run(const PathKey& key, const std::vector<path_handle_t>& run);

    /// Return the merged subrange of the run's pieces.
    handlegraph::subrange_t merged_subrange(const std::vector<path_handle_t>& run) const;

    /// Return the run's steps joined end to end, deduplicating the steps where neighbouring pieces overlap.
    std::vector<handle_t> join_steps(const std::vector<path_handle_t>& run) const;
    /// Return how many steps one piece overlaps the next.
    static size_t repeated_steps(const std::vector<handle_t>& previous, const std::vector<handle_t>& next);

    SeamPolicy seam_policy;      ///< The mode for resolving overlap between the inputs.
    bool fuse;                   ///< Whether to fuse the seam nodes.
    bool phase_block_is_offset;  ///< Whether a path's phase block is read as its start offset.
    Logger logger;               ///< Reports progress.
    bool lenient = false;        ///< Skip the strict seam checks.
    std::optional<AnchorTable> anchors;  ///< Where to cut each haplotype before trimming overlap; empty when not cutting at anchors.

    std::unique_ptr<MutablePathDeletableHandleGraph> dest;  ///< The graph combined so far.
    int64_t max_node_id = 0;     ///< Largest node ID used in the graph combined so far.
    std::map<BasePathKey, std::map<PathKey, path_handle_t>> last_pieces_by_base_path;  ///< For each base path, the last piece of each path in the latest chunk joined onto it.
};

}

#endif
