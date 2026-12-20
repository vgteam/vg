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

    /// A stretch of one haplotype's contig, in the haplotype's own coordinates, where neighbouring chunks are cut apart.
    struct Anchor {
        std::string contig;            ///< The contig, matched against a path's locus.
        handlegraph::offset_t start;   ///< 0-based start.
        handlegraph::offset_t end;     ///< End, exclusive.
    };

    /// Each haplotype's anchors in file order, by "sample.haplotype", or just "sample" for a path with no haplotype number.
    using AnchorTable = std::map<std::string, std::vector<Anchor>>;

    /// Before trimming overlap, cut each chunk's paths at their anchors: drop the start anchor and everything
    /// before it, and everything after the end anchor. A base path's first chunk keeps its start, and its last
    /// chunk keeps its end. Only used with SeamPolicy::COORD_TRIM.
    void set_anchors(AnchorTable anchors);

    /// Trim each path by its own overlap, without requiring all paths to cross a seam at one point.
    /// Only used with SeamPolicy::COORD_TRIM.
    void set_lenient(bool lenient);

    /// Combine the input graphs into one, which is empty if there are none, or throw a
    /// CombineError if they cannot be combined.
    std::unique_ptr<MutablePathDeletableHandleGraph> combine(std::vector<Input>&& inputs);

protected:
    /// Identity of a base path: sample, locus, haplotype.
    using BasePathKey = std::tuple<std::string, std::string, size_t>;

    /// A path's identity as a comparable tuple: sense, sample, locus, haplotype, phase block.
    using GroupKey = std::tuple<handlegraph::PathSense, std::string, std::string,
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

    /// Build a path's GroupKey.
    GroupKey group_key_of(const PathHandleGraph& graph, const path_handle_t& path) const;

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
    std::map<GroupKey, std::vector<path_handle_t>> pieces_by_path(const PathHandleGraph& graph) const;

    /// Return each path's piece that ends last.
    std::map<GroupKey, path_handle_t> last_pieces(const Chunk& chunk) const;
    /// Return the handle of each named path in the graph combined so far, leaving out paths that are empty.
    std::map<GroupKey, path_handle_t> find_paths_in_dest(const std::map<GroupKey, std::string>& names) const;

    /// For SeamPolicy::COORD_TRIM: join the chunks end to end along their base paths, cutting off each chunk's overlap with the one before it.
    void combine_chunks(std::vector<Input>& inputs);
    /// Describe the chunk's reference path. The chunk must hold exactly one non-empty reference path
    /// that visits its first and last nodes forward.
    ReferenceDescription describe_reference(const Input& input) const;
    /// Group each base path's chunks together and sort them by start position.
    void sort_by_base_path_offset(std::vector<Chunk>& chunks);

    /// How much one path loses off each end when it is cut at its anchors.
    struct PathClip {
        path_handle_t path;  ///< The path.
        size_t front = 0;    ///< bp off the front: the start anchor and everything before it.
        size_t back = 0;     ///< bp off the back: everything after the end anchor.
    };

    /// Return the key a path's anchors are listed under in the AnchorTable.
    static std::string anchor_key(const PathHandleGraph& graph, const path_handle_t& path);

    /// Cut `chunk`'s reference and haplotype paths at their anchors, as set_anchors() describes.
    /// `is_first` and `is_last` say whether the chunk starts or ends its base path.
    void clip_to_anchors(Chunk& chunk, bool is_first, bool is_last) const;

    /// Work out how much each path of `chunk` loses at its anchors. In each haplotype, the anchors that fall in
    /// the chunk, in file order, give the start anchor and then the end anchor.
    /// Throws AnchorError if a haplotype has no anchors listed, an anchor sticks out of its path,
    /// or a haplotype has a different number of anchors in the chunk than it is cut at.
    std::vector<PathClip> plan_anchor_clips(const Chunk& chunk, bool is_first, bool is_last) const;

    /// Divide nodes so that each clip ends on a node boundary.
    static void divide_at_clips(Chunk& chunk, const std::vector<PathClip>& clips);

    /// Remove each clip from its path and rename the path to its new coordinates. A path left with nothing
    /// is destroyed; throws AnchorError if it is the reference path.
    void apply_clips(Chunk& chunk, const std::vector<PathClip>& clips) const;

    /// Calculate the overlap of each path that crosses the seam.
    std::map<path_handle_t, int64_t> path_overlaps(const Chunk& chunk, const std::map<GroupKey, path_handle_t>& left_pieces) const;

    /// Cut each path's overlap off the front of the chunk.
    static void trim_overlap(Chunk& chunk, std::map<path_handle_t, int64_t>& overlaps);

    /// Divide nodes where each path's overlap ends.
    static void cut_at_overlap_ends(Chunk& chunk, const std::map<path_handle_t, int64_t>& overlaps);

    /// Unless lenient, throw ChunkOverlapError if the paths crossing the seam do not all cross it at one point:
    /// - no path with a piece in the chunk to the left may leave a gap after it;
    /// - every overlap must be the same;
    /// - every path must end on the reference path's last node in the chunk to the left, and no path may go on past that node;
    /// - when the overlap is above 0, every path must start on the same node in `chunk`, in the same orientation,
    ///   which no other path visits, and its overlap must end at the same position.
    void check_strict_seam(const Chunk& chunk, const std::map<GroupKey, path_handle_t>& left_pieces,
                           const std::string& left_name,
                           const std::map<path_handle_t, int64_t>& overlaps) const;

    /// Return the position of the first base of `path` after its first `overlap` bp,
    /// or nothing if the path is no longer than that.
    static std::optional<pos_t> overlap_end_point(const PathHandleGraph& graph, const path_handle_t& path,
                                                  size_t overlap);

    /// Remove each path's steps in its overlap, and return the IDs of the nodes those steps visited.
    static std::set<handlegraph::nid_t> pop_overlap(Chunk& chunk, std::map<path_handle_t, int64_t>& overlaps);

    /// Destroy each of `nodes` that no path visits any more.
    /// A node that no path ever visited has no coordinates, so it cannot be told to lie in the overlap and is kept.
    static void destroy_unvisited(Chunk& chunk, const std::set<handlegraph::nid_t>& nodes);

    /// Return whether the seam can be joined by fusing its two seam nodes without changing any path's sequence or dropping an edge.
    bool decide_fusing(const Chunk& chunk, const std::map<GroupKey, path_handle_t>& left_pieces,
                       const std::vector<path_handle_t>& crossing_paths) const;

    /// Shift the start offset of each path, and return the paths' new handles.
    std::vector<path_handle_t> shift_starts(Chunk& chunk, const std::map<path_handle_t, int64_t>& shifts) const;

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
    void connect_seam(const std::map<GroupKey, path_handle_t>& left_pieces,
                      const std::vector<std::string>& crossing_path_names, bool fusing);

    /// Merge each path's pieces into one path per run.
    void merge_pieces();

    /// Split one path's pieces into runs, each sorted by start.
    std::vector<std::vector<path_handle_t>> split_into_runs(const GroupKey& key, std::vector<path_handle_t> pieces) const;

    /// Merge the run's pieces into one path.
    void merge_run(const GroupKey& key, const std::vector<path_handle_t>& run);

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
    std::map<BasePathKey, std::map<GroupKey, path_handle_t>> last_pieces_by_base_path;  ///< For each base path, the last piece of each path in the latest chunk joined onto it.
};

}

#endif
