#ifndef VG_COMBINE_HPP_INCLUDED
#define VG_COMBINE_HPP_INCLUDED

/** \file combine.hpp
 *
 * Combining graphs whose paths are pieces of the same paths, told apart by
 * subrange, and merging the pieces back into whole paths.
 *
 * Path: a whole path, which the inputs hold in pieces; the pieces of one path share
 *       its sense, sample, locus and haplotype, and its phase block unless the phase
 *       block is read as a start coordinate.
 * Piece: one path stored in one graph, holding part or all of a path.
 * Base path: the whole contig a reference path is a piece of.
 * Chunk: an input graph, plus where its one reference path lies on the base path.
 * Seam: where two neighbouring chunks are joined, after their overlap is trimmed off.
 * Seam nodes: at a seam, the last node of each path's piece in the left chunk, and its first node in the right chunk after trimming.
 * Run: pieces of one path that follow each other with no gap between them; each run is merged into one path.
 */

#include <map>
#include <memory>
#include <set>
#include <stdexcept>
#include <string>
#include <tuple>
#include <vector>

#include "handle.hpp"
#include "log.hpp"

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
    /// @param fuse Where trimmed inputs are joined, fuse the two nodes at the seam into one instead of adding edges, if every path crosses the seam between those two nodes.
    /// @param phase_block_is_offset Read a path's phase block as its start coordinate.
    /// @param log_context Prefix for progress messages.
    GraphCombiner(SeamPolicy seam_policy, bool fuse, bool phase_block_is_offset,
                  const std::string& log_context);

    /// Combine the input graphs into one, which is empty if there are none, or throw a
    /// CombineError if they cannot be combined.
    std::unique_ptr<MutablePathDeletableHandleGraph> combine(std::vector<Input>&& inputs);

protected:
    /// Identity of a base path: sample, locus, haplotype.
    using BasePathKey = std::tuple<std::string, std::string, size_t>;

    /// A path's identity as a comparable tuple: sense, sample, locus, haplotype, phase block.
    using GroupKey = std::tuple<handlegraph::PathSense, std::string, std::string,
                                size_t, size_t>;

    /// The current end of a base path in the combined graph, where the next input is seamed on.
    struct SeamState {
        handle_t end;                                ///< The node in dest the base path so far ends on, in its orientation.
        std::string last_input_name;                 ///< Name of the input that last extended this base path, for error messages.
        std::map<GroupKey, path_handle_t> path_ends; ///< Each path's last piece in dest, for paths with a piece in the input that last extended this base path.
    };

    /// Metadata about an input's reference path.
    struct ReferenceDescription {
        std::string path_name;                   ///< Name of its reference path in this chunk's graph, such as GRCh38#0#chr1[100-200], for looking it up and for error reporting.
        BasePathKey base_path_key;               ///< The base path its reference path is a piece of, such as {"GRCh38", "chr1", 0}.
        handle_t start_handle;                   ///< First node of that path, in the input's graph.
        handle_t end_handle;                     ///< Last node of that path, in the input's graph.
        handlegraph::offset_t start_offset = 0;  ///< Where that path starts on the base path.
        handlegraph::offset_t end_offset = 0;    ///< Where that path ends on the base path.
    };

    /// An input, plus a description of its reference path.
    struct Chunk : Input {
        ReferenceDescription ref;
    };

    /// Build a path's GroupKey.
    GroupKey group_key_of(const PathHandleGraph& graph, const path_handle_t& path) const;

    /// Return a path's start offset.
    handlegraph::offset_t path_start_offset(const handlegraph::subrange_t& subrange,
                                            size_t phase_block) const;
    /// Increase graph nodes IDs so that the minimum node ID is greater than "above".
    /// Returns the amount IDs were incremented by, which is 0 if no IDs needed to change.
    static int64_t shift_ids_above(MutableHandleGraph* graph, int64_t above);
    /// Read up to `length` bp off the front of a path.
    static std::string path_prefix(const PathHandleGraph& graph, const path_handle_t& path,
                                   size_t length);
    /// Read up to `length` bp off the back of a path.
    static std::string path_suffix(const PathHandleGraph& graph, const path_handle_t& path,
                                   size_t length);

    /// Ensure each path's subrange length matches its actual sequence length, and reject a circular path that has a subrange,
    /// or a phase block other than 0 read as its start coordinate, since only a whole path can be circular.
    void validate_input(const Input& input) const;
    /// Ensure `chunks` can be trimmed and joined end to end. Throw InputConflictError or ChunkOverlapError if not.
    /// `chunks` must already be grouped by base path and sorted by start offset.
    void validate_chunks(const std::vector<Chunk>& chunks) const;

    /// Check that every path with pieces in both the `left` and `right` chunks can have its overlap cut off the `right` chunk
    /// without losing or changing any of the path's sequence. Throw ChunkOverlapError if one cannot.
    void check_overlap_between_chunks(const Chunk& left, const Chunk& right) const;
    /// Check that one path's overlap can be cut off the `right` chunk without losing or changing any of the path's sequence.
    /// Throw ChunkOverlapError if not.
    void check_path_overlap(const Chunk& left, const Chunk& right, const path_handle_t& p,
                            const std::vector<path_handle_t>& pieces) const;

    /// Return every piece of each path in `graph`, by GroupKey.
    std::map<GroupKey, std::vector<path_handle_t>> pieces_by_path(const PathHandleGraph& graph) const;

    /// Return each path's piece in `chunk` that ends last, by GroupKey.
    std::map<GroupKey, path_handle_t> last_pieces(const Chunk& chunk) const;
    /// Return the handle of the path in dest with each name in `names`, leaving out paths that are empty in dest.
    std::map<GroupKey, path_handle_t> find_paths_in_dest(const std::map<GroupKey, std::string>& names) const;

    /// Add the inputs to dest in order along their base paths.
    /// Trim each input's overlap with the chunk to its left, and join the two at the seam.
    void combine_chunks(std::vector<Input>& inputs);
    /// Describe `input`'s reference path. Throw ReferencePathError if it does not have
    /// exactly one, or if that path is empty or visits its first or last node in reverse.
    ReferenceDescription describe_reference(const Input& input) const;
    /// Group each base path's chunks together and sort them by start position.
    void sort_by_base_path_offset(std::vector<Chunk>& chunks);

    /// Calculate the overlap of each path that crosses the seam between `left` and `chunk`.
    /// Paths with no piece in `left`, a gap before them, or no steps are left out.
    std::map<path_handle_t, int64_t> path_overlaps(const Chunk& chunk, const SeamState& left) const;

    /// Cut each path's overlap off the front of `chunk`, destroying nodes that no path visits any more.
    /// A path that lies entirely in its overlap is destroyed and removed from `overlaps`; throws ChunkOverlapError if it is the reference path.
    static void trim_overlap(Chunk& chunk, std::map<path_handle_t, int64_t>& overlaps);

    /// Divide nodes where each path's overlap ends.
    static void cut_at_overlap_ends(Chunk& chunk, const std::map<path_handle_t, int64_t>& overlaps);

    /// Remove each overlap above 0 from the front of its path, and return the IDs of the nodes removed from paths.
    /// A path that lies entirely in its overlap is destroyed and removed from `overlaps`; throws ChunkOverlapError if it is the reference path.
    static std::set<handlegraph::nid_t> pop_overlap(Chunk& chunk, std::map<path_handle_t, int64_t>& overlaps);

    /// Destroy each of `nodes` that no path visits any more.
    /// A node that no path ever visited has no coordinates, so it cannot be told to lie in the overlap and is kept.
    static void destroy_unvisited(Chunk& chunk, const std::set<handlegraph::nid_t>& nodes);

    /// Return whether the seam can be joined by fusing two nodes, when fuse is set. It can if the same paths end on one node
    /// in the left chunk and start on one node in `chunk`, and no edge attaches to the sides being joined, so fusing changes no
    /// path's sequence and drops no edge.
    bool decide_fusing(const Chunk& chunk, const SeamState& left,
                       const std::vector<path_handle_t>& crossing_paths) const;

    /// Shift the start offset of each path in `shifts` by its amount, and return the paths, which may have new handles.
    /// Throws ChunkOverlapError if a start offset would go below 0.
    std::vector<path_handle_t> shift_starts(Chunk& chunk, const std::map<path_handle_t, int64_t>& shifts) const;

    /// Return where a path ends: its subrange end if it has one, otherwise its start plus its sequence length.
    handlegraph::offset_t path_end_offset(const PathHandleGraph& graph, const path_handle_t& path) const;

    /// Throw ChunkOverlapError if two pieces of one path in `chunk` both cross the seam.
    void check_one_piece_crosses(const Chunk& chunk, const std::map<path_handle_t, int64_t>& overlaps) const;

    /// Add `input`'s nodes, edges and paths to dest, and free its graph.
    /// Unless nodes are shared by ID, its node IDs are first shifted above every ID already in dest; returns the shift, or 0 if none.
    int64_t ingest(Input& input);
    /// Copy `input`'s nodes and edges into dest, keeping their IDs; a node whose ID is already in dest is the same node and is not copied again.
    /// Throw InputConflictError if such a node has a different sequence.
    void share_nodes_by_id(Input& input);
    /// Copy `input`'s paths into dest; throw InputConflictError if a path name is already in dest.
    void copy_paths_checked(Input& input);

    /// Join a chunk already copied into dest onto the end of the base path built so far.
    /// `base_path_end` is where that base path ends, and where each path's piece on the left ends.
    /// `crossing_path_names` names the chunk's paths that cross the seam; each gets an edge from its last node on the left to its first node in the chunk.
    /// When `fusing`, they all cross between the same two nodes, which are fused instead.
    /// `chunk_end` is the last node of the chunk's reference path in dest.
    /// Returns the base path's new last node.
    handle_t connect_seam(const SeamState& base_path_end,
                          const std::vector<std::string>& crossing_path_names,
                          handle_t chunk_end, bool fusing);

    /// Merge each run of a path's pieces in dest into one path.
    /// Throw PieceMergeError on a gap in a reference path or if a merged path's sequence length does not match its coordinates,
    /// or InputConflictError if a circular path has other pieces.
    void merge_pieces();

    /// Sort one path's `pieces` in dest by start, and cut them into runs wherever there is a gap.
    /// `key` says which path they are pieces of. Throw PieceMergeError on a gap in a reference path.
    std::vector<std::vector<path_handle_t>> split_into_runs(const GroupKey& key, std::vector<path_handle_t> pieces) const;

    /// Replace the pieces in `run` with one path in dest, adding the edges it needs. `key` says which path they are pieces of.
    /// Throw PieceMergeError, before dest is changed, if the merged steps do not spell as many bp as the run's coordinates span.
    void merge_run(const GroupKey& key, const std::vector<path_handle_t>& run);

    /// Return where the pieces in `run` lie together on their path: from the first one's start to the furthest end.
    handlegraph::subrange_t merged_subrange(const std::vector<path_handle_t>& run) const;

    /// Put the steps of the pieces in `run` end to end; steps that repeat the end of the piece before are kept once.
    std::vector<handle_t> join_steps(const std::vector<path_handle_t>& run) const;
    /// Return the length of the longest run of steps that ends `previous` and also starts `next`, or 0 if there is none.
    static size_t repeated_steps(const std::vector<handle_t>& previous, const std::vector<handle_t>& next);

    SeamPolicy seam_policy;      ///< The mode for resolving overlap between the inputs.
    bool fuse;                   ///< Merge the two seam nodes into one where trimmed inputs are joined, when every path crosses the seam between the same two nodes, instead of adding edges.
    bool phase_block_is_offset;  ///< Read a path's phase block as its start coordinate.
    Logger logger;               ///< Reports progress.

    std::unique_ptr<MutablePathDeletableHandleGraph> dest;  ///< The combined graph built so far.
    int64_t max_node_id = 0;     ///< Largest node ID used in dest so far.
    std::map<BasePathKey, SeamState> seams;  ///< Where each base path ends so far in dest.
};

}

#endif
