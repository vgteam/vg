#ifndef VG_COMBINE_HPP_INCLUDED
#define VG_COMBINE_HPP_INCLUDED

/** \file combine.hpp
 *
 * Combining graphs whose paths are fragments of the same paths, told apart by
 * subrange, and merging the fragments back into whole paths.
 *
 * Fragment: one path in an input, which is a piece of a contig.
 * Base path: the whole contig a reference path is a piece of.
 * Chunk: an input graph, plus where its one reference path lies on the base path.
 * Seam: where two neighbouring chunks are joined, after their overlap is trimmed off.
 * Seam nodes: at a seam, the last node of each path's piece in the left chunk, and its first node in the right chunk after trimming.
 * Run: fragments of one path that follow each other with no gap between them; each run is merged into one path.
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
    COORD_TRIM   ///< Each path's overlap, in its own coordinates, is trimmed off.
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

/// Fragments of one path cannot be merged into a single path.
class FragmentMergeError : public CombineError {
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

/// Combine fragmented graphs into a whole graph.
class GraphCombiner {
public:
    /// A graph to combine.
    struct Input {
        std::string name;  ///< Identifies the graph in error messages, usually the original filename.
        std::unique_ptr<MutablePathDeletableHandleGraph> graph;  ///< The graph itself.
    };

    /// Make a combiner. seam_policy is the mode for resolving overlap between the inputs;
    /// fuse merges the two seam nodes into one where trimmed inputs are joined, when every
    /// path crosses the seam between the same two nodes, instead of adding edges;
    /// phase_block_is_offset reads a path's phase block as its start coordinate;
    /// log_context prefixes progress messages.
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

    /// One end of a piece of a path: its name, its coordinate there, and, for a piece that ends a chunk, its last node.
    struct PathAtSeam {
        handlegraph::offset_t offset;    ///< The piece's start or end coordinate.
        std::string name;                ///< The piece's name.
        handlegraph::nid_t node_id = 0;  ///< The ID in the combined graph of the piece's last node; set only in SeamState::path_ends.
        bool node_is_reverse = false;    ///< Whether the piece visits that node in reverse.
    };

    /// The current end of a base path in the combined graph, where the next input is seamed on.
    struct SeamState {
        handlegraph::nid_t end_id;         ///< Node the base path so far ends on.
        bool end_is_reverse;               ///< Its orientation.
        std::string last_input_name;       ///< Name of the input that last extended this base path, for error messages.
        std::map<GroupKey, PathAtSeam> path_ends;  ///< Each path's piece in the last chunk that ends last, by GroupKey: where it ends, its name and its last node.
    };

    /// Metadata about an input's reference path.
    struct ReferenceDescription {
        std::string path_name;                   ///< Name of its reference path in this chunk's graph, such as GRCh38#0#chr1[100-200], for looking it up and for error reporting.
        BasePathKey base_path_key;               ///< The base path its reference path is a piece of, such as {"GRCh38", "chr1", 0}.
        handle_t start_handle;                   ///< First node of that path, in the input's graph.
        handle_t end_handle;                     ///< Last node of that path, in the input's graph.
        handlegraph::offset_t start_offset = 0;  ///< Where that path starts on the base path.
        handlegraph::offset_t end_offset = 0;    ///< Where that path ends on the base path.
        bool is_circular = false;                ///< Whether that path is circular.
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

    /// Throw PathLengthMismatchError if a path in the input has a subrange end other than its start plus its sequence length.
    static void validate_input(const Input& input);
    /// Throw InputConflictError or ChunkOverlapError if `chunks` cannot be trimmed and joined end to end.
    /// The chunks must already be sorted by sort_by_base_path_offset().
    void validate_chunks(const std::vector<Chunk>& chunks) const;

    /// Check each path with pieces in both `left` and `right`. Its overlap is its end in `left` minus its start in `right`.
    /// Throw ChunkOverlapError if more than one of its pieces in `left` ends past that start, or if the overlap
    /// is above 0 and the piece that ends last starts after that start or the two pieces spell it differently.
    void check_overlap_sequences(const Chunk& left, const Chunk& right) const;
    /// Check path `p` of `right` against `pieces`, its pieces in `left`.
    /// Throw ChunkOverlapError if more than one piece ends past `p`'s start, or if the overlap is above 0 and
    /// the piece that ends last starts after `p` does or the two sides spell the overlap differently.
    void check_path_overlap(const Chunk& left, const Chunk& right, const path_handle_t& p,
                            const std::vector<std::pair<path_handle_t, PathAtSeam>>& pieces) const;

    /// Return every piece of each path in `chunk`, by GroupKey: its handle, and where it ends and its name.
    std::map<GroupKey, std::vector<std::pair<path_handle_t, PathAtSeam>>> pieces_by_path(const Chunk& chunk) const;

    /// Return each path's piece in `chunk` that ends last, with where it ends and its name, by GroupKey.
    std::map<GroupKey, PathAtSeam> last_pieces(const Chunk& chunk) const;
    /// Update each path in `path_ends` with its last node and end offset in dest, found by the path's name.
    /// Drop paths that are empty in dest.
    void read_path_ends(std::map<GroupKey, PathAtSeam>& path_ends) const;

    /// Add the inputs to dest in order along their base paths.
    /// Trim each input's overlap with the chunk to its left, and join the two at the seam.
    void combine_chunks(std::vector<Input>& inputs);
    /// Describe `input`'s reference path. Throw ReferencePathError if it does not have
    /// exactly one, or if that path is empty or visits its first or last node in reverse.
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

    /// A path in the chunk being joined on, and how much of its front the left chunk already has.
    struct PathOverlap {
        path_handle_t path;              ///< The path.
        std::optional<int64_t> overlap;  ///< The path's end in the left chunk minus its start in this chunk, below 0 when there is a gap; empty when the left chunk has no piece of it or the path has no steps.
    };

    /// What trim_and_shift reports, in the chunk's own graph: the paths crossing the seam,
    /// and whether the seam fuses nodes.
    struct TrimResult {
        std::vector<path_handle_t> paths;  ///< The paths crossing the seam, with an overlap of 0 or more, after their coordinates are shifted.
        bool fusing = false;               ///< Whether joining this chunk fuses nodes.
    };

    /// Cut each path's overlap off the front of `chunk`, decide whether the seam fuses, and shift the coordinates of the paths crossing the seam to match.
    /// `chunk` is joined onto the end of the base path built so far, which `left` describes; `left_end_node_len` is the length of its last node.
    /// Throws ChunkOverlapError if the reference path lies entirely in its overlap, or if a shift would move a path's start coordinate below 0.
    TrimResult trim_and_shift(Chunk& chunk, const SeamState& left, size_t left_end_node_len) const;

    /// Unless lenient, throw ChunkOverlapError if the paths crossing the seam do not all cross it at one point:
    /// - every overlap must be 0 or more, and all the same;
    /// - every path must end on the reference path's last node in the chunk to the left, and no path may go on past that node;
    /// - when the overlap is above 0, every path must start on the same node in `chunk`, in the same orientation,
    ///   which no other path visits, and its overlap must end at the same position.
    void check_strict_seam(const Chunk& chunk, const SeamState& left,
                           const std::vector<PathOverlap>& overlaps) const;

    /// Return the position of the first base of `path` after its first `overlap` bp,
    /// or nothing if the path is no longer than that.
    static std::optional<pos_t> overlap_end_point(const PathHandleGraph& graph, const path_handle_t& path,
                                                  size_t overlap);

    /// Return every path in `chunk` with its overlap with `left`.
    std::vector<PathOverlap> path_overlaps(const Chunk& chunk, const SeamState& left) const;

    /// Divide nodes so that each overlap above 0 ends on a node boundary.
    static void cut_at_overlap_ends(Chunk& chunk, const std::vector<PathOverlap>& overlaps);

    /// Remove each overlap above 0 from the front of its path, and return the IDs of the nodes removed from paths.
    /// A path that lies entirely in its overlap is destroyed and removed from `overlaps`; throws ChunkOverlapError if it is the reference path.
    static std::set<handlegraph::nid_t> pop_overlap(Chunk& chunk, std::vector<PathOverlap>& overlaps);

    /// Destroy each of `nodes` that no path visits any more.
    /// A node that no path ever visited has no coordinates, so it cannot be told to lie in the overlap and is kept.
    static void destroy_unvisited(Chunk& chunk, const std::set<handlegraph::nid_t>& nodes);

    /// Return whether this seam can be joined by fusing two nodes. It can when fuse is set and:
    /// - every path in the left chunk ends on the base path's end node, in the base path's orientation;
    /// - every path that goes on in `chunk` (overlap 0 or more) starts on the same node, in the same orientation;
    /// - every path from the left goes on in `chunk`;
    /// - every visit to the left node ends its path, and no other path visits the right node;
    /// - no edge attaches to the right side of the left node or the left side of the right node.
    bool decide_fusing(const Chunk& chunk, const SeamState& left,
                       const std::vector<PathOverlap>& overlaps) const;

    /// Move each path with an overlap of 0 or more forward by its overlap, and back by `left_end_node_len` when `fusing`; return those paths.
    /// Throws ChunkOverlapError if a path's start coordinate would go below 0.
    std::vector<path_handle_t> shift_coordinates(Chunk& chunk, const std::vector<PathOverlap>& overlaps,
                                                 bool fusing, size_t left_end_node_len) const;

    /// Return where a path ends: its subrange end if it has one, otherwise its start plus its sequence length.
    handlegraph::offset_t path_end_offset(const PathHandleGraph& graph, const path_handle_t& path) const;

    /// Return each of `seam_paths` with its start (at_start) or end coordinate, by GroupKey; throw ChunkOverlapError if one path has two pieces among them.
    std::map<GroupKey, PathAtSeam> paths_at_seam(const Chunk& chunk,
                                                 const std::vector<path_handle_t>& seam_paths,
                                                 bool at_start) const;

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
    /// `crossing_paths` names the chunk's paths that cross the seam; each gets an edge from its last node on the left to its first node in the chunk.
    /// When `fusing`, they all cross between the same two nodes, which are fused instead.
    /// `chunk_end` is the last node of the chunk's reference path in dest.
    /// Returns the base path's new last node.
    handle_t connect_seam(const SeamState& base_path_end,
                          const std::vector<std::string>& crossing_paths,
                          handle_t chunk_end, bool fusing);

    /// A worker that stitches the fragments of each path in the combined graph back into whole paths.
    /// It asks the GraphCombiner where each path starts and ends and which path it is a piece of.
    class FragmentMerger {
    public:
        /// Prepare to merge the paths of `dest`. `combiner` reads their coordinates and reports progress.
        FragmentMerger(const GraphCombiner& combiner, MutablePathDeletableHandleGraph* dest);

        /// Merge each path's consecutive fragments with no gap between them into one path.
        /// Throw FragmentMergeError on a gap in a reference or circular path.
        void merge();

    private:
        /// A path in dest that is a piece of a longer path, and where it lies on that path.
        struct Fragment {
            path_handle_t handle;         ///< The path.
            handlegraph::offset_t start;  ///< Where it starts on the path it is a piece of.
            handlegraph::offset_t end;    ///< Where it ends on that path.
            bool is_circular;             ///< Whether it is circular.
        };

        /// Return every path in dest as a Fragment, by GroupKey.
        std::map<GroupKey, std::vector<Fragment>> collect_fragments() const;

        /// Sort one path's fragments by start, and cut them into runs wherever there is a gap.
        /// Throw InputConflictError if only some are circular, or FragmentMergeError on a gap in a reference or circular path.
        std::vector<std::vector<Fragment>> split_into_runs(const GroupKey& key, std::vector<Fragment> frags) const;

        /// What a run of fragments is merged into: the merged path's subrange, phase block and name.
        struct MergedPath {
            handlegraph::subrange_t subrange;  ///< Where it lies on the path its fragments are pieces of.
            size_t phase_block;                ///< Its phase block.
            std::string name;                  ///< Its name.
        };

        /// Return the subrange, phase block and name of the path that `run` merges into.
        /// `key` says which path the fragments in `run` are pieces of.
        /// Throw std::logic_error if a path that is not in `run` already has that name.
        MergedPath describe_merged_path(const GroupKey& key, const std::vector<Fragment>& run) const;

        /// The steps of a merged path, and the edges dest needs for them, worked out before dest is changed.
        struct JoinedSteps {
            std::vector<handle_t> steps;  ///< The merged path's steps, in order.
            std::vector<edge_t> edges;    ///< Edges to add, where one fragment ends and the next starts with no step in common.
        };

        /// Put the steps of the fragments in `run` end to end; steps that repeat the end of the fragment before are kept once.
        /// Throw FragmentMergeError if the result is not as long as `target.subrange`.
        JoinedSteps join_steps(const std::vector<Fragment>& run, const MergedPath& target) const;
        /// Return the length of the longest run of steps that ends `previous` and also starts `next`, or 0 if there is none.
        static size_t repeated_steps(const std::vector<handle_t>& previous, const std::vector<handle_t>& next);

        /// Create the path `target` describes from the fragments in `run`: add the edges in `joined`, give the path the steps in `joined`, and destroy the fragments.
        /// `key` says which path the fragments are pieces of.
        void write_merged_path(const GroupKey& key, const std::vector<Fragment>& run,
                               const MergedPath& target, const JoinedSteps& joined);

        const GraphCombiner& combiner;          ///< Says where each path starts and ends and which path it is a piece of, and reports progress.
        MutablePathDeletableHandleGraph* dest;  ///< The combined graph whose paths are merged.
    };

    /// Merge each path's consecutive fragments with no gap between them into one path.
    /// Throw FragmentMergeError on a gap in a reference or circular path.
    void merge_path_fragments();

    SeamPolicy seam_policy;      ///< The mode for resolving overlap between the inputs.
    bool fuse;                   ///< Merge the two seam nodes into one where trimmed inputs are joined, when every path crosses the seam between the same two nodes, instead of adding edges.
    bool phase_block_is_offset;  ///< Read a path's phase block as its start coordinate.
    Logger logger;               ///< Reports progress.
    bool lenient = false;        ///< Skip the strict seam checks.
    std::optional<AnchorTable> anchors;  ///< Where to cut each haplotype before trimming overlap; empty when not cutting at anchors.

    std::unique_ptr<MutablePathDeletableHandleGraph> dest;  ///< The combined graph built so far.
    int64_t max_node_id = 0;     ///< Largest node ID used in dest so far.
    std::map<BasePathKey, SeamState> seams;  ///< For each base path, the node, orientation, offset and input it ends at so far.
};

}

#endif
