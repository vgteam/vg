/**
 * \file combine.cpp
 *
 * Implements GraphCombiner.
 */

#include "combine.hpp"

#include <algorithm>
#include <set>
#include <sstream>
#include <stdexcept>

#include <bdsg/hash_graph.hpp>
#include <handlegraph/algorithms/path_length.hpp>

#include "algorithms/fuse_nodes.hpp"

namespace vg {

using namespace std;
using handlegraph::nid_t;
using handlegraph::offset_t;
using handlegraph::PathMetadata;
using handlegraph::PathSense;
using handlegraph::subrange_t;
using handlegraph::algorithms::get_path_length;

offset_t GraphCombiner::path_start_offset(const subrange_t& subrange,
                                          size_t phase_block) const {
    if (subrange != PathMetadata::NO_SUBRANGE) {
        return subrange.first;
    }
    if (phase_block_is_offset && phase_block != PathMetadata::NO_PHASE_BLOCK) {
        return (offset_t)phase_block;
    }
    return 0;
}

int64_t GraphCombiner::shift_ids_above(MutableHandleGraph* graph, int64_t above) {
    int64_t delta = above - (int64_t)graph->min_node_id();
    if (delta < 0) {
        return 0;
    }
    graph->increment_node_ids(delta + 1);
    return delta + 1;
}

GraphCombiner::GroupKey GraphCombiner::group_key_of(const PathHandleGraph& graph,
                                                    const path_handle_t& path) const {
    // If phase blocks are coordinates, the key leaves them out.
    size_t phase_block = graph.get_phase_block(path);

    return GroupKey{graph.get_sense(path),
                    graph.get_sample_name(path),
                    graph.get_locus_name(path),
                    graph.get_haplotype(path),
                    phase_block_is_offset ? PathMetadata::NO_PHASE_BLOCK : phase_block};
}

string GraphCombiner::path_prefix(const PathHandleGraph& graph, const path_handle_t& path,
                                  size_t length) {
    string sequence;
    for (handle_t h : graph.scan_path(path)) {
        if (sequence.size() >= length) {
            break;
        }
        sequence += graph.get_sequence(h);
    }
    // The last node read can overshoot; a short path just yields all of itself.
    sequence.resize(std::min(sequence.size(), length));
    return sequence;
}

string GraphCombiner::path_suffix(const PathHandleGraph& graph, const path_handle_t& path,
                                  size_t length) {
    if (graph.is_empty(path)) {
        return string();
    }
    string sequence;
    step_handle_t step = graph.path_back(path);
    while (sequence.size() < length) {
        sequence.insert(0, graph.get_sequence(graph.get_handle_of_step(step)));
        if (!graph.has_previous_step(step)) {
            break;
        }
        step = graph.get_previous_step(step);
    }
    // Drop whatever the first node read overshot by, keeping the tail.
    if (sequence.size() > length) {
        sequence.erase(0, sequence.size() - length);
    }
    return sequence;
}

GraphCombiner::GraphCombiner(SeamPolicy seam_policy, bool fuse, bool phase_block_is_offset,
                             const string& log_context)
    : seam_policy(seam_policy), fuse(fuse), phase_block_is_offset(phase_block_is_offset),
      logger(log_context) {
}

void GraphCombiner::set_anchors(AnchorTable anchors) {
    this->anchors = std::move(anchors);
}

void GraphCombiner::set_lenient(bool lenient) {
    this->lenient = lenient;
}

unique_ptr<MutablePathDeletableHandleGraph> GraphCombiner::combine(vector<Input>&& inputs) {

    // Combining no graphs gives an empty graph.
    if (inputs.empty()) {
        return make_unique<bdsg::HashGraph>();
    }

    // Check each input: every subrange end must match the path's sequence length.
    for (const Input& in : inputs) {
        validate_input(in);
    }

    if (seam_policy != SeamPolicy::COORD_TRIM) {
        // Non-trim modes just ingest each input in turn.
        for (Input& in : inputs) {
            ingest(in);
        }
    } else {
        combine_chunks(inputs);
    }
    inputs.clear();

    merge_path_fragments();
    return std::move(dest);
}

void GraphCombiner::combine_chunks(vector<Input>& inputs) {
    // Describe each input's reference path, and sort by base path then start offset.
    vector<Chunk> chunks;
    chunks.reserve(inputs.size());
    for (Input& in : inputs) {
        ReferenceDescription ref = describe_reference(in);
        chunks.push_back(Chunk{std::move(in), std::move(ref)});
    }
    sort_by_base_path_offset(chunks);

    // Cutting at anchors needs to know which chunks start and end their base path, so it comes after the sort.
    if (anchors) {
        for (size_t i = 0; i < chunks.size(); ++i) {
            const BasePathKey& key = chunks[i].ref.base_path_key;
            bool is_first = i == 0 || chunks[i - 1].ref.base_path_key != key;
            bool is_last = i + 1 == chunks.size() || chunks[i + 1].ref.base_path_key != key;
            clip_to_anchors(chunks[i], is_first, is_last);
            // Cutting moves the reference path's ends, so describe it again.
            chunks[i].ref = describe_reference(chunks[i]);
        }
    }
    validate_chunks(chunks);

    for (size_t i = 0; i < chunks.size(); ++i) {
        Chunk& chunk = chunks[i];

        // The sort made each base path's chunks contiguous, so two bools tell
        // whether this is that base path's first or last chunk.
        auto found = seams.find(chunk.ref.base_path_key);
        bool is_first_of_ref = (found == seams.end());
        bool is_last_of_ref = (i + 1 == chunks.size())
            || chunks[i + 1].ref.base_path_key != chunk.ref.base_path_key;

        // Handles will be invalidated, so record IDs and orientations first.
        nid_t ref_end_id = chunk.graph->get_id(chunk.ref.end_handle);
        bool end_is_reverse = chunk.graph->get_is_reverse(chunk.ref.end_handle);

        // The names of the chunk's paths that cross the seam. Names stay the same in dest, but node IDs do not.
        vector<string> crossing_paths;
        // Whether the seam fuses nodes; trim_and_shift decides.
        bool fusing = false;

        // trim_and_shift cuts each path's overlap away, and says which paths cross the seam and whether it fuses.
        if (!is_first_of_ref) {
            const SeamState& running = found->second;
            size_t left_end_node_len = dest->get_length(
                dest->get_handle(running.end_id, running.end_is_reverse));
            TrimResult trimmed = trim_and_shift(chunk, running, left_end_node_len);
            for (path_handle_t p : trimmed.paths) {
                crossing_paths.push_back(chunk.graph->get_path_name(p));
            }
            fusing = trimmed.fusing;
            if (fuse && !fusing) {
                logger.info() << "Joining \"" << running.last_input_name << "\" and \"" << chunk.name
                              << "\" with edges, since their seam cannot be fused." << endl;
            }
            // Trimming can divide the reference path's last node, so read it again.
            handle_t ref_end = describe_reference(chunk).end_handle;
            ref_end_id = chunk.graph->get_id(ref_end);
            end_is_reverse = chunk.graph->get_is_reverse(ref_end);
            // paths_at_seam throws if two pieces of one path both cross the seam.
            paths_at_seam(chunk, trimmed.paths, true);
        }

        // Note where each path ends, for the next chunk to meet. This comes after trimming,
        // which can destroy paths and rename the ones it shifts.
        map<GroupKey, PathAtSeam> path_ends;
        if (!is_last_of_ref) {
            path_ends = last_pieces(chunk);
        }

        // ingest() shifts the chunk's node IDs, so look up its reference path's last node in dest
        // by its shifted ID, then join the chunk onto the end of the base path built so far.
        int64_t shift = ingest(chunk);

        handle_t chunk_ref_end = dest->get_handle((nid_t)((int64_t)ref_end_id + shift),
                                                 end_is_reverse);
        handle_t new_end = chunk_ref_end;
        if (!is_first_of_ref) {
            new_end = connect_seam(found->second, crossing_paths, chunk_ref_end, fusing);
        }

        // ingest() shifts IDs and fusing replaces nodes, so read each path's last node from dest by name.
        // Fusing also lengthens a path's first node, so read where it ends from dest too.
        read_path_ends(path_ends);

        // Update the SeamState for this chunk.
        seams[chunk.ref.base_path_key] = SeamState{dest->get_id(new_end),
                                                   dest->get_is_reverse(new_end),
                                                   chunk.name,
                                                   std::move(path_ends)};
    }
}

void GraphCombiner::read_path_ends(map<GroupKey, PathAtSeam>& path_ends) const {
    for (auto entry = path_ends.begin(); entry != path_ends.end();) {
        path_handle_t path = dest->get_path_handle(entry->second.name);
        if (dest->is_empty(path)) {
            // An empty piece has no last node to join from.
            entry = path_ends.erase(entry);
            continue;
        }
        handle_t last = dest->get_handle_of_step(dest->path_back(path));
        entry->second.node_id = dest->get_id(last);
        entry->second.node_is_reverse = dest->get_is_reverse(last);
        entry->second.offset = path_end_offset(*dest, path);
        ++entry;
    }
}

void GraphCombiner::validate_input(const Input& input) {
    input.graph->for_each_path_handle([&](const path_handle_t& path) {
        subrange_t subrange = input.graph->get_subrange(path);
        if (subrange == PathMetadata::NO_SUBRANGE
            || subrange.second == PathMetadata::NO_END_POSITION) {
            return;
        }
        offset_t actual_end = subrange.first + (offset_t)get_path_length(input.graph.get(), path);
        if (subrange.second != actual_end) {
            stringstream message;
            message << "Path \"" << input.graph->get_path_name(path) << "\" in \"" << input.name
                    << "\" claims to end at offset " << subrange.second
                    << ", but its sequence ends at offset " << actual_end << ".";
            throw PathLengthMismatchError(message.str());
        }
    });
}

GraphCombiner::ReferenceDescription GraphCombiner::describe_reference(const Input& input) const {

    // Collect every REFERENCE-sense path into refs.
    vector<path_handle_t> refs;
    input.graph->for_each_path_handle([&](const path_handle_t& p) {
        if (input.graph->get_sense(p) == PathSense::REFERENCE) {
            refs.push_back(p);
        }
    });

    // Two checks: there must be exactly one REFERENCE-sense path.
    if (refs.empty()) {
        stringstream message;
        message << "No REFERENCE-sense path found in \"" << input.name
                << "\"; trimming reads each input's position off its REFERENCE-sense path, "
                << "and needs exactly one per graph.";
        throw ReferencePathError(message.str());
    }
    if (refs.size() > 1) {
        stringstream message;
        message << refs.size() << " REFERENCE-sense paths found in \"" << input.name
                << "\"; trimming needs exactly one, so it knows which one gives the "
                << "input its position.";
        throw ReferencePathError(message.str());
    }
    path_handle_t path = refs[0];

    // Record the reference path's name, the base path it is part of, and where
    // it starts and ends.
    ReferenceDescription ref;
    ref.path_name = input.graph->get_path_name(path);
    ref.base_path_key = BasePathKey{input.graph->get_sample_name(path),
                                    input.graph->get_locus_name(path),
                                    input.graph->get_haplotype(path)};
    ref.is_circular = input.graph->get_is_circular(path);
    ref.start_offset = path_start_offset(input.graph->get_subrange(path),
                                         input.graph->get_phase_block(path));
    ref.end_offset = ref.start_offset + (offset_t)get_path_length(input.graph.get(), path);

    // An empty path has no first or last node to read below.
    if (input.graph->is_empty(path)) {
        stringstream message;
        message << "Reference path \"" << ref.path_name << "\" in \"" << input.name
                << "\" has no steps; trimming needs its first and last nodes to join "
                << "chunks at.";
        throw ReferencePathError(message.str());
    }

    ref.start_handle = input.graph->get_handle_of_step(input.graph->path_begin(path));
    ref.end_handle = input.graph->get_handle_of_step(input.graph->path_back(path));

    // Check end node orientation: the reference path must visit its first and last
    // nodes forward.
    if (input.graph->get_is_reverse(ref.start_handle)
        || input.graph->get_is_reverse(ref.end_handle)) {
        stringstream message;
        message << "Reference path \"" << ref.path_name << "\" in \"" << input.name
                << "\" visits its first or last node in reverse orientation; trimming only "
                << "supports forward-strand boundaries.";
        throw ReferencePathError(message.str());
    }
    return ref;
}

void GraphCombiner::sort_by_base_path_offset(vector<Chunk>& chunks) {

    // Different base paths keep first-seen order; chunks of one base path sort by
    // ascending offset.
    map<BasePathKey, size_t> first_seen;
    for (const Chunk& chunk : chunks) {
        first_seen.emplace(chunk.ref.base_path_key, first_seen.size());
    }
    std::stable_sort(chunks.begin(), chunks.end(),
                     [&](const Chunk& a, const Chunk& b) {
                         size_t ra = first_seen.at(a.ref.base_path_key);
                         size_t rb = first_seen.at(b.ref.base_path_key);
                         if (ra != rb) {
                             return ra < rb;
                         }
                         return a.ref.start_offset < b.ref.start_offset;
                     });
}

void GraphCombiner::validate_chunks(const vector<Chunk>& chunks) const {
    for (size_t i = 0; i < chunks.size(); ++i) {
        const Chunk& chunk = chunks[i];

        // The sort made each base path's chunks contiguous, so only neighbours are joined.
        bool has_left = i > 0 && chunks[i - 1].ref.base_path_key == chunk.ref.base_path_key;

        // Every step on an end node must run the same way as the reference path.
        const MutablePathDeletableHandleGraph& graph = *chunk.graph;
        auto check_node = [&](handle_t node, bool at_start) {
            const char* end = at_start ? "start" : "end";
            graph.for_each_step_on_handle(node, [&](const step_handle_t& step) {
                if (graph.get_is_reverse(graph.get_handle_of_step(step)) != graph.get_is_reverse(node)) {
                    path_handle_t p = graph.get_path_handle_of_step(step);
                    stringstream message;
                    message << "Path \"" << graph.get_path_name(p) << "\" in \"" << chunk.name
                            << "\" runs against the reference path on its " << end
                            << " node (id " << graph.get_id(node)
                            << "). Every path has to run the same way as the reference path.";
                    throw ChunkOverlapError(message.str());
                }
            });
        };
        check_node(chunk.ref.start_handle, true);
        check_node(chunk.ref.end_handle, false);

        if (!has_left) {
            continue;
        }
        const Chunk& left = chunks[i - 1];

        if (left.ref.is_circular != chunk.ref.is_circular) {
            stringstream message;
            message << "Reference path \"" << chunk.ref.path_name << "\" in \""
                    << chunk.name << "\" is "
                    << (chunk.ref.is_circular ? "circular" : "not circular")
                    << ", but its base path in \"" << left.name
                    << "\" is " << (left.ref.is_circular ? "circular" : "not circular")
                    << ". Pieces of one path have to agree on whether it is circular.";
            throw InputConflictError(message.str());
        }
        if (left.ref.end_offset < chunk.ref.start_offset) {
            stringstream message;
            message << "Base path offset gap of "
                    << (chunk.ref.start_offset - left.ref.end_offset)
                    << " bp between \"" << left.name
                    << "\" (its reference path ends at offset " << left.ref.end_offset
                    << ") and \"" << chunk.name << "\" (its reference path starts at offset "
                    << chunk.ref.start_offset
                    << "). Trimming does not fill in gaps.";
            throw ChunkOverlapError(message.str());
        }

        check_overlap_sequences(left, chunk);
    }
}

void GraphCombiner::check_overlap_sequences(const Chunk& left, const Chunk& right) const {
    const MutablePathDeletableHandleGraph& rg = *right.graph;

    // Each path's pieces in the left chunk, with the offset where each ends.
    auto left_pieces = pieces_by_path(left);

    rg.for_each_path_handle([&](const path_handle_t& p) {
        // An empty path does not cross the seam, so it has no overlap to check.
        if (rg.is_empty(p)) {
            return;
        }
        auto found = left_pieces.find(group_key_of(rg, p));
        if (found != left_pieces.end()) {
            check_path_overlap(left, right, p, found->second);
        }
    });
}

void GraphCombiner::check_path_overlap(const Chunk& left, const Chunk& right, const path_handle_t& p,
                                       const vector<pair<path_handle_t, PathAtSeam>>& pieces) const {
    const MutablePathDeletableHandleGraph& lg = *left.graph;
    const MutablePathDeletableHandleGraph& rg = *right.graph;
    offset_t right_start = path_start_offset(rg.get_subrange(p), rg.get_phase_block(p));

    // If the path goes on in the right chunk, it goes on from its piece that ends last.
    // Only that piece may run past the right piece's start, since only it is trimmed against.
    const pair<path_handle_t, PathAtSeam>* last = nullptr;
    size_t past_start = 0;
    for (const auto& piece : pieces) {
        if (last == nullptr || last->second.offset < piece.second.offset) {
            last = &piece;
        }
        if (piece.second.offset > right_start) {
            ++past_start;
        }
    }
    if (past_start > 1) {
        stringstream message;
        message << past_start << " pieces of path \"" << rg.get_path_name(p)
                << "\" in \"" << left.name << "\" end after offset " << right_start
                << ", where its piece in \"" << right.name << "\" starts. Only the piece "
                << "that ends last can overlap the right chunk.";
        throw ChunkOverlapError(message.str());
    }

    // The overlap is the path's end in the left chunk minus its start in the right chunk.
    // Only an overlap above 0 is trimmed off later, so only then must both pieces spell the same sequence.
    int64_t overlap = (int64_t)last->second.offset - (int64_t)right_start;
    if (overlap <= 0) {
        return;
    }
    // Trimming drops the right piece's copy of the overlap, so the left piece must hold all of it.
    offset_t left_start = path_start_offset(lg.get_subrange(last->first), lg.get_phase_block(last->first));
    if (left_start > right_start) {
        stringstream message;
        message << "Path \"" << rg.get_path_name(p) << "\" in \"" << right.name
                << "\" starts at offset " << right_start << ", but its piece \""
                << lg.get_path_name(last->first) << "\" in \"" << left.name
                << "\" only starts at offset " << left_start << ". Trimming would drop the "
                << (left_start - right_start) << " bp between them, which only the right chunk has.";
        throw ChunkOverlapError(message.str());
    }
    string from_left = path_suffix(lg, last->first, (size_t)overlap);
    string from_right = path_prefix(rg, p, (size_t)overlap);
    size_t shared = std::min(from_left.size(), from_right.size());
    size_t at = 0;
    while (at < shared && from_left[at] == from_right[at]) {
        ++at;
    }
    if (at < shared) {
        stringstream message;
        message << "Path \"" << rg.get_path_name(p) << "\" in \"" << right.name
                << "\" overlaps its piece \"" << lg.get_path_name(last->first)
                << "\" in \"" << left.name << "\" by " << overlap
                << " bp, but they first differ at base " << (at + 1) << " of the overlap: \""
                << left.name << "\" has " << from_left[at] << " and \""
                << right.name << "\" has " << from_right[at]
                << ". Trimming drops the right piece's copy of the overlap, "
                << "so the two have to spell the same sequence.";
        throw ChunkOverlapError(message.str());
    }
}

map<GraphCombiner::GroupKey, vector<pair<path_handle_t, GraphCombiner::PathAtSeam>>>
GraphCombiner::pieces_by_path(const Chunk& chunk) const {
    map<GroupKey, vector<pair<path_handle_t, PathAtSeam>>> pieces;
    chunk.graph->for_each_path_handle([&](const path_handle_t& p) {
        // paths_at_seam reads one path's end coordinate and name.
        PathAtSeam piece = paths_at_seam(chunk, vector<path_handle_t>{p}, false).begin()->second;
        pieces[group_key_of(*chunk.graph, p)].emplace_back(p, piece);
    });
    return pieces;
}

map<GraphCombiner::GroupKey, GraphCombiner::PathAtSeam>
GraphCombiner::last_pieces(const Chunk& chunk) const {
    map<GroupKey, PathAtSeam> last;
    for (const auto& [key, pieces] : pieces_by_path(chunk)) {
        const PathAtSeam* latest = nullptr;
        for (const auto& [handle, piece] : pieces) {
            if (latest == nullptr || latest->offset < piece.offset) {
                latest = &piece;
            }
        }
        last.try_emplace(key, *latest);
    }
    return last;
}

string GraphCombiner::anchor_key(const PathHandleGraph& graph, const path_handle_t& path) {
    string key = graph.get_sample_name(path);
    size_t haplotype = graph.get_haplotype(path);
    if (haplotype != PathMetadata::NO_HAPLOTYPE) {
        key += "." + to_string(haplotype);
    }
    return key;
}

void GraphCombiner::clip_to_anchors(Chunk& chunk, bool is_first, bool is_last) const {
    // A base path in one chunk has no seam to cut at.
    if (is_first && is_last) {
        return;
    }
    vector<PathClip> clips = plan_anchor_clips(chunk, is_first, is_last);
    divide_at_clips(chunk, clips);
    apply_clips(chunk, clips);
}

vector<GraphCombiner::PathClip> GraphCombiner::plan_anchor_clips(const Chunk& chunk, bool is_first,
                                                                 bool is_last) const {
    const MutablePathDeletableHandleGraph& graph = *chunk.graph;

    // An anchor that falls in the chunk: its line among its haplotype's anchors, and the path it lies on.
    struct Hit {
        size_t line;
        path_handle_t path;
        Anchor anchor;
    };
    map<string, vector<Hit>> hits;
    graph.for_each_path_handle([&](const path_handle_t& p) {
        if (graph.get_sense(p) == PathSense::GENERIC || graph.is_empty(p)) {
            return;
        }
        string key = anchor_key(graph, p);
        auto found = anchors->find(key);
        if (found == anchors->end()) {
            stringstream message;
            message << "Path \"" << graph.get_path_name(p) << "\" in \"" << chunk.name
                    << "\" belongs to haplotype \"" << key << "\", which has no anchors listed.";
            throw AnchorError(message.str());
        }
        vector<Hit>& found_hits = hits[key];
        offset_t start = path_start_offset(graph.get_subrange(p), graph.get_phase_block(p));
        offset_t end = path_end_offset(graph, p);
        string locus = graph.get_locus_name(p);
        for (size_t line = 0; line < found->second.size(); ++line) {
            const Anchor& anchor = found->second[line];
            if (anchor.contig != locus || anchor.end <= start || anchor.start >= end) {
                continue;
            }
            if (anchor.start < start || anchor.end > end) {
                stringstream message;
                message << "Anchor " << anchor.contig << ":" << anchor.start << "-" << anchor.end
                        << " of haplotype \"" << key << "\" sticks out of path \""
                        << graph.get_path_name(p) << "\" in \"" << chunk.name << "\".";
                throw AnchorError(message.str());
            }
            found_hits.push_back(Hit{line, p, anchor});
        }
    });

    // A chunk in the middle is cut at both ends; the first and last chunks at one.
    size_t expected = (is_first || is_last) ? 1 : 2;
    vector<PathClip> clips;
    auto clip_of = [&](const path_handle_t& p) -> PathClip& {
        for (PathClip& clip : clips) {
            if (clip.path == p) {
                return clip;
            }
        }
        clips.push_back(PathClip{p, 0, 0});
        return clips.back();
    };
    for (auto& [key, found_hits] : hits) {
        // A haplotype with no anchor in the chunk is left alone.
        if (found_hits.empty()) {
            continue;
        }
        if (found_hits.size() != expected) {
            stringstream message;
            message << "Haplotype \"" << key << "\" has " << found_hits.size() << " anchors in \""
                    << chunk.name << "\", but it is cut at " << expected << " there.";
            throw AnchorError(message.str());
        }
        std::sort(found_hits.begin(), found_hits.end(),
                  [](const Hit& a, const Hit& b) { return a.line < b.line; });
        if (!is_first) {
            const Hit& hit = found_hits.front();
            offset_t start = path_start_offset(graph.get_subrange(hit.path), graph.get_phase_block(hit.path));
            clip_of(hit.path).front = hit.anchor.end - start;
        }
        if (!is_last) {
            const Hit& hit = found_hits.back();
            clip_of(hit.path).back = path_end_offset(graph, hit.path) - hit.anchor.end;
        }
    }
    return clips;
}

void GraphCombiner::divide_at_clips(Chunk& chunk, const vector<PathClip>& clips) {
    MutablePathDeletableHandleGraph* graph = chunk.graph.get();

    // Where to cut each node, as offsets along its forward strand.
    map<nid_t, set<size_t>> cuts;
    auto cut_path_at = [&](const path_handle_t& p, size_t offset) {
        size_t covered = 0;
        for (handle_t h : graph->scan_path(p)) {
            size_t length = graph->get_length(h);
            if (covered < offset && offset < covered + length) {
                size_t cut = offset - covered;
                cuts[graph->get_id(h)].insert(graph->get_is_reverse(h) ? length - cut : cut);
                return;
            }
            covered += length;
            if (covered >= offset) {
                return;
            }
        }
    };
    for (const PathClip& clip : clips) {
        size_t length = get_path_length(graph, clip.path);
        // A path that loses everything is destroyed whole, so it needs no cuts.
        if (clip.front + clip.back >= length) {
            continue;
        }
        if (clip.front > 0) {
            cut_path_at(clip.path, clip.front);
        }
        if (clip.back > 0) {
            cut_path_at(clip.path, length - clip.back);
        }
    }

    // A node cut at several places is divided once, at all of them.
    for (const auto& [id, offsets] : cuts) {
        graph->divide_handle(graph->get_handle(id, false),
                             vector<size_t>(offsets.begin(), offsets.end()));
    }
}

void GraphCombiner::apply_clips(Chunk& chunk, const vector<PathClip>& clips) const {
    MutablePathDeletableHandleGraph* graph = chunk.graph.get();

    // The paths to rebuild, with their metadata and the steps they keep.
    struct ClippedPath {
        PathSense sense;
        string sample;
        string locus;
        size_t haplotype;
        size_t phase_block;
        subrange_t subrange;
        bool is_circular;
        vector<handle_t> steps;
    };
    vector<ClippedPath> rebuilt;
    set<nid_t> dropped;
    for (const PathClip& clip : clips) {
        if (clip.front == 0 && clip.back == 0) {
            continue;
        }
        path_handle_t p = clip.path;
        vector<handle_t> steps;
        for (handle_t h : graph->scan_path(p)) {
            steps.push_back(h);
        }
        size_t length = get_path_length(graph, p);

        // A path that loses everything is destroyed.
        if (clip.front + clip.back >= length) {
            if (graph->get_sense(p) == PathSense::REFERENCE) {
                stringstream message;
                message << "Reference path \"" << graph->get_path_name(p) << "\" in \"" << chunk.name
                        << "\" has nothing left between its anchors.";
                throw AnchorError(message.str());
            }
            for (handle_t h : steps) {
                dropped.insert(graph->get_id(h));
            }
            graph->destroy_path(p);
            continue;
        }

        // divide_at_clips put node boundaries where each clip ends, so whole steps add up to it.
        size_t first = 0;
        for (size_t removed = 0; removed < clip.front; ++first) {
            removed += graph->get_length(steps[first]);
            if (removed > clip.front) {
                throw std::logic_error("a path's anchor clip does not end on a node boundary");
            }
        }
        size_t past_last = steps.size();
        for (size_t removed = 0; removed < clip.back; --past_last) {
            removed += graph->get_length(steps[past_last - 1]);
            if (removed > clip.back) {
                throw std::logic_error("a path's anchor clip does not end on a node boundary");
            }
        }
        for (size_t i = 0; i < steps.size(); ++i) {
            if (i < first || i >= past_last) {
                dropped.insert(graph->get_id(steps[i]));
            }
        }

        ClippedPath c{graph->get_sense(p), graph->get_sample_name(p), graph->get_locus_name(p),
                      graph->get_haplotype(p), graph->get_phase_block(p), graph->get_subrange(p),
                      graph->get_is_circular(p),
                      vector<handle_t>(steps.begin() + first, steps.begin() + past_last)};
        if (c.subrange != PathMetadata::NO_SUBRANGE) {
            c.subrange.first += clip.front;
            if (c.subrange.second != PathMetadata::NO_END_POSITION) {
                c.subrange.second -= clip.back;
            }
        } else if (phase_block_is_offset && c.phase_block != PathMetadata::NO_PHASE_BLOCK) {
            c.phase_block += clip.front;
        } else if (clip.front > 0) {
            c.subrange = subrange_t{(offset_t)clip.front, PathMetadata::NO_END_POSITION};
        }
        rebuilt.push_back(std::move(c));
        graph->destroy_path(p);
    }

    // The old paths are all destroyed before any is rebuilt, so a new name cannot collide with an old one.
    for (const ClippedPath& c : rebuilt) {
        path_handle_t p = graph->create_path(c.sense, c.sample, c.locus, c.haplotype,
                                             c.phase_block, c.subrange, c.is_circular);
        for (handle_t h : c.steps) {
            graph->append_step(p, h);
        }
    }
    destroy_unvisited(chunk, dropped);
}

GraphCombiner::TrimResult GraphCombiner::trim_and_shift(Chunk& chunk, const SeamState& left,
                                                        size_t left_end_node_len) const {
    vector<PathOverlap> overlaps = path_overlaps(chunk, left);
    if (!lenient) {
        check_strict_seam(chunk, left, overlaps);
    }
    cut_at_overlap_ends(chunk, overlaps);
    destroy_unvisited(chunk, pop_overlap(chunk, overlaps));

    TrimResult result;
    result.fusing = decide_fusing(chunk, left, overlaps);
    result.paths = shift_coordinates(chunk, overlaps, result.fusing, left_end_node_len);

    return result;
}

void GraphCombiner::check_strict_seam(const Chunk& chunk, const SeamState& left,
                                      const vector<PathOverlap>& overlaps) const {
    const MutablePathDeletableHandleGraph& graph = *chunk.graph;
    auto fail = [&](const path_handle_t& p, const string& problem) {
        stringstream message;
        message << "Path \"" << graph.get_path_name(p) << "\" in \"" << chunk.name << "\" " << problem
                << " Every path has to cross the seam with \"" << left.last_input_name
                << "\" at one point, unless trimming is lenient.";
        throw ChunkOverlapError(message.str());
    };

    // The values the first path crossing the seam sets, which every later one must match.
    optional<int64_t> shared_overlap;
    set<int64_t> crossing;  // The paths crossing the seam, as integers.
    optional<handle_t> right_start;
    optional<pos_t> overlap_end;
    for (const PathOverlap& entry : overlaps) {
        if (!entry.overlap.has_value()) {
            continue;
        }
        int64_t overlap = *entry.overlap;
        if (overlap < 0) {
            fail(entry.path, "leaves a gap after its piece in the chunk to its left.");
        }
        if (shared_overlap && *shared_overlap != overlap) {
            fail(entry.path, "overlaps the chunk to its left by " + to_string(overlap) + " bp, but another path by "
                 + to_string(*shared_overlap) + " bp.");
        }
        shared_overlap = overlap;

        const PathAtSeam& end = left.path_ends.at(group_key_of(graph, entry.path));
        if (end.node_id != left.end_id || end.node_is_reverse != left.end_is_reverse) {
            fail(entry.path, "does not end on the reference path's last node in the chunk to its left.");
        }
        crossing.insert(as_integer(entry.path));

        // With no overlap there is nothing to trim, so the paths may start apart.
        if (overlap == 0) {
            continue;
        }
        handle_t start = graph.get_handle_of_step(graph.path_begin(entry.path));
        if (right_start && *right_start != start) {
            fail(entry.path, "starts on a different node than another path.");
        }
        right_start = start;

        // A path that lies entirely in its overlap is removed by trimming, so it has no point to match.
        optional<pos_t> point = overlap_end_point(graph, entry.path, (size_t)overlap);
        if (!point) {
            continue;
        }
        if (overlap_end && *overlap_end != *point) {
            fail(entry.path, "has its overlap end at a different position than another path.");
        }
        overlap_end = point;
    }

    // No path goes on past the node the crossing paths end on in the chunk to the left.
    if (!crossing.empty()) {
        dest->for_each_step_on_handle(dest->get_handle(left.end_id, left.end_is_reverse),
                                      [&](const step_handle_t& step) {
            if (dest->has_next_step(step)) {
                stringstream message;
                message << "Path \"" << dest->get_path_name(dest->get_path_handle_of_step(step))
                        << "\" goes on past the reference path's last node in \"" << left.last_input_name
                        << "\". Every path has to cross the seam with \"" << chunk.name
                        << "\" at one point, unless trimming is lenient.";
                throw ChunkOverlapError(message.str());
            }
        });
    }
    // Only the crossing paths visit the node they all start on.
    if (right_start) {
        graph.for_each_step_on_handle(*right_start, [&](const step_handle_t& step) {
            path_handle_t p = graph.get_path_handle_of_step(step);
            if (!crossing.count(as_integer(p))) {
                fail(p, "visits the node that the paths crossing the seam start on, but does not cross it.");
            }
        });
    }
}

optional<pos_t> GraphCombiner::overlap_end_point(const PathHandleGraph& graph, const path_handle_t& path,
                                                 size_t overlap) {
    size_t covered = 0;
    for (handle_t h : graph.scan_path(path)) {
        size_t length = graph.get_length(h);
        if (covered + length > overlap) {
            return make_pos_t(graph.get_id(h), graph.get_is_reverse(h), overlap - covered);
        }
        covered += length;
    }
    return nullopt;
}

vector<GraphCombiner::PathOverlap> GraphCombiner::path_overlaps(const Chunk& chunk,
                                                                const SeamState& left) const {
    const MutablePathDeletableHandleGraph& graph = *chunk.graph;
    vector<PathOverlap> overlaps;
    graph.for_each_path_handle([&](const path_handle_t& p) {
        PathOverlap entry{p, std::nullopt};
        // An empty path has no first node to join to, so it does not cross the seam.
        if (graph.is_empty(p)) {
            overlaps.push_back(entry);
            return;
        }
        if (auto found = left.path_ends.find(group_key_of(graph, p)); found != left.path_ends.end()) {
            offset_t start = path_start_offset(graph.get_subrange(p), graph.get_phase_block(p));
            entry.overlap = (int64_t)found->second.offset - (int64_t)start;
        }
        overlaps.push_back(entry);
    });
    return overlaps;
}

void GraphCombiner::cut_at_overlap_ends(Chunk& chunk, const vector<PathOverlap>& overlaps) {
    MutablePathDeletableHandleGraph* graph = chunk.graph.get();

    // Where to cut each node, as offsets along its forward strand.
    map<nid_t, set<size_t>> cuts;
    for (const PathOverlap& entry : overlaps) {
        if (!entry.overlap.has_value() || *entry.overlap <= 0) {
            continue;
        }
        auto overlap = (size_t)*entry.overlap;
        size_t covered = 0;
        for (handle_t h : graph->scan_path(entry.path)) {
            size_t length = graph->get_length(h);
            if (covered + length > overlap) {
                // The overlap ends inside this node.
                size_t cut = overlap - covered;
                cuts[graph->get_id(h)].insert(graph->get_is_reverse(h) ? length - cut : cut);
            }
            covered += length;
            if (covered >= overlap) {
                break;
            }
        }
    }

    // A node cut at several places is divided once, at all of them.
    for (const auto& [id, offsets] : cuts) {
        graph->divide_handle(graph->get_handle(id, false),
                             vector<size_t>(offsets.begin(), offsets.end()));
    }
}

set<nid_t> GraphCombiner::pop_overlap(Chunk& chunk, vector<PathOverlap>& overlaps) {
    MutablePathDeletableHandleGraph* graph = chunk.graph.get();
    set<nid_t> popped;
    vector<PathOverlap> kept;
    for (PathOverlap& entry : overlaps) {
        if (!entry.overlap.has_value() || *entry.overlap <= 0) {
            kept.push_back(entry);
            continue;
        }
        auto overlap = (size_t)*entry.overlap;

        // A path that lies entirely in its overlap adds nothing the left chunk lacks.
        if (get_path_length(graph, entry.path) <= overlap) {
            if (graph->get_sense(entry.path) == PathSense::REFERENCE) {
                stringstream message;
                message << "Reference path \"" << graph->get_path_name(entry.path) << "\" in \""
                        << chunk.name << "\" lies entirely in the overlap with the chunk to its left, "
                        << "so the chunk adds nothing to its base path.";
                throw ChunkOverlapError(message.str());
            }
            for (handle_t h : graph->scan_path(entry.path)) {
                popped.insert(graph->get_id(h));
            }
            graph->destroy_path(entry.path);
            continue;
        }

        // cut_at_overlap_ends put a node boundary where the overlap ends, so whole steps add up to it.
        size_t removed = 0;
        while (removed < overlap) {
            handle_t h = graph->get_handle_of_step(graph->path_begin(entry.path));
            removed += graph->get_length(h);
            popped.insert(graph->get_id(h));
            graph->pop_front_step(entry.path);
        }
        if (removed != overlap) {
            throw std::logic_error("a path's overlap does not end on a node boundary");
        }
        kept.push_back(entry);
    }
    overlaps = std::move(kept);
    return popped;
}

void GraphCombiner::destroy_unvisited(Chunk& chunk, const set<nid_t>& nodes) {
    MutablePathDeletableHandleGraph* graph = chunk.graph.get();
    for (nid_t id : nodes) {
        handle_t h = graph->get_handle(id);
        if (graph->get_step_count(h) == 0) {
            graph->destroy_handle(h);
        }
    }
}

bool GraphCombiner::decide_fusing(const Chunk& chunk, const SeamState& left,
                                  const vector<PathOverlap>& overlaps) const {
    if (!fuse) {
        return false;
    }

    // Left side: every path ends on the base path's end node, every visit to that node ends its path,
    // and no edge leaves its right side.
    handle_t left_end = dest->get_handle(left.end_id, left.end_is_reverse);
    for (const auto& [key, end] : left.path_ends) {
        if (end.node_id != left.end_id
            || end.node_is_reverse != left.end_is_reverse) {
            return false;
        }
    }
    // A path's earlier pieces stay separate in dest until merge_path_fragments, so after an
    // earlier fuse, an older piece can end on this node too. Only a visit that goes on stops fusing.
    bool only_ends = true;
    dest->for_each_step_on_handle(left_end, [&](const step_handle_t& step) {
        only_ends = !dest->has_next_step(step);
        return only_ends;
    });
    if (!only_ends) {
        return false;
    }
    size_t right_edges = 0;
    dest->follow_edges(left_end, false, [&](const handle_t&) { ++right_edges; });
    if (right_edges > 0) {
        return false;
    }

    // Right side: every path from the left goes on here, all from one node, nothing else
    // visits that node, and no edge reaches its left side.
    const MutablePathDeletableHandleGraph& graph = *chunk.graph;
    vector<handle_t> starts;
    for (const PathOverlap& entry : overlaps) {
        if (entry.overlap.has_value() && *entry.overlap >= 0) {
            starts.push_back(graph.get_handle_of_step(graph.path_begin(entry.path)));
        }
    }
    if (starts.empty() || starts.size() != left.path_ends.size()) {
        return false;
    }
    for (handle_t start : starts) {
        if (start != starts.front()) {
            return false;
        }
    }
    if (graph.get_step_count(starts.front()) != starts.size()) {
        return false;
    }
    size_t left_edges = 0;
    graph.follow_edges(starts.front(), true, [&](const handle_t&) { ++left_edges; });
    return left_edges == 0;
}

vector<path_handle_t> GraphCombiner::shift_coordinates(Chunk& chunk,
                                                       const vector<PathOverlap>& overlaps,
                                                       bool fusing,
                                                       size_t left_end_node_len) const {
    MutablePathDeletableHandleGraph* graph = chunk.graph.get();

    // Collect each path's metadata and steps, to rebuild it with new coordinates.
    struct PathSnapshot {
        PathSense sense;         ///< Sense of the path.
        string sample;           ///< Sample name.
        string locus;            ///< Locus name.
        size_t haplotype;        ///< Haplotype number.
        size_t phase_block;      ///< Phase block.
        subrange_t subrange;     ///< Coordinate range.
        bool is_circular;        ///< Whether it is circular.
        vector<handle_t> steps;  ///< Nodes visited, in order.
        int64_t shift;           ///< How far to move its start.
    };

    vector<path_handle_t> shifted;
    vector<PathSnapshot> snapshots;
    vector<path_handle_t> to_destroy;
    for (const PathOverlap& entry : overlaps) {
        if (!entry.overlap.has_value() || *entry.overlap < 0) {
            continue;
        }
        // Trimming moves the start forward by the overlap; fusing moves it back by the left node.
        int64_t shift = *entry.overlap - (fusing ? (int64_t)left_end_node_len : 0);
        if (shift == 0) {
            shifted.push_back(entry.path);
            continue;
        }
        path_handle_t p = entry.path;
        PathSnapshot s;
        s.sense = graph->get_sense(p);
        s.sample = graph->get_sample_name(p);
        s.locus = graph->get_locus_name(p);
        s.haplotype = graph->get_haplotype(p);
        s.phase_block = graph->get_phase_block(p);
        s.subrange = graph->get_subrange(p);
        s.is_circular = graph->get_is_circular(p);
        s.shift = shift;
        if (auto start = (int64_t)path_start_offset(s.subrange, s.phase_block); start + shift < 0) {
            stringstream message;
            message << "Path \"" << graph->get_path_name(p) << "\" in \"" << chunk.name
                    << "\" starts at offset " << start << ", but joining it on moves it back by "
                    << -shift << " bp, which would put its start before 0. Its "
                    << "coordinates do not match the chunk to its left.";
            throw ChunkOverlapError(message.str());
        }
        for (handle_t h : graph->scan_path(p)) {
            s.steps.push_back(h);
        }
        snapshots.push_back(std::move(s));
        to_destroy.push_back(p);
    }

    // Destroy them all before rebuilding, so a new name cannot collide with an old one.
    for (path_handle_t p : to_destroy) {
        graph->destroy_path(p);
    }
    for (PathSnapshot& s : snapshots) {
        if (s.subrange != PathMetadata::NO_SUBRANGE) {
            s.subrange.first = (offset_t)((int64_t)s.subrange.first + s.shift);
        } else if (phase_block_is_offset && s.phase_block != PathMetadata::NO_PHASE_BLOCK) {
            s.phase_block = (size_t)((int64_t)s.phase_block + s.shift);
        } else {
            s.subrange = subrange_t{(offset_t)s.shift, PathMetadata::NO_END_POSITION};
        }
        path_handle_t rebuilt = graph->create_path(s.sense, s.sample, s.locus, s.haplotype,
                                                  s.phase_block, s.subrange, s.is_circular);
        for (handle_t h : s.steps) {
            graph->append_step(rebuilt, h);
        }
        shifted.push_back(rebuilt);
    }
    return shifted;
}

offset_t GraphCombiner::path_end_offset(const PathHandleGraph& graph,
                                        const path_handle_t& path) const {
    subrange_t subrange = graph.get_subrange(path);
    if (subrange != PathMetadata::NO_SUBRANGE
        && subrange.second != PathMetadata::NO_END_POSITION) {
        return subrange.second;
    }
    return path_start_offset(subrange, graph.get_phase_block(path))
        + (offset_t)get_path_length(&graph, path);
}

map<GraphCombiner::GroupKey, GraphCombiner::PathAtSeam>
GraphCombiner::paths_at_seam(const Chunk& chunk, const vector<path_handle_t>& seam_paths,
                             bool at_start) const {
    const MutablePathDeletableHandleGraph& graph = *chunk.graph;
    map<GroupKey, PathAtSeam> paths;
    for (path_handle_t p : seam_paths) {
        offset_t offset = at_start
            ? path_start_offset(graph.get_subrange(p), graph.get_phase_block(p))
            : path_end_offset(graph, p);
        string name = graph.get_path_name(p);
        if (!paths.try_emplace(group_key_of(graph, p), PathAtSeam{offset, name}).second) {
            stringstream message;
            message << "\"" << chunk.name << "\" has two pieces of one path at its "
                    << (at_start ? "start" : "end") << ", one of them \""
                    << name << "\". Only one piece of a path can meet another chunk there.";
            throw ChunkOverlapError(message.str());
        }
    }
    return paths;
}

int64_t GraphCombiner::ingest(Input& input) {

    if (!dest) {
        // The first graph becomes dest: nothing to copy or renumber.
        dest = std::move(input.graph);
        max_node_id = dest->max_node_id();
        return 0;
    }

    int64_t shift = 0;
    if (seam_policy == SeamPolicy::SHARED_IDS) {
        share_nodes_by_id(input);
        max_node_id = std::max(max_node_id, (int64_t)input.graph->max_node_id());
    } else {
        shift = shift_ids_above(input.graph.get(), max_node_id);
        max_node_id = std::max(max_node_id, (int64_t)input.graph->max_node_id());
        handlealgs::copy_handle_graph(input.graph.get(), dest.get());
    }
    copy_paths_checked(input);
    // Free the source rather than holding every input until combine finishes.
    input.graph.reset();
    return shift;
}

void GraphCombiner::share_nodes_by_id(Input& input) {

    input.graph->for_each_handle([&](const handle_t& source) {
        nid_t id = input.graph->get_id(source);
        string sequence = input.graph->get_sequence(source);
        if (!dest->has_node(id)) {
            dest->create_handle(sequence, id);
            return;
        }
        // Under this policy a repeated ID is the same node, so two sequences for
        // one ID is a contradiction with no way to keep both.
        if (dest->get_sequence(dest->get_handle(id)) != sequence) {
            stringstream message;
            message << "Node " << id << " has different sequences in \"" << input.name
                    << "\" and in an earlier input. When node IDs are shared, a repeated "
                    << "node ID means the same node, so the sequences have to match.";
            throw InputConflictError(message.str());
        }
    });
    input.graph->for_each_edge([&](const edge_t& source) {
        handle_t from = dest->get_handle(input.graph->get_id(source.first),
                                        input.graph->get_is_reverse(source.first));
        handle_t to = dest->get_handle(input.graph->get_id(source.second),
                                       input.graph->get_is_reverse(source.second));
        dest->create_edge(from, to);
    });
}

void GraphCombiner::copy_paths_checked(Input& input) {

    input.graph->for_each_path_handle([&](const path_handle_t& source) {
        string path_name = input.graph->get_path_name(source);
        if (dest->has_path(path_name)) {
            stringstream message;
            message << "Path \"" << path_name << "\" is in \"" << input.name
                    << "\" and in an earlier input. Pieces of one path have to be "
                    << "told apart by name, so give them distinct subranges.";
            throw InputConflictError(message.str());
        }
        handlealgs::copy_path(input.graph.get(), source, dest.get());
    });
}

handle_t GraphCombiner::connect_seam(const SeamState& base_path_end,
                                     const vector<string>& crossing_paths,
                                     handle_t chunk_end, bool fusing) {

    if (!fusing) {
        // Join each path's last node on the left to its first node in the chunk, once per pair.
        for (const string& name : crossing_paths) {
            path_handle_t path = dest->get_path_handle(name);
            const PathAtSeam& left_end = base_path_end.path_ends.at(group_key_of(*dest, path));
            handle_t left = dest->get_handle(left_end.node_id, left_end.node_is_reverse);
            handle_t right = dest->get_handle_of_step(dest->path_begin(path));
            if (!dest->has_edge(left, right)) {
                dest->create_edge(left, right);
            }
        }
        return chunk_end;
    }

    // decide_fusing made sure every crossing path goes from the base path's end node to one node.
    handle_t left = dest->get_handle(base_path_end.end_id, base_path_end.end_is_reverse);
    handle_t chunk_start = dest->get_handle_of_step(
        dest->path_begin(dest->get_path_handle(crossing_paths.front())));
    if (!algorithms::can_fuse_nodes(*dest, left, chunk_start)) {
        throw std::logic_error("decide_fusing allowed fusing two nodes that cannot be fused");
    }

    // Note the end node before fusing, fuse into a new node, and update the max ID.
    bool ref_ends_at_seam = (dest->get_id(chunk_end) == dest->get_id(chunk_start));
    handle_t fused = algorithms::fuse_nodes(dest.get(), left, chunk_start);
    max_node_id = std::max(max_node_id, (int64_t)dest->get_id(fused));
    return ref_ends_at_seam ? fused : chunk_end;
}

GraphCombiner::FragmentMerger::FragmentMerger(const GraphCombiner& combiner,
                                              MutablePathDeletableHandleGraph* dest)
    : combiner(combiner), dest(dest) {
}

map<GraphCombiner::GroupKey, vector<GraphCombiner::FragmentMerger::Fragment>>
GraphCombiner::FragmentMerger::collect_fragments() const {
    map<GroupKey, vector<Fragment>> groups;
    dest->for_each_path_handle([&](const path_handle_t& path) {
        Fragment f;
        f.handle = path;
        f.start = combiner.path_start_offset(dest->get_subrange(path), dest->get_phase_block(path));
        // Fusing lengthens a left fragment's last node, so start plus length can overshoot its end.
        // path_end_offset prefers the subrange end, and any overshoot ends inside the next fragment.
        f.end = combiner.path_end_offset(*dest, path);
        f.is_circular = dest->get_is_circular(path);
        groups[combiner.group_key_of(*dest, path)].push_back(std::move(f));
    });
    return groups;
}

vector<vector<GraphCombiner::FragmentMerger::Fragment>>
GraphCombiner::FragmentMerger::split_into_runs(const GroupKey& key, vector<Fragment> frags) const {
    PathSense sense = std::get<0>(key);

    // Circularity is not part of the key, so the fragments have to agree on it.
    bool is_circular = frags.front().is_circular;
    for (const Fragment& f : frags) {
        if (f.is_circular != is_circular) {
            stringstream message;
            message << "Fragments \"" << dest->get_path_name(frags.front().handle)
                    << "\" and \"" << dest->get_path_name(f.handle)
                    << "\" are pieces of one path, but only one of them is circular.";
            throw InputConflictError(message.str());
        }
    }

    std::ranges::sort(frags, [&](const Fragment& a, const Fragment& b) {
        return a.start < b.start;
    });

    vector<vector<Fragment>> runs(1, vector{frags.front()});
    offset_t covered_end = frags.front().end;
    for (size_t i = 1; i < frags.size(); ++i) {
        if (offset_t next_start = frags[i].start; covered_end < next_start) {
            if (sense == PathSense::REFERENCE || is_circular) {
                stringstream message;
                message << "Gap of " << (next_start - covered_end)
                        << " bp before fragment \""
                        << dest->get_path_name(frags[i].handle)
                        << "\"; the fragments before it only reach offset "
                        << covered_end << ". "
                        << (sense == PathSense::REFERENCE ? "A reference" : "A circular")
                        << " path cannot have gaps.";
                throw FragmentMergeError(message.str());
            }
            combiner.logger.info() << "Gap of " << (next_start - covered_end)
                          << " bp before fragment \""
                          << dest->get_path_name(frags[i].handle)
                          << "\"; it is kept as a separate path." << endl;
            runs.emplace_back();
        }
        runs.back().push_back(frags[i]);
        covered_end = std::max(covered_end, frags[i].end);
    }
    return runs;
}

GraphCombiner::FragmentMerger::MergedPath GraphCombiner::FragmentMerger::describe_merged_path(const GroupKey& key,
                                                              const vector<Fragment>& run) const {
    PathSense sense = std::get<0>(key);
    MergedPath target;

    offset_t combined_end = 0;
    for (const Fragment& f : run) {
        combined_end = std::max(combined_end, f.end);
    }
    target.subrange = subrange_t{run.front().start, combined_end};

    // HAPLOTYPE requires a phase block. Keep the group's own; treating phase blocks
    // as coordinates added it to the subrange, so 0 is used there.
    size_t group_phase_block = std::get<4>(key);
    target.phase_block = PathMetadata::NO_PHASE_BLOCK;
    if (sense == PathSense::HAPLOTYPE) {
        target.phase_block = (group_phase_block == PathMetadata::NO_PHASE_BLOCK)
            ? 0 : group_phase_block;
    }
    target.name = PathMetadata::create_path_name(sense, std::get<1>(key), std::get<2>(key),
                                                 std::get<3>(key), target.phase_block,
                                                 target.subrange);

    // Can't lean on create_path(): PackedGraph throws on a duplicate, HashGraph
    // leaves the old path unreachable by name, and VG just appends to it. So check here.
    if (dest->has_path(target.name)) {
        bool is_own_fragment = false;
        for (const Fragment& f : run) {
            if (dest->get_path_name(f.handle) == target.name) {
                is_own_fragment = true;
                break;
            }
        }
        if (!is_own_fragment) {
            // A path with this name has the same GroupKey and range, so it is in this run.
            throw std::logic_error("merged path name collides with a path outside its run");
        }
    }
    return target;
}

GraphCombiner::FragmentMerger::JoinedSteps GraphCombiner::FragmentMerger::join_steps(const vector<Fragment>& run,
                                                     const MergedPath& target) const {
    // Save each fragment's node steps into routes.
    vector<vector<handle_t>> routes;
    routes.reserve(run.size());
    for (const Fragment& f : run) {
        vector<handle_t> steps;
        for (handle_t h : dest->scan_path(f.handle)) {
            steps.push_back(h);
        }
        routes.push_back(std::move(steps));
    }

    JoinedSteps joined;
    size_t merged_length = 0;
    const vector<handle_t>* previous = nullptr;
    for (const vector<handle_t>& steps : routes) {
        if (steps.empty()) {
            continue;
        }
        // `skip` is how many steps at the start of `steps` repeat the end of `previous`.
        size_t skip = 0;
        if (previous != nullptr) {
            skip = repeated_steps(*previous, steps);
            if (skip == 0) {
                // Nothing shared, so they abut and the graph must say so.
                joined.edges.emplace_back(previous->back(), steps.front());
            }
        }
        for (size_t k = skip; k < steps.size(); ++k) {
            joined.steps.push_back(steps[k]);
            merged_length += dest->get_length(steps[k]);
        }
        previous = &steps;
    }

    // Overlap not covered by shared steps would be spelled twice.
    if (merged_length != target.subrange.second - target.subrange.first) {
        stringstream message;
        message << "Fragments merged as \"" << target.name << "\" spell "
                << merged_length << " bp, but their coordinates span "
                << (target.subrange.second - target.subrange.first) << " bp. Pieces of one path "
                << "can only overlap on nodes they share.";
        if (combiner.phase_block_is_offset) {
            message << " Phase blocks are read as offsets; are they block numbers instead?";
        }
        throw FragmentMergeError(message.str());
    }
    return joined;
}

size_t GraphCombiner::FragmentMerger::repeated_steps(const vector<handle_t>& previous, const vector<handle_t>& next) {
    // Try the longest length first, so the longest repeat wins.
    size_t most = std::min(previous.size(), next.size());
    for (size_t len = most; len >= 1; --len) {
        bool same = true;
        for (size_t k = 0; k < len; ++k) {
            if (previous[previous.size() - len + k] != next[k]) {
                same = false;
                break;
            }
        }
        if (same) {
            return len;
        }
    }
    return 0;
}

void GraphCombiner::FragmentMerger::write_merged_path(const GroupKey& key, const vector<Fragment>& run,
                                      const MergedPath& target, const JoinedSteps& joined) {
    for (const Fragment& f : run) {
        dest->destroy_path(f.handle);
    }
    for (const auto& [from, to] : joined.edges) {
        dest->create_edge(from, to);
    }
    // split_into_runs made sure the fragments agree on circularity.
    path_handle_t merged = dest->create_path(std::get<0>(key), std::get<1>(key), std::get<2>(key),
                                            std::get<3>(key), target.phase_block, target.subrange,
                                            run.front().is_circular);
    for (handle_t h : joined.steps) {
        dest->append_step(merged, h);
    }

    combiner.logger.info() << "Wrote " << run.size()
                  << (run.size() == 1 ? " fragment" : " fragments")
                  << " as \"" << target.name << "\"" << endl;
}

void GraphCombiner::FragmentMerger::merge() {

    map<GroupKey, vector<Fragment>> groups = collect_fragments();

    for (auto& [key, frags] : groups) {
        if (frags.size() <= 1) {
            // Nothing to merge, and nothing to rename: a lone path is untouched.
            continue;
        }
        vector<vector<Fragment>> runs = split_into_runs(key, std::move(frags));
        for (const vector<Fragment>& run : runs) {
            // Both of these can throw, so they run before dest is changed.
            MergedPath target = describe_merged_path(key, run);
            JoinedSteps joined = join_steps(run, target);
            write_merged_path(key, run, target, joined);
        }
    }
}

void GraphCombiner::merge_path_fragments() {
    FragmentMerger(*this, dest.get()).merge();
}

}
