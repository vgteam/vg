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

unique_ptr<MutablePathDeletableHandleGraph> GraphCombiner::combine(vector<Input>&& inputs) {

    // Combining no graphs gives an empty graph.
    if (inputs.empty()) {
        return make_unique<bdsg::HashGraph>();
    }

    // Check each input: every subrange end must match the path's sequence length, and no piece of a longer path is circular.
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

    merge_pieces();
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
        vector<string> crossing_path_names;
        // Whether the seam fuses nodes; decide_fusing decides.
        bool fusing = false;

        // Cut off the overlap of each path that goes on from the left chunk, shift those paths' start coordinates to match,
        // and decide whether the two nodes that meet at the seam are fused, so the chunks can be joined end to end.
        if (!is_first_of_ref) {
            const SeamState& running = found->second;
            map<path_handle_t, int64_t> overlaps = path_overlaps(chunk, running);
            trim_overlap(chunk, overlaps);

            // Two pieces of one path crossing the seam would make shift_starts collide on a name.
            check_one_piece_crosses(chunk, overlaps);

            // Trimming moves each start forward by its overlap.
            vector<path_handle_t> crossing_paths = shift_starts(chunk, overlaps);
            fusing = decide_fusing(chunk, running, crossing_paths);
            if (fusing) {
                // Fusing joins each path's first node onto the end node, so its start moves back by that node's length.
                map<path_handle_t, int64_t> back_shifts;
                for (path_handle_t p : crossing_paths) {
                    back_shifts[p] = -(int64_t)dest->get_length(running.end);
                }
                crossing_paths = shift_starts(chunk, back_shifts);
            }
            for (path_handle_t p : crossing_paths) {
                crossing_path_names.push_back(chunk.graph->get_path_name(p));
            }
            if (fuse && !fusing) {
                logger.info() << "Joining \"" << running.last_input_name << "\" and \"" << chunk.name
                              << "\" with edges, since their seam cannot be fused." << endl;
            }
            // Trimming can divide the reference path's last node, so read it again.
            handle_t ref_end = describe_reference(chunk).end_handle;
            ref_end_id = chunk.graph->get_id(ref_end);
            end_is_reverse = chunk.graph->get_is_reverse(ref_end);
        }

        // Note the name of each path's last piece, for the next chunk to join onto. This comes after trimming,
        // which can destroy paths and rename the ones it shifts, and before ingest(), which frees the chunk's graph.
        map<GroupKey, string> last_piece_names;
        if (!is_last_of_ref) {
            for (const auto& [key, piece] : last_pieces(chunk)) {
                last_piece_names[key] = chunk.graph->get_path_name(piece);
            }
        }

        // ingest() shifts the chunk's node IDs, so look up its reference path's last node in dest
        // by its shifted ID, then join the chunk onto the end of the base path built so far.
        int64_t shift = ingest(chunk);

        handle_t chunk_ref_end = dest->get_handle((nid_t)((int64_t)ref_end_id + shift),
                                                 end_is_reverse);
        handle_t new_end = chunk_ref_end;
        if (!is_first_of_ref) {
            new_end = connect_seam(found->second, crossing_path_names, chunk_ref_end, fusing);
        }

        // After combining this chunk into dest, update each path's last piece in it, for the next chunk to join onto.
        map<GroupKey, path_handle_t> path_ends = find_paths_in_dest(last_piece_names);

        // Update the SeamState for this chunk.
        seams[chunk.ref.base_path_key] = SeamState{new_end, chunk.name, std::move(path_ends)};
    }
}

map<GraphCombiner::GroupKey, path_handle_t>
GraphCombiner::find_paths_in_dest(const map<GroupKey, string>& names) const {
    map<GroupKey, path_handle_t> path_ends;
    for (const auto& [key, name] : names) {
        path_handle_t path = dest->get_path_handle(name);
        if (dest->is_empty(path)) {
            // An empty piece has no last node to join from.
            continue;
        }
        path_ends[key] = path;
    }
    return path_ends;
}

void GraphCombiner::validate_input(const Input& input) const {
    const MutablePathDeletableHandleGraph& graph = *input.graph;
    graph.for_each_path_handle([&](const path_handle_t& path) {
        subrange_t subrange = graph.get_subrange(path);
        // Only a whole path can be circular. A subrange, or a start past 0, marks a path as part of a longer one.
        size_t phase_block = graph.get_phase_block(path);
        bool is_part = subrange != PathMetadata::NO_SUBRANGE
            || (phase_block_is_offset && phase_block != PathMetadata::NO_PHASE_BLOCK && phase_block != 0);
        if (is_part && graph.get_is_circular(path)) {
            stringstream message;
            message << "Path \"" << graph.get_path_name(path) << "\" in \"" << input.name
                    << "\" is part of a longer path, so it cannot be circular.";
            throw InputConflictError(message.str());
        }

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

        check_overlap_between_chunks(left, chunk);
    }
}

void GraphCombiner::check_overlap_between_chunks(const Chunk& left, const Chunk& right) const {
    const MutablePathDeletableHandleGraph& rg = *right.graph;

    // Each path's pieces in the left chunk.
    auto left_pieces = pieces_by_path(*left.graph);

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
                                       const vector<path_handle_t>& pieces) const {
    const MutablePathDeletableHandleGraph& lg = *left.graph;
    const MutablePathDeletableHandleGraph& rg = *right.graph;
    offset_t right_start = path_start_offset(rg.get_subrange(p), rg.get_phase_block(p));

    // Find the path's piece in the left chunk that ends last. Only that piece may overlap the path's piece in the right chunk;
    // throw if more than one piece does.
    path_handle_t last = pieces.front();
    offset_t last_end = path_end_offset(lg, last);
    size_t past_start = 0;
    for (path_handle_t piece : pieces) {
        offset_t end = path_end_offset(lg, piece);
        if (last_end < end) {
            last = piece;
            last_end = end;
        }
        if (end > right_start) {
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

    int64_t overlap = (int64_t)last_end - (int64_t)right_start;
    if (overlap <= 0) {
        // Skip checking for a sequence match because there's no overlap
        return;
    }
    // Trimming removes the overlap from the right piece, so the left piece cannot start after the right piece does.
    offset_t left_start = path_start_offset(lg.get_subrange(last), lg.get_phase_block(last));
    if (left_start > right_start) {
        stringstream message;
        message << "Path \"" << rg.get_path_name(p) << "\" in \"" << right.name
                << "\" starts at offset " << right_start << ", but its piece \""
                << lg.get_path_name(last) << "\" in \"" << left.name
                << "\" only starts at offset " << left_start << ". Trimming would drop the "
                << (left_start - right_start) << " bp between them, which only the right chunk has.";
        throw ChunkOverlapError(message.str());
    }
    // Both pieces must spell the same sequence in the overlap.
    string from_left = path_suffix(lg, last, (size_t)overlap);
    string from_right = path_prefix(rg, p, (size_t)overlap);
    size_t shared = std::min(from_left.size(), from_right.size());
    size_t at = 0;
    while (at < shared && from_left[at] == from_right[at]) {
        ++at;
    }
    if (at < shared) {
        stringstream message;
        message << "Path \"" << rg.get_path_name(p) << "\" in \"" << right.name
                << "\" overlaps its piece \"" << lg.get_path_name(last)
                << "\" in \"" << left.name << "\" by " << overlap
                << " bp, but they first differ at base " << (at + 1) << " of the overlap: \""
                << left.name << "\" has " << from_left[at] << " and \""
                << right.name << "\" has " << from_right[at]
                << ". Trimming drops the right piece's copy of the overlap, "
                << "so the two have to spell the same sequence.";
        throw ChunkOverlapError(message.str());
    }
}

map<GraphCombiner::GroupKey, vector<path_handle_t>>
GraphCombiner::pieces_by_path(const PathHandleGraph& graph) const {
    map<GroupKey, vector<path_handle_t>> pieces;
    graph.for_each_path_handle([&](const path_handle_t& p) {
        pieces[group_key_of(graph, p)].push_back(p);
    });
    return pieces;
}

map<GraphCombiner::GroupKey, path_handle_t>
GraphCombiner::last_pieces(const Chunk& chunk) const {
    map<GroupKey, path_handle_t> last;
    for (const auto& [key, pieces] : pieces_by_path(*chunk.graph)) {
        path_handle_t latest = pieces.front();
        offset_t latest_end = path_end_offset(*chunk.graph, latest);
        for (path_handle_t piece : pieces) {
            offset_t end = path_end_offset(*chunk.graph, piece);
            if (latest_end < end) {
                latest = piece;
                latest_end = end;
            }
        }
        last[key] = latest;
    }
    return last;
}

void GraphCombiner::trim_overlap(Chunk& chunk, map<path_handle_t, int64_t>& overlaps) {
    cut_at_overlap_ends(chunk, overlaps);
    destroy_unvisited(chunk, pop_overlap(chunk, overlaps));
}

map<path_handle_t, int64_t> GraphCombiner::path_overlaps(const Chunk& chunk, const SeamState& left) const {
    const MutablePathDeletableHandleGraph& graph = *chunk.graph;
    map<path_handle_t, int64_t> overlaps;
    graph.for_each_path_handle([&](const path_handle_t& p) {
        // An empty path has no first node to join to, so it does not cross the seam.
        if (graph.is_empty(p)) {
            return;
        }
        if (auto found = left.path_ends.find(group_key_of(graph, p)); found != left.path_ends.end()) {
            offset_t start = path_start_offset(graph.get_subrange(p), graph.get_phase_block(p));
            int64_t overlap = (int64_t)path_end_offset(*dest, found->second) - (int64_t)start;
            // A path with a gap before it does not cross the seam.
            if (overlap >= 0) {
                overlaps[p] = overlap;
            }
        }
    });
    return overlaps;
}

void GraphCombiner::cut_at_overlap_ends(Chunk& chunk, const map<path_handle_t, int64_t>& overlaps) {
    MutablePathDeletableHandleGraph* graph = chunk.graph.get();

    // Where to cut each node, as offsets along its forward strand.
    map<nid_t, set<size_t>> cuts;
    for (const auto& [path, path_overlap] : overlaps) {
        if (path_overlap <= 0) {
            continue;
        }
        auto overlap = (size_t)path_overlap;
        size_t covered = 0;
        for (handle_t h : graph->scan_path(path)) {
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

set<nid_t> GraphCombiner::pop_overlap(Chunk& chunk, map<path_handle_t, int64_t>& overlaps) {
    MutablePathDeletableHandleGraph* graph = chunk.graph.get();
    set<nid_t> popped;
    for (auto it = overlaps.begin(); it != overlaps.end(); ) {
        path_handle_t path = it->first;
        if (it->second <= 0) {
            ++it;
            continue;
        }
        auto overlap = (size_t)it->second;

        // If the whole path lies in its overlap, destroy it and note its nodes; if it is a reference path, throw an error.
        if (get_path_length(graph, path) <= overlap) {
            if (graph->get_sense(path) == PathSense::REFERENCE) {
                stringstream message;
                message << "Reference path \"" << graph->get_path_name(path) << "\" in \""
                        << chunk.name << "\" lies entirely in the overlap with the chunk to its left, "
                        << "so the chunk adds nothing to its base path.";
                throw ChunkOverlapError(message.str());
            }
            for (handle_t h : graph->scan_path(path)) {
                popped.insert(graph->get_id(h));
            }
            graph->destroy_path(path);
            it = overlaps.erase(it);
            continue;
        }

        // Nodes were already divided where the overlap ends, so pop whole steps off the path's front until the overlap is gone, noting their nodes.
        size_t removed = 0;
        while (removed < overlap) {
            handle_t h = graph->get_handle_of_step(graph->path_begin(path));
            removed += graph->get_length(h);
            popped.insert(graph->get_id(h));
            graph->pop_front_step(path);
        }
        if (removed != overlap) {
            throw std::logic_error("a path's overlap does not end on a node boundary");
        }
        ++it;
    }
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
                                  const vector<path_handle_t>& crossing_paths) const {
    if (!fuse) {
        return false;
    }

    // Left side: every path ends on the base path's end node, every visit to that node ends its path,
    // and no edge leaves its right side.
    for (const auto& [key, piece] : left.path_ends) {
        if (dest->get_handle_of_step(dest->path_back(piece)) != left.end) {
            return false;
        }
    }
    // A path's earlier pieces stay separate in dest until merge_pieces, so after an
    // earlier fuse, an older piece can end on this node too. Only a visit that goes on stops fusing.
    bool only_ends = true;
    dest->for_each_step_on_handle(left.end, [&](const step_handle_t& step) {
        only_ends = !dest->has_next_step(step);
        return only_ends;
    });
    if (!only_ends) {
        return false;
    }
    size_t right_edges = 0;
    dest->follow_edges(left.end, false, [&](const handle_t&) { ++right_edges; });
    if (right_edges > 0) {
        return false;
    }

    // Right side: every path from the left goes on here, all from one node, nothing else
    // visits that node, and no edge reaches its left side.
    const MutablePathDeletableHandleGraph& graph = *chunk.graph;
    vector<handle_t> starts;
    for (path_handle_t path : crossing_paths) {
        starts.push_back(graph.get_handle_of_step(graph.path_begin(path)));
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

vector<path_handle_t> GraphCombiner::shift_starts(Chunk& chunk, const map<path_handle_t, int64_t>& shifts) const {
    MutablePathDeletableHandleGraph* graph = chunk.graph.get();
    vector<path_handle_t> shifted;
    for (const auto& [p, shift] : shifts) {
        if (shift == 0) {
            shifted.push_back(p);
            continue;
        }
        subrange_t subrange = graph->get_subrange(p);
        size_t phase_block = graph->get_phase_block(p);
        if (auto start = (int64_t)path_start_offset(subrange, phase_block); start + shift < 0) {
            stringstream message;
            message << "Path \"" << graph->get_path_name(p) << "\" in \"" << chunk.name
                    << "\" starts at offset " << start << ", but joining it on moves it back by "
                    << -shift << " bp, which would put its start before 0. Its "
                    << "coordinates do not match the chunk to its left.";
            throw ChunkOverlapError(message.str());
        }
        if (subrange != PathMetadata::NO_SUBRANGE) {
            subrange.first = (offset_t)((int64_t)subrange.first + shift);
        } else if (phase_block_is_offset && phase_block != PathMetadata::NO_PHASE_BLOCK) {
            phase_block = (size_t)((int64_t)phase_block + shift);
        } else {
            subrange = subrange_t{(offset_t)shift, PathMetadata::NO_END_POSITION};
        }
        // Read everything else, and the steps, before destroying the path.
        PathSense sense = graph->get_sense(p);
        string sample = graph->get_sample_name(p);
        string locus = graph->get_locus_name(p);
        size_t haplotype = graph->get_haplotype(p);
        bool is_circular = graph->get_is_circular(p);
        vector<handle_t> steps;
        for (handle_t h : graph->scan_path(p)) {
            steps.push_back(h);
        }
        graph->destroy_path(p);
        path_handle_t rebuilt = graph->create_path(sense, sample, locus, haplotype, phase_block, subrange, is_circular);
        for (handle_t h : steps) {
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

void GraphCombiner::check_one_piece_crosses(const Chunk& chunk, const map<path_handle_t, int64_t>& overlaps) const {
    const MutablePathDeletableHandleGraph& graph = *chunk.graph;
    map<GroupKey, path_handle_t> crossing;
    for (const auto& [p, overlap] : overlaps) {
        if (auto [it, added] = crossing.try_emplace(group_key_of(graph, p), p); !added) {
            stringstream message;
            message << "\"" << chunk.name << "\" has two pieces of one path that cross the seam: \""
                    << graph.get_path_name(it->second) << "\" and \"" << graph.get_path_name(p)
                    << "\". Only one piece of a path can meet the chunk to its left.";
            throw ChunkOverlapError(message.str());
        }
    }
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
                                     const vector<string>& crossing_path_names,
                                     handle_t chunk_end, bool fusing) {

    if (!fusing) {
        // Join each path's last node on the left to its first node in the chunk, once per pair.
        for (const string& name : crossing_path_names) {
            path_handle_t path = dest->get_path_handle(name);
            path_handle_t left_piece = base_path_end.path_ends.at(group_key_of(*dest, path));
            handle_t left = dest->get_handle_of_step(dest->path_back(left_piece));
            handle_t right = dest->get_handle_of_step(dest->path_begin(path));
            if (!dest->has_edge(left, right)) {
                dest->create_edge(left, right);
            }
        }
        return chunk_end;
    }

    // decide_fusing made sure every crossing path goes from the base path's end node to one node.
    handle_t left = base_path_end.end;
    handle_t chunk_start = dest->get_handle_of_step(
        dest->path_begin(dest->get_path_handle(crossing_path_names.front())));

    // Note the end node before fusing, then fuse; fuse_nodes throws if it cannot, which means decide_fusing was wrong.
    bool ref_ends_at_seam = (dest->get_id(chunk_end) == dest->get_id(chunk_start));
    handle_t fused;
    try {
        fused = algorithms::fuse_nodes(dest.get(), left, chunk_start);
    } catch (const std::invalid_argument&) {
        throw std::logic_error("decide_fusing allowed fusing two nodes that cannot be fused");
    }
    max_node_id = std::max(max_node_id, (int64_t)dest->get_id(fused));
    return ref_ends_at_seam ? fused : chunk_end;
}

void GraphCombiner::merge_pieces() {
    for (auto& [key, pieces] : pieces_by_path(*dest)) {
        if (pieces.size() <= 1) {
            // Nothing to merge, and nothing to rename: a lone path is untouched.
            continue;
        }
        // validate_input rejects a circular path with a subrange or a start past 0, but one starting at 0 can still share its GroupKey with other pieces.
        for (path_handle_t p : pieces) {
            if (dest->get_is_circular(p)) {
                stringstream message;
                message << "Path \"" << dest->get_path_name(p) << "\" is circular, so it is a whole path, "
                        << "but the inputs also hold other pieces of it.";
                throw InputConflictError(message.str());
            }
        }
        for (const vector<path_handle_t>& run : split_into_runs(key, std::move(pieces))) {
            merge_run(key, run);
        }
    }
}

vector<vector<path_handle_t>>
GraphCombiner::split_into_runs(const GroupKey& key, vector<path_handle_t> pieces) const {
    PathSense sense = std::get<0>(key);
    auto start_on_path = [&](path_handle_t p) {
        return path_start_offset(dest->get_subrange(p), dest->get_phase_block(p));
    };
    std::ranges::sort(pieces, [&](path_handle_t a, path_handle_t b) { return start_on_path(a) < start_on_path(b); });

    vector<vector<path_handle_t>> runs(1, vector{pieces.front()});
    // Fusing lengthens a left piece's last node, so start plus length can overshoot its end.
    // path_end_offset prefers the subrange end, and any overshoot ends inside the next piece.
    offset_t covered_end = path_end_offset(*dest, pieces.front());
    for (size_t i = 1; i < pieces.size(); ++i) {
        if (offset_t next_start = start_on_path(pieces[i]); covered_end < next_start) {
            if (sense == PathSense::REFERENCE) {
                stringstream message;
                message << "Gap of " << (next_start - covered_end) << " bp before piece \""
                        << dest->get_path_name(pieces[i]) << "\"; the pieces before it only reach offset "
                        << covered_end << ". A reference path cannot have gaps.";
                throw PieceMergeError(message.str());
            }
            logger.info() << "Gap of " << (next_start - covered_end) << " bp before piece \""
                          << dest->get_path_name(pieces[i]) << "\"; it is kept as a separate path." << endl;
            runs.emplace_back();
        }
        runs.back().push_back(pieces[i]);
        covered_end = std::max(covered_end, path_end_offset(*dest, pieces[i]));
    }
    return runs;
}

void GraphCombiner::merge_run(const GroupKey& key, const vector<path_handle_t>& run) {
    const auto& [sense, sample, locus, haplotype, group_phase_block] = key;

    // HAPLOTYPE requires a phase block. Keep the group's own; treating phase blocks
    // as coordinates added it to the subrange, so 0 is used there.
    size_t phase_block = PathMetadata::NO_PHASE_BLOCK;
    if (sense == PathSense::HAPLOTYPE) {
        phase_block = (group_phase_block == PathMetadata::NO_PHASE_BLOCK) ? 0 : group_phase_block;
    }
    subrange_t subrange = merged_subrange(run);
    string name = PathMetadata::create_path_name(sense, sample, locus, haplotype, phase_block, subrange);

    // Can't lean on create_path(): PackedGraph throws on a duplicate, HashGraph
    // leaves the old path unreachable by name, and VG just appends to it. So check here.
    if (dest->has_path(name)
        && std::ranges::none_of(run, [&](path_handle_t p) { return dest->get_path_name(p) == name; })) {
        // A path with this name has the same GroupKey and range, so it is in this run.
        throw std::logic_error("merged path name collides with a path outside its run");
    }

    // Where pieces overlap on nodes they do not share, the overlap is spelled twice and the length does not match.
    vector<handle_t> steps = join_steps(run);
    size_t merged_length = 0;
    for (handle_t h : steps) {
        merged_length += dest->get_length(h);
    }
    if (merged_length != subrange.second - subrange.first) {
        stringstream message;
        message << "Pieces merged as \"" << name << "\" spell " << merged_length
                << " bp, but their coordinates span " << (subrange.second - subrange.first)
                << " bp. Pieces of one path can only overlap on nodes they share.";
        if (phase_block_is_offset) {
            message << " Phase blocks are read as offsets; are they block numbers instead?";
        }
        throw PieceMergeError(message.str());
    }

    // Everything that can throw is done, so change dest.
    for (path_handle_t p : run) {
        dest->destroy_path(p);
    }
    path_handle_t merged = dest->create_path(sense, sample, locus, haplotype, phase_block, subrange, false);
    for (size_t i = 0; i < steps.size(); ++i) {
        // Where one piece ends and the next starts with no step in common, dest needs an edge.
        if (i > 0 && !dest->has_edge(steps[i - 1], steps[i])) {
            dest->create_edge(steps[i - 1], steps[i]);
        }
        dest->append_step(merged, steps[i]);
    }

    logger.info() << "Wrote " << run.size() << " pieces as \"" << name << "\"" << endl;
}

subrange_t GraphCombiner::merged_subrange(const vector<path_handle_t>& run) const {
    offset_t end = 0;
    for (path_handle_t p : run) {
        end = std::max(end, path_end_offset(*dest, p));
    }
    return subrange_t{path_start_offset(dest->get_subrange(run.front()), dest->get_phase_block(run.front())), end};
}

vector<handle_t> GraphCombiner::join_steps(const vector<path_handle_t>& run) const {
    vector<handle_t> joined;
    vector<handle_t> previous;
    for (path_handle_t p : run) {
        vector<handle_t> steps;
        for (handle_t h : dest->scan_path(p)) {
            steps.push_back(h);
        }
        if (steps.empty()) {
            continue;
        }
        // `skip` is how many steps at the start of `steps` repeat the end of `previous`.
        size_t skip = previous.empty() ? 0 : repeated_steps(previous, steps);
        joined.insert(joined.end(), steps.begin() + skip, steps.end());
        previous = std::move(steps);
    }
    return joined;
}

size_t GraphCombiner::repeated_steps(const vector<handle_t>& previous, const vector<handle_t>& next) {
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

}
