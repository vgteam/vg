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

offset_t GraphCombiner::piece_start_offset(const subrange_t& subrange,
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

GraphCombiner::PathKey GraphCombiner::path_key(const PathHandleGraph& graph,
                                               const path_handle_t& path) const {
    // If phase blocks are coordinates, the key leaves them out.
    size_t phase_block = graph.get_phase_block(path);

    return PathKey{graph.get_sense(path),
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

    // Check each input: every subrange end must match the path's sequence length, and no piece of a longer path is circular.
    for (const Input& in : inputs) {
        validate_input(in);
    }

    if (seam_policy != SeamPolicy::COORD_TRIM) {
        // Non-trim modes copy each input's nodes, edges and paths into the graph combined so far, in turn.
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
    // Describe each input's reference path, sort by base path then start offset, and check the chunks can be joined.
    vector<Chunk> chunks;
    chunks.reserve(inputs.size());
    for (Input& in : inputs) {
        ReferenceDescription ref = describe_reference(in);
        chunks.push_back(Chunk{std::move(in), std::move(ref)});
    }
    sort_by_base_path_offset(chunks);

    // Determine whether a chunk is its base path's first or last after sorting.
    auto is_first_of_ref = [&](size_t i) {
        return i == 0 || chunks[i - 1].ref.base_path_key != chunks[i].ref.base_path_key;
    };
    auto is_last_of_ref = [&](size_t i) {
        return i + 1 == chunks.size() || chunks[i + 1].ref.base_path_key != chunks[i].ref.base_path_key;
    };

    if (anchors) {
        for (size_t i = 0; i < chunks.size(); ++i) {
            clip_to_anchors(chunks[i], is_first_of_ref(i), is_last_of_ref(i));
            // Clipping may move the reference path's start or end, so describe it again.
            chunks[i].ref = describe_reference(chunks[i]);
        }
    }
    validate_chunks(chunks);

    for (size_t i = 0; i < chunks.size(); ++i) {
        Chunk& chunk = chunks[i];

        // Path handles do not survive the copy into dest, so keep names.
        vector<string> crossing_path_names;
        bool fusing = false;

        if (!is_first_of_ref(i)) {
            const map<PathKey, path_handle_t>& left_pieces = last_pieces_by_base_path.at(chunk.ref.base_path_key);
            // Find each path's overlap with the graph combined so far, and cut it off.
            map<path_handle_t, int64_t> overlaps = path_overlaps(chunk, left_pieces);
            if (!lenient) {
                check_strict_seam(chunk, left_pieces, chunks[i - 1].name, overlaps);
            }
            trim_overlap(chunk, overlaps);

            // A path can go on past the seam as only one piece; multiple pieces could end up with the same name,
            // and the left piece would be joined to multiple pieces.
            check_one_piece_crosses(chunk, overlaps);

            // Trimming moves each start forward by its overlap.
            vector<path_handle_t> crossing_paths = shift_coordinates(chunk, overlaps);
            fusing = decide_fusing(chunk, left_pieces, crossing_paths);
            if (fusing) {
                // Fusing moves each start back by the length of the left seam node.
                handle_t left_end = dest->get_handle_of_step(dest->path_back(left_pieces.begin()->second));
                map<path_handle_t, int64_t> back_shifts;
                for (path_handle_t p : crossing_paths) {
                    back_shifts[p] = -(int64_t)dest->get_length(left_end);
                }
                crossing_paths = shift_coordinates(chunk, back_shifts);
            }
            for (path_handle_t p : crossing_paths) {
                crossing_path_names.push_back(chunk.graph->get_path_name(p));
            }
            if (fuse && !fusing) {
                logger.info() << "Joining \"" << chunks[i - 1].name << "\" and \"" << chunk.name
                              << "\" with edges, since their seam cannot be fused." << endl;
            }
        }

        // Note the name of each path's last piece in this chunk, to find it in the graph combined so far after ingest.
        map<PathKey, string> last_piece_names;
        if (!is_last_of_ref(i)) {
            for (const auto& [key, piece] : last_pieces(chunk)) {
                last_piece_names[key] = chunk.graph->get_path_name(piece);
            }
        }

        // Copy the chunk's nodes, edges and paths into the graph combined so far.
        ingest(chunk);
        if (!is_first_of_ref(i)) {
            // Join the trimmed chunk onto its base path at the seam.
            connect_seam(last_pieces_by_base_path.at(chunk.ref.base_path_key), crossing_path_names, fusing);
        }

        // Update each path's last piece in the graph combined so far, for the next chunk to join onto.
        last_pieces_by_base_path[chunk.ref.base_path_key] = find_paths_in_dest(last_piece_names);
    }
}

map<GraphCombiner::PathKey, path_handle_t>
GraphCombiner::find_paths_in_dest(const map<PathKey, string>& names) const {
    map<PathKey, path_handle_t> path_ends;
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

        // Check that the subrange end matches the path's actual sequence length.
        if (subrange == PathMetadata::NO_SUBRANGE
            || subrange.second == PathMetadata::NO_END_POSITION) {
            return;  // A path with no subrange end has no claimed length to check.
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
    ref.start_offset = piece_start_offset(input.graph->get_subrange(path),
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

        // Neighbouring chunks' reference paths must meet or overlap, with no gap between them.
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

        // Each path's pieces in the two chunks must line up, so its overlap can be cut off the right chunk without changing its sequence.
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
        auto found = left_pieces.find(path_key(rg, p));
        if (found != left_pieces.end()) {
            // This path's overlap must be able to be cut off the right chunk without changing its sequence.
            check_path_overlap(left, right, p, found->second);
        }
    });
}

void GraphCombiner::check_path_overlap(const Chunk& left, const Chunk& right, const path_handle_t& p,
                                       const vector<path_handle_t>& pieces) const {
    const MutablePathDeletableHandleGraph& lg = *left.graph;
    const MutablePathDeletableHandleGraph& rg = *right.graph;
    offset_t right_start = piece_start_offset(rg.get_subrange(p), rg.get_phase_block(p));

    // Find the path's piece in the left chunk that ends last. Only that piece may overlap the path's piece in the right chunk;
    // throw if more than one piece does.
    path_handle_t last = pieces.front();
    offset_t last_end = piece_end_offset(lg, last);
    size_t past_start = 0;
    for (path_handle_t piece : pieces) {
        offset_t end = piece_end_offset(lg, piece);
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
        // With no overlap, there is no sequence to compare.
        return;
    }
    // If the left piece starts after the right piece, cutting the overlap off the right piece would lose
    // the right piece's sequence before the left piece starts.
    offset_t left_start = piece_start_offset(lg.get_subrange(last), lg.get_phase_block(last));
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

map<GraphCombiner::PathKey, vector<path_handle_t>>
GraphCombiner::pieces_by_path(const PathHandleGraph& graph) const {
    map<PathKey, vector<path_handle_t>> pieces;
    graph.for_each_path_handle([&](const path_handle_t& p) {
        pieces[path_key(graph, p)].push_back(p);
    });
    return pieces;
}

map<GraphCombiner::PathKey, path_handle_t>
GraphCombiner::last_pieces(const Chunk& chunk) const {
    map<PathKey, path_handle_t> last;
    for (const auto& [key, pieces] : pieces_by_path(*chunk.graph)) {
        path_handle_t latest = pieces.front();
        offset_t latest_end = piece_end_offset(*chunk.graph, latest);
        for (path_handle_t piece : pieces) {
            offset_t end = piece_end_offset(*chunk.graph, piece);
            if (latest_end < end) {
                latest = piece;
                latest_end = end;
            }
        }
        last[key] = latest;
    }
    return last;
}

void GraphCombiner::clip_to_anchors(Chunk& chunk, bool is_first, bool is_last) const {
    // A base path in one chunk has no seam to cut at.
    if (is_first && is_last) {
        return;
    }
    auto [front, back] = calculate_anchor_clips(chunk, is_first, is_last);
    trim_overlap(chunk, front, back);
    shift_coordinates(chunk, front, back);
}

pair<map<path_handle_t, int64_t>, map<path_handle_t, int64_t>>
GraphCombiner::calculate_anchor_clips(const Chunk& chunk, bool is_first, bool is_last) const {
    const MutablePathDeletableHandleGraph& graph = *chunk.graph;

    // For each haplotype, record which path the anchors of this chunk lie on.
    map<string, map<size_t, path_handle_t>> anchors_by_haplotype;
    graph.for_each_path_handle([&](const path_handle_t& p) {
        if (graph.get_sense(p) == PathSense::GENERIC || graph.is_empty(p)) {
            return;
        }
        // The path's haplotype, such as HG002.1, is the key to get its anchors in the AnchorTable.
        string key = graph.get_sample_name(p);
        if (size_t haplotype = graph.get_haplotype(p); haplotype != PathMetadata::NO_HAPLOTYPE) {
            key += "." + to_string(haplotype);
        }
        auto found = anchors->find(key);
        if (found == anchors->end()) {
            stringstream message;
            message << "Path \"" << graph.get_path_name(p) << "\" in \"" << chunk.name
                    << "\" belongs to haplotype \"" << key << "\", which has no anchors listed.";
            throw AnchorError(message.str());
        }
        map<size_t, path_handle_t>& chunk_anchors = anchors_by_haplotype[key];
        offset_t start = piece_start_offset(graph.get_subrange(p), graph.get_phase_block(p));
        offset_t end = piece_end_offset(graph, p);
        string locus = graph.get_locus_name(p);
        for (size_t anchor_index = 0; anchor_index < found->second.size(); ++anchor_index) {
            const Anchor& anchor = found->second[anchor_index];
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
            if (!chunk_anchors.emplace(anchor_index, p).second) {
                stringstream message;
                message << "Anchor " << anchor.contig << ":" << anchor.start << "-" << anchor.end
                        << " of haplotype \"" << key << "\" lies on both path \""
                        << graph.get_path_name(chunk_anchors.at(anchor_index)) << "\" and path \""
                        << graph.get_path_name(p) << "\" in \"" << chunk.name << "\".";
                throw AnchorError(message.str());
            }
        }
    });

    // Chunks in the middle have two anchors; the first and last chunks have only one.
    size_t expected = (is_first || is_last) ? 1 : 2;
    map<path_handle_t, int64_t> front;
    map<path_handle_t, int64_t> back;
    // For each haplotype, calculate how many bp to trim before its first anchor and after its last anchor in this chunk.
    for (const auto& [key, chunk_anchors] : anchors_by_haplotype) {
        // A haplotype with no anchor in the chunk is left alone.
        if (chunk_anchors.empty()) {
            continue;
        }
        if (chunk_anchors.size() != expected) {
            stringstream message;
            message << "Haplotype \"" << key << "\" has " << chunk_anchors.size() << " anchors in \""
                    << chunk.name << "\", but it is cut at " << expected << " there.";
            throw AnchorError(message.str());
        }
        if (!is_first) {
            const auto& [anchor_index, path] = *chunk_anchors.begin();
            const Anchor& anchor = anchors->at(key)[anchor_index];
            front[path] = anchor.start - piece_start_offset(graph.get_subrange(path), graph.get_phase_block(path));
            back.try_emplace(path, 0);
        }
        if (!is_last) {
            const auto& [anchor_index, path] = *chunk_anchors.rbegin();
            const Anchor& anchor = anchors->at(key)[anchor_index];
            back[path] = piece_end_offset(graph, path) - anchor.end;
            front.try_emplace(path, 0);
        }
    }

    for (const auto& [p, clipped] : front) {
        if (graph.get_sense(p) == PathSense::REFERENCE
            && clipped + back.at(p) >= (int64_t)get_path_length(&graph, p)) {
            stringstream message;
            message << "Reference path \"" << graph.get_path_name(p) << "\" in \"" << chunk.name
                    << "\" has nothing left between its anchors.";
            throw AnchorError(message.str());
        }
    }
    return {front, back};
}

GraphCombiner::NodeCuts GraphCombiner::find_cuts(const PathHandleGraph& graph,
                                                 const vector<pair<path_handle_t, size_t>>& path_offsets) {
    NodeCuts cuts;
    for (const auto& [path, offset] : path_offsets) {
        size_t covered = 0;
        for (handle_t h : graph.scan_path(path)) {
            // The offset is already between two nodes, or at the path's start.
            if (covered == offset) {
                break;
            }
            size_t length = graph.get_length(h);
            if (offset < covered + length) {
                size_t cut = offset - covered;
                // Cuts are stored along the node's forward strand.
                cuts[graph.get_id(h)].insert(graph.get_is_reverse(h) ? length - cut : cut);
                break;
            }
            covered += length;
        }
    }
    return cuts;
}

void GraphCombiner::divide_nodes(MutableHandleGraph& graph, const NodeCuts& cuts) {
    for (const auto& [id, offsets] : cuts) {
        graph.divide_handle(graph.get_handle(id, false), vector<size_t>(offsets.begin(), offsets.end()));
    }
}

void GraphCombiner::trim_overlap(Chunk& chunk, map<path_handle_t, int64_t>& front,
                                 const map<path_handle_t, int64_t>& back) {
    // Divide nodes where each path's overlap ends, so each overlap covers whole nodes.
    cut_at_overlap_ends(chunk, front, back);
    // Remove each path's steps in its overlap, then destroy the nodes that no path visits any more.
    destroy_unvisited_nodes(chunk, pop_overlap_steps(chunk, front, back));
}

void GraphCombiner::check_strict_seam(const Chunk& chunk, const map<PathKey, path_handle_t>& left_pieces,
                                      const string& left_name,
                                      const map<path_handle_t, int64_t>& overlaps) const {
    const MutablePathDeletableHandleGraph& graph = *chunk.graph;
    // Throw an error that says which path fails the check and why; used by the checks below.
    auto fail = [&](const path_handle_t& p, const string& problem) {
        stringstream message;
        message << "Path \"" << graph.get_path_name(p) << "\" in \"" << chunk.name << "\" " << problem
                << " Every path has to cross the seam with \"" << left_name
                << "\" at one point, unless trimming is lenient.";
        throw ChunkOverlapError(message.str());
    };

    // Check that no path crossing the seam has a gap there.
    graph.for_each_path_handle([&](const path_handle_t& p) {
        if (!graph.is_empty(p) && left_pieces.count(path_key(graph, p)) && !overlaps.count(p)) {
            fail(p, "leaves a gap after its piece in the chunk to its left.");
        }
    });

    // Record the reference path's last node in the graph combined so far; every crossing path must end there.
    optional<handle_t> ref_left_end;
    path_handle_t ref = graph.get_path_handle(chunk.ref.path_name);
    if (auto found = left_pieces.find(path_key(graph, ref)); found != left_pieces.end()) {
        ref_left_end = dest->get_handle_of_step(dest->path_back(found->second));
    }

    // The first checked path sets each optional value below, and the following paths must have the same value.
    optional<int64_t> shared_overlap;
    set<int64_t> crossing;  // The paths crossing the seam, with their path handles converted to integers.
    optional<handle_t> right_start;
    optional<pos_t> overlap_end;
    for (const auto& [p, overlap] : overlaps) {
        crossing.insert(as_integer(p));

        // Check that every path has the same overlap length.
        if (shared_overlap && *shared_overlap != overlap) {
            fail(p, "overlaps the chunk to its left by " + to_string(overlap) + " bp, but another path by "
                 + to_string(*shared_overlap) + " bp.");
        }
        shared_overlap = overlap;

        // In the chunk to the left, check that every path crossing the seam ends on the same node.
        path_handle_t left_piece = left_pieces.at(path_key(graph, p));
        if (ref_left_end && dest->get_handle_of_step(dest->path_back(left_piece)) != *ref_left_end) {
            fail(p, "does not end on the reference path's last node in the chunk to its left.");
        }

        // Skip the checks below for a path with no overlap.
        if (overlap == 0) {
            continue;
        }
        // In the chunk to the right, check that every path crossing the seam starts on the same node.
        handle_t start = graph.get_handle_of_step(graph.path_begin(p));
        if (right_start && *right_start != start) {
            fail(p, "starts on a different node than another path.");
        }
        right_start = start;

        // A path that lies entirely in its overlap is removed by trimming, so skip the check below.
        if (get_path_length(&graph, p) <= (size_t)overlap) {
            continue;
        }
        // In the chunk to the right, check that the last base of every path's overlap is at the same position in the graph.
        optional<pos_t> end_pos = overlap_end_position(graph, p, (size_t)overlap);
        if (overlap_end && *overlap_end != *end_pos) {
            fail(p, "has its overlap end at a different position than another path.");
        }
        overlap_end = end_pos;
    }

    // In the chunk to the left, check that no path continues past the reference path's last node.
    if (!crossing.empty() && ref_left_end) {
        dest->for_each_step_on_handle(*ref_left_end, [&](const step_handle_t& step) {
            if (dest->has_next_step(step)) {
                stringstream message;
                message << "Path \"" << dest->get_path_name(dest->get_path_handle_of_step(step))
                        << "\" goes on past the reference path's last node in \"" << left_name
                        << "\". Every path has to cross the seam with \"" << chunk.name
                        << "\" at one point, unless trimming is lenient.";
                throw ChunkOverlapError(message.str());
            }
        });
    }
    // In the chunk to the right, check that only paths crossing the seam visit the node they start on.
    if (right_start) {
        graph.for_each_step_on_handle(*right_start, [&](const step_handle_t& step) {
            path_handle_t p = graph.get_path_handle_of_step(step);
            if (!crossing.count(as_integer(p))) {
                fail(p, "visits the node that the paths crossing the seam start on, but does not cross it.");
            }
        });
    }
}

optional<pos_t> GraphCombiner::overlap_end_position(const PathHandleGraph& graph, const path_handle_t& path,
                                                    size_t overlap) {
    size_t covered = 0;
    for (handle_t h : graph.scan_path(path)) {
        size_t length = graph.get_length(h);
        if (covered + length >= overlap) {
            return make_pos_t(graph.get_id(h), graph.get_is_reverse(h), overlap - covered - 1);
        }
        covered += length;
    }
    return nullopt;
}

map<path_handle_t, int64_t> GraphCombiner::path_overlaps(const Chunk& chunk, const map<PathKey, path_handle_t>& left_pieces) const {
    const MutablePathDeletableHandleGraph& graph = *chunk.graph;
    map<path_handle_t, int64_t> overlaps;
    graph.for_each_path_handle([&](const path_handle_t& p) {
        // An empty path has no first node to join to, so it does not cross the seam.
        if (graph.is_empty(p)) {
            return;
        }
        if (auto found = left_pieces.find(path_key(graph, p)); found != left_pieces.end()) {
            offset_t start = piece_start_offset(graph.get_subrange(p), graph.get_phase_block(p));
            int64_t overlap = (int64_t)piece_end_offset(*dest, found->second) - (int64_t)start;
            // A path with a gap before it does not cross the seam.
            if (overlap >= 0) {
                overlaps[p] = overlap;
            }
        }
    });
    return overlaps;
}

void GraphCombiner::cut_at_overlap_ends(Chunk& chunk, const map<path_handle_t, int64_t>& front,
                                        const map<path_handle_t, int64_t>& back) {
    vector<pair<path_handle_t, size_t>> path_offsets;
    for (const auto& [path, front_bp] : front) {
        int64_t back_bp = back.count(path) ? back.at(path) : 0;
        auto length = (int64_t)get_path_length(chunk.graph.get(), path);
        // A path that loses everything is destroyed whole, so it needs no cuts.
        if (front_bp + back_bp >= length) {
            continue;
        }
        if (front_bp > 0) {
            path_offsets.emplace_back(path, front_bp);
        }
        if (back_bp > 0) {
            path_offsets.emplace_back(path, length - back_bp);
        }
    }
    divide_nodes(*chunk.graph, find_cuts(*chunk.graph, path_offsets));
}

set<nid_t> GraphCombiner::pop_overlap_steps(Chunk& chunk, map<path_handle_t, int64_t>& front,
                                            const map<path_handle_t, int64_t>& back) {
    MutablePathDeletableHandleGraph* graph = chunk.graph.get();
    set<nid_t> popped;
    for (auto it = front.begin(); it != front.end(); ) {
        path_handle_t path = it->first;
        int64_t front_bp = it->second;
        int64_t back_bp = back.count(path) ? back.at(path) : 0;
        if (front_bp == 0 && back_bp == 0) {
            ++it;
            continue;
        }

        // Destroy a path that lies entirely in its overlap; a reference path that does is an error.
        if ((int64_t)get_path_length(graph, path) <= front_bp + back_bp) {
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
            it = front.erase(it);
            continue;
        }

        // Pop the overlap's steps off each end of the path; nodes were already divided where it ends.
        while (front_bp > 0) {
            handle_t h = graph->get_handle_of_step(graph->path_begin(path));
            front_bp -= graph->get_length(h);
            popped.insert(graph->get_id(h));
            graph->pop_front_step(path);
        }
        while (back_bp > 0) {
            step_handle_t last = graph->path_back(path);
            handle_t h = graph->get_handle_of_step(last);
            back_bp -= graph->get_length(h);
            popped.insert(graph->get_id(h));
            // libhandlegraph's pop_back_step() removes the second-to-last step, not the last.
            graph->rewrite_segment(last, graph->path_end(path), {});
        }
        if (front_bp != 0 || back_bp != 0) {
            throw std::logic_error("a path's overlap does not end on a node boundary");
        }
        ++it;
    }
    return popped;
}

void GraphCombiner::destroy_unvisited_nodes(Chunk& chunk, const set<nid_t>& nodes) {
    MutablePathDeletableHandleGraph* graph = chunk.graph.get();
    for (nid_t id : nodes) {
        handle_t h = graph->get_handle(id);
        if (graph->get_step_count(h) == 0) {
            graph->destroy_handle(h);
        }
    }
}

bool GraphCombiner::decide_fusing(const Chunk& chunk, const map<PathKey, path_handle_t>& left_pieces,
                                  const vector<path_handle_t>& crossing_paths) const {
    if (!fuse || left_pieces.empty()) {
        return false;
    }

    // Left side: each path's last piece on the left ends on the same node.
    handle_t left_end = dest->get_handle_of_step(dest->path_back(left_pieces.begin()->second));
    for (const auto& [key, piece] : left_pieces) {
        if (dest->get_handle_of_step(dest->path_back(piece)) != left_end) {
            return false;
        }
    }
    bool only_ends = true;
    dest->for_each_step_on_handle(left_end, [&](const step_handle_t& step) {
        only_ends = !dest->has_next_step(step);
        return only_ends;
    });
    if (!only_ends) {
        return false;
    }
    // No edge may leave the left seam node's right side.
    size_t right_edges = 0;
    dest->follow_edges(left_end, false, [&](const handle_t&) { ++right_edges; });
    if (right_edges > 0) {
        return false;
    }

    // Right side: each path's piece that crosses the seam starts on the same node.
    const MutablePathDeletableHandleGraph& graph = *chunk.graph;
    vector<handle_t> starts;
    for (path_handle_t path : crossing_paths) {
        starts.push_back(graph.get_handle_of_step(graph.path_begin(path)));
    }
    if (starts.empty() || starts.size() != left_pieces.size()) {
        return false;
    }
    for (handle_t start : starts) {
        if (start != starts.front()) {
            return false;
        }
    }
    // No other path may visit the right seam node.
    if (graph.get_step_count(starts.front()) != starts.size()) {
        return false;
    }
    // No edge may reach the right seam node's left side.
    size_t left_edges = 0;
    graph.follow_edges(starts.front(), true, [&](const handle_t&) { ++left_edges; });
    return left_edges == 0;
}

vector<path_handle_t> GraphCombiner::shift_coordinates(Chunk& chunk, const map<path_handle_t, int64_t>& front,
                                                       const map<path_handle_t, int64_t>& back) const {
    MutablePathDeletableHandleGraph* graph = chunk.graph.get();
    // Each path's name after the shift, and the name, circularity and steps of each path to rebuild.
    vector<string> names;
    vector<tuple<string, bool, vector<handle_t>>> to_rebuild;
    for (const auto& [p, start_shift] : front) {
        int64_t end_shift = back.count(p) ? back.at(p) : 0;
        // A path with no shift is kept unchanged.
        if (start_shift == 0 && end_shift == 0) {
            names.push_back(graph->get_path_name(p));
            continue;
        }
        // Work out the new start, in the subrange or, if phase blocks are offsets, in the phase block.
        subrange_t subrange = graph->get_subrange(p);
        size_t phase_block = graph->get_phase_block(p);
        if (auto start = (int64_t)piece_start_offset(subrange, phase_block); start + start_shift < 0) {
            stringstream message;
            message << "Path \"" << graph->get_path_name(p) << "\" in \"" << chunk.name
                    << "\" starts at offset " << start << ", but joining it on moves it back by "
                    << -start_shift << " bp, which would put its start before 0. Its "
                    << "coordinates do not match the chunk to its left.";
            throw ChunkOverlapError(message.str());
        }
        if (subrange != PathMetadata::NO_SUBRANGE) {
            subrange.first = (offset_t)((int64_t)subrange.first + start_shift);
            if (subrange.second != PathMetadata::NO_END_POSITION) {
                subrange.second = (offset_t)((int64_t)subrange.second - end_shift);
            }
        } else if (phase_block_is_offset && phase_block != PathMetadata::NO_PHASE_BLOCK) {
            phase_block = (size_t)((int64_t)phase_block + start_shift);
        } else if (start_shift != 0) {
            subrange = subrange_t{(offset_t)start_shift, PathMetadata::NO_END_POSITION};
        }
        names.push_back(PathMetadata::create_path_name(graph->get_sense(p), graph->get_sample_name(p),
                                                       graph->get_locus_name(p), graph->get_haplotype(p),
                                                       phase_block, subrange));
        vector<handle_t> steps;
        for (handle_t h : graph->scan_path(p)) {
            steps.push_back(h);
        }
        to_rebuild.emplace_back(names.back(), graph->get_is_circular(p), std::move(steps));
        graph->destroy_path(p);
    }

    // The old paths are all destroyed before any is rebuilt, so a new name cannot collide with an old one.
    for (const auto& [name, is_circular, steps] : to_rebuild) {
        path_handle_t rebuilt = graph->create_path_handle(name, is_circular);
        for (handle_t h : steps) {
            graph->append_step(rebuilt, h);
        }
    }
    vector<path_handle_t> shifted;
    for (const string& name : names) {
        shifted.push_back(graph->get_path_handle(name));
    }
    return shifted;
}

offset_t GraphCombiner::piece_end_offset(const PathHandleGraph& graph,
                                        const path_handle_t& path) const {
    subrange_t subrange = graph.get_subrange(path);
    if (subrange != PathMetadata::NO_SUBRANGE
        && subrange.second != PathMetadata::NO_END_POSITION) {
        return subrange.second;
    }
    return piece_start_offset(subrange, graph.get_phase_block(path))
        + (offset_t)get_path_length(&graph, path);
}

void GraphCombiner::check_one_piece_crosses(const Chunk& chunk, const map<path_handle_t, int64_t>& overlaps) const {
    const MutablePathDeletableHandleGraph& graph = *chunk.graph;
    map<PathKey, path_handle_t> crossing;
    for (const auto& [p, overlap] : overlaps) {
        if (auto [it, added] = crossing.try_emplace(path_key(graph, p), p); !added) {
            stringstream message;
            message << "\"" << chunk.name << "\" has two pieces of one path that cross the seam: \""
                    << graph.get_path_name(it->second) << "\" and \"" << graph.get_path_name(p)
                    << "\". Only one piece of a path can meet the chunk to its left.";
            throw ChunkOverlapError(message.str());
        }
    }
}

void GraphCombiner::ingest(Input& input) {

    if (!dest) {
        // The first graph becomes dest: nothing to copy or renumber.
        dest = std::move(input.graph);
        max_node_id = dest->max_node_id();
        return;
    }

    if (seam_policy == SeamPolicy::SHARED_IDS) {
        // Nodes with the same ID are the same node, so only the new ones are copied.
        share_nodes_by_id(input);
        max_node_id = std::max(max_node_id, (int64_t)input.graph->max_node_id());
    } else {
        // Renumber the input's nodes above every ID already used, then copy its nodes and edges.
        shift_ids_above(input.graph.get(), max_node_id);
        max_node_id = std::max(max_node_id, (int64_t)input.graph->max_node_id());
        handlealgs::copy_handle_graph(input.graph.get(), dest.get());
    }
    copy_paths_checked(input);
    // Free the source rather than holding every input until combine finishes.
    input.graph.reset();
}

void GraphCombiner::share_nodes_by_id(Input& input) {

    input.graph->for_each_handle([&](const handle_t& source) {
        nid_t id = input.graph->get_id(source);
        string sequence = input.graph->get_sequence(source);
        if (!dest->has_node(id)) {
            dest->create_handle(sequence, id);
            return;
        }
        // Nodes with the same node ID must have the same sequence.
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

void GraphCombiner::connect_seam(const map<PathKey, path_handle_t>& left_pieces,
                                 const vector<string>& crossing_path_names, bool fusing) {

    if (!fusing) {
        // For each path that crosses the seam, add an edge from its last node on the left to its first node on the right.
        for (const string& name : crossing_path_names) {
            path_handle_t path = dest->get_path_handle(name);
            path_handle_t left_piece = left_pieces.at(path_key(*dest, path));
            handle_t left = dest->get_handle_of_step(dest->path_back(left_piece));
            handle_t right = dest->get_handle_of_step(dest->path_begin(path));
            if (!dest->has_edge(left, right)) {
                dest->create_edge(left, right);
            }
        }
        return;
    }

    path_handle_t first = dest->get_path_handle(crossing_path_names.front());
    handle_t left = dest->get_handle_of_step(dest->path_back(left_pieces.at(path_key(*dest, first))));
    handle_t chunk_start = dest->get_handle_of_step(dest->path_begin(first));

    // fuse_nodes throws if it cannot fuse, which means decide_fusing was wrong.
    handle_t fused;
    try {
        fused = algorithms::fuse_nodes(dest.get(), left, chunk_start);
    } catch (const std::invalid_argument&) {
        throw std::logic_error("decide_fusing allowed fusing two nodes that cannot be fused");
    }
    max_node_id = std::max(max_node_id, (int64_t)dest->get_id(fused));
}

void GraphCombiner::merge_pieces() {
    for (auto& [key, pieces] : pieces_by_path(*dest)) {
        if (pieces.size() <= 1) {
            // Nothing to merge, and nothing to rename: a lone path is untouched.
            continue;
        }
        // A circular path must be whole, so it cannot have other pieces, circular or not.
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
GraphCombiner::split_into_runs(const PathKey& key, vector<path_handle_t> pieces) const {
    PathSense sense = std::get<0>(key);
    // Sort the pieces by start offset.
    auto start_on_path = [&](path_handle_t p) {
        return piece_start_offset(dest->get_subrange(p), dest->get_phase_block(p));
    };
    std::ranges::sort(pieces, [&](path_handle_t a, path_handle_t b) { return start_on_path(a) < start_on_path(b); });

    vector<vector<path_handle_t>> runs(1, vector{pieces.front()});
    // Group pieces with no gap between them into one run.
    // After a fuse, a piece's sequence can run past its end into the next piece; that never hides a real gap.
    offset_t covered_end = piece_end_offset(*dest, pieces.front());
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
        covered_end = std::max(covered_end, piece_end_offset(*dest, pieces[i]));
    }
    return runs;
}

void GraphCombiner::merge_run(const PathKey& key, const vector<path_handle_t>& run) {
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
        // A path with this name has the same PathKey and range, so it is in this run.
        throw std::logic_error("merged path name collides with a path outside its run");
    }

    // Join the run's steps into one path, and check that its length matches the merged subrange.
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

    // All checks have passed, so replace the pieces with the merged path.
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
        end = std::max(end, piece_end_offset(*dest, p));
    }
    return subrange_t{piece_start_offset(dest->get_subrange(run.front()), dest->get_phase_block(run.front())), end};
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
        // Count how many steps at the start of this piece repeat the end of the previous one.
        size_t skip = previous.empty() ? 0 : repeated_steps(previous, steps);
        joined.insert(joined.end(), steps.begin() + skip, steps.end());
        previous = std::move(steps);
    }
    return joined;
}

size_t GraphCombiner::repeated_steps(const vector<handle_t>& previous, const vector<handle_t>& next) {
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
