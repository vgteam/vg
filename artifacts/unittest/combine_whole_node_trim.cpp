/// \file combine_whole_node_trim.cpp
///
/// Unit tests for GraphCombiner when the overlap between two chunks is the
/// right chunk's whole first node, so that node is removed.

#include "../../src/unittest/catch.hpp"
#include "../../src/combine.hpp"

#include <bdsg/hash_graph.hpp>

#include <algorithm>
#include <memory>
#include <stdexcept>

namespace vg {
namespace unittest {
namespace {

using namespace std;
using handlegraph::nid_t;
using handlegraph::offset_t;
using handlegraph::PathMetadata;
using handlegraph::PathSense;
using handlegraph::subrange_t;

/// A GraphCombiner whose protected parts these tests can call.
class WholeNodeTrimCombiner : public GraphCombiner {
public:
    WholeNodeTrimCombiner(bool fuse)
        : GraphCombiner(SeamPolicy::COORD_TRIM, fuse, false, "test") {
    }
    using GraphCombiner::Chunk;
    using GraphCombiner::SeamState;
    using GraphCombiner::GroupKey;
    using GraphCombiner::group_key_of;
    using GraphCombiner::connect_seam;
    using GraphCombiner::dest;
    /// Trim `chunk`'s overlap with `left`, shift the paths' start offsets, and shift them back by `left_end_node_len`
    /// if the seam fuses, as combine_chunks does. Return the paths that cross the seam.
    std::vector<path_handle_t> trim_then_shift(Chunk& chunk, const SeamState& left, size_t left_end_node_len) {
        std::map<path_handle_t, int64_t> overlaps = path_overlaps(chunk, left);
        trim_overlap(chunk, overlaps);
        std::vector<path_handle_t> crossing = shift_starts(chunk, overlaps);
        if (decide_fusing(chunk, left, crossing)) {
            std::map<path_handle_t, int64_t> back_shifts;
            for (path_handle_t p : crossing) {
                back_shifts[p] = -(int64_t)left_end_node_len;
            }
            crossing = shift_starts(chunk, back_shifts);
        }
        return crossing;
    }
};

/// Make a chunk holding an empty HashGraph.
WholeNodeTrimCombiner::Chunk make_chunk(const string& name) {
    WholeNodeTrimCombiner::Chunk chunk;
    chunk.name = name;
    chunk.graph = make_unique<bdsg::HashGraph>();
    return chunk;
}

/// Create a path with the given metadata, that visits the given steps.
path_handle_t add_path(MutablePathHandleGraph& graph, const PathSense& sense,
                       const string& sample, const string& locus, size_t haplotype,
                       size_t phase_block, const subrange_t& subrange,
                       const vector<handle_t>& steps) {
    path_handle_t path = graph.create_path(sense, sample, locus, haplotype, phase_block,
                                           subrange, false);
    for (handle_t h : steps) {
        graph.append_step(path, h);
    }
    return path;
}

/// Create a REFERENCE-sense path on GRCh38's chr1.
path_handle_t add_ref_path(MutablePathHandleGraph& graph, const subrange_t& subrange,
                           const vector<handle_t>& steps) {
    return add_path(graph, PathSense::REFERENCE, "GRCh38", "chr1", 0,
                    PathMetadata::NO_PHASE_BLOCK, subrange, steps);
}

/// Create a haplotype path of HG002 on chr1, in phase block 0.
path_handle_t add_hap_path(MutablePathHandleGraph& graph, size_t haplotype,
                           const subrange_t& subrange, const vector<handle_t>& steps) {
    return add_path(graph, PathSense::HAPLOTYPE, "HG002", "chr1", haplotype, 0,
                    subrange, steps);
}

/// Spell out the sequence a path visits.
string spell_path(const PathHandleGraph& graph, const string& name) {
    string sequence;
    for (handle_t h : graph.scan_path(graph.get_path_handle(name))) {
        sequence += graph.get_sequence(h);
    }
    return sequence;
}

/// Collect a graph's path names, sorted.
vector<string> sorted_path_names(const PathHandleGraph& graph) {
    vector<string> names;
    graph.for_each_path_handle([&](const path_handle_t& p) {
        names.push_back(graph.get_path_name(p));
    });
    std::sort(names.begin(), names.end());
    return names;
}

/// Collect the IDs of some handles, sorted.
vector<nid_t> sorted_ids(const HandleGraph& graph, const vector<handle_t>& handles) {
    vector<nid_t> ids;
    for (handle_t h : handles) {
        ids.push_back(graph.get_id(h));
    }
    std::sort(ids.begin(), ids.end());
    return ids;
}

/// Collect the names of some paths, sorted.
vector<string> sorted_names(const PathHandleGraph& graph, const vector<path_handle_t>& paths) {
    vector<string> names;
    for (path_handle_t p : paths) {
        names.push_back(graph.get_path_name(p));
    }
    std::sort(names.begin(), names.end());
    return names;
}

/// The node each of some paths starts on.
vector<handle_t> first_nodes(const PathHandleGraph& graph, const vector<path_handle_t>& paths) {
    vector<handle_t> nodes;
    for (path_handle_t p : paths) {
        nodes.push_back(graph.get_handle_of_step(graph.path_begin(p)));
    }
    return nodes;
}

/// The left side of a seam: for each named path of `chunk`, a piece of that path in dest that ends at the given offset.
WholeNodeTrimCombiner::SeamState left_ends(WholeNodeTrimCombiner& combiner,
                                           const WholeNodeTrimCombiner::Chunk& chunk,
                                           const vector<pair<string, offset_t>>& ends) {
    if (!combiner.dest) {
        combiner.dest = make_unique<bdsg::HashGraph>();
    }
    MutablePathDeletableHandleGraph& dest = *combiner.dest;
    WholeNodeTrimCombiner::SeamState left{dest.create_handle("A"), "left.pg"};
    for (const auto& [name, end] : ends) {
        // A one-base piece on [end - 1, end) with the path's identity, so it ends at `end`.
        path_handle_t p = chunk.graph->get_path_handle(name);
        path_handle_t piece = dest.create_path(chunk.graph->get_sense(p), chunk.graph->get_sample_name(p),
                                               chunk.graph->get_locus_name(p), chunk.graph->get_haplotype(p),
                                               chunk.graph->get_phase_block(p), subrange_t{end - 1, end}, false);
        dest.append_step(piece, dest.create_handle("A"));
        left.path_ends[combiner.group_key_of(dest, piece)] = piece;
    }
    return left;
}

TEST_CASE("trim_overlap and shift_starts removing a first node that is all overlap starts each path on its own next node", "[combine]") {
    WholeNodeTrimCombiner combiner(false);
    WholeNodeTrimCombiner::Chunk chunk = make_chunk("bubble.pg");
    handle_t n1 = chunk.graph->create_handle("AAAA");
    handle_t n2 = chunk.graph->create_handle("G");
    handle_t n3 = chunk.graph->create_handle("T");
    handle_t n4 = chunk.graph->create_handle("TTTTT");
    chunk.graph->create_edge(n1, n2);
    chunk.graph->create_edge(n1, n3);
    chunk.graph->create_edge(n2, n4);
    chunk.graph->create_edge(n3, n4);
    add_ref_path(*chunk.graph, subrange_t{100, 110}, {n1, n2, n4});
    add_hap_path(*chunk.graph, 1, subrange_t{100, 110}, {n1, n3, n4});
    vector<nid_t> expected_starts = sorted_ids(*chunk.graph, {n2, n3});

    vector<path_handle_t> crossing = combiner.trim_then_shift(chunk, left_ends(combiner, chunk, {{"GRCh38#0#chr1[100-110]", 104}, {"HG002#1#chr1#0[100-110]", 104}}), 0);

    REQUIRE(chunk.graph->get_node_count() == 3);
    REQUIRE(sorted_ids(*chunk.graph, first_nodes(*chunk.graph, crossing)) == expected_starts);
    REQUIRE(sorted_names(*chunk.graph, crossing)
            == vector<string>{"GRCh38#0#chr1[104-110]", "HG002#1#chr1#0[104-110]"});
    REQUIRE(spell_path(*chunk.graph, "GRCh38#0#chr1[104-110]") == "GTTTTT");
    REQUIRE(spell_path(*chunk.graph, "HG002#1#chr1#0[104-110]") == "TTTTTT");
}

TEST_CASE("trim_overlap and shift_starts drops a path that lies entirely in its overlap", "[combine]") {
    WholeNodeTrimCombiner combiner(false);
    WholeNodeTrimCombiner::Chunk chunk = make_chunk("drop.pg");
    handle_t n1 = chunk.graph->create_handle("AAAA");
    handle_t n2 = chunk.graph->create_handle("CCC");
    chunk.graph->create_edge(n1, n2);
    add_ref_path(*chunk.graph, subrange_t{100, 107}, {n1, n2});
    add_hap_path(*chunk.graph, 1, subrange_t{100, 104}, {n1});

    vector<path_handle_t> crossing = combiner.trim_then_shift(
        chunk, left_ends(combiner, chunk, {{"GRCh38#0#chr1[100-107]", 104}, {"HG002#1#chr1#0[100-104]", 104}}), 0);

    REQUIRE(sorted_path_names(*chunk.graph) == vector<string>{"GRCh38#0#chr1[104-107]"});
    REQUIRE(sorted_names(*chunk.graph, crossing) == vector<string>{"GRCh38#0#chr1[104-107]"});
}

TEST_CASE("trim_overlap and shift_starts rejects a reference path that lies entirely in the overlap", "[combine]") {
    WholeNodeTrimCombiner combiner(false);
    WholeNodeTrimCombiner::Chunk chunk = make_chunk("nested.pg");
    handle_t n1 = chunk.graph->create_handle("AAAA");
    handle_t n2 = chunk.graph->create_handle("CCC");
    chunk.graph->create_edge(n1, n2);
    add_ref_path(*chunk.graph, subrange_t{100, 104}, {n1});

    REQUIRE_THROWS_AS(combiner.trim_then_shift(chunk, left_ends(combiner, chunk, {{"GRCh38#0#chr1[100-104]", 104}}), 0),
                      ChunkOverlapError);
    REQUIRE_THROWS_WITH(combiner.trim_then_shift(chunk, left_ends(combiner, chunk, {{"GRCh38#0#chr1[100-104]", 104}}), 0),
                        Catch::Contains("lies entirely in the overlap"));
}

TEST_CASE("combine joins a chunk whose first node is all overlap onto every allele after it", "[combine]") {
    // Fusing makes no difference: after trimming, the two paths start on different
    // nodes, so the seam is joined by edges either way.
    bool fuse = GENERATE(false, true);
    CAPTURE(fuse);
    vector<GraphCombiner::Input> inputs(2);

    // Left chunk: AAAA CCCC on [0-8].
    inputs[0].name = "left.pg";
    inputs[0].graph = make_unique<bdsg::HashGraph>();
    MutablePathDeletableHandleGraph& left = *inputs[0].graph;
    handle_t l1 = left.create_handle("AAAA");
    handle_t l2 = left.create_handle("CCCC");
    left.create_edge(l1, l2);
    add_ref_path(left, subrange_t{0, 8}, {l1, l2});
    add_hap_path(left, 1, subrange_t{0, 8}, {l1, l2});

    // Right chunk: CCCC, then G or T, then AAA, on [4-12]. Its first node is the
    // whole 4 bp overlap with the left chunk.
    inputs[1].name = "right.pg";
    inputs[1].graph = make_unique<bdsg::HashGraph>();
    MutablePathDeletableHandleGraph& right = *inputs[1].graph;
    handle_t r1 = right.create_handle("CCCC");
    handle_t r2 = right.create_handle("G");
    handle_t r3 = right.create_handle("T");
    handle_t r4 = right.create_handle("AAA");
    right.create_edge(r1, r2);
    right.create_edge(r1, r3);
    right.create_edge(r2, r4);
    right.create_edge(r3, r4);
    add_ref_path(right, subrange_t{4, 12}, {r1, r2, r4});
    add_hap_path(right, 1, subrange_t{4, 12}, {r1, r3, r4});

    GraphCombiner combiner(SeamPolicy::COORD_TRIM, fuse, false, "test");
    unique_ptr<MutablePathDeletableHandleGraph> combined = combiner.combine(std::move(inputs));

    REQUIRE(combined->get_node_count() == 5);
    REQUIRE(sorted_path_names(*combined)
            == vector<string>{"GRCh38#0#chr1[0-12]", "HG002#1#chr1#0[0-12]"});
    REQUIRE(spell_path(*combined, "GRCh38#0#chr1[0-12]") == "AAAACCCCGAAA");

    // The left chunk's last node, the base path's 2nd step, leads to both alleles.
    path_handle_t base_path = combined->get_path_handle("GRCh38#0#chr1[0-12]");
    handle_t seam_left = combined->get_handle_of_step(
        combined->get_next_step(combined->path_begin(base_path)));
    REQUIRE(combined->get_sequence(seam_left) == "CCCC");
    vector<string> after_seam;
    combined->follow_edges(seam_left, false, [&](const handle_t& next) {
        after_seam.push_back(combined->get_sequence(next));
    });
    std::sort(after_seam.begin(), after_seam.end());
    REQUIRE(after_seam == vector<string>{"G", "T"});
}

}
}
}
