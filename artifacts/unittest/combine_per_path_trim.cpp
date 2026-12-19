/// \file combine_per_path_trim.cpp
///
/// Unit tests for GraphCombiner when each path, not just the reference path,
/// overlaps its piece in the chunk to the left by its own amount.

#include "../../src/unittest/catch.hpp"
#include "../../src/combine.hpp"

#include <bdsg/hash_graph.hpp>

#include <algorithm>
#include <memory>

namespace vg {
namespace unittest {
namespace {

using namespace std;
using handlegraph::offset_t;
using handlegraph::PathMetadata;
using handlegraph::PathSense;
using handlegraph::subrange_t;

/// A GraphCombiner whose protected parts these tests can call.
class PerPathTrimCombiner : public GraphCombiner {
public:
    PerPathTrimCombiner()
        : GraphCombiner(SeamPolicy::COORD_TRIM, false, false, "test") {
    }
    using GraphCombiner::Chunk;
    using GraphCombiner::SeamState;
    using GraphCombiner::describe_reference;
    using GraphCombiner::validate_chunks;
    using GraphCombiner::group_key_of;
    using GraphCombiner::last_pieces;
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
PerPathTrimCombiner::Chunk make_chunk(const string& name) {
    PerPathTrimCombiner::Chunk chunk;
    chunk.name = name;
    chunk.graph = make_unique<bdsg::HashGraph>();
    return chunk;
}

/// Create a path with the given metadata, that visits the given steps.
path_handle_t add_path(MutablePathHandleGraph& graph, const PathSense& sense,
                       const string& sample, size_t haplotype, size_t phase_block,
                       const subrange_t& subrange, const vector<handle_t>& steps) {
    path_handle_t path = graph.create_path(sense, sample, "chr1", haplotype, phase_block,
                                           subrange, false);
    for (handle_t h : steps) {
        graph.append_step(path, h);
    }
    return path;
}

/// Create a REFERENCE-sense path on GRCh38's chr1.
path_handle_t add_ref_path(MutablePathHandleGraph& graph, const subrange_t& subrange,
                           const vector<handle_t>& steps) {
    return add_path(graph, PathSense::REFERENCE, "GRCh38", 0, PathMetadata::NO_PHASE_BLOCK,
                    subrange, steps);
}

/// Create a haplotype path of HG002 on chr1, haplotype 1, phase block 0.
path_handle_t add_hap_path(MutablePathHandleGraph& graph, const subrange_t& subrange,
                           const vector<handle_t>& steps) {
    return add_path(graph, PathSense::HAPLOTYPE, "HG002", 1, 0, subrange, steps);
}

/// A left chunk whose reference path spells AAAAAAAAAA on [0, 10).
PerPathTrimCombiner::Chunk make_left(const PerPathTrimCombiner& combiner) {
    PerPathTrimCombiner::Chunk left = make_chunk("left.pg");
    add_ref_path(*left.graph, subrange_t{0, 10}, {left.graph->create_handle("AAAAAAAAAA")});
    left.ref = combiner.describe_reference(left);
    return left;
}

/// A right chunk whose reference path spells AAAACCC on [6, 13), so it overlaps
/// the left chunk's reference path by 4 bp, and whose haplotype path spells
/// `hap_sequence` and then CCC, starting at `hap_start`.
PerPathTrimCombiner::Chunk make_right(const PerPathTrimCombiner& combiner,
                                      const string& hap_sequence, size_t hap_start) {
    PerPathTrimCombiner::Chunk right = make_chunk("right.pg");
    handle_t ref_first = right.graph->create_handle("AAAA");
    handle_t hap_first = right.graph->create_handle(hap_sequence);
    handle_t shared = right.graph->create_handle("CCC");
    right.graph->create_edge(ref_first, shared);
    right.graph->create_edge(hap_first, shared);
    add_ref_path(*right.graph, subrange_t{6, 13}, {ref_first, shared});
    add_hap_path(*right.graph, subrange_t{hap_start, hap_start + hap_sequence.size() + 3},
                 {hap_first, shared});
    right.ref = combiner.describe_reference(right);
    return right;
}

/// Put two chunks in order, ready for validate_chunks.
vector<PerPathTrimCombiner::Chunk> pair_of(PerPathTrimCombiner::Chunk&& left,
                                           PerPathTrimCombiner::Chunk&& right) {
    vector<PerPathTrimCombiner::Chunk> chunks;
    chunks.push_back(std::move(left));
    chunks.push_back(std::move(right));
    return chunks;
}

/// The left side of a seam: for each named path of `chunk`, a piece of that path in dest that ends at the given offset.
PerPathTrimCombiner::SeamState left_ends(PerPathTrimCombiner& combiner,
                                         const PerPathTrimCombiner::Chunk& chunk,
                                         const vector<pair<string, offset_t>>& ends) {
    if (!combiner.dest) {
        combiner.dest = make_unique<bdsg::HashGraph>();
    }
    MutablePathDeletableHandleGraph& dest = *combiner.dest;
    PerPathTrimCombiner::SeamState left{dest.create_handle("A"), "left.pg"};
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

/// Spell out the sequence a path visits.
string spell_path(const PathHandleGraph& graph, const string& name) {
    string sequence;
    for (handle_t h : graph.scan_path(graph.get_path_handle(name))) {
        sequence += graph.get_sequence(h);
    }
    return sequence;
}

/// The sequences of some nodes, sorted.
vector<string> sorted_sequences(const HandleGraph& graph, const vector<handle_t>& handles) {
    vector<string> sequences;
    for (handle_t h : handles) {
        sequences.push_back(graph.get_sequence(h));
    }
    std::sort(sequences.begin(), sequences.end());
    return sequences;
}

/// The node each of some paths starts on.
vector<handle_t> first_nodes(const PathHandleGraph& graph, const vector<path_handle_t>& paths) {
    vector<handle_t> nodes;
    for (path_handle_t p : paths) {
        nodes.push_back(graph.get_handle_of_step(graph.path_begin(p)));
    }
    return nodes;
}

TEST_CASE("validate_chunks rejects a haplotype path that spells its own overlap differently on the two sides", "[combine]") {
    PerPathTrimCombiner combiner;
    PerPathTrimCombiner::Chunk left = make_left(combiner);
    add_hap_path(*left.graph, subrange_t{0, 10}, {left.graph->create_handle("GGGGGGGGGG")});

    // The haplotype overlaps by 4 bp: GGGG on the left, GGTT on the right.
    // The reference paths agree, so only the haplotype can be at fault.
    vector<PerPathTrimCombiner::Chunk> chunks = pair_of(std::move(left),
                                                        make_right(combiner, "GGTT", 6));
    REQUIRE_THROWS_AS(combiner.validate_chunks(chunks), ChunkOverlapError);
    REQUIRE_THROWS_WITH(combiner.validate_chunks(chunks),
                        Catch::Contains("HG002") && Catch::Contains("first differ at base 3"));
}

TEST_CASE("validate_chunks does not compare sequence for a path that does not overlap its left piece", "[combine]") {
    PerPathTrimCombiner combiner;
    PerPathTrimCombiner::Chunk left = make_left(combiner);

    SECTION("the path has a gap between its pieces") {
        add_hap_path(*left.graph, subrange_t{0, 4}, {left.graph->create_handle("GGGG")});
        vector<PerPathTrimCombiner::Chunk> chunks = pair_of(std::move(left),
                                                            make_right(combiner, "TTTT", 6));
        REQUIRE_NOTHROW(combiner.validate_chunks(chunks));
    }

    SECTION("the path has no piece in the left chunk") {
        vector<PerPathTrimCombiner::Chunk> chunks = pair_of(std::move(left),
                                                            make_right(combiner, "TTTT", 6));
        REQUIRE_NOTHROW(combiner.validate_chunks(chunks));
    }
}

TEST_CASE("validate_chunks compares the overlap against the path's left piece that ends last", "[combine]") {
    PerPathTrimCombiner combiner;
    PerPathTrimCombiner::Chunk left = make_left(combiner);
    add_hap_path(*left.graph, subrange_t{0, 3}, {left.graph->create_handle("TTT")});
    add_hap_path(*left.graph, subrange_t{4, 10}, {left.graph->create_handle("GGGGGG")});

    // Only the piece on [4, 10) reaches past offset 6; its GGGG disagrees with GGTT.
    vector<PerPathTrimCombiner::Chunk> chunks = pair_of(std::move(left),
                                                        make_right(combiner, "GGTT", 6));
    REQUIRE_THROWS_AS(combiner.validate_chunks(chunks), ChunkOverlapError);
    REQUIRE_THROWS_WITH(combiner.validate_chunks(chunks),
                        Catch::Contains("[4-10]") && Catch::Contains("first differ at base 3"));
}

TEST_CASE("validate_chunks rejects two left pieces of one path that both end after its right piece starts", "[combine]") {
    PerPathTrimCombiner combiner;
    PerPathTrimCombiner::Chunk left = make_left(combiner);
    add_hap_path(*left.graph, subrange_t{0, 8}, {left.graph->create_handle("GGGGGGGG")});
    add_hap_path(*left.graph, subrange_t{8, 10}, {left.graph->create_handle("GG")});

    vector<PerPathTrimCombiner::Chunk> chunks = pair_of(std::move(left),
                                                        make_right(combiner, "GGGG", 6));
    REQUIRE_THROWS_AS(combiner.validate_chunks(chunks), ChunkOverlapError);
    REQUIRE_THROWS_WITH(combiner.validate_chunks(chunks),
                        Catch::Contains("2 pieces of path"));
}

TEST_CASE("validate_chunks rejects an overlap that starts before the path's left piece does", "[combine]") {
    PerPathTrimCombiner combiner;
    PerPathTrimCombiner::Chunk left = make_left(combiner);
    add_hap_path(*left.graph, subrange_t{0, 4}, {left.graph->create_handle("GGGG")});
    add_hap_path(*left.graph, subrange_t{6, 10}, {left.graph->create_handle("GGGG")});

    // The right piece starts at 4, so the overlap is 6 bp, but the left piece that ends last only holds [6, 10).
    // Trimming would drop [4, 6), which only the right chunk has.
    vector<PerPathTrimCombiner::Chunk> chunks = pair_of(std::move(left),
                                                        make_right(combiner, "GGGG", 4));
    REQUIRE_THROWS_AS(combiner.validate_chunks(chunks), ChunkOverlapError);
    REQUIRE_THROWS_WITH(combiner.validate_chunks(chunks),
                        Catch::Contains("only starts at offset 6"));
}

TEST_CASE("last_pieces keeps each path's piece that ends last", "[combine]") {
    PerPathTrimCombiner combiner;
    PerPathTrimCombiner::Chunk chunk = make_left(combiner);
    // Two pieces of one haplotype; the one on [4, 10) ends later.
    path_handle_t early = add_hap_path(*chunk.graph, subrange_t{0, 3},
                                       {chunk.graph->create_handle("TTT")});
    add_hap_path(*chunk.graph, subrange_t{4, 10}, {chunk.graph->create_handle("GGGGGG")});
    path_handle_t ref = chunk.graph->get_path_handle("GRCh38#0#chr1[0-10]");

    auto last = combiner.last_pieces(chunk);
    REQUIRE(last.size() == 2);
    REQUIRE(last.at(combiner.group_key_of(*chunk.graph, early))
            == chunk.graph->get_path_handle("HG002#1#chr1#0[4-10]"));
    REQUIRE(last.at(combiner.group_key_of(*chunk.graph, ref)) == ref);
}

TEST_CASE("trim_overlap and shift_starts trims an overlap that spans several nodes", "[combine]") {
    PerPathTrimCombiner combiner;
    PerPathTrimCombiner::Chunk chunk = make_chunk("span.pg");
    handle_t n1 = chunk.graph->create_handle("AA");
    handle_t n2 = chunk.graph->create_handle("CC");
    handle_t n3 = chunk.graph->create_handle("GGTT");
    chunk.graph->create_edge(n1, n2);
    chunk.graph->create_edge(n2, n3);
    add_ref_path(*chunk.graph, subrange_t{100, 108}, {n1, n2, n3});

    // The 6 bp overlap covers AA, CC and the GG at the front of GGTT.
    vector<path_handle_t> crossing = combiner.trim_then_shift(
        chunk, left_ends(combiner, chunk, {{"GRCh38#0#chr1[100-108]", 106}}), 0);

    REQUIRE(chunk.graph->get_node_count() == 1);
    REQUIRE(sorted_sequences(*chunk.graph, first_nodes(*chunk.graph, crossing)) == vector<string>{"TT"});
    REQUIRE(spell_path(*chunk.graph, "GRCh38#0#chr1[106-108]") == "TT");
}

TEST_CASE("trim_overlap and shift_starts trims each path by its own overlap, dividing a shared node once", "[combine]") {
    PerPathTrimCombiner combiner;
    PerPathTrimCombiner::Chunk chunk = make_chunk("own.pg");
    handle_t n1 = chunk.graph->create_handle("AAAACCCC");
    handle_t n2 = chunk.graph->create_handle("GG");
    chunk.graph->create_edge(n1, n2);
    add_ref_path(*chunk.graph, subrange_t{100, 110}, {n1, n2});
    add_hap_path(*chunk.graph, subrange_t{100, 110}, {n1, n2});

    // The reference path overlaps by 2 bp and the haplotype by 5, so the first node
    // is cut into AA, AAC and CCC; only AA is left with no path on it.
    vector<path_handle_t> crossing = combiner.trim_then_shift(
        chunk, left_ends(combiner, chunk, {{"GRCh38#0#chr1[100-110]", 102},
                                           {"HG002#1#chr1#0[100-110]", 105}}), 0);

    REQUIRE(chunk.graph->get_node_count() == 3);
    REQUIRE(sorted_sequences(*chunk.graph, first_nodes(*chunk.graph, crossing)) == vector<string>{"AAC", "CCC"});
    REQUIRE(spell_path(*chunk.graph, "GRCh38#0#chr1[102-110]") == "AACCCCGG");
    REQUIRE(spell_path(*chunk.graph, "HG002#1#chr1#0[105-110]") == "CCCGG");
}

TEST_CASE("trim_overlap and shift_starts leaves alone a path with a gap before it", "[combine]") {
    PerPathTrimCombiner combiner;
    PerPathTrimCombiner::Chunk chunk = make_chunk("gap.pg");
    add_ref_path(*chunk.graph, subrange_t{100, 110}, {chunk.graph->create_handle("AAAACCCCGG")});
    add_hap_path(*chunk.graph, subrange_t{100, 110}, {chunk.graph->create_handle("TTTTTTTTTT")});

    // The reference path overlaps by 2 bp. The haplotype's left piece ends at 98, 2 bp before its piece here starts at 100.
    vector<path_handle_t> crossing = combiner.trim_then_shift(
        chunk, left_ends(combiner, chunk, {{"GRCh38#0#chr1[100-110]", 102},
                                           {"HG002#1#chr1#0[100-110]", 98}}), 0);

    // Only the reference path crosses the seam; the haplotype keeps its name and all its sequence.
    REQUIRE(crossing.size() == 1);
    REQUIRE(chunk.graph->get_path_name(crossing.front()) == "GRCh38#0#chr1[102-110]");
    REQUIRE(spell_path(*chunk.graph, "HG002#1#chr1#0[100-110]") == "TTTTTTTTTT");
}

TEST_CASE("trim_overlap and shift_starts cuts a node that a path visits in reverse from that path's side", "[combine]") {
    PerPathTrimCombiner combiner;
    PerPathTrimCombiner::Chunk chunk = make_chunk("reverse.pg");
    add_ref_path(*chunk.graph, subrange_t{100, 106}, {chunk.graph->create_handle("CCCCCC")});
    // The haplotype reads AAAAGT in reverse, as ACTTTT.
    handle_t node = chunk.graph->create_handle("AAAAGT");
    add_hap_path(*chunk.graph, subrange_t{100, 106}, {chunk.graph->flip(node)});

    // The haplotype overlaps by 2 bp, its AC, which is the GT at the forward end of the node.
    vector<path_handle_t> crossing = combiner.trim_then_shift(
        chunk, left_ends(combiner, chunk, {{"GRCh38#0#chr1[100-106]", 100},
                                           {"HG002#1#chr1#0[100-106]", 102}}), 0);

    REQUIRE(spell_path(*chunk.graph, "HG002#1#chr1#0[102-106]") == "TTTT");
    REQUIRE(crossing.size() == 2);
}

TEST_CASE("trim_overlap and shift_starts keeps a trimmed node that another path still visits", "[combine]") {
    PerPathTrimCombiner combiner;
    PerPathTrimCombiner::Chunk chunk = make_chunk("keep.pg");
    // The haplotype starts on its own node, then visits the reference path's first node.
    handle_t own = chunk.graph->create_handle("GGGGGG");
    handle_t n1 = chunk.graph->create_handle("AAAA");
    handle_t n2 = chunk.graph->create_handle("CC");
    chunk.graph->create_edge(own, n1);
    chunk.graph->create_edge(n1, n2);
    add_ref_path(*chunk.graph, subrange_t{100, 106}, {n1, n2});
    add_hap_path(*chunk.graph, subrange_t{200, 212}, {own, n1, n2});

    // The reference path's whole first node is overlap, but the haplotype overlaps
    // only the front 2 bp of its own node, and still visits AAAA after that.
    vector<path_handle_t> crossing = combiner.trim_then_shift(
        chunk, left_ends(combiner, chunk, {{"GRCh38#0#chr1[100-106]", 104},
                                           {"HG002#1#chr1#0[200-212]", 202}}), 0);

    REQUIRE(chunk.graph->get_node_count() == 3);
    REQUIRE(sorted_sequences(*chunk.graph, first_nodes(*chunk.graph, crossing)) == vector<string>{"CC", "GGGG"});
    REQUIRE(spell_path(*chunk.graph, "GRCh38#0#chr1[104-106]") == "CC");
    REQUIRE(spell_path(*chunk.graph, "HG002#1#chr1#0[202-212]") == "GGGGAAAACC");
}

TEST_CASE("combine joins a path that goes past the reference path's end node from its own last node", "[combine]") {
    bool fuse = GENERATE(false, true);
    CAPTURE(fuse);
    vector<GraphCombiner::Input> inputs(2);

    // Left chunk: the reference path ends on CCCC, but the haplotype goes on to TT.
    inputs[0].name = "left.pg";
    inputs[0].graph = make_unique<bdsg::HashGraph>();
    MutablePathDeletableHandleGraph& left = *inputs[0].graph;
    handle_t l1 = left.create_handle("AAAA");
    handle_t l2 = left.create_handle("CCCC");
    handle_t l3 = left.create_handle("TT");
    left.create_edge(l1, l2);
    left.create_edge(l2, l3);
    add_ref_path(left, subrange_t{0, 8}, {l1, l2});
    add_hap_path(left, subrange_t{0, 10}, {l1, l2, l3});

    // Right chunk: each path overlaps its left piece by 2 bp, on a node of its own,
    // and then both go on to GGGG.
    inputs[1].name = "right.pg";
    inputs[1].graph = make_unique<bdsg::HashGraph>();
    MutablePathDeletableHandleGraph& right = *inputs[1].graph;
    handle_t r1 = right.create_handle("CC");
    handle_t r2 = right.create_handle("TT");
    handle_t r3 = right.create_handle("GGGG");
    right.create_edge(r1, r3);
    right.create_edge(r2, r3);
    add_ref_path(right, subrange_t{6, 12}, {r1, r3});
    add_hap_path(right, subrange_t{8, 14}, {r2, r3});

    // The haplotype does not end on the reference path's end node, so fusing falls back to edges.
    GraphCombiner combiner(SeamPolicy::COORD_TRIM, fuse, false, "test");
    unique_ptr<MutablePathDeletableHandleGraph> combined = combiner.combine(std::move(inputs));

    REQUIRE(spell_path(*combined, "GRCh38#0#chr1[0-12]") == "AAAACCCCGGGG");
    REQUIRE(spell_path(*combined, "HG002#1#chr1#0[0-14]") == "AAAACCCCTTGGGG");
    // AAAA, CCCC, TT and GGGG; CC and TT of the right chunk were all overlap.
    REQUIRE(combined->get_node_count() == 4);
    // AAAA to CCCC, CCCC to TT, and one edge into GGGG from each path's last node on the left.
    REQUIRE(combined->get_edge_count() == 4);
}

/// Whether some node of `graph` spells `sequence`.
bool has_node(const HandleGraph& graph, const string& sequence) {
    bool found = false;
    graph.for_each_handle([&](const handle_t& h) {
        found = found || graph.get_sequence(h) == sequence;
    });
    return found;
}

TEST_CASE("combine fuses a seam only when nothing else touches the two seam nodes", "[combine]") {
    vector<GraphCombiner::Input> inputs(2);

    // Left chunk: AAAA then CCCC, the reference path on [0, 8).
    inputs[0].name = "left.pg";
    inputs[0].graph = make_unique<bdsg::HashGraph>();
    MutablePathDeletableHandleGraph& left = *inputs[0].graph;
    handle_t l1 = left.create_handle("AAAA");
    handle_t l2 = left.create_handle("CCCC");
    left.create_edge(l1, l2);
    add_ref_path(left, subrange_t{0, 8}, {l1, l2});

    // Right chunk: CC then GGGG, the reference path on [6, 12); CC is the overlap.
    inputs[1].name = "right.pg";
    inputs[1].graph = make_unique<bdsg::HashGraph>();
    MutablePathDeletableHandleGraph& right = *inputs[1].graph;
    handle_t r1 = right.create_handle("CC");
    handle_t r2 = right.create_handle("GGGG");
    right.create_edge(r1, r2);
    add_ref_path(right, subrange_t{6, 12}, {r1, r2});

    bool fuses = false;
    SECTION("only the reference path crosses the seam") {
        fuses = true;
    }
    SECTION("a path on the left does not go on in the right chunk") {
        add_hap_path(left, subrange_t{0, 8}, {l1, l2});
    }
    SECTION("a path with no piece on the left visits the right seam node") {
        add_hap_path(right, subrange_t{8, 12}, {r2});
    }
    SECTION("an edge leaves the right side of the left seam node") {
        left.create_edge(l2, left.create_handle("T"));
    }
    SECTION("an edge reaches the left side of the right seam node") {
        right.create_edge(right.create_handle("T"), r2);
    }

    GraphCombiner combiner(SeamPolicy::COORD_TRIM, true, false, "test");
    unique_ptr<MutablePathDeletableHandleGraph> combined = combiner.combine(std::move(inputs));

    REQUIRE(spell_path(*combined, "GRCh38#0#chr1[0-12]") == "AAAACCCCGGGG");
    // A fused seam leaves CCCC and GGGG as one node.
    REQUIRE(has_node(*combined, "CCCCGGGG") == fuses);
}

}
}
}
