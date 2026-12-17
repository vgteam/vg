/// \file combine.cpp
///
/// Unit tests for GraphCombiner.

#include "catch.hpp"
#include "../combine.hpp"

#include "bdsg/hash_graph.hpp"

namespace vg {
namespace unittest {

using namespace std;
using handlegraph::nid_t;
using handlegraph::offset_t;
using handlegraph::PathMetadata;
using handlegraph::PathSense;
using handlegraph::subrange_t;

// A child class to expose the internals for testing.
class TestGraphCombiner : public GraphCombiner {
public:
    TestGraphCombiner(SeamPolicy seam_policy, bool fuse, bool phase_block_is_offset)
        : GraphCombiner(seam_policy, fuse, phase_block_is_offset, "test") {
        // These tests trim each path by its own overlap, and call trim_and_shift before any graph is combined.
        set_lenient(true);
    }
    using GraphCombiner::Chunk;
    using GraphCombiner::SeamState;
    using GraphCombiner::BasePathKey;
    using GraphCombiner::GroupKey;
    using GraphCombiner::PathAtSeam;
    using GraphCombiner::path_start_offset;
    using GraphCombiner::shift_ids_above;
    using GraphCombiner::group_key_of;
    using GraphCombiner::path_prefix;
    using GraphCombiner::path_suffix;
    using GraphCombiner::validate_input;
    using GraphCombiner::validate_chunks;
    using GraphCombiner::describe_reference;
    using GraphCombiner::sort_by_base_path_offset;
    using GraphCombiner::TrimResult;
    using GraphCombiner::trim_and_shift;
    using GraphCombiner::paths_at_seam;
    using GraphCombiner::ingest;
    using GraphCombiner::share_nodes_by_id;
    using GraphCombiner::copy_paths_checked;
    using GraphCombiner::connect_seam;
    using GraphCombiner::merge_path_fragments;
    using GraphCombiner::dest;
    using GraphCombiner::max_node_id;
    using GraphCombiner::seams;
};

/// Spell out the sequence a path visits, so tests can assert on what a path
/// means rather than on which nodes happen to carry it.
static string spell_path(const PathHandleGraph& graph, const string& name) {
    string sequence;
    path_handle_t path = graph.get_path_handle(name);
    for (handle_t h : graph.scan_path(path)) {
        sequence += graph.get_sequence(h);
    }
    return sequence;
}

/// The node a path starts on.
static handle_t first_node(const PathHandleGraph& graph, const path_handle_t& path) {
    return graph.get_handle_of_step(graph.path_begin(path));
}

/// Make a chunk holding an empty HashGraph.
static TestGraphCombiner::Chunk make_chunk(const string& name) {
    TestGraphCombiner::Chunk chunk;
    chunk.name = name;
    chunk.graph = make_unique<bdsg::HashGraph>();
    return chunk;
}

/// The left side of a seam, where each named path of `chunk` has a piece ending at the given offset.
static TestGraphCombiner::SeamState left_ends(const TestGraphCombiner& combiner,
                                              const TestGraphCombiner::Chunk& chunk,
                                              const vector<pair<string, offset_t>>& ends) {
    TestGraphCombiner::SeamState left{0, false, "left.pg"};
    for (const auto& end : ends) {
        path_handle_t p = chunk.graph->get_path_handle(end.first);
        left.path_ends[combiner.group_key_of(*chunk.graph, p)] = TestGraphCombiner::PathAtSeam{end.second, end.first};
    }
    return left;
}

/// Create a path with the given metadata, that visits the given steps.
static path_handle_t add_path(MutablePathHandleGraph& graph, const PathSense& sense,
                              const string& sample, const string& locus, size_t haplotype,
                              size_t phase_block, const subrange_t& subrange,
                              const vector<handle_t>& steps, bool is_circular = false) {
    path_handle_t path = graph.create_path(sense, sample, locus, haplotype, phase_block,
                                           subrange, is_circular);
    for (handle_t h : steps) {
        graph.append_step(path, h);
    }
    return path;
}

/// Create a REFERENCE-sense path.
static path_handle_t add_ref_path(MutablePathHandleGraph& graph, const string& sample,
                                  const string& locus, const subrange_t& subrange,
                                  const vector<handle_t>& steps) {
    return add_path(graph, PathSense::REFERENCE, sample, locus, 0,
                    PathMetadata::NO_PHASE_BLOCK, subrange, steps);
}

/// Collect a graph's path names, sorted so tests do not depend on iteration order.
static vector<string> sorted_path_names(const PathHandleGraph& graph) {
    vector<string> names;
    graph.for_each_path_handle([&](const path_handle_t& p) {
        names.push_back(graph.get_path_name(p));
    });
    std::sort(names.begin(), names.end());
    return names;
}

/// Build a chunk by hand on a locus of GRCh38, without a graph; sorting doesn't look at it.
static TestGraphCombiner::Chunk chunk_on_locus(const string& name, const string& locus,
                                               offset_t start) {
    TestGraphCombiner::Chunk chunk;
    chunk.name = name;
    chunk.ref.base_path_key = TestGraphCombiner::BasePathKey{"GRCh38", locus, 0};
    chunk.ref.start_offset = start;
    return chunk;
}

/// Same, for chunks that differ in sample or haplotype.
static TestGraphCombiner::Chunk chunk_on_base_path(const string& name,
                                                   const TestGraphCombiner::BasePathKey& base_path_key,
                                                   offset_t start) {
    TestGraphCombiner::Chunk chunk;
    chunk.name = name;
    chunk.ref.base_path_key = base_path_key;
    chunk.ref.start_offset = start;
    return chunk;
}

/// Make a 1 bp chunk next to `chunk` on its left, its right, or both, and return them all in order.
/// A left one needs `chunk` to start after 0.
static vector<TestGraphCombiner::Chunk> with_neighbours(const TestGraphCombiner& combiner,
                                                        TestGraphCombiner::Chunk&& chunk,
                                                        bool left, bool right) {
    TestGraphCombiner::BasePathKey key = chunk.ref.base_path_key;
    auto neighbour = [&](const string& name, offset_t start) {
        TestGraphCombiner::Chunk n = make_chunk(name);
        add_ref_path(*n.graph, std::get<0>(key), std::get<1>(key), subrange_t{start, start + 1},
                     {n.graph->create_handle("A")});
        n.ref = combiner.describe_reference(n);
        return n;
    };
    offset_t start = chunk.ref.start_offset;
    offset_t end = chunk.ref.end_offset;
    vector<TestGraphCombiner::Chunk> chunks;
    if (left) {
        chunks.push_back(neighbour("left.pg", start - 1));
    }
    chunks.push_back(std::move(chunk));
    if (right) {
        chunks.push_back(neighbour("right.pg", end));
    }
    return chunks;
}

TEST_CASE("path_start_offset reads the offset from a subrange", "[combine]") {
    TestGraphCombiner offsets(SeamPolicy::RENUMBER, false, true);
    TestGraphCombiner not_offsets(SeamPolicy::RENUMBER, false, false);
    REQUIRE(offsets.path_start_offset(subrange_t{100, 200}, 7) == 100);
    REQUIRE(not_offsets.path_start_offset(subrange_t{100, 200}, 7) == 100);
}

TEST_CASE("path_start_offset prefers a subrange over a phase block when phase blocks are offsets", "[combine]") {
    TestGraphCombiner offsets(SeamPolicy::RENUMBER, false, true);
    REQUIRE(offsets.path_start_offset(subrange_t{100, PathMetadata::NO_END_POSITION},
                                      7) == 100);
}

TEST_CASE("path_start_offset reads the phase block when there is no subrange and phase blocks are offsets", "[combine]") {
    TestGraphCombiner offsets(SeamPolicy::RENUMBER, false, true);
    REQUIRE(offsets.path_start_offset(PathMetadata::NO_SUBRANGE, 7) == 7);
}

TEST_CASE("path_start_offset ignores the phase block when phase blocks are not offsets", "[combine]") {
    TestGraphCombiner not_offsets(SeamPolicy::RENUMBER, false, false);
    REQUIRE(not_offsets.path_start_offset(PathMetadata::NO_SUBRANGE, 7) == 0);
}

TEST_CASE("path_start_offset returns zero with no subrange and no phase block", "[combine]") {
    TestGraphCombiner offsets(SeamPolicy::RENUMBER, false, true);
    TestGraphCombiner not_offsets(SeamPolicy::RENUMBER, false, false);
    REQUIRE(offsets.path_start_offset(PathMetadata::NO_SUBRANGE,
                                      PathMetadata::NO_PHASE_BLOCK) == 0);
    REQUIRE(not_offsets.path_start_offset(PathMetadata::NO_SUBRANGE,
                                          PathMetadata::NO_PHASE_BLOCK) == 0);
}

TEST_CASE("shift_ids_above leaves IDs already above the given ID alone", "[combine]") {
    bdsg::HashGraph graph;
    graph.create_handle("A", 10);
    graph.create_handle("C", 12);
    REQUIRE(TestGraphCombiner::shift_ids_above(&graph, 3) == 0);
    REQUIRE(graph.min_node_id() == 10);
    REQUIRE(graph.max_node_id() == 12);
}

TEST_CASE("shift_ids_above shifts overlapping IDs above the given ID", "[combine]") {
    bdsg::HashGraph graph;
    graph.create_handle("A", 1);
    graph.create_handle("C", 5);
    int64_t shift = TestGraphCombiner::shift_ids_above(&graph, 10);
    REQUIRE(shift == 10);
    REQUIRE(graph.min_node_id() == 11);
    REQUIRE(graph.max_node_id() == 15);
}

TEST_CASE("shift_ids_above moves IDs that start exactly at the given ID above it", "[combine]") {
    // delta is 0 here, which is not negative, so the shift is 1: IDs have to end
    // up strictly above the mark, not on it.
    bdsg::HashGraph graph;
    graph.create_handle("A", 7);
    REQUIRE(TestGraphCombiner::shift_ids_above(&graph, 7) == 1);
    REQUIRE(graph.min_node_id() == 8);
}

TEST_CASE("shift_ids_above returns the shift it applied", "[combine]") {
    bdsg::HashGraph graph;
    graph.create_handle("A", 4);
    graph.create_handle("C", 9);
    int64_t shift = TestGraphCombiner::shift_ids_above(&graph, 20);
    REQUIRE(graph.get_id(graph.get_handle(4 + shift)) == 4 + shift);
    REQUIRE(graph.has_node(9 + shift));
    REQUIRE(!graph.has_node(4));
}

TEST_CASE("group_key_of groups pieces of one path together", "[combine]") {
    bdsg::HashGraph graph;
    handle_t n1 = graph.create_handle("AAAA");

    add_path(graph, PathSense::HAPLOTYPE, "HG002", "chr1", 1, 0,
             PathMetadata::NO_SUBRANGE, {n1});
    add_path(graph, PathSense::HAPLOTYPE, "HG002", "chr1", 1, 10,
             PathMetadata::NO_SUBRANGE, {n1});

    path_handle_t block_0 = graph.get_path_handle("HG002#1#chr1#0");
    path_handle_t block_10 = graph.get_path_handle("HG002#1#chr1#10");

    TestGraphCombiner offsets(SeamPolicy::RENUMBER, false, true);
    TestGraphCombiner not_offsets(SeamPolicy::RENUMBER, false, false);

    SECTION("phase blocks tell paths apart by default") {
        REQUIRE(not_offsets.group_key_of(graph, block_0)
                != not_offsets.group_key_of(graph, block_10));
    }

    SECTION("when phase blocks are offsets the phase block is left out of the key") {
        REQUIRE(offsets.group_key_of(graph, block_0)
                == offsets.group_key_of(graph, block_10));
        // Left out means replaced by NO_PHASE_BLOCK, not kept as some other value.
        REQUIRE(std::get<4>(offsets.group_key_of(graph, block_0))
                == PathMetadata::NO_PHASE_BLOCK);
    }

    SECTION("fragments with different subranges share a key") {
        add_path(graph, PathSense::REFERENCE, "GRCh38", "chr1", 0,
                 PathMetadata::NO_PHASE_BLOCK, subrange_t{0, 4}, {n1});
        add_path(graph, PathSense::REFERENCE, "GRCh38", "chr1", 0,
                 PathMetadata::NO_PHASE_BLOCK, subrange_t{4, 8}, {n1});
        REQUIRE(not_offsets.group_key_of(graph, graph.get_path_handle("GRCh38#0#chr1[0-4]"))
                == not_offsets.group_key_of(graph, graph.get_path_handle("GRCh38#0#chr1[4-8]")));
    }

    SECTION("each identity field on its own is enough to split the group") {
        add_path(graph, PathSense::HAPLOTYPE, "HG002", "chr1", 2, 0,
                 PathMetadata::NO_SUBRANGE, {n1});           // other haplotype
        add_path(graph, PathSense::HAPLOTYPE, "HG002", "chr2", 1, 0,
                 PathMetadata::NO_SUBRANGE, {n1});           // other locus
        add_path(graph, PathSense::HAPLOTYPE, "HG005", "chr1", 1, 0,
                 PathMetadata::NO_SUBRANGE, {n1});           // other sample
        add_path(graph, PathSense::REFERENCE, "HG002", "chr1", 1,
                 PathMetadata::NO_PHASE_BLOCK, subrange_t{0, 4}, {n1});  // other sense

        auto key = [&](const string& name) {
            return not_offsets.group_key_of(graph, graph.get_path_handle(name));
        };
        REQUIRE(key("HG002#1#chr1#0") != key("HG002#2#chr1#0"));
        REQUIRE(key("HG002#1#chr1#0") != key("HG002#1#chr2#0"));
        REQUIRE(key("HG002#1#chr1#0") != key("HG005#1#chr1#0"));
        REQUIRE(key("HG002#1#chr1#0") != key("HG002#1#chr1[0-4]"));
    }
}

TEST_CASE("path_prefix and path_suffix read the ends of a path", "[combine]") {
    bdsg::HashGraph graph;
    handle_t n1 = graph.create_handle("AAAA");
    handle_t n2 = graph.create_handle("CC");
    handle_t n3 = graph.create_handle("GGGTT");
    graph.create_edge(n1, n2);
    graph.create_edge(n2, n3);
    path_handle_t path = add_ref_path(graph, "GRCh38", "chr1", subrange_t{0, 11},
                                      {n1, n2, n3});

    SECTION("a span inside the first or last node stops there") {
        REQUIRE(TestGraphCombiner::path_prefix(graph, path, 3) == "AAA");
        REQUIRE(TestGraphCombiner::path_suffix(graph, path, 3) == "GTT");
    }

    SECTION("a span crossing node boundaries keeps reading") {
        REQUIRE(TestGraphCombiner::path_prefix(graph, path, 7) == "AAAACCG");
        REQUIRE(TestGraphCombiner::path_suffix(graph, path, 7) == "CCGGGTT");
    }

    SECTION("asking for more than the path holds yields all of it") {
        REQUIRE(TestGraphCombiner::path_prefix(graph, path, 20) == "AAAACCGGGTT");
        REQUIRE(TestGraphCombiner::path_suffix(graph, path, 20) == "AAAACCGGGTT");
    }

    SECTION("asking for zero bases or reading an empty path yields nothing") {
        path_handle_t empty = add_ref_path(graph, "GRCh38", "chr2", subrange_t{0, 0}, {});
        REQUIRE(TestGraphCombiner::path_prefix(graph, path, 0) == "");
        REQUIRE(TestGraphCombiner::path_suffix(graph, path, 0) == "");
        REQUIRE(TestGraphCombiner::path_prefix(graph, empty, 5) == "");
        REQUIRE(TestGraphCombiner::path_suffix(graph, empty, 5) == "");
    }

    SECTION("a reverse step reads in the path's orientation") {
        handle_t n4 = graph.create_handle("TTGCA");
        graph.create_edge(n3, graph.flip(n4));
        path_handle_t flipped = add_ref_path(graph, "GRCh38", "chr3", subrange_t{0, 16},
                                             {n1, n2, n3, graph.flip(n4)});
        REQUIRE(TestGraphCombiner::path_suffix(graph, flipped, 6) == "TTGCAA");
    }
}

TEST_CASE("validate_input rejects a subrange end that disagrees with the sequence length", "[combine]") {
    // A subrange claiming 100-999 over 11bp of sequence.
    TestGraphCombiner::Chunk chunk = make_chunk("claim.pg");
    handle_t n1 = chunk.graph->create_handle("AAAAAAAAAAA");
    add_ref_path(*chunk.graph, "GRCh38", "chr1", subrange_t{100, 999}, {n1});

    REQUIRE_THROWS_AS(TestGraphCombiner::validate_input(chunk),
                      PathLengthMismatchError);
    REQUIRE_THROWS_WITH(TestGraphCombiner::validate_input(chunk),
                        Catch::Contains("GRCh38#0#chr1[100-999]"));
}

TEST_CASE("describe_reference fills in every field from the reference path's metadata", "[combine]") {
    TestGraphCombiner combiner(SeamPolicy::COORD_TRIM, false, false);
    TestGraphCombiner::Chunk chunk = make_chunk("left.pg");
    handle_t n1 = chunk.graph->create_handle("AAAA");
    handle_t n2 = chunk.graph->create_handle("CC");
    handle_t n3 = chunk.graph->create_handle("GGGGG");
    chunk.graph->create_edge(n1, n2);
    chunk.graph->create_edge(n2, n3);
    add_ref_path(*chunk.graph, "GRCh38", "chr1", subrange_t{100, 111}, {n1, n2, n3});
    // A haplotype alongside it must not be mistaken for the reference.
    add_path(*chunk.graph, PathSense::HAPLOTYPE, "HG002", "chr1", 1, 0,
             subrange_t{100, 111}, {n1, n2, n3});

    chunk.ref = combiner.describe_reference(chunk);

    REQUIRE(chunk.ref.path_name == "GRCh38#0#chr1[100-111]");
    REQUIRE(chunk.ref.base_path_key == TestGraphCombiner::BasePathKey{"GRCh38", "chr1", 0});
    REQUIRE(chunk.ref.start_offset == 100);
    REQUIRE(chunk.ref.end_offset == 111);
    REQUIRE(chunk.graph->get_id(chunk.ref.start_handle) == chunk.graph->get_id(n1));
    REQUIRE(chunk.graph->get_id(chunk.ref.end_handle) == chunk.graph->get_id(n3));
    REQUIRE(!chunk.graph->get_is_reverse(chunk.ref.start_handle));
    REQUIRE(!chunk.graph->get_is_reverse(chunk.ref.end_handle));
}

TEST_CASE("describe_reference gives a single-node chunk the same start and end node", "[combine]") {
    TestGraphCombiner combiner(SeamPolicy::COORD_TRIM, false, false);
    TestGraphCombiner::Chunk chunk = make_chunk("solo.pg");
    handle_t n1 = chunk.graph->create_handle("AAAA");
    add_ref_path(*chunk.graph, "GRCh38", "chr1", subrange_t{0, 4}, {n1});

    chunk.ref = combiner.describe_reference(chunk);
    REQUIRE(chunk.ref.start_handle == chunk.ref.end_handle);
    REQUIRE(chunk.ref.start_offset == 0);
    REQUIRE(chunk.ref.end_offset == 4);
}

TEST_CASE("describe_reference starts a reference path with no subrange at zero whether or not phase blocks are offsets", "[combine]") {
    // A REFERENCE-sense path may not carry a phase block, so with no subrange there
    // is no offset to read and the chunk can only be placed at offset 0.
    for (bool phase_block_is_offset : {false, true}) {
        TestGraphCombiner combiner(SeamPolicy::COORD_TRIM, false, phase_block_is_offset);
        TestGraphCombiner::Chunk chunk = make_chunk("bare.pg");
        handle_t n1 = chunk.graph->create_handle("AAAA");
        add_ref_path(*chunk.graph, "GRCh38", "chr1", PathMetadata::NO_SUBRANGE, {n1});

        chunk.ref = combiner.describe_reference(chunk);
        REQUIRE(chunk.ref.start_offset == 0);
        REQUIRE(chunk.ref.end_offset == 4);
    }
}

TEST_CASE("describe_reference leaves circularity out of the base path key", "[combine]") {
    TestGraphCombiner combiner(SeamPolicy::COORD_TRIM, false, false);
    TestGraphCombiner::Chunk chunk = make_chunk("circle.pg");
    handle_t n1 = chunk.graph->create_handle("AAAA");
    add_path(*chunk.graph, PathSense::REFERENCE, "GRCh38", "chrM", 0,
             PathMetadata::NO_PHASE_BLOCK, subrange_t{0, 4}, {n1}, true);

    chunk.ref = combiner.describe_reference(chunk);
    REQUIRE(chunk.ref.base_path_key == TestGraphCombiner::BasePathKey{"GRCh38", "chrM", 0});
    REQUIRE(chunk.ref.is_circular);
}

TEST_CASE("describe_reference rejects an input with no reference path", "[combine]") {
    TestGraphCombiner combiner(SeamPolicy::COORD_TRIM, false, false);
    TestGraphCombiner::Chunk chunk = make_chunk("noref.pg");
    add_path(*chunk.graph, PathSense::GENERIC, PathMetadata::NO_SAMPLE_NAME, "plain_contig",
             PathMetadata::NO_HAPLOTYPE, PathMetadata::NO_PHASE_BLOCK,
             PathMetadata::NO_SUBRANGE, {chunk.graph->create_handle("AAAA")});
    REQUIRE_THROWS_AS(combiner.describe_reference(chunk), ReferencePathError);
    REQUIRE_THROWS_WITH(combiner.describe_reference(chunk), Catch::Contains("noref.pg"));
}

TEST_CASE("describe_reference rejects an input with two reference paths", "[combine]") {
    TestGraphCombiner combiner(SeamPolicy::COORD_TRIM, false, false);
    TestGraphCombiner::Chunk chunk = make_chunk("tworef.pg");
    handle_t n1 = chunk.graph->create_handle("AAAA");
    add_ref_path(*chunk.graph, "GRCh38", "chr1", subrange_t{0, 4}, {n1});
    add_ref_path(*chunk.graph, "GRCh38", "chr2", subrange_t{0, 4}, {n1});
    REQUIRE_THROWS_AS(combiner.describe_reference(chunk), ReferencePathError);
    REQUIRE_THROWS_WITH(combiner.describe_reference(chunk), Catch::Contains("tworef.pg"));
}

TEST_CASE("describe_reference rejects an empty reference path", "[combine]") {
    TestGraphCombiner combiner(SeamPolicy::COORD_TRIM, false, false);
    TestGraphCombiner::Chunk chunk = make_chunk("empty.pg");
    add_ref_path(*chunk.graph, "GRCh38", "chr1", PathMetadata::NO_SUBRANGE, {});
    REQUIRE_THROWS_AS(combiner.describe_reference(chunk), ReferencePathError);
    REQUIRE_THROWS_WITH(combiner.describe_reference(chunk), Catch::Contains("empty.pg"));
}

TEST_CASE("describe_reference rejects a reference path that visits its first node in reverse", "[combine]") {
    TestGraphCombiner combiner(SeamPolicy::COORD_TRIM, false, false);
    TestGraphCombiner::Chunk chunk = make_chunk("rev.pg");
    handle_t n1 = chunk.graph->create_handle("AAAA");
    handle_t n2 = chunk.graph->create_handle("CCC");
    chunk.graph->create_edge(chunk.graph->flip(n1), n2);
    add_ref_path(*chunk.graph, "GRCh38", "chr1", subrange_t{0, 7}, {chunk.graph->flip(n1), n2});
    REQUIRE_THROWS_AS(combiner.describe_reference(chunk), ReferencePathError);
    REQUIRE_THROWS_WITH(combiner.describe_reference(chunk), Catch::Contains("GRCh38#0#chr1[0-7]"));
}

TEST_CASE("sort_by_base_path_offset sorts chunks of one base path by offset", "[combine]") {
    TestGraphCombiner combiner(SeamPolicy::COORD_TRIM, false, false);
    vector<TestGraphCombiner::Chunk> chunks;
    chunks.push_back(chunk_on_locus("c", "chr1", 200));
    chunks.push_back(chunk_on_locus("a", "chr1", 0));
    chunks.push_back(chunk_on_locus("b", "chr1", 100));

    combiner.sort_by_base_path_offset(chunks);
    REQUIRE(chunks[0].name == "a");
    REQUIRE(chunks[1].name == "b");
    REQUIRE(chunks[2].name == "c");
}

TEST_CASE("sort_by_base_path_offset keeps base paths in first-seen order with their chunks together", "[combine]") {
    TestGraphCombiner combiner(SeamPolicy::COORD_TRIM, false, false);
    // chr2 is seen first, so it stays first even though chr1 sorts earlier.
    vector<TestGraphCombiner::Chunk> chunks;
    chunks.push_back(chunk_on_locus("y2", "chr2", 100));
    chunks.push_back(chunk_on_locus("x2", "chr1", 100));
    chunks.push_back(chunk_on_locus("y1", "chr2", 0));
    chunks.push_back(chunk_on_locus("x1", "chr1", 0));

    combiner.sort_by_base_path_offset(chunks);
    REQUIRE(chunks[0].name == "y1");
    REQUIRE(chunks[1].name == "y2");
    REQUIRE(chunks[2].name == "x1");
    REQUIRE(chunks[3].name == "x2");
}

TEST_CASE("sort_by_base_path_offset keeps chunks with equal offsets in input order", "[combine]") {
    TestGraphCombiner combiner(SeamPolicy::COORD_TRIM, false, false);
    vector<TestGraphCombiner::Chunk> chunks;
    chunks.push_back(chunk_on_locus("first", "chr1", 50));
    chunks.push_back(chunk_on_locus("second", "chr1", 50));
    chunks.push_back(chunk_on_locus("third", "chr1", 50));

    combiner.sort_by_base_path_offset(chunks);
    REQUIRE(chunks[0].name == "first");
    REQUIRE(chunks[1].name == "second");
    REQUIRE(chunks[2].name == "third");
}

TEST_CASE("sort_by_base_path_offset treats haplotypes of one locus as separate base paths", "[combine]") {
    TestGraphCombiner combiner(SeamPolicy::COORD_TRIM, false, false);
    // All three share sample and locus, so only haplotype can tell the two base
    // paths apart.
    vector<TestGraphCombiner::Chunk> chunks;
    chunks.push_back(chunk_on_base_path("hap2", {"GRCh38", "chr1", 2}, 50));
    chunks.push_back(chunk_on_locus("hap0_late", "chr1", 100));
    chunks.push_back(chunk_on_locus("hap0_early", "chr1", 0));

    combiner.sort_by_base_path_offset(chunks);
    // Base paths lead in first-seen order; hap0's two chunks follow in offset order.
    REQUIRE(chunks[0].name == "hap2");
    REQUIRE(chunks[1].name == "hap0_early");
    REQUIRE(chunks[2].name == "hap0_late");
}

TEST_CASE("validate_chunks rejects neighbouring chunks that spell different sequences over their overlap", "[combine]") {
    TestGraphCombiner combiner(SeamPolicy::COORD_TRIM, false, false);
    vector<TestGraphCombiner::Chunk> chunks;
    chunks.push_back(make_chunk("left.pg"));
    add_ref_path(*chunks[0].graph, "GRCh38", "chr1", subrange_t{0, 10},
                 {chunks[0].graph->create_handle("AAAAAAAAAA")});
    chunks[0].ref = combiner.describe_reference(chunks[0]);
    chunks.push_back(make_chunk("right.pg"));
    handle_t r1 = chunks[1].graph->create_handle("AACCC");
    handle_t r2 = chunks[1].graph->create_handle("GGGGG");
    chunks[1].graph->create_edge(r1, r2);
    add_ref_path(*chunks[1].graph, "GRCh38", "chr1", subrange_t{6, 16}, {r1, r2});
    chunks[1].ref = combiner.describe_reference(chunks[1]);

    // The overlap is [6, 10): the left chunk has AAAA there and the right chunk AACC.
    REQUIRE_THROWS_AS(combiner.validate_chunks(chunks), ChunkOverlapError);
    REQUIRE_THROWS_WITH(combiner.validate_chunks(chunks), Catch::Contains("first differ at base 3"));
}

TEST_CASE("validate_chunks rejects a path running against the reference path", "[combine]") {
    TestGraphCombiner combiner(SeamPolicy::COORD_TRIM, false, false);
    TestGraphCombiner::Chunk chunk = make_chunk("reverse.pg");
    handle_t a = chunk.graph->create_handle("AAAA");
    handle_t b = chunk.graph->create_handle("CCC");
    chunk.graph->create_edge(a, b);
    add_ref_path(*chunk.graph, "GRCh38", "chr1", subrange_t{0, 7}, {a, b});
    add_path(*chunk.graph, PathSense::HAPLOTYPE, "HG002", "chr1", 1, 0,
             subrange_t{0, 7}, {chunk.graph->flip(b), chunk.graph->flip(a)});
    chunk.ref = combiner.describe_reference(chunk);

    // With no neighbouring chunks, only the direction is checked.
    vector<TestGraphCombiner::Chunk> chunks = with_neighbours(combiner, std::move(chunk), false, false);
    REQUIRE_THROWS_AS(combiner.validate_chunks(chunks), ChunkOverlapError);
    REQUIRE_THROWS_WITH(combiner.validate_chunks(chunks),
                        Catch::Contains("runs against the reference path"));
}

TEST_CASE("validate_chunks rejects neighbouring chunks that disagree on circularity", "[combine]") {
    TestGraphCombiner combiner(SeamPolicy::COORD_TRIM, false, false);
    vector<TestGraphCombiner::Chunk> chunks;
    chunks.push_back(make_chunk("left.pg"));
    add_path(*chunks[0].graph, PathSense::REFERENCE, "GRCh38", "chrM", 0,
             PathMetadata::NO_PHASE_BLOCK, subrange_t{0, 4},
             {chunks[0].graph->create_handle("AAAA")}, true);
    chunks[0].ref = combiner.describe_reference(chunks[0]);
    chunks.push_back(make_chunk("right.pg"));
    add_path(*chunks[1].graph, PathSense::REFERENCE, "GRCh38", "chrM", 0,
             PathMetadata::NO_PHASE_BLOCK, subrange_t{4, 7},
             {chunks[1].graph->create_handle("CCC")}, false);
    chunks[1].ref = combiner.describe_reference(chunks[1]);

    REQUIRE_THROWS_AS(combiner.validate_chunks(chunks), InputConflictError);
}

TEST_CASE("trim_and_shift with no overlap and no fusing leaves the chunk unchanged", "[combine]") {
    TestGraphCombiner combiner(SeamPolicy::COORD_TRIM, false, false);
    TestGraphCombiner::Chunk chunk = make_chunk("clean.pg");
    handle_t n1 = chunk.graph->create_handle("AAAA");
    handle_t n2 = chunk.graph->create_handle("CCC");
    chunk.graph->create_edge(n1, n2);
    add_ref_path(*chunk.graph, "GRCh38", "chr1", subrange_t{100, 107}, {n1, n2});
    nid_t before = chunk.graph->get_id(n1);

    TestGraphCombiner::TrimResult trimmed = combiner.trim_and_shift(chunk, left_ends(combiner, chunk, {{"GRCh38#0#chr1[100-107]", 100}}), 5);

    REQUIRE(trimmed.paths.size() == 1);
    REQUIRE(chunk.graph->get_id(first_node(*chunk.graph, trimmed.paths[0])) == before);
    REQUIRE(chunk.graph->get_node_count() == 2);
    REQUIRE(sorted_path_names(*chunk.graph) == vector<string>{"GRCh38#0#chr1[100-107]"});
}

TEST_CASE("trim_and_shift splits the first node at the overlap and shifts coordinates", "[combine]") {
    TestGraphCombiner combiner(SeamPolicy::COORD_TRIM, false, false);
    TestGraphCombiner::Chunk chunk = make_chunk("overlap.pg");
    handle_t n1 = chunk.graph->create_handle("AAAACC");
    handle_t n2 = chunk.graph->create_handle("GGG");
    chunk.graph->create_edge(n1, n2);
    add_ref_path(*chunk.graph, "GRCh38", "chr1", subrange_t{100, 109}, {n1, n2});
    add_path(*chunk.graph, PathSense::HAPLOTYPE, "HG002", "chr1", 1, 0,
             subrange_t{100, 109}, {n1, n2});

    TestGraphCombiner::TrimResult trimmed = combiner.trim_and_shift(chunk, left_ends(combiner, chunk, {{"GRCh38#0#chr1[100-109]", 104}, {"HG002#1#chr1#0[100-109]", 104}}), 5);

    // The overlapping "AAAA" is gone; "CC" remains and is the new start.
    REQUIRE(chunk.graph->get_node_count() == 2);
    REQUIRE(trimmed.paths.size() == 2);
    for (path_handle_t p : trimmed.paths) {
        REQUIRE(chunk.graph->get_sequence(first_node(*chunk.graph, p)) == "CC");
    }
    REQUIRE(spell_path(*chunk.graph, "GRCh38#0#chr1[104-109]") == "CCGGG");
    REQUIRE(spell_path(*chunk.graph, "HG002#1#chr1#0[104-109]") == "CCGGG");
}

TEST_CASE("trim_and_shift shifts the phase block instead of a subrange when phase blocks are offsets", "[combine]") {
    TestGraphCombiner combiner(SeamPolicy::COORD_TRIM, false, true);
    TestGraphCombiner::Chunk chunk = make_chunk("pblock.pg");
    handle_t n1 = chunk.graph->create_handle("AAAACC");
    add_path(*chunk.graph, PathSense::HAPLOTYPE, "HG002", "chr1", 1, 100,
             PathMetadata::NO_SUBRANGE, {n1});

    combiner.trim_and_shift(chunk, left_ends(combiner, chunk, {{"HG002#1#chr1#100", 104}}), 5);

    REQUIRE(sorted_path_names(*chunk.graph) == vector<string>{"HG002#1#chr1#104"});
}

TEST_CASE("trim_and_shift adds a subrange starting at the trimmed length to a path with no subrange", "[combine]") {
    TestGraphCombiner combiner(SeamPolicy::COORD_TRIM, false, false);
    TestGraphCombiner::Chunk chunk = make_chunk("bare.pg");
    handle_t n1 = chunk.graph->create_handle("AAAACC");
    add_path(*chunk.graph, PathSense::GENERIC, PathMetadata::NO_SAMPLE_NAME, "scaffold",
             PathMetadata::NO_HAPLOTYPE, PathMetadata::NO_PHASE_BLOCK,
             PathMetadata::NO_SUBRANGE, {n1});

    combiner.trim_and_shift(chunk, left_ends(combiner, chunk, {{"scaffold", 4}}), 0);

    REQUIRE(sorted_path_names(*chunk.graph) == vector<string>{"scaffold[4]"});
}

TEST_CASE("trim_and_shift keeps each path on its own alleles through a bubble", "[combine]") {
    TestGraphCombiner combiner(SeamPolicy::COORD_TRIM, false, false);
    TestGraphCombiner::Chunk chunk = make_chunk("bubble.pg");
    handle_t n1 = chunk.graph->create_handle("AAAACC");
    handle_t n2 = chunk.graph->create_handle("G");
    handle_t n3 = chunk.graph->create_handle("T");
    handle_t n4 = chunk.graph->create_handle("TTTTT");
    chunk.graph->create_edge(n1, n2);
    chunk.graph->create_edge(n1, n3);
    chunk.graph->create_edge(n2, n4);
    chunk.graph->create_edge(n3, n4);
    add_ref_path(*chunk.graph, "GRCh38", "chr1", subrange_t{100, 112}, {n1, n2, n4});
    add_path(*chunk.graph, PathSense::HAPLOTYPE, "HG002", "chr1", 1, 0,
             subrange_t{100, 112}, {n1, n3, n4});

    combiner.trim_and_shift(chunk, left_ends(combiner, chunk, {{"GRCh38#0#chr1[100-112]", 104}, {"HG002#1#chr1#0[100-112]", 104}}), 0);

    REQUIRE(spell_path(*chunk.graph, "GRCh38#0#chr1[104-112]") == "CCGTTTTT");
    REQUIRE(spell_path(*chunk.graph, "HG002#1#chr1#0[104-112]") == "CCTTTTTT");
}

TEST_CASE("trim_and_shift does not trim or shift a path with no piece in the left chunk", "[combine]") {
    TestGraphCombiner combiner(SeamPolicy::COORD_TRIM, false, false);
    TestGraphCombiner::Chunk chunk = make_chunk("partial.pg");
    handle_t n1 = chunk.graph->create_handle("AAAACC");
    handle_t n2 = chunk.graph->create_handle("GGG");
    handle_t n3 = chunk.graph->create_handle("T");
    chunk.graph->create_edge(n1, n2);
    chunk.graph->create_edge(n2, n3);
    add_ref_path(*chunk.graph, "GRCh38", "chr1", subrange_t{100, 110}, {n1, n2, n3});
    add_path(*chunk.graph, PathSense::HAPLOTYPE, "HG002", "chr1", 1, 0,
             subrange_t{106, 110}, {n2, n3});

    combiner.trim_and_shift(chunk, left_ends(combiner, chunk, {{"GRCh38#0#chr1[100-110]", 104}}), 0);
    REQUIRE(spell_path(*chunk.graph, "GRCh38#0#chr1[104-110]") == "CCGGGT");
    REQUIRE(spell_path(*chunk.graph, "HG002#1#chr1#0[106-110]") == "GGGT");
}

TEST_CASE("paths_at_seam returns where each path starts or ends", "[combine]") {
    TestGraphCombiner combiner(SeamPolicy::COORD_TRIM, false, false);
    TestGraphCombiner::Chunk chunk = make_chunk("seam.pg");
    handle_t n1 = chunk.graph->create_handle("AAAA");
    handle_t n2 = chunk.graph->create_handle("CCC");
    chunk.graph->create_edge(n1, n2);
    add_ref_path(*chunk.graph, "GRCh38", "chr1", subrange_t{100, 107}, {n1, n2});
    add_path(*chunk.graph, PathSense::HAPLOTYPE, "HG002", "chr1", 1, 0,
             subrange_t{200, 207}, {n1, n2});
    path_handle_t ref = chunk.graph->get_path_handle("GRCh38#0#chr1[100-107]");
    path_handle_t hap = chunk.graph->get_path_handle("HG002#1#chr1#0[200-207]");
    TestGraphCombiner::GroupKey ref_key = combiner.group_key_of(*chunk.graph, ref);
    TestGraphCombiner::GroupKey hap_key = combiner.group_key_of(*chunk.graph, hap);

    SECTION("each path's start") {
        auto starts = combiner.paths_at_seam(chunk, vector<path_handle_t>{ref, hap}, true);
        REQUIRE(starts.size() == 2);
        REQUIRE(starts.at(ref_key).offset == 100);
        REQUIRE(starts.at(hap_key).offset == 200);
    }

    SECTION("each path's end") {
        auto ends = combiner.paths_at_seam(chunk, vector<path_handle_t>{ref, hap}, false);
        REQUIRE(ends.size() == 2);
        REQUIRE(ends.at(ref_key).offset == 107);
        REQUIRE(ends.at(hap_key).offset == 207);
    }
}

TEST_CASE("paths_at_seam rejects two pieces of one path among the paths given", "[combine]") {
    TestGraphCombiner combiner(SeamPolicy::COORD_TRIM, false, false);
    TestGraphCombiner::Chunk chunk = make_chunk("twice.pg");
    handle_t n1 = chunk.graph->create_handle("AAAA");
    handle_t n2 = chunk.graph->create_handle("CCC");
    chunk.graph->create_edge(n1, n2);
    add_ref_path(*chunk.graph, "GRCh38", "chr1", subrange_t{0, 7}, {n1, n2});
    path_handle_t short_piece = add_path(*chunk.graph, PathSense::HAPLOTYPE, "HG002", "chr1", 1, 0,
                                         subrange_t{0, 4}, {n1});
    path_handle_t long_piece = add_path(*chunk.graph, PathSense::HAPLOTYPE, "HG002", "chr1", 1, 0,
                                        subrange_t{0, 7}, {n1, n2});
    vector<path_handle_t> both{short_piece, long_piece};
    REQUIRE_THROWS_AS(combiner.paths_at_seam(chunk, both, true), ChunkOverlapError);
    REQUIRE_THROWS_WITH(combiner.paths_at_seam(chunk, both, true),
                        Catch::Contains("two pieces of one path"));
}

TEST_CASE("ingest makes the first input dest unchanged", "[combine]") {
    TestGraphCombiner combiner(SeamPolicy::RENUMBER, false, false);
    TestGraphCombiner::Chunk chunk = make_chunk("first.pg");
    chunk.graph->create_handle("AAAA", 5);
    chunk.graph->create_handle("CCC", 9);

    int64_t shift = combiner.ingest(chunk);

    REQUIRE(shift == 0);
    REQUIRE(combiner.max_node_id == 9);
    REQUIRE(combiner.dest != nullptr);
    REQUIRE(combiner.dest->has_node(5));
    REQUIRE(combiner.dest->has_node(9));
    // The graph was moved out of the chunk, not copied.
    REQUIRE(chunk.graph == nullptr);
}

TEST_CASE("ingest shifts a second input's IDs above the first when renumbering", "[combine]") {
    TestGraphCombiner combiner(SeamPolicy::RENUMBER, false, false);
    TestGraphCombiner::Chunk left = make_chunk("left.pg");
    handle_t l1 = left.graph->create_handle("AAAA", 1);
    add_ref_path(*left.graph, "GRCh38", "chr1", subrange_t{0, 4}, {l1});
    combiner.ingest(left);

    TestGraphCombiner::Chunk right = make_chunk("right.pg");
    handle_t r1 = right.graph->create_handle("CCC", 1);
    handle_t r2 = right.graph->create_handle("GG", 2);
    right.graph->create_edge(r1, r2);
    add_ref_path(*right.graph, "GRCh38", "chr1", subrange_t{4, 9}, {r1, r2});

    int64_t shift = combiner.ingest(right);

    REQUIRE(shift > 0);
    // Both chunks' nodes are present and none was overwritten.
    REQUIRE(combiner.dest->get_node_count() == 3);
    REQUIRE(combiner.dest->get_sequence(combiner.dest->get_handle(1)) == "AAAA");
    REQUIRE(combiner.dest->get_sequence(combiner.dest->get_handle(1 + shift)) == "CCC");
    REQUIRE(combiner.dest->has_edge(combiner.dest->get_handle(1 + shift),
                                    combiner.dest->get_handle(2 + shift)));
    REQUIRE(combiner.max_node_id == 2 + shift);
    REQUIRE(sorted_path_names(*combiner.dest)
            == vector<string>{"GRCh38#0#chr1[0-4]", "GRCh38#0#chr1[4-9]"});
    // The source is released rather than held until combine finishes.
    REQUIRE(right.graph == nullptr);
}

TEST_CASE("ingest does not shift node IDs when nodes are shared by ID", "[combine]") {
    TestGraphCombiner combiner(SeamPolicy::SHARED_IDS, false, false);
    TestGraphCombiner::Chunk left = make_chunk("left.pg");
    handle_t l1 = left.graph->create_handle("AAAA", 1);
    handle_t l2 = left.graph->create_handle("CCC", 2);
    left.graph->create_edge(l1, l2);
    add_ref_path(*left.graph, "GRCh38", "chr1", subrange_t{0, 7}, {l1, l2});
    combiner.ingest(left);

    TestGraphCombiner::Chunk right = make_chunk("right.pg");
    handle_t r2 = right.graph->create_handle("CCC", 2);   // the shared node
    handle_t r3 = right.graph->create_handle("GG", 3);
    right.graph->create_edge(r2, r3);
    add_ref_path(*right.graph, "GRCh38", "chr1", subrange_t{4, 9}, {r2, r3});

    int64_t shift = combiner.ingest(right);

    REQUIRE(shift == 0);
    REQUIRE(combiner.dest->get_node_count() == 3);
    REQUIRE(combiner.max_node_id == 3);
    REQUIRE(spell_path(*combiner.dest, "GRCh38#0#chr1[4-9]") == "CCCGG");
}

TEST_CASE("share_nodes_by_id reuses an ID already in dest and creates a new one", "[combine]") {
    TestGraphCombiner combiner(SeamPolicy::SHARED_IDS, false, false);
    combiner.dest = make_unique<bdsg::HashGraph>();
    handle_t d1 = combiner.dest->create_handle("AAAA", 1);
    handle_t d2 = combiner.dest->create_handle("CCC", 2);
    combiner.dest->create_edge(d1, d2);

    TestGraphCombiner::Chunk chunk = make_chunk("more.pg");
    chunk.graph->create_handle("CCC", 2);      // already in dest
    chunk.graph->create_handle("GG", 3);       // new

    combiner.share_nodes_by_id(chunk);

    REQUIRE(combiner.dest->get_node_count() == 3);
    REQUIRE(combiner.dest->get_sequence(combiner.dest->get_handle(2)) == "CCC");
    REQUIRE(combiner.dest->get_sequence(combiner.dest->get_handle(3)) == "GG");
}

TEST_CASE("share_nodes_by_id copies nodes with no edges into the resulting graph", "[combine]") {
    TestGraphCombiner combiner(SeamPolicy::SHARED_IDS, false, false);
    combiner.dest = make_unique<bdsg::HashGraph>();
    TestGraphCombiner::Chunk chunk = make_chunk("island.pg");
    chunk.graph->create_handle("TTTT", 7);

    combiner.share_nodes_by_id(chunk);

    REQUIRE(combiner.dest->has_node(7));
    REQUIRE(combiner.dest->get_sequence(combiner.dest->get_handle(7)) == "TTTT");
}

TEST_CASE("share_nodes_by_id keeps the orientation of every kind of edge", "[combine]") {
    for (bool from_rev : {false, true}) {
        for (bool to_rev : {false, true}) {
            TestGraphCombiner combiner(SeamPolicy::SHARED_IDS, false, false);
            combiner.dest = make_unique<bdsg::HashGraph>();
            TestGraphCombiner::Chunk chunk = make_chunk("edge.pg");
            chunk.graph->create_handle("AAAA", 1);
            chunk.graph->create_handle("CCC", 2);
            chunk.graph->create_edge(chunk.graph->get_handle(1, from_rev),
                                     chunk.graph->get_handle(2, to_rev));

            combiner.share_nodes_by_id(chunk);

            REQUIRE(combiner.dest->get_edge_count() == 1);
            REQUIRE(combiner.dest->has_edge(combiner.dest->get_handle(1, from_rev),
                                            combiner.dest->get_handle(2, to_rev)));
        }
    }
}

TEST_CASE("share_nodes_by_id rejects a repeated ID with a different sequence", "[combine]") {
    TestGraphCombiner combiner(SeamPolicy::SHARED_IDS, false, false);
    combiner.dest = make_unique<bdsg::HashGraph>();
    combiner.dest->create_handle("CCC", 2);
    TestGraphCombiner::Chunk chunk = make_chunk("clash.pg");
    chunk.graph->create_handle("GGG", 2);
    REQUIRE_THROWS_AS(combiner.share_nodes_by_id(chunk), InputConflictError);
    REQUIRE_THROWS_WITH(combiner.share_nodes_by_id(chunk), Catch::Contains("Node 2"));
}

TEST_CASE("copy_paths_checked carries a path's metadata across with it", "[combine]") {
    TestGraphCombiner combiner(SeamPolicy::SHARED_IDS, false, false);
    combiner.dest = make_unique<bdsg::HashGraph>();
    handle_t d1 = combiner.dest->create_handle("AAAA", 1);
    handle_t d2 = combiner.dest->create_handle("CCC", 2);
    combiner.dest->create_edge(d1, d2);

    TestGraphCombiner::Chunk chunk = make_chunk("paths.pg");
    handle_t c1 = chunk.graph->create_handle("AAAA", 1);
    handle_t c2 = chunk.graph->create_handle("CCC", 2);
    chunk.graph->create_edge(c1, c2);
    add_ref_path(*chunk.graph, "GRCh38", "chr1", subrange_t{0, 7}, {c1, c2});
    add_path(*chunk.graph, PathSense::HAPLOTYPE, "HG002", "chr1", 1, 3,
             PathMetadata::NO_SUBRANGE, {c1, c2});
    add_path(*chunk.graph, PathSense::GENERIC, PathMetadata::NO_SAMPLE_NAME, "scaffold",
             PathMetadata::NO_HAPLOTYPE, PathMetadata::NO_PHASE_BLOCK,
             PathMetadata::NO_SUBRANGE, {c2}, true);

    combiner.copy_paths_checked(chunk);

    SECTION("every path is copied under its own name") {
        REQUIRE(sorted_path_names(*combiner.dest)
                == vector<string>{"GRCh38#0#chr1[0-7]", "HG002#1#chr1#3", "scaffold"});
    }

    SECTION("the metadata fields come across one for one") {
        path_handle_t hap = combiner.dest->get_path_handle("HG002#1#chr1#3");
        REQUIRE(combiner.dest->get_sense(hap) == PathSense::HAPLOTYPE);
        REQUIRE(combiner.dest->get_sample_name(hap) == "HG002");
        REQUIRE(combiner.dest->get_locus_name(hap) == "chr1");
        REQUIRE(combiner.dest->get_haplotype(hap) == 1);
        REQUIRE(combiner.dest->get_phase_block(hap) == 3);

        path_handle_t ref = combiner.dest->get_path_handle("GRCh38#0#chr1[0-7]");
        REQUIRE(combiner.dest->get_sense(ref) == PathSense::REFERENCE);
        REQUIRE(combiner.dest->get_subrange(ref) == subrange_t{0, 7});

        REQUIRE(combiner.dest->get_is_circular(combiner.dest->get_path_handle("scaffold")));
    }

    SECTION("the steps are copied in order onto dest's nodes") {
        REQUIRE(spell_path(*combiner.dest, "GRCh38#0#chr1[0-7]") == "AAAACCC");
        REQUIRE(combiner.dest->get_step_count(
                    combiner.dest->get_path_handle("GRCh38#0#chr1[0-7]")) == 2);
    }
}

TEST_CASE("copy_paths_checked rejects a path name that is already in dest", "[combine]") {
    TestGraphCombiner combiner(SeamPolicy::RENUMBER, false, false);
    combiner.dest = make_unique<bdsg::HashGraph>();
    add_ref_path(*combiner.dest, "GRCh38", "chr1", subrange_t{0, 4},
                 {combiner.dest->create_handle("AAAA")});
    TestGraphCombiner::Chunk chunk = make_chunk("dup.pg");
    add_ref_path(*chunk.graph, "GRCh38", "chr1", subrange_t{0, 4},
                 {chunk.graph->create_handle("AAAA")});
    REQUIRE_THROWS_AS(combiner.copy_paths_checked(chunk), InputConflictError);
    REQUIRE_THROWS_WITH(combiner.copy_paths_checked(chunk), Catch::Contains("GRCh38#0#chr1[0-4]"));
}

TEST_CASE("connect_seam without fusing joins each path's last node on the left to its first node in the chunk, once per pair", "[combine]") {
    TestGraphCombiner combiner(SeamPolicy::COORD_TRIM, false, false);
    combiner.dest = make_unique<bdsg::HashGraph>();
    // On the left, the reference path and haplotype 2 end on AAAA; haplotype 1 goes on to TT.
    handle_t left = combiner.dest->create_handle("AAAA", 1);
    handle_t hap_end = combiner.dest->create_handle("TT", 2);
    handle_t start = combiner.dest->create_handle("CCC", 3);
    handle_t end = combiner.dest->create_handle("GG", 4);
    combiner.dest->create_edge(start, end);
    // The chunk's pieces of all three paths start on CCC.
    path_handle_t ref = add_ref_path(*combiner.dest, "GRCh38", "chr1", subrange_t{4, 9}, {start, end});
    path_handle_t hap1 = add_path(*combiner.dest, PathSense::HAPLOTYPE, "HG002", "chr1", 1, 0,
                                  subrange_t{6, 11}, {start, end});
    path_handle_t hap2 = add_path(*combiner.dest, PathSense::HAPLOTYPE, "HG002", "chr1", 2, 0,
                                  subrange_t{4, 9}, {start, end});

    TestGraphCombiner::SeamState base_path_end{combiner.dest->get_id(left), false, "left.pg"};
    base_path_end.path_ends[combiner.group_key_of(*combiner.dest, ref)] =
        TestGraphCombiner::PathAtSeam{4, "GRCh38#0#chr1[0-4]", combiner.dest->get_id(left), false};
    base_path_end.path_ends[combiner.group_key_of(*combiner.dest, hap1)] =
        TestGraphCombiner::PathAtSeam{6, "HG002#1#chr1#0[0-6]", combiner.dest->get_id(hap_end), false};
    base_path_end.path_ends[combiner.group_key_of(*combiner.dest, hap2)] =
        TestGraphCombiner::PathAtSeam{4, "HG002#2#chr1#0[0-4]", combiner.dest->get_id(left), false};

    handle_t new_end = combiner.connect_seam(
        base_path_end, {"GRCh38#0#chr1[4-9]", "HG002#1#chr1#0[6-11]", "HG002#2#chr1#0[4-9]"}, end, false);

    REQUIRE(combiner.dest->has_edge(left, start));
    REQUIRE(combiner.dest->has_edge(hap_end, start));
    // CCC to GG, plus one edge from each of AAAA and TT.
    REQUIRE(combiner.dest->get_edge_count() == 3);
    REQUIRE(combiner.dest->get_node_count() == 4);
    // Nothing was fused, so the chunk's own end is still the reference's end.
    REQUIRE(new_end == end);
}

TEST_CASE("connect_seam with fusing merges the two seam nodes into one", "[combine]") {
    TestGraphCombiner combiner(SeamPolicy::COORD_TRIM, true, false);
    combiner.dest = make_unique<bdsg::HashGraph>();
    handle_t before = combiner.dest->create_handle("TT", 1);
    handle_t left = combiner.dest->create_handle("AAAA", 2);
    handle_t start = combiner.dest->create_handle("CCC", 3);
    handle_t end = combiner.dest->create_handle("GG", 4);
    combiner.dest->create_edge(before, left);
    combiner.dest->create_edge(start, end);
    add_ref_path(*combiner.dest, "GRCh38", "chr1", subrange_t{0, 6}, {before, left});
    add_ref_path(*combiner.dest, "GRCh38", "chr1", subrange_t{6, 11}, {start, end});
    combiner.max_node_id = 4;

    TestGraphCombiner::SeamState base_path_end{combiner.dest->get_id(left), false, "left.pg"};
    handle_t new_end = combiner.connect_seam(base_path_end, {"GRCh38#0#chr1[6-11]"}, end, true);

    REQUIRE(combiner.dest->get_node_count() == 3);
    REQUIRE(spell_path(*combiner.dest, "GRCh38#0#chr1[0-6]") == "TTAAAACCC");
    REQUIRE(new_end == end);
    REQUIRE(combiner.max_node_id >= combiner.dest->max_node_id());
}

TEST_CASE("connect_seam fusing a single-node chunk returns the handle to the fused node", "[combine]") {
    // When the chunk's reference ends on the very node being fused, the old
    // handle is destroyed by the fuse; the caller must get the new one back.
    TestGraphCombiner combiner(SeamPolicy::COORD_TRIM, true, false);
    combiner.dest = make_unique<bdsg::HashGraph>();
    handle_t left = combiner.dest->create_handle("AAAA", 1);
    handle_t start = combiner.dest->create_handle("CCC", 2);
    add_ref_path(*combiner.dest, "GRCh38", "chr1", subrange_t{4, 7}, {start});
    combiner.max_node_id = 2;

    TestGraphCombiner::SeamState base_path_end{combiner.dest->get_id(left), false, "left.pg"};
    handle_t new_end = combiner.connect_seam(base_path_end, {"GRCh38#0#chr1[4-7]"}, start, true);

    REQUIRE(combiner.dest->get_node_count() == 1);
    REQUIRE(combiner.dest->has_node(combiner.dest->get_id(new_end)));
    REQUIRE(combiner.dest->get_sequence(new_end) == "AAAACCC");
    REQUIRE(combiner.max_node_id >= combiner.dest->max_node_id());
}

TEST_CASE("connect_seam refuses to fuse a seam node that has an edge on the side being fused", "[combine]") {
    TestGraphCombiner combiner(SeamPolicy::COORD_TRIM, true, false);
    combiner.dest = make_unique<bdsg::HashGraph>();
    handle_t left = combiner.dest->create_handle("AAAA", 1);
    handle_t start = combiner.dest->create_handle("CCC", 2);
    handle_t other = combiner.dest->create_handle("GG", 3);
    combiner.dest->create_edge(left, other);
    add_ref_path(*combiner.dest, "GRCh38", "chr1", subrange_t{4, 7}, {start});
    combiner.max_node_id = 3;

    TestGraphCombiner::SeamState base_path_end{combiner.dest->get_id(left), false, "left.pg"};
    REQUIRE_THROWS_AS(combiner.connect_seam(base_path_end, {"GRCh38#0#chr1[4-7]"}, start, true),
                      std::logic_error);
}

TEST_CASE("merge_path_fragments merges two abutting fragments into one path spanning both", "[combine]") {
    TestGraphCombiner combiner(SeamPolicy::RENUMBER, false, false);
    combiner.dest = make_unique<bdsg::HashGraph>();
    handle_t n1 = combiner.dest->create_handle("AAAA");
    handle_t n2 = combiner.dest->create_handle("CCC");
    add_ref_path(*combiner.dest, "GRCh38", "chr1", subrange_t{0, 4}, {n1});
    add_ref_path(*combiner.dest, "GRCh38", "chr1", subrange_t{4, 7}, {n2});

    combiner.merge_path_fragments();

    REQUIRE(sorted_path_names(*combiner.dest) == vector<string>{"GRCh38#0#chr1[0-7]"});
    REQUIRE(spell_path(*combiner.dest, "GRCh38#0#chr1[0-7]") == "AAAACCC");
    // Nothing joined the two before, so the merge has to say they abut.
    REQUIRE(combiner.dest->has_edge(n1, n2));
}

TEST_CASE("merge_path_fragments keeps the name of a lone fragment", "[combine]") {
    TestGraphCombiner combiner(SeamPolicy::RENUMBER, false, false);
    combiner.dest = make_unique<bdsg::HashGraph>();
    handle_t n1 = combiner.dest->create_handle("AAAA");
    add_ref_path(*combiner.dest, "GRCh38", "chr1", subrange_t{0, 4}, {n1});

    combiner.merge_path_fragments();

    REQUIRE(sorted_path_names(*combiner.dest) == vector<string>{"GRCh38#0#chr1[0-4]"});
}

TEST_CASE("merge_path_fragments keeps the name of a lone path with no subrange", "[combine]") {
    TestGraphCombiner combiner(SeamPolicy::RENUMBER, false, false);
    combiner.dest = make_unique<bdsg::HashGraph>();
    handle_t n1 = combiner.dest->create_handle("AAAACCCC");
    add_ref_path(*combiner.dest, "GRCh38", "chr1", PathMetadata::NO_SUBRANGE, {n1});

    combiner.merge_path_fragments();

    REQUIRE(sorted_path_names(*combiner.dest) == vector<string>{"GRCh38#0#chr1"});
}

TEST_CASE("merge_path_fragments does not repeat steps that two fragments share", "[combine]") {
    TestGraphCombiner combiner(SeamPolicy::SHARED_IDS, false, false);
    combiner.dest = make_unique<bdsg::HashGraph>();
    handle_t n1 = combiner.dest->create_handle("AAAA");
    handle_t n2 = combiner.dest->create_handle("CC");
    handle_t n3 = combiner.dest->create_handle("GGG");
    combiner.dest->create_edge(n1, n2);
    combiner.dest->create_edge(n2, n3);
    // Both fragments cross n2: it must appear once in the merge, not twice.
    add_ref_path(*combiner.dest, "GRCh38", "chr1", subrange_t{0, 6}, {n1, n2});
    add_ref_path(*combiner.dest, "GRCh38", "chr1", subrange_t{4, 9}, {n2, n3});

    combiner.merge_path_fragments();

    REQUIRE(spell_path(*combiner.dest, "GRCh38#0#chr1[0-9]") == "AAAACCGGG");
    REQUIRE(combiner.dest->get_step_count(
                combiner.dest->get_path_handle("GRCh38#0#chr1[0-9]")) == 3);
}

TEST_CASE("merge_path_fragments does not merge fragments of different paths", "[combine]") {
    TestGraphCombiner combiner(SeamPolicy::RENUMBER, false, false);
    combiner.dest = make_unique<bdsg::HashGraph>();
    handle_t x1 = combiner.dest->create_handle("AAAA");
    handle_t x2 = combiner.dest->create_handle("CCC");
    handle_t y1 = combiner.dest->create_handle("TTTT");
    handle_t y2 = combiner.dest->create_handle("GGG");
    add_ref_path(*combiner.dest, "GRCh38", "chr1", subrange_t{0, 4}, {x1});
    add_ref_path(*combiner.dest, "GRCh38", "chr1", subrange_t{4, 7}, {x2});
    add_ref_path(*combiner.dest, "GRCh38", "chr2", subrange_t{0, 4}, {y1});
    add_ref_path(*combiner.dest, "GRCh38", "chr2", subrange_t{4, 7}, {y2});

    combiner.merge_path_fragments();

    REQUIRE(sorted_path_names(*combiner.dest)
            == vector<string>{"GRCh38#0#chr1[0-7]", "GRCh38#0#chr2[0-7]"});
    REQUIRE(spell_path(*combiner.dest, "GRCh38#0#chr1[0-7]") == "AAAACCC");
    REQUIRE(spell_path(*combiner.dest, "GRCh38#0#chr2[0-7]") == "TTTTGGG");
    REQUIRE(!combiner.dest->has_edge(x2, y1));
}

TEST_CASE("merge_path_fragments merges three fragments given out of order in coordinate order", "[combine]") {
    TestGraphCombiner combiner(SeamPolicy::RENUMBER, false, false);
    combiner.dest = make_unique<bdsg::HashGraph>();
    handle_t n3 = combiner.dest->create_handle("GGG");
    handle_t n1 = combiner.dest->create_handle("AAAA");
    handle_t n2 = combiner.dest->create_handle("CC");
    add_ref_path(*combiner.dest, "GRCh38", "chr1", subrange_t{6, 9}, {n3});
    add_ref_path(*combiner.dest, "GRCh38", "chr1", subrange_t{0, 4}, {n1});
    add_ref_path(*combiner.dest, "GRCh38", "chr1", subrange_t{4, 6}, {n2});

    combiner.merge_path_fragments();

    REQUIRE(sorted_path_names(*combiner.dest) == vector<string>{"GRCh38#0#chr1[0-9]"});
    REQUIRE(spell_path(*combiner.dest, "GRCh38#0#chr1[0-9]") == "AAAACCGGG");
    REQUIRE(combiner.dest->has_edge(n1, n2));
    REQUIRE(combiner.dest->has_edge(n2, n3));
}

TEST_CASE("merge_path_fragments keeps the phase block of a merged haplotype path", "[combine]") {
    TestGraphCombiner combiner(SeamPolicy::RENUMBER, false, false);
    combiner.dest = make_unique<bdsg::HashGraph>();
    handle_t n1 = combiner.dest->create_handle("AAAA");
    handle_t n2 = combiner.dest->create_handle("CCC");
    add_path(*combiner.dest, PathSense::HAPLOTYPE, "HG002", "chr22", 2, 4,
             subrange_t{0, 4}, {n1});
    add_path(*combiner.dest, PathSense::HAPLOTYPE, "HG002", "chr22", 2, 4,
             subrange_t{4, 7}, {n2});

    combiner.merge_path_fragments();

    REQUIRE(sorted_path_names(*combiner.dest) == vector<string>{"HG002#2#chr22#4[0-7]"});
    path_handle_t merged = combiner.dest->get_path_handle("HG002#2#chr22#4[0-7]");
    REQUIRE(combiner.dest->get_phase_block(merged) == 4);
    REQUIRE(combiner.dest->get_sense(merged) == PathSense::HAPLOTYPE);
}

TEST_CASE("merge_path_fragments positions fragments by phase block when phase blocks are offsets", "[combine]") {
    TestGraphCombiner combiner(SeamPolicy::RENUMBER, false, true);
    combiner.dest = make_unique<bdsg::HashGraph>();
    handle_t n1 = combiner.dest->create_handle("AAAA");
    handle_t n2 = combiner.dest->create_handle("CCC");
    add_path(*combiner.dest, PathSense::HAPLOTYPE, "HG002", "chr1", 1, 0,
             PathMetadata::NO_SUBRANGE, {n1});
    add_path(*combiner.dest, PathSense::HAPLOTYPE, "HG002", "chr1", 1, 4,
             PathMetadata::NO_SUBRANGE, {n2});

    combiner.merge_path_fragments();

    REQUIRE(sorted_path_names(*combiner.dest) == vector<string>{"HG002#1#chr1#0[0-7]"});
    REQUIRE(spell_path(*combiner.dest, "HG002#1#chr1#0[0-7]") == "AAAACCC");
}

TEST_CASE("merge_path_fragments keeps a circular path circular", "[combine]") {
    TestGraphCombiner combiner(SeamPolicy::RENUMBER, false, false);
    combiner.dest = make_unique<bdsg::HashGraph>();
    handle_t n1 = combiner.dest->create_handle("AAAA");
    handle_t n2 = combiner.dest->create_handle("CCC");
    add_path(*combiner.dest, PathSense::REFERENCE, "GRCh38", "chrM", 0,
             PathMetadata::NO_PHASE_BLOCK, subrange_t{0, 4}, {n1}, true);
    add_path(*combiner.dest, PathSense::REFERENCE, "GRCh38", "chrM", 0,
             PathMetadata::NO_PHASE_BLOCK, subrange_t{4, 7}, {n2}, true);

    combiner.merge_path_fragments();

    REQUIRE(sorted_path_names(*combiner.dest) == vector<string>{"GRCh38#0#chrM[0-7]"});
    REQUIRE(combiner.dest->get_is_circular(
                combiner.dest->get_path_handle("GRCh38#0#chrM[0-7]")));
}

TEST_CASE("merge_path_fragments rejects fragments that disagree on circularity", "[combine]") {
    TestGraphCombiner combiner(SeamPolicy::RENUMBER, false, false);
    combiner.dest = make_unique<bdsg::HashGraph>();
    handle_t n1 = combiner.dest->create_handle("AAAA");
    handle_t n2 = combiner.dest->create_handle("CCC");
    add_path(*combiner.dest, PathSense::REFERENCE, "GRCh38", "chrM", 0,
             PathMetadata::NO_PHASE_BLOCK, subrange_t{0, 4}, {n1}, true);
    add_path(*combiner.dest, PathSense::REFERENCE, "GRCh38", "chrM", 0,
             PathMetadata::NO_PHASE_BLOCK, subrange_t{4, 7}, {n2}, false);
    REQUIRE_THROWS_AS(combiner.merge_path_fragments(), InputConflictError);
    REQUIRE_THROWS_WITH(combiner.merge_path_fragments(), Catch::Contains("chrM"));
}

TEST_CASE("merge_path_fragments rejects a gap in a reference path", "[combine]") {
    TestGraphCombiner combiner(SeamPolicy::RENUMBER, false, false);
    combiner.dest = make_unique<bdsg::HashGraph>();
    add_ref_path(*combiner.dest, "GRCh38", "chr1", subrange_t{0, 4},
                 {combiner.dest->create_handle("AAAA")});
    add_ref_path(*combiner.dest, "GRCh38", "chr1", subrange_t{6, 9},
                 {combiner.dest->create_handle("CCC")});
    REQUIRE_THROWS_AS(combiner.merge_path_fragments(), FragmentMergeError);
    REQUIRE_THROWS_WITH(combiner.merge_path_fragments(), Catch::Contains("Gap of 2 bp"));
    REQUIRE_THROWS_WITH(combiner.merge_path_fragments(), Catch::Contains("A reference path cannot have gaps"));
}

TEST_CASE("merge_path_fragments keeps a haplotype's pieces on either side of a gap as separate paths", "[combine]") {
    TestGraphCombiner combiner(SeamPolicy::RENUMBER, false, false);
    combiner.dest = make_unique<bdsg::HashGraph>();
    handle_t n1 = combiner.dest->create_handle("AAAA");
    handle_t n2 = combiner.dest->create_handle("CCC");
    handle_t n3 = combiner.dest->create_handle("GGG");
    add_path(*combiner.dest, PathSense::HAPLOTYPE, "HG002", "chr1", 1, 0,
             subrange_t{0, 4}, {n1});
    add_path(*combiner.dest, PathSense::HAPLOTYPE, "HG002", "chr1", 1, 0,
             subrange_t{4, 7}, {n2});
    add_path(*combiner.dest, PathSense::HAPLOTYPE, "HG002", "chr1", 1, 0,
             subrange_t{10, 13}, {n3});

    combiner.merge_path_fragments();

    REQUIRE(sorted_path_names(*combiner.dest)
            == vector<string>{"HG002#1#chr1#0[0-7]", "HG002#1#chr1#0[10-13]"});
    REQUIRE(spell_path(*combiner.dest, "HG002#1#chr1#0[0-7]") == "AAAACCC");
    REQUIRE(spell_path(*combiner.dest, "HG002#1#chr1#0[10-13]") == "GGG");
    // The gap is not bridged.
    REQUIRE(!combiner.dest->has_edge(n2, n3));
}

TEST_CASE("merge_path_fragments renames a lone piece after a gap when phase blocks are offsets", "[combine]") {
    TestGraphCombiner combiner(SeamPolicy::RENUMBER, false, true);
    combiner.dest = make_unique<bdsg::HashGraph>();
    handle_t n1 = combiner.dest->create_handle("AAAA");
    handle_t n2 = combiner.dest->create_handle("CCC");
    handle_t n3 = combiner.dest->create_handle("GG");
    add_path(*combiner.dest, PathSense::HAPLOTYPE, "HG002", "chr1", 1, 0,
             PathMetadata::NO_SUBRANGE, {n1});
    add_path(*combiner.dest, PathSense::HAPLOTYPE, "HG002", "chr1", 1, 4,
             PathMetadata::NO_SUBRANGE, {n2});
    add_path(*combiner.dest, PathSense::HAPLOTYPE, "HG002", "chr1", 1, 10,
             PathMetadata::NO_SUBRANGE, {n3});

    combiner.merge_path_fragments();

    // The lone piece is renamed like the merged one, not left as HG002#1#chr1#10.
    REQUIRE(sorted_path_names(*combiner.dest)
            == vector<string>{"HG002#1#chr1#0[0-7]", "HG002#1#chr1#0[10-12]"});
    REQUIRE(spell_path(*combiner.dest, "HG002#1#chr1#0[10-12]") == "GG");
}

TEST_CASE("merge_path_fragments rejects a gap in a circular path", "[combine]") {
    TestGraphCombiner combiner(SeamPolicy::RENUMBER, false, false);
    combiner.dest = make_unique<bdsg::HashGraph>();
    add_path(*combiner.dest, PathSense::HAPLOTYPE, "HG002", "chrM", 1, 0,
             subrange_t{0, 4}, {combiner.dest->create_handle("AAAA")}, true);
    add_path(*combiner.dest, PathSense::HAPLOTYPE, "HG002", "chrM", 1, 0,
             subrange_t{6, 9}, {combiner.dest->create_handle("CCC")}, true);
    REQUIRE_THROWS_AS(combiner.merge_path_fragments(), FragmentMergeError);
    REQUIRE_THROWS_WITH(combiner.merge_path_fragments(), Catch::Contains("A circular path cannot have gaps"));
}

TEST_CASE("merge_path_fragments rejects phase blocks that do not line up as offsets", "[combine]") {
    // Blocks 0 and 2 overlap, so this is not a gap, but 0 + 4bp should be followed by block 4.
    TestGraphCombiner combiner(SeamPolicy::RENUMBER, false, true);
    combiner.dest = make_unique<bdsg::HashGraph>();
    add_path(*combiner.dest, PathSense::HAPLOTYPE, "HG002", "chr1", 1, 0,
             PathMetadata::NO_SUBRANGE, {combiner.dest->create_handle("AAAA")});
    add_path(*combiner.dest, PathSense::HAPLOTYPE, "HG002", "chr1", 1, 2,
             PathMetadata::NO_SUBRANGE, {combiner.dest->create_handle("CCCC")});
    REQUIRE_THROWS_AS(combiner.merge_path_fragments(), FragmentMergeError);
    REQUIRE_THROWS_WITH(combiner.merge_path_fragments(), Catch::Contains("HG002#1#chr1#0"));
}

TEST_CASE("merge_path_fragments rejects fragments that overlap on nodes they do not share", "[combine]") {
    TestGraphCombiner combiner(SeamPolicy::RENUMBER, false, false);
    combiner.dest = make_unique<bdsg::HashGraph>();
    handle_t n1 = combiner.dest->create_handle("AAAAAAAAAA");
    handle_t n2 = combiner.dest->create_handle("CCCCCCCCCC");
    // Offsets 5-10 are in both fragments but on different nodes, so merging would spell them twice.
    add_path(*combiner.dest, PathSense::HAPLOTYPE, "HG1", "chr1", 1, 0, subrange_t{0, 10}, {n1});
    add_path(*combiner.dest, PathSense::HAPLOTYPE, "HG1", "chr1", 1, 0, subrange_t{5, 15}, {n2});

    REQUIRE_THROWS_AS(combiner.merge_path_fragments(), FragmentMergeError);
    // The check comes before any change, so dest is left as it was.
    REQUIRE(sorted_path_names(*combiner.dest)
            == vector<string>{"HG1#1#chr1#0[0-10]", "HG1#1#chr1#0[5-15]"});
    REQUIRE(combiner.dest->get_edge_count() == 0);
}

TEST_CASE("merge_path_fragments rejects an overlap that shared steps only partly cover", "[combine]") {
    TestGraphCombiner combiner(SeamPolicy::SHARED_IDS, false, false);
    combiner.dest = make_unique<bdsg::HashGraph>();
    handle_t n1 = combiner.dest->create_handle("AAAA");
    handle_t n2 = combiner.dest->create_handle("CC");
    handle_t y = combiner.dest->create_handle("AA");
    handle_t n3 = combiner.dest->create_handle("GGG");
    combiner.dest->create_edge(n1, n2);
    combiner.dest->create_edge(y, n2);
    combiner.dest->create_edge(n2, n3);
    // The fragments overlap on offsets 2-6, but share only n2 (4-6) there.
    add_ref_path(*combiner.dest, "GRCh38", "chr1", subrange_t{0, 6}, {n1, n2});
    add_ref_path(*combiner.dest, "GRCh38", "chr1", subrange_t{2, 9}, {y, n2, n3});

    REQUIRE_THROWS_AS(combiner.merge_path_fragments(), FragmentMergeError);
}

TEST_CASE("combine gives an empty graph for no inputs", "[combine]") {
    SeamPolicy seam_policy = GENERATE(SeamPolicy::RENUMBER, SeamPolicy::SHARED_IDS,
                                      SeamPolicy::COORD_TRIM);
    CAPTURE(seam_policy);
    TestGraphCombiner combiner(seam_policy, false, false);
    unique_ptr<MutablePathDeletableHandleGraph> combined = combiner.combine({});
    REQUIRE(combined != nullptr);
    REQUIRE(combined->get_node_count() == 0);
    REQUIRE(combined->get_path_count() == 0);
}

TEST_CASE("combine returns a lone input unchanged", "[combine]") {
    SeamPolicy seam_policy = GENERATE(SeamPolicy::RENUMBER, SeamPolicy::SHARED_IDS,
                                      SeamPolicy::COORD_TRIM);
    CAPTURE(seam_policy);
    vector<GraphCombiner::Input> inputs(1);
    inputs[0].name = "only.pg";
    inputs[0].graph = make_unique<bdsg::HashGraph>();
    MutablePathDeletableHandleGraph& graph = *inputs[0].graph;
    handle_t a = graph.create_handle("GATT");
    handle_t b = graph.create_handle("ACA");
    graph.create_edge(a, b);
    add_ref_path(graph, "GRCh38", "chr1", subrange_t{100, 107}, {a, b});
    MutablePathDeletableHandleGraph* original = inputs[0].graph.get();

    TestGraphCombiner combiner(seam_policy, false, false);
    unique_ptr<MutablePathDeletableHandleGraph> combined = combiner.combine(std::move(inputs));
    REQUIRE(combined.get() == original);
    REQUIRE(sorted_path_names(*combined) == vector<string>{"GRCh38#0#chr1[100-107]"});
    REQUIRE(spell_path(*combined, "GRCh38#0#chr1[100-107]") == "GATTACA");
}

TEST_CASE("combine merges two adjoining pieces of a reference path from one input", "[combine]") {
    vector<GraphCombiner::Input> inputs(1);
    inputs[0].name = "split.pg";
    inputs[0].graph = make_unique<bdsg::HashGraph>();
    MutablePathDeletableHandleGraph& graph = *inputs[0].graph;
    handle_t n1 = graph.create_handle("AAAA");
    handle_t n2 = graph.create_handle("CCC");
    nid_t id1 = graph.get_id(n1);
    nid_t id2 = graph.get_id(n2);
    add_ref_path(graph, "GRCh38", "chr1", subrange_t{0, 4}, {n1});
    add_ref_path(graph, "GRCh38", "chr1", subrange_t{4, 7}, {n2});

    TestGraphCombiner combiner(SeamPolicy::RENUMBER, false, false);
    unique_ptr<MutablePathDeletableHandleGraph> combined = combiner.combine(std::move(inputs));
    REQUIRE(sorted_path_names(*combined) == vector<string>{"GRCh38#0#chr1[0-7]"});
    REQUIRE(spell_path(*combined, "GRCh38#0#chr1[0-7]") == "AAAACCC");
    REQUIRE(combined->has_edge(combined->get_handle(id1), combined->get_handle(id2)));
}

TEST_CASE("combine trims a one-node chunk between two others", "[combine]") {
    bool fuse = GENERATE(false, true);
    CAPTURE(fuse);
    vector<GraphCombiner::Input> inputs(3);

    inputs[0].name = "a.pg";
    inputs[0].graph = make_unique<bdsg::HashGraph>();
    handle_t a1 = inputs[0].graph->create_handle("AAAA");
    handle_t a2 = inputs[0].graph->create_handle("CCCC");
    inputs[0].graph->create_edge(a1, a2);
    add_ref_path(*inputs[0].graph, "GRCh38", "chr1", subrange_t{0, 8}, {a1, a2});

    inputs[1].name = "b.pg";
    inputs[1].graph = make_unique<bdsg::HashGraph>();
    add_ref_path(*inputs[1].graph, "GRCh38", "chr1", subrange_t{6, 12},
                 {inputs[1].graph->create_handle("CCGGGG")});

    inputs[2].name = "c.pg";
    inputs[2].graph = make_unique<bdsg::HashGraph>();
    add_ref_path(*inputs[2].graph, "GRCh38", "chr1", subrange_t{10, 16},
                 {inputs[2].graph->create_handle("GGTTTT")});

    TestGraphCombiner combiner(SeamPolicy::COORD_TRIM, fuse, false);
    unique_ptr<MutablePathDeletableHandleGraph> combined = combiner.combine(std::move(inputs));
    REQUIRE(sorted_path_names(*combined) == vector<string>{"GRCh38#0#chr1[0-16]"});
    REQUIRE(spell_path(*combined, "GRCh38#0#chr1[0-16]") == "AAAACCCCGGGGTTTT");
    // Without fusing the four nodes are joined in a line; fusing leaves AAAA and one fused node.
    REQUIRE(combined->get_node_count() == (fuse ? 2 : 4));
    REQUIRE(combined->get_edge_count() == (fuse ? 1 : 3));
}

TEST_CASE("combine trims chunks of two reference paths in one run without joining them", "[combine]") {
    bool fuse = GENERATE(false, true);
    CAPTURE(fuse);
    vector<GraphCombiner::Input> inputs(4);
    // Given out of order and interleaved, so sorting has to group each reference path's chunks.
    inputs[0].name = "chr1_right.pg";
    inputs[0].graph = make_unique<bdsg::HashGraph>();
    add_ref_path(*inputs[0].graph, "GRCh38", "chr1", subrange_t{6, 12},
                 {inputs[0].graph->create_handle("CCGGGG")});

    inputs[1].name = "chr2_left.pg";
    inputs[1].graph = make_unique<bdsg::HashGraph>();
    add_ref_path(*inputs[1].graph, "GRCh38", "chr2", subrange_t{0, 4},
                 {inputs[1].graph->create_handle("TTTT")});

    inputs[2].name = "chr1_left.pg";
    inputs[2].graph = make_unique<bdsg::HashGraph>();
    handle_t a1 = inputs[2].graph->create_handle("AAAA");
    handle_t a2 = inputs[2].graph->create_handle("CCCC");
    inputs[2].graph->create_edge(a1, a2);
    add_ref_path(*inputs[2].graph, "GRCh38", "chr1", subrange_t{0, 8}, {a1, a2});

    inputs[3].name = "chr2_right.pg";
    inputs[3].graph = make_unique<bdsg::HashGraph>();
    add_ref_path(*inputs[3].graph, "GRCh38", "chr2", subrange_t{2, 8},
                 {inputs[3].graph->create_handle("TTGGGG")});

    TestGraphCombiner combiner(SeamPolicy::COORD_TRIM, fuse, false);
    unique_ptr<MutablePathDeletableHandleGraph> combined = combiner.combine(std::move(inputs));
    REQUIRE(sorted_path_names(*combined)
            == vector<string>{"GRCh38#0#chr1[0-12]", "GRCh38#0#chr2[0-8]"});
    REQUIRE(spell_path(*combined, "GRCh38#0#chr1[0-12]") == "AAAACCCCGGGG");
    REQUIRE(spell_path(*combined, "GRCh38#0#chr2[0-8]") == "TTTTGGGG");
    // No edge joins chr1 to chr2: without fusing, two inside chr1 and one inside chr2.
    REQUIRE(combined->get_node_count() == (fuse ? 3 : 5));
    REQUIRE(combined->get_edge_count() == (fuse ? 1 : 3));
}

TEST_CASE("combine trims haplotype paths positioned by phase block", "[combine]") {
    bool fuse = GENERATE(false, true);
    CAPTURE(fuse);
    vector<GraphCombiner::Input> inputs(2);

    inputs[0].name = "left.pg";
    inputs[0].graph = make_unique<bdsg::HashGraph>();
    handle_t a1 = inputs[0].graph->create_handle("AAAA");
    handle_t a2 = inputs[0].graph->create_handle("CCCC");
    inputs[0].graph->create_edge(a1, a2);
    add_ref_path(*inputs[0].graph, "GRCh38", "chr1", subrange_t{0, 8}, {a1, a2});
    add_path(*inputs[0].graph, PathSense::HAPLOTYPE, "HG1", "chr1", 1, 0,
             PathMetadata::NO_SUBRANGE, {a1, a2});

    inputs[1].name = "right.pg";
    inputs[1].graph = make_unique<bdsg::HashGraph>();
    handle_t b = inputs[1].graph->create_handle("CCGGGG");
    add_ref_path(*inputs[1].graph, "GRCh38", "chr1", subrange_t{6, 12}, {b});
    add_path(*inputs[1].graph, PathSense::HAPLOTYPE, "HG1", "chr1", 1, 6,
             PathMetadata::NO_SUBRANGE, {b});

    // Fusing makes the two haplotype pieces share the fused node, which merging must not reject.
    TestGraphCombiner combiner(SeamPolicy::COORD_TRIM, fuse, true);
    unique_ptr<MutablePathDeletableHandleGraph> combined = combiner.combine(std::move(inputs));
    REQUIRE(sorted_path_names(*combined)
            == vector<string>{"GRCh38#0#chr1[0-12]", "HG1#1#chr1#0[0-12]"});
    REQUIRE(spell_path(*combined, "HG1#1#chr1#0[0-12]") == "AAAACCCCGGGG");
}

TEST_CASE("combine rejects haplotype paths with no coordinates in trimmed chunks", "[combine]") {
    vector<GraphCombiner::Input> inputs(2);

    inputs[0].name = "left.pg";
    inputs[0].graph = make_unique<bdsg::HashGraph>();
    handle_t a1 = inputs[0].graph->create_handle("AAAA");
    handle_t a2 = inputs[0].graph->create_handle("CCCC");
    inputs[0].graph->create_edge(a1, a2);
    add_ref_path(*inputs[0].graph, "GRCh38", "chr1", subrange_t{0, 8}, {a1, a2});
    add_path(*inputs[0].graph, PathSense::HAPLOTYPE, "HG1", "chr1", 1, 0,
             PathMetadata::NO_SUBRANGE, {a1, a2});

    inputs[1].name = "right.pg";
    inputs[1].graph = make_unique<bdsg::HashGraph>();
    handle_t b = inputs[1].graph->create_handle("CCGGGG");
    add_ref_path(*inputs[1].graph, "GRCh38", "chr1", subrange_t{6, 12}, {b});
    add_path(*inputs[1].graph, PathSense::HAPLOTYPE, "HG1", "chr1", 1, 0,
             PathMetadata::NO_SUBRANGE, {b});

    // Both pieces are named HG1#1#chr1#0 and so both start at 0; they cannot meet at the seam.
    TestGraphCombiner combiner(SeamPolicy::COORD_TRIM, false, false);
    REQUIRE_THROWS_AS(combiner.combine(std::move(inputs)), ChunkOverlapError);
}

}
}
