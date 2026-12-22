/// \file graph_out.cpp
///
/// Unit tests for the output graph and GAF.

#include <cstdio>
#include <fstream>
#include <set>
#include <sstream>
#include <unistd.h>

#include <bdsg/hash_graph.hpp>
#include <gbwt/dynamic_gbwt.h>
#include <htslib/bgzf.h>
#include <htslib/kstring.h>

#include "../../src/unittest/catch.hpp"
#include "../graph_out.hpp"
#include "../mosaic_writer.hpp"
#include "../../src/utility.hpp"

namespace vg {
namespace unittest {

using namespace vg::multipass;

/// The graph 1 ACGTACGT -> 2 GG -> 3 TTTT.
static void make_line(bdsg::HashGraph& graph) {
    const handle_t a = graph.create_handle("ACGTACGT", 1);
    const handle_t b = graph.create_handle("GG", 2);
    const handle_t c = graph.create_handle("TTTT", 3);
    graph.create_edge(a, b);
    graph.create_edge(b, c);
}

static CalledPath::Step step(nid_t id, bool reverse = false) {
    return CalledPath::Step{.node = gbwt::Node::encode(id, reverse)};
}

static CalledPath::Step changed(nid_t id, const string& bases, bool reverse = false) {
    return CalledPath::Step{.node = gbwt::Node::encode(id, reverse), .changed = true, .bases = bases};
}

static string spell(const OutputGraph& out, const vector<gbwt::node_type>& walk) {
    string bases;
    for (gbwt::node_type visit : walk) {
        bases += out.sequence(gbwt::Node::id(visit), gbwt::Node::is_reverse(visit));
    }
    return bases;
}

TEST_CASE("A strand's steps are cut into called paths", "[graph_out][mosaic]") {
    const size_t none = PathCut::NO_PHASE;
    auto as_tuples = [](const vector<PathStretch>& stretches) {
        vector<tuple<size_t, size_t, size_t, size_t>> out;
        for (const PathStretch& s : stretches) {
            out.emplace_back(s.from, s.to, s.phase_set, s.phase_block);
        }
        return out;
    };
    SECTION("around a site left out, and a later stretch of a phase set is named by its position") {
        const vector<size_t> fragments(10, 0);
        REQUIRE(as_tuples(cut_into_stretches(fragments, {{1, 3, 100, 100}, {5, 6, none, 500}, {7, 8, 100, 700}}))
                == vector<tuple<size_t, size_t, size_t, size_t>>{{0, 5, 100, 100}, {6, 9, 100, 700}});
    }
    SECTION("at the start bound of a site whose PS differs, which both stretches take") {
        const vector<size_t> fragments(10, 0);
        REQUIRE(as_tuples(cut_into_stretches(fragments, {{1, 2, 10, 10}, {4, 5, 20, 40}}))
                == vector<tuple<size_t, size_t, size_t, size_t>>{{0, 4, 10, 10}, {4, 9, 20, 20}});
    }
    SECTION("where the fragment changes, and a stretch with no phased site is left out") {
        REQUIRE(as_tuples(cut_into_stretches({0, 0, 0, 1, 1, 1}, {{1, 2, 5, 5}}))
                == vector<tuple<size_t, size_t, size_t, size_t>>{{0, 2, 5, 5}});
    }
}

TEST_CASE("The called paths of a strand run to the ends of the reference path", "[graph_out]") {
    // The reference 1 2 3 4 5 6; a site from 2 to 3 and one from 4 to 5.
    bdsg::HashGraph graph;
    // Named as a haplotype, so the contig its records are on is not its name.
    const path_handle_t reference = graph.create_path_handle("CHM13#0#chr1");
    for (nid_t id = 1; id <= 6; ++id) {
        const handle_t h = graph.create_handle("A", id);
        if (id > 1) {
            graph.create_edge(graph.get_handle(id - 1), h);
        }
        graph.append_step(reference, h);
    }
    auto ids = [](const CalledPath& path) {
        vector<nid_t> out;
        for (const CalledPath::Step& s : path.steps) {
            out.push_back(gbwt::Node::id(s.node));
        }
        return out;
    };

    const ReferencePathTable ref_paths({"CHM13#0#chr1"}, {}, {});

    SECTION("One path of a strand takes both ends") {
        vector<CalledPath> paths{CalledPath{"chr1", 0, 1, 1, {step(2), changed(3, "C"), step(4), step(5)}}};
        REQUIRE(run_to_reference_ends(graph, ref_paths, paths) == 0);
        REQUIRE(ids(paths[0]) == vector<nid_t>{1, 2, 3, 4, 5, 6});
        REQUIRE(paths[0].steps[2].changed);
    }
    SECTION("Of two paths of a strand, the first takes the start and the last the end") {
        vector<CalledPath> paths{CalledPath{"chr1", 0, 1, 1, {step(2), step(3)}},
                                 CalledPath{"chr1", 1, 1, 1, {step(2), step(3)}},
                                 CalledPath{"chr1", 0, 9, 9, {step(4), step(5)}}};
        REQUIRE(run_to_reference_ends(graph, ref_paths, paths) == 0);
        REQUIRE(ids(paths[0]) == vector<nid_t>{1, 2, 3});
        REQUIRE(ids(paths[1]) == vector<nid_t>{1, 2, 3, 4, 5, 6});
        REQUIRE(ids(paths[2]) == vector<nid_t>{4, 5, 6});
    }
    SECTION("A path end off the reference, or backward on it, is left alone and counted") {
        vector<CalledPath> paths{CalledPath{"chr1", 0, 1, 1, {step(5, true), step(4, true)}},
                                 CalledPath{"chr2", 0, 1, 1, {step(2), step(3)}}};
        REQUIRE(run_to_reference_ends(graph, ref_paths, paths) == 4);
        REQUIRE(ids(paths[0]) == vector<nid_t>{5, 4});
        REQUIRE(ids(paths[1]) == vector<nid_t>{2, 3});
    }
    SECTION("Where the contig has no reference path, both ends are left alone and counted") {
        vector<CalledPath> paths{CalledPath{"chr1", 0, 1, 1, {step(2), step(3)}}};
        REQUIRE(run_to_reference_ends(graph, ReferencePathTable({"chr1"}, {}, {}), paths) == 2);
        REQUIRE(ids(paths[0]) == vector<nid_t>{2, 3});
    }
}

TEST_CASE("The bases between a site's bound nodes take what the bound steps add, not their changes",
          "[graph_out]") {
    // An insertion just after the start bound node, given with its step, as the splicer gives it.
    REQUIRE(bases_between_bounds({"ACGTACGTAC", "GG", "TTTT"}, "ACGTACGT", "TTTT") == "ACGG");
    // And one just before the end bound node.
    REQUIRE(bases_between_bounds({"ACGTACGT", "GG", "CATTTT"}, "ACGTACGT", "TTTT") == "GGCA");
    // A bound node whose own bases changed, as an edit site on it changes them, is left out.
    REQUIRE(bases_between_bounds({"ACGTTCGT", "GG", "TTATT"}, "ACGTACGT", "TTTT") == "GG");
    // On a path, bases after the start bound on no node are between the bounds too.
    bdsg::HashGraph graph;
    make_line(graph);
    CalledPath path{"chr1", 0, 1, 1, {step(1), step(2), step(3)}};
    path.steps[0].after = "AC";
    const OutputGraph out(graph, {path}, false);
    size_t compared = 0;
    const vector<StrandAcross> across{StrandAcross{gbwt::Node::encode(1, false), gbwt::Node::encode(3, false),
                                                   {bases_between_bounds({"ACGTACGTAC", "GG", "TTTT"}, "ACGTACGT", "TTTT"), std::nullopt}}};
    REQUIRE(check_graph_out(out, {path}, graph, across, compared).empty());
    REQUIRE(compared == 1);
}

TEST_CASE("A changed step becomes a new node with its bases, and identical changes share it",
          "[graph_out]") {
    bdsg::HashGraph graph;
    make_line(graph);
    CalledPath first{"chr1", 0, 100, 100, {step(1), changed(2, "GA"), step(3)}};
    first.steps[2].after = "CC";
    // The same change read backwards, and node 2 deleted.
    CalledPath second{"chr1", 1, 100, 100, {step(3, true), changed(2, "TC", true), step(1, true)}};
    CalledPath third{"chr1", 1, 200, 200, {step(1), changed(2, ""), step(3)}};
    const OutputGraph out(graph, {first, second, third}, false);
    REQUIRE(out.new_nodes() == 2);
    REQUIRE(out.split_nodes() == 0);
    // New identifiers follow the input's, in the order of the input node changed or followed.
    REQUIRE(out.walks()[0] == vector<gbwt::node_type>{gbwt::Node::encode(1, false), gbwt::Node::encode(4, false),
                                                       gbwt::Node::encode(3, false), gbwt::Node::encode(5, false)});
    REQUIRE(out.sequence(4, false) == "GA");
    REQUIRE(spell(out, out.walks()[0]) == "ACGTACGTGATTTTCC");
    REQUIRE(out.walks()[1][1] == gbwt::Node::encode(4, true));
    REQUIRE(out.walks()[2] == vector<gbwt::node_type>{gbwt::Node::encode(1, false), gbwt::Node::encode(3, false)});
    // The check compares each path with what its strand spells between a site's bounds, here
    // GA on both strands between nodes 1 and 3.
    const vector<StrandAcross> across{StrandAcross{gbwt::Node::encode(1, false), gbwt::Node::encode(3, false), {"GA", "GA"}}};
    size_t compared = 0;
    REQUIRE(check_graph_out(out, {first, second}, graph, across, compared).empty());
    REQUIRE(compared == 2);
    // The third path, which deletes node 2, is not what strand 1 spells.
    const OutputGraph wrong(graph, {third}, false);
    REQUIRE(check_graph_out(wrong, {third}, graph, across, compared).size() == 1);
    REQUIRE(compared == 1);
}

TEST_CASE("A long change is cut into nodes of at most the node length", "[graph_out]") {
    bdsg::HashGraph graph;
    make_line(graph);
    const string inserted(OutputGraph::max_node_length + 10, 'A');
    const OutputGraph out(graph, {CalledPath{"chr1", 0, 1, 1, {step(1), changed(2, "GG" + inserted), step(3)}}}, false);
    REQUIRE(out.new_nodes() == 2);
    REQUIRE(out.length(4) == OutputGraph::max_node_length);
    REQUIRE(spell(out, out.walks()[0]) == "ACGTACGTGG" + inserted + "TTTT");
}

TEST_CASE("The split form cuts a node where a change begins and ends", "[graph_out]") {
    bdsg::HashGraph graph;
    make_line(graph);
    // The fifth base of ACGTACGT becomes T on strand 0, and the fourth becomes A on strand 1,
    // which reads the node backwards.
    const vector<CalledPath> paths{CalledPath{"chr1", 0, 1, 1, {changed(1, "ACGTTCGT"), step(2)}},
                                   CalledPath{"chr1", 1, 1, 1, {step(2, true), changed(1, "ACGTTCGT", true)}}};
    const OutputGraph out(graph, paths, true);
    REQUIRE(out.split_nodes() == 1);
    // Pieces first: 4 ACG, 5 T, 6 A, 7 CGT; then the new nodes T (for the fifth base) and A.
    REQUIRE(out.sequence(4, false) == "ACG");
    REQUIRE(out.sequence(7, false) == "CGT");
    vector<gbwt::node_type> pieces;
    out.translate(gbwt::Node::encode(1, true), pieces);
    REQUIRE(pieces == vector<gbwt::node_type>{gbwt::Node::encode(7, true), gbwt::Node::encode(6, true),
                                              gbwt::Node::encode(5, true), gbwt::Node::encode(4, true)});
    REQUIRE(spell(out, out.walks()[0]) == "ACGTTCGTGG");
    REQUIRE(out.walks()[0].size() == 5);
    REQUIRE(spell(out, out.walks()[1]) == "CCACGTTCGT");
    stringstream table;
    out.write_translation(table);
    REQUIRE(table.str() == "1\t4,5,6,7\n");

    // Bases put at the end of a node that is not cut keep the node.
    const vector<CalledPath> longer{CalledPath{"chr1", 0, 1, 1, {step(1), changed(2, "GGAT"), step(3)}}};
    const OutputGraph grown(graph, longer, true);
    REQUIRE(grown.split_nodes() == 0);
    REQUIRE(spell(grown, grown.walks()[0]) == "ACGTACGTGGATTTTT");
    REQUIRE(grown.walks()[0].size() == 4);
    size_t compared = 0;
    REQUIRE(check_graph_out(grown, longer, graph,
                            {StrandAcross{gbwt::Node::encode(1, false), gbwt::Node::encode(3, false), {"GGAT", std::nullopt}}},
                            compared).empty());
    REQUIRE(compared == 1);
}

TEST_CASE("The GFA has every input path and each called path as a walk of the called sample",
          "[graph_out]") {
    bdsg::HashGraph graph;
    make_line(graph);
    gbwt::vector_type text;
    for (gbwt::node_type visit : {gbwt::Node::encode(1, false), gbwt::Node::encode(2, false),
                                  gbwt::Node::encode(3, false), gbwt::node_type(gbwt::ENDMARKER),
                                  gbwt::Node::encode(3, true), gbwt::Node::encode(2, true),
                                  gbwt::Node::encode(1, true), gbwt::node_type(gbwt::ENDMARKER)}) {
        text.push_back((gbwt::vector_type::value_type)visit);
    }
    gbwt::DynamicGBWT dynamic_gbwt;
    dynamic_gbwt.insert(text, true);
    gbwt::GBWT index(dynamic_gbwt);
    index.addMetadata();
    index.metadata.setSamples({"REF"});
    index.metadata.setContigs({"chr1"});
    index.metadata.setHaplotypes(1);
    index.metadata.addPath(0, 0, 0, 0);
    const vector<CalledPath> paths{CalledPath{"chr1", 1, 1234, 5678, {step(1), changed(2, "GA"), step(3)}}};
    const OutputGraph out(graph, paths, false);
    stringstream gfa;
    out.write_gfa(gfa, index, paths, "HG002.vgcall");
    REQUIRE(gfa.str() == "H\tVN:Z:1.1\nS\t1\tACGTACGT\nS\t2\tGG\nS\t3\tTTTT\nS\t4\tGA\n"
                         "L\t1\t+\t2\t+\t0M\nL\t2\t+\t3\t+\t0M\nL\t1\t+\t4\t+\t0M\nL\t3\t-\t4\t-\t0M\n"
                         "W\tREF\t0\tchr1\t0\t14\t>1>2>3\n"
                         "W\tHG002.vgcall\t2\tchr1\t5678\t5692\t>1>4>3\n");

    SECTION("In the split form, each edge is written once") {
        // The fifth base of node 1 becomes T: node 1 is cut into 4 ACGT, 5 A and 6 CGT, and 7 T
        // is new. The path's edges 6-2 and 2-3 are the input graph's, on the pieces.
        const vector<CalledPath> split_paths{CalledPath{"chr1", 0, 1, 1, {changed(1, "ACGTTCGT"), step(2), step(3)}}};
        const OutputGraph split(graph, split_paths, true);
        stringstream written;
        split.write_gfa(written, index, split_paths, "HG002.vgcall");
        std::multiset<string> links;
        for (string line; getline(written, line);) {
            if (line.rfind("L\t", 0) == 0) {
                links.insert(line);
            }
        }
        REQUIRE(links == std::multiset<string>{"L\t6\t+\t2\t+\t0M", "L\t2\t+\t3\t+\t0M",
                                               "L\t4\t+\t5\t+\t0M", "L\t5\t+\t6\t+\t0M",
                                               "L\t4\t+\t7\t+\t0M", "L\t6\t-\t7\t-\t0M"});
    }
}

TEST_CASE("The FASTA has the bases of each called path under the name of its path", "[graph_out]") {
    bdsg::HashGraph graph;
    make_line(graph);
    // Strand 1 changes node 2 and has bases after node 3. Strand 0 is read backwards, with 100
    // bases in place of node 2, so its 112 bases take two lines.
    CalledPath first{"chr1", 1, 1234, 5678, {step(1), changed(2, "GA"), step(3)}};
    first.steps[2].after = "CC";
    const string long_change(100, 'A');
    const CalledPath second{"chr1", 0, 7, 7, {step(3, true), changed(2, long_change, true), step(1, true)}};
    const vector<CalledPath> paths{first, second};
    const OutputGraph out(graph, paths, false);
    stringstream fasta;
    out.write_fasta(fasta, paths, "HG002.vgcall");
    const string backwards = "AAAA" + long_change + "ACGTACGT";
    REQUIRE(spell(out, out.walks()[1]) == backwards);
    REQUIRE(fasta.str() == ">HG002.vgcall#2#chr1#5678\nACGTACGTGATTTTCC\n"
                           ">HG002.vgcall#1#chr1#7\n" + backwards.substr(0, 80) + "\n"
                           + backwards.substr(80) + "\n");

    SECTION("A record whose bases fill its last line ends with that line") {
        const vector<CalledPath> full{CalledPath{"chr1", 0, 1, 1, {step(1), changed(2, string(68, 'C')), step(3)}}};
        const OutputGraph exact(graph, full, false);
        stringstream written;
        exact.write_fasta(written, full, "S.vgcall");
        REQUIRE(written.str() == ">S.vgcall#1#chr1#1\nACGTACGT" + string(68, 'C') + "TTTT\n");
    }

    SECTION("The split graph spells the same records") {
        const OutputGraph split(graph, paths, true);
        stringstream written;
        split.write_fasta(written, paths, "HG002.vgcall");
        REQUIRE(written.str() == fasta.str());
    }
}

TEST_CASE("An alignment to a rebuilt allele is put on the called path", "[graph_out]") {
    bdsg::HashGraph graph;
    make_line(graph);
    const OutputGraph out(graph, {CalledPath{"chr1", 0, 1, 1, {step(1), changed(2, "GA"), step(3)}}}, false);
    auto sequence = [&](nid_t id, bool reverse) { return out.sequence(id, reverse); };
    // The allele with flanks is CC + ACGTACGTGATTTT; the read matches GTACGTGA, then has T for T
    // and a soft clip of 2.
    Alignment read;
    read.set_sequence("GTACGTGATGG");
    Mapping* mapping = read.mutable_path()->add_mapping();
    mapping->mutable_position()->set_node_id(1);
    mapping->mutable_position()->set_offset(4);
    Edit* match = mapping->add_edit();
    match->set_from_length(9);
    match->set_to_length(9);
    Edit* clip = mapping->add_edit();
    clip->set_to_length(2);
    clip->set_sequence("GG");
    Alignment placed;
    REQUIRE(place_on_walk(read, -2, out.walks()[0], sequence, placed));
    // Node 1 from offset 2, all of node 4, and the first base of node 3, where the clip goes.
    REQUIRE(placed.path().mapping_size() == 3);
    REQUIRE(placed.path().mapping(0).position().node_id() == 1);
    REQUIRE(placed.path().mapping(0).position().offset() == 2);
    REQUIRE(placed.path().mapping(1).position().node_id() == 4);
    REQUIRE(placed.path().mapping(2).position().node_id() == 3);
    REQUIRE(placed.path().mapping(2).edit_size() == 2);
    REQUIRE(placed.path().mapping(2).edit(1).sequence() == "GG");
    // A matched base that the path does not have.
    read.set_sequence("GTACGTGGTGG");
    REQUIRE(!place_on_walk(read, -2, out.walks()[0], sequence, placed));
    // A substitution of a base the path has.
    read.set_sequence("GTACGTGATGG");
    Edit* substitution = mapping->mutable_edit(0);
    substitution->set_from_length(1);
    substitution->set_to_length(1);
    substitution->set_sequence("G");
    Edit* rest = mapping->add_edit();
    *rest = *clip;
    mapping->mutable_edit(1)->set_from_length(8);
    mapping->mutable_edit(1)->set_to_length(8);
    mapping->mutable_edit(1)->clear_sequence();
    REQUIRE(!place_on_walk(read, -2, out.walks()[0], sequence, placed));
    mapping->mutable_edit(0)->set_sequence("A");
    read.set_sequence("ATACGTGATGG");
    REQUIRE(place_on_walk(read, -2, out.walks()[0], sequence, placed));
    // Off the end of the path.
    read.set_sequence("GTACGTGATGG");
    REQUIRE(!place_on_walk(read, 20, out.walks()[0], sequence, placed));
}

/// Return the lines of a BGZF file.
static vector<string> read_lines(const string& path) {
    vector<string> lines;
    BGZF* file = bgzf_open(path.c_str(), "r");
    kstring_t line{0, 0, nullptr};
    while (bgzf_getline(file, '\n', &line) >= 0) {
        lines.emplace_back(line.s, line.l);
    }
    free(line.s);
    bgzf_close(file);
    return lines;
}

TEST_CASE("The GAF tags reads with their strand and moves the reads of a rebuilt allele whole",
          "[graph_out]") {
    bdsg::HashGraph graph;
    make_line(graph);
    const vector<CalledPath> paths{CalledPath{"chr1", 0, 1, 1, {step(1), changed(2, "GA"), step(3)}}};
    const OutputGraph out(graph, paths, false);
    char in_name[] = "graph_out_in_XXXXXX";
    close(mkstemp(in_name));
    {
        ofstream in(in_name);
        in << "kept\t4\t0\t4\t+\t>1\t8\t0\t4\t4\t4\t60\n"
           << "moved\t4\t0\t4\t+\t>2\t2\t0\t2\t2\t2\t60\n"
           << "plain\t4\t0\t4\t+\t>3\t4\t0\t4\t4\t4\t60\n";
    }
    // The read "moved", aligned to the allele with 2 bases of flank, CC + ACGTACGTGATTTT.
    auto reads = make_shared<RealignedReads>();
    reads->site_from = 2;
    reads->site_to = 16;
    reads->length = 16;
    Alignment aligned;
    aligned.set_name("moved");
    aligned.set_sequence("GTGATT");
    Mapping* mapping = aligned.mutable_path()->add_mapping();
    mapping->mutable_position()->set_node_id(1);
    mapping->mutable_position()->set_offset(8);
    Edit* match = mapping->add_edit();
    match->set_from_length(6);
    match->set_to_length(6);
    reads->by_read["moved"] = aligned;
    const vector<RebuiltSiteReads> rebuilt{RebuiltSiteReads{0, gbwt::Node::encode(1, false),
                                                            gbwt::Node::encode(3, false), reads}};
    auto strand_of = [](string_view name) -> optional<pair<int, size_t>> {
        if (name == "plain") {
            return std::nullopt;
        }
        return make_pair(0, (size_t)1);
    };
    const string out_name = string(in_name) + ".gaf.gz";
    const GafCounts counts = write_gaf(in_name, out_name, out, paths, rebuilt, strand_of, false, false);
    const vector<string> lines = read_lines(out_name);
    std::remove(in_name);
    std::remove(out_name.c_str());
    REQUIRE(counts.records == 3);
    REQUIRE(counts.tagged == 2);
    REQUIRE(counts.moved_reads == 1);
    REQUIRE(lines.size() == 3);
    REQUIRE(lines[0] == "kept\t4\t0\t4\t+\t>1\t8\t0\t4\t4\t4\t60\tHP:i:1\tPS:i:1");
    REQUIRE(lines[1].substr(0, lines[1].find('\t')) == "moved");
    REQUIRE(lines[1].find("\t>1>4>3\t") != string::npos);
    REQUIRE(lines[1].ends_with("\tHP:i:1\tPS:i:1"));
    REQUIRE(lines[2] == "plain\t4\t0\t4\t+\t>3\t4\t0\t4\t4\t4\t60");
}


TEST_CASE("The compressed output graph decompresses to the bytes of the uncompressed one",
          "[graph_out]") {
    // More than one BGZF block, and more than the stream's buffer.
    auto write = [](ostream& out) {
        for (size_t i = 0; i < 20000; ++i) {
            out << "S\t" << i + 1 << "\tACGTACGTACGT\n";
        }
    };
    const string plain_path = temp_file::create();
    const string packed_path = temp_file::create();
    write_maybe_compressed(plain_path, false, write);
    write_maybe_compressed(packed_path, true, write);
    std::ifstream plain_in(plain_path);
    const string plain((std::istreambuf_iterator<char>(plain_in)), std::istreambuf_iterator<char>());
    BGZF* packed_in = bgzf_open(packed_path.c_str(), "r");
    REQUIRE(packed_in != nullptr);
    REQUIRE(bgzf_compression(packed_in) == 2);
    string unpacked;
    char buffer[4096];
    for (ssize_t n; (n = bgzf_read(packed_in, buffer, sizeof(buffer))) > 0;) {
        unpacked.append(buffer, n);
    }
    bgzf_close(packed_in);
    REQUIRE(!plain.empty());
    REQUIRE(unpacked == plain);
    temp_file::remove(plain_path);
    temp_file::remove(packed_path);
}
}
}
