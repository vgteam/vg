/// \file gref_routes.cpp
///
/// Unit tests for flat records that are parents of records on gRef fragments: which differences
/// become parents, their routes, and putting them back.

#include <numeric>

#include <bdsg/hash_graph.hpp>
#include <bdsg/overlays/path_position_overlays.hpp>

#include "../../src/unittest/catch.hpp"
#include "../block_records.hpp"
#include "../nested_record_check.hpp"

namespace vg {
namespace unittest {

using namespace vg::multipass;

namespace {

/// A reference 1-2-3, whose middle node 2 is one G, and a fragment that hangs off it: nodes 15,
/// 10, 11, 14 and 13 in that order, with node 12 beside node 11. A strand goes from node 1 to
/// part of the fragment, back through node 2, on along node 13 and to node 3.
struct RouteGraph {
    bdsg::HashGraph graph;
    // The sequences of the nodes.
    const string n1 = "TTTTTTTTTT";
    const string x1 = "ACATTACATTACATTACATTACATTACATT";
    const string x2 = "CTTACCTTACCTTACCTTACCTTACCTTAC";
    const string y = "TACCATACCATACCATACCATACCATACCATACCATACCATACCATACCATACCATACCA";
    const string n3 = "TTTTTTTTTT";

    /// Make the graph, with a fragment path named `fragment` over nodes `on_fragment`.
    RouteGraph(const string& fragment, const vector<nid_t>& on_fragment) {
        const vector<pair<nid_t, string>> nodes{{1, n1}, {2, "G"}, {3, n3}, {15, "CCCCAAAACCCCAAAACCCC"},
                                                {10, x1}, {11, "A"}, {12, "C"}, {14, x2}, {13, y}};
        for (const auto& [id, sequence] : nodes) {
            graph.create_handle(sequence, id);
        }
        for (const auto& [from, to] : vector<pair<nid_t, nid_t>>{
                 {1, 2}, {2, 3}, {1, 10}, {15, 10}, {10, 11}, {10, 12}, {11, 14}, {12, 14}, {14, 2}, {14, 13},
                 {2, 13}, {13, 3}}) {
            graph.create_edge(graph.get_handle(from), graph.get_handle(to));
        }
        const path_handle_t path = graph.create_path_handle(fragment);
        for (const nid_t id : on_fragment) {
            graph.append_step(path, graph.get_handle(id));
        }
    }

    /// Return the walk over `ids` with where each step starts.
    SpelledWalk walk(const vector<nid_t>& ids) const {
        SpelledWalk spelled;
        spelled.starts.push_back(0);
        for (const nid_t id : ids) {
            spelled.steps.push_back(graph.get_handle(id));
            spelled.starts.push_back(spelled.starts.back() + graph.get_length(graph.get_handle(id)));
        }
        return spelled;
    }

    string spell(const vector<nid_t>& ids) const {
        string bases;
        for (const nid_t id : ids) {
            bases += graph.get_sequence(graph.get_handle(id));
        }
        return bases;
    }
};

/// The records of a run of the strands `walks` against the reference walk 1-2-3, with the
/// fragments of `fixture` selected, and their check.
struct RoutedRecords {
    vector<vcflib::Variant> records;
    vector<WrittenLine> lines;
    shared_ptr<FlatRun> run;
};

RoutedRecords route_and_write(RouteGraph& fixture, const vector<vector<nid_t>>& walks,
                              BlockRecordWriter& writer, const RouteFragments& fragments) {
    RoutedRecords out;
    vector<string> strands;
    for (const vector<nid_t>& walk : walks) {
        strands.push_back(fixture.spell(walk));
    }
    FlatRefusal refused{};
    out.run = writer.align_flat(fixture.spell({1, 2, 3}), strands, refused);
    REQUIRE(out.run);
    out.run->id = ">1>3";
    out.run->phase_set = 7;
    out.run->reference_walk = fixture.walk({1, 2, 3});
    for (size_t s = 0; s < walks.size(); ++s) {
        out.run->strands[s].walk = fixture.walk(walks[s]);
    }
    writer.set_route_fragments(&fragments);
    writer.route_flat(fixture.graph, *out.run);
    vector<size_t> cuts(out.run->cuts.size());
    std::iota(cuts.begin(), cuts.end(), 0);
    const FlatSite flat{out.run, 0, {0, 1}, cuts};
    SiteRecord record{};
    record.variant.sequenceName = "chr1";
    record.variant.position = 1;
    record.variant.id = ">1>3";
    record.variant.ref = out.run->reference;
    record.variant.alleles = {out.run->reference};
    record.variant.format = {"GT", "PS"};
    record.variant.samples["sample"]["GT"] = {"0|1"};
    record.variant.samples["sample"]["PS"] = {"7"};
    record.unflattened_position = 1;
    record.trav_to_allele = {{0, 0}, {1, 1}};
    bdsg::PositionOverlay positioned(&fixture.graph);
    writer.write_flat(positioned, flat, "sample", nullptr, record, GLLayout::IMajor,
                      [&](const vcflib::Variant& line, size_t) {
                          out.records.push_back(line);
                          return true;
                      });
    for (const vcflib::Variant& line : out.records) {
        WrittenLine written{line.sequenceName, line.position, line.id, line.alleles,
                            line.samples.at("sample").at("GT").front(), {}};
        if (line.info.contains("RT")) {
            written.routes = line.info.at("RT");
        }
        out.lines.push_back(written);
    }
    return out;
}

/// Return the failures of the check of `lines` against the run's reference and strands.
vector<string> check(const RoutedRecords& routed) {
    NestedRecordCheck checker;
    checker.regions.push_back(StrandRegion{.id = ">1>3", .contig = "chr1", .position = 1,
                                           .ref = routed.run->reference,
                                           .strands = {routed.run->strands[0].sequence,
                                                       routed.run->strands[1].sequence}});
    checker.lines = routed.lines;
    size_t unphased = 0;
    return checker.check(unphased);
}

const string FRAGMENT = "gref_CHM13#0#chr1_1_alt";

}

TEST_CASE("A difference that holds variation nested in a gRef fragment is a parent",
          "[flat_records][gref_routes]") {
    // Strand 0 differs from the fragment at node 12; strand 1 follows it exactly.
    const vector<vector<nid_t>> walks{{1, 10, 12, 14, 2, 13, 3}, {1, 10, 11, 14, 2, 13, 3}};

    SECTION("Both strands share the parent, whose route has a piece for each stretch on the fragment") {
        RouteGraph fixture(FRAGMENT, {15, 10, 11, 14, 13});
        const RouteFragments fragments = index_route_fragments(
            fixture.graph, [](const string&) { return true; }, [](const string&) { return (int64_t)0; });
        REQUIRE(fragments.fragments.size() == 1);
        REQUIRE(fragments.fragments[0].contig == "chr1_1_alt");
        BlockRecordWriter writer;
        const RoutedRecords routed = route_and_write(fixture, walks, writer, fragments);
        REQUIRE(routed.records.size() == 2);
        const vcflib::Variant& parent = routed.records[0];
        REQUIRE(parent.sequenceName == "chr1");
        REQUIRE(parent.alt.size() == 1);
        // The ALT has the fragment's bases: node 11's A, not strand 0's C.
        REQUIRE(parent.alt[0] == fixture.x1 + "A" + fixture.x2 + "G" + fixture.y);
        REQUIRE(parent.samples.at("sample").at("GT").front() == "1|1");
        // Leaving the fragment for node 2 and coming back makes two pieces, in ALT order, of
        // the bases actually followed: not node 15, the fragment's first 20 bases.
        REQUIRE(parent.info.at("RT") == vector<string>{"chr1_1_alt:21-81@0|chr1_1_alt:82-141@62"});
        REQUIRE(parent.info.at("AT") == vector<string>{">2", "."});
        // The record on the fragment gives strand 0 its C, and strand 1 the fragment's A.
        const vcflib::Variant& child = routed.records[1];
        REQUIRE(child.sequenceName == "chr1_1_alt");
        REQUIRE(child.position == 51);
        REQUIRE(child.ref == "A");
        REQUIRE(child.alt == vector<string>{"C"});
        REQUIRE(child.samples.at("sample").at("GT").front() == "1|0");
        // The records are numbered together, under the owner's ID.
        REQUIRE(parent.id == ">1>3_0");
        REQUIRE(child.id == ">1>3_1");
        REQUIRE(check(routed).empty());
    }

    SECTION("A strand that visits another fragment's node between two of F's is still on F") {
        RouteGraph fixture(FRAGMENT, {15, 10, 11, 14, 13});
        fixture.graph.append_step(fixture.graph.create_path_handle("gref_CHM13#0#chr1_2_alt"),
                                  fixture.graph.get_handle(12));
        const RouteFragments fragments = index_route_fragments(
            fixture.graph, [](const string&) { return true; }, [](const string&) { return (int64_t)0; });
        REQUIRE(fragments.fragments.size() == 2);
        BlockRecordWriter writer;
        const RoutedRecords routed = route_and_write(fixture, walks, writer, fragments);
        REQUIRE(routed.records.size() == 2);
        REQUIRE(routed.records[0].info.at("RT") == vector<string>{"chr1_1_alt:21-81@0|chr1_1_alt:82-141@62"});
        REQUIRE(routed.records[1].sequenceName == "chr1_1_alt");
        REQUIRE(check(routed).empty());
    }

    SECTION("A clipped fragment keeps its name, and its route is in the unclipped coordinates") {
        RouteGraph fixture(FRAGMENT + "[100]", {15, 10, 11, 14, 13});
        const RouteFragments fragments = index_route_fragments(
            fixture.graph, [](const string&) { return true; }, [](const string&) { return (int64_t)0; });
        BlockRecordWriter writer;
        const RoutedRecords routed = route_and_write(fixture, walks, writer, fragments);
        REQUIRE(routed.records.size() == 2);
        REQUIRE(routed.records[0].info.at("RT") == vector<string>{"chr1_1_alt:121-181@0|chr1_1_alt:182-241@62"});
        REQUIRE(routed.records[1].sequenceName == "chr1_1_alt");
        REQUIRE(routed.records[1].position == 151);
        REQUIRE(check(routed).empty());
    }

    SECTION("A graze of fewer than 50 bases of a fragment stays literal") {
        RouteGraph fixture(FRAGMENT, {10, 11});
        const RouteFragments fragments = index_route_fragments(
            fixture.graph, [](const string&) { return true; }, [](const string&) { return (int64_t)0; });
        BlockRecordWriter writer;
        const RoutedRecords routed = route_and_write(fixture, walks, writer, fragments);
        REQUIRE(routed.records.size() == 1);
        REQUIRE(!routed.records[0].info.contains("RT"));
        REQUIRE(routed.records[0].samples.at("sample").at("GT").front() == "1|2");
        REQUIRE(check(routed).empty());
    }

    SECTION("Strands that follow the fragment with no difference from it stay literal") {
        RouteGraph fixture(FRAGMENT, {15, 10, 11, 14, 13});
        const RouteFragments fragments = index_route_fragments(
            fixture.graph, [](const string&) { return true; }, [](const string&) { return (int64_t)0; });
        BlockRecordWriter writer;
        const RoutedRecords routed = route_and_write(fixture, {walks[1], walks[1]}, writer, fragments);
        REQUIRE(routed.records.size() == 1);
        REQUIRE(!routed.records[0].info.contains("RT"));
        REQUIRE(routed.records[0].samples.at("sample").at("GT").front() == "1|1");
    }

    SECTION("A strand that follows one stretch of the fragment twice leaves the run without parents") {
        RouteGraph fixture(FRAGMENT, {15, 10, 11, 14, 13});
        fixture.graph.create_edge(fixture.graph.get_handle(2), fixture.graph.get_handle(10));
        const RouteFragments fragments = index_route_fragments(
            fixture.graph, [](const string&) { return true; }, [](const string&) { return (int64_t)0; });
        BlockRecordWriter writer;
        const RoutedRecords routed =
            route_and_write(fixture, {{1, 10, 12, 14, 2, 10, 12, 14, 2, 3}, walks[1]}, writer, fragments);
        REQUIRE(!routed.records.empty());
        for (const vcflib::Variant& record : routed.records) {
            REQUIRE(record.sequenceName == "chr1");
            REQUIRE(!record.info.contains("RT"));
        }
        REQUIRE(check(routed).empty());
    }

    SECTION("With no fragment selected, nothing is a parent") {
        RouteGraph fixture(FRAGMENT, {15, 10, 11, 14, 13});
        const RouteFragments fragments = index_route_fragments(
            fixture.graph, [](const string&) { return false; }, [](const string&) { return (int64_t)0; });
        REQUIRE(fragments.fragments.empty());
        BlockRecordWriter writer;
        const RoutedRecords routed = route_and_write(fixture, walks, writer, fragments);
        REQUIRE(routed.records.size() == 1);
        REQUIRE(!routed.records[0].info.contains("RT"));
    }
}

TEST_CASE("NestedRecordCheck puts a parent back through the records on its fragment",
          "[nested_record_check][gref_routes]") {
    NestedRecordCheck check;
    check.regions.push_back(StrandRegion{.id = "site", .contig = "c", .position = 100, .ref = "ACGTA",
                                         .strands = {string("ACTTTTTGGGGTA"), string("ACTTTTTCGGGTA")}});
    // The parent's ALT holds fragment f's bases 11-18 from offset 1; f's record at 15 changes
    // strand 1's first G to C.
    WrittenLine parent{"c", 102, "site_0", {"G", "TTTTTGGGG"}, "1|1", {"f:11-18@1"}};
    WrittenLine child{"f", 15, "site_1", {"G", "C"}, "0|1", {}};
    size_t unphased = 0;
    SECTION("The parent and its fragment's records spell each strand") {
        check.lines = {parent, child};
        REQUIRE(check.check(unphased).empty());
    }
    SECTION("A parent put back without its fragment's records does not") {
        check.lines = {parent};
        REQUIRE(check.check(unphased).size() == 1);
    }
    SECTION("A record on a fragment that no parent applies is in no region") {
        child.contig = "g";
        check.lines = {parent, child};
        const vector<string> found = check.check(unphased);
        REQUIRE(std::ranges::any_of(found, [](const string& f) { return f.find("no region") != string::npos; }));
    }
    SECTION("parse_written_line reads the route of each ALT") {
        const optional<WrittenLine> line = parse_written_line(
            "c\t102\tsite_0\tG\tTTTTTGGGG,T\t.\t.\tAT=.,.;RT=f:11-18@1|f:30-90@5,.;FL\tGT\t1|2");
        REQUIRE(line);
        REQUIRE(line->routes == vector<string>{"f:11-18@1|f:30-90@5", "."});
    }
}

}
}
