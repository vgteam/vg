/// \file region_marks.cpp
///
/// Unit tests for the table of marked reference stretches, its regions file, and INFO/FB, which is
/// read from its fill marks.

#include <numeric>
#include <sstream>

#include <bdsg/hash_graph.hpp>
#include <bdsg/overlays/path_position_overlays.hpp>

#include "../../src/unittest/catch.hpp"
#include "../block_records.hpp"
#include "../region_marks.hpp"

namespace vg {
namespace unittest {

using namespace vg::multipass;

TEST_CASE("A fill mark counts its fill and names its stretches", "[region_marks]") {
    const AlleleFill fill{.length = 40, .stretches = {{0, 5}, {20, 32}}};
    REQUIRE(fill.bases() == 17);
    const RegionMark mark{.path = "chr1", .start = 100, .end = 150, .kind = MarkKind::fill,
                          .strand = 1, .fill = fill};
    REQUIRE(mark.detail() == "strand=1;length=40;fill=17;stretches=0-5,20-32");
    const RegionMark dropped{.path = "chr1", .start = 100, .end = 150,
                             .kind = MarkKind::assembly_dropped, .reason = "not_made"};
    REQUIRE(dropped.detail() == "reason=not_made");
    REQUIRE(RegionMark{.kind = MarkKind::nopanel}.detail() == ".");
}

TEST_CASE("The fill bases of a stretch are those it shares with the fill", "[region_marks]") {
    const Stretches fill{{0, 5}, {20, 32}};
    REQUIRE(fill_bases_in(fill, 0, 40) == 17);
    REQUIRE(fill_bases_in(fill, 3, 21) == 3);
    REQUIRE(fill_bases_in(fill, 5, 20) == 0);
    REQUIRE(fill_bases_in(fill, 31, 31) == 0);
    REQUIRE(fill_bases_in({}, 0, 10) == 0);
}

TEST_CASE("A site record's INFO/FB counts the fill in its trimmed ALT", "[region_marks]") {
    // Bound bases AC and GT around an allele of eight bases, whose bases 2 to 5 are fill.
    const string spelled = "AC" "TTGGGGTT" "GT";
    const AlleleFill fill{.length = 8, .stretches = {{2, 6}}};
    // Untrimmed, the ALT is the whole allele with its bounds.
    REQUIRE(site_fill_bases(spelled, 2, fill, 0, spelled) == optional<size_t>(4));
    // Trimmed to one base of the start bound and the first five bases of the allele.
    REQUIRE(site_fill_bases(spelled, 2, fill, 1, "CTTGGG") == optional<size_t>(3));
    // Trimmed past the fill.
    REQUIRE(site_fill_bases(spelled, 2, fill, 8, "TTG") == optional<size_t>(0));
    // An ALT that is not those bases of the allele cannot be placed.
    REQUIRE(!site_fill_bases(spelled, 2, fill, 1, "CTTGGA"));
    REQUIRE(!site_fill_bases(spelled, 2, fill, 10, "GTA"));
    REQUIRE(!site_fill_bases(spelled, 2, fill, -1, "A"));
}

TEST_CASE("The regions file is sorted by path, start and kind, whatever order the marks came in",
          "[region_marks]") {
    const vector<RegionMark> marks{
        {.path = "chr2", .start = 5, .end = 9, .kind = MarkKind::nopanel},
        {.path = "chr1", .start = 50, .end = 90, .kind = MarkKind::fill, .strand = 1,
         .fill = {.length = 10, .stretches = {{2, 4}}}},
        {.path = "chr1", .start = 50, .end = 90, .kind = MarkKind::fill, .strand = 0,
         .fill = {.length = 12, .stretches = {{0, 1}}}},
        {.path = "chr1", .start = 50, .end = 90, .kind = MarkKind::assembly_dropped,
         .reason = "not_called"},
        {.path = "chr1", .start = 10, .end = 20, .kind = MarkKind::nopanel}};
    const string expected = "#path\tstart\tend\tkind\tdetail\n"
                            "chr1\t10\t20\tnopanel\t.\n"
                            "chr1\t50\t90\tassembly-dropped\treason=not_called\n"
                            "chr1\t50\t90\tfill\tstrand=0;length=12;fill=1;stretches=0-1\n"
                            "chr1\t50\t90\tfill\tstrand=1;length=10;fill=2;stretches=2-4\n"
                            "chr2\t5\t9\tnopanel\t.\n";
    std::stringstream written;
    write_marks(written, marks);
    REQUIRE(written.str() == expected);
    vector<RegionMark> reversed(marks.rbegin(), marks.rend());
    std::stringstream again;
    write_marks(again, reversed);
    REQUIRE(again.str() == expected);
    // An empty table has its header alone.
    std::stringstream empty;
    write_marks(empty, {});
    REQUIRE(empty.str() == "#path\tstart\tend\tkind\tdetail\n");
}

TEST_CASE("A site's walk is found once in a strand's walk along its run", "[region_marks]") {
    bdsg::HashGraph graph;
    const handle_t a = graph.create_handle("AC");
    const handle_t b = graph.create_handle("GTT");
    const handle_t c = graph.create_handle("CA");
    const handle_t d = graph.create_handle("G");
    // The strand's walk along the run, with the bases each step spells: b spells "GAT" here, a
    // change of the site's allele.
    SpelledWalk walk{.steps = {a, b, c, d}, .starts = {0, 2, 5, 7, 8}};
    const string sequence = "ACGATCAG";
    REQUIRE(interior_offset(walk, sequence, {a, b, c}, "GAT") == optional<size_t>(2));
    // The interior is checked against the bases the run's strand spells.
    REQUIRE(!interior_offset(walk, sequence, {a, b, c}, "GTT"));
    REQUIRE(!interior_offset(walk, sequence, {b, d}, ""));
    // A site found at two places cannot be told apart.
    SpelledWalk twice{.steps = {a, b, c, a, b, c}, .starts = {0, 2, 5, 7, 9, 12, 14}};
    REQUIRE(!interior_offset(twice, "ACGATCAACGATCA", {a, b, c}, "GAT"));
    REQUIRE(!interior_offset(walk, sequence, {a}, ""));
}

/// Write the flat records of a run of one site whose strand 0 inserts TTTTT after the tenth base
/// of the reference and whose strand 1 is the reference, with INFO/AS where `assembled`, and the
/// fill `fill` on the run's strands.
static vector<vcflib::Variant> flat_lines(bool assembled, const StrandFill* fill) {
    BlockRecordWriter writer;
    FlatRefusal refused{};
    const string reference = "ACGTACGTACGTACGTACGT";
    const shared_ptr<FlatRun> run = writer.align_flat(
        reference, {"ACGTACGTAC" "TTTTT" "GTACGTACGT", reference}, refused);
    REQUIRE(run);
    run->id = ">1>2";
    run->phase_set = 7;
    vector<size_t> cuts(run->cuts.size());
    std::iota(cuts.begin(), cuts.end(), 0);
    const FlatSite flat{run, 0, {1, 0}, cuts};
    SiteRecord record{};
    record.variant.sequenceName = "ref";
    record.variant.position = 101;
    record.variant.id = run->id;
    record.variant.ref = reference;
    record.variant.alleles = {reference};
    record.variant.format = {"GT", "PS"};
    record.variant.samples["sample"]["GT"] = {"1|0"};
    record.variant.samples["sample"]["PS"] = {"7"};
    if (assembled) {
        record.variant.infoFlags["AS"] = true;
    }
    record.unflattened_position = 101;
    record.alleles_merged = false;
    bdsg::HashGraph graph;
    bdsg::PositionOverlay positioned(&graph);
    vector<vcflib::Variant> lines;
    writer.write_flat(positioned, flat, "sample", nullptr, record, GLLayout::IMajor,
                      [&](vcflib::Variant& line, size_t) {
                          lines.push_back(line);
                          return true;
                      },
                      fill);
    return lines;
}

TEST_CASE("A flat record's INFO/FB counts the ALT's bases that lie in its strand's fill",
          "[region_marks]") {
    SECTION("The ALT's bases on the strand are counted, its anchor base among them") {
        // The record is CTTTTT at offset 9 of the strand.
        const StrandFill fill{Stretches{{10, 13}}, Stretches{}};
        const vector<vcflib::Variant> lines = flat_lines(true, &fill);
        REQUIRE(lines.size() == 1);
        REQUIRE(lines[0].ref == "C");
        REQUIRE(lines[0].alt == vector<string>{"CTTTTT"});
        REQUIRE(lines[0].info.at("FB") == vector<string>{"3"});
        const StrandFill anchor{Stretches{{0, 10}}, Stretches{}};
        REQUIRE(flat_lines(true, &anchor)[0].info.at("FB") == vector<string>{"1"});
    }
    SECTION("Fill outside the ALT, or on the other strand, counts nothing") {
        const StrandFill fill{Stretches{{15, 25}}, Stretches{{0, 20}}};
        REQUIRE(flat_lines(true, &fill)[0].info.at("FB") == vector<string>{"0"});
        const StrandFill none;
        REQUIRE(flat_lines(true, &none)[0].info.at("FB") == vector<string>{"0"});
    }
    SECTION("A strand whose fill cannot be placed gives .") {
        const StrandFill unplaced{std::nullopt, Stretches{}};
        REQUIRE(flat_lines(true, &unplaced)[0].info.at("FB") == vector<string>{"."});
        REQUIRE(flat_lines(true, nullptr)[0].info.at("FB") == vector<string>{"."});
    }
    SECTION("A record without INFO/AS has no INFO/FB") {
        const StrandFill fill{Stretches{{10, 13}}, Stretches{}};
        REQUIRE(!flat_lines(false, &fill)[0].info.contains("FB"));
    }
}

}
}
