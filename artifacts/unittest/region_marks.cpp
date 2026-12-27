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
    REQUIRE(mark.detail() == "haplotype=1;length=40;fill=17;stretches=0-5,20-32");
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

TEST_CASE("A site record's INFO/FB is read from the strand's walk and its step sequences",
          "[region_marks]") {
    bdsg::HashGraph graph;
    const handle_t start = graph.create_handle("AC");
    const handle_t left = graph.create_handle("TTGG");
    const handle_t right = graph.create_handle("GGTT");
    const handle_t end = graph.create_handle("GT");
    const vector<handle_t> walk{start, left, right, end};
    // The allele's bases 2 to 5 are fill.
    const AlleleFill fill{.length = 8, .stretches = {{2, 6}}};
    SECTION("Where the walk spells the allele, the start bound's bases come before it") {
        REQUIRE(walk_fill_bases(graph, walk, {}, fill, 0, "ACTTGGGGTTGT")
                == optional<size_t>(4));
        // Trimmed by one base, the ALT starts on the start bound's last base, which is not fill.
        REQUIRE(walk_fill_bases(graph, walk, {}, fill, 1, "CTTGGG") == optional<size_t>(3));
        // Trimmed into the allele, past its first fill base.
        REQUIRE(walk_fill_bases(graph, walk, {}, fill, 5, "GGGT") == optional<size_t>(3));
        REQUIRE(walk_fill_bases(graph, walk, {}, fill, 8, "TTG") == optional<size_t>(0));
    }
    SECTION("A step sequence of the start bound moves the allele by its own length") {
        // The start bound spells one base, so the allele starts at offset 1.
        const vector<string> steps{"C", "TTGG", "GGTT", "GT"};
        REQUIRE(walk_fill_bases(graph, walk, steps, fill, 0, "CTTGGG") == optional<size_t>(3));
        REQUIRE(walk_fill_bases(graph, walk, steps, fill, 3, "GGGG") == optional<size_t>(4));
        // With the graph's two-base bound, the same ALT would not be these bases.
        REQUIRE(!walk_fill_bases(graph, walk, {}, fill, 3, "GGGG"));
    }
    SECTION("An allele whose length is not the fill's, or a walk with no two bounds, gives nothing") {
        const vector<string> longer{"AC", "TTGGA", "GGTT", "GT"};
        REQUIRE(!walk_fill_bases(graph, walk, longer, fill, 0, "ACTTGGAGGTTGT"));
        REQUIRE(!walk_fill_bases(graph, {start}, {}, fill, 0, "AC"));
        REQUIRE(!walk_fill_bases(graph, walk, {"AC", "TTGG"}, fill, 0, "AC"));
    }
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
                            "chr1\t50\t90\tfill\thaplotype=0;length=12;fill=1;stretches=0-1\n"
                            "chr1\t50\t90\tfill\thaplotype=1;length=10;fill=2;stretches=2-4\n"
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

/// Write the flat records of a run of one site whose strand 0 is `own` and whose strand 1 is
/// `reference`, with INFO/AS where `assembled`, and the fill `fill` on the run's strands.
static vector<vcflib::Variant> flat_lines_of(const string& reference, const string& own,
                                             bool assembled, const StrandFill* fill) {
    BlockRecordWriter writer;
    FlatRefusal refused{};
    const shared_ptr<FlatRun> run = writer.align_flat(reference, {own, reference}, refused);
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
                      [&](const vcflib::Variant& line, size_t) {
                          lines.push_back(line);
                          return true;
                      },
                      fill);
    return lines;
}

/// Write the flat records of a run of one site whose strand 0 inserts TTTTT after the tenth base
/// of the reference and whose strand 1 is the reference (see `flat_lines_of`).
static vector<vcflib::Variant> flat_lines(bool assembled, const StrandFill* fill) {
    const string reference = "ACGTACGTACGTACGTACGT";
    return flat_lines_of(reference, "ACGTACGTAC" "TTTTT" "GTACGTACGT", assembled, fill);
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
    SECTION("A strand's earlier differences move the ALT's bases on it") {
        // Strand 0 inserts GG after reference base 4, deletes reference bases 12 to 14, and
        // inserts TTT after reference base 23, which on the strand is base 22: the earlier
        // differences move it by 2 - 3 = -1.
        const string reference = "GATTACACCGTAGCTTAGCCATGCAATCGG";
        const string own = "GATTA" "GG" "CACCGTA" "TAGCCATGC" "TTT" "AATCGG";
        const auto ends_with_insertion = [&](const StrandFill& fill) {
            const vector<vcflib::Variant> lines = flat_lines_of(reference, own, true, &fill);
            REQUIRE(lines.size() == 3);
            REQUIRE(lines[2].ref == "C");
            REQUIRE(lines[2].alt == vector<string>{"CTTT"});
            vector<string> values;
            for (const vcflib::Variant& line : lines) {
                values.push_back(line.info.at("FB").at(0));
            }
            return values;
        };
        // The fill is the insertion's anchor base and its three bases, at strand offsets 22 to 25.
        REQUIRE(ends_with_insertion(StrandFill{Stretches{{22, 26}}, Stretches{}})
                == vector<string>{"0", "0", "4"});
        // The anchor base alone.
        REQUIRE(ends_with_insertion(StrandFill{Stretches{{22, 23}}, Stretches{}})
                == vector<string>{"0", "0", "1"});
        // The strand's base after the insertion, which the ALT would cover at its reference
        // offset 23.
        REQUIRE(ends_with_insertion(StrandFill{Stretches{{26, 27}}, Stretches{}})
                == vector<string>{"0", "0", "0"});
        // The first insertion, AGG at strand offsets 4 to 6.
        REQUIRE(ends_with_insertion(StrandFill{Stretches{{5, 7}}, Stretches{}})
                == vector<string>{"2", "0", "0"});
    }
    SECTION("A record without INFO/AS has no INFO/FB") {
        const StrandFill fill{Stretches{{10, 13}}, Stretches{}};
        REQUIRE(!flat_lines(false, &fill)[0].info.contains("FB"));
    }
}

}
}
