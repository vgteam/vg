/// \file nested_record_check.cpp
/// Unit tests for the check that a contig's lines spell each strand as written.

#include "../../src/unittest/catch.hpp"
#include "../nested_record_check.hpp"

namespace vg {
namespace unittest {

using namespace std;
using namespace vg::multipass;

/// Check one region of reference ACGTACGTAC at position 100 with strands `s0` and `s1`.
static NestedRecordCheck::Result check_lines(const vector<WrittenLine>& lines, const string& s0,
                                             const string& s1) {
    NestedRecordCheck check;
    check.add_region(StrandRegion{.id = "site", .contig = "c", .position = 100, .ref = "ACGTACGTAC",
                                  .strands = {s0, s1}});
    for (const WrittenLine& line : lines) {
        check.add_line(line);
    }
    return check.check();
}

TEST_CASE("NestedRecordCheck applies lines as written", "[nested_record_check]") {
    SECTION("Disjoint lines that spell each strand pass") {
        // Lines come from the writer in no set order.
        const auto found = check_lines({{"c", 103, "", {"TA", "T"}, "0|1"}, {"c", 101, "", {"C", "T"}, "1|0"}},
                                       "ATGTACGTAC", "ACGTCGTAC");
        REQUIRE(found.regions == 1);
        REQUIRE(found.failures.empty());
    }
    SECTION("Two lines that change one base on a strand fail, even where a re-cut would spell it") {
        // A parent changes C>T and keeps the G; a child at the G changes it on the same strand.
        const auto found = check_lines({{"c", 101, "", {"CG", "TG"}, "1|0"}, {"c", 102, "", {"G", "A"}, "1|0"}},
                                       "ATATACGTAC", "ACGTACGTAC");
        REQUIRE(found.failures.size() == 1);
        REQUIRE(found.failures[0].find("change one base") != string::npos);
    }
    SECTION("Overlapping lines on different strands pass") {
        const auto found = check_lines({{"c", 101, "", {"CG", "C"}, "1|0"}, {"c", 102, "", {"G", "A"}, "0|1"}},
                                       "ACTACGTAC", "ACATACGTAC");
        REQUIRE(found.failures.empty());
    }
    SECTION("Lines that do not spell the strand fail") {
        const auto found = check_lines({{"c", 101, "", {"C", "T"}, "1|1"}}, "ATGTACGTAC", "ACGTACGTAC");
        REQUIRE(found.failures.size() == 1);
        REQUIRE(found.failures[0].find("strand 1") != string::npos);
    }
    SECTION("A line whose GT does not say which strand it changes fails") {
        const auto found = check_lines({{"c", 101, "", {"C", "T"}, "0/1"}}, "ATGTACGTAC", "ACGTACGTAC");
        REQUIRE(found.failures.size() == 1);
        REQUIRE(found.failures[0].find("does not say") != string::npos);
    }
}

TEST_CASE("NestedRecordCheck gives a line in a shared bound node to the site that starts there",
          "[nested_record_check]") {
    NestedRecordCheck check;
    // Two sites that share the node at 100-101; the second's strand 0 changes its C.
    check.add_region(StrandRegion{.id = "before", .contig = "c", .position = 92, .ref = "TTTTTTTTAC",
                                  .strands = {string("TTTTTTTTAC"), string("TTTTTTTTAC")}});
    check.add_region(StrandRegion{.id = "site", .contig = "c", .position = 100, .ref = "ACGTACGTAC",
                                  .strands = {string("ATGTACGTAC"), string("ACGTACGTAC")}});
    check.add_line(WrittenLine{"c", 101, "", {"C", "T"}, "1|0"});
    const auto found = check.check();
    REQUIRE(found.failures.empty());
    REQUIRE(found.regions == 2);
}

TEST_CASE("NestedRecordCheck spells a top-level edit site's line against the edit site's strands",
          "[nested_record_check]") {
    // A site whose start bound node, AC at 100, holds an edit site that changes its A on strand 1.
    // The site's strands spell that node as the reference.
    auto check_edit = [](const string& gt) {
        NestedRecordCheck check;
        check.add_region(StrandRegion{.id = "site", .contig = "c", .position = 100, .ref = "ACGTACGTAC",
                                      .strands = {string("ATGTACGTAC"), string("ACGTACGTAC")}});
        check.add_edit_site(StrandRegion{.id = "edit", .contig = "c", .position = 100, .ref = "AC",
                                         .strands = {string("AC"), string("GC")}});
        check.add_line(WrittenLine{"c", 101, "", {"C", "T"}, "1|0"});
        check.add_line(WrittenLine{"c", 100, "edit", {"A", "G"}, gt});
        return check.check();
    };
    REQUIRE(check_edit("0|1").failures.empty());
    // The edit line on the wrong strand spells neither strand.
    REQUIRE(check_edit("1|0").failures.size() == 1);
    // An edit site in no site's bound node.
    NestedRecordCheck alone;
    alone.add_edit_site(StrandRegion{.id = "edit", .contig = "c", .position = 50, .ref = "AC",
                                     .strands = {string("AC"), string("GC")}});
    alone.add_line(WrittenLine{"c", 50, "edit", {"A", "G"}, "0|1"});
    REQUIRE(alone.check().failures.empty());
    REQUIRE(alone.check().regions == 1);
}

TEST_CASE("parse_written_line reads the fields that place and spell a line", "[nested_record_check]") {
    const optional<WrittenLine> line = parse_written_line("chr1\t7\tid\tAC\tA,ACC\t30\tPASS\tAT=x\tGT:DP\t2|0:5");
    REQUIRE(line);
    REQUIRE(line->position == 7);
    REQUIRE(line->alleles == vector<string>{"AC", "A", "ACC"});
    REQUIRE(line->gt == "2|0");
}

}
}
