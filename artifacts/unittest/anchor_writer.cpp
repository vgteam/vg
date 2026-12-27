/// \file anchor_writer.cpp
/// Tests for the anchor file: that each read point is in one anchor, the order of the rows, and the
/// format of the header, the rows and the numbers.

#include <cmath>
#include <fstream>
#include <iomanip>
#include <limits>
#include <random>
#include <sstream>
#include <string>
#include <tuple>
#include <vector>

#include "../../src/unittest/catch.hpp"
#include "../../src/utility.hpp"
#include "../anchor_pins.hpp"
#include "../anchor_writer.hpp"

namespace vg {
namespace unittest {

using namespace std;

/// Write `anchors` with `min_reads`, and return each A row's site with the number of read rows under
/// it, in file order.
static vector<string> write_anchors(vector<AnchorWriter::Anchor> anchors, size_t min_reads,
                                    AnchorWriter& writer) {
    for (AnchorWriter::Anchor& a : anchors) {
        writer.add(std::move(a));
    }
    const string path = temp_file::create();
    AnchorParams params;
    params.min_reads = min_reads;
    writer.write(path, "g", "s", "r", 0.01, params);
    vector<pair<string, size_t>> rows;
    ifstream in(path);
    string line;
    while (getline(in, line)) {
        if (line[0] == 'A') {
            istringstream fields(line);
            string kind, node, snarl;
            fields >> kind >> node >> snarl;
            rows.emplace_back(snarl, 0);
        } else if (line[0] == 'R') {
            ++rows.back().second;
        }
    }
    temp_file::remove(path);
    vector<string> out;
    for (const auto& row : rows) {
        out.push_back(row.first + ":" + to_string(row.second));
    }
    return out;
}

/// An anchor at `node` of site `snarl`, whose pin `source` placed, with a read row for each (read,
/// alignment, direction, offset).
static AnchorWriter::Anchor anchor_of(nid_t node, const string& snarl, PinSource source,
                                      const vector<tuple<int, uint32_t, uint8_t, int64_t>>& rows) {
    AnchorWriter::Anchor a;
    a.node = node;
    a.snarl = snarl;
    a.source = source;
    for (const auto& r : rows) {
        AnchorWriter::ReadRow row;
        row.read = read_names().intern("point" + to_string(get<0>(r)));
        row.alignment = get<1>(r);
        row.direction = get<2>(r);
        row.offset = get<3>(r);
        a.reads.push_back(row);
    }
    return a;
}

TEST_CASE("The writer keeps each read point in one anchor, a snarl's where it has one", "[anchor_writer]") {
    AnchorWriter writer(1);
    // Strand 0 offset 9 and strand 1 offset 10 are both the point before base 10 of a read.
    SECTION("a snarl's anchor keeps a point an off-panel anchor written before it holds") {
        const auto rows = write_anchors({anchor_of(2, "op2.4.SA", PinSource::off_panel, {{0, 1, 1, 10}, {1, 1, 0, 50}}),
                                         anchor_of(5, ">5>6", PinSource::snarl, {{0, 1, 0, 9}})},
                                        1, writer);
        REQUIRE(rows == vector<string>{"op2.4.SA:1", ">5>6:1"});
        REQUIRE(writer.tally().placements_left_out == 1);
        REQUIRE(writer.tally().placements_written == 2);
    }
    SECTION("of two off-panel anchors, the first in the file keeps it") {
        const auto rows = write_anchors({anchor_of(3, "op3.0.SA", PinSource::off_panel, {{0, 1, 1, 10}}),
                                         anchor_of(2, "op2.4.SA", PinSource::off_panel, {{0, 1, 0, 9}})},
                                        1, writer);
        REQUIRE(rows == vector<string>{"op2.4.SA:1"});
        REQUIRE(writer.tally().anchors_left_out == 1);
    }
    SECTION("another alignment of the read's name, as a mate is, is another read") {
        const auto rows = write_anchors({anchor_of(3, "op3.0.SA", PinSource::off_panel, {{0, 2, 1, 10}}),
                                         anchor_of(2, "op2.4.SA", PinSource::off_panel, {{0, 1, 0, 9}})},
                                        1, writer);
        REQUIRE(rows == vector<string>{"op2.4.SA:1", "op3.0.SA:1"});
        REQUIRE(writer.tally().placements_left_out == 0);
    }
    SECTION("an off-panel anchor left below the minimum reads is left out, and frees its points") {
        const auto rows = write_anchors({anchor_of(2, "op2.4.SA", PinSource::off_panel, {{0, 1, 0, 9}, {1, 1, 0, 30}}),
                                         anchor_of(3, "op3.0.SA", PinSource::off_panel, {{1, 1, 0, 30}, {2, 1, 0, 40}}),
                                         anchor_of(1, ">1>2", PinSource::snarl, {{0, 1, 0, 9}, {3, 1, 0, 60}})},
                                        2, writer);
        REQUIRE(rows == vector<string>{">1>2:2", "op3.0.SA:2"});
        REQUIRE(writer.tally().placements_left_out == 1);
        REQUIRE(writer.tally().anchors_left_out == 1);
    }
}

/// A fill anchor at `node`, `pin`, holding a read row for each (read, alignment, direction,
/// offset).
static AnchorWriter::Anchor fill_anchor_of(nid_t node, uint32_t pin,
                                           const vector<tuple<int, uint32_t, uint8_t, int64_t>>& rows) {
    AnchorWriter::Anchor a = anchor_of(node, "fill" + to_string(node) + "." + to_string(pin),
                                       PinSource::fill, rows);
    a.pin = pin;
    a.allele = -1;
    a.gqn = numeric_limits<double>::quiet_NaN();
    a.explained = numeric_limits<double>::quiet_NaN();
    a.kind = AnchorKind::fill_shared;
    return a;
}

TEST_CASE("A fill anchor gives a read point to every other anchor, and to an earlier fill anchor",
          "[anchor_writer]") {
    AnchorWriter writer(1);
    SECTION("a snarl's anchor keeps the point") {
        const auto rows = write_anchors({fill_anchor_of(1, 5, {{0, 1, 0, 9}, {1, 1, 0, 20}}),
                                         anchor_of(5, ">5>6", PinSource::snarl, {{0, 1, 1, 10}})},
                                        1, writer);
        REQUIRE(rows == vector<string>{"fill1.5:1", ">5>6:1"});
        REQUIRE(writer.tally().fill_placements_left_out == 1);
        REQUIRE(writer.tally().placements_left_out == 0);
    }
    SECTION("an off-panel anchor written after it keeps the point") {
        const auto rows = write_anchors({fill_anchor_of(1, 5, {{0, 1, 0, 9}, {1, 1, 0, 20}}),
                                         anchor_of(3, "op3.0.SA", PinSource::off_panel, {{0, 1, 0, 9}})},
                                        1, writer);
        REQUIRE(rows == vector<string>{"fill1.5:1", "op3.0.SA:1"});
        REQUIRE(writer.tally().fill_placements_left_out == 1);
        REQUIRE(writer.tally().placements_left_out == 0);
    }
    SECTION("of two fill anchors, the first in the file keeps it") {
        const auto rows = write_anchors({fill_anchor_of(4, 2, {{0, 1, 0, 9}, {1, 1, 0, 20}}),
                                         fill_anchor_of(2, 7, {{0, 1, 0, 9}, {2, 1, 0, 30}})},
                                        1, writer);
        REQUIRE(rows == vector<string>{"fill2.7:2", "fill4.2:1"});
        REQUIRE(writer.tally().fill_placements_left_out == 1);
    }
    SECTION("a fill anchor left below the minimum reads is left out, and frees its points") {
        const auto rows = write_anchors({anchor_of(1, ">1>2", PinSource::snarl, {{0, 1, 0, 9}, {3, 1, 0, 60}}),
                                         fill_anchor_of(2, 3, {{0, 1, 0, 9}, {1, 1, 0, 30}}),
                                         fill_anchor_of(3, 8, {{1, 1, 0, 30}, {2, 1, 0, 40}})},
                                        2, writer);
        REQUIRE(rows == vector<string>{">1>2:2", "fill3.8:2"});
        REQUIRE(writer.tally().fill_placements_left_out == 1);
        REQUIRE(writer.tally().fill_anchors_left_out == 1);
        REQUIRE(writer.tally().anchors_left_out == 0);
    }
}

TEST_CASE("Fill anchors follow a node's site anchors, in the order of their pins", "[anchor_writer]") {
    AnchorWriter writer(1);
    const auto rows = write_anchors({fill_anchor_of(5, 1000, {{0, 1, 0, 9}}),
                                     fill_anchor_of(5, 200, {{1, 1, 0, 9}}),
                                     anchor_of(5, "op5.3.SA", PinSource::off_panel, {{2, 1, 0, 9}}),
                                     anchor_of(5, ">5>6", PinSource::snarl, {{3, 1, 0, 9}})},
                                    1, writer);
    REQUIRE(rows == vector<string>{">5>6:1", "op5.3.SA:1", "fill5.200:1", "fill5.1000:1"});
}

TEST_CASE("The anchor file is version 10, and every anchor row ends with its kind", "[anchor_writer]") {
    AnchorWriter writer(1);
    AnchorWriter::Anchor snarl = anchor_of(1, ">1>4", PinSource::snarl, {{0, 1, 0, 9}, {1, 1, 0, 12}});
    snarl.allele = 2;
    snarl.gqn = 0.5;
    snarl.reliability = 13.0;
    snarl.kind = AnchorKind::hom;
    AnchorWriter::Anchor fill = fill_anchor_of(7, 300, {{2, 1, 1, 40}, {3, 1, 0, 50}});
    fill.kind = AnchorKind::fill_strand;
    fill.slot = 1;
    writer.add(std::move(snarl));
    writer.add(std::move(fill));
    const string path = temp_file::create();
    AnchorParams params;
    params.min_reads = 2;
    params.fill_spacing = 1000;
    writer.write(path, "g", "s", "r", 0.01, params);
    vector<vector<string>> a_rows;
    vector<string> header;
    ifstream in(path);
    string line;
    while (getline(in, line)) {
        if (line[0] == '#') {
            header.push_back(line);
            continue;
        }
        if (line[0] != 'A') {
            continue;
        }
        vector<string> fields;
        istringstream columns(line);
        string field;
        while (getline(columns, field, '\t')) {
            fields.push_back(field);
        }
        a_rows.push_back(fields);
    }
    temp_file::remove(path);
    REQUIRE(header.front() == "#anchors-version\t10");
    REQUIRE(std::ranges::count(header, string("#H\tA\tnode\tsnarl\tslot\tallele\tgqn\texplained"
                                              "\treliability\tpin\tkind")) == 1);
    REQUIRE(std::ranges::count_if(header, [](const string& h) {
                return h.starts_with("#filters\t") && h.ends_with(" fill=1000");
            }) == 1);
    REQUIRE(a_rows.size() == 2);
    REQUIRE(a_rows[0] == vector<string>{"A", "1", ">1>4", "0", "2", "0.500", "1.000", "13.00",
                                        "0", "hom"});
    REQUIRE(a_rows[1] == vector<string>{"A", "7", "fill7.300", "1", ".", ".", ".", ".", "300",
                                        "fill-strand"});
    REQUIRE(writer.tally().written_by_kind[(size_t)AnchorKind::hom] == 1);
    REQUIRE(writer.tally().written_by_kind[(size_t)AnchorKind::fill_strand] == 1);
}


TEST_CASE("A number with places is written as a stream set to fixed writes it", "[anchor_writer]") {
    vector<double> values = {0.0, -0.0, 0.05, 0.15, 0.25, 0.35, 0.45, 0.5, 1.5, 2.5, 1.005, 2.675,
                             0.125, 0.375, 1e-7, -1e-7, 123456.789, -98765.4321, 1e15, 1e20,
                             1e300, -1e300, numeric_limits<double>::max(),
                             -numeric_limits<double>::max(), numeric_limits<double>::min(),
                             numeric_limits<double>::denorm_min(),
                             numeric_limits<double>::infinity(),
                             -numeric_limits<double>::infinity(),
                             numeric_limits<double>::quiet_NaN(),
                             -numeric_limits<double>::quiet_NaN()};
    // Read scores are floats, written as the doubles they convert to.
    for (float f : {0.1f, 0.05f, 0.15f, 2.675f, -3.25f, 1e-3f, 12345.678f}) {
        values.push_back((double)f);
    }
    std::mt19937_64 random(5134);
    std::uniform_real_distribution<double> unit(-1.0, 1.0);
    std::uniform_int_distribution<int> scale(-12, 20);
    for (size_t i = 0; i < 100000; ++i) {
        const double mantissa = unit(random);
        values.push_back(mantissa * std::pow(10.0, scale(random)));
        // Close to where the last place rounds up or down.
        values.push_back(std::round(mantissa * 1e4) / 1e4 + 0.00005);
        values.push_back((double)(float)(mantissa * 100.0));
    }
    size_t differ = 0;
    string first_difference;
    for (int places : {1, 2, 3}) {
        for (double value : values) {
            ostringstream os;
            os << std::fixed << std::setprecision(places) << value;
            string text;
            append_fixed(text, value, places);
            if (text != os.str()) {
                if (differ++ == 0) {
                    first_difference = text + " vs " + os.str();
                }
            }
        }
    }
    INFO(first_difference);
    REQUIRE(differ == 0);
}

}
}
