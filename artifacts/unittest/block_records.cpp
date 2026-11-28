/// \file block_records.cpp
/// Unit tests for writing a site as block records.

#include <stdexcept>
#include <vector>

#include <bdsg/hash_graph.hpp>
#include <bdsg/overlays/path_position_overlays.hpp>

#include "../../src/unittest/catch.hpp"
#include "../block_records.hpp"

namespace vg {
namespace unittest {

using namespace std;
using namespace vg::multipass;

TEST_CASE("BlockRecordWriter rejects a genotype entry that names no traversal",
          "[block_records]") {
    bdsg::HashGraph graph;
    handle_t n1 = graph.create_handle("A", 1);
    handle_t n2 = graph.create_handle("C", 2);
    handle_t n3 = graph.create_handle("G", 3);
    handle_t n4 = graph.create_handle("T", 4);
    graph.create_edge(n1, n2);
    graph.create_edge(n1, n3);
    graph.create_edge(n2, n4);
    graph.create_edge(n3, n4);
    bdsg::PositionOverlay positioned(&graph);

    vector<Traversal> travs = {{n1, n2, n4}, {n1, n3, n4}};
    SiteChildren children;
    children.known = true;
    SiteRecord record{};
    record.alleles_merged = false;

    BlockRecordWriter writer;
    writer.set_nested(true);
    writer.set_enabled(true);
    // Entry 5 is past the two traversals, while entry 1 differs from the reference, so the site
    // has a difference block to cut.
    REQUIRE_THROWS_AS(writer.write(positioned, children, travs, {1, 5}, 0, "s", nullptr, record,
                                   GLLayout::IMajor, false,
                                   [](vcflib::Variant&, size_t) { return true; }),
                      std::out_of_range);
}

TEST_CASE("A cluster over a nested chain that one strand matches is cut per strand", "[block_records]") {
    // A site 0-7 through a child chain 1-4, a choice of 2 (C) or 3 (G), then 5 (AA) or 6 (CC).
    // Strand 0 crosses the chain by 3 and changes 5 to 6; strand 1 deletes the chain and 5. The
    // chain's own record reports strand 0's route through it, so strand 0's record must not
    // cover it.
    bdsg::HashGraph graph;
    vector<handle_t> n;
    for (const char* seq : {"GT", "A", "C", "G", "T", "AA", "CC", "GG"}) {
        n.push_back(graph.create_handle(seq));
    }
    for (auto [a, b] : vector<pair<int, int>>{{0, 1}, {1, 2}, {1, 3}, {2, 4}, {3, 4}, {4, 5}, {4, 6}, {5, 7}, {6, 7}, {0, 7}}) {
        graph.create_edge(n[a], n[b]);
    }
    graph.create_path_handle("ref");
    for (int i : {0, 1, 2, 4, 5, 7}) {
        graph.append_step(graph.get_path_handle("ref"), n[i]);
    }
    bdsg::PositionOverlay positioned(&graph);
    vector<Traversal> travs = {{n[0], n[1], n[2], n[4], n[5], n[7]}, {n[0], n[1], n[3], n[4], n[6], n[7]}, {n[0], n[7]}};
    SiteChildren children;
    children.known = true;
    children.chains.push_back({n[1], n[4]});
    children.entries.push_back({{graph.get_id(n[1]), false}, 0});
    SiteRecord record{};
    record.alleles_merged = false;
    record.variant.sequenceName = "ref";
    record.variant.position = 2;
    record.variant.ref = "TACTAA";
    record.variant.alleles = {"TACTAA", "TACTCC", "T"};
    record.variant.alt = {"TACTCC", "T"};
    record.variant.samples["s"]["GT"] = {"1|2"};
    record.genotype = {1, 2};
    record.trav_to_allele = {{0, 0}, {1, 1}, {2, 2}};
    record.unflattened_position = 1;
    BlockRecordWriter writer;
    writer.set_nested(true);
    writer.set_enabled(true);
    vector<tuple<int64_t, string, string, string>> lines;
    auto write = [&]() {
        lines.clear();
        writer.write(positioned, children, travs, {1, 2}, 0, "s", nullptr, record, GLLayout::IMajor, false,
                     [&](vcflib::Variant& line, size_t) {
                         lines.emplace_back(line.position, line.ref, line.alt.at(0), line.samples["s"]["GT"].at(0));
                         return true;
                     });
    };
    write();
    // The chain is bases 3-5. Strand 1's deletion covers it; strand 0's change is past it.
    REQUIRE(lines.size() == 2);
    REQUIRE(lines[0] == make_tuple(int64_t{2}, string("TACTAA"), string("T"), string("0|1")));
    REQUIRE(lines[1] == make_tuple(int64_t{6}, string("AA"), string("CC"), string("1|0")));
    // Where strand 0 crosses the chain as the reference does, the chain's records do not change
    // it, so the cluster is not cut: it is one block, which says what the site record says, and
    // the site record stands.
    travs[1] = {n[0], n[1], n[2], n[4], n[6], n[7]};
    write();
    REQUIRE(lines.empty());
}

TEST_CASE("A block that spells a child chain by a strand's own route names the chain and the strand",
          "[block_records]") {
    // A site 0-7. The reference takes 5, 8 and 9; strand 0 takes the child chain 1-4 in place of
    // 5, then 8, then 6 in place of 9. Strand 0's first block holds the chain, which its record
    // spells by strand 0's route through it. Strand 1 is the reference.
    bdsg::HashGraph graph;
    vector<handle_t> n;
    for (const char* seq : {"GT", "A", "C", "G", "T", "AA", "CC", "GG", "TT", "CA"}) {
        n.push_back(graph.create_handle(seq));
    }
    for (auto [a, b] : vector<pair<int, int>>{{0, 5}, {0, 1}, {1, 2}, {1, 3}, {2, 4}, {3, 4}, {4, 8}, {5, 8}, {8, 9}, {8, 6}, {9, 7}, {6, 7}}) {
        graph.create_edge(n[a], n[b]);
    }
    graph.create_path_handle("ref");
    for (int i : {0, 5, 8, 9, 7}) {
        graph.append_step(graph.get_path_handle("ref"), n[i]);
    }
    bdsg::PositionOverlay positioned(&graph);
    const vector<Traversal> travs = {{n[0], n[5], n[8], n[9], n[7]}, {n[0], n[1], n[2], n[4], n[8], n[6], n[7]}};
    SiteChildren children;
    children.known = true;
    children.chains.push_back({n[1], n[4]});
    children.entries.push_back({{graph.get_id(n[1]), false}, 0});
    SiteRecord record{};
    record.alleles_merged = false;
    record.variant.sequenceName = "ref";
    record.variant.position = 2;
    record.variant.ref = "TAATTCA";
    record.variant.alleles = {"TAATTCA", "TACTTTCC"};
    record.variant.alt = {"TACTTTCC"};
    record.variant.samples["s"]["GT"] = {"1|0"};
    record.genotype = {1, 0};
    record.trav_to_allele = {{0, 0}, {1, 1}};
    record.unflattened_position = 1;
    BlockRecordWriter writer;
    writer.set_nested(true);
    writer.set_enabled(true);
    size_t lines = 0;
    vector<pair<nid_t, int>> spelled;
    writer.write(positioned, children, travs, {1, 0}, 0, "s", nullptr, record, GLLayout::IMajor, false,
                 [&](vcflib::Variant&, size_t) { return ++lines > 0; }, nullptr, false, &spelled);
    REQUIRE(lines == 2);
    REQUIRE(spelled == vector<pair<nid_t, int>>{{graph.get_id(n[1]), 0}});
}

}
}
