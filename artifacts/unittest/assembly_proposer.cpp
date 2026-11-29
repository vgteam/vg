/// \file assembly_proposer.cpp
///
/// Unit tests for the assembly proposer's selection signal and its test of a placed allele.

#include "../../src/unittest/catch.hpp"
#include "../assembly_proposer.hpp"
#include "../off_panel.hpp"

namespace vg {
namespace unittest {

using namespace vg::multipass;

TEST_CASE("The local share counts reads with a large indel in one stretch", "[assembly_proposer]") {
    // Ten steps of 500 bases: stretches of 1 kb hold two steps each.
    const vector<size_t> lengths(10, 500);
    vector<ReadMarks> reads;
    // Ten reads over steps 0 to 5, three of them with a large indel at step 2 or 3, in the
    // second stretch.
    for (size_t r = 0; r < 10; ++r) {
        ReadMarks read;
        for (size_t step = 0; step < 6; ++step) {
            read.visited.push_back(step);
        }
        if (r < 3) {
            read.events.push_back(r < 2 ? 2 : 3);
        }
        reads.push_back(read);
    }
    REQUIRE(local_share(lengths, reads, 1000) == Approx(0.3));
    SECTION("Indels spread over stretches count where most of them are") {
        reads[2].events = {8};
        reads[2].visited.push_back(8);
        REQUIRE(local_share(lengths, reads, 1000) == Approx(0.2));
    }
    SECTION("A read with two indels in a stretch counts once") {
        reads[0].events = {2, 3};
        REQUIRE(local_share(lengths, reads, 1000) == Approx(0.3));
    }
    SECTION("No read with an indel gives 0") {
        for (ReadMarks& read : reads) {
            read.events.clear();
        }
        REQUIRE(local_share(lengths, reads, 1000) == 0.0);
    }
}

TEST_CASE("A large indel or unaligned end is found in a read's path", "[assembly_proposer]") {
    Alignment aln;
    auto add = [&](nid_t node, int from, int to) {
        Mapping* mapping = aln.mutable_path()->add_mapping();
        mapping->mutable_position()->set_node_id(node);
        Edit* edit = mapping->add_edit();
        edit->set_from_length(from);
        edit->set_to_length(to);
    };
    add(1, 0, (int)LARGE_INDEL_MIN_LENGTH);          // an unaligned start
    add(2, 100, 100);
    add(3, 100, 100 - (int)LARGE_INDEL_MIN_LENGTH + 1);  // one base short of large
    add(4, 100 + (int)LARGE_INDEL_MIN_LENGTH, 100);  // a large deletion
    REQUIRE(large_indel_mappings(aln) == vector<size_t>{0, 3});
}

TEST_CASE("A placed allele is kept only with a large insertion or deletion",
          "[assembly_proposer]") {
    Placement placed;
    placed.runs = {{AlignmentOp::Match, 1000}, {AlignmentOp::Mismatch, 5},
                   {AlignmentOp::Insertion, LARGE_INDEL_MIN_LENGTH - 1}};
    REQUIRE(!has_large_change(placed));
    placed.runs.push_back({AlignmentOp::Deletion, LARGE_INDEL_MIN_LENGTH});
    REQUIRE(has_large_change(placed));
}

}
}
