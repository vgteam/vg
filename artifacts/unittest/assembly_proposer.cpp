/// \file assembly_proposer.cpp
///
/// Unit tests for the assembly proposer's selection signal and its test of a placed allele.

#include "../../src/unittest/catch.hpp"
#include "../assembly_proposer.hpp"
#include "../off_panel.hpp"

#include <map>
#include <string>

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

namespace {

/// Return `length` bases from a fixed generator, so that every 31-mer is unique in practice.
string bases_of(size_t length, uint32_t seed) {
    string out;
    uint32_t state = seed;
    for (size_t i = 0; i < length; ++i) {
        state = state * 1664525u + 1013904223u;
        out += "ACGT"[(state >> 16) & 3];
    }
    return out;
}

string reversed(const string& bases) {
    string out(bases.rbegin(), bases.rend());
    for (char& base : out) {
        base = base == 'A' ? 'T' : base == 'C' ? 'G' : base == 'G' ? 'C' : 'A';
    }
    return out;
}

}

TEST_CASE("An allele is cut out of a contig at the anchors nearest the bounds",
          "[assembly_proposer]") {
    const string before = bases_of(400, 1);
    const string called = bases_of(300, 2);
    const string after = bases_of(400, 3);
    // The assembled allele: the called bases with 120 bases inserted in the middle.
    const string allele = called.substr(0, 150) + bases_of(120, 4) + called.substr(150);
    string why;
    bool at_bound = false;
    SECTION("A contig that holds both flanks gives the allele between them") {
        const map<string, string> contigs{{"c", bases_of(50, 5) + before + allele + after}};
        REQUIRE(anchored_cut(before, called, after, contigs, why, at_bound) == allele);
    }
    SECTION("A contig read the other way gives the same allele") {
        const map<string, string> contigs{{"c", reversed(before + allele + after)}};
        REQUIRE(anchored_cut(before, called, after, contigs, why, at_bound) == allele);
    }
    SECTION("Where the outside anchor is not followed to the bound, called bases fill to an inside one") {
        // A base missing 10 bases before the start bound, between the last anchor and it, and
        // a change 20 bases inside the site, before the first inside anchor.
        string flank = before;
        flank.erase(flank.size() - 10, 1);
        string changed = allele;
        changed[20] = changed[20] == 'A' ? 'C' : 'A';
        const map<string, string> contigs{{"c", flank + changed + after}};
        const optional<string> cut = anchored_cut(before, called, after, contigs, why, at_bound);
        REQUIRE(cut);
        // The called bases are kept from the bound to the first anchor inside, which starts past
        // the changed base, and the contig is used from there.
        REQUIRE(cut->substr(0, 21) == called.substr(0, 21));
        REQUIRE(cut->substr(60) == allele.substr(60));
    }
    SECTION("Where the outside anchor is not followed and no anchor is inside, nothing is cut") {
        string flank = before;
        flank.erase(flank.size() - 10, 1);
        // Inside the site the contig shares no 31-mer with the strand.
        const map<string, string> contigs{{"c", flank + bases_of(300, 7) + after}};
        REQUIRE(!anchored_cut(before, called, after, contigs, why, at_bound));
        REQUIRE(at_bound);
    }
    SECTION("Where a contig does not reach past the start bound, the called bases fill to it") {
        // The contig starts 40 bases inside the site.
        const map<string, string> contigs{{"c", allele.substr(40) + after}};
        const optional<string> cut = anchored_cut(before, called, after, contigs, why, at_bound);
        REQUIRE(cut);
        REQUIRE(*cut == allele);
    }
    SECTION("A contig that shares no anchor with the strand gives nothing") {
        const map<string, string> contigs{{"c", bases_of(2000, 6)}};
        REQUIRE(!anchored_cut(before, called, after, contigs, why, at_bound));
        REQUIRE(!at_bound);
    }
}

}
}
