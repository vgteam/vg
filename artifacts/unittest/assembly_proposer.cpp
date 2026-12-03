/// \file assembly_proposer.cpp
///
/// Unit tests for the assembly proposer's selection signal and its test of a placed allele.

#include "../../src/unittest/catch.hpp"
#include "../assembly_proposer.hpp"
#include "../off_panel.hpp"
#include "../regenotype.hpp"
#include "support/staged_nested_sites.hpp"

#include <bdsg/overlays/path_position_overlays.hpp>

#include <map>
#include <string>
#include <unordered_map>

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

TEST_CASE("Both strands' alleles are proposed where either has a large insertion or deletion",
          "[assembly_proposer]") {
    Placement small;
    small.runs = {{AlignmentOp::Match, 1000}, {AlignmentOp::Mismatch, 5},
                  {AlignmentOp::Insertion, LARGE_INDEL_MIN_LENGTH - 1}};
    small.edits = {AlleleEdit{0, 10, 1, "A"}};
    REQUIRE(!has_large_change(small));
    Placement large = small;
    large.runs.push_back({AlignmentOp::Deletion, LARGE_INDEL_MIN_LENGTH});
    REQUIRE(has_large_change(large));
    Placement same;
    same.runs = {{AlignmentOp::Match, 1000}};

    SECTION("a strand with a small change is proposed beside one with a large change") {
        REQUIRE(strands_to_propose({small, large}, {true, true}) == array<bool, 2>{true, true});
    }
    SECTION("a strand whose allele is the bases it is called as is not") {
        REQUIRE(strands_to_propose({large, same}, {true, false}) == array<bool, 2>{true, false});
    }
    SECTION("a strand whose allele differs from its called bases, though not from its walk's "
            "nodes, is") {
        REQUIRE(strands_to_propose({large, same}, {true, true}) == array<bool, 2>{true, true});
    }
    SECTION("without a large change on either strand, neither is") {
        REQUIRE(strands_to_propose({small, small}, {true, true}) == array<bool, 2>{false, false});
        REQUIRE(strands_to_propose({small, std::nullopt}, {true, false}) == array<bool, 2>{false, false});
    }
    SECTION("a strand with no allele is not") {
        REQUIRE(strands_to_propose({std::nullopt, large}, {false, true}) == array<bool, 2>{false, true});
    }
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
    SECTION("A contig that holds both flanks gives the allele between them") {
        const map<string, string> contigs{{"c", bases_of(50, 5) + before + allele + after}};
        REQUIRE(anchored_cut(before, called, after, contigs) == allele);
    }
    SECTION("A contig read the other way gives the same allele") {
        const map<string, string> contigs{{"c", reversed(before + allele + after)}};
        REQUIRE(anchored_cut(before, called, after, contigs) == allele);
    }
    SECTION("Where the outside anchor is not followed to the bound, called bases fill to an inside one") {
        // A base missing 10 bases before the start bound, between the last anchor and it, and
        // a change 20 bases inside the site, before the first inside anchor.
        string flank = before;
        flank.erase(flank.size() - 10, 1);
        string changed = allele;
        changed[20] = changed[20] == 'A' ? 'C' : 'A';
        const map<string, string> contigs{{"c", flank + changed + after}};
        const optional<string> cut = anchored_cut(before, called, after, contigs);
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
        REQUIRE(!anchored_cut(before, called, after, contigs));
    }
    SECTION("Where a contig does not reach past the start bound, the called bases fill to it") {
        // The contig starts 40 bases inside the site.
        const map<string, string> contigs{{"c", allele.substr(40) + after}};
        const optional<string> cut = anchored_cut(before, called, after, contigs);
        REQUIRE(cut);
        REQUIRE(*cut == allele);
    }
    SECTION("A contig that shares no anchor with the strand gives nothing") {
        const map<string, string> contigs{{"c", bases_of(2000, 6)}};
        REQUIRE(!anchored_cut(before, called, after, contigs));
    }
}

TEST_CASE("A strand walks the reference path and its walk across a site it enters",
          "[assembly_proposer]") {
    StagedNestedSites fixture;
    VG& graph = fixture.nested.graph;
    const path_handle_t ref = graph.create_path_handle("ref");
    for (const nid_t id : {1, 2, 3, 4, 5, 7, 8}) {
        graph.append_step(ref, fixture.nested.handle(id));
    }
    bdsg::PositionOverlay positioned(&graph);
    fixture.phase(fixture.top_key, 0, 0);
    fixture.phase(fixture.middle_key, 0, 1);
    fixture.phase(fixture.inner_key, 1, -1, 1, 0);
    fixture.index();
    const StagedSite* top = &fixture.site(fixture.top_key);
    const handle_t start = fixture.nested.handle(1);
    const handle_t end = fixture.nested.handle(8);
    const unordered_map<handle_t, pair<const StagedSite*, bool>> entered{
        {start, {top, false}}, {graph.flip(end), {top, true}}};
    const unordered_map<nid_t, vector<const StagedSite*>> no_edits;
    // The nodes visited, each signed by the way it is read, and their bases.
    auto walked = [&](handle_t from, int strand, const StagedSite* left, size_t most) {
        vector<nid_t> ids;
        string bases;
        walk_on(positioned, fixture.splicer, entered, no_edits, ref, from, strand, left,
                [&](handle_t node, const string& seq) {
                    ids.push_back(graph.get_is_reverse(node) ? -graph.get_id(node)
                                                             : graph.get_id(node));
                    bases += seq;
                    return ids.size() < most;
                });
        return make_pair(ids, bases);
    };
    SECTION("Each strand crosses the site it enters by its own walk, and stops at the path's end") {
        REQUIRE(walked(start, 0, nullptr, 100)
                == make_pair(vector<nid_t>{2, 3, 5, 7, 8}, string("TGGCAGCTGA")));
        REQUIRE(walked(start, 1, nullptr, 100)
                == make_pair(vector<nid_t>{2, 6, 7, 8}, string("TTGCTGA")));
    }
    SECTION("A strand entering at the end bound reads its walk backwards") {
        REQUIRE(walked(graph.flip(end), 0, nullptr, 100)
                == make_pair(vector<nid_t>{-7, -5, -3, -2, -1}, string("CTGCCATGC")));
    }
    SECTION("The site it is leaving is not entered again, so the path is followed") {
        REQUIRE(walked(start, 0, top, 100).first == vector<nid_t>{2, 3, 4, 5, 7, 8});
    }
    SECTION("The walk stops where the visitor says") {
        REQUIRE(walked(start, 0, nullptr, 2).first == vector<nid_t>{2, 3});
    }
}

TEST_CASE("A read goes to the read set of its strand, or to both", "[assembly_proposer]") {
    const array<bool, 2> diploid{true, true};
    SECTION("A read placed in the unit's phase set goes to its strand's set") {
        REQUIRE(read_sets_of(make_pair(0, (size_t)7), 7, diploid) == array<bool, 2>{true, false});
        REQUIRE(read_sets_of(make_pair(1, (size_t)7), 7, diploid) == array<bool, 2>{false, true});
    }
    SECTION("A read the table cannot place goes to both") {
        REQUIRE(read_sets_of(std::nullopt, 7, diploid) == array<bool, 2>{true, true});
    }
    SECTION("A read placed in another phase set, or a unit in none, goes to both") {
        REQUIRE(read_sets_of(make_pair(0, (size_t)3), 7, diploid) == array<bool, 2>{true, true});
        REQUIRE(read_sets_of(make_pair(0, NO_PHASE_SET), NO_PHASE_SET, diploid)
                == array<bool, 2>{true, true});
    }
    SECTION("In a haploid region every read goes to the one strand's set") {
        REQUIRE(read_sets_of(make_pair(1, (size_t)7), 7, {true, false}) == array<bool, 2>{true, false});
        REQUIRE(read_sets_of(std::nullopt, 7, {true, false}) == array<bool, 2>{true, false});
    }
}

/// Return `length` bases drawn from a fixed generator seeded by `seed`.
static string drawn_bases(size_t length, uint32_t seed) {
    string bases;
    for (size_t i = 0; i < length; ++i) {
        seed = seed * 1103515245u + 12345u;
        bases += "ACGT"[(seed >> 16) & 3];
    }
    return bases;
}

TEST_CASE("A haplotype contig is given to the strands its reads or flank k-mers name",
          "[assembly_proposer]") {
    const string contig = drawn_bases(400, 1);
    const array<unordered_set<string>, 2> no_kmers;
    SECTION("A contig whose labelled reads name one strand serves that strand") {
        const vector<ContigPiece> pieces = assign_contig(contig, {{0, 1}, {150, 1}}, no_kmers);
        REQUIRE(pieces.size() == 1);
        REQUIRE(pieces[0].from == 0);
        REQUIRE(pieces[0].to == 400);
        REQUIRE(pieces[0].serves == array<bool, 2>{false, true});
    }
    SECTION("A contig is cut where its reads change strand, at the first read after the change") {
        const vector<ContigPiece> pieces =
            assign_contig(contig, {{300, 1}, {0, 0}, {200, 1}, {100, 0}}, no_kmers);
        REQUIRE(pieces.size() == 2);
        REQUIRE((pieces[0].from == 0 && pieces[0].to == 200));
        REQUIRE(pieces[0].serves == array<bool, 2>{true, false});
        REQUIRE((pieces[1].from == 200 && pieces[1].to == 400));
        REQUIRE(pieces[1].serves == array<bool, 2>{false, true});
    }
    SECTION("A contig with no labelled read serves the strand whose flank k-mers it carries") {
        // Strand 1's flank is in the contig, reverse complemented; strand 0's is not.
        const array<vector<string>, 2> flanks{vector<string>{drawn_bases(200, 2)},
                                              vector<string>{reverse_complement(contig.substr(50, 200))}};
        const array<unordered_set<string>, 2> kmers = strand_flank_kmers(flanks);
        const vector<ContigPiece> pieces = assign_contig(contig, {}, kmers);
        REQUIRE(pieces.size() == 1);
        REQUIRE(pieces[0].serves == array<bool, 2>{false, true});
    }
    SECTION("A contig with no evidence either way serves both strands") {
        const vector<ContigPiece> pieces = assign_contig(contig, {}, no_kmers);
        REQUIRE(pieces.size() == 1);
        REQUIRE(pieces[0].serves == array<bool, 2>{true, true});
    }
    SECTION("A k-mer of both strands' flanks gives neither strand") {
        const string shared = contig.substr(0, 100);
        const array<unordered_set<string>, 2> kmers =
            strand_flank_kmers({vector<string>{shared}, vector<string>{shared}});
        REQUIRE(kmers[0].empty());
        REQUIRE(kmers[1].empty());
        REQUIRE(assign_contig(contig, {}, kmers)[0].serves == array<bool, 2>{true, true});
    }
}

}
}
