/// \file assembly_proposer.cpp
///
/// Unit tests for the assembly proposer's selection signal and its test of a placed allele.

#include "../../src/unittest/catch.hpp"
#include "../../src/utility.hpp"
#include "../assembly_proposer.hpp"
#include "../assembly_report.hpp"
#include "../assembly_selection.hpp"
#include "../read_assembler.hpp"
#include "../strand_window.hpp"
#include "../unit_pooling.hpp"
#include "../walk_alignment.hpp"
#include "../phase_table.hpp"
#include "../proposal_step.hpp"
#include "../read_phaser.hpp"
#include "../regenotype.hpp"
#include "support/staged_nested_sites.hpp"

#include <sys/stat.h>

#include <bdsg/hash_graph.hpp>
#include <bdsg/overlays/path_position_overlays.hpp>

#include <cstdlib>
#include <fstream>
#include <limits>
#include <map>
#include <random>
#include <sstream>
#include <string>
#include <unordered_map>
#include <unordered_set>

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

TEST_CASE("A strand's bases on a node carry its edits whichever way the node is reached",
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
    // Two top-level edit sites that strand 0 carries: one on node 1, the site's start bound,
    // and one whose walk starts at node 2 and changes node 3.
    const size_t bound_key = 5;
    const size_t across_key = 6;
    fixture.phase(bound_key, 1, 0);
    fixture.phase(across_key, 1, 0);
    fixture.index();
    StagedSite on_bound;
    on_bound.record_key = bound_key;
    on_bound.net = fixture.overlay.add_edit(fixture.nested.handle(1), 1, fixture.nested.handle(1), 2);
    on_bound.alleles.walks = {{fixture.nested.handle(1)}, {fixture.nested.handle(1)}};
    on_bound.alleles.ref_allele = 0;
    on_bound.alleles.edits = {{}, {AlleleEdit{0, 1, 1, "T"}}};
    StagedSite across;
    across.record_key = across_key;
    across.net = fixture.overlay.add_edit(fixture.nested.handle(2), 1, fixture.nested.handle(3), 1);
    across.alleles.walks = {{fixture.nested.handle(2), fixture.nested.handle(3)},
                            {fixture.nested.handle(2), fixture.nested.handle(3)}};
    across.alleles.ref_allele = 0;
    across.alleles.edits = {{}, {AlleleEdit{1, 0, 1, "A"}}};
    const StagedSite* top = &fixture.site(fixture.top_key);
    const handle_t start = fixture.nested.handle(1);
    const handle_t end = fixture.nested.handle(8);
    const unordered_map<handle_t, pair<const StagedSite*, bool>> entered{
        {start, {top, false}}, {graph.flip(end), {top, true}}};
    const unordered_map<nid_t, vector<const StagedSite*>> edits_on{
        {1, {&on_bound}}, {2, {&across}}, {3, {&across}}};
    // The bases given each node visited, read forwards.
    auto walked = [&](handle_t from, int strand, const StagedSite* left) {
        map<nid_t, string> bases;
        walk_on(positioned, fixture.splicer, entered, edits_on, ref, from, strand, left,
                [&](handle_t node, const string& seq) {
                    bases[graph.get_id(node)] =
                        graph.get_is_reverse(node) ? reverse_complement(seq) : seq;
                    return true;
                });
        return bases;
    };
    SECTION("An edit on a site's bound node is in the bases of the site's walk and the path's") {
        REQUIRE(walked(graph.flip(end), 0, nullptr).at(1) == "GTA");
        REQUIRE(walked(graph.flip(end), 0, top).at(1) == "GTA");
        REQUIRE(walked(graph.flip(end), 1, top).at(1) == "GCA");
    }
    SECTION("An edit whose walk starts at the node just left is in the bases either way") {
        const map<nid_t, string> rightwards = walked(start, 0, top);
        const map<nid_t, string> leftwards = walked(graph.flip(end), 0, top);
        REQUIRE(walked(fixture.nested.handle(2), 0, nullptr).at(3) == "A");
        REQUIRE(rightwards.at(3) == "A");
        for (const auto& [id, bases] : rightwards) {
            if (leftwards.contains(id)) {
                REQUIRE(leftwards.at(id) == bases);
            }
        }
        REQUIRE(walked(start, 1, top).at(3) == "G");
    }
}

TEST_CASE("A unit's reads are taken on every node of its sites, not only its called walks",
          "[assembly_proposer]") {
    // A site from 1 to 4 with two branches, 2 and 3; the called walk takes 2. A branch off the
    // walk, 6, leaves 2 and rejoins at the end bound; a tip, 5, has no edge in and runs into 3,
    // as a haplotype that starts inside the site does. Node 7 is outside the site, past 4.
    bdsg::HashGraph graph;
    std::map<nid_t, handle_t> node;
    for (nid_t id = 1; id <= 7; ++id) {
        node[id] = graph.create_handle("ACGT", id);
    }
    graph.create_edge(node[1], node[2]);
    graph.create_edge(node[1], node[3]);
    graph.create_edge(node[2], node[4]);
    graph.create_edge(node[3], node[4]);
    graph.create_edge(node[2], node[6]);
    graph.create_edge(node[6], node[4]);
    graph.create_edge(node[5], graph.flip(node[3]));
    graph.create_edge(node[4], node[7]);
    const unordered_set<nid_t> window{1, 2, 4, 7};
    SECTION("The site's branches, its tips and its bounds are all taken, with the window") {
        const unordered_set<nid_t> nodes = unit_read_nodes(graph, {{node[1], node[4]}}, window);
        REQUIRE(nodes == unordered_set<nid_t>{1, 2, 3, 4, 5, 6, 7});
    }
    SECTION("A site read the other way round has the same nodes") {
        const unordered_set<nid_t> nodes = unit_read_nodes(
            graph, {{graph.flip(node[4]), graph.flip(node[1])}}, unordered_set<nid_t>{});
        REQUIRE(nodes == unordered_set<nid_t>{1, 2, 3, 4, 5, 6});
    }
    SECTION("With no site, the window is the nodes") {
        REQUIRE(unit_read_nodes(graph, {}, window) == window);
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

TEST_CASE("Each strand's reads are assembled apart only where they can be told apart",
          "[assembly_proposer]") {
    const array<bool, 2> diploid{true, true};
    SECTION("A unit in one phase set is assembled per strand, its contigs fixed to their strands") {
        REQUIRE(assembled_apart(true, 7, diploid));
    }
    SECTION("A unit with both strands and no phase set is assembled together") {
        REQUIRE(!assembled_apart(true, NO_PHASE_SET, diploid));
    }
    SECTION("A haploid unit's one strand has all its reads, so it is assembled apart") {
        REQUIRE(assembled_apart(true, NO_PHASE_SET, {true, false}));
    }
    SECTION("Without per-strand assembly every unit is assembled together") {
        REQUIRE(!assembled_apart(false, 7, diploid));
    }
}

TEST_CASE("The selected sites of a unit make one run along their chain, with the sites between",
          "[assembly_proposer]") {
    // Three sites in a chain, 1-4, 4-7 and 7-10, each a choice of two single bases.
    bdsg::HashGraph graph;
    const vector<string> sequences{"GATTACA", "A", "T", "CCGGA", "C", "G", "TTGCA", "A", "C",
                                   "GGCAT"};
    for (size_t i = 0; i < sequences.size(); ++i) {
        graph.create_handle(sequences[i], (nid_t)i + 1);
    }
    for (const auto& [from, to] : vector<pair<nid_t, nid_t>>{
             {1, 2}, {1, 3}, {2, 4}, {3, 4}, {4, 5}, {4, 6}, {5, 7}, {6, 7}, {7, 8}, {7, 9},
             {8, 10}, {9, 10}}) {
        graph.create_edge(graph.get_handle(from), graph.get_handle(to));
    }
    auto handle = [&](nid_t id) { return graph.get_handle(id); };
    const vector<handle_t> ends{handle(4), handle(7), handle(10)};
    unordered_map<handle_t, size_t> starts{{handle(1), 0}, {handle(4), 1}, {handle(7), 2}};
    const unordered_set<handle_t> none;
    unordered_set<nid_t> window;
    for (nid_t id = 1; id <= 10; ++id) {
        window.insert(id);
    }
    SpanRefusal why = SpanRefusal::walk;
    SECTION("The run holds the site between the selected ones, whatever order they are given in") {
        for (const vector<size_t>& selected : {vector<size_t>{0, 2}, vector<size_t>{2, 0}}) {
            const optional<SiteRun> run = chain_run(graph, ends, starts, none, selected, window,
                                                    1000, why);
            REQUIRE(run);
            REQUIRE(run->members == vector<size_t>{0, 1, 2});
            REQUIRE(run->junctions
                    == vector<vector<handle_t>>{{handle(4)}, {handle(7)}});
        }
    }
    SECTION("Neighbouring selected sites are a run of two") {
        const optional<SiteRun> run = chain_run(graph, ends, starts, none, {1, 2}, window, 1000,
                                                why);
        REQUIRE(run);
        REQUIRE(run->members == vector<size_t>{1, 2});
    }
    SECTION("A site with no call between them keeps them apart") {
        starts.erase(handle(4));
        const unordered_set<handle_t> uncalled{handle(4)};
        REQUIRE(!chain_run(graph, ends, starts, uncalled, {0, 2}, window, 1000, why));
        REQUIRE(why == SpanRefusal::uncalled);
    }
    SECTION("A site whose start bound is outside the unit's window keeps them apart") {
        window.erase(7);
        REQUIRE(!chain_run(graph, ends, starts, none, {0, 2}, window, 1000, why));
        REQUIRE(why == SpanRefusal::chain);
    }
    SECTION("A junction of more bases than allowed keeps them apart") {
        REQUIRE(!chain_run(graph, ends, starts, none, {0, 2}, window, 3, why));
        REQUIRE(why == SpanRefusal::chain);
    }
}

TEST_CASE("A bound of a site may move to the outer bound of a site of its chain, up to another "
          "assembled site", "[assembly_proposer]") {
    // Four sites in a chain, 1-4, 4-7, 7-10 and 10-13, each a choice of two single bases; the
    // site 4-7 is scaffolded.
    bdsg::HashGraph graph;
    const vector<string> sequences{"GATTACA", "A", "T", "CCGGA", "C", "G", "TTGCA", "A", "C",
                                   "GGCAT", "G", "T", "ACCTA"};
    for (size_t i = 0; i < sequences.size(); ++i) {
        graph.create_handle(sequences[i], (nid_t)i + 1);
    }
    for (const auto& [from, to] : vector<pair<nid_t, nid_t>>{
             {1, 2}, {1, 3}, {2, 4}, {3, 4}, {4, 5}, {4, 6}, {5, 7}, {6, 7}, {7, 8}, {7, 9},
             {8, 10}, {9, 10}, {10, 11}, {10, 12}, {11, 13}, {12, 13}}) {
        graph.create_edge(graph.get_handle(from), graph.get_handle(to));
    }
    auto handle = [&](nid_t id) { return graph.get_handle(id); };
    const vector<handle_t> starts_of{handle(1), handle(4), handle(7), handle(10)};
    const vector<handle_t> ends_of{handle(4), handle(7), handle(10), handle(13)};
    unordered_map<handle_t, size_t> starts;
    unordered_map<handle_t, size_t> flipped_ends;
    for (size_t t = 0; t < starts_of.size(); ++t) {
        starts[starts_of[t]] = t;
        flipped_ends[graph.flip(ends_of[t])] = t;
    }
    // Strand 0's guide spells the reference bases, strand 1's has one more base before each
    // node: each bound node's end before the site, and its start after it.
    map<nid_t, ScaffoldBoundPair> before{{1, {7, 8}}};
    map<nid_t, ScaffoldBoundPair> after{{10, {20, 22}}, {13, {26, 29}}};
    auto position = [&](int side, const handle_t& node) -> optional<ScaffoldBoundPair> {
        const map<nid_t, ScaffoldBoundPair>& on = side == 0 ? before : after;
        const auto found = on.find(graph.get_id(node));
        return found == on.end() ? std::nullopt : optional<ScaffoldBoundPair>(found->second);
    };
    unordered_set<nid_t> assembled;
    auto stops = [&](const handle_t& node) { return assembled.contains(graph.get_id(node)); };
    size_t stopped = 0;
    auto candidates = [&]() {
        return bound_candidates(graph, starts_of, ends_of, starts, flipped_ends, 1, 1, 1000,
                                stops, position, stopped);
    };
    SECTION("Each site of the chain beyond a bound offers its outer bound, nearest first") {
        const array<vector<BoundCandidate>, 2> found = candidates();
        REQUIRE(found[0].size() == 1);
        REQUIRE(found[0][0].site == 0);
        REQUIRE(found[0][0].pair == ScaffoldBoundPair{7, 8});
        REQUIRE(found[1].size() == 2);
        REQUIRE(found[1][0].site == 2);
        REQUIRE(found[1][0].pair == ScaffoldBoundPair{20, 22});
        REQUIRE(found[1][1].site == 3);
        REQUIRE(stopped == 0);
    }
    SECTION("The list stops at the bound of another assembled site, and counts it") {
        assembled.insert(13);
        const array<vector<BoundCandidate>, 2> found = candidates();
        REQUIRE(found[1].size() == 1);
        REQUIRE(found[1][0].site == 2);
        REQUIRE(stopped == 1);
    }
    SECTION("The list stops where a guide does not reach the bound node") {
        before.clear();
        after.erase(10);
        const array<vector<BoundCandidate>, 2> found = candidates();
        REQUIRE(found[0].empty());
        REQUIRE(found[1].empty());
        REQUIRE(stopped == 0);
    }
}

TEST_CASE("A run grows to the sites its moved bounds are at where it can be one site",
          "[assembly_proposer]") {
    // Three sites in a chain, 1-4, 4-7 and 7-10, each a choice of two single bases, phased
    // alike; the site 4-7 has a bound moved to each side.
    bdsg::HashGraph graph;
    const vector<string> sequences{"GATTACA", "A", "T", "CCGGA", "C", "G", "TTGCA", "A", "C",
                                   "GGCAT"};
    for (size_t i = 0; i < sequences.size(); ++i) {
        graph.create_handle(sequences[i], (nid_t)i + 1);
    }
    for (const auto& [from, to] : vector<pair<nid_t, nid_t>>{
             {1, 2}, {1, 3}, {2, 4}, {3, 4}, {4, 5}, {4, 6}, {5, 7}, {6, 7}, {7, 8}, {7, 9},
             {8, 10}, {9, 10}}) {
        graph.create_edge(graph.get_handle(from), graph.get_handle(to));
    }
    auto handle = [&](nid_t id) { return graph.get_handle(id); };
    const vector<handle_t> ends{handle(4), handle(7), handle(10)};
    const unordered_map<handle_t, size_t> starts{{handle(1), 0}, {handle(4), 1}, {handle(7), 2}};
    const unordered_set<handle_t> none;
    unordered_set<nid_t> window;
    for (nid_t id = 1; id <= 10; ++id) {
        window.insert(id);
    }
    vector<StagedSite> staged(3);
    vector<StagedSite*> top_level;
    PhaseTable phases;
    for (size_t t = 0; t < staged.size(); ++t) {
        staged[t].record_key = t + 1;
        staged[t].reference.path_name = "ref";
        staged[t].alleles.ref_allele = 0;
        staged[t].ploidy = 2;
        top_level.push_back(&staged[t]);
        PhaseTable::PhaseCall call;
        call.record_key = t + 1;
        call.contig = "ref";
        call.phase_set = t == 2 ? 9 : 5;
        phases.calls().push_back(call);
    }
    phases.freeze_for_render(true);
    unordered_set<size_t> claimed;
    SpanRefusal why = SpanRefusal::chain;
    SECTION("The site and those its moved bounds are at are one run") {
        const optional<SiteRun> run = run_of(graph, phases, top_level, ends, starts, none,
                                             {0, 1}, window, 1000, claimed, why);
        REQUIRE(run);
        REQUIRE(run->members == vector<size_t>{0, 1});
        REQUIRE(run->junctions == vector<vector<handle_t>>{{handle(4)}});
    }
    SECTION("A site in another phase set refuses the growth") {
        REQUIRE(!run_of(graph, phases, top_level, ends, starts, none, {0, 1, 2}, window, 1000,
                        claimed, why));
        REQUIRE(why == SpanRefusal::phase);
    }
    SECTION("A site already in a site made with an assembled allele refuses the growth") {
        claimed.insert(0);
        REQUIRE(!run_of(graph, phases, top_level, ends, starts, none, {0, 1}, window, 1000,
                        claimed, why));
        REQUIRE(why == SpanRefusal::claimed);
    }
}

TEST_CASE("An unphased change between two snarls of a run is counted, and does not keep them apart",
          "[assembly_proposer]") {
    // Two snarls share node 1, the junction between them, which holds three edit sites: one with
    // a phase, one with no phase and its change called on both strands, and one with no phase
    // called as its reference.
    bdsg::HashGraph graph;
    const handle_t junction = graph.create_handle("ACGTACGT", 1);
    auto edit_site = [&](size_t key, vector<int> genotype) {
        StagedSite site;
        site.record_key = key;
        site.genotype = std::move(genotype);
        site.alleles.walks = {{junction}, {junction}};
        site.alleles.ref_allele = 0;
        return site;
    };
    const StagedSite phased = edit_site(1, {0, 1});
    const StagedSite unphased = edit_site(2, {1, 1});
    const StagedSite reference = edit_site(3, {0, 0});
    unordered_map<nid_t, vector<const StagedSite*>> edits_on{{1, {&phased, &unphased, &reference}}};
    PhaseTable phases;
    PhaseTable::PhaseCall call;
    call.record_key = 1;
    call.ploidy = 2;
    call.trav_first = 0;
    call.trav_second = 1;
    phases.calls().push_back(call);
    phases.freeze_for_render(true);
    const SiteRun run{{0, 1}, {{junction}}};
    vector<size_t> found;
    size_t count = 0;
    // A change is called between them, and all three sites are removed with the run; only the
    // unphased one with a change is counted.
    REQUIRE(edits_between(graph, phases, edits_on, run, found, &count));
    REQUIRE(found == vector<size_t>{1, 2, 3});
    REQUIRE(count == 1);
    // Each site is counted once, however many junction nodes it is on.
    const SiteRun twice{{0, 1, 2}, {{junction}, {junction}}};
    found.clear();
    count = 0;
    edits_between(graph, phases, edits_on, twice, found, &count);
    REQUIRE(count == 1);
}

TEST_CASE("Each junction of an assembled site is reported with the reads that link it, and nothing "
          "is changed",
          "[assembly_proposer]") {
    // Site 7 has the reference and two assembled alleles, between sites 3 and 9 of one phase set.
    StagedSiteTable table;
    table.start(1);
    auto site = [](size_t key) {
        StagedSite made;
        made.record_key = key;
        made.id = ">" + std::to_string(key) + ">" + std::to_string(key + 1);
        made.alleles.walks.resize(3);
        return made;
    };
    StagedSite rebuilt = site(7);
    rebuilt.first_assembled_allele = 1;
    table.add_top_level(site(3));
    table.add_top_level(std::move(rebuilt));
    table.add_top_level(site(9));
    auto call = [](size_t key, size_t position, int first, int second) {
        LinkageCollector::PhaseCall pc;
        pc.record_key = key;
        pc.contig = "chr";
        pc.position = position;
        pc.ploidy = 2;
        pc.phase_set = 1;
        pc.trav_first = first;
        pc.trav_second = second;
        return pc;
    };
    PhaseTable phases;
    phases.calls() = {call(3, 100, 1, 0), call(7, 200, 1, 2), call(9, 300, 1, 0)};
    ReadStrandTable strands;
    std::ostringstream out;

    SECTION("with no read evidence at the site, neither junction is linked by reads") {
        const AssembledJunctions counts = report_assembled_junctions(table, phases, strands, out);
        REQUIRE(counts.linked == 0);
        REQUIRE(counts.unlinked == 2);
        REQUIRE(out.str()
                == "[vg call] assembly unit site >7>8 left junction: reads: none, the site has no"
                   " read phasing evidence; no read links this junction; the phase across it is"
                   " not from reads\n"
                   "[vg call] assembly unit site >7>8 right junction: reads: none, the site has no"
                   " read phasing evidence; no read links this junction; the phase across it is"
                   " not from reads\n");
    }
    SECTION("a read at the site and at the site after it links the right junction only") {
        auto evidence = [](size_t key, size_t position) {
            PhaseSite made;
            made.record_key = key;
            made.phase_set = 1;
            made.position = position;
            made.read_key = {1};
            made.q0 = {1.0f};
            made.c = {1.0f};
            return made;
        };
        strands.sites() = {evidence(7, 200), evidence(9, 300)};
        const AssembledJunctions counts = report_assembled_junctions(table, phases, strands, out);
        REQUIRE(counts.linked == 1);
        REQUIRE(counts.unlinked == 1);
        const string text = out.str();
        const size_t right = text.find("right junction");
        REQUIRE(right != string::npos);
        REQUIRE(text.substr(0, right).find("0 with, 0 against the passes' phase") != string::npos);
        REQUIRE(text.substr(0, right).find("no read links this junction") != string::npos);
        REQUIRE(text.substr(right).find("1 with, 0 against the passes' phase") != string::npos);
        REQUIRE(text.substr(right).find("no read links") == string::npos);
        // The phase and the reads' strands are as they were.
        REQUIRE(phases.calls()[0].trav_first == 1);
        REQUIRE(phases.calls()[1].trav_first == 1);
        REQUIRE(phases.calls()[2].trav_first == 1);
        REQUIRE(strands.flips().empty());
    }
}

TEST_CASE("A contig no allele of its unit uses is logged with its bases not in either allele",
          "[assembly_proposer]") {
    // 78 bases in which no 31-mer repeats.
    const string shared = "ACGTTGCAAGGCTTACCGATGCATTGACCTAGGTCAACGGTATCCGATTGGCAAGTCCATGAGCTTCAGGATCCTAAC";
    ScaffoldedAllele allele;
    allele.bases = shared;
    allele.contigs = {"u:used+"};
    allele.junctions = {ScaffoldJunction::bound, ScaffoldJunction::abut, ScaffoldJunction::fill};
    allele.fill_bases = 12;
    // The left-out contig has the allele's first 50 bases, then 40 of its own: the 31-mers that
    // reach past base 50 are new, and they cover bases 20 to 89.
    const string own = "TTTTTTTTTTGGGGGGGGGGTTTTTTTTTTGGGGGGGGGG";
    const vector<ScaffoldContig> contigs{{"u:used", shared, std::nullopt},
                                         {"u:spare", shared.substr(0, 50) + own, std::nullopt},
                                         {"u:copy", reverse_complement(shared), std::nullopt}};
    AssemblyCounts counts;
    note_left_out(">1>2", contigs, {allele}, counts);
    REQUIRE(counts.contigs_left_out == 2);
    REQUIRE(counts.unit_lines
            == vector<string>{">1>2 contig u:spare left out: 90 bases, 70 bases not in either allele",
                              ">1>2 contig u:copy left out: 78 bases, 0 bases not in either allele"});
    REQUIRE(counts.left_out_bases == 70);

    SECTION("the summary counts the abut and fill joins and the contigs left out") {
        count_joins(allele, counts);
        REQUIRE(counts.abut_joins == 1);
        REQUIRE(counts.fill_joins == 1);
        REQUIRE(join_summary(counts)
                == "[vg call] assembly: joins: 1 abut, 1 fill with 12 fill bases; 2 contigs left"
                   " out, with 70 bases not in either allele; 0 sites scaffolded again without"
                   " contigs given to another site");
    }
}

TEST_CASE("Read phasing joins both flanks of an assembled site through it", "[assembly_proposer]") {
    // Site 3 spans far more than a read: its reads at its two ends are decisive, and the many
    // between them lie where its alleles are equal, so its reliability is below the floor. The
    // reads at its left end link it to sites 1 and 2, and those at its right end to sites 4 and 5,
    // which were collected the other way round.
    auto site = [](size_t key, size_t position, vector<pair<uint64_t, int>> reads) {
        PhaseSite made;
        made.record_key = key;
        made.phase_set = 1;
        made.position = position;
        made.reliability = 12.0;
        for (const auto& [read, which] : reads) {
            made.read_key.push_back(read);
            // Half the reads on each strand; `which` says which strand slot 0 names.
            const float q = read % 20 < 10 ? 0.0f : 1.0f;
            made.q0.push_back(which == 0 ? q : 1.0f - q);
            made.c.push_back(0.95f);
        }
        return made;
    };
    auto reads = [](uint64_t first, int which) {
        vector<pair<uint64_t, int>> out;
        for (uint64_t r = first; r < first + 20; ++r) {
            out.emplace_back(r, which);
        }
        return out;
    };
    vector<pair<uint64_t, int>> at_site = reads(0, 0);
    for (const auto& read : reads(100, 0)) {
        at_site.push_back(read);
    }
    PhaseSite rebuilt = site(3, 300, at_site);
    for (uint64_t r = 1000; r < 1200; ++r) {
        rebuilt.read_key.push_back(r);
        rebuilt.q0.push_back(0.5f);
        rebuilt.c.push_back(0.95f);
    }
    rebuilt.reliability = 5.0;
    auto run = [&](bool assembled) {
        rebuilt.assembled = assembled;
        vector<PhaseSite> sites{site(1, 100, reads(0, 0)), site(2, 200, reads(0, 0)), rebuilt,
                                site(4, 400, reads(100, 1)), site(5, 500, reads(100, 1))};
        ReadPhasingParams params;
        ReadPhasingCounters counters;
        const unordered_set<size_t> flips = read_phase_flips(sites, params, counters);
        const auto found = std::ranges::find(sites, (size_t)3, &PhaseSite::record_key);
        return make_pair(flips, found->chain_state);
    };
    SECTION("an assembled site joins the chain, and its right flank is turned to its left") {
        const auto [flips, state] = run(true);
        REQUIRE(state == PhaseSite::ON_CHAIN);
        REQUIRE(flips == unordered_set<size_t>{4, 5});
    }
    SECTION("any other site that unreliable stays off the chain, and the flanks are not joined") {
        const auto [flips, state] = run(false);
        REQUIRE(state == PhaseSite::OFF_CHAIN);
        REQUIRE(flips.count(4) == 0);
        REQUIRE(flips.count(5) == 0);
    }
}

TEST_CASE("A stretch of reference is the path's bases from the first of some nodes to the last",
          "[assembly_proposer]") {
    // A path through nodes 1 to 5, of 1 to 5 bases, and node 6 beside it, from node 2 to node 4.
    bdsg::HashGraph graph;
    vector<handle_t> on_path;
    for (const string bases : {"A", "CC", "GGG", "TTTT", "AAAAA"}) {
        on_path.push_back(graph.create_handle(bases));
    }
    const handle_t beside = graph.create_handle("CCCCCC");
    const path_handle_t path = graph.create_path_handle("ref");
    for (size_t i = 0; i < on_path.size(); ++i) {
        if (i > 0) {
            graph.create_edge(on_path[i - 1], on_path[i]);
        }
        graph.append_step(path, on_path[i]);
    }
    graph.create_edge(on_path[1], beside);
    graph.create_edge(beside, on_path[3]);
    const bdsg::PositionOverlay positioned(&graph);
    const path_handle_t ref = positioned.get_path_handle("ref");
    auto stretch = [&](const unordered_set<nid_t>& nodes) {
        return multipass::reference_stretch(positioned, ref, nodes);
    };

    SECTION("the path's nodes between the first and the last count, and a node off the path adds nothing") {
        REQUIRE(stretch({2, 4, 6}) == "CCGGGTTTT");
    }
    SECTION("one node of the path is its own bases") {
        REQUIRE(stretch({3}) == "GGG");
    }
    SECTION("nodes the path does not visit make no stretch") {
        REQUIRE(stretch({6}).empty());
        REQUIRE(stretch({}).empty());
    }
}

namespace {

/// A top-level site of snarl `net`, called at two copies, with `reads` reads in its genotyping
/// matrix.
StagedSite called_site(const net_handle_t& net, size_t reads) {
    StagedSite site;
    site.net = net;
    site.genotype = {0, 1};
    site.ploidy = 2;
    auto score = make_unique<SiteScore>();
    score->n_reads = reads;
    site.score = std::move(score);
    return site;
}

/// A table of staged sites, and the overlay that has their snarls and edit sites, for the tests
/// of `two_copy_read_depth`.
struct DepthSites {
    StagedNestedSites fixture;
    /// The snarl from node 1 to node 8, which the sites are staged at.
    net_handle_t snarl;
    StagedSiteTable table;

    DepthSites() : snarl(find_snarl(fixture.overlay, fixture.nested.graph, 1, 8)) {
        table.start(1);
    }

    /// Stage `site` as a top-level site.
    void add(StagedSite&& site) {
        table.add_top_level(std::move(site));
    }

    /// Stage `site` as a nested site, and gather the nested sites into the list that the table's
    /// walk visits (`gather_nested`).
    void add_nested(StagedSite&& site) {
        table.add_nested(std::move(site));
        table.gather_nested();
    }

    /// Return the read depth of the staged sites.
    ReadDepth depth() {
        return two_copy_read_depth(table, fixture.overlay);
    }
};

}

TEST_CASE("A sample's read depth is the median read count of its top-level sites called at two "
          "copies",
          "[assembly_proposer]") {
    DepthSites staged;

    SECTION("an odd number of sites gives the middle read count") {
        for (const size_t reads : {50, 40, 44}) {
            staged.add(called_site(staged.snarl, reads));
        }
        const ReadDepth depth = staged.depth();
        REQUIRE(depth.sites == 3);
        REQUIRE(depth.median == 44.0);
    }
    SECTION("sites with the same read count each count") {
        // Of 40, 40 and 50 the median is 40; of the read counts each taken once, it would be 45.
        for (const size_t reads : {50, 40, 40}) {
            staged.add(called_site(staged.snarl, reads));
        }
        const ReadDepth depth = staged.depth();
        REQUIRE(depth.sites == 3);
        REQUIRE(depth.median == 40.0);
    }
    SECTION("an even number of sites gives the mean of the two middle read counts") {
        for (const size_t reads : {50, 40, 44, 47}) {
            staged.add(called_site(staged.snarl, reads));
        }
        const ReadDepth depth = staged.depth();
        REQUIRE(depth.sites == 4);
        REQUIRE(depth.median == 45.5);
    }
    SECTION("no site gives a read depth of 0") {
        const ReadDepth depth = staged.depth();
        REQUIRE(depth.sites == 0);
        REQUIRE(depth.median == 0.0);
    }
}

TEST_CASE("A sample's read depth counts only top-level sites called at two copies with reads and "
          "leaves out edit sites",
          "[assembly_proposer]") {
    // Each section stages one site to leave out beside one site that counts, with 40 reads. A
    // left-out site that has reads has 90, so counting it would also move the median.
    DepthSites staged;
    staged.add(called_site(staged.snarl, 40));
    StagedSite left_out = called_site(staged.snarl, 90);

    SECTION("a site called at one copy") {
        left_out.genotype = {1};
        left_out.ploidy = 1;
        staged.add(std::move(left_out));
    }
    SECTION("a nested site") {
        left_out.placement.level = 1;
        staged.add_nested(std::move(left_out));
    }
    SECTION("an edit site") {
        left_out.net = staged.fixture.overlay.add_edit(staged.fixture.nested.handle(1), 1,
                                                       staged.fixture.nested.handle(1), 2);
        staged.add(std::move(left_out));
    }
    SECTION("a site with no genotype") {
        left_out.genotype.clear();
        staged.add(std::move(left_out));
    }
    SECTION("a site with no read-likelihood score") {
        StagedSite unscored;
        unscored.net = staged.snarl;
        unscored.genotype = {0, 1};
        unscored.ploidy = 2;
        staged.add(std::move(unscored));
    }
    SECTION("a site with no reads") {
        left_out.score->n_reads = 0;
        staged.add(std::move(left_out));
    }
    const ReadDepth depth = staged.depth();
    REQUIRE(depth.sites == 1);
    REQUIRE(depth.median == 40.0);
}

TEST_CASE("The coverage of a call's assemblies is the one given, even 0, or else the read depth "
          "measured at its sites",
          "[assembly_proposer]") {
    // The read depth measured here: 44 from 3 sites.
    size_t measured = 0;
    auto measure = [&measured]() {
        ++measured;
        return ReadDepth{.median = 44.0, .sites = 3};
    };

    SECTION("a coverage of 0 gives no genome size, and nothing is measured") {
        const AssemblyCoverage none = assembly_coverage(0.0, measure, 3);
        REQUIRE(none.coverage == 0.0);
        REQUIRE(!none.measured.has_value());
        REQUIRE(measured == 0);
    }
    SECTION("a given coverage is taken, and nothing is measured") {
        const AssemblyCoverage given = assembly_coverage(30.0, measure, 3);
        REQUIRE(given.coverage == 30.0);
        REQUIRE(!given.measured.has_value());
        REQUIRE(measured == 0);
    }
    SECTION("with no coverage given, the read depth is measured and taken") {
        const AssemblyCoverage taken = assembly_coverage(std::nullopt, measure, 3);
        REQUIRE(measured == 1);
        REQUIRE(taken.coverage == 44.0);
        REQUIRE(taken.measured.has_value());
        REQUIRE(taken.measured->sites == 3);
    }
}

TEST_CASE("A read depth measured at too few sites gives no genome size", "[assembly_proposer]") {
    const AssemblyCoverage too_few = assembly_coverage(
        std::nullopt, []() { return ReadDepth{.median = 44.0, .sites = 3}; }, 4);
    REQUIRE(too_few.coverage == 0.0);
    // The read depth is kept, so that it can be reported.
    REQUIRE(too_few.measured.has_value());
    REQUIRE(too_few.measured->sites == 3);
}

TEST_CASE("An assembly's genome size is its bases over the coverage of the copies its reads cover",
          "[assembly_proposer]") {
    // 44x over both copies: a diploid region's 4.4 Mb of reads cover 100 kb.
    REQUIRE(multipass::assembly_genome_size(4400000, 44.0, 2) == 100000);
    // Reads of one copy get none: the assembler finds their coverage itself.
    REQUIRE(multipass::assembly_genome_size(2200000, 44.0, 1) == 0);
    // No coverage given, or none that makes sense: the assembler finds it.
    REQUIRE(multipass::assembly_genome_size(4400000, 0.0, 2) == 0);
    REQUIRE(multipass::assembly_genome_size(4400000, -44.0, 2) == 0);
    REQUIRE(multipass::assembly_genome_size(4400000, std::numeric_limits<double>::quiet_NaN(), 2) == 0);
}

/// Puts a directory first on PATH, and puts PATH back however the test ends.
struct FirstOnPath {
    string path = getenv("PATH") != nullptr ? getenv("PATH") : "";

    explicit FirstOnPath(const string& directory) {
        setenv("PATH", (directory + ":" + path).c_str(), 1);
    }
    FirstOnPath(const FirstOnPath&) = delete;
    FirstOnPath& operator=(const FirstOnPath&) = delete;
    ~FirstOnPath() { setenv("PATH", path.c_str(), 1); }
};

TEST_CASE("hifiasm is given a genome size in kilobases, and none where it is 0", "[assembly_proposer]") {
    // A stand-in hifiasm on PATH writes its arguments, one to a line.
    const string bin = temp_file::create_directory();
    {
        ofstream script(bin + "/hifiasm");
        script << "#!/bin/sh\nprintf '%s\\n' \"$@\" > arguments.txt\n";
    }
    chmod((bin + "/hifiasm").c_str(), 0700);
    const FirstOnPath stand_in(bin);
    const string directory = temp_file::create_directory();
    auto arguments = [&directory](size_t genome_size) {
        multipass::HifiasmAssembler().assemble(directory, "reads.fq", 4, true, genome_size, nullptr);
        ifstream written(directory + "/arguments.txt");
        vector<string> lines;
        for (string line; getline(written, line);) {
            lines.push_back(line);
        }
        return lines;
    };
    REQUIRE(arguments(100000)
            == vector<string>{"--ont", "-t", "4", "-f0", "--hg-size", "100.000k", "-o", "asm", "reads.fq"});
    REQUIRE(arguments(0) == vector<string>{"--ont", "-t", "4", "-f0", "-o", "asm", "reads.fq"});
    temp_file::remove(directory);
    temp_file::remove(bin);
}

TEST_CASE("A hifiasm run is well under way once its log says its first round of read correction "
          "ended", "[assembly_proposer]") {
    const string directory = temp_file::create_directory();
    const multipass::HifiasmAssembler hifiasm;
    SECTION("A run with no log yet is not") {
        REQUIRE(!hifiasm.well_under_way(directory));
    }
    SECTION("A run still in its first round is not") {
        ofstream(directory + "/hifiasm.log")
            << "[M::ha_analyze_count] lowest: count[5] = 0\n"
            << "[M::ha_pt_gen::12.564*3.28] ==> counted 1234 distinct minimizer k-mers\n";
        REQUIRE(!hifiasm.well_under_way(directory));
    }
    SECTION("A run whose first round ended is") {
        ofstream(directory + "/hifiasm.log")
            << "[M::ha_analyze_count] lowest: count[5] = 0\n"
            << "[M::ha_assemble::12.564*3.28@0.216GB] ==> corrected reads for round 1\n"
            << "[M::ha_assemble] # bases: 29682035; # corrected bases: 130244\n";
        REQUIRE(hifiasm.well_under_way(directory));
    }
    temp_file::remove(directory);
}


TEST_CASE("By the flank partition each stretch of a contig serves the one site of its unit it gives the most bases at",
          "[assembly_proposer][partition]") {
    auto use = [](size_t bases, vector<pair<int64_t, int64_t>> pieces) {
        return ContigUse{bases, std::move(pieces)};
    };
    SECTION("The bases and stretches a site takes from each contig are read from its alleles' pieces") {
        ScaffoldResult result;
        ScaffoldedAllele first;
        first.provenance = {{0, 100, true, "c+", 0, 100}, {100, 150, false, "called", 0, 50},
                            {150, 170, true, "d-", 5, 25}};
        ScaffoldedAllele second;
        second.provenance = {{0, 30, true, "c-", 0, 30}};
        result.alleles = {first, second};
        const map<string, ContigUse> taken = contig_uses(result, {{"c", 1000}, {"d", 100}});
        REQUIRE(taken.size() == 2);
        REQUIRE(taken.at("c").bases == 130);
        // Stretches of a contig read the other way are given on the contig as given.
        REQUIRE(taken.at("c").pieces == vector<pair<int64_t, int64_t>>{{0, 100}, {970, 1000}});
        REQUIRE(taken.at("d").bases == 20);
        REQUIRE(taken.at("d").pieces == vector<pair<int64_t, int64_t>>{{75, 95}});
    }
    SECTION("A contig whose same stretch two sites take stays at the one with more of its bases") {
        const vector<vector<string>> elsewhere = contigs_given_elsewhere(
            {{{"a", use(1000, {{0, 1000}})}, {"b", use(500, {{0, 500}})}},
             {{"a", use(2000, {{0, 2000}})}, {"c", use(100, {{0, 100}})}},
             {{"b", use(400, {{100, 500}})}}});
        REQUIRE(elsewhere == vector<vector<string>>{{"a"}, {}, {"b"}});
    }
    SECTION("On a tie the later site gives it up") {
        REQUIRE(contigs_given_elsewhere({{{"x", use(500, {{0, 500}})}}, {{"x", use(500, {{0, 500}})}}})
                == vector<vector<string>>{{}, {"x"}});
    }
    SECTION("A contig across two sites, each taking its own stretch, serves both") {
        REQUIRE(contigs_given_elsewhere({{{"x", use(5000, {{0, 5000}})}},
                                         {{"x", use(9000, {{4990, 14000}})}}})
                == vector<vector<string>>{{}, {}});
    }
}

TEST_CASE("Units are pooled where their reads' secondary records link them both ways, near each other",
          "[assembly_proposer][pool_links]") {
    // Units of 1,000 reads, on one path unless said otherwise, 1 Mb apart.
    auto unit = [](const string& name, int64_t start, const string& path = "chr") {
        return PoolUnit{.name = name, .reads = 1000, .path = path, .start = start, .end = start + 500'000};
    };
    vector<PoolLink> found;
    SECTION("Each way at the share or more, and near: pooled") {
        const vector<PoolUnit> units{unit("a", 0), unit("b", 1'500'000)};
        const auto pools = pool_units(units, {{{0, 1}, 50}, {{1, 0}, 80}}, 0.05, 5'000'000, found);
        REQUIRE(pools == vector<vector<size_t>>{{0, 1}});
        REQUIRE(found.size() == 1);
        REQUIRE(found[0].linked);
        REQUIRE(found[0].distance == optional<int64_t>(1'000'000));
        REQUIRE(found[0].a_share == Approx(0.05));
        REQUIRE(found[0].b_share == Approx(0.08));
    }
    SECTION("The share is of the smaller unit's reads") {
        vector<PoolUnit> units{unit("a", 0), unit("b", 1'500'000)};
        units[1].reads = 400;
        const auto pools = pool_units(units, {{{0, 1}, 20}, {{1, 0}, 20}}, 0.05, 5'000'000, found);
        REQUIRE(pools.size() == 1);
        REQUIRE(found[0].a_share == Approx(0.05));
    }
    SECTION("One way only, a sink of another unit's reads: not pooled") {
        const vector<PoolUnit> units{unit("a", 0), unit("b", 1'500'000)};
        const auto pools = pool_units(units, {{{0, 1}, 300}, {{1, 0}, 49}}, 0.05, 5'000'000, found);
        REQUIRE(pools.empty());
        REQUIRE(!found[0].linked);
        REQUIRE(found[0].why_not == "links below the share one way");
    }
    SECTION("Below the share both ways: not pooled") {
        const vector<PoolUnit> units{unit("a", 0), unit("b", 1'500'000)};
        REQUIRE(pool_units(units, {{{0, 1}, 10}, {{1, 0}, 10}}, 0.05, 5'000'000, found).empty());
        REQUIRE(found[0].why_not == "links below the share both ways");
    }
    SECTION("Too far apart, or on another path: not pooled") {
        const vector<PoolUnit> far{unit("a", 0), unit("b", 5'500'001)};
        REQUIRE(pool_units(far, {{{0, 1}, 100}, {{1, 0}, 100}}, 0.05, 5'000'000, found).empty());
        REQUIRE(found[0].distance == optional<int64_t>(5'000'001));
        REQUIRE(found[0].why_not == "too far apart");
        const vector<PoolUnit> at_limit{unit("a", 0), unit("b", 5'500'000)};
        REQUIRE(pool_units(at_limit, {{{0, 1}, 100}, {{1, 0}, 100}}, 0.05, 5'000'000, found).size() == 1);
        const vector<PoolUnit> other{unit("a", 0), unit("b", 0, "chrX")};
        REQUIRE(pool_units(other, {{{0, 1}, 100}, {{1, 0}, 100}}, 0.05, 5'000'000, found).empty());
        REQUIRE(!found[0].distance);
        REQUIRE(found[0].why_not == "not on one reference path");
    }
    SECTION("Overlapping stretches are 0 apart") {
        REQUIRE(pool_distance_of(unit("a", 0), unit("b", 100)) == optional<int64_t>(0));
    }
    SECTION("No secondary records, no links: nothing pooled and nothing reported") {
        const vector<PoolUnit> units{unit("a", 0), unit("b", 1'500'000)};
        REQUIRE(pool_units(units, {}, 0.05, 5'000'000, found).empty());
        REQUIRE(found.empty());
    }
    SECTION("Linked pairs pool as connected components; an unlinked pair in a chain does not split it") {
        // a-b and b-c are linked, a-c is not, d is linked to nothing it is near.
        const vector<PoolUnit> units{unit("a", 0), unit("b", 1'500'000), unit("c", 3'000'000),
                                     unit("d", 60'000'000)};
        const auto pools = pool_units(units,
                                      {{{0, 1}, 100}, {{1, 0}, 100}, {{1, 2}, 100}, {{2, 1}, 100},
                                       {{0, 3}, 100}, {{3, 0}, 100}},
                                      0.05, 5'000'000, found);
        REQUIRE(pools == vector<vector<size_t>>{{0, 1, 2}});
        REQUIRE(found.size() == 3);
        // Pairs come in order: (a, b), (a, d), (b, c).
        REQUIRE(found[1].a == 0);
        REQUIRE(found[1].b == 3);
        REQUIRE(found[1].why_not == "too far apart");
        REQUIRE(found[2].linked);
    }
    SECTION("The audit line gives both ways, the distance and the outcome") {
        const vector<PoolUnit> units{unit("a", 0), unit("b", 1'500'000)};
        pool_units(units, {{{0, 1}, 50}, {{1, 0}, 80}}, 0.05, 5'000'000, found);
        REQUIRE(pool_link_line(units, found[0])
                == "[vg call] assembly: pool links a (1000 reads) and b (1000 reads): 50 reads of b with a "
                   "secondary on a (0.050 of the smaller unit's reads), 80 the other way (0.080); distance "
                   "1000000 bp on chr: pooled");
    }
}
}
}
