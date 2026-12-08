/// \file assembly_proposer.cpp
///
/// Unit tests for the assembly proposer's selection signal and its test of a placed allele.

#include "../../src/unittest/catch.hpp"
#include "../assembly_proposer.hpp"
#include "../off_panel.hpp"
#include "../phase_table.hpp"
#include "../proposal_step.hpp"
#include "../read_phaser.hpp"
#include "../regenotype.hpp"
#include "support/staged_nested_sites.hpp"

#include <bdsg/hash_graph.hpp>
#include <bdsg/overlays/path_position_overlays.hpp>

#include <map>
#include <random>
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

TEST_CASE("An assembled site is joined to the sites around it as its guides were",
          "[assembly_proposer]") {
    // Site 7 has the reference and two assembled alleles: allele 1 built for strand 0 and allele
    // 2 for strand 1. Its guides were walked in phase set 5, where site 3 before it carried
    // allele 0 on strand 0 and site 9 after it allele 0 on strand 0. The passes after the commit
    // reversed both neighbours, and no read links them to site 7, so the phase joins its
    // alleles to the wrong ones on both sides.
    StagedSiteTable table;
    table.start(1);
    auto site = [](size_t key) {
        StagedSite made;
        made.record_key = key;
        made.alleles.walks.resize(3);
        return made;
    };
    StagedSite rebuilt = site(7);
    rebuilt.first_assembled_allele = 1;
    rebuilt.assembled_strands = {0, 1};
    rebuilt.guide_phase_set = 5;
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
    GuideFrame frame;
    frame.pairs[3] = GuideFrame::Pair{0, 1, 5};
    frame.pairs[9] = GuideFrame::Pair{0, 1, 5};

    ReadStrandTable strands;
    unordered_set<size_t>& read_flips = strands.flips();

    SECTION("both junctions take the guides' pairing, and the sites past them follow") {
        const GuideJunctions counts = set_guide_junctions(table, phases, frame, strands);
        REQUIRE(counts.set == 2);
        REQUIRE(counts.changed == 2);
        REQUIRE(counts.unusable == 0);
        // No contig votes, so both junctions keep the guides' frame.
        REQUIRE(counts.no_votes == 2);
        REQUIRE(counts.crossed == 0);
        // Each swap of a site is one more reversal of the phase the reads were collected in:
        // site 9 was swapped at both junctions.
        REQUIRE(read_flips == unordered_set<size_t>{7});
        const vector<LinkageCollector::PhaseCall>& out = phases.calls();
        // Strand 1 carries allele 0 at site 3, allele 1 at site 7 and allele 0 at site 9.
        REQUIRE(out[0].trav_first == 1);
        REQUIRE(out[1].trav_first == 2);
        REQUIRE(out[1].trav_second == 1);
        REQUIRE(out[2].trav_second == 0);
    }
    SECTION("a junction a read links across is left to the reads") {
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
        const GuideJunctions counts = set_guide_junctions(table, phases, frame, strands);
        REQUIRE(counts.left_to_reads == 1);
        REQUIRE(counts.set == 1);
        REQUIRE(counts.changed == 1);
        // The left junction swapped the site and all past it, and the right one stands.
        REQUIRE(phases.calls()[1].trav_first == 2);
        REQUIRE(phases.calls()[2].trav_first == 0);
    }
    SECTION("a neighbour that no longer calls the guides' allele passes to the next one out") {
        phases.calls()[0] = call(3, 100, 2, 1);
        frame.pairs[3] = GuideFrame::Pair{0, 2, 5};
        frame.pairs.erase(9);
        const GuideJunctions counts = set_guide_junctions(table, phases, frame, strands);
        REQUIRE(counts.set == 0);
        REQUIRE(counts.unusable == 2);
        REQUIRE(phases.calls()[1].trav_first == 1);
    }
}


TEST_CASE("The contigs decide which guide strand's flank an assembled allele continues",
          "[assembly_proposer]") {
    // Haplotypes A and B. The guides were walked with their right flanks exchanged: strand 0's
    // guide has A's left flank and B's right one. Each strand's allele is built from its
    // haplotype's contig, which carries that haplotype's flanks on both sides.
    std::mt19937 random(17);
    auto bases = [&](size_t length) {
        string out;
        for (size_t i = 0; i < length; ++i) {
            out.push_back("ACGT"[random() % 4]);
        }
        return out;
    };
    const string left_a = bases(300), left_b = bases(300), right_a = bases(300),
                 right_b = bases(300), site_a = bases(200), site_b = bases(200);
    array<optional<ScaffoldGuide>, 2> guides;
    guides[0] = ScaffoldGuide{left_a, site_a, right_b};
    guides[1] = ScaffoldGuide{left_b, site_b, right_a};
    auto built_from = [](const string& contig) {
        ScaffoldedAllele allele;
        allele.provenance.push_back(ScaffoldInterval{.from_contig = true, .source = contig + "+"});
        return allele;
    };
    array<optional<ScaffoldedAllele>, 2> alleles{built_from("hapA"), built_from("hapB")};

    StagedSiteTable table;
    table.start(1);
    auto site = [](size_t key) {
        StagedSite made;
        made.record_key = key;
        made.alleles.walks.resize(3);
        return made;
    };
    StagedSite rebuilt = site(7);
    rebuilt.first_assembled_allele = 1;
    rebuilt.assembled_strands = {0, 1};
    rebuilt.guide_phase_set = 5;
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
    // The phase is the guides' frame: allele 1, built for strand 0, sits with allele 0 at the
    // sites on both sides.
    PhaseTable phases;
    // Site 8, between the end bound and site 9, was not in the guides' phase set, so it cannot
    // set the junction, but it goes with the flank.
    phases.calls() = {call(3, 100, 0, 1), call(7, 200, 1, 2), call(8, 250, 0, 1),
                      call(9, 300, 0, 1), call(11, 400, 0, 1)};
    GuideFrame frame;
    for (const size_t key : {3, 9, 11}) {
        frame.pairs[key] = GuideFrame::Pair{0, 1, 5};
    }
    ReadStrandTable strands;
    unordered_set<size_t>& read_flips = strands.flips();
    read_flips = {11};

    SECTION("the right junction is crossed, and the sites past it are swapped") {
        const vector<ScaffoldContig> contigs{{"hapA", left_a + site_a + right_a, 0},
                                             {"hapB", left_b + site_b + right_b, 1}};
        const array<ScaffoldEndVotes, 2> ends = guide_end_votes(guides, contigs, alleles);
        REQUIRE(!ends[0].is_crossed());
        REQUIRE(ends[0].straight == 2 * (300 - 30));
        REQUIRE(ends[0].crossed == 0);
        REQUIRE(ends[1].is_crossed());
        REQUIRE(ends[1].straight == 0);
        REQUIRE(ends[1].crossed == 2 * (300 - 30));

        rebuilt.guide_ends = ends;
        table.add_top_level(site(3));
        table.add_top_level(std::move(rebuilt));
        table.add_top_level(site(8));
        table.add_top_level(site(9));
        table.add_top_level(site(11));
        const GuideJunctions counts = set_guide_junctions(table, phases, frame, strands);
        REQUIRE(counts.set == 2);
        REQUIRE(counts.changed == 1);
        REQUIRE(counts.crossed == 1);
        REQUIRE(counts.no_votes == 0);
        const vector<LinkageCollector::PhaseCall>& out = phases.calls();
        REQUIRE(out[0].trav_first == 0);
        REQUIRE(out[1].trav_first == 1);
        // Allele 1 continues guide strand 1's right flank, where allele 1 was, and the cut is
        // at the bound.
        REQUIRE(out[2].trav_first == 1);
        REQUIRE(out[3].trav_first == 1);
        REQUIRE(out[4].trav_first == 1);
        REQUIRE(read_flips == unordered_set<size_t>{8, 9});
    }
    SECTION("with no votes, both junctions keep the guides' frame") {
        // The contigs hold the site alone, so no flank 31-mer votes.
        const vector<ScaffoldContig> contigs{{"hapA", site_a, 0}, {"hapB", site_b, 1}};
        const array<ScaffoldEndVotes, 2> ends = guide_end_votes(guides, contigs, alleles);
        for (const ScaffoldEndVotes& votes : ends) {
            REQUIRE(votes.straight == 0);
            REQUIRE(votes.crossed == 0);
            REQUIRE(!votes.is_crossed());
        }
        rebuilt.guide_ends = ends;
        table.add_top_level(site(3));
        table.add_top_level(std::move(rebuilt));
        table.add_top_level(site(8));
        table.add_top_level(site(9));
        table.add_top_level(site(11));
        const GuideJunctions counts = set_guide_junctions(table, phases, frame, strands);
        REQUIRE(counts.set == 2);
        REQUIRE(counts.changed == 0);
        REQUIRE(counts.no_votes == 2);
        REQUIRE(phases.calls()[3].trav_first == 0);
        REQUIRE(read_flips == unordered_set<size_t>{11});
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

}
}

