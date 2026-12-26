/// \file off_panel_indels.cpp
///
/// Unit tests for off-panel indel detection: a read's indels along its walk, stitched across nodes
/// and left-aligned, the classes a read falls into for one indel, the key an indel is counted
/// under, which does not depend on where the aligner put it or on which window counts it, and the
/// classes a read falls into for an indel of 50 bases or more, which is matched loosely, and the
/// call bar's fragment floors, which the sample's coverage can lower.

#include <algorithm>
#include <string>
#include <tuple>
#include <vector>

#include <bdsg/hash_graph.hpp>

#include "../../src/unittest/catch.hpp"
#include "../../src/alignment.hpp"
#include "../limit_counts.hpp"
#include "../off_panel.hpp"
#include "../walk_alignment.hpp"
#include "../site_values.hpp"

namespace vg {
namespace unittest {

using namespace std;

/// CGTCAAA AAGTCCG TTGCA: a run of five A from the last three bases of node 1 into node 2, with
/// the C before it at node 1 offset 3 and the G after it at node 2 offset 2.
static void make_run_graph(bdsg::HashGraph& graph) {
    handle_t h1 = graph.create_handle("CGTCAAA", 1);
    handle_t h2 = graph.create_handle("AAGTCCG", 2);
    handle_t h3 = graph.create_handle("TTGCA", 3);
    graph.create_edge(h1, h2);
    graph.create_edge(h2, h3);
}

/// An edit: from length, to length, and the read's bases where they differ.
using EditSpec = tuple<int, int, string>;

/// A read along nodes 1, 2 and 3 forward, each from offset 0, with the given edits on each.
static Alignment run_read(const string& name, const vector<vector<EditSpec>>& per_node) {
    Alignment aln;
    aln.set_name(name);
    aln.set_mapping_quality(60);
    const string walk = "CGTCAAAAAGTCCGTTGCA";
    string sequence;
    size_t walk_pos = 0;
    for (size_t n = 0; n < per_node.size(); ++n) {
        Mapping* m = aln.mutable_path()->add_mapping();
        m->mutable_position()->set_node_id(n + 1);
        m->mutable_position()->set_offset(0);
        for (const EditSpec& spec : per_node[n]) {
            Edit* e = m->add_edit();
            e->set_from_length(get<0>(spec));
            e->set_to_length(get<1>(spec));
            e->set_sequence(get<2>(spec));
            if (get<0>(spec) == get<1>(spec) && get<2>(spec).empty()) {
                sequence += walk.substr(walk_pos, get<0>(spec));
            } else {
                sequence += get<2>(spec);
            }
            walk_pos += get<0>(spec);
        }
    }
    aln.set_sequence(sequence);
    return aln;
}

static WalkAlignment along_walk(const Alignment& aln) {
    vector<const Mapping*> mappings;
    vector<int64_t> starts{0, 7, 14};
    for (const Mapping& m : aln.path().mapping()) {
        mappings.push_back(&m);
    }
    return walk_alignment(mappings, starts, 0, aln.sequence());
}

static const string WALK = "CGTCAAAAAGTCCGTTGCA";
static char walk_base(int64_t x) {
    return WALK[x];
}

TEST_CASE("A read's deletion split across two nodes is one indel", "[off_panel]") {
    // The last A of node 1 and the first of node 2.
    const Alignment aln = run_read("r", {{{6, 6, ""}, {1, 0, ""}}, {{1, 0, ""}, {6, 6, ""}},
                                         {{5, 5, ""}}});
    const WalkAlignment walked = along_walk(aln);
    REQUIRE(walked.indels.size() == 1);
    REQUIRE(walked.indels[0].at == 6);
    REQUIRE(walked.indels[0].deleted == 2);
    REQUIRE(walked.begin == 0);
    REQUIRE(walked.end == 19);
}

TEST_CASE("A clip is not an insertion", "[off_panel]") {
    const Alignment aln = run_read("r", {{{0, 2, "TT"}, {7, 7, ""}}, {{7, 7, ""}},
                                         {{5, 5, ""}, {0, 3, "GGG"}}});
    REQUIRE(along_walk(aln).indels.empty());
}

TEST_CASE("Indels are left-aligned to the start of their repeat tract", "[off_panel]") {
    SECTION("a deletion in the run moves to its first A, across the node boundary") {
        const Alignment aln = run_read("r", {{{7, 7, ""}}, {{1, 1, ""}, {1, 0, ""}, {5, 5, ""}},
                                             {{5, 5, ""}}});
        WalkAlignment walked = along_walk(aln);
        REQUIRE(walked.indels.size() == 1);
        REQUIRE(walked.indels[0].at == 8);
        left_align(walked, walk_base);
        REQUIRE(walked.indels[0].at == 4);
        REQUIRE(tract_end(walked.indels[0], 19, walk_base) == 9);
    }
    SECTION("an insertion of an A at the end of the run moves to its start") {
        WalkIndel ins;
        ins.at = 9;
        ins.inserted = "A";
        left_align(ins, 1, walk_base);
        REQUIRE(ins.at == 4);
        REQUIRE(ins.inserted == "A");
        REQUIRE(tract_end(ins, 19, walk_base) == 9);
    }
    SECTION("an indel never moves past the read's first base or an earlier indel") {
        WalkIndel del;
        del.at = 8;
        del.deleted = 1;
        left_align(del, 6, walk_base);
        REQUIRE(del.at == 6);
    }
}

TEST_CASE("A read is REF, ALT or other for an indel only if it covers its tract", "[off_panel]") {
    WalkIndel indel;
    indel.at = 4;
    indel.deleted = 1;
    const int64_t after = 9;
    auto observe = [&](const Alignment& aln) {
        WalkAlignment walked = along_walk(aln);
        left_align(walked, walk_base);
        return observe_indel(walked, indel, after);
    };
    SECTION("no indel across the tract is REF") {
        REQUIRE(observe(run_read("r", {{{7, 7, ""}}, {{7, 7, ""}}, {{5, 5, ""}}}))
                == IndelObservation::REF);
    }
    SECTION("the same deletion, wherever the aligner put it, is ALT") {
        REQUIRE(observe(run_read("r", {{{4, 4, ""}, {1, 0, ""}, {2, 2, ""}}, {{7, 7, ""}},
                                       {{5, 5, ""}}}))
                == IndelObservation::ALT);
        REQUIRE(observe(run_read("r", {{{7, 7, ""}}, {{1, 1, ""}, {1, 0, ""}, {5, 5, ""}},
                                       {{5, 5, ""}}}))
                == IndelObservation::ALT);
    }
    SECTION("a deletion of two A is other") {
        REQUIRE(observe(run_read("r", {{{5, 5, ""}, {2, 0, ""}}, {{7, 7, ""}}, {{5, 5, ""}}}))
                == IndelObservation::OTHER);
    }
    SECTION("a read ending inside the run says nothing") {
        Alignment aln = run_read("r", {{{7, 7, ""}}, {{1, 1, ""}}});
        REQUIRE(observe(aln) == IndelObservation::NONE);
    }
}

TEST_CASE("An indel is counted under its left-aligned anchor, whichever window counts it",
          "[off_panel]") {
    bdsg::HashGraph graph;
    make_run_graph(graph);
    vector<Alignment> reads;
    // Three fragments delete one A, each placed differently, one on the other strand.
    reads.push_back(run_read("a", {{{7, 7, ""}}, {{1, 1, ""}, {1, 0, ""}, {5, 5, ""}},
                                   {{5, 5, ""}}}));
    reads.push_back(run_read("b", {{{4, 4, ""}, {1, 0, ""}, {2, 2, ""}}, {{7, 7, ""}},
                                   {{5, 5, ""}}}));
    reads.push_back(reverse_complement_alignment(
        run_read("c", {{{6, 6, ""}, {1, 0, ""}}, {{7, 7, ""}}, {{5, 5, ""}}}),
        [&](nid_t id) { return (int64_t)graph.get_length(graph.get_handle(id)); }));
    // One fragment reads the REF and one deletes two A.
    reads.push_back(run_read("d", {{{7, 7, ""}}, {{7, 7, ""}}, {{5, 5, ""}}}));
    reads.push_back(run_read("e", {{{5, 5, ""}, {2, 0, ""}}, {{7, 7, ""}}, {{5, 5, ""}}}));
    auto each_read = [&](const function<void(const Alignment&)>& visit) {
        for (const Alignment& aln : reads) {
            visit(aln);
        }
    };
    EditCountParams params;
    params.min_fraction = 0.0;

    auto count_on = [&](const vector<nid_t>& owned) {
        return count_edits(graph, each_read,
                           [&](nid_t id) {
                               return std::find(owned.begin(), owned.end(), id) != owned.end();
                           },
                           params);
    };

    SECTION("the deletion is one candidate, anchored on the C before the run") {
        const vector<EditCandidate> found = count_on({1, 2, 3});
        REQUIRE(found.size() == 1);
        const EditCandidate& c = found.front();
        REQUIRE(c.node == 1);
        REQUIRE(c.offset == 3);
        REQUIRE(c.kind == 'D');
        REQUIRE(c.sequence == "A");
        REQUIRE(c.ref == 'C');
        REQUIRE(c.walk == vector<nid_t>{1, 2});
        REQUIRE(c.span == 6);
        REQUIRE(c.homopolymer == 5);
        REQUIRE(c.alt_fragments == 3);
        REQUIRE(c.ref_fragments == 1);
        REQUIRE(c.other_fragments == 1);
    }
    SECTION("the window holding the anchor counts every placement; the next counts none") {
        // Two of the three reads put the deletion on node 2, which the second window owns.
        const vector<EditCandidate> first = count_on({1});
        const vector<EditCandidate> second = count_on({2, 3});
        REQUIRE(first.size() == 1);
        REQUIRE(first.front().alt_fragments == 3);
        REQUIRE(second.empty());
    }
    SECTION("its edit site deletes the first A of the run, inside node 1") {
        const EditCandidate c = count_on({1, 2, 3}).front();
        const EditSite site = edit_site(graph, {graph.get_handle(1), graph.get_handle(2)},
                                        c.offset, c.offset + 1, c.sequence.size(), {""});
        REQUIRE(graph.get_id(site.alleles.walks.front().front()) == 1);
        REQUIRE(graph.get_id(site.alleles.walks.front().back()) == 2);
        REQUIRE(site.alleles.walks[0] == site.alleles.walks[1]);
        REQUIRE(site.alleles.step_sequences(graph, 1) == StepSequences{"CGTCAA", "AAGTCCG"});
        REQUIRE(site.alleles.sequence(graph, 1)
                == "CGTCAAAAGTCCG");
    }
}

TEST_CASE("The floors of off-panel counting are counted where they set evidence aside",
          "[off_panel][limits]") {
    bdsg::HashGraph graph;
    make_run_graph(graph);
    // The reads of the test above: three fragments delete one A, one reads the REF, and one
    // deletes two A.
    vector<Alignment> reads;
    reads.push_back(run_read("a", {{{7, 7, ""}}, {{1, 1, ""}, {1, 0, ""}, {5, 5, ""}},
                                   {{5, 5, ""}}}));
    reads.push_back(run_read("b", {{{4, 4, ""}, {1, 0, ""}, {2, 2, ""}}, {{7, 7, ""}},
                                   {{5, 5, ""}}}));
    reads.push_back(run_read("c", {{{6, 6, ""}, {1, 0, ""}}, {{7, 7, ""}}, {{5, 5, ""}}}));
    reads.push_back(run_read("d", {{{7, 7, ""}}, {{7, 7, ""}}, {{5, 5, ""}}}));
    reads.push_back(run_read("e", {{{5, 5, ""}, {2, 0, ""}}, {{7, 7, ""}}, {{5, 5, ""}}}));
    auto count = [&](const vector<Alignment>& counted, const EditCountParams& params) {
        clear_limit_counts();
        return count_edits(
            graph,
            [&](const function<void(const Alignment&)>& visit) {
                for (const Alignment& aln : counted) {
                    visit(aln);
                }
            },
            [](nid_t) { return true; }, params);
    };
    EditCountParams params;
    params.min_fraction = 0.0;

    SECTION("reads below the mapping quality floor") {
        params.min_mapq = 61;
        REQUIRE(count(reads, params).empty());
        const LimitCount below = limit_count(Limit::offpanel_mapq);
        REQUIRE(below.times == reads.size());
        REQUIRE(below.largest == 60);
        REQUIRE(below.limit == 61);
    }
    SECTION("a read below the mapping quality floor is counted only where its start is owned") {
        params.min_mapq = 61;
        const nid_t start = reads[0].path().mapping(0).position().node_id();
        clear_limit_counts();
        count_edits(
            graph,
            [&](const function<void(const Alignment&)>& visit) {
                for (const Alignment& aln : reads) {
                    visit(aln);
                }
            },
            [&](nid_t id) { return id != start; }, params);
        const size_t elsewhere = std::ranges::count_if(reads, [&](const Alignment& aln) {
            return aln.path().mapping(0).position().node_id() != start;
        });
        REQUIRE(elsewhere < reads.size());
        REQUIRE(limit_count(Limit::offpanel_mapq).times == elsewhere);
    }
    SECTION("bases below the quality floor") {
        vector<Alignment> with_quality = reads;
        with_quality[3].set_quality(string(with_quality[3].sequence().size(), (char)10));
        count(with_quality, params);
        const LimitCount low = limit_count(Limit::offpanel_base_quality);
        REQUIRE(low.times == 1);
        REQUIRE(low.amount == with_quality[3].sequence().size());
        REQUIRE(limit_count(Limit::offpanel_mapq).times == 0);
        // The other four carry no qualities, so the floor cannot test them.
        REQUIRE(limit_count(Limit::offpanel_no_base_quality).times == reads.size() - 1);
    }
    SECTION("an indel longer than the longest counted") {
        params.max_indel_length = 1;
        count(reads, params);
        const LimitCount longer = limit_count(Limit::offpanel_indel_length);
        REQUIRE(longer.times == 1);
        REQUIRE(longer.largest == 2);
        REQUIRE(longer.limit == 1);
    }
    SECTION("a candidate below the share floor") {
        params.min_fraction = 0.9;
        REQUIRE(count(reads, params).empty());
        // Three of five fragments carry the deletion of one A.
        const LimitCount share = limit_count(Limit::offpanel_share);
        REQUIRE(share.times == 1);
        REQUIRE(share.largest == 600);
        REQUIRE(share.limit == 900);
    }
    SECTION("substitutions carried by too few fragments") {
        // Four fragments change the T at node 2 offset 3: three to G, which makes the position
        // recur, and one to C, which is too few.
        vector<Alignment> changed;
        for (const string& alt : {"G", "G", "G", "C"}) {
            changed.push_back(run_read("s" + std::to_string(changed.size()),
                                       {{{7, 7, ""}}, {{3, 3, ""}, {1, 1, alt}, {3, 3, ""}},
                                        {{5, 5, ""}}}));
        }
        REQUIRE(count(changed, params).size() == 1);
        const LimitCount few = limit_count(Limit::offpanel_fragments);
        REQUIRE(few.times == 1);
        REQUIRE(few.largest == 1);
        REQUIRE(few.limit == 3);
    }
}

TEST_CASE("A large deletion's reads fall into their classes", "[off_panel]") {
    WalkIndel deletion;
    deletion.at = 100;
    deletion.deleted = 60;
    const int64_t after = 160;
    LargeIndelParams params;
    auto alignment = [](int64_t begin, int64_t end, vector<WalkIndel> indels, size_t clip_begin,
                        size_t clip_end) {
        WalkAlignment aln;
        aln.begin = begin;
        aln.end = end;
        aln.indels = std::move(indels);
        aln.clip_begin = clip_begin;
        aln.clip_end = clip_end;
        return aln;
    };
    WalkIndel shifted;
    shifted.at = 104;
    shifted.deleted = 55;
    int clip = 0;
    WalkAlignment aln = alignment(0, 300, {shifted}, 0, 0);
    REQUIRE(observe_large_indel(aln, deletion, after, params, aln.begin, aln.end, &clip)
            == IndelObservation::ALT);
    REQUIRE(clip == 0);
    aln = alignment(20, 101, {}, 0, 40);
    REQUIRE(observe_large_indel(aln, deletion, after, params, aln.begin, aln.end, &clip)
            == IndelObservation::ALT);
    REQUIRE(clip == 1);
    aln = alignment(158, 300, {}, 40, 0);
    REQUIRE(observe_large_indel(aln, deletion, after, params, aln.begin, aln.end, &clip)
            == IndelObservation::ALT);
    REQUIRE(clip == 2);
    aln = alignment(50, 140, {}, 0, 0);
    REQUIRE(observe_large_indel(aln, deletion, after, params, aln.begin, aln.end)
            == IndelObservation::REF);
    // Past the walk's start, where the read carries on.
    aln = alignment(0, 140, {}, 0, 0);
    REQUIRE(observe_large_indel(aln, deletion, after, params, -1000, aln.end)
            == IndelObservation::REF);
    aln = alignment(95, 110, {}, 0, 0);
    REQUIRE(observe_large_indel(aln, deletion, after, params, aln.begin, aln.end)
            == IndelObservation::NONE);
    WalkIndel other;
    other.at = 110;
    other.deleted = 25;
    aln = alignment(0, 300, {other}, 0, 0);
    REQUIRE(observe_large_indel(aln, deletion, after, params, aln.begin, aln.end)
            == IndelObservation::OTHER);
}

TEST_CASE("The sample's coverage lowers the call bar's fragment floors to what its reads can give",
          "[off_panel]") {
    EditCallBar fixed;
    // A substitution and an indel each on 3 of 6 fragments: a heterozygous ALT at about 6x.
    EditCandidate substitution;
    substitution.kind = 'S';
    substitution.alt_fragments = 3;
    substitution.ref_fragments = 3;
    EditCandidate indel = substitution;
    indel.kind = 'D';
    const size_t candidate_floor = EditCountParams().min_fragments;

    SECTION("At low coverage the scaled floor admits what the fixed floor refuses") {
        REQUIRE(!fixed.admits(substitution));
        REQUIRE(!fixed.admits(indel));
        EditCallBar scaled = fixed;
        scaled.scale_to_coverage(10, candidate_floor);
        REQUIRE(scaled.min_alt_fragments == 3);
        REQUIRE(scaled.indel_min_alt_fragments == 3);
        REQUIRE(scaled.admits(substitution));
        REQUIRE(scaled.admits(indel));
    }

    SECTION("The floor rounds F x X up, and never drops below the candidate floor") {
        EditCallBar scaled = fixed;
        scaled.scale_to_coverage(15, candidate_floor);
        REQUIRE(scaled.min_alt_fragments == 4);
        scaled = fixed;
        scaled.scale_to_coverage(5, candidate_floor);
        REQUIRE(scaled.min_alt_fragments == candidate_floor);
    }

    SECTION("Each bar is scaled with its own K and F") {
        EditCallBar bar = fixed;
        bar.indel_min_alt_fragments = 9;
        bar.indel_min_fraction = 0.5;
        bar.scale_to_coverage(16, candidate_floor);
        REQUIRE(bar.min_alt_fragments == 4);
        REQUIRE(bar.indel_min_alt_fragments == 8);
        REQUIRE(bar.min_fraction == fixed.min_fraction);
        REQUIRE(bar.indel_min_fraction == 0.5);
    }

    SECTION("At high coverage the bar is unchanged") {
        for (double coverage : {30.0, 43.0, 100.0}) {
            EditCallBar scaled = fixed;
            scaled.scale_to_coverage(coverage, candidate_floor);
            REQUIRE(scaled.min_alt_fragments == fixed.min_alt_fragments);
            REQUIRE(scaled.indel_min_alt_fragments == fixed.indel_min_alt_fragments);
            REQUIRE(!scaled.admits(substitution));
        }
    }
}

}
}
