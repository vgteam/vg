/// \file allele_sequences.cpp
///
/// Unit tests for alleles that their walks do not spell: an allele given as a walk plus the
/// sequence of each of its steps. It is spelled by those sequences, and no panel haplotype carries
/// it, even where its walk is another allele's.

#include <string>
#include <vector>

#include <bdsg/hash_graph.hpp>
#include <gbwt/dynamic_gbwt.h>

#include "../../src/unittest/catch.hpp"
#include "../linkage_model.hpp"
#include "../panel_lookup.hpp"
#include "../site_values.hpp"

namespace vg {
namespace unittest {

using namespace std;

/// A SNP between nodes 1 and 4: node 2 (T) or node 3 (G).
static void make_snp_graph(bdsg::HashGraph& graph) {
    handle_t h1 = graph.create_handle("AAAA", 1);
    handle_t h2 = graph.create_handle("T", 2);
    handle_t h3 = graph.create_handle("G", 3);
    handle_t h4 = graph.create_handle("CCCC", 4);
    graph.create_edge(h1, h2);
    graph.create_edge(h1, h3);
    graph.create_edge(h2, h4);
    graph.create_edge(h3, h4);
}

/// A walk over the given node IDs, each read forward.
static Traversal forward_walk(const HandleGraph& graph, const vector<nid_t>& ids) {
    Traversal walk;
    for (nid_t id : ids) {
        walk.push_back(graph.get_handle(id));
    }
    return walk;
}

TEST_CASE("An allele is spelled by its step sequences where it has them, and by its walk otherwise",
          "[allele_sequences]") {
    bdsg::HashGraph graph;
    make_snp_graph(graph);
    const Traversal ref = forward_walk(graph, {1, 2, 4});
    // The SNP's G on the reference's walk, rather than through node 3.
    const AlleleSequences sequences{{}, {"AAAA", "G", "CCCC"}};

    SECTION("an allele with no step sequences is spelled by its walk") {
        REQUIRE(own_sequences(&sequences, 0) == nullptr);
        REQUIRE(allele_sequence(graph, ref, own_sequences(&sequences, 0)) == "AAAATCCCC");
    }
    SECTION("an allele with step sequences is spelled by them, though its walk is the reference's") {
        REQUIRE(own_sequences(&sequences, 1) != nullptr);
        REQUIRE(allele_sequence(graph, ref, own_sequences(&sequences, 1)) == "AAAAGCCCC");
        // As the graph's own SNP allele is.
        REQUIRE(allele_sequence(graph, forward_walk(graph, {1, 3, 4}), nullptr) == "AAAAGCCCC");
    }
    SECTION("a walk read backward is spelled backward") {
        const Traversal backward{graph.get_handle(4, true), graph.get_handle(2, true),
                                 graph.get_handle(1, true)};
        REQUIRE(allele_sequence(graph, backward, nullptr) == "GGGGATTTT");
    }
    SECTION("no sequences, or an index past them, means the walk spells the allele") {
        REQUIRE(own_sequences(nullptr, 1) == nullptr);
        REQUIRE(own_sequences(&sequences, 2) == nullptr);
        const AlleleSequences none;
        REQUIRE(own_sequences(&none, 0) == nullptr);
    }
}

TEST_CASE("No panel haplotype carries an allele with step sequences, whatever its walk",
          "[allele_sequences]") {
    bdsg::HashGraph graph;
    make_snp_graph(graph);
    // Haplotype 0 takes node 2 and haplotype 1 node 3, each stored in both orientations, so that
    // GBWT sequences 0 and 1 are haplotype 0 and sequences 2 and 3 haplotype 1.
    gbwt::vector_type text;
    for (const vector<nid_t>& path : vector<vector<nid_t>>{{1, 2, 4}, {1, 3, 4}}) {
        for (nid_t id : path) {
            text.push_back(gbwt::Node::encode(id, false));
        }
        text.push_back(gbwt::ENDMARKER);
        for (auto it = path.rbegin(); it != path.rend(); ++it) {
            text.push_back(gbwt::Node::encode(*it, true));
        }
        text.push_back(gbwt::ENDMARKER);
    }
    gbwt::DynamicGBWT dynamic_gbwt;
    dynamic_gbwt.insert(text, true);
    const gbwt::GBWT index(dynamic_gbwt);
    const vector<size_t> haplotype_of_sequence{0, 0, 1, 1};
    const PanelLookup lookup(&graph, &index, &haplotype_of_sequence, 2);

    // The reference, the graph's SNP allele, and the SNP's G again on the reference's walk.
    const vector<Traversal> travs{forward_walk(graph, {1, 2, 4}), forward_walk(graph, {1, 3, 4}),
                                  forward_walk(graph, {1, 2, 4})};

    SECTION("without changes, a haplotype carries whichever allele follows its walk") {
        // Haplotype 0 follows the walk of alleles 0 and 2, and the later one wins.
        REQUIRE(lookup.alleles(CandidateAlleles{travs, 0, {}}) == vector<int>({2, 1}));
    }
    SECTION("an allele that changes its walk's sequences is carried by none") {
        const vector<vector<AlleleEdit>> edits{{}, {}, {AlleleEdit{1, 0, 1, "G"}}};
        REQUIRE(lookup.alleles(CandidateAlleles{travs, 0, edits}) == vector<int>({0, 1}));
    }
    SECTION("an assembled allele is carried by the haplotypes of its walk, which join its site") {
        const vector<vector<AlleleEdit>> edits{{}, {}, {AlleleEdit{1, 0, 1, "G"}}};
        const vector<int> row = lookup.alleles(CandidateAlleles{
            travs, 0, edits, {nullptr, nullptr, std::make_shared<RealignedReads>()}});
        REQUIRE(row == vector<int>({2, 1}));
        // Hets on either side, the right one far away, and between them the site called with
        // the assembled allele and haplotype 1's: the strand that carries the assembled allele
        // copies haplotype 0 across the site, as it does at the hets on both sides.
        auto site = [](size_t position, size_t alleles, size_t i, size_t j, vector<int> haps) {
            LinkageModel::Site s;
            s.position = position;
            s.num_alleles = alleles;
            s.genotype_ln_likelihood.assign(alleles * (alleles + 1) / 2, -20.0);
            s.genotype_ln_likelihood[LinkageModel::genotype_index(i, j)] = 0.0;
            s.haplotype_allele = std::move(haps);
            return s;
        };
        const vector<LinkageModel::Site> sites{site(1000, 2, 0, 1, {0, 1}),
                                               site(1100, 3, 1, 2, row),
                                               site(900000, 2, 0, 1, {0, 1})};
        LinkageModel::Params params;
        params.freq_prior = 0.0;
        params.weight = 2.0;
        const vector<LinkageModel::Phase> phased = LinkageModel(params).phasing(
            sites, {LinkageModel::genotype_index(0, 1), LinkageModel::genotype_index(1, 2),
                    LinkageModel::genotype_index(0, 1)});
        REQUIRE(phased.size() == 3);
        for (const LinkageModel::Phase& at : phased) {
            REQUIRE(at.first == phased[0].first);
            REQUIRE(at.second == phased[0].second);
        }
        REQUIRE(row[phased[1].first] == (sites[0].haplotype_allele[phased[0].first] == 0 ? 2 : 1));
    }
}

TEST_CASE("An allele's changes are made to its steps, several to one step",
          "[allele_sequences]") {
    bdsg::HashGraph graph;
    make_snp_graph(graph);
    const Traversal ref = forward_walk(graph, {1, 2, 4});
    // AAAA T CCCC. Allele 1 inserts GG after the second base of node 1 and deletes the last base of
    // node 1; it also changes the T of node 2 to G, and deletes the first two bases of node 4.
    const CandidateAlleles alleles{
        {ref, ref},
        0,
        {{},
         {AlleleEdit{0, 2, 0, "GG"}, AlleleEdit{0, 3, 1, ""}, AlleleEdit{1, 0, 1, "G"},
          AlleleEdit{2, 0, 2, ""}}}};

    REQUIRE(alleles.spelled_by_walk(0));
    REQUIRE_FALSE(alleles.spelled_by_walk(1));
    REQUIRE(alleles.step_sequences(graph, 0).empty());
    REQUIRE(alleles.step_sequences(graph, 1) == StepSequences{"AAGGA", "G", "CC"});
    REQUIRE(alleles.sequence(graph, 0) == "AAAATCCCC");
    REQUIRE(alleles.sequence(graph, 1) == "AAGGAGCC");
    REQUIRE(alleles.all_step_sequences(graph) == AlleleSequences{{}, {"AAGGA", "G", "CC"}});
    // An allele past the end of the changes is spelled by its walk.
    REQUIRE(alleles.spelled_by_walk(5));
}

TEST_CASE("An allele's changes spell the same steps in any order", "[allele_sequences]") {
    bdsg::HashGraph graph;
    make_snp_graph(graph);
    const Traversal ref = forward_walk(graph, {1, 2, 4});
    // On node 1, AAAA, an insertion of GG at offset 2, where another change replaces the A there
    // with T. The insertion goes first. Then the last base of node 4, CCCC, is deleted.
    vector<AlleleEdit> changes{AlleleEdit{0, 2, 0, "GG"}, AlleleEdit{0, 2, 1, "T"},
                               AlleleEdit{2, 3, 1, ""}};
    std::ranges::sort(changes, [](const AlleleEdit& a, const AlleleEdit& b) {
        return std::tie(a.step, a.at, a.removed) < std::tie(b.step, b.at, b.removed);
    });
    do {
        const CandidateAlleles alleles{{ref, ref}, 0, {{}, changes}};
        REQUIRE(alleles.step_sequences(graph, 1) == StepSequences{"AAGGTA", "T", "CCC"});
    } while (std::ranges::next_permutation(changes, [](const AlleleEdit& a, const AlleleEdit& b) {
                 return std::tie(a.step, a.at, a.removed) < std::tie(b.step, b.at, b.removed);
             }).found);
}

TEST_CASE("An edit site changes one base inside a node, read either way along the node",
          "[allele_sequences][off_panel]") {
    bdsg::HashGraph graph;
    make_snp_graph(graph);
    const handle_t node = graph.get_handle(1);   // AAAA

    SECTION("Read forward, the ALT replaces the base at the forward offset") {
        EditSite site = edit_site(graph, {node}, 1, 1, 1, {"G"});
        REQUIRE(site.start_offset == 1);
        REQUIRE(site.alleles.walks.size() == 2);
        REQUIRE(site.alleles.spelled_by_walk(0));
        REQUIRE(site.alleles.sequence(graph, 0)
                == "AAAA");
        REQUIRE(site.alleles.sequence(graph, 1)
                == "AGAA");
    }

    SECTION("Read backward, the ALT is complemented and the offset counted from the other end") {
        EditSite site = edit_site(graph, {graph.flip(node)}, 1, 2, 1, {"C"});
        REQUIRE(site.alleles.sequence(graph, 0)
                == "TTTT");
        REQUIRE(site.alleles.sequence(graph, 1)
                == "TTCT");
        REQUIRE(site.start_offset == 2);
    }

    SECTION("Its ID has no underscore and names the node, offset and ALT") {
        REQUIRE(edit_site_id(12, 3, 'S', "T") == "op12.3.ST");
    }
}

TEST_CASE("An edit site's ALTs replace bases across its steps", "[allele_sequences][off_panel]") {
    bdsg::HashGraph graph;
    const handle_t h1 = graph.create_handle("CGTCAAA", 1);
    const handle_t h2 = graph.create_handle("AAGTCCG", 2);
    graph.create_edge(h1, h2);
    auto spelled = [&](const EditSite& site, size_t allele) {
        return site.alleles.sequence(graph, allele);
    };

    SECTION("an ALT of the replaced length is written in place, and several ALTs are alleles") {
        const EditSite site = edit_site(graph, {h1}, 2, 2, 2, {"AG", "TT"});
        REQUIRE(site.alleles.walks.size() == 3);
        REQUIRE(spelled(site, 1) == "CGAGAAA");
        REQUIRE(spelled(site, 2) == "CGTTAAA");
    }
    SECTION("a complex ALT goes in the step holding its first replaced base, cut from the others") {
        const EditSite site = edit_site(graph, {h1, h2}, 5, 5, 3, {"T"});
        REQUIRE(site.alleles.step_sequences(graph, 1) == StepSequences{"CGTCAT", "AGTCCG"});
        REQUIRE(spelled(site, 0) == "CGTCAAAAAGTCCG");
    }
    SECTION("an insertion at a step's end goes in that step") {
        const EditSite site = edit_site(graph, {h1, h2}, 6, 7, 0, {"GG"});
        REQUIRE(site.alleles.step_sequences(graph, 1) == StepSequences{"CGTCAAAGG", "AAGTCCG"});
    }
}

}
}
