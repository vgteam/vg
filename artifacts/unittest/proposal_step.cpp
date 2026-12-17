/// \file proposal_step.cpp
///
/// Unit tests for ProposalStep's dispatch of the staged sites to the proposers.

#include "../../src/unittest/catch.hpp"
#include "../../src/integrated_snarl_finder.hpp"
#include "../allele_splicer.hpp"
#include "../assembly_proposer.hpp"
#include "../edit_snarl_decomposition_overlay.hpp"
#include "../phase_table.hpp"
#include "../proposal_step.hpp"
#include "../read_consensus_step.hpp"
#include "../staged_site.hpp"
#include "../vcf_record.hpp"
#include "support/decomposition_pair.hpp"
#include "support/nested_graph.hpp"

#include <bdsg/hash_graph.hpp>
#include <bdsg/overlays/path_position_overlays.hpp>

#include <optional>
#include <string>
#include <utility>
#include <vector>

namespace vg {
namespace unittest {

using namespace vg::multipass;

namespace {

/// A site to stage: its ID, the snarl it is staged at, and whether it is nested.
struct SiteSpec {
    string id;
    nid_t start;
    nid_t end;
    bool nested;
};

/**
 * A chain of the sites 1 to 4, 4 to 7, 7 to 12 and 12 to 18, the third holding the chain of the
 * sites 8 to 11 and 11 to 15 beside the edge from 7 to 12, and a second chain, running from node
 * 26 through nodes 19 and 24 to node 20, with what dispatch reads of them.
 *
 * The nested sites have lower node IDs than the top-level site 12 to 18, so the order of the
 * nested and the top-level sites is not that of their node IDs. A second site, "twin", is staged
 * at the snarl 1 to 4, as a site filed again in place of another is, so two sites have the same
 * boundary nodes. The sites 26 to 19 and 19 to 24 share their lower node, and the sites 26 to 19
 * and 24 to 20 come in one order by their lower nodes and the other by their higher ones.
 */
struct DispatchSites {
    bdsg::HashGraph graph;
    unique_ptr<bdsg::PositionOverlay> positioned;
    unique_ptr<IntegratedSnarlFinder> finder;
    unique_ptr<DecompositionPair> pair;
    unique_ptr<EditSnarlDecompositionOverlay> overlay;
    PhaseTable phases;
    StagedSiteTable table;

    const vector<SiteSpec> specs{{">1>4", 1, 4, false},    {">4>7", 4, 7, false},
                                 {">7>12", 7, 12, false},  {">12>18", 12, 18, false},
                                 {">8>11", 8, 11, true},   {">11>15", 11, 15, true},
                                 {"twin", 1, 4, false},    {">26>19", 26, 19, false},
                                 {">19>24", 19, 24, false}, {">24>20", 24, 20, false}};

    /// Give every site a phase but the site with ID `unphased`, where there is one.
    explicit DispatchSites(const optional<string>& unphased = std::nullopt) {
        for (nid_t id = 1; id <= 28; ++id) {
            graph.create_handle("ACGT", id);
        }
        for (const auto& [from, to] : vector<std::pair<nid_t, nid_t>>{
                 {1, 2}, {1, 3}, {2, 4}, {3, 4}, {4, 5}, {4, 6}, {5, 7}, {6, 7}, {7, 8}, {7, 12},
                 {8, 9}, {8, 10}, {9, 11}, {10, 11}, {11, 13}, {11, 14}, {13, 15}, {14, 15},
                 {15, 12}, {12, 16}, {12, 17}, {16, 18}, {17, 18},
                 {26, 27}, {26, 28}, {27, 19}, {28, 19}, {19, 21}, {19, 22}, {21, 24}, {22, 24},
                 {24, 23}, {24, 25}, {23, 20}, {25, 20}}) {
            graph.create_edge(graph.get_handle(from), graph.get_handle(to));
        }
        const path_handle_t ref = graph.create_path_handle("ref");
        for (nid_t id : {1, 2, 4, 5, 7, 8, 9, 11, 13, 15, 12, 16, 18}) {
            graph.append_step(ref, graph.get_handle(id));
        }
        positioned = make_unique<bdsg::PositionOverlay>(&graph);
        finder = make_unique<IntegratedSnarlFinder>(graph);
        pair = make_unique<DecompositionPair>(graph, *finder);
        overlay = make_unique<EditSnarlDecompositionOverlay>(pair->distance_index, graph);
        for (const SiteSpec& spec : specs) {
            if (unphased && *unphased == spec.id) {
                continue;
            }
            PhaseTable::PhaseCall call;
            call.record_key = record_key_of(spec.id);
            call.contig = "ref";
            call.trav_first = 0;
            call.trav_second = 1;
            call.ploidy = 2;
            phases.calls().push_back(call);
        }
        phases.freeze_for_render(true);
    }

    /// Make the site `spec` as the direct pass stages a called site.
    StagedSite site(const SiteSpec& spec) const {
        StagedSite made;
        made.id = spec.id;
        made.record_key = record_key_of(made.id);
        made.net = find_snarl(*overlay, graph, spec.start, spec.end);
        made.genotype = {0, 1};
        made.ploidy = 2;
        made.set_score(make_unique<SiteScore>());
        made.alleles.walks = {{graph.get_handle(spec.start), graph.get_handle(spec.end)}};
        made.placement.level = spec.nested ? 1 : 0;
        if (spec.nested) {
            made.placement.parent_record_key = record_key_of(">7>12");
        }
        return made;
    }

    /// Stage the sites of `specs` in the order `filed` gives their indices, and return the IDs of
    /// the sites dispatch gives, in its order.
    vector<string> dispatched(const vector<size_t>& filed) {
        table.start(1);
        for (size_t i : filed) {
            if (specs[i].nested) {
                table.add_nested(site(specs[i]));
            } else {
                table.add_top_level(site(specs[i]));
            }
        }
        table.gather_nested();
        ProposalParts parts;
        parts.graph = positioned.get();
        parts.sites = overlay.get();
        parts.staged_sites = &table;
        parts.phase_table = &phases;
        const AlleleSplicer splicer(graph, *overlay, phases);
        ReadConsensusStep consensus;
        const AssemblyProposer assembly;
        const ProposalStep::Dispatched given =
            ProposalStep::dispatch(parts, splicer, consensus, assembly);
        vector<string> ids;
        for (size_t at = 0; at < given.phased.size(); ++at) {
            ids.push_back(given.phased[at]->id);
            // Each site's place is its index.
            REQUIRE(given.order.at(given.phased[at]) == at);
        }
        return ids;
    }
};

/// The order dispatch should give the sites of `DispatchSites`, without the site `left_out`:
/// the top-level sites by their lower and then their higher boundary node and then their record
/// key, and then the nested sites the same way.
vector<string> expected_order(const optional<string>& left_out = std::nullopt) {
    // ">1>4" and "twin" share both boundary nodes, so their record keys order them. Of the second
    // chain's sites, 19 to 24 and 26 to 19 share their lower node, so their higher nodes order
    // them, and 26 to 19 comes before 24 to 20 by its lower node though not by its higher one.
    const bool twin_first = record_key_of("twin") < record_key_of(">1>4");
    vector<string> order{twin_first ? "twin" : ">1>4", twin_first ? ">1>4" : "twin", ">4>7",
                         ">7>12", ">12>18", ">19>24", ">26>19", ">24>20", ">8>11", ">11>15"};
    if (left_out) {
        std::erase(order, *left_out);
    }
    return order;
}

}

TEST_CASE("Dispatch gives the proposers the sites in one order, whatever order they were staged in",
          "[proposal_step]") {
    // The nested sites come after the top-level site 12 to 18, though their nodes are lower, the
    // twin sites in the order of their record keys, and the second chain's sites by their lower
    // and then their higher nodes.
    for (const vector<size_t>& filed : vector<vector<size_t>>{
             {0, 1, 2, 3, 4, 5, 6, 7, 8, 9}, {9, 8, 7, 6, 5, 4, 3, 2, 1, 0},
             {6, 3, 9, 2, 1, 0, 5, 8, 4, 7}, {1, 5, 7, 6, 3, 0, 9, 4, 2, 8},
             {8, 4, 0, 6, 5, 9, 3, 7, 2, 1}}) {
        DispatchSites sites;
        REQUIRE(sites.dispatched(filed) == expected_order());
    }
}

TEST_CASE("Dispatch leaves out a site with no phase, and keeps the order of the others",
          "[proposal_step]") {
    DispatchSites sites(string(">4>7"));
    REQUIRE(sites.dispatched({5, 9, 3, 2, 7, 1, 0, 4, 8, 6}) == expected_order(string(">4>7")));
}

}
}
