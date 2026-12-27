/// \file edit_site_placer.cpp
///
/// Unit tests for EditSitePlacer, which finds the site that holds each off-panel candidate.

#include "../../src/unittest/catch.hpp"
#include "../descent_policy.hpp"
#include "../edit_site_placer.hpp"
#include "../reference_path_table.hpp"
#include "support/positioned_nested_graph.hpp"

#include <algorithm>
#include <vector>

namespace vg {
namespace unittest {

using namespace vg::multipass;

namespace {

/// A read source with no reads and the given off-panel candidates.
struct GivenCandidates : public SiteReadSource {
    vector<EditCandidate> candidates;

    void for_each_read(const vector<pair<nid_t, nid_t>>& /*ranges*/,
                       const function<void(const SiteRead&)>& /*iteratee*/) const override {
        // It has no reads.
    }
    size_t get_read_count() const override { return 0; }
    void for_each_edit_candidate(
        const vector<nid_t>& nodes,
        const function<void(const EditCandidate&)>& iteratee) const override {
        for (const EditCandidate& c : candidates) {
            if (std::ranges::find(nodes, c.node) != nodes.end()) {
                iteratee(c);
            }
        }
    }
};

/// Make a candidate that changes the base at `offset` of node `node` to `alt`, carried by
/// `alt_fragments` of 20 fragments.
EditCandidate substitution(nid_t node, uint32_t offset, char alt, uint32_t alt_fragments) {
    EditCandidate c;
    c.node = node;
    c.offset = offset;
    c.alt = alt;
    c.alt_fragments = alt_fragments;
    c.ref_fragments = 20 - alt_fragments;
    c.walk = {node};
    return c;
}

/// A placer of the given candidates among the sites of the nested fixture graph.
struct Placer {
    PositionedNestedGraph fixture;
    GivenCandidates source;
    DescentCounters counters;
    DescentPolicy policy;
    EditOutcomes outcomes{1};
    const ReferencePathTable ref_paths{{"ref"}, {0}, {2}};
    EditSitePlacer placer;

    Placer() {
        policy.configure(&fixture.graph, &fixture.sites, &counters);
        placer.configure(EditSitePlacer::Parts{.graph = &fixture.graph,
                                               .descent_policy = &policy,
                                               .edit_source = &source,
                                               .edit_outcomes = &outcomes,
                                               .ref_paths = &ref_paths,
                                               .sites = &fixture.sites},
                         EditCallBar());
    }

    /// List the edits the site bounded by the ends of `walk` holds, `walk` being its one walk.
    vector<HeldEdit> held_by(const Traversal& walk) const {
        const nid_t start = fixture.graph.get_id(walk.front());
        const nid_t end = fixture.graph.get_id(walk.back());
        const net_handle_t site =
            start < end ? fixture.site(start, end) : fixture.sites.flip(fixture.site(end, start));
        return placer.held_by(site, {walk}, 0);
    }
};

}

TEST_CASE("The innermost site that holds a candidate's node holds its edit site",
          "[edit_site_placer]") {
    Placer fixture;
    // Node 4 is inside the site 3 to 5, and node 3 is a bound of it, in the chain of 2 to 7.
    fixture.source.candidates = {substitution(3, 0, 'C', 10), substitution(4, 1, 'A', 10)};

    // If these failed, one change would be genotyped at several sites, or at none.
    REQUIRE(fixture.held_by(fixture.fixture.walk({1, 2, 3, 4, 5, 7, 8})).empty());
    const vector<HeldEdit> middle = fixture.held_by(fixture.fixture.walk({2, 3, 4, 5, 7}));
    REQUIRE(middle.size() == 1);
    REQUIRE(middle[0].candidate.node == 3);
    const vector<HeldEdit> inner = fixture.held_by(fixture.fixture.walk({3, 4, 5}));
    REQUIRE(inner.size() == 1);
    REQUIRE(inner[0].candidate.node == 4);

    // Each allele spells the whole of node 4, CTGA. If these failed, the record would spell
    // another change.
    REQUIRE(fixture.fixture.sites.is_edit(inner[0].net));
    REQUIRE(fixture.fixture.sites.get_site_start_offset(inner[0].net) == 1);
    REQUIRE(inner[0].alleles.sequence(fixture.fixture.graph, 0) == "CTGA");
    REQUIRE(inner[0].alleles.sequence(fixture.fixture.graph, 1) == "CAGA");
}

TEST_CASE("An edit on a node its site reads backward is turned round with it",
          "[edit_site_placer]") {
    Placer fixture;
    fixture.source.candidates = {substitution(4, 0, 'A', 10)};
    Traversal backward;
    for (nid_t id : {5, 4, 3}) {
        backward.push_back(fixture.fixture.nested.handle(id, true));
    }
    const vector<HeldEdit> held = fixture.held_by(backward);
    // The first base of CTGA is the last base of TCAG. If these failed, sites in inverted
    // sequence would spell the complement of their reads.
    REQUIRE(held.size() == 1);
    REQUIRE(fixture.fixture.sites.get_site_start_offset(held[0].net) == 3);
    REQUIRE(held[0].alleles.sequence(fixture.fixture.graph, 0) == "TCAG");
    REQUIRE(held[0].alleles.sequence(fixture.fixture.graph, 1) == "TCAT");
}

TEST_CASE("Only the best candidate of a base that clears the call bar is placed",
          "[edit_site_placer]") {
    Placer fixture;
    // The base at 1 has two ALTs above the bar, and the one at 2 has none.
    fixture.source.candidates = {substitution(4, 1, 'A', 8), substitution(4, 1, 'G', 11),
                                 substitution(4, 2, 'A', 6)};
    const vector<HeldEdit> held = fixture.held_by(fixture.fixture.walk({3, 4, 5}));
    // If these failed, one base would have two sites, or errors would become sites.
    REQUIRE(held.size() == 1);
    REQUIRE(held[0].candidate.alt == 'G');
}

TEST_CASE("An edit on a node that no site holds is placed once, as a site of its own",
          "[edit_site_placer]") {
    Placer fixture;
    vector<nid_t> placed;
    auto keep = [&](const HeldEdit& edit) { placed.push_back(edit.candidate.node); };
    const vector<EditCandidate> on_one{substitution(1, 1, 'A', 10)};
    fixture.placer.place_free_edits(on_one, keep);
    REQUIRE(placed == vector<nid_t>{1});
    // If these failed, the site would be staged again by the next site on the same bound.
    fixture.placer.place_free_edits(on_one, keep);
    REQUIRE(placed.size() == 1);
    const vector<vector<EditCandidate>> left = fixture.placer.group_unclaimed(
        {substitution(1, 1, 'A', 10), substitution(8, 0, 'G', 10), substitution(8, 2, 'C', 10)});
    REQUIRE(left.size() == 1);
    REQUIRE(left[0].size() == 2);
    REQUIRE(left[0][0].node == 8);
    REQUIRE(fixture.placer.nodes_after_pass() == 1);

    // If this failed, the edit of a nested node would also be a top-level site.
    fixture.placer.place_free_edits({substitution(4, 1, 'A', 10)}, keep);
    REQUIRE(placed.size() == 1);
}

}
}
