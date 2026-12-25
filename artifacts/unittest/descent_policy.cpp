/// \file descent_policy.cpp
///
/// Unit tests for DescentPolicy, which picks the child chains to genotype and their ploidies.

#include "../../src/unittest/catch.hpp"
#include "../descent_policy.hpp"
#include "support/positioned_nested_graph.hpp"

#include <vector>

namespace vg {
namespace unittest {

using namespace vg::multipass;

namespace {

/// The site 1 to 8 as a parent, whose one child is the site 2 to 7. The child is crossed by the
/// walks 0 (the reference) and 2, and not by walk 1, the edge from 1 to 8.
struct ParentOfOne {
    PositionedNestedGraph fixture;
    const vector<Traversal> walks{fixture.walk({1, 2, 3, 4, 5, 7, 8}), fixture.walk({1, 8}),
                                  fixture.walk({1, 2, 6, 7, 8})};
    DescentCounters counters;
    DescentPolicy policy;
    /// The index of the reference walk.
    int reference = 0;
    /// The place of the parent itself.
    NestingPlacement placement;

    ParentOfOne() { policy.configure(&fixture.graph, &fixture.sites, &counters); }

    /// Place the children of the parent, called `genotype`.
    vector<DescentPolicy::Placed> place(const vector<int>& genotype, bool off_reference = false,
                                        bool keep_uncrossed = false) {
        const net_handle_t site = fixture.site(1, 8);
        const DescentPolicy::Nested nested =
            policy.nested_in(site, fixture.nested.handle(1), fixture.nested.handle(8));
        vector<DescentPolicy::Placed> placed;
        policy.place(DescentPolicy::Parent{.site = site,
                                           .nested = nested,
                                           .record_key = 11,
                                           .travs = walks,
                                           .genotype = genotype,
                                           .ref_trav_idx = reference,
                                           .ploidy = (int)genotype.size(),
                                           .placement = placement},
                     off_reference, keep_uncrossed,
                     [&](const DescentPolicy::Placed& child) { placed.push_back(child); });
        return placed;
    }
};

}

TEST_CASE("A child chain takes the number of called parent alleles that cross it as its ploidy",
          "[descent_policy]") {
    ParentOfOne parent;
    // If this failed, nested sites would be genotyped at the wrong number of copies.
    const vector<pair<vector<int>, int>> expected{{{0, 0}, 2}, {{0, 2}, 2}, {{0, 1}, 1},
                                                  {{1, 2}, 1}, {{0}, 1},    {{-1, 0}, 1}};
    for (const auto& [genotype, ploidy] : expected) {
        const vector<DescentPolicy::Placed> placed = parent.place(genotype);
        REQUIRE(placed.size() == 1);
        REQUIRE(parent.fixture.sites.canonical(placed[0].site)
                == parent.fixture.sites.canonical(parent.fixture.site(2, 7)));
        REQUIRE(placed[0].ploidy == ploidy);
        REQUIRE(!placed[0].placement.retain_only);
        REQUIRE(!placed[0].placement.no_reference);
    }
    REQUIRE(parent.counters.skipped_no_copy == 0);
}

TEST_CASE("A child chain is placed under its parent, with offsets added down the tree",
          "[descent_policy]") {
    ParentOfOne parent;
    parent.placement.level = 2;
    parent.placement.parent_offset = 100;
    const vector<DescentPolicy::Placed> placed = parent.place({0, 1});
    REQUIRE(placed.size() == 1);
    const NestingPlacement& placement = placed[0].placement;
    // If these failed, the linkage pass would choose the child before its parent, or on the wrong
    // strand of it.
    REQUIRE(placement.parent_record_key == 11);
    REQUIRE(placement.level == 3);
    REQUIRE(placement.parent_crossing.contains(0));
    REQUIRE(!placement.parent_crossing.contains(1));
    REQUIRE(placement.parent_crossing.contains(2));
    // Node 1 has 3 bases before the chain. If this failed, sites off the reference would be
    // ordered wrongly along their parent.
    REQUIRE(placement.parent_offset == 103);
}

TEST_CASE("A child chain that no called allele crosses is kept only for the linkage model",
          "[descent_policy]") {
    ParentOfOne parent;
    // If this failed, a chain the sample does not have would be written.
    REQUIRE(parent.place({1, 1}).empty());
    REQUIRE(parent.place({1}).empty());
    REQUIRE(parent.place({-1, -1}).empty());
    REQUIRE(parent.counters.skipped_no_copy == 3);

    // If these failed, the linkage pass could not bring back a chain when it moves the parent.
    for (const vector<int>& genotype : vector<vector<int>>{{1, 1}, {1}}) {
        const vector<DescentPolicy::Placed> placed = parent.place(genotype, false, true);
        REQUIRE(placed.size() == 1);
        REQUIRE(placed[0].ploidy == (int)genotype.size());
        REQUIRE(placed[0].placement.retain_only);
    }
}

TEST_CASE("A child chain the reference walk does not cross is placed only off the reference",
          "[descent_policy]") {
    ParentOfOne parent;
    parent.reference = 1;
    // If this failed, a chain with no REF or POS would be given a record.
    REQUIRE(parent.place({0, 1}).empty());
    REQUIRE(parent.counters.skipped_no_ref == 1);
    REQUIRE(parent.counters.off_reference == 0);

    // If this failed, off-reference descent would lose the chain, or write it a line.
    vector<DescentPolicy::Placed> placed = parent.place({0, 1}, true);
    REQUIRE(placed.size() == 1);
    REQUIRE(placed[0].ploidy == 1);
    REQUIRE(placed[0].placement.no_reference);
    REQUIRE(parent.counters.off_reference == 1);

    // A child of a chain off the reference is off it too, though its parent has no reference walk
    // to say so.
    parent.reference = -1;
    parent.placement.no_reference = true;
    placed = parent.place({0, 1}, true);
    REQUIRE(placed.size() == 1);
    REQUIRE(placed[0].placement.no_reference);
}

}
}
