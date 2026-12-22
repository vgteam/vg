/// \file traversal_clusters.cpp
///
/// Unit tests for traversal similarity, the metric that vg deconstruct, vg call and vg simplify
/// use to cluster traversals.
///
/// Most of these exercise weighted_traversal_similarity directly rather than through a caller,
/// where a similarity of 0 is indistinguishable from "these alleles really are unrelated".  The
/// last two run cluster_traversals on small sites.
///

#include <iostream>
#include <random>
#include <set>
#include "../traversal_clusters.hpp"
#include "catch.hpp"
#include <bdsg/hash_graph.hpp>

namespace vg {
namespace unittest {
using namespace std;

TEST_CASE("traversal similarity handles pure deletions", "[jaccard][traversal_clusters]") {

    // A 60bp site: node 2 is 59bp, node 3 is 1bp, with 10bp boundaries.
    //   ref    = 1 -> 2 -> 3 -> 4     interior {2,3}, 60bp
    //   del59  = 1 -> 3 -> 4          interior {3},    1bp  (deletes the 59bp node)
    //   del60  = 1 -> 4               interior {},     0bp  (deletes the whole site)
    //   sub59  = 1 -> 5 -> 3 -> 4     interior {5,3}, 60bp  (59bp substitution)
    bdsg::HashGraph graph;
    handle_t h1 = graph.create_handle(string(10, 'A'));
    handle_t h2 = graph.create_handle(string(59, 'C'));
    handle_t h3 = graph.create_handle("G");
    handle_t h4 = graph.create_handle(string(10, 'T'));
    handle_t h5 = graph.create_handle(string(59, 'A'));

    multiset<handle_t> ref{h2, h3};
    multiset<handle_t> del59{h3};
    multiset<handle_t> del60{};
    multiset<handle_t> sub59{h5, h3};
    multiset<handle_t> no_site{};

    // the metric takes the site's total interior length, which cluster_traversals sums once per
    // clustering pass; sum it here so the cases below can still name a site by its handles
    auto site_len = [&](const multiset<handle_t>& site) {
        int64_t len = 0;
        for (const handle_t& h : site) {
            len += graph.get_length(h);
        }
        return len;
    };
    auto sim = [&](const multiset<handle_t>& a, const multiset<handle_t>& b,
                   const multiset<handle_t>& site) {
        return weighted_traversal_similarity(&graph, a, b, site_len(site));
    };

    SECTION("identical alleles score exactly 1, at any site") {
        REQUIRE(sim(ref, ref, ref) == Approx(1.0));
        REQUIRE(sim(del59, del59, ref) == Approx(1.0));
        // the 0/0 input: two pure deletions of the same site.  1, not NaN -- a NaN fails both the
        // > and the >= comparisons in cluster_traversals and would make the traversal permanently
        // unclusterable, which is the same class of bug this metric change exists to fix.
        REQUIRE(sim(del60, del60, ref) == Approx(1.0));
        REQUIRE(sim(del60, del60, no_site) == Approx(1.0));
    }

    SECTION("two alleles that both carry sequence ignore the site entirely") {
        // regression guard: this is the pre-existing behaviour and must not drift, or every
        // existing -L threshold in the wild silently changes meaning
        for (const multiset<handle_t>* site : {&no_site, &ref, &sub59}) {
            REQUIRE(sim(ref, sub59, *site) == Approx(1.0 / 119.0));
            REQUIRE(sim(ref, del59, *site) == Approx(1.0 / 60.0));
        }
    }

    SECTION("a pure deletion is similar to a near-identical deletion") {
        // 59 of the site's 60bp are deleted by both.  This was 0 at every threshold while a
        // 2-visit traversal kept its boundary handles, which made it disjoint from every other
        // allele by construction.
        REQUIRE(sim(del59, del60, ref) == Approx(59.0 / 60.0));
        REQUIRE(sim(del60, del59, ref) == Approx(59.0 / 60.0));
    }

    SECTION("a pure deletion stays apart from alleles that fill the site") {
        // Both of these carry a full site's worth of sequence while the deletion carries none, so
        // the fraction of the site they agree on deleting is 0.  Only the amount DELETED is
        // compared -- a 59bp substitution is not "59bp similar" to a 59bp deletion just because
        // the two numbers match.
        REQUIRE(sim(ref, del60, ref) == Approx(0.0));
        REQUIRE(sim(sub59, del60, ref) == Approx(0.0));
    }

    SECTION("without a site a pure deletion falls back to pairwise scoring") {
        // i.e. the pre-fix answer, which is what callers that cannot supply a reference get
        REQUIRE(sim(del59, del60, no_site) == Approx(0.0));
    }

    SECTION("the metric is symmetric and bounded") {
        vector<const multiset<handle_t>*> all{&ref, &del59, &del60, &sub59};
        for (const multiset<handle_t>* a : all) {
            for (const multiset<handle_t>* b : all) {
                double ab = sim(*a, *b, ref);
                double ba = sim(*b, *a, ref);
                REQUIRE(ab == Approx(ba));
                REQUIRE(ab >= 0.0);
                REQUIRE(ab <= 1.0);
            }
        }
    }

    SECTION("orientation matters: an inversion shares no handles with its forward allele") {
        multiset<handle_t> fwd{h2};
        multiset<handle_t> rev{graph.flip(h2)};
        REQUIRE(sim(fwd, rev, ref) == Approx(0.0));
        // and the site does not rescue it -- neither allele is a pure deletion
        multiset<handle_t> big_site{h2, h3, h5};
        REQUIRE(sim(fwd, rev, big_site) == Approx(0.0));
    }

    SECTION("multiset semantics distinguish cycle copy number") {
        multiset<handle_t> once{h3};
        multiset<handle_t> twice{h3, h3};
        REQUIRE(sim(once, twice, ref) == Approx(0.5));
    }
}

TEST_CASE("traversal similarity on interiors matches the multiset form", "[jaccard][traversal_clusters]") {

    // Make nodes of assorted lengths, including an empty one and two of length 1.
    bdsg::HashGraph graph;
    vector<handle_t> nodes;
    for (size_t length : {0, 1, 1, 2, 5, 13, 32, 100}) {
        nodes.push_back(graph.create_handle(string(length, 'A')));
    }

    std::mt19937 rng(20261221);
    auto random_traversal = [&]() {
        // The two boundary handles, with between 0 and 11 interior handles.
        Traversal trav;
        size_t interior = rng() % 12;
        for (size_t i = 0; i < interior + 2; ++i) {
            handle_t handle = nodes[rng() % nodes.size()];
            trav.push_back(rng() % 2 ? graph.flip(handle) : handle);
        }
        return trav;
    };
    auto interior = [](const Traversal& trav) {
        return multiset<handle_t>(trav.begin() + 1, trav.end() - 1);
    };

    for (size_t trial = 0; trial < 20000; ++trial) {
        Traversal a = random_traversal();
        Traversal b = random_traversal();
        int64_t site_length = rng() % 3 == 0 ? 0 : rng() % 200;
        CAPTURE(trial, site_length);
        TraversalInterior sorted_a = sort_traversal_interior(&graph, a);
        TraversalInterior sorted_b = sort_traversal_interior(&graph, b);
        double from_sets = weighted_traversal_similarity(&graph, interior(a), interior(b), site_length);
        double from_sorted = weighted_traversal_similarity(sorted_a, sorted_b, site_length);
        // Exactly equal, not approximately, since clustering compares the values with > and >=.
        REQUIRE(from_sorted == from_sets);

        // cluster_traversals() finds a similarity of 1 by looking up the handles of nonzero
        // length, so it must be 1 exactly when those are the same.
        auto nonzero_handles = [](const TraversalInterior& interior) {
            vector<handle_t> handles;
            for (const auto& handle_and_length : interior.handles) {
                if (handle_and_length.second > 0) {
                    handles.push_back(handle_and_length.first);
                }
            }
            return handles;
        };
        REQUIRE((from_sets == 1.0) == (nonzero_handles(sorted_a) == nonzero_handles(sorted_b)));

        // cluster_traversals() skips a cluster by this bound when both alleles have handles.
        if (!sorted_a.handles.empty() && !sorted_b.handles.empty()) {
            int64_t longer = std::max(sorted_a.length, sorted_b.length);
            if (longer > 0) {
                int64_t shorter = std::min(sorted_a.length, sorted_b.length);
                REQUIRE(from_sorted <= (double)shorter / (double)longer);
            }
        }
    }
}

TEST_CASE("clustering at a threshold of 1 groups traversals with the same interior handles", "[traversal_clusters]") {

    bdsg::HashGraph graph;
    handle_t s = graph.create_handle("A");
    handle_t e = graph.create_handle("A");
    handle_t a = graph.create_handle("AAAAAAA");
    handle_t b = graph.create_handle("CC");
    handle_t z = graph.create_handle("");

    vector<Traversal> travs = {
        {s, a, b, e},
        // the same handles in another order
        {s, b, a, e},
        // and with an empty node as well
        {s, a, z, b, e},
        // a second copy of a
        {s, a, a, b, e},
        // a in the other orientation
        {s, graph.flip(a), b, e},
        // a pure deletion
        {s, e},
        // an interior of only an empty node, the same allele as a pure deletion
        {s, z, e}
    };
    vector<int> order = {0, 1, 2, 3, 4, 5, 6};
    vector<pair<double, int64_t>> info;
    vector<int> child_snarl_to_trav;
    vector<vector<int>> clusters = cluster_traversals(&graph, travs, order, {}, 1.0, info,
                                                      child_snarl_to_trav, &travs[0]);

    REQUIRE(clusters == vector<vector<int>>{{0, 1, 2}, {3}, {4}, {5, 6}});
    for (const auto& similarity_and_length : info) {
        REQUIRE(similarity_and_length.first == 1.0);
    }
}

TEST_CASE("clustering below a threshold of 1 compares with every cluster that could be closer", "[traversal_clusters]") {

    bdsg::HashGraph graph;
    handle_t s = graph.create_handle("A");
    handle_t e = graph.create_handle("A");
    handle_t a = graph.create_handle(string(10, 'A'));
    handle_t b = graph.create_handle(string(10, 'C'));
    handle_t c = graph.create_handle(string(100, 'G'));
    handle_t d = graph.create_handle(string(10, 'T'));
    handle_t f = graph.create_handle("A");

    vector<Traversal> travs = {
        {s, a, b, e},
        {s, c, e},
        {s, a, d, e},
        {s, a, d, f, e}
    };
    vector<int> order = {0, 1, 2, 3};
    vector<pair<double, int64_t>> info;
    vector<int> child_snarl_to_trav;
    vector<vector<int>> clusters = cluster_traversals(&graph, travs, order, {}, 0.4, info,
                                                      child_snarl_to_trav, &travs[0]);

    // Traversal 3 is 10/31 similar to cluster 0 and cannot be more than 21/100 similar to cluster
    // 1, so cluster 1 is skipped. Cluster 2 still has to be compared, and at 20/21 it is the closest.
    REQUIRE(clusters == vector<vector<int>>{{0}, {1}, {2, 3}});
    REQUIRE(info[3].first == 20.0 / 21.0);
}

}
}
