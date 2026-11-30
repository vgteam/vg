/// \file symbolic_allele.cpp
/// Unit tests for projecting a traversal into symbolic form.
///
/// The cases that matter are the ones where getting it wrong is silent. Collapsing too eagerly makes
/// two genuinely different alleles compare equal, so a real variant is dropped with no record and no
/// warning. Collapsing too little leaves the nested variation baked into a long allele, which is the
/// behaviour this exists to remove. Both directions are tested.

#include <vector>

#include <bdsg/hash_graph.hpp>

#include "../../src/unittest/catch.hpp"
#include "support/snarl_fixtures.hpp"
#include "../../src/snarl_manager_decomposition.hpp"
#include "../symbolic_allele.hpp"

namespace vg {
namespace unittest {

using namespace vg::multipass;

using namespace std;

/// A snarl from start to end, forward on both boundaries.
static Snarl make_snarl(nid_t start, nid_t end) {
    Snarl s;
    s.mutable_start()->set_node_id(start);
    s.mutable_end()->set_node_id(end);
    return s;
}

/// A traversal over the given node ids, all forward.
static SnarlTraversal make_trav(const vector<nid_t>& nodes) {
    SnarlTraversal t;
    for (nid_t n : nodes) {
        t.add_visit()->set_node_id(n);
    }
    return t;
}

/// A traversal over the given node ids, all *reverse* oriented, as the reference traversal of a
/// snarl the reference path runs backwards through would be.
static SnarlTraversal make_trav_rev(const vector<nid_t>& nodes) {
    SnarlTraversal t;
    for (nid_t n : nodes) {
        Visit* v = t.add_visit();
        v->set_node_id(n);
        v->set_backward(true);
    }
    return t;
}

/// A SnarlManager holding one top-level snarl and the given children of it.
static unique_ptr<SnarlManager> make_manager(const Snarl& top, const vector<Snarl>& children) {
    vector<Snarl> all;
    all.push_back(top);
    for (Snarl c : children) {
        // The manager builds the hierarchy from the parent links, so they have to be set.
        *c.mutable_parent()->mutable_start() = top.start();
        *c.mutable_parent()->mutable_end() = top.end();
        all.push_back(c);
    }
    return unique_ptr<SnarlManager>(new SnarlManager(all.begin(), all.end()));
}

/// A graph with a node for each ID the tests use, in which their traversals are read as walks.
static const HandleGraph& test_graph() {
    static unique_ptr<bdsg::HashGraph> graph;
    if (graph == nullptr) {
        graph.reset(new bdsg::HashGraph());
        for (nid_t id = 1; id <= 1000; ++id) {
            graph->create_handle("A", id);
        }
    }
    return *graph;
}

/// The children of `site`, as `mgr`, through its SnarlDecomposition adapter, gives them: none if
/// `mgr` does not have a snarl that `site` reads into.
static SiteChildren children_of_site(const Snarl& site, const SnarlManager& mgr) {
    const HandleGraph& graph = test_graph();
    SnarlManagerDecomposition decomposition(mgr, graph);
    const Snarl* managed = nullptr;
    try {
        managed = mgr.manage(site);
    } catch (const std::runtime_error&) {
        return SiteChildren();
    }
    const auto [start, end] = bounds_of(graph, site);
    return site_children(decomposition, graph, decomposition.get_snarl_net(managed), start, end);
}

/// `t`, a traversal of `site`, in symbolic form, with the children `mgr` gives `site`.
static SymbolicAllele symbolic_allele(const SnarlTraversal& t, const Snarl& site,
                                      const SnarlManager& mgr,
                                      vector<pair<int, int>>* ranges = nullptr) {
    const HandleGraph& graph = test_graph();
    return vg::symbolic_allele(graph, walk_of(graph, t), children_of_site(site, mgr), ranges);
}

/// Whether two traversals of `site` are the same route at this level, with the children `mgr`
/// gives `site`.
static bool symbolically_equal(const SnarlTraversal& a, const SnarlTraversal& b,
                               const Snarl& site, const SnarlManager& mgr) {
    const HandleGraph& graph = test_graph();
    return vg::symbolically_equal(graph, walk_of(graph, a), walk_of(graph, b),
                                  children_of_site(site, mgr));
}

/// Whether `mgr` knows `site`, as it is or turned round, so that its children are recognised.
static bool symbolic_site_resolvable(const Snarl& site, const SnarlManager& mgr) {
    return children_of_site(site, mgr).known;
}

/// The visit ranges must partition the traversal contiguously, in order, with no gap and no
/// overlap. Everything that extracts per-block sequence depends on this, and a violation would be
/// silent: a dropped visit shortens an allele by a node, which reads as a real variant.
static void check_partition(const SnarlTraversal& t, const Snarl& site, const SnarlManager& mgr) {
    vector<pair<int, int>> ranges;
    SymbolicAllele a = symbolic_allele(t, site, mgr, &ranges);
    REQUIRE(ranges.size() == a.size());
    int expect = 0;
    for (size_t k = 0; k < ranges.size(); ++k) {
        REQUIRE(ranges[k].first == expect);
        REQUIRE(ranges[k].second > ranges[k].first);
        // A chain symbol's range stops *at* its exit boundary, which the next step owns, so the
        // next range begins exactly where this one ended -- same rule as a plain node.
        expect = ranges[k].second;
    }
    REQUIRE(expect == t.visit_size());
}

TEST_CASE("Visit ranges partition a chain-free traversal one visit per step", "[symbolic_allele]") {
    Snarl top = make_snarl(1, 5);
    auto mgr = make_manager(top, {});
    SnarlTraversal t = make_trav({1, 2, 3, 5});

    vector<pair<int, int>> ranges;
    SymbolicAllele a = symbolic_allele(t, top, *mgr, &ranges);
    REQUIRE(a.size() == 4);
    REQUIRE(ranges.size() == 4);
    for (int k = 0; k < 4; ++k) {
        REQUIRE(ranges[k] == make_pair(k, k + 1));
    }
    check_partition(t, top, *mgr);
}

TEST_CASE("A chain symbol's visit range runs from entry up to but not including its exit",
          "[symbolic_allele]") {
    // 1 -> [child 2..4] -> 5. The chain is entered at visit 1 and left at visit 3, and visit 3
    // (node 4) belongs to the step *after* the symbol, because the boundary is shared.
    Snarl top = make_snarl(1, 5);
    Snarl child = make_snarl(2, 4);
    auto mgr = make_manager(top, {child});
    SnarlTraversal t = make_trav({1, 2, 3, 4, 5});

    vector<pair<int, int>> ranges;
    SymbolicAllele a = symbolic_allele(t, top, *mgr, &ranges);
    REQUIRE(ranges.size() == a.size());
    REQUIRE(a[1].is_chain());
    REQUIRE(ranges[0] == make_pair(0, 1));   // node 1
    REQUIRE(ranges[1] == make_pair(1, 3));   // the chain, visits 1..2
    REQUIRE(ranges[2] == make_pair(3, 4));   // node 4, the shared exit boundary
    check_partition(t, top, *mgr);
}

TEST_CASE("Visit ranges still partition when the route through the chain is longer",
          "[symbolic_allele]") {
    Snarl top = make_snarl(1, 5);
    Snarl child = make_snarl(2, 4);
    auto mgr = make_manager(top, {child});
    // A longer interior: the symbol swallows more visits but the partition must still close.
    check_partition(make_trav({1, 2, 3, 6, 7, 4, 5}), top, *mgr);
    // And when the chain is skipped entirely there is no symbol at all.
    check_partition(make_trav({1, 5}), top, *mgr);
}

TEST_CASE("Passing no range vector leaves symbolic projection unchanged", "[symbolic_allele]") {
    Snarl top = make_snarl(1, 5);
    Snarl child = make_snarl(2, 4);
    auto mgr = make_manager(top, {child});
    SnarlTraversal t = make_trav({1, 2, 3, 4, 5});

    vector<pair<int, int>> ranges;
    REQUIRE(symbolic_allele(t, top, *mgr) == symbolic_allele(t, top, *mgr, &ranges));
}

TEST_CASE("A reversed snarl resolves to the same snarl and still symbolises its children",
          "[symbolic_allele]") {
    // The caller works on a reversed copy of any snarl whose reference path runs backwards:
    // `flip_snarl` swaps the boundaries and reverses each, so the copy's start node is the original
    // end node. The site must still resolve, or the projection would have no chain symbols.
    Snarl top = make_snarl(1, 5);
    Snarl child = make_snarl(2, 4);
    auto mgr = make_manager(top, {child});

    // Exactly what flip_snarl produces from `top`.
    Snarl flipped;
    flipped.mutable_start()->set_node_id(5);
    flipped.mutable_start()->set_backward(true);
    flipped.mutable_end()->set_node_id(1);
    flipped.mutable_end()->set_backward(true);

    REQUIRE(symbolic_site_resolvable(top, *mgr));
    REQUIRE(symbolic_site_resolvable(flipped, *mgr));

    // And the projection through the reversed site must still collapse the child chain, which is
    // the behaviour the resolution exists to enable rather than merely a property of it.
    SnarlTraversal backwards = make_trav_rev({5, 4, 3, 2, 1});
    SymbolicAllele a = symbolic_allele(backwards, flipped, *mgr);
    bool has_chain = false;
    for (const SymbolicStep& step : a) {
        if (step.is_chain()) {
            has_chain = true;
        }
    }
    REQUIRE(has_chain);

    // Two traversals differing only inside the child are still equal through the reversed site,
    // which is the whole point and is what was lost.
    SnarlTraversal other = make_trav_rev({5, 4, 9, 2, 1});
    REQUIRE(symbolically_equal(backwards, other, flipped, *mgr));
}

TEST_CASE("A snarl sharing neither boundary is still refused", "[symbolic_allele]") {
    // No snarl in the manager has node 7 or node 8 as a boundary, so the manager's lookup finds no
    // snarl. The site is refused before the comparison of bounds.
    Snarl top = make_snarl(1, 5);
    auto mgr = make_manager(top, {});
    REQUIRE_FALSE(symbolic_site_resolvable(make_snarl(7, 8), *mgr));
}

TEST_CASE("A resolvable lookup with mismatched boundaries is still refused", "[symbolic_allele]") {
    // Node 1 is the start of the snarl (1,5), so the manager's lookup finds that snarl, and the
    // comparison of bounds must refuse the site. The site claims to be (1,4), which matches the
    // snarl neither forward (its end 5 is not 4) nor reversed (its start 1 is not 4). In "A snarl
    // sharing neither boundary is still refused" the lookup finds no snarl, so only this case
    // checks that the comparison of bounds refuses a site.
    Snarl top = make_snarl(1, 5);
    Snarl child = make_snarl(2, 4);
    auto mgr = make_manager(top, {child});

    REQUIRE(symbolic_site_resolvable(top, *mgr));
    REQUIRE_FALSE(symbolic_site_resolvable(make_snarl(1, 4), *mgr));

    // A half-reversed site has the right nodes, but one boundary in the wrong orientation. The
    // comparison of bounds compares whole handles when it checks for a reversed site, so it must
    // refuse this site too.
    Snarl half;
    half.mutable_start()->set_node_id(5);
    half.mutable_start()->set_backward(true);
    half.mutable_end()->set_node_id(1);
    half.mutable_end()->set_backward(false);   // a true reversal would have this backward
    REQUIRE_FALSE(symbolic_site_resolvable(half, *mgr));
}

TEST_CASE("A traversal with no child chain is its own symbolic form", "[symbolic_allele]") {
    Snarl top = make_snarl(1, 5);
    auto mgr = make_manager(top, {});
    SnarlTraversal t = make_trav({1, 2, 3, 5});

    SymbolicAllele a = symbolic_allele(t, top, *mgr);
    REQUIRE(a.size() == 4);
    for (const SymbolicStep& s : a) {
        REQUIRE_FALSE(s.is_chain());
    }
}

TEST_CASE("Traversals differing only inside a child chain are symbolically equal",
          "[symbolic_allele]") {
    // 1 -> [child 2..4] -> 5, and the two traversals take different routes through the child.
    Snarl top = make_snarl(1, 5);
    Snarl child = make_snarl(2, 4);
    auto mgr = make_manager(top, {child});

    SnarlTraversal via_a = make_trav({1, 2, 3, 4, 5});
    SnarlTraversal via_b = make_trav({1, 2, 30, 4, 5});
    REQUIRE(symbolically_equal(via_a, via_b, top, *mgr));

    // The form is [1, chain(2..4), 4, 5]: the exit boundary is emitted as a plain node because it
    // belongs to whatever follows the chain as much as to the chain, so it is not consumed. Both
    // traversals produce that same form, which is what makes them equal.
    SymbolicAllele a = symbolic_allele(via_a, top, *mgr);
    REQUIRE(a.size() == 4);
    REQUIRE(a[1].is_chain());
    REQUIRE(a[1].id == 2);
    REQUIRE(a[1].end_id == 4);
    REQUIRE_FALSE(a[2].is_chain());
    REQUIRE(a[2].id == 4);
}

TEST_CASE("A traversal that skips a child chain stays symbolically distinct", "[symbolic_allele]") {
    // A real deletion must survive: it does not cross the chain at all, so it must not collapse
    // into the reference. If this ever fails, deletions vanish silently.
    Snarl top = make_snarl(1, 5);
    Snarl child = make_snarl(2, 4);
    auto mgr = make_manager(top, {child});

    SnarlTraversal crosses = make_trav({1, 2, 3, 4, 5});
    SnarlTraversal skips = make_trav({1, 5});

    REQUIRE_FALSE(symbolically_equal(crosses, skips, top, *mgr));
}

TEST_CASE("The site's own boundaries are never collapsed", "[symbolic_allele]") {
    // A traversal enters at the site's own start. Symbolising that would reduce every allele to a
    // single symbol and make all of them equal -- every variant in the graph would disappear.
    Snarl top = make_snarl(1, 5);
    auto mgr = make_manager(top, {});

    SnarlTraversal a = make_trav({1, 2, 5});
    SnarlTraversal b = make_trav({1, 3, 5});

    REQUIRE_FALSE(symbolically_equal(a, b, top, *mgr));
}

TEST_CASE("A chain entered and never left is not collapsed", "[symbolic_allele]") {
    // Truncated or cyclic traversals happen. Swallowing the tail would drop everything after the
    // entry point and make unrelated alleles compare equal, so such a step stays a plain node.
    Snarl top = make_snarl(1, 9);
    Snarl child = make_snarl(2, 4);
    auto mgr = make_manager(top, {child});

    SnarlTraversal truncated = make_trav({1, 2, 3, 9});   // enters the child, never reaches node 4
    SymbolicAllele a = symbolic_allele(truncated, top, *mgr);
    for (const SymbolicStep& s : a) {
        REQUIRE_FALSE(s.is_chain());
    }
    REQUIRE(a.size() == 4);
}

TEST_CASE("Two different child chains give different symbols", "[symbolic_allele]") {
    Snarl top = make_snarl(1, 9);
    Snarl first = make_snarl(2, 4);
    Snarl second = make_snarl(5, 7);
    auto mgr = make_manager(top, {first, second});

    SnarlTraversal both = make_trav({1, 2, 3, 4, 5, 6, 7, 9});
    SymbolicAllele a = symbolic_allele(both, top, *mgr);

    vector<SymbolicStep> chains;
    for (const SymbolicStep& s : a) {
        if (s.is_chain()) {
            chains.push_back(s);
        }
    }
    REQUIRE(chains.size() == 2);
    REQUIRE(chains[0] != chains[1]);
}

TEST_CASE("Symbolic alleles hash by value", "[symbolic_allele]") {
    Snarl top = make_snarl(1, 5);
    Snarl child = make_snarl(2, 4);
    auto mgr = make_manager(top, {child});

    SnarlTraversal via_a = make_trav({1, 2, 3, 4, 5});
    SnarlTraversal via_b = make_trav({1, 2, 30, 4, 5});

    hash<SymbolicAllele> h;
    REQUIRE(h(symbolic_allele(via_a, top, *mgr)) == h(symbolic_allele(via_b, top, *mgr)));
}

TEST_CASE("Candidate groups join the walks that differ only inside child chains",
          "[symbolic_allele][group_candidates]") {
    const HandleGraph& graph = test_graph();
    Snarl top = make_snarl(1, 9);
    auto mgr = make_manager(top, {make_snarl(2, 4), make_snarl(5, 7)});
    const SiteChildren children = children_of_site(top, *mgr);
    // A walk that crosses the chain 2..4 backward, through `inner`, then the chain 5..7 forward,
    // through `second_inner`.
    auto inverted = [&graph](nid_t inner, nid_t second_inner) {
        return Traversal{graph.get_handle(1), graph.get_handle(4, true),
                         graph.get_handle(inner, true), graph.get_handle(2, true),
                         graph.get_handle(5), graph.get_handle(second_inner), graph.get_handle(7),
                         graph.get_handle(9)};
    };
    vector<Traversal> walks = walks_of(graph, {make_trav({1, 2, 3, 4, 5, 6, 7, 9}),
                                               make_trav({1, 2, 30, 4, 5, 6, 7, 9})});
    walks.push_back(inverted(3, 6));
    walks.push_back(inverted(30, 6));   // differs from the last inside the inverted chain
    walks.push_back(inverted(3, 60));   // differs from the one before it inside the chain 5..7

    // Walks that cross the same chains in the same orientations share a group, whatever they visit
    // inside the chains. Crossing the chain 2..4 backward is another route.
    REQUIRE(candidate_groups(graph, walks, children) == vector<int>({0, 0, 1, 1, 1}));

    SECTION("walks that differ only inside a chain the reference walk does not cross share a group") {
        // The reference walk, the first, skips the chain 2..4.
        vector<Traversal> skipping = walks_of(graph, {make_trav({1, 5, 6, 7, 9}),
                                                      make_trav({1, 2, 3, 4, 5, 6, 7, 9}),
                                                      make_trav({1, 2, 30, 4, 5, 6, 7, 9}),
                                                      make_trav({1, 5, 60, 7, 9})});
        REQUIRE(candidate_groups(graph, skipping, children) == vector<int>({0, 1, 1, 0}));
    }
    SECTION("walks that cross a chain twice share a group where they differ only inside it") {
        vector<Traversal> twice = walks_of(graph, {make_trav({1, 2, 3, 4, 5, 6, 7, 9}),
                                                   make_trav({1, 2, 3, 4, 2, 3, 4, 9}),
                                                   make_trav({1, 2, 30, 4, 2, 3, 4, 9})});
        REQUIRE(candidate_groups(graph, twice, children) == vector<int>({0, 1, 1}));
    }
    SECTION("without a child chain, there are no groups") {
        auto leaf_mgr = make_manager(top, {});
        REQUIRE(candidate_groups(graph, walks, children_of_site(top, *leaf_mgr)).empty());
    }
}

}
}
