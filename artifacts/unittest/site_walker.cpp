/// \file site_walker.cpp
///
/// Unit tests for SiteWalker and the site values it hands out, run on a SnarlManagerDecomposition
/// and a SnarlDistanceIndex built from the same decomposition.

#include "../../src/unittest/catch.hpp"
#include "support/site_tree_queries.hpp"
#include "support/snarl_fixtures.hpp"
#include "../decomposition_sites.hpp"
#include "../../src/handle.hpp"
#include "../../src/integrated_snarl_finder.hpp"
#include "../site_values.hpp"
#include "../site_walker.hpp"
#include "../../src/vg.hpp"
#include "support/decomposition_pair.hpp"
#include "support/nested_graph.hpp"
#include "../../src/unittest/support/random_graph.hpp"
#include "../../src/unittest/support/randomly_flipped_nodes.hpp"
#include "../../src/unittest/support/randomness.hpp"

#include <bdsg/hash_graph.hpp>

#include <algorithm>
#include <map>
#include <mutex>
#include <set>
#include <unordered_set>

namespace vg {
namespace unittest {

using namespace vg::multipass;

using std::to_string;
using way_in_t = pair<nid_t, bool>;

static string handle_text(const HandleGraph& graph, const handle_t& handle) {
    return to_string(graph.get_id(handle)) + (graph.get_is_reverse(handle) ? "-" : "+");
}

/// Name a site or chain by its bounds, whichever way round it is read.
static string bounds_key(const HandleGraph& graph, const pair<handle_t, handle_t>& bounds) {
    const auto& [start, end] = bounds;
    return min(handle_text(graph, start) + "/" + handle_text(graph, end),
               handle_text(graph, graph.flip(end)) + "/" + handle_text(graph, graph.flip(start)));
}

/// Name a chain by its boundary nodes, whichever way round it is read.
static string bounds_key(const HandleGraph& graph, const ChildChain& chain) {
    return bounds_key(graph, make_pair(chain.start, chain.end));
}

/// Describe what a site holds, independent of how either implementation orients its chains:
/// each way in to a child site, with the node IDs of the chain it is in, smaller first.
static string describe_children(const HandleGraph& graph, const SiteChildren& children) {
    vector<string> parts;
    for (const auto& entry : children.entries) {
        const ChildChain& chain = children.chains[entry.second];
        nid_t a = graph.get_id(chain.start);
        nid_t b = graph.get_id(chain.end);
        parts.push_back(to_string(entry.first.first) + (entry.first.second ? "-" : "+") + ">"
                        + to_string(min(a, b)) + ":" + to_string(max(a, b)));
    }
    sort(parts.begin(), parts.end());
    string out = children.known ? "known" : "unknown";
    for (const string& part : parts) {
        out += " " + part;
    }
    return out;
}

/// Walk `decomposition` and describe every site visited, by key: how many times it was visited,
/// its depth, the site it is in and what it holds. `answer` is what each call returns.
static map<string, string> walk_sites(const SnarlDecomposition& decomposition,
                                      const HandleGraph& graph,
                                      GraphCaller::RecurseType recurse_type, size_t window,
                                      const function<bool(const net_handle_t&)>& answer) {
    // What each visit saw, checked once the walk is done, since the calls run on several threads.
    struct Seen {
        string key;
        size_t enclosing;
        size_t depth;
        string enclosing_key;
        string parent_key;
        string children;
    };
    vector<Seen> visits;
    std::mutex lock;
    SiteWalker walker(decomposition, graph);
    walker.walk(recurse_type, window, false, [&](const net_handle_t& site) {
        const net_handle_t parent = parent_site(decomposition, site);
        const pair<handle_t, handle_t> bounds = oriented_ends(decomposition, graph, site);
        size_t enclosing = 0;
        for (net_handle_t here = enclosing_site(decomposition, site);
             !decomposition.is_root(here); here = enclosing_site(decomposition, here)) {
            ++enclosing;
        }
        const net_handle_t innermost = enclosing_site(decomposition, site);
        Seen visit{
            bounds_key(graph, bounds), enclosing, depth(decomposition, site),
            decomposition.is_root(innermost)
                ? string("root")
                : bounds_key(graph, oriented_ends(decomposition, graph, innermost)),
            decomposition.is_root(parent) ? string("root")
                                          : bounds_key(graph, site_bounds(decomposition, graph,
                                                                          parent)),
            describe_children(graph, site_children(decomposition, graph, site, bounds.first,
                                                         bounds.second))};
        {
            lock_guard<std::mutex> guard(lock);
            visits.push_back(std::move(visit));
        }
        return answer(site);
    });
    map<string, string> seen;
    map<string, size_t> times;
    for (const Seen& visit : visits) {
        // The enclosing sites are the site's ancestors.
        REQUIRE(visit.enclosing == visit.depth);
        REQUIRE(visit.enclosing_key == visit.parent_key);
        seen[visit.key] = "depth " + to_string(visit.depth) + " in " + visit.parent_key + ", "
                          + visit.children;
        ++times[visit.key];
    }
    for (auto& kv : seen) {
        kv.second = to_string(times.at(kv.first)) + "x " + kv.second;
    }
    return seen;
}

/// What a walk that queues every site's children must visit: every site the manager does not
/// consider trivial, once each.
static set<string> manager_sites(const DecompositionPair& pair) {
    set<string> sites;
    pair.manager.for_each_snarl_preorder([&](const Snarl* snarl) {
        if (!pair.manager.is_trivial(snarl, pair.graph)) {
            sites.insert(bounds_key(pair.graph, bounds_of(pair.graph, *snarl)));
        }
    });
    return sites;
}

/// The children of `snarl` as the manager's own lookups give them: for each way in to a child
/// snarl that the manager maps back to that child, the chain of the child.
static string manager_children(const DecompositionPair& pair, const Snarl* snarl) {
    SiteChildren children;
    children.known = true;
    for (const Snarl* child : pair.manager.children_of(snarl)) {
        const Chain* chain = pair.manager.chain_of(child);
        const bool in_chain = chain != nullptr && !chain->empty();
        const Visit first = in_chain ? get_start_of(*chain) : child->start();
        const Visit last = in_chain ? get_end_of(*chain) : child->end();
        children.chains.push_back(ChildChain{pair.graph.get_handle(first.node_id(), first.backward()),
                                             pair.graph.get_handle(last.node_id(), last.backward())});
        for (const way_in_t& way_in : {way_in_t(child->start().node_id(), child->start().backward()),
                                     way_in_t(child->end().node_id(), !child->end().backward())}) {
            if (pair.manager.into_which_snarl(way_in.first, way_in.second) == child) {
                children.entries.emplace_back(way_in, children.chains.size() - 1);
            }
        }
    }
    return describe_children(pair.graph, children);
}

/// Check the walk over `pair` in every mode, and against the other implementation unless the
/// decomposition holds something the two present differently.
static void check_walks(const DecompositionPair& pair, size_t window) {
    auto all = [](const net_handle_t&) { return true; };
    auto none = [](const net_handle_t&) { return false; };

    map<string, string> adapter_sites = walk_sites(pair.adapter, pair.graph,
                                                   GraphCaller::RecurseAlways, window, all);
    // Every site the manager has, each once.
    set<string> keys;
    for (const auto& kv : adapter_sites) {
        keys.insert(kv.first);
        REQUIRE(kv.second.substr(0, 3) == "1x ");
    }
    REQUIRE(keys == manager_sites(pair));
    // What each site holds, as the manager's own lookups give it.
    pair.manager.for_each_snarl_preorder([&](const Snarl* snarl) {
        if (pair.manager.is_trivial(snarl, pair.graph)) {
            return;
        }
        const string key = bounds_key(pair.graph, bounds_of(pair.graph, *snarl));
        const string& description = adapter_sites.at(key);
        REQUIRE(description.substr(description.find(", ") + 2) == manager_children(pair, snarl));
    });

    // A walk that queues the children of failed calls, where every call fails, visits the same
    // sites; one that queues none visits only the top-level sites.
    REQUIRE(walk_sites(pair.adapter, pair.graph, GraphCaller::RecurseOnFail, window, none)
            == adapter_sites);
    map<string, string> top_level = walk_sites(pair.adapter, pair.graph,
                                               GraphCaller::RecurseNever, window, all);
    for (const auto& kv : top_level) {
        REQUIRE(kv.second.find("depth 0 ") != string::npos);
    }
    size_t roots = 0;
    for (const auto& kv : adapter_sites) {
        roots += kv.second.find("depth 0 ") != string::npos ? 1 : 0;
    }
    REQUIRE(top_level.size() == roots);

    if (!pair.has_known_difference()) {
        REQUIRE(walk_sites(pair.distance_index, pair.graph, GraphCaller::RecurseAlways, window,
                           all) == adapter_sites);
    }
}

/// Describe where each node of the graph lies: the chain it is in and the sites that hold it,
/// innermost first, each named whichever way round it is read.
static map<nid_t, string> node_placements(const SnarlDecomposition& decomposition,
                                          const HandleGraph& graph) {
    map<nid_t, string> out;
    graph.for_each_handle([&](const handle_t& handle) {
        const nid_t id = graph.get_id(handle);
        const NodePlacement place = placement_of_node(decomposition, graph, id);
        string text = "chain " + bounds_key(graph, place.chain) + " in";
        if (decomposition.is_root(place.site)) {
            text += " root";
        }
        for (net_handle_t here = place.site; !decomposition.is_root(here);
             here = enclosing_site(decomposition, here)) {
            text += " " + bounds_key(graph, oriented_ends(decomposition, graph, here));
        }
        out[id] = text;
    });
    return out;
}

TEST_CASE("placement_of_node gives each node's chain and sites on both implementations",
          "[site_walker]") {

    SECTION("Three nested snarls") {
        VG graph;
        Node* n1 = graph.create_node("GCA");
        Node* n2 = graph.create_node("T");
        Node* n3 = graph.create_node("G");
        Node* n4 = graph.create_node("CTGA");
        Node* n5 = graph.create_node("GCA");
        Node* n6 = graph.create_node("T");
        Node* n7 = graph.create_node("G");
        Node* n8 = graph.create_node("CTGA");
        graph.create_edge(n1, n2);
        graph.create_edge(n1, n8);
        graph.create_edge(n2, n3);
        graph.create_edge(n2, n6);
        graph.create_edge(n3, n4);
        graph.create_edge(n3, n5);
        graph.create_edge(n4, n5);
        graph.create_edge(n5, n7);
        graph.create_edge(n6, n7);
        graph.create_edge(n7, n8);
        IntegratedSnarlFinder finder(graph);
        DecompositionPair pair(graph, finder);
        const map<nid_t, string> placed = node_placements(pair.adapter, graph);
        REQUIRE(placed == node_placements(pair.distance_index, graph));
        // A node that bounds a site is in that site's chain, held by the chain's parent.
        REQUIRE(placed.at(1) == "chain 1+/8+ in root");
        REQUIRE(placed.at(8) == "chain 1+/8+ in root");
        REQUIRE(placed.at(2) == "chain 2+/7+ in 1+/8+");
        REQUIRE(placed.at(7) == "chain 2+/7+ in 1+/8+");
        REQUIRE(placed.at(3) == "chain 3+/5+ in 2+/7+ 1+/8+");
        REQUIRE(placed.at(5) == "chain 3+/5+ in 2+/7+ 1+/8+");
        // A node that bounds no site is a chain of its own, inside the innermost site.
        REQUIRE(placed.at(4) == "chain 4+/4+ in 3+/5+ 2+/7+ 1+/8+");
        REQUIRE(placed.at(6) == "chain 6+/6+ in 2+/7+ 1+/8+");

        // A chain of one node has a key, and it differs from its neighbours'.
        for (const SnarlDecomposition* decomposition :
             {(const SnarlDecomposition*)&pair.adapter,
              (const SnarlDecomposition*)&pair.distance_index}) {
            const ChildChain four = placement_of_node(*decomposition, graph, 4).chain;
            REQUIRE(graph.get_id(four.start) == 4);
            REQUIRE(graph.get_id(four.end) == 4);
            REQUIRE(chain_key_of(graph, four) == 4);
            REQUIRE(chain_key_of(graph, four)
                    != chain_key_of(graph, placement_of_node(*decomposition, graph, 3).chain));
            REQUIRE(chain_key_of(graph, placement_of_node(*decomposition, graph, 6).chain)
                    != chain_key_of(graph, placement_of_node(*decomposition, graph, 2).chain));
        }
    }

    SECTION("Random graphs") {
        std::default_random_engine generator(test_seed_source());
        size_t compared = 0;
        size_t nested = 0;
        for (double chain_flip_probability : {0.0, 0.5}) {
            for (size_t repeat = 0; repeat < 50; repeat++) {
                size_t bases = std::uniform_int_distribution<size_t>(50, 300)(generator);
                size_t variant_bases = std::uniform_int_distribution<size_t>(1, bases / 20)(generator);
                size_t variant_count = std::uniform_int_distribution<size_t>(1, bases / 30)(generator);
                VG base_graph;
                random_graph(bases, variant_bases, variant_count, &base_graph);
                bdsg::HashGraph graph = randomly_flipped_nodes(base_graph, 0.5, generator);
                IntegratedSnarlFinder base_finder(graph);
                SnarlDecompositionFuzzer finder(&graph, &base_finder, chain_flip_probability,
                                                generator);
                DecompositionPair pair(graph, finder);
                const map<nid_t, string> placed = node_placements(pair.adapter, graph);
                REQUIRE(placed.size() == graph.get_node_count());
                if (!pair.has_known_difference()) {
                    REQUIRE(placed == node_placements(pair.distance_index, graph));
                    ++compared;
                }
                for (const auto& entry : placed) {
                    nested += entry.second.find(" root") == string::npos ? 1 : 0;
                }
            }
        }
        // The comparison is not vacuous.
        REQUIRE(compared > 10);
        REQUIRE(nested > 0);
    }
}

/// Get the bounds of the site or chain `net`, read start to end as `decomposition` itself orients
/// it.
static pair<handle_t, handle_t> own_ends(const SnarlDecomposition& decomposition,
                                         const HandleGraph& graph, const net_handle_t& net) {
    return site_bounds(decomposition, graph,
                       decomposition.starts_at(net) == SnarlDecomposition::END
                           ? decomposition.flip(net)
                           : net);
}

/// Describe how the caller reads every site of `decomposition`, by the site's key: its bounds as
/// `oriented_ends` reads them, its chain as `chain_ends` reads it with the chain's key, and its
/// child chains, the ways in to its child sites and the child sites, each in the order
/// `site_children` gives them.
static map<string, string> site_readings(const SnarlDecomposition& decomposition,
                                         const HandleGraph& graph) {
    map<string, string> out;
    auto text = [&](const handle_t& start, const handle_t& end) {
        return handle_text(graph, start) + "/" + handle_text(graph, end);
    };
    function<void(const net_handle_t&)> read = [&](const net_handle_t& site) {
        const auto [start, end] = oriented_ends(decomposition, graph, site);
        // Turned round, the site reads the same way.
        REQUIRE(oriented_ends(decomposition, graph, decomposition.flip(site))
                == make_pair(start, end));
        const ChildChain chain = chain_of_site(decomposition, graph, site);
        // The chain is read from its lower end node, and the site the way the chain is: turned
        // round from the way the decomposition orients it where the chain is.
        REQUIRE(graph.get_id(chain.start) <= graph.get_id(chain.end));
        REQUIRE(boundary_ids(decomposition, graph, site)
                == make_pair(min(graph.get_id(start), graph.get_id(end)),
                             max(graph.get_id(start), graph.get_id(end))));
        const pair<handle_t, handle_t> own = own_ends(decomposition, graph, site);
        const pair<handle_t, handle_t> own_chain =
            own_ends(decomposition, graph, decomposition.get_parent(site));
        const bool chain_turned = make_pair(chain.start, chain.end) != own_chain;
        REQUIRE(make_pair(start, end)
                == (chain_turned ? make_pair(graph.flip(own.second), graph.flip(own.first)) : own));
        string reading = text(start, end) + " in chain " + text(chain.start, chain.end) + " key "
                         + to_string(chain_key_of(graph, chain)) + ", chains";
        vector<net_handle_t> children;
        const SiteChildren held = site_children(decomposition, graph, site, start, end, &children);
        REQUIRE(held.known);
        REQUIRE(!held.reversed);
        for (const ChildChain& child_chain : held.chains) {
            reading += " " + text(child_chain.start, child_chain.end);
        }
        reading += ", ways in";
        for (const auto& entry : held.entries) {
            reading += " " + to_string(entry.first.first) + (entry.first.second ? "-" : "+") + ">"
                       + to_string(entry.second);
        }
        reading += ", sites";
        for (const net_handle_t& child : children) {
            const auto [child_start, child_end] = oriented_ends(decomposition, graph, child);
            reading += " " + text(child_start, child_end);
        }
        out[bounds_key(graph, make_pair(start, end))] = reading;
        for (const net_handle_t& child : children) {
            read(child);
        }
    };
    for (const net_handle_t& site : top_level_sites(decomposition)) {
        read(site);
    }
    return out;
}

/// Describe the way `decomposition` itself orients each of its sites, by the site's key.
static map<string, string> site_orientations(const SnarlDecomposition& decomposition,
                                             const HandleGraph& graph) {
    map<string, string> out;
    function<void(const net_handle_t&)> read = [&](const net_handle_t& site) {
        const pair<handle_t, handle_t> bounds = own_ends(decomposition, graph, site);
        out[bounds_key(graph, bounds)] =
            handle_text(graph, bounds.first) + "/" + handle_text(graph, bounds.second);
        for (const net_handle_t& chain : child_chains(decomposition, site)) {
            for (const net_handle_t& child : child_sites(decomposition, chain)) {
                read(child);
            }
        }
    };
    for (const net_handle_t& site : top_level_sites(decomposition)) {
        read(site);
    }
    return out;
}

TEST_CASE("A site and its children are read one way, whichever way a decomposition orients its "
          "chains",
          "[site_walker]") {

    SECTION("Three nested snarls, with each chain turned round") {
        NestedGraph nested;
        const HandleGraph& graph = nested.graph;
        IntegratedSnarlFinder base_finder(graph);
        const vector<unordered_set<nid_t>> turns{
            {}, {1, 8}, {2, 7}, {3, 5}, {1, 8, 2, 7}, {2, 7, 3, 5}, {1, 8, 2, 7, 3, 5}};
        set<string> inner_orientations;
        for (const unordered_set<nid_t>& turned : turns) {
            SnarlDecompositionFuzzer finder(&graph, &base_finder, turned);
            DecompositionPair pair(graph, finder);
            for (const SnarlDecomposition* decomposition :
                 {(const SnarlDecomposition*)&pair.adapter,
                  (const SnarlDecomposition*)&pair.distance_index}) {
                const map<string, string> readings = site_readings(*decomposition, graph);
                REQUIRE(readings.size() == 3);
                REQUIRE(readings.at("1+/8+")
                        == "1+/8+ in chain 1+/8+ key 1, chains 2+/7+, ways in 2+>0 7->0, sites 2+/7+");
                REQUIRE(readings.at("2+/7+")
                        == "2+/7+ in chain 2+/7+ key 2, chains 3+/5+, ways in 3+>0 5->0, sites 3+/5+");
                REQUIRE(readings.at("3+/5+")
                        == "3+/5+ in chain 3+/5+ key 3, chains, ways in, sites");
            }
            inner_orientations.insert(site_orientations(pair.distance_index, graph).at("3+/5+"));
        }
        // The decompositions did orient the innermost site both ways.
        REQUIRE(inner_orientations == set<string>{"3+/5+", "5-/3-"});
    }

    SECTION("A chain of two sites inside a site, turned round") {
        // Site 1 to 8 holds the chain 2 to 6, of the sites 2 to 4 and 4 to 6, and node 7 beside
        // it.
        VG graph;
        vector<Node*> nodes;
        for (const char* sequence : {"GCA", "T", "G", "CTGA", "A", "T", "G", "CTGA"}) {
            nodes.push_back(graph.create_node(sequence));
        }
        for (const auto& [from, to] : vector<pair<int, int>>{
                 {1, 2}, {1, 7}, {2, 3}, {2, 4}, {3, 4}, {4, 5}, {4, 6}, {5, 6}, {6, 8}, {7, 8}}) {
            graph.create_edge(nodes[from - 1], nodes[to - 1]);
        }
        IntegratedSnarlFinder base_finder(graph);
        set<string> chain_orders;
        for (const unordered_set<nid_t>& turned :
             vector<unordered_set<nid_t>>{{}, {2, 6}, {1, 8}, {1, 8, 2, 6}}) {
            SnarlDecompositionFuzzer finder(&graph, &base_finder, turned);
            DecompositionPair pair(graph, finder);
            for (const SnarlDecomposition* decomposition :
                 {(const SnarlDecomposition*)&pair.adapter,
                  (const SnarlDecomposition*)&pair.distance_index}) {
                const map<string, string> readings = site_readings(*decomposition, graph);
                REQUIRE(readings.size() == 3);
                // The sites of the chain come from its lower end, 2 to 4 first.
                REQUIRE(readings.at("1+/8+")
                        == "1+/8+ in chain 1+/8+ key 1, chains 2+/6+, "
                           "ways in 2+>0 4+>0 4->0 6->0, sites 2+/4+ 4+/6+");
                REQUIRE(readings.at("2+/4+")
                        == "2+/4+ in chain 2+/6+ key 2, chains, ways in, sites");
                REQUIRE(readings.at("4+/6+")
                        == "4+/6+ in chain 2+/6+ key 2, chains, ways in, sites");
            }
            // The order the distance index itself lists the chain's two sites in.
            const net_handle_t top = top_level_sites(pair.distance_index).front();
            string order;
            for (const net_handle_t& chain : child_chains(pair.distance_index, top)) {
                for (const net_handle_t& child : child_sites(pair.distance_index, chain)) {
                    order += bounds_key(graph, site_bounds(pair.distance_index, graph, child)) + " ";
                }
            }
            chain_orders.insert(order);
        }
        // The decompositions did list the chain's sites in both orders.
        REQUIRE(chain_orders == set<string>{"2+/4+ 4+/6+ ", "4+/6+ 2+/4+ "});
    }

    SECTION("Two chains inside a site, listed in either order") {
        // Site 1 to 8 holds the chain of the site 2 to 4 and the chain of the site 5 to 7.
        VG graph;
        vector<Node*> nodes;
        for (const char* sequence : {"GCA", "T", "G", "CTGA", "A", "T", "G", "CTGA"}) {
            nodes.push_back(graph.create_node(sequence));
        }
        for (const auto& [from, to] : vector<pair<int, int>>{
                 {1, 2}, {1, 5}, {2, 3}, {2, 4}, {3, 4}, {4, 8}, {5, 6}, {5, 7}, {6, 7}, {7, 8}}) {
            graph.create_edge(nodes[from - 1], nodes[to - 1]);
        }
        IntegratedSnarlFinder base_finder(graph);
        set<string> chain_orders;
        for (const unordered_set<nid_t>& turned : vector<unordered_set<nid_t>>{
                 {}, {1, 8}, {2, 4}, {5, 7}, {1, 8, 2, 4}, {1, 8, 2, 4, 5, 7}}) {
            SnarlDecompositionFuzzer finder(&graph, &base_finder, turned);
            DecompositionPair pair(graph, finder);
            for (const SnarlDecomposition* decomposition :
                 {(const SnarlDecomposition*)&pair.adapter,
                  (const SnarlDecomposition*)&pair.distance_index}) {
                const map<string, string> readings = site_readings(*decomposition, graph);
                REQUIRE(readings.size() == 3);
                // The chain that starts at the lower node comes first.
                REQUIRE(readings.at("1+/8+")
                        == "1+/8+ in chain 1+/8+ key 1, chains 2+/4+ 5+/7+, "
                           "ways in 2+>0 4->0 5+>1 7->1, sites 2+/4+ 5+/7+");
                REQUIRE(readings.at("2+/4+")
                        == "2+/4+ in chain 2+/4+ key 2, chains, ways in, sites");
                REQUIRE(readings.at("5+/7+")
                        == "5+/7+ in chain 5+/7+ key 5, chains, ways in, sites");
            }
            // The order the distance index itself lists the two chains in.
            const net_handle_t top = top_level_sites(pair.distance_index).front();
            string order;
            for (const net_handle_t& chain : child_chains(pair.distance_index, top)) {
                order += bounds_key(graph, site_bounds(pair.distance_index, graph, chain)) + " ";
            }
            chain_orders.insert(order);
        }
        // The decompositions did list the chains in both orders.
        REQUIRE(chain_orders == set<string>{"2+/4+ 5+/7+ ", "5+/7+ 2+/4+ "});
    }

    SECTION("A chain whose node IDs do not rise along it") {
        // Site 1 to 8 holds the chain from node 2 through node 6 to node 4: its sites are 2 to 6
        // and 6 to 4. The second runs down the node IDs, and is still read the way the chain is.
        VG graph;
        vector<Node*> nodes;
        for (const char* sequence : {"GCA", "T", "G", "CTGA", "A", "T", "G", "CTGA"}) {
            nodes.push_back(graph.create_node(sequence));
        }
        for (const auto& [from, to] : vector<pair<int, int>>{
                 {1, 2}, {1, 7}, {2, 3}, {2, 6}, {3, 6}, {6, 5}, {6, 4}, {5, 4}, {4, 8}, {7, 8}}) {
            graph.create_edge(nodes[from - 1], nodes[to - 1]);
        }
        IntegratedSnarlFinder base_finder(graph);
        set<string> adapter_orientations;
        for (const unordered_set<nid_t>& turned :
             vector<unordered_set<nid_t>>{{}, {2, 4}, {1, 8}, {1, 8, 2, 4}}) {
            SnarlDecompositionFuzzer finder(&graph, &base_finder, turned);
            DecompositionPair pair(graph, finder);
            for (const SnarlDecomposition* decomposition :
                 {(const SnarlDecomposition*)&pair.adapter,
                  (const SnarlDecomposition*)&pair.distance_index}) {
                const map<string, string> readings = site_readings(*decomposition, graph);
                REQUIRE(readings.size() == 3);
                REQUIRE(readings.at("1+/8+")
                        == "1+/8+ in chain 1+/8+ key 1, chains 2+/4+, "
                           "ways in 2+>0 4->0 6+>0 6->0, sites 2+/6+ 6+/4+");
                REQUIRE(readings.at("2+/6+")
                        == "2+/6+ in chain 2+/4+ key 2, chains, ways in, sites");
                REQUIRE(readings.at("4-/6-")
                        == "6+/4+ in chain 2+/4+ key 2, chains, ways in, sites");
            }
            adapter_orientations.insert(site_orientations(pair.adapter, graph).at("2+/6+"));
        }
        // Half the chain's sites run up the node IDs either way, so the manager keeps the
        // direction the finder gave the chain, and the two decompositions each oriented it both
        // ways.
        REQUIRE(adapter_orientations == set<string>{"2+/6+", "6-/2-"});
    }

    SECTION("Random graphs") {
        std::default_random_engine generator(test_seed_source());
        size_t compared = 0;
        size_t turned = 0;
        for (double chain_flip_probability : {0.0, 0.5}) {
            for (size_t repeat = 0; repeat < 100; repeat++) {
                size_t bases = std::uniform_int_distribution<size_t>(50, 300)(generator);
                size_t variant_bases = std::uniform_int_distribution<size_t>(1, bases / 20)(generator);
                size_t variant_count = std::uniform_int_distribution<size_t>(1, bases / 30)(generator);
                VG base_graph;
                random_graph(bases, variant_bases, variant_count, &base_graph);
                bdsg::HashGraph graph = randomly_flipped_nodes(base_graph, 0.5, generator);
                IntegratedSnarlFinder base_finder(graph);
                SnarlDecompositionFuzzer finder(&graph, &base_finder, chain_flip_probability,
                                                generator);
                DecompositionPair pair(graph, finder);
                if (pair.has_known_difference()) {
                    continue;
                }
                REQUIRE(site_readings(pair.distance_index, graph)
                        == site_readings(pair.adapter, graph));
                ++compared;
                // Count the sites the two orient differently, which the readings must not show.
                const map<string, string> adapter_way = site_orientations(pair.adapter, graph);
                const map<string, string> index_way = site_orientations(pair.distance_index, graph);
                for (const auto& [key, way] : adapter_way) {
                    turned += index_way.at(key) != way ? 1 : 0;
                }
            }
        }
        // The comparison is not vacuous: the two did orient sites differently.
        REQUIRE(compared > 100);
        REQUIRE(turned > 100);
    }
}

TEST_CASE("SiteWalker calls top-level sites that share their lower node in one order",
          "[site_walker]") {
    // The chain runs from node 5 through node 2 to node 7, so node 2 is the lower boundary node of
    // both its sites, 5 to 2 and 2 to 7.
    bdsg::HashGraph graph;
    for (nid_t id = 1; id <= 7; ++id) {
        graph.create_handle("ACGT", id);
    }
    for (const auto& [from, to] : vector<pair<nid_t, nid_t>>{
             {5, 3}, {5, 4}, {3, 2}, {4, 2}, {2, 1}, {2, 6}, {1, 7}, {6, 7}}) {
        graph.create_edge(graph.get_handle(from), graph.get_handle(to));
    }
    IntegratedSnarlFinder base_finder(graph);
    set<string> listed_orders;
    for (const unordered_set<nid_t>& turned : vector<unordered_set<nid_t>>{{}, {5, 7}}) {
        SnarlDecompositionFuzzer finder(&graph, &base_finder, turned);
        DecompositionPair both(graph, finder);
        for (const SnarlDecomposition* decomposition :
             {(const SnarlDecomposition*)&both.adapter,
              (const SnarlDecomposition*)&both.distance_index}) {
            // One batch holds both sites, so one thread calls them in the walk's order.
            vector<pair<nid_t, nid_t>> called;
            SiteWalker walker(*decomposition, graph);
            walker.walk(GraphCaller::RecurseNever, 1000, false, [&](const net_handle_t& site) {
                called.push_back(boundary_ids(*decomposition, graph, site));
                return true;
            });
            REQUIRE(called == vector<pair<nid_t, nid_t>>{{2, 5}, {2, 7}});
        }
        string listed;
        for (const net_handle_t& site : top_level_sites(both.distance_index)) {
            const pair<nid_t, nid_t> ids = boundary_ids(both.distance_index, graph, site);
            listed += to_string(ids.first) + ":" + to_string(ids.second) + " ";
        }
        listed_orders.insert(listed);
    }
    // The decompositions did list the two sites in both orders.
    REQUIRE(listed_orders == set<string>{"2:5 2:7 ", "2:7 2:5 "});
}

TEST_CASE("chain_key_of gives different chains different keys", "[site_walker]") {
    // Pick node IDs for two chains that a hash of both boundary IDs, first * 1000003 ^ last,
    // would map to one key.
    const nid_t first_end = 3;
    const nid_t second_end = (1 * 1000003) ^ (2 * 1000003) ^ first_end;
    REQUIRE(((1 * 1000003) ^ first_end) == ((2 * 1000003) ^ second_end));
    bdsg::HashGraph graph;
    const ChildChain first{graph.create_handle("A", 1), graph.create_handle("C", first_end)};
    const ChildChain second{graph.create_handle("G", 2), graph.create_handle("T", second_end)};
    REQUIRE(chain_key_of(graph, first) != chain_key_of(graph, second));
}

TEST_CASE("SiteWalker visits the same sites on both implementations", "[site_walker]") {

    SECTION("Three nested snarls") {
        VG graph;
        Node* n1 = graph.create_node("GCA");
        Node* n2 = graph.create_node("T");
        Node* n3 = graph.create_node("G");
        Node* n4 = graph.create_node("CTGA");
        Node* n5 = graph.create_node("GCA");
        Node* n6 = graph.create_node("T");
        Node* n7 = graph.create_node("G");
        Node* n8 = graph.create_node("CTGA");
        graph.create_edge(n1, n2);
        graph.create_edge(n1, n8);
        graph.create_edge(n2, n3);
        graph.create_edge(n2, n6);
        graph.create_edge(n3, n4);
        graph.create_edge(n3, n5);
        graph.create_edge(n4, n5);
        graph.create_edge(n5, n7);
        graph.create_edge(n6, n7);
        graph.create_edge(n7, n8);
        IntegratedSnarlFinder finder(graph);
        DecompositionPair pair(graph, finder);
        check_walks(pair, 0);
        check_walks(pair, 4);
        map<string, string> sites = walk_sites(pair.adapter, graph, GraphCaller::RecurseAlways, 0,
                                               [](const net_handle_t&) { return true; });
        REQUIRE(sites.size() == 3);
        REQUIRE(sites.at("1+/8+") == "1x depth 0 in root, known 2+>2:7 7->2:7");
        REQUIRE(sites.at("2+/7+") == "1x depth 1 in 1+/8+, known 3+>3:5 5->3:5");
        REQUIRE(sites.at("3+/5+") == "1x depth 2 in 2+/7+, known");
    }

    SECTION("Random graphs") {
        std::default_random_engine generator(test_seed_source());
        for (double chain_flip_probability : {0.0, 0.5}) {
            for (size_t repeat = 0; repeat < 50; repeat++) {
                size_t bases = std::uniform_int_distribution<size_t>(50, 300)(generator);
                size_t variant_bases = std::uniform_int_distribution<size_t>(1, bases / 20)(generator);
                size_t variant_count = std::uniform_int_distribution<size_t>(1, bases / 30)(generator);
                VG base_graph;
                random_graph(bases, variant_bases, variant_count, &base_graph);
                bdsg::HashGraph graph = randomly_flipped_nodes(base_graph, 0.5, generator);
                IntegratedSnarlFinder base_finder(graph);
                SnarlDecompositionFuzzer finder(&graph, &base_finder, chain_flip_probability,
                                                generator);
                DecompositionPair pair(graph, finder);
                check_walks(pair, repeat % 2 == 0 ? 0 : 16);
            }
        }
    }
}

}
}
