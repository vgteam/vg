#ifndef VG_UNITTEST_POSITIONED_NESTED_GRAPH_HPP_INCLUDED
#define VG_UNITTEST_POSITIONED_NESTED_GRAPH_HPP_INCLUDED

/** \file
 * The nested fixture graph with a reference path, its positions and its sites, for tests of code
 * that places sites on the reference.
 */

#include <string>
#include <utility>
#include <vector>

#include <bdsg/overlays/path_position_overlays.hpp>

#include "../../../src/integrated_snarl_finder.hpp"
#include "../../edit_snarl_decomposition_overlay.hpp"
#include "decomposition_pair.hpp"
#include "nested_graph.hpp"

namespace vg {
namespace unittest {

using namespace std;

/// `NestedGraph` with paths over it, their positions, and the overlay of its sites.
struct PositionedNestedGraph {
    NestedGraph nested;
    /// The nodes of the path "ref": every node but 6.
    const vector<nid_t> ref_nodes{1, 2, 3, 4, 5, 7, 8};
    IntegratedSnarlFinder finder;
    DecompositionPair pair;
    bdsg::PositionOverlay graph;
    EditSnarlDecompositionOverlay sites;

    /// Make the graph with the path "ref" and the paths `others`, each a name and its nodes, which
    /// it visits forward.
    explicit PositionedNestedGraph(const vector<std::pair<string, vector<nid_t>>>& others = {}) :
        finder(nested.graph), pair(nested.graph, finder), graph(&with_paths(others)),
        sites(pair.adapter, nested.graph) {}

    /// Get the walk that visits `nodes` forward.
    Traversal walk(const vector<nid_t>& nodes) const {
        Traversal visits;
        for (nid_t id : nodes) {
            visits.push_back(nested.handle(id));
        }
        return visits;
    }

    /// Get the site from node `start` to node `end`.
    net_handle_t site(nid_t start, nid_t end) const {
        return find_snarl(sites, nested.graph, start, end);
    }

private:
    /// Add the paths to the graph, and return it.
    VG& with_paths(const vector<std::pair<string, vector<nid_t>>>& others) {
        auto add = [&](const string& name, const vector<nid_t>& nodes) {
            const path_handle_t path = nested.graph.create_path_handle(name);
            for (nid_t id : nodes) {
                nested.graph.append_step(path, nested.handle(id));
            }
        };
        add("ref", ref_nodes);
        for (const auto& [name, nodes] : others) {
            add(name, nodes);
        }
        return nested.graph;
    }
};

}
}

#endif
