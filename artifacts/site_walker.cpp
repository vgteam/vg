#include "site_walker.hpp"

#include <algorithm>
#include <tuple>
#include <utility>

#include "decomposition_sites.hpp"
#include "parallel_sort.hpp"
#include "site_scheduler.hpp"

namespace vg::multipass {

SiteWalker::SiteWalker(const SnarlDecomposition& decomposition, const HandleGraph& graph) :
    decomposition(decomposition), graph(graph) {
}

namespace {

/**
 * Get the top-level sites of `decomposition` in the order of the lower of each site's two
 * boundary node IDs, and then the higher.
 *
 * A decomposition lists its chains, and the sites of each, in an order of its own. A walk sorts
 * the sites by their lower boundary node, in an order among sites that share one that depends on
 * the order it was given them, so it is given them in an order that is the same from any
 * decomposition. Two sites with both boundary nodes in common, the two snarls of a cycle of two,
 * stay in the decomposition's order; decompositions present a cyclic chain differently anyway.
 */
vector<net_handle_t> top_level_by_nodes(const SnarlDecomposition& decomposition,
                                        const HandleGraph& graph) {
    vector<net_handle_t> sites = top_level_sites(decomposition);
    // Each site's two boundary node IDs and its place in the decomposition's order, which
    // orders the sites the IDs do not, whatever the number of threads sorting.
    using Place = tuple<nid_t, nid_t, size_t>;
    vector<pair<Place, net_handle_t>> keyed(sites.size());
#pragma omp parallel for schedule(static)
    for (size_t i = 0; i < sites.size(); ++i) {
        const pair<nid_t, nid_t> ids = boundary_ids(decomposition, graph, sites[i]);
        keyed[i] = {Place(ids.first, ids.second, i), sites[i]};
    }
    parallel_sort(keyed.begin(), keyed.end(),
                  [](const pair<Place, net_handle_t>& a, const pair<Place, net_handle_t>& b) {
                      return a.first < b.first;
                  });
    for (size_t i = 0; i < sites.size(); ++i) {
        sites[i] = keyed[i].second;
    }
    return sites;
}

/**
 * The forest of the sites in a snarl decomposition.
 *
 * No site is trivial, because `top_level_sites()` and `child_sites()` leave out trivial snarls.
 */
class DecompositionSiteForest : public SiteForest<net_handle_t> {
public:
    /// Show the sites of `decomposition` over `graph`. Neither is owned.
    DecompositionSiteForest(const SnarlDecomposition& decomposition, const HandleGraph& graph) :
        decomposition(decomposition), graph(graph),
        top_level(top_level_by_nodes(decomposition, graph)) {
    }

    nid_t key(const net_handle_t& site) const override {
        return boundary_ids(decomposition, graph, site).first;
    }

    void for_each_top(const function<void(const net_handle_t&)>& iteratee) const override {
        for (const net_handle_t& site : top_level) {
            iteratee(site);
        }
    }

    void for_each_top_parallel(const function<void(const net_handle_t&)>& iteratee) const override {
#pragma omp parallel
        {
#pragma omp single
            {
                for (size_t i = 0; i < top_level.size(); i++) {
#pragma omp task firstprivate(i)
                    {
                        iteratee(top_level[i]);
                    }
                }
            }
        }
    }

    bool is_trivial(const net_handle_t&) const override {
        return false;
    }

    void for_each_child(const net_handle_t& site,
                        const function<void(const net_handle_t&)>& iteratee) const override {
        for (const net_handle_t& chain : child_chains(decomposition, site)) {
            for (const net_handle_t& child : child_sites(decomposition, chain)) {
                iteratee(child);
            }
        }
    }

private:
    const SnarlDecomposition& decomposition;
    const HandleGraph& graph;
    /// The top-level sites, in the order `top_level_by_nodes` gives them.
    const vector<net_handle_t> top_level;
};

}

void SiteWalker::walk(GraphCaller::RecurseType recurse_type, size_t batch_window,
                      bool show_progress,
                      const function<bool(const net_handle_t&)>& call_site) const {
    walk_site_tree<net_handle_t>(DecompositionSiteForest(decomposition, graph), recurse_type,
                                 batch_window, show_progress, call_site);
}

}
