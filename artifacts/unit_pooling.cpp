#include "unit_pooling.hpp"
#include "assembly_proposer_internal.hpp"
#include "edit_snarl_decomposition_overlay.hpp"
#include "site_read_source.hpp"
#include "staged_site.hpp"

#include <algorithm>
#include <array>
#include <cstdint>
#include <functional>
#include <iomanip>
#include <iostream>
#include <map>
#include <numeric>
#include <optional>
#include <ostream>
#include <set>
#include <sstream>
#include <string>
#include <string_view>
#include <unordered_map>
#include <unordered_set>
#include <utility>
#include <vector>

namespace vg::multipass {

using namespace std;

/// Return the index in `selected` of the first site of the unit named `name` (its first site's id
/// made safe for a file name), where `root` gives each selected site's unit, or nothing where no
/// unit has that name. Where two units have the name, return the later one.
static optional<size_t> unit_named(std::string_view name, const vector<StagedSite*>& sites,
                                   const vector<size_t>& selected,
                                   const function<size_t(size_t)>& root) {
    optional<size_t> found;
    for (size_t k = 0; k < selected.size(); ++k) {
        if (root(k) == k && file_safe(sites[selected[k]]->id) == name) {
            found = k;
        }
    }
    return found;
}

/// Return the bases of the nodes in `nodes` that `aln` visits, each node counted once. This is the
/// measure by which a read is taken into a unit.
static size_t bases_on_nodes(const HandleGraph& graph, const Alignment& aln,
                             const unordered_set<nid_t>& nodes) {
    unordered_set<nid_t> visited;
    size_t bases = 0;
    for (const Mapping& mapping : aln.path().mapping()) {
        const nid_t id = mapping.position().node_id();
        if (nodes.contains(id) && visited.insert(id).second) {
            bases += graph.get_length(graph.get_handle(id));
        }
    }
    return bases;
}

/// Widen the stretch of reference path that `unit` covers to the bound nodes of `site`, where
/// they are on the site's reference path. The unit takes the path of the first site placed on
/// one. A site on another path leaves the unit's stretch as it is.
static void widen_to_site(const PathPositionHandleGraph& graph,
                          const EditSnarlDecompositionOverlay& decomposition,
                          const StagedSite& site, PoolUnit& unit) {
    if (site.reference.no_reference || !graph.has_path(site.reference.path_name)) {
        return;
    }
    const path_handle_t path = graph.get_path_handle(site.reference.path_name);
    for (const handle_t& bound : {decomposition.get_site_start(site.net),
                                  decomposition.get_site_end(site.net)}) {
        graph.for_each_step_on_handle(bound, [&](const step_handle_t& step) {
            if (graph.get_path_handle_of_step(step) != path) {
                return;
            }
            const int64_t at = graph.get_position_of_step(step);
            const int64_t after = at + (int64_t)graph.get_length(bound);
            if (unit.path.empty()) {
                unit.path = site.reference.path_name;
                unit.start = at;
                unit.end = after;
            } else if (unit.path == site.reference.path_name) {
                unit.start = std::min(unit.start, at);
                unit.end = std::max(unit.end, after);
            }
        });
    }
}

/// Count the reads that link each pair of units, keyed (a, b): the reads named in `primaries[b]`,
/// the reads of unit b, that have a secondary record on unit a's nodes, named in
/// `secondaries[a]`. A read that is also one of unit a's own reads links nothing.
static map<pair<size_t, size_t>, size_t> count_links(const vector<unordered_set<string>>& secondaries,
                                                     const vector<unordered_set<string>>& primaries) {
    unordered_map<string, vector<size_t>> holders;
    for (size_t u = 0; u < primaries.size(); ++u) {
        for (const string& name : primaries[u]) {
            holders[name].push_back(u);
        }
    }
    map<pair<size_t, size_t>, size_t> links;
    for (size_t a = 0; a < secondaries.size(); ++a) {
        for (const string& name : secondaries[a]) {
            const auto found = holders.find(name);
            if (found == holders.end() || primaries[a].contains(name)) {
                continue;
            }
            for (const size_t b : found->second) {
                ++links[{a, b}];
            }
        }
    }
    return links;
}

/// Return the names of the units of `pool`, indices in `units`, separated by commas.
static string unit_names(const vector<size_t>& pool, const vector<PoolUnit>& units) {
    string names;
    for (const size_t u : pool) {
        names += (names.empty() ? "" : ", ") + units[u].name;
    }
    return names;
}

vector<size_t> AssemblyProposer::pool_together(const Parts& parts, const vector<StagedSite*>& sites,
                                               const vector<size_t>& selected,
                                               const vector<array<optional<Window>, 2>>& windows,
                                               const function<size_t(size_t)>& root,
                                               const function<void(size_t, size_t)>& join) const {
    vector<size_t> pooled_sites;
    if (options.auto_pool) {
        // The units the reads' secondary records link are made one (`link_units`).
        for (const vector<size_t>& pool : link_units(parts, sites, selected, windows, root)) {
            for (const size_t k : pool) {
                join(pool.front(), k);
                pooled_sites.push_back(k);
            }
        }
    }
    // The units `AssemblyOptions::pools` names are made one, as named by their first sites.
    for (const vector<string>& pool : options.pools) {
        optional<size_t> joined;
        for (const string& name : pool) {
            const optional<size_t> found = unit_named(name, sites, selected, root);
            if (!found.has_value()) {
                cerr << "[vg call] assembly: no unit " << name << " to pool" << endl;
                continue;
            }
            if (joined.has_value()) {
                join(*joined, *found);
            }
            joined = root(*found);
            pooled_sites.push_back(*found);
        }
    }
    return pooled_sites;
}

vector<vector<size_t>> AssemblyProposer::link_units(const Parts& parts, const vector<StagedSite*>& sites,
                                                  const vector<size_t>& selected,
                                                  const vector<array<optional<Window>, 2>>& windows,
                                                  const function<size_t(size_t)>& root) const {
    const PathPositionHandleGraph& graph = *parts.graph;
    // The units as they stand, each as its first site's index in `selected` and its sites'.
    vector<size_t> firsts;
    map<size_t, vector<size_t>> by_root;
    for (size_t k = 0; k < selected.size(); ++k) {
        by_root[root(k)].push_back(k);
    }
    vector<vector<size_t>> unit_sites;
    for (auto& [first, ks] : by_root) {
        firsts.push_back(first);
        unit_sites.push_back(std::move(ks));
    }
    const size_t count = firsts.size();
    if (count < 2) {
        return {};
    }
    vector<unordered_set<nid_t>> nodes(count);
    vector<unordered_set<string>> secondaries(count);
    vector<PoolUnit> described(count);
#pragma omp parallel for schedule(dynamic, 1)
    for (size_t u = 0; u < count; ++u) {
        vector<size_t> members;
        vector<const array<optional<Window>, 2>*> unit_windows;
        for (const size_t k : unit_sites[u]) {
            members.push_back(selected[k]);
            unit_windows.push_back(&windows[k]);
        }
        unordered_set<nid_t> bounds;
        size_t window_nodes = 0;
        nodes[u] = read_nodes(parts, sites, members, unit_windows, nullptr, bounds, window_nodes);
        parts.read_source->for_each_secondary(id_ranges(nodes[u]), [&](const Alignment& aln) {
            if (bases_on_nodes(graph, aln, nodes[u]) >= min_window_bases) {
                secondaries[u].insert(aln.name());
            }
        });
        PoolUnit& unit = described[u];
        unit.name = file_safe(sites[members.front()]->id);
        for (const size_t member : members) {
            widen_to_site(graph, *parts.sites, *sites[member], unit);
        }
    }
    // A GAF with no secondary records links nothing, and its reads are not fetched again.
    if (std::ranges::all_of(secondaries, [](const unordered_set<string>& names) { return names.empty(); })) {
        return {};
    }
    // Each unit's reads, as `prepare` takes them, but by their names only.
    vector<unordered_set<string>> primaries(count);
#pragma omp parallel for schedule(dynamic, 1)
    for (size_t u = 0; u < count; ++u) {
        const vector<pair<nid_t, nid_t>> ranges = id_ranges(nodes[u]);
        auto take = [&](const SiteRead& read) {
            if (bases_on_nodes(graph, *read.aln, nodes[u]) >= min_window_bases) {
                primaries[u].insert(read.aln->name());
            }
        };
        parts.read_source->for_each_read_uncounted(ranges, take);
        parts.read_source->for_each_read_below_floor(ranges, take);
        described[u].reads = primaries[u].size();
    }
    const map<pair<size_t, size_t>, size_t> links = count_links(secondaries, primaries);
    vector<PoolLink> found;
    const vector<vector<size_t>> pools =
        pool_units(described, links, options.pool_link_fraction, options.pool_distance, found);
    if (options.report) {
        for (const PoolLink& link : found) {
            cerr << pool_link_line(described, link) << endl;
        }
    }
    vector<vector<size_t>> out;
    for (const vector<size_t>& pool : pools) {
        vector<size_t> ks;
        for (const size_t u : pool) {
            ks.push_back(firsts[u]);
        }
        if (options.report) {
            cerr << "[vg call] assembly: pooled by their reads' secondary records: "
                 << unit_names(pool, described) << endl;
        }
        out.push_back(std::move(ks));
    }
    return out;
}

optional<int64_t> pool_distance_of(const PoolUnit& a, const PoolUnit& b) {
    if (a.path.empty() || a.path != b.path) {
        return nullopt;
    }
    return std::max<int64_t>({0, b.start - a.end, a.start - b.end});
}

/// Return what the links between units `a` and `b` show (see `pool_units`): their counts each
/// way, their shares of the smaller unit's reads, the units' distance, and whether they pool.
static PoolLink judge_link(const vector<PoolUnit>& units,
                           const map<pair<size_t, size_t>, size_t>& links, size_t a, size_t b,
                           double fraction, int64_t distance) {
    PoolLink link{.a = a, .b = b};
    const auto count = [&links](size_t x, size_t y) {
        const auto at = links.find({x, y});
        return at == links.end() ? size_t(0) : at->second;
    };
    link.a_from_b = count(a, b);
    link.b_from_a = count(b, a);
    const size_t smaller = std::min(units[a].reads, units[b].reads);
    link.a_share = smaller == 0 ? 0.0 : (double)link.a_from_b / (double)smaller;
    link.b_share = smaller == 0 ? 0.0 : (double)link.b_from_a / (double)smaller;
    link.distance = pool_distance_of(units[a], units[b]);
    if (link.a_share < fraction && link.b_share < fraction) {
        link.why_not = "links below the share both ways";
    } else if (link.a_share < fraction || link.b_share < fraction) {
        link.why_not = "links below the share one way";
    } else if (!link.distance.has_value()) {
        link.why_not = "not on one reference path";
    } else if (*link.distance > distance) {
        link.why_not = "too far apart";
    } else {
        link.linked = true;
    }
    return link;
}

vector<vector<size_t>> pool_units(const vector<PoolUnit>& units,
                                  const map<pair<size_t, size_t>, size_t>& links,
                                  double fraction, int64_t distance, vector<PoolLink>& found) {
    found.clear();
    // Each pair with links either way, once.
    std::set<pair<size_t, size_t>> pairs;
    for (const auto& [ends, count] : links) {
        if (count > 0 && ends.first != ends.second) {
            pairs.emplace(std::min(ends.first, ends.second), std::max(ends.first, ends.second));
        }
    }
    vector<size_t> root(units.size());
    std::iota(root.begin(), root.end(), 0);
    std::function<size_t(size_t)> find = [&](size_t x) { return root[x] == x ? x : root[x] = find(root[x]); };
    for (const auto& [a, b] : pairs) {
        PoolLink link = judge_link(units, links, a, b, fraction, distance);
        if (link.linked) {
            root[std::max(find(a), find(b))] = std::min(find(a), find(b));
        }
        found.push_back(std::move(link));
    }
    map<size_t, vector<size_t>> components;
    for (size_t u = 0; u < units.size(); ++u) {
        components[find(u)].push_back(u);
    }
    vector<vector<size_t>> pools;
    for (auto& [first, members] : components) {
        if (members.size() > 1) {
            pools.push_back(std::move(members));
        }
    }
    return pools;
}

string pool_link_line(const vector<PoolUnit>& units, const PoolLink& link) {
    std::ostringstream line;
    line << std::fixed << std::setprecision(3);
    const PoolUnit& a = units[link.a];
    const PoolUnit& b = units[link.b];
    line << "[vg call] assembly: pool links " << a.name << " (" << a.reads << " reads) and " << b.name << " ("
         << b.reads << " reads): " << link.a_from_b << " reads of " << b.name << " with a secondary on "
         << a.name << " (" << link.a_share << " of the smaller unit's reads), " << link.b_from_a
         << " the other way (" << link.b_share << "); distance ";
    if (link.distance.has_value()) {
        line << *link.distance << " bp on " << a.path;
    } else {
        line << "none, on " << (a.path.empty() ? "no path" : a.path) << " and " << (b.path.empty() ? "no path" : b.path);
    }
    line << ": " << (link.linked ? "pooled" : "not pooled, " + link.why_not);
    return line.str();
}

}
