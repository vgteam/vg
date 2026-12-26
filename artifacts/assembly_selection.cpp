#include "assembly_selection.hpp"
#include "assembly_proposer_internal.hpp"
#include "allele_splicer.hpp"
#include "assembly_report.hpp"
#include "materialized_site.hpp"
#include "proposal_step.hpp"
#include "site_read_source.hpp"
#include "site_values.hpp"
#include "strand_window.hpp"
#include "walk_alignment.hpp"

#include <algorithm>
#include <array>
#include <chrono>
#include <functional>
#include <map>
#include <memory>
#include <numeric>
#include <optional>
#include <string>
#include <tuple>
#include <unordered_map>
#include <unordered_set>
#include <utility>
#include <vector>

namespace vg::multipass {

using namespace std;

double local_share(const vector<size_t>& step_lengths, const vector<ReadMarks>& reads,
                   size_t window) {
    // The stretches each step lies in.
    vector<pair<size_t, size_t>> stretches(step_lengths.size());
    size_t at = 0;
    size_t last = 0;
    for (size_t i = 0; i < step_lengths.size(); ++i) {
        const size_t length = std::max<size_t>(step_lengths[i], 1);
        stretches[i] = {at / window, (at + length - 1) / window};
        last = std::max(last, stretches[i].second);
        at += step_lengths[i];
    }
    if (step_lengths.empty()) {
        return 0.0;
    }
    // For each stretch, the reads that visit it and those that have a large indel in it, each
    // counted once.
    vector<size_t> visiting(last + 1, 0);
    vector<size_t> marked(last + 1, 0);
    vector<size_t> seen(last + 1, SIZE_MAX);
    vector<size_t> seen_mark(last + 1, SIZE_MAX);
    for (size_t r = 0; r < reads.size(); ++r) {
        for (const size_t step : reads[r].visited) {
            for (size_t w = stretches[step].first; w <= stretches[step].second; ++w) {
                if (seen[w] != r) {
                    seen[w] = r;
                    ++visiting[w];
                }
            }
        }
        for (const size_t step : reads[r].events) {
            for (size_t w = stretches[step].first; w <= stretches[step].second; ++w) {
                if (seen_mark[w] != r) {
                    seen_mark[w] = r;
                    ++marked[w];
                }
            }
        }
    }
    size_t best = 0;
    for (size_t w = 1; w <= last; ++w) {
        if (marked[w] > marked[best]) {
            best = w;
        }
    }
    return marked[best] == 0 ? 0.0
                             : (double)marked[best] / (double)std::max(visiting[best], marked[best]);
}

vector<size_t> large_indel_mappings(const Alignment& aln) {
    vector<size_t> found;
    for (int m = 0; m < aln.path().mapping_size(); ++m) {
        for (const Edit& edit : aln.path().mapping(m).edit()) {
            const size_t read_bases = (size_t)edit.to_length();
            const size_t graph_bases = (size_t)edit.from_length();
            const size_t indel = read_bases > graph_bases ? read_bases - graph_bases
                                                          : graph_bases - read_bases;
            if (indel >= LARGE_INDEL_MIN_LENGTH) {
                found.push_back((size_t)m);
                break;
            }
        }
    }
    return found;
}

double AssemblyProposer::share_at(const Parts& parts, const AlleleSplicer& splicer,
                                  const StagedSite& site) const {
    const HandleGraph& graph = *parts.graph;
    // Each strand's steps inside the site, and the step each of their nodes first is.
    vector<size_t> lengths[2];
    unordered_map<nid_t, size_t> step_of[2];
    unordered_set<nid_t> inside;
    for (int strand = 0; strand < 2; ++strand) {
        Traversal walk;
        StepSequences steps;
        if (!splicer.strand_walk(site, strand, walk, steps) || walk.size() < 3) {
            continue;
        }
        for (size_t k = 1; k + 1 < walk.size(); ++k) {
            const nid_t id = graph.get_id(walk[k]);
            step_of[strand].try_emplace(id, k - 1);
            lengths[strand].push_back(steps.empty() ? graph.get_length(walk[k]) : steps[k].size());
            inside.insert(id);
        }
    }
    if (inside.empty()) {
        return 0.0;
    }
    const vector<pair<nid_t, nid_t>> ranges = id_ranges(inside);
    // Each read's marks on the steps of the strands it goes to, as for the read sets.
    const array<bool, 2> has{!lengths[0].empty(), !lengths[1].empty()};
    const size_t phase_set = parts.read_strands->phase_set_of(site.record_key);
    vector<ReadMarks> marks[2];
    parts.read_source->for_each_read_uncounted(ranges, [&](const SiteRead& read) {
        const Alignment& aln = *read.aln;
        const array<bool, 2> sets =
            read_sets_of(parts.read_strands->read_strand_of(aln.name()), phase_set, has);
        const vector<size_t> events = large_indel_mappings(aln);
        for (int strand = 0; strand < 2; ++strand) {
            if (!sets[strand]) {
                continue;
            }
            ReadMarks marked;
            for (const Mapping& mapping : aln.path().mapping()) {
                const auto step = step_of[strand].find(mapping.position().node_id());
                if (step != step_of[strand].end()) {
                    marked.visited.push_back(step->second);
                }
            }
            for (const size_t m : events) {
                const auto step = step_of[strand].find(aln.path().mapping((int)m).position().node_id());
                if (step != step_of[strand].end()) {
                    marked.events.push_back(step->second);
                }
            }
            if (!marked.visited.empty()) {
                marks[strand].push_back(std::move(marked));
            }
        }
    });
    return std::max(local_share(lengths[0], marks[0], signal_window),
                    local_share(lengths[1], marks[1], signal_window));
}

optional<SiteRun> chain_run(const HandleGraph& graph, const vector<handle_t>& ends,
                            const unordered_map<handle_t, size_t>& starts,
                            const unordered_set<handle_t>& uncalled,
                            const vector<size_t>& selected, const unordered_set<nid_t>& window,
                            size_t max_bases, SpanRefusal& refusal) {
    const unordered_set<size_t> wanted(selected.begin(), selected.end());
    // From each selected site, the sites passed up to the next selected one, that one last, and
    // the junctions before each.
    unordered_map<size_t, SiteRun> onward;
    unordered_set<size_t> followed;
    bool stopped_uncalled = false;
    for (const size_t from : selected) {
        SiteRun hops;
        size_t at = from;
        while (hops.members.size() <= starts.size()) {
            vector<handle_t> nodes;
            size_t bases = 0;
            size_t found = at;
            const bool reached = walk_to_next_site(
                graph, ends[at], max_bases,
                [&](const handle_t& node) {
                    const auto starting = starts.find(node);
                    if (starting == starts.end() || starting->second == at) {
                        return false;
                    }
                    found = starting->second;
                    return true;
                },
                nodes, bases);
            if (!reached) {
                stopped_uncalled = stopped_uncalled || uncalled.contains(nodes.back());
                break;
            }
            if (!window.contains(graph.get_id(nodes.back()))) {
                break;
            }
            hops.junctions.push_back(std::move(nodes));
            hops.members.push_back(found);
            if (wanted.contains(found)) {
                followed.insert(found);
                onward[from] = std::move(hops);
                break;
            }
            at = found;
        }
    }
    // The run starts at the one selected site no other is followed by, and goes on until every
    // selected site is in it.
    vector<size_t> heads;
    for (const size_t site : selected) {
        if (!followed.contains(site)) {
            heads.push_back(site);
        }
    }
    SiteRun run;
    if (heads.size() == 1) {
        run.members.push_back(heads.front());
        size_t reached = 1;
        for (auto next = onward.find(heads.front()); next != onward.end();
             next = onward.find(run.members.back())) {
            run.members.insert(run.members.end(), next->second.members.begin(),
                               next->second.members.end());
            run.junctions.insert(run.junctions.end(), next->second.junctions.begin(),
                                 next->second.junctions.end());
            if (++reached > selected.size()) {
                break;
            }
        }
        if (reached == selected.size()) {
            return run;
        }
    }
    refusal = stopped_uncalled ? SpanRefusal::uncalled : SpanRefusal::chain;
    return std::nullopt;
}

AssemblyProposer::Selection::Selection() = default;
AssemblyProposer::Selection::Selection(Selection&&) noexcept = default;
AssemblyProposer::Selection& AssemblyProposer::Selection::operator=(Selection&&) noexcept = default;
AssemblyProposer::Selection::~Selection() = default;

AssemblyProposer::Selection AssemblyProposer::select(const Parts& parts,
                                                     const AlleleSplicer& splicer,
                                                     const vector<StagedSite*>& top_level,
                                                     const vector<StagedSite*>& sites) {
    counted = AssemblyCounts();
    counted.sites = sites.size();
    Selection selection;
    if (sites.empty()) {
        return selection;
    }
    selection.held = std::make_unique<Selected>();
    selection.held->splicer = &splicer;
    const PathPositionHandleGraph& graph = *parts.graph;
    StrandWalks& walks = selection.held->walks;
    for (const StagedSite* site : top_level) {
        walks.entered[parts.sites->get_site_start(site->net)] = {site, false};
        walks.entered[graph.flip(parts.sites->get_site_end(site->net))] = {site, true};
    }
    parts.staged_sites->for_each([&](StagedSite& site) {
        if (!site.dropped && site.placement.level == 0 && parts.sites->is_edit(site.net)
            && !site.alleles.walks.empty()
            && parts.phase_table->rendered(site.record_key) != nullptr) {
            for (const handle_t& node : site.alleles.walks.front()) {
                walks.edits_on[graph.get_id(node)].push_back(&site);
            }
        }
    });
    // Select the sites, and find their windows. A site's share and each strand's window do not
    // depend on another's, so they are found on threads: first each site's share, and then each
    // strand's window of each site selected, those of the sites whose shares took longest first,
    // since a site over many megabases takes a minute or more for each strand. The selected sites
    // are then taken in their order.
    vector<char> chosen(sites.size(), 0);
    vector<double> took(sites.size(), 0.0);
#pragma omp parallel for schedule(dynamic, 1)
    for (size_t i = 0; i < sites.size(); ++i) {
        const auto started = std::chrono::steady_clock::now();
        chosen[i] = share_at(parts, splicer, *sites[i]) >= min_share;
        took[i] = std::chrono::duration<double>(std::chrono::steady_clock::now() - started).count();
    }
    vector<pair<size_t, int>> strands;
    for (size_t i = 0; i < sites.size(); ++i) {
        if (chosen[i]) {
            strands.emplace_back(i, 0);
            strands.emplace_back(i, 1);
        }
    }
    std::ranges::stable_sort(strands, std::greater<>(),
                             [&](const pair<size_t, int>& one) { return took[one.first]; });
    vector<array<optional<Window>, 2>> site_windows(sites.size());
#pragma omp parallel for schedule(dynamic, 1)
    for (size_t k = 0; k < strands.size(); ++k) {
        const auto [i, strand] = strands[k];
        site_windows[i][strand] = window_of(parts, splicer, walks, *sites[i], strand);
    }
    vector<unordered_set<nid_t>> site_nodes(sites.size());
#pragma omp parallel for schedule(dynamic, 1)
    for (size_t i = 0; i < sites.size(); ++i) {
        for (int strand = 0; strand < 2; ++strand) {
            if (site_windows[i][strand]) {
                site_nodes[i].insert(site_windows[i][strand]->nodes.begin(),
                                     site_windows[i][strand]->nodes.end());
            }
        }
    }
    vector<size_t> selected;
    vector<array<optional<Window>, 2>> windows;
    vector<unordered_set<nid_t>> window_nodes;
    for (size_t i = 0; i < sites.size(); ++i) {
        if (site_nodes[i].empty()) {
            continue;
        }
        selected.push_back(i);
        windows.push_back(std::move(site_windows[i]));
        window_nodes.push_back(std::move(site_nodes[i]));
    }
    counted.selected = selected.size();
    // The units: the selected sites whose windows share a node, in the order of the sites. Each
    // unit's root is its first site, whatever order its sites are joined in. A window's nodes are
    // runs of consecutive ids (`id_ranges`), so two windows share a node where two of their runs
    // overlap: the runs of every window, sorted by their first ids, are swept once, and a run
    // that starts at or before the end of the furthest-reaching run so far shares a node with it.
    vector<size_t> unit_of(selected.size());
    std::iota(unit_of.begin(), unit_of.end(), 0);
    std::function<size_t(size_t)> root = [&](size_t x) {
        return unit_of[x] == x ? x : unit_of[x] = root(unit_of[x]);
    };
    // Make the units of the selected sites `x` and `y` one, named by the lower of their roots.
    auto join = [&](size_t x, size_t y) {
        const size_t a = root(x);
        const size_t b = root(y);
        if (a != b) {
            unit_of[std::max(a, b)] = std::min(a, b);
        }
    };
    vector<std::tuple<nid_t, nid_t, size_t>> runs;
    for (size_t k = 0; k < selected.size(); ++k) {
        for (const auto& [first, last] : id_ranges(window_nodes[k])) {
            runs.emplace_back(first, last, k);
        }
    }
    std::ranges::sort(runs);
    bool reached = false;
    nid_t reach = 0;
    size_t reacher = 0;
    for (const auto& [first, last, k] : runs) {
        if (reached && first <= reach) {
            join(k, reacher);
        }
        if (!reached || last > reach) {
            reached = true;
            reach = last;
            reacher = k;
        }
    }
    const vector<size_t> pooled_sites = pool_together(parts, sites, selected, windows, root, join);
    vector<char> pooled(selected.size(), 0);
    for (const size_t k : pooled_sites) {
        pooled[root(k)] = 1;
    }
    map<size_t, Unit>& units = selection.held->units;
    unordered_map<const StagedSite*, size_t> top_index;
    for (size_t t = 0; t < top_level.size(); ++t) {
        top_index[top_level[t]] = t;
    }
    for (size_t k = 0; k < selected.size(); ++k) {
        Unit& unit = units[root(k)];
        unit.pooled = pooled[root(k)];
        unit.members.push_back(selected[k]);
        unit.top_members.push_back(top_index.at(sites[selected[k]]));
        unit.windows.push_back(std::move(windows[k]));
    }
    counted.units = units.size();
    index_chains(parts, top_level, *selection.held);
    find_spans(parts, splicer, *selection.held);
    return selection;
}

void AssemblyProposer::index_chains(const Parts& parts, const vector<StagedSite*>& top_level,
                                    Selected& selected) const {
    const PathPositionHandleGraph& graph = *parts.graph;
    selected.top_level = top_level;
    for (size_t t = 0; t < top_level.size(); ++t) {
        selected.starts_of.push_back(parts.sites->get_site_start(top_level[t]->net));
        selected.ends_of.push_back(parts.sites->get_site_end(top_level[t]->net));
        selected.starts[selected.starts_of.back()] = t;
        selected.flipped_ends[graph.flip(selected.ends_of.back())] = t;
    }
    parts.staged_sites->for_each([&](StagedSite& site) {
        if (parts.sites->is_edit(site.net)) {
            if (!site.dropped && !site.alleles.walks.empty()) {
                for (const handle_t& node : site.alleles.walks.front()) {
                    selected.edits_on[graph.get_id(node)].push_back(&site);
                }
            }
        } else if (site.placement.level == 0) {
            const handle_t start = parts.sites->get_site_start(site.net);
            if (!selected.starts.contains(start)) {
                selected.uncalled.insert(start);
            }
        }
    });
    for (const auto& [first, unit] : selected.units) {
        for (const size_t t : unit.top_members) {
            for (const handle_t& bound : {selected.starts_of[t], selected.ends_of[t]}) {
                selected.selected_bounds[graph.get_id(bound)].push_back(t);
            }
        }
    }
}

optional<SiteRun> run_of(const HandleGraph& graph, const PhaseTable& phases,
                         const vector<StagedSite*>& top_level, const vector<handle_t>& ends,
                         const unordered_map<handle_t, size_t>& starts,
                         const unordered_set<handle_t>& uncalled, const vector<size_t>& selected,
                         const unordered_set<nid_t>& window, size_t max_bases,
                         const unordered_set<size_t>& claimed, SpanRefusal& refusal) {
    optional<SiteRun> run = chain_run(graph, ends, starts, uncalled, selected, window, max_bases,
                                      refusal);
    if (!run) {
        return std::nullopt;
    }
    if (std::ranges::any_of(run->members, [&](size_t t) { return claimed.contains(t); })) {
        refusal = SpanRefusal::claimed;
        return std::nullopt;
    }
    bool alike = placed_alike(top_level, *run);
    for (size_t m = 1; alike && m < run->members.size(); ++m) {
        alike = same_phase(phases, *top_level[run->members[m - 1]], *top_level[run->members[m]]);
    }
    if (!alike) {
        refusal = SpanRefusal::phase;
        return std::nullopt;
    }
    return run;
}

array<vector<BoundCandidate>, 2> bound_candidates(
        const HandleGraph& graph, const vector<handle_t>& starts_of, const vector<handle_t>& ends_of,
        const unordered_map<handle_t, size_t>& starts,
        const unordered_map<handle_t, size_t>& flipped_ends, size_t head, size_t tail,
        size_t max_bases, const function<bool(const handle_t&)>& stops,
        const function<optional<ScaffoldBoundPair>(int, const handle_t&)>& position,
        size_t& stopped) {
    array<vector<BoundCandidate>, 2> found;
    for (int side = 0; side < 2; ++side) {
        // After the run the chain is read forwards, from end bound to start bound; before it,
        // backwards, from start bound to end bound.
        const unordered_map<handle_t, size_t>& next_of = side == 1 ? starts : flipped_ends;
        size_t at = side == 1 ? tail : head;
        while (found[side].size() < starts_of.size()) {
            const handle_t from = side == 1 ? ends_of[at] : graph.flip(starts_of[at]);
            vector<handle_t> nodes;
            size_t bases = 0;
            size_t next = at;
            const bool reached = walk_to_next_site(
                graph, from, max_bases,
                [&](const handle_t& node) {
                    const auto found_site = next_of.find(node);
                    if (found_site == next_of.end() || found_site->second == at) {
                        return false;
                    }
                    next = found_site->second;
                    return true;
                },
                nodes, bases);
            if (!reached) {
                break;
            }
            const handle_t bound = side == 1 ? ends_of[next] : starts_of[next];
            if (stops(bound)) {
                ++stopped;
                break;
            }
            const optional<ScaffoldBoundPair> pair = position(side, bound);
            if (!pair) {
                break;
            }
            found[side].push_back(BoundCandidate{next, *pair});
            at = next;
        }
    }
    return found;
}

void AssemblyProposer::find_spans(const Parts& parts, const AlleleSplicer& splicer,
                                  Selected& selected) {
    if (std::ranges::none_of(selected.units, [](const auto& unit) {
            return unit.second.members.size() > 1;
        })) {
        return;
    }
    const PathPositionHandleGraph& graph = *parts.graph;
    // Each unit of several sites is walked on its own thread, as nothing it reads changes, the
    // biggest windows first, since a run over many megabases takes the longest; why each one is
    // refused is counted afterwards, in the order of the units.
    vector<Unit*> several;
    for (auto& [first, unit] : selected.units) {
        if (unit.members.size() > 1 && !unit.pooled) {
            several.push_back(&unit);
        }
    }
    vector<size_t> window_size(several.size(), 0);
    for (size_t s = 0; s < several.size(); ++s) {
        for (const array<optional<Window>, 2>& both : several[s]->windows) {
            for (const optional<Window>& strand : both) {
                window_size[s] += strand ? strand->nodes.size() : 0;
            }
        }
    }
    vector<size_t> walk_order(several.size());
    std::iota(walk_order.begin(), walk_order.end(), 0);
    std::ranges::stable_sort(walk_order, std::greater<>(),
                             [&](size_t s) { return window_size[s]; });
    vector<optional<SpanRefusal>> refused(several.size());
#pragma omp parallel for schedule(dynamic, 1)
    for (size_t w = 0; w < walk_order.size(); ++w) {
        const size_t s = walk_order[w];
        Unit& unit = *several[s];
        auto refuse = [&](SpanRefusal why) { refused[s] = why; };
        unordered_set<nid_t> window;
        for (const array<optional<Window>, 2>& both : unit.windows) {
            for (const optional<Window>& strand : both) {
                if (strand) {
                    window.insert(strand->nodes.begin(), strand->nodes.end());
                }
            }
        }
        SpanRefusal why = SpanRefusal::chain;
        const optional<SiteRun> run =
            run_of(graph, *parts.phase_table, selected.top_level, selected.ends_of,
                   selected.starts, selected.uncalled, unit.top_members, window, flank_bases, {},
                   why);
        if (!run) {
            refuse(why);
            continue;
        }
        auto position = [&](size_t t) {
            return (size_t)(std::ranges::find(unit.top_members, t) - unit.top_members.begin());
        };
        vector<const array<optional<Window>, 2>*> windows;
        for (const array<optional<Window>, 2>& both : unit.windows) {
            windows.push_back(&both);
        }
        unique_ptr<Span> span = make_span(parts, splicer, selected, *run,
                                          unit.windows[position(run->members.front())],
                                          unit.windows[position(run->members.back())], windows);
        if (!span) {
            refuse(SpanRefusal::walk);
            continue;
        }
        unit.span = std::move(span);
    }
    counted.several += several.size();
    for (const optional<SpanRefusal>& why : refused) {
        if (why) {
            ++counted.apart[(size_t)*why];
        }
    }
}

unique_ptr<AssemblyProposer::Span> AssemblyProposer::make_span(
        const Parts& parts, const AlleleSplicer& splicer, const Selected& selected,
        const SiteRun& run, const array<optional<Window>, 2>& head_windows,
        const array<optional<Window>, 2>& tail_windows,
        const vector<const array<optional<Window>, 2>*>& windows) const {
    const PathPositionHandleGraph& graph = *parts.graph;
    auto span = std::make_unique<Span>();
    span->run = run;
    for (const size_t t : run.members) {
        span->sites.push_back(selected.top_level[t]);
    }
    const StagedSite& head = *span->sites.front();
    const StagedSite& tail = *span->sites.back();
    bool walked = graph.has_path(head.reference.path_name);
    for (int strand = 0; strand < 2 && walked; ++strand) {
        const size_t crossing = std::ranges::count_if(windows, [&](const auto* both) {
            return (*both)[strand].has_value();
        });
        if (crossing == 0) {
            continue;
        }
        walked = crossing == windows.size();
        // The strand's walk across the run: its walk across each site, with the junctions.
        Traversal expected;
        for (size_t m = 0; walked && m < run.members.size(); ++m) {
            Traversal walk;
            StepSequences steps;
            walked = splicer.strand_walk(*span->sites[m], strand, walk, steps)
                     && walk.size() >= 2;
            if (m > 0) {
                expected.insert(expected.end(), run.junctions[m - 1].begin() + 1,
                                run.junctions[m - 1].end());
            }
            expected.insert(expected.end(), walk.begin() + (m > 0 ? 1 : 0), walk.end());
        }
        if (!walked) {
            break;
        }
        // The window across the run: the first site's, its walk followed to the last site's
        // end bound with the strand's bases, and the last site's flank after it.
        Window across = *head_windows[strand];
        walked = across.walk.size() <= expected.size()
                 && std::equal(across.walk.begin(), across.walk.end(), expected.begin());
        size_t next = across.walk.size();
        walk_on(graph, splicer, selected.walks.entered, selected.walks.edits_on,
                graph.get_path_handle(head.reference.path_name), across.walk.back(), strand,
                &head, [&](handle_t node, const string& bases) {
                    if (!walked || next >= expected.size() || node != expected[next]) {
                        walked = false;
                        return false;
                    }
                    across.walk.push_back(node);
                    across.steps.push_back(bases);
                    return ++next < expected.size();
                });
        walked = walked && next == expected.size();
        if (!walked) {
            break;
        }
        const Window& last = *tail_windows[strand];
        across.after = last.after;
        across.end_bound = last.end_bound;
        across.guide_after = last.guide_after;
        across.end_starts = last.end_starts;
        // Its nodes are those of every site's window and of the walk, each once.
        unordered_set<nid_t> seen;
        vector<nid_t> nodes;
        vector<nid_t> near;
        auto add = [&](vector<nid_t>& into, nid_t id) {
            if (seen.insert(id).second) {
                into.push_back(id);
            }
        };
        for (const array<optional<Window>, 2>* both : windows) {
            for (const nid_t id : (*both)[strand]->nodes) {
                add(nodes, id);
            }
        }
        for (const handle_t& node : across.walk) {
            add(nodes, graph.get_id(node));
        }
        seen.clear();
        for (const array<optional<Window>, 2>* both : windows) {
            for (const nid_t id : (*both)[strand]->near) {
                add(near, id);
            }
        }
        for (const handle_t& node : across.walk) {
            add(near, graph.get_id(node));
        }
        across.nodes = std::move(nodes);
        across.near = std::move(near);
        span->windows[strand] = std::move(across);
    }
    if (!walked || (!span->windows[0] && !span->windows[1])) {
        return nullptr;
    }
    // A change called at an edit site between two sites is in the strands' bases across the
    // run where the site has a phase, which says which strand carries it. One with no phase
    // does not keep the sites apart: it is counted, and removed with the run.
    edits_between(graph, *parts.phase_table, selected.edits_on, span->run, span->edits_between,
                  &span->unphased_edits);
    span->label = head.id + ".." + tail.id;
    return span;
}

}
