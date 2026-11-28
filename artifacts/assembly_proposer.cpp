#include <algorithm>
#include <cstdlib>
#include <fstream>
#include <map>
#include <unordered_map>

#include <sys/stat.h>

#include "assembly_proposer.hpp"
#include "proposal_step.hpp"
#include "../src/utility.hpp"

namespace vg::multipass {

using namespace std;

struct AssemblyProposer::StrandWalks {
    /// The nodes each strand's whole walk visits.
    unordered_set<nid_t> visited[2];
    /// The top-level site a walk enters at each node, as the node is read on entering, and
    /// whether it enters at the site's end bound, reading the site backwards.
    unordered_map<handle_t, pair<const StagedSite*, bool>> entered;

    /// Return whether node `id` is strand `strand`'s own: its whole walk visits it, and the
    /// other strand's does not.
    bool own(nid_t id, int strand) const {
        return visited[strand].contains(id) && !visited[1 - strand].contains(id);
    }
};

struct AssemblyProposer::Window {
    /// The walk the strand takes across the site, from its start bound node to its end bound
    /// node.
    Traversal walk;
    /// The nodes of the window, each once.
    vector<nid_t> nodes;
};

bool AssemblyProposer::long_enough(const Parts& parts, const AlleleSplicer& splicer,
                                   const StagedSite& site) const {
    const HandleGraph& graph = *parts.graph;
    const size_t before = graph.get_length(parts.sites->get_site_start(site.net));
    const size_t after = graph.get_length(parts.sites->get_site_end(site.net));
    for (int strand = 0; strand < 2; ++strand) {
        if (const optional<string> spelled = splicer.strand_sequence(site, strand)) {
            const optional<string> called = bases_between(*spelled, before, after);
            if (called && called->size() >= AssemblyOptions::min_called) {
                return true;
            }
        }
    }
    return false;
}

/// Visit the steps that strand `strand` takes after `from`, reading on the way `from` faces:
/// along the reference path `path`, and along the strand's walk across each top-level site of
/// `walks` that it enters, other than `left`. Visit each step's node, read the way the walk
/// reads it, and its bases, until `visit` returns false or the path ends.
static void walk_on(const PathPositionHandleGraph& graph, const AlleleSplicer& splicer,
                    const unordered_map<handle_t, pair<const StagedSite*, bool>>& entered,
                    path_handle_t path, handle_t from, int strand, const StagedSite* left,
                    const function<bool(handle_t, const string&)>& visit) {
    handle_t at = from;
    while (true) {
        const auto entering = entered.find(at);
        Traversal walk;
        StepSequences steps;
        if (entering != entered.end() && entering->second.first != left
            && splicer.strand_walk(*entering->second.first, strand, walk, steps)
            && walk.size() >= 2) {
            // Cross the site along the strand's walk, from its second step to its last.
            const bool backwards = entering->second.second;
            const size_t count = walk.size();
            for (size_t k = 1; k < count; ++k) {
                const size_t i = backwards ? count - 1 - k : k;
                const handle_t node = backwards ? graph.flip(walk[i]) : walk[i];
                string bases = steps.empty() ? graph.get_sequence(walk[i]) : steps[i];
                if (backwards) {
                    bases = reverse_complement(bases);
                }
                if (!visit(node, bases)) {
                    return;
                }
                at = node;
            }
            left = entering->second.first;
            continue;
        }
        // Follow the reference path one step.
        optional<step_handle_t> on_path;
        graph.for_each_step_on_handle(at, [&](const step_handle_t& step) {
            if (graph.get_path_handle_of_step(step) == path) {
                on_path = step;
                return false;
            }
            return true;
        });
        if (!on_path) {
            return;
        }
        const bool along = graph.get_is_reverse(graph.get_handle_of_step(*on_path))
                           == graph.get_is_reverse(at);
        if (along ? !graph.has_next_step(*on_path) : !graph.has_previous_step(*on_path)) {
            return;
        }
        const step_handle_t next = along ? graph.get_next_step(*on_path)
                                         : graph.get_previous_step(*on_path);
        const handle_t node = along ? graph.get_handle_of_step(next)
                                    : graph.flip(graph.get_handle_of_step(next));
        if (!visit(node, graph.get_sequence(node))) {
            return;
        }
        at = node;
        left = nullptr;
    }
}

optional<AssemblyProposer::Window> AssemblyProposer::window_of(const Parts& parts,
                                                               const AlleleSplicer& splicer,
                                                               const StrandWalks& walks,
                                                               const StagedSite& site,
                                                               int strand) const {
    const PathPositionHandleGraph& graph = *parts.graph;
    Window window;
    StepSequences steps;
    if (!splicer.strand_walk(site, strand, window.walk, steps) || window.walk.size() < 2) {
        return std::nullopt;
    }
    auto step_length = [&](size_t i) {
        return steps.empty() ? graph.get_length(window.walk[i]) : steps[i].size();
    };
    for (const handle_t& node : window.walk) {
        window.nodes.push_back(graph.get_id(node));
    }
    if (!graph.has_path(site.reference.path_name)) {
        return window;
    }
    const path_handle_t path = graph.get_path_handle(site.reference.path_name);
    const int64_t flank = AssemblyOptions::flank;
    // After the end bound: the nodes that start fewer than `flank` bases after it starts.
    int64_t at = (int64_t)step_length(window.walk.size() - 1);
    walk_on(graph, splicer, walks.entered, path, window.walk.back(), strand, &site,
            [&](handle_t node, const string& bases) {
                if (at >= flank) {
                    return false;
                }
                window.nodes.push_back(graph.get_id(node));
                at += (int64_t)bases.size();
                return true;
            });
    // Before the start bound: the nodes that start no more than `flank` bases before it ends.
    at = -(int64_t)step_length(0);
    walk_on(graph, splicer, walks.entered, path, graph.flip(window.walk.front()), strand, &site,
            [&](handle_t node, const string& bases) {
                if (at - (int64_t)bases.size() < -flank) {
                    return false;
                }
                window.nodes.push_back(graph.get_id(node));
                at -= (int64_t)bases.size();
                return true;
            });
    return window;
}

/// The reads taken for one site, by name.
struct TakenRead {
    /// The bases of the read's own nodes of each strand, summed over the records that take it.
    size_t own[2] = {0, 0};
    /// The read's bases and qualities, from the record with the most bases.
    string sequence;
    string quality;
};

/// Write `names` of `reads` to `directory`, as `reads.fq` (or `reads.fa` where a read has no
/// qualities) and `reads.names`, in the order of their names.
static void write_reads(const string& directory, const map<string, TakenRead>& reads,
                        const vector<string>& names) {
    bool qualities = true;
    for (const string& name : names) {
        const TakenRead& read = reads.at(name);
        qualities = qualities && read.quality.size() == read.sequence.size();
    }
    ofstream out(directory + (qualities ? "/reads.fq" : "/reads.fa"));
    ofstream listed(directory + "/reads.names");
    for (const string& name : names) {
        const TakenRead& read = reads.at(name);
        if (qualities) {
            out << '@' << name << '\n' << read.sequence << "\n+\n";
            for (const char quality : read.quality) {
                out << (char)(std::min(quality, (char)93) + 33);
            }
            out << '\n';
        } else {
            out << '>' << name << '\n' << read.sequence << '\n';
        }
        listed << name << '\n';
    }
}

/// Return a new directory for the work on one strand of one site, named `name`: under the
/// directory that the environment variable VG_ASSEMBLY_DIR names, and kept, where it is set,
/// and otherwise a temporary one.
static string work_directory(const string& name) {
    if (const char* kept = getenv("VG_ASSEMBLY_DIR"); kept != nullptr && *kept != '\0') {
        const string directory = string(kept) + "/" + name;
        mkdir(kept, 0755);
        mkdir(directory.c_str(), 0755);
        return directory;
    }
    return temp_file::create_directory();
}

void AssemblyProposer::propose(const Parts& parts, const AlleleSplicer& splicer,
                               const vector<StagedSite*>& top_level,
                               const vector<StagedSite*>& sites) {
    counted = AssemblyCounts();
    counted.sites = sites.size();
    if (sites.empty()) {
        return;
    }
    const PathPositionHandleGraph& graph = *parts.graph;
    StrandWalks walks;
    for (const StagedSite* site : top_level) {
        walks.entered[parts.sites->get_site_start(site->net)] = {site, false};
        walks.entered[graph.flip(parts.sites->get_site_end(site->net))] = {site, true};
        for (int strand = 0; strand < 2; ++strand) {
            Traversal walk;
            StepSequences steps;
            if (splicer.strand_walk(*site, strand, walk, steps)) {
                for (const handle_t& node : walk) {
                    walks.visited[strand].insert(graph.get_id(node));
                }
            }
        }
    }

    for (const StagedSite* site : sites) {
        optional<Window> windows[2];
        unordered_set<nid_t> in_window;
        for (int strand = 0; strand < 2; ++strand) {
            windows[strand] = window_of(parts, splicer, walks, *site, strand);
            if (windows[strand]) {
                in_window.insert(windows[strand]->nodes.begin(), windows[strand]->nodes.end());
            }
        }
        if (in_window.empty()) {
            continue;
        }
        vector<nid_t> ids(in_window.begin(), in_window.end());
        std::ranges::sort(ids);
        vector<pair<nid_t, nid_t>> ranges;
        for (const nid_t id : ids) {
            if (!ranges.empty() && ranges.back().second + 1 == id) {
                ranges.back().second = id;
            } else {
                ranges.emplace_back(id, id);
            }
        }
        map<string, TakenRead> taken;
        parts.read_source->for_each_read_uncounted(ranges, [&](const SiteRead& read) {
            const Alignment& aln = *read.aln;
            unordered_set<nid_t> nodes;
            for (const Mapping& mapping : aln.path().mapping()) {
                nodes.insert(mapping.position().node_id());
            }
            size_t on_window = 0;
            size_t own[2] = {0, 0};
            for (const nid_t id : nodes) {
                const size_t length = graph.get_length(graph.get_handle(id));
                on_window += in_window.contains(id) ? length : 0;
                for (int strand = 0; strand < 2; ++strand) {
                    own[strand] += walks.own(id, strand) ? length : 0;
                }
            }
            if (on_window < AssemblyOptions::min_window_bases) {
                return;
            }
            TakenRead& kept = taken[aln.name()];
            kept.own[0] += own[0];
            kept.own[1] += own[1];
            if (aln.sequence().size() > kept.sequence.size()) {
                kept.sequence = aln.sequence();
                kept.quality = aln.quality();
            }
        });
        const string name = std::to_string(graph.get_id(parts.sites->get_site_start(site->net))) + "-"
                            + std::to_string(graph.get_id(parts.sites->get_site_end(site->net)));
        const bool one_walk = windows[0] && windows[1] && windows[0]->walk == windows[1]->walk;
        for (int strand = 0; strand < (one_walk ? 1 : 2); ++strand) {
            if (!windows[strand]) {
                continue;
            }
            vector<string> names;
            size_t bases = 0;
            for (const auto& [read_name, read] : taken) {
                if (one_walk || read.own[strand] >= read.own[1 - strand]) {
                    names.push_back(read_name);
                    bases += read.sequence.size();
                }
            }
            const string label = one_walk ? "one" : "s" + std::to_string(strand);
            const string directory = work_directory(name + "_" + label);
            write_reads(directory, taken, names);
            {
                ofstream listed(directory + "/window.nodes");
                for (const nid_t id : windows[strand]->nodes) {
                    listed << id << '\n';
                }
            }
            ++counted.read_sets;
            cerr << "[vg call] assembly: site " << site->id << " strand " << label << ": "
                 << names.size() << " reads, " << bases << " bases, of " << taken.size()
                 << " taken" << endl;
        }
    }
}

void AssemblyProposer::report(ostream& out) const {
    out << "[vg call] assembly: " << counted.sites << " top-level sites, " << counted.read_sets
        << " read sets" << endl;
}

}
