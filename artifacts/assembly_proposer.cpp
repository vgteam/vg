#include <algorithm>
#include <chrono>
#include <omp.h>
#include <cstdlib>
#include <filesystem>
#include <fstream>
#include <map>
#include <unordered_map>

#include <sys/stat.h>

#include "assembly_proposer.hpp"
#include "allele_placement.hpp"
#include "allele_realign.hpp"
#include "external_program.hpp"
#include "proposal_step.hpp"
#include "../src/utility.hpp"
#include <vg/io/json2pb.h>

namespace vg::multipass {

using namespace std;

/// The lengths of the probes that find a site's bounds in a contig, tried in turn: the strand's
/// bases up to the end of the start bound node, and from the start of the end bound node.
static constexpr size_t probe_lengths[] = {64, 128, 256, 512, 1024, 2048, 4096};
static constexpr size_t probe_max = 4096;
/// The bases of the strand on either side of a site that its reads are aligned to with each new
/// allele, and that the probes are taken from.
static constexpr size_t flank_max = std::max(probe_max, AssemblyOptions::realign_flank);
/// The threads the assembler runs on.
static constexpr int assembler_threads = 4;

struct AssemblyProposer::StrandWalks {
    /// The nodes each strand's whole walk visits.
    unordered_set<nid_t> visited[2];
    /// The top-level site a walk enters at each node, as the node is read on entering, and
    /// whether it enters at the site's end bound, reading the site backwards.
    unordered_map<handle_t, pair<const StagedSite*, bool>> entered;
    /// The top-level edit sites with a phase on each node.
    unordered_map<nid_t, vector<const StagedSite*>> edits_on;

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
    /// The nodes of the window within `AssemblyOptions::realign_flank` bases of the site.
    vector<nid_t> near;
    /// The strand's bases up to the end of the start bound node, and from the start of the end
    /// bound node, `flank_max` of each where the walk has them.
    string before;
    string after;
    /// The bases of the start and end bound nodes on the strand.
    size_t start_bound = 0;
    size_t end_bound = 0;
    /// The bases of each step of `walk`.
    StepSequences steps;
};

struct AssemblyProposer::SiteWork {
    const StagedSite* site = nullptr;
    optional<Window> windows[2];
    /// The records of the region's reads.
    vector<Alignment> region;
    /// Whether both strands take one walk, and so have one read set.
    bool one_walk = false;
    /// Each strand's read set: its directory, empty where there is none, its reads, and how
    /// its assembly ran.
    struct Set {
        string directory;
        size_t reads = 0;
        ExternalProgramResult ran;
        double seconds = 0.0;
    };
    Set sets[2];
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
/// along the reference path `path`, with the strand's allele of each edit site of `edits_on`
/// on it, and along the strand's walk across each top-level site of `entered` that it enters,
/// other than `left`. Visit each step's node, read the way the walk reads it, and its bases,
/// until `visit` returns false or the path ends. The path nodes that edit sites cover give
/// their bases with the last of them.
static void walk_on(const PathPositionHandleGraph& graph, const AlleleSplicer& splicer,
                    const unordered_map<handle_t, pair<const StagedSite*, bool>>& entered,
                    const unordered_map<nid_t, vector<const StagedSite*>>& edits_on,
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
        auto step_after = [&](const step_handle_t& step) -> optional<step_handle_t> {
            if (along ? !graph.has_next_step(step) : !graph.has_previous_step(step)) {
                return std::nullopt;
            }
            return along ? graph.get_next_step(step) : graph.get_previous_step(step);
        };
        const step_handle_t next = *step_after(*on_path);
        // The path nodes from `next` on that the edit sites on them cover, and those sites.
        vector<step_handle_t> stretch{next};
        vector<const StagedSite*> edits;
        unordered_set<nid_t> covered;
        auto add_edits = [&](const step_handle_t& step) {
            const auto on_node = edits_on.find(graph.get_id(graph.get_handle_of_step(step)));
            if (on_node == edits_on.end()) {
                return;
            }
            for (const StagedSite* edit : on_node->second) {
                if (std::ranges::find(edits, edit) == edits.end()) {
                    edits.push_back(edit);
                    for (const handle_t& node : edit->alleles.walks.front()) {
                        covered.insert(graph.get_id(node));
                    }
                }
            }
        };
        add_edits(next);
        for (optional<step_handle_t> more = step_after(next);
             !edits.empty() && more
             && covered.contains(graph.get_id(graph.get_handle_of_step(*more)));
             more = step_after(*more)) {
            stretch.push_back(*more);
            add_edits(*more);
        }
        // The strand's bases along the stretch, read the way the path reads it.
        optional<string> spelled;
        if (!edits.empty()) {
            Traversal forward;
            for (const step_handle_t& step : stretch) {
                forward.push_back(graph.get_handle_of_step(step));
            }
            if (!along) {
                std::ranges::reverse(forward);
            }
            spelled = splicer.sequence_along(forward, edits, strand, false);
        }
        for (size_t k = 0; k < stretch.size(); ++k) {
            const handle_t node = along ? graph.get_handle_of_step(stretch[k])
                                        : graph.flip(graph.get_handle_of_step(stretch[k]));
            string bases;
            if (!spelled) {
                bases = graph.get_sequence(node);
            } else if (k + 1 == stretch.size()) {
                bases = along ? *spelled : reverse_complement(*spelled);
            }
            if (!visit(node, bases)) {
                return;
            }
            at = node;
        }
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
    auto step_bases = [&](size_t i) {
        return steps.empty() ? graph.get_sequence(window.walk[i]) : steps[i];
    };
    for (const handle_t& node : window.walk) {
        window.nodes.push_back(graph.get_id(node));
    }
    window.near = window.nodes;
    for (size_t k = 0; k < window.walk.size(); ++k) {
        window.steps.push_back(step_bases(k));
    }
    window.before = step_bases(0);
    window.after = step_bases(window.walk.size() - 1);
    window.start_bound = window.before.size();
    window.end_bound = window.after.size();
    if (!graph.has_path(site.reference.path_name)) {
        return window;
    }
    const path_handle_t path = graph.get_path_handle(site.reference.path_name);
    const int64_t flank = AssemblyOptions::flank;
    const int64_t near = AssemblyOptions::realign_flank;
    // After the end bound: the nodes that start fewer than `flank` bases after it starts.
    int64_t at = (int64_t)step_length(window.walk.size() - 1);
    walk_on(graph, splicer, walks.entered, walks.edits_on, path, window.walk.back(), strand,
            &site, [&](handle_t node, const string& bases) {
                if (window.after.size() < flank_max) {
                    window.after += bases;
                }
                if (at >= flank) {
                    return window.after.size() < flank_max;
                }
                window.nodes.push_back(graph.get_id(node));
                if (at < near) {
                    window.near.push_back(graph.get_id(node));
                }
                at += (int64_t)bases.size();
                return true;
            });
    // Before the start bound: the nodes that start no more than `flank` bases before it ends.
    // The bases before it are gathered read leftwards, and turned at the end.
    at = -(int64_t)step_length(0);
    string leftwards;
    walk_on(graph, splicer, walks.entered, walks.edits_on, path, graph.flip(window.walk.front()),
            strand, &site, [&](handle_t node, const string& bases) {
                if (leftwards.size() + window.start_bound < flank_max) {
                    leftwards += bases;
                }
                if (at - (int64_t)bases.size() < -flank) {
                    return leftwards.size() + window.start_bound < flank_max;
                }
                window.nodes.push_back(graph.get_id(node));
                if (at - (int64_t)bases.size() >= -near) {
                    window.near.push_back(graph.get_id(node));
                }
                at -= (int64_t)bases.size();
                return true;
            });
    window.before = reverse_complement(leftwards) + window.before;
    if (window.before.size() > flank_max) {
        window.before.erase(0, window.before.size() - flank_max);
    }
    window.after.resize(std::min(window.after.size(), flank_max));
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

/// Return where `probe` occurs in `contig` (`forward`) and in its reverse complement
/// (`backward`): whether in the reverse complement, and the offset there.
static vector<pair<bool, size_t>> occurrences(const string& forward, const string& backward,
                                              const string& probe) {
    vector<pair<bool, size_t>> found;
    for (const bool reverse : {false, true}) {
        const string& in = reverse ? backward : forward;
        for (size_t at = in.find(probe); at != string::npos; at = in.find(probe, at + 1)) {
            found.emplace_back(reverse, at);
        }
    }
    return found;
}

/// Return the bases `contig` has between the probes of `window`, read on the strand's way, or
/// set `why` to why there are none. Each probe is the shortest of `probe_lengths` that occurs
/// once in the contig, in either orientation; a probe that does not occur at its shortest
/// length is not found.
/// Where an allele was cut out of a contig: whether out of its reverse complement, and where in
/// that sequence.
struct CutAt {
    bool reverse = false;
    size_t start = 0;
    size_t end = 0;
};

static optional<string> cut_out(const string& contig, const string& before, const string& after,
                                string& why, CutAt* at = nullptr) {
    const string backward = reverse_complement(contig);
    optional<pair<bool, size_t>> found[2];
    size_t lengths[2] = {0, 0};
    for (int side = 0; side < 2; ++side) {
        const string& flank = side == 0 ? before : after;
        for (const size_t length : probe_lengths) {
            const size_t taken = std::min(length, flank.size());
            const string probe = side == 0 ? flank.substr(flank.size() - taken)
                                           : flank.substr(0, taken);
            const vector<pair<bool, size_t>> at = occurrences(contig, backward, probe);
            if (at.size() == 1) {
                found[side] = at.front();
                lengths[side] = taken;
                break;
            }
            if (at.empty()) {
                break;
            }
        }
        if (!found[side]) {
            why = side == 0 ? "start bound not found once" : "end bound not found once";
            return std::nullopt;
        }
    }
    if (found[0]->first != found[1]->first) {
        why = "bounds in opposite orientations";
        return std::nullopt;
    }
    const size_t start = found[0]->second + lengths[0];
    const size_t end = found[1]->second;
    if (end < start) {
        why = "bounds out of order";
        return std::nullopt;
    }
    if (at != nullptr) {
        *at = CutAt{found[0]->first, start, end};
    }
    return (found[0]->first ? backward : contig).substr(start, end - start);
}

/// Return the allele the contigs of `contigs` that hold both of a site's bounds give, between the
/// probes of `before` and `after` (see `cut_out`), or set `why` to why there is none: no contig
/// holds both, or two give different alleles.
static optional<string> cut_from(const map<string, string>& contigs, const string& before,
                                 const string& after, string& why) {
    optional<string> allele;
    string first_why;
    for (const auto& contig : contigs) {
        string missed;
        const optional<string> cut = cut_out(contig.second, before, after, missed);
        if (cut && allele && *cut != *allele) {
            why = "contigs disagree";
            return std::nullopt;
        }
        if (cut) {
            allele = cut;
        } else if (first_why.empty()) {
            first_why = missed;
        }
    }
    if (!allele) {
        why = first_why;
    }
    return allele;
}

/// Return the primary contigs hifiasm wrote in `directory`, by name.
static map<string, string> primary_contigs(const string& directory) {
    map<string, string> contigs;
    ifstream in(directory + "/asm.bp.p_ctg.gfa");
    string line;
    while (getline(in, line)) {
        if (line.size() > 2 && line[0] == 'S' && line[1] == '\t') {
            const size_t name_end = line.find('\t', 2);
            const size_t sequence_end = line.find('\t', name_end + 1);
            if (name_end != string::npos) {
                contigs[line.substr(2, name_end - 2)] =
                    line.substr(name_end + 1, sequence_end == string::npos
                                                  ? string::npos : sequence_end - name_end - 1);
            }
        }
    }
    return contigs;
}

vector<SiteProposals> AssemblyProposer::propose(const Parts& parts, const AlleleSplicer& splicer,
                                                const vector<StagedSite*>& top_level,
                                                const vector<StagedSite*>& sites) {
    counted = AssemblyCounts();
    counted.sites = sites.size();
    vector<SiteProposals> proposed;
    if (sites.empty()) {
        return proposed;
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
    parts.staged_sites->for_each([&](StagedSite& site) {
        if (!site.dropped && site.placement.level == 0 && parts.sites->is_edit(site.net)
            && !site.alleles.walks.empty()
            && parts.phase_table->rendered(site.record_key) != nullptr) {
            for (const handle_t& node : site.alleles.walks.front()) {
                walks.edits_on[graph.get_id(node)].push_back(&site);
            }
        }
    });
    // Write each site's read sets, assemble them, as many at once as the threads allow, and then
    // cut, place and align each site's alleles, in the order of the sites.
    vector<optional<SiteWork>> work(sites.size());
    vector<pair<size_t, size_t>> jobs;
    for (size_t i = 0; i < sites.size(); ++i) {
        work[i] = prepare(parts, splicer, walks, *sites[i]);
        for (size_t set = 0; work[i] && set < 2; ++set) {
            if (!work[i]->sets[set].directory.empty()) {
                jobs.emplace_back(i, set);
            }
        }
    }
    const int at_once = std::max(1, omp_get_max_threads() / assembler_threads);
#pragma omp parallel for num_threads(at_once) schedule(dynamic, 1)
    for (size_t j = 0; j < jobs.size(); ++j) {
        assemble_set(*work[jobs[j].first], jobs[j].second);
    }
    for (size_t i = 0; i < sites.size(); ++i) {
        SiteProposals site_proposals{.run = SiteRun{{i}, {}}};
        if (work[i]) {
            finish(parts, splicer, *work[i], site_proposals.proposals);
            work[i].reset();
        }
        if (!site_proposals.proposals.empty()) {
            proposed.push_back(std::move(site_proposals));
        }
    }
    return proposed;
}

optional<AssemblyProposer::SiteWork> AssemblyProposer::prepare(const Parts& parts,
                                                               const AlleleSplicer& splicer,
                                                               const StrandWalks& walks,
                                                               const StagedSite& site) {
    const PathPositionHandleGraph& graph = *parts.graph;
    SiteWork work;
    work.site = &site;
    optional<Window>(&windows)[2] = work.windows;
    unordered_set<nid_t> in_window;
    unordered_set<nid_t> near;
    for (int strand = 0; strand < 2; ++strand) {
        windows[strand] = window_of(parts, splicer, walks, site, strand);
        if (windows[strand]) {
            in_window.insert(windows[strand]->nodes.begin(), windows[strand]->nodes.end());
            near.insert(windows[strand]->near.begin(), windows[strand]->near.end());
        }
    }
    if (in_window.empty()) {
        return std::nullopt;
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
    // The records of the region's reads, which are aligned to the new alleles.
    vector<Alignment>& region = work.region;
    parts.read_source->for_each_read_uncounted(ranges, [&](const SiteRead& read) {
        const Alignment& aln = *read.aln;
        unordered_set<nid_t> nodes;
        for (const Mapping& mapping : aln.path().mapping()) {
            nodes.insert(mapping.position().node_id());
        }
        if (std::ranges::any_of(nodes, [&](nid_t id) { return near.contains(id); })) {
            region.push_back(aln);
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
    const string name = std::to_string(graph.get_id(parts.sites->get_site_start(site.net)))
                        + "-" + std::to_string(graph.get_id(parts.sites->get_site_end(site.net)));
    work.one_walk = windows[0] && windows[1] && windows[0]->walk == windows[1]->walk;
    const bool one_walk = work.one_walk;
    for (int set = 0; set < (one_walk ? 1 : 2); ++set) {
        if (!windows[set]) {
            continue;
        }
        vector<string> names;
        for (const auto& [read_name, read] : taken) {
            if (one_walk || read.own[set] >= read.own[1 - set]) {
                names.push_back(read_name);
            }
        }
        const string label = one_walk ? "one" : "s" + std::to_string(set);
        const string directory = work_directory(name + "_" + label);
        write_reads(directory, taken, names);
        {
            ofstream listed(directory + "/window.nodes");
            for (const nid_t id : windows[set]->nodes) {
                listed << id << '\n';
            }
        }
        ++counted.read_sets;
        work.sets[set].directory = directory;
        work.sets[set].reads = names.size();
    }
    return work;
}

void AssemblyProposer::assemble_set(SiteWork& work, size_t which) const {
    SiteWork::Set& set = work.sets[which];
    const auto began = std::chrono::steady_clock::now();
    const bool qualities = std::filesystem::exists(set.directory + "/reads.fq");
    set.ran = run_program(ExternalProgram{
        .arguments = {options.assembler, "--ont", "-t", std::to_string(assembler_threads), "-f0",
                      "-o", "asm", qualities ? "reads.fq" : "reads.fa"},
        .directory = set.directory, .stdout_file = "hifiasm.out", .stderr_file = "hifiasm.log"});
    set.seconds = std::chrono::duration<double>(std::chrono::steady_clock::now() - began).count();
}

void AssemblyProposer::finish(const Parts& parts, const AlleleSplicer& splicer, SiteWork& work,
                              vector<AlleleProposal>& proposals) {
    const PathPositionHandleGraph& graph = *parts.graph;
    const StagedSite& site = *work.site;
    const optional<Window>(&windows)[2] = work.windows;
    const bool one_walk = work.one_walk;
    for (int set = 0; set < (one_walk ? 1 : 2); ++set) {
        if (work.sets[set].directory.empty()) {
            continue;
        }
        const string& directory = work.sets[set].directory;
        const ExternalProgramResult& ran = work.sets[set].ran;
        const double seconds = work.sets[set].seconds;
        const size_t reads = work.sets[set].reads;
        const map<string, string> contigs = ran.ok() ? primary_contigs(directory)
                                                     : map<string, string>();
        size_t contig_bases = 0;
        for (const auto& contig : contigs) {
            contig_bases += contig.second.size();
        }
        for (int strand = set; strand < (one_walk ? 2 : set + 1); ++strand) {
            {
                // The bases the bounds are found by, with the walk's first and last nodes.
                const Traversal& walk = windows[strand]->walk;
                ofstream(directory + "/flanks.s" + std::to_string(strand) + ".fa")
                    << ">before " << graph.get_id(walk.front())
                    << (graph.get_is_reverse(walk.front()) ? "-" : "+") << '\n'
                    << windows[strand]->before << "\n>after " << graph.get_id(walk.back())
                    << (graph.get_is_reverse(walk.back()) ? "-" : "+") << '\n'
                    << windows[strand]->after << '\n';
            }
            string why = ran.ok() ? (contigs.empty() ? "no primary contig" : "") : ran.error;
            optional<string> allele;
            if (why.empty()) {
                allele = cut_from(contigs, windows[strand]->before, windows[strand]->after, why);
                if (!allele) {
                    // The strand's called allele with each site under the site that can be cut
                    // out of the contigs in place of what is called there.
                    string unused;
                    allele = composite(parts, splicer, site, *windows[strand], contigs, unused);
                    if (allele) {
                        why.clear();
                        ++counted.composites;
                    }
                }
            }
            // The allele is placed as changes to the steps of the strand's called walk.
            optional<Placement> placed;
            double placing = 0.0;
            if (allele) {
                ofstream(directory + "/allele.s" + std::to_string(strand) + ".fa")
                    << ">s" << strand << '\n' << *allele << '\n';
                const auto placing_began = std::chrono::steady_clock::now();
                placed = place_on_called_walk(graph, windows[strand]->walk,
                                              parts.sites->get_site_start(site.net),
                                              parts.sites->get_site_end(site.net), *allele);
                placing = std::chrono::duration<double>(std::chrono::steady_clock::now()
                                                        - placing_began).count();
                if (!placed) {
                    why = "placement on the called walk refused";
                }
            }
            cerr << "[vg call] assembly: site " << site.id << " strand " << strand << ": "
                 << reads << " reads, " << contigs.size() << " primary contigs of "
                 << contig_bases << " bases, ";
            if (allele) {
                cerr << "allele of " << allele->size() << " bases, ";
            }
            if (placed) {
                cerr << placed->edits.size() << " changes to the called walk";
                proposals.push_back(AlleleProposal{.record_key = site.record_key,
                                                   .strand = strand, .allele = *allele,
                                                   .assembled = true,
                                                   .walk = windows[strand]->walk,
                                                   .edits = std::move(placed->edits)});
                ++counted.alleles;
            } else {
                cerr << "refused: " << why;
                ++counted.refused;
            }
            cerr << ", " << seconds << " seconds to assemble, " << placing
                 << " seconds to place" << endl;
        }
    }

    realign(parts, site, windows, work.region, proposals);
}

void AssemblyProposer::realign(const Parts& parts, const StagedSite& site,
                               const optional<Window> (&windows)[2],
                               const vector<Alignment>& region,
                               vector<AlleleProposal>& proposals) const {
    // The proposals of this site are the last ones.
    const auto first = std::ranges::find_if(proposals, [&](const AlleleProposal& proposal) {
        return proposal.record_key == site.record_key;
    });
    if (first == proposals.end()) {
        return;
    }
    vector<string> targets;
    vector<shared_ptr<RealignedReads>> realigned;
    for (auto proposal = first; proposal != proposals.end(); ++proposal) {
        const Window& window = *windows[proposal->strand];
        auto reads = make_shared<RealignedReads>();
        reads->site_from = window.before.size() - window.start_bound;
        reads->site_to = window.before.size() + proposal->allele.size() + window.end_bound;
        targets.push_back(window.before + proposal->allele + window.after);
        reads->length = targets.back().size();
        realigned.push_back(std::move(reads));
    }
    RealignParams params{.vg = own_executable().value_or("vg"),
                         .threads = (size_t)assembler_threads,
                         .giraffe_arguments = options.giraffe_arguments};
    const char* kept = getenv("VG_ASSEMBLY_DIR");
    const bool keep = kept != nullptr && *kept != '\0';
    if (const char* batch = getenv("VG_ASSEMBLY_BATCH"); keep && batch != nullptr) {
        // Where the work is kept for inspection, the batch size can be set, to check that it
        // changes no alignment.
        params.batch_reads = std::stoul(batch);
    }
    Realigned aligned = realign_reads(targets, region, params);
    cerr << "[vg call] assembly: site " << site.id << ": " << region.size()
         << " region records aligned to " << targets.size() << " new alleles in "
         << aligned.seconds << " seconds, peak " << (double)aligned.peak_bytes / 1e9 << " GB";
    if (!aligned.error.empty()) {
        // Without the reads aligned to them, the new alleles cannot be scored as the design
        // asks, so the site keeps none.
        cerr << ", refused: " << aligned.error << endl;
        proposals.erase(first, proposals.end());
        return;
    }
    cerr << endl;
    for (size_t k = 0; k < realigned.size(); ++k) {
        realigned[k]->by_read = std::move(aligned.by_allele[k]);
        if (keep) {
            // The alignments, as JSON in the order of the reads' names.
            const AlleleProposal& proposal = *(first + (ptrdiff_t)k);
            const string directory = work_directory(
                std::to_string(parts.graph->get_id(parts.sites->get_site_start(site.net))) + "-"
                + std::to_string(parts.graph->get_id(parts.sites->get_site_end(site.net)))
                + "_realigned");
            ofstream out(directory + "/s" + std::to_string(proposal.strand) + ".json");
            for (const auto& [read_name, records] : realigned[k]->by_read) {
                for (const Alignment& aln : records) {
                    out << pb2json(aln) << '\n';
                }
            }
        }
        (first + (ptrdiff_t)k)->realigned = std::move(realigned[k]);
    }
}

optional<string> AssemblyProposer::composite(const Parts& parts, const AlleleSplicer& splicer,
                                             const StagedSite& site, const Window& window,
                                             const map<string, string>& contigs,
                                             string& why) const {
    const HandleGraph& graph = *parts.graph;
    const Traversal& walk = window.walk;
    // The strand's bases from the start of `window.before` on: its flank, then its walk from the
    // second step, then the rest of its flank after. Where each step of the walk starts in them.
    const size_t count = walk.size();
    vector<size_t> starts(count + 1);
    starts[0] = window.before.size() - window.start_bound;
    for (size_t k = 0; k < count; ++k) {
        starts[k + 1] = starts[k] + window.steps[k].size();
    }
    string strand = window.before;
    for (size_t k = 1; k < count; ++k) {
        strand += window.steps[k];
    }
    strand += window.after.substr(std::min(window.after.size(), window.end_bound));
    // The first visit of each node of the walk, by handle.
    unordered_map<handle_t, size_t> visit;
    for (size_t k = 0; k < count; ++k) {
        visit.try_emplace(walk[k], k);
    }
    // Each site under the site whose bases between its bounds, in the strand's bases, can be cut
    // out of a contig.
    struct Piece {
        size_t from;
        size_t to;
        size_t contig;
        CutAt at;
        string bases;
    };
    vector<Piece> found;
    vector<const string*> contig_bases;
    for (const auto& contig : contigs) {
        contig_bases.push_back(&contig.second);
    }
    splicer.for_each_under(site.record_key, [&](const StagedSite& under) {
        if (parts.sites->is_edit(under.net)) {
            return;
        }
        const auto first = visit.find(parts.sites->get_site_start(under.net));
        const auto last = visit.find(parts.sites->get_site_end(under.net));
        if (first == visit.end() || last == visit.end() || last->second <= first->second) {
            return;
        }
        const size_t from = starts[first->second + 1];
        const size_t to = starts[last->second];
        const string before = strand.substr(from > probe_max ? from - probe_max : 0,
                                            std::min(from, probe_max));
        const string after = strand.substr(to, probe_max);
        for (size_t c = 0; c < contig_bases.size(); ++c) {
            string missed;
            CutAt at;
            if (optional<string> piece = cut_out(*contig_bases[c], before, after, missed, &at)) {
                found.push_back(Piece{from, to, c, at, std::move(*piece)});
            }
        }
    });
    // The pieces kept are a chain: in the order of the strand, apart on it, and in the same order
    // in one contig read one way, with as many bases between each two in the contig as the strand
    // has between them, since every difference between the two lies at a site. Of the chains,
    // the one that puts in the most of the strand's called bases.
    std::ranges::sort(found, {}, [](const Piece& piece) {
        return std::tie(piece.from, piece.to, piece.contig);
    });
    vector<size_t> best(found.size());
    vector<size_t> before_it(found.size(), found.size());
    for (size_t j = 0; j < found.size(); ++j) {
        best[j] = found[j].to - found[j].from + 1;
        for (size_t i = 0; i < j; ++i) {
            const Piece& a = found[i];
            const Piece& b = found[j];
            if (a.to <= b.from && a.contig == b.contig && a.at.reverse == b.at.reverse
                && a.at.end <= b.at.start && b.at.start - a.at.end == b.from - a.to
                && best[i] + (b.to - b.from + 1) > best[j]) {
                best[j] = best[i] + (b.to - b.from + 1);
                before_it[j] = i;
            }
        }
    }
    map<size_t, pair<size_t, string>> pieces;
    if (!found.empty()) {
        size_t at = (size_t)(std::ranges::max_element(best) - best.begin());
        while (at < found.size()) {
            pieces[found[at].from] = {found[at].to, found[at].bases};
            at = before_it[at];
        }
    }
    cerr << "[vg call] assembly: site " << site.id << ": " << pieces.size() << " of "
         << found.size() << " pieces cut out at the sites under it are put in" << endl;
    // The called allele, between the site's bounds, with each piece in place.
    const size_t interior_from = starts[1];
    const size_t interior_to = starts[count - 1];
    string allele;
    size_t at = interior_from;
    for (const auto& [from, piece] : pieces) {
        allele += strand.substr(at, from - at);
        allele += piece.second;
        at = piece.first;
    }
    allele += strand.substr(at, interior_to - at);
    return allele;
}

}
