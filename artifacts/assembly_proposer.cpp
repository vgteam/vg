#include <algorithm>
#include <array>
#include <functional>
#include <numeric>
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
#include "off_panel.hpp"
#include "proposal_step.hpp"
#include "../src/utility.hpp"
#include <vg/io/json2pb.h>

namespace vg::multipass {

using namespace std;

/// The bases of the strand on either side of a site that its reads are aligned to with each new
/// allele, and that the anchors of a cut are found in.
static constexpr size_t flank_max = AssemblyOptions::realign_flank;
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

struct AssemblyProposer::Unit {
    /// The sites, as indices of the sites the proposer was given, and their windows.
    vector<size_t> members;
    vector<array<optional<Window>, 2>> windows;
    /// Whether both strands take one walk across every site, and so have one read set.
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

bool has_large_change(const Placement& placed) {
    return std::ranges::any_of(placed.runs, [](const AlignmentRun& run) {
        return (run.op == AlignmentOp::Insertion || run.op == AlignmentOp::Deletion)
               && run.length >= LARGE_INDEL_MIN_LENGTH;
    });
}

double AssemblyProposer::share_at(const Parts& parts, const AlleleSplicer& splicer,
                                  const StrandWalks& walks, const StagedSite& site,
                                  double (&shares)[2]) const {
    const HandleGraph& graph = *parts.graph;
    // Each strand's steps inside the site, and the step each of their nodes first is.
    vector<size_t> lengths[2];
    unordered_map<nid_t, size_t> step_of[2];
    unordered_set<nid_t> inside;
    for (int strand = 0; strand < 2; ++strand) {
        Traversal walk;
        StepSequences steps;
        shares[strand] = 0.0;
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
    vector<nid_t> ids(inside.begin(), inside.end());
    std::ranges::sort(ids);
    vector<pair<nid_t, nid_t>> ranges;
    for (const nid_t id : ids) {
        if (!ranges.empty() && ranges.back().second + 1 == id) {
            ranges.back().second = id;
        } else {
            ranges.emplace_back(id, id);
        }
    }
    // Each read's marks on each strand's steps, kept on the strand its own nodes favour.
    vector<ReadMarks> marks[2];
    parts.read_source->for_each_read_uncounted(ranges, [&](const SiteRead& read) {
        const Alignment& aln = *read.aln;
        size_t own[2] = {0, 0};
        for (const Mapping& mapping : aln.path().mapping()) {
            const nid_t id = mapping.position().node_id();
            for (int strand = 0; strand < 2; ++strand) {
                own[strand] += walks.own(id, strand) ? graph.get_length(graph.get_handle(id)) : 0;
            }
        }
        const vector<size_t> events = large_indel_mappings(aln);
        for (int strand = 0; strand < 2; ++strand) {
            if (own[strand] < own[1 - strand]) {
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
    for (int strand = 0; strand < 2; ++strand) {
        shares[strand] = local_share(lengths[strand], marks[strand], AssemblyOptions::signal_window);
    }
    return std::max(shares[0], shares[1]);
}

/// Return the allele `contigs` give a strand between a site's bounds, where `before` is the
/// strand's bases up to the end of the start bound node, `called` what it is called as between
/// the bounds and `after` its bases from the start of the end bound node: cut by anchors (see
/// `AssemblyProposer`). Where a contig has no anchor past a bound, the strand's called bases fill
/// from the bound to the nearest anchor inside the site. Otherwise set `why`, and `at_bound`
/// where the nearest anchor outside a bound is not followed base for base to it, and return
/// nothing.
static optional<string> anchored_cut(const string& before, const string& called,
                                     const string& after, const map<string, string>& contigs,
                                     string& why, bool& at_bound) {
    const string strand = before + called + after;
    const size_t start_end = before.size();
    const size_t end_start = before.size() + called.size();
    const AnchorPass pass{31, 1};
    const size_t k = pass.kmer;
    at_bound = false;
    optional<string> allele;
    size_t best_chain = 0;
    why = "no contig shares anchors with the strand at the site";
    for (const auto& contig : contigs) {
        const string backward = reverse_complement(contig.second);
        for (const bool reverse : {false, true}) {
            const string& bases = reverse ? backward : contig.second;
            const vector<pair<uint32_t, uint32_t>> chain = chained_matches(strand, bases, pass);
            if (chain.size() <= best_chain) {
                continue;
            }
            // Outside each bound, the nearest anchor; inside, the first and the last.
            optional<pair<uint32_t, uint32_t>> left_out, right_out, first_in, last_in;
            for (const auto& anchor : chain) {
                if (anchor.first + k <= start_end) {
                    left_out = anchor;
                } else if (anchor.first >= end_start) {
                    if (!right_out) {
                        right_out = anchor;
                    }
                } else if (anchor.first >= start_end && anchor.first + k <= end_start) {
                    if (!first_in) {
                        first_in = anchor;
                    }
                    last_in = anchor;
                }
            }
            // Where the allele begins in the contig, with any called bases before it, and where
            // it ends, with any called bases after.
            optional<size_t> from, to;
            string head, tail;
            bool spelled_out = false;
            if (left_out) {
                const size_t gap = start_end - (left_out->first + k);
                if (bases.compare(left_out->second + k, gap, strand, left_out->first + k, gap)
                    == 0) {
                    from = left_out->second + k + gap;
                } else {
                    spelled_out = true;
                }
            }
            if (!left_out && first_in) {
                from = first_in->second;
                head = strand.substr(start_end, first_in->first - start_end);
            }
            if (right_out) {
                const size_t gap = right_out->first - end_start;
                if (right_out->second >= gap
                    && bases.compare(right_out->second - gap, gap, strand, end_start, gap) == 0) {
                    to = right_out->second - gap;
                } else {
                    spelled_out = true;
                }
            }
            if (!right_out && last_in) {
                to = last_in->second + k;
                tail = strand.substr(last_in->first + k, end_start - last_in->first - k);
            }
            if (!from || !to || *from > *to) {
                if (spelled_out) {
                    why = "an indel between a bound and its nearest anchor";
                    at_bound = true;
                }
                continue;
            }
            best_chain = chain.size();
            allele = head + bases.substr(*from, *to - *from) + tail;
            at_bound = false;
        }
    }
    return allele;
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
    // Select the sites, and find their windows.
    vector<size_t> selected;
    vector<array<optional<Window>, 2>> windows;
    vector<unordered_set<nid_t>> window_nodes;
    for (size_t i = 0; i < sites.size(); ++i) {
        double shares[2];
        if (share_at(parts, splicer, walks, *sites[i], shares) < AssemblyOptions::min_share) {
            continue;
        }
        cerr << "[vg call] assembly: site " << sites[i]->id << " selected, shares " << shares[0]
             << ", " << shares[1] << endl;
        array<optional<Window>, 2> both;
        unordered_set<nid_t> nodes;
        for (int strand = 0; strand < 2; ++strand) {
            both[strand] = window_of(parts, splicer, walks, *sites[i], strand);
            if (both[strand]) {
                nodes.insert(both[strand]->nodes.begin(), both[strand]->nodes.end());
            }
        }
        if (nodes.empty()) {
            continue;
        }
        selected.push_back(i);
        windows.push_back(std::move(both));
        window_nodes.push_back(std::move(nodes));
    }
    counted.selected = selected.size();
    // The units: the selected sites whose windows share a node, in the order of the sites.
    vector<size_t> unit_of(selected.size());
    std::iota(unit_of.begin(), unit_of.end(), 0);
    std::function<size_t(size_t)> root = [&](size_t x) {
        return unit_of[x] == x ? x : unit_of[x] = root(unit_of[x]);
    };
    for (size_t a = 0; a < selected.size(); ++a) {
        for (size_t b = a + 1; b < selected.size(); ++b) {
            if (root(a) != root(b)
                && std::ranges::any_of(window_nodes[a], [&](nid_t id) {
                       return window_nodes[b].contains(id);
                   })) {
                unit_of[std::max(root(a), root(b))] = std::min(root(a), root(b));
            }
        }
    }
    map<size_t, Unit> units;
    for (size_t k = 0; k < selected.size(); ++k) {
        Unit& unit = units[root(k)];
        unit.members.push_back(selected[k]);
        unit.windows.push_back(std::move(windows[k]));
    }
    counted.units = units.size();
    // Write each unit's read sets, assemble them, as many at once as the threads allow, and then
    // cut, place and align each unit's alleles, in the order of the units.
    vector<pair<Unit*, size_t>> jobs;
    for (auto& [first, unit] : units) {
        prepare(parts, walks, sites, unit);
        for (size_t set = 0; set < 2; ++set) {
            if (!unit.sets[set].directory.empty()) {
                jobs.emplace_back(&unit, set);
            }
        }
    }
    const int at_once = std::max(1, omp_get_max_threads() / assembler_threads);
#pragma omp parallel for num_threads(at_once) schedule(dynamic, 1)
    for (size_t j = 0; j < jobs.size(); ++j) {
        assemble_set(*jobs[j].first, jobs[j].second);
    }
    // Each unit's windows and contigs are let go once its alleles are made.
    for (auto unit = units.begin(); unit != units.end(); unit = units.erase(unit)) {
        finish(parts, sites, unit->second, proposed);
    }
    std::ranges::sort(proposed, {}, [](const SiteProposals& run) { return run.run.members.front(); });
    return proposed;
}

void AssemblyProposer::prepare(const Parts& parts, const StrandWalks& walks,
                               const vector<StagedSite*>& sites, Unit& unit) {
    const PathPositionHandleGraph& graph = *parts.graph;
    unordered_set<nid_t> in_window;
    unit.one_walk = true;
    for (const array<optional<Window>, 2>& both : unit.windows) {
        for (int strand = 0; strand < 2; ++strand) {
            if (both[strand]) {
                in_window.insert(both[strand]->nodes.begin(), both[strand]->nodes.end());
            }
        }
        unit.one_walk = unit.one_walk && both[0] && both[1] && both[0]->walk == both[1]->walk;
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
    const StagedSite& first = *sites[unit.members.front()];
    const string name = std::to_string(graph.get_id(parts.sites->get_site_start(first.net)))
                        + "-" + std::to_string(graph.get_id(parts.sites->get_site_end(first.net)));
    for (int set = 0; set < (unit.one_walk ? 1 : 2); ++set) {
        // A strand a haploid region does not have gets no read set.
        if (std::ranges::none_of(unit.windows, [&](const array<optional<Window>, 2>& both) {
                return both[set].has_value();
            })) {
            continue;
        }
        vector<string> names;
        for (const auto& [read_name, read] : taken) {
            if (unit.one_walk || read.own[set] >= read.own[1 - set]) {
                names.push_back(read_name);
            }
        }
        if (names.empty()) {
            continue;
        }
        const string label = unit.one_walk ? "one" : "s" + std::to_string(set);
        const string directory = work_directory(name + "_" + label);
        write_reads(directory, taken, names);
        ++counted.read_sets;
        unit.sets[set].directory = directory;
        unit.sets[set].reads = names.size();
    }
}

void AssemblyProposer::assemble_set(Unit& unit, size_t which) const {
    Unit::Set& set = unit.sets[which];
    const auto began = std::chrono::steady_clock::now();
    const bool qualities = std::filesystem::exists(set.directory + "/reads.fq");
    set.ran = run_program(ExternalProgram{
        .arguments = {AssemblyOptions::assembler, "--ont", "-t", std::to_string(assembler_threads), "-f0",
                      "-o", "asm", qualities ? "reads.fq" : "reads.fa"},
        .directory = set.directory, .stdout_file = "hifiasm.out", .stderr_file = "hifiasm.log"});
    set.seconds = std::chrono::duration<double>(std::chrono::steady_clock::now() - began).count();
}

vector<Alignment> AssemblyProposer::region_of(const Parts& parts, const StagedSite& site,
                                              const array<optional<Window>, 2>& windows) const {
    const HandleGraph& graph = *parts.graph;
    // The site's nodes, which the reads scored at it visit, and the nodes near it.
    unordered_set<nid_t> on_site;
    unordered_set<nid_t> near;
    for (const Traversal& walk : site.alleles.walks) {
        for (const handle_t& node : walk) {
            on_site.insert(graph.get_id(node));
        }
    }
    for (const optional<Window>& window : windows) {
        if (window) {
            for (const handle_t& node : window->walk) {
                on_site.insert(graph.get_id(node));
            }
            near.insert(window->near.begin(), window->near.end());
        }
    }
    vector<nid_t> ids(near.begin(), near.end());
    std::ranges::sort(ids);
    vector<pair<nid_t, nid_t>> ranges;
    for (const nid_t id : ids) {
        if (!ranges.empty() && ranges.back().second + 1 == id) {
            ranges.back().second = id;
        } else {
            ranges.emplace_back(id, id);
        }
    }
    // Every record near the site of each read with a record on the site's nodes.
    vector<Alignment> near_records;
    unordered_set<string> on_site_reads;
    parts.read_source->for_each_read_uncounted(ranges, [&](const SiteRead& read) {
        const Alignment& aln = *read.aln;
        for (const Mapping& mapping : aln.path().mapping()) {
            if (on_site.contains(mapping.position().node_id())) {
                on_site_reads.insert(aln.name());
                break;
            }
        }
        near_records.push_back(aln);
    });
    std::erase_if(near_records, [&](const Alignment& aln) {
        return !on_site_reads.contains(aln.name());
    });
    return near_records;
}

void AssemblyProposer::finish(const Parts& parts, const vector<StagedSite*>& sites, Unit& unit,
                              vector<SiteProposals>& proposed) {
    const PathPositionHandleGraph& graph = *parts.graph;
    map<string, string> contigs[2];
    for (int set = 0; set < 2; ++set) {
        if (!unit.sets[set].directory.empty() && unit.sets[set].ran.ok()) {
            contigs[set] = primary_contigs(unit.sets[set].directory);
        }
    }
    for (size_t k = 0; k < unit.members.size(); ++k) {
        const StagedSite& site = *sites[unit.members[k]];
        const array<optional<Window>, 2>& both = unit.windows[k];
        vector<AlleleProposal> proposals;
        for (int strand = 0; strand < 2; ++strand) {
            if (!both[strand]) {
                continue;
            }
            const int set = unit.one_walk ? 0 : strand;
            const Unit::Set& assembled = unit.sets[set];
            const Window& window = *both[strand];
            string why = assembled.directory.empty() ? "no reads"
                         : !assembled.ran.ok()       ? assembled.ran.error
                         : contigs[set].empty()      ? "no primary contig"
                                                     : "";
            optional<string> allele;
            if (why.empty()) {
                string called;
                for (size_t step = 1; step + 1 < window.steps.size(); ++step) {
                    called += window.steps[step];
                }
                bool at_bound = false;
                allele = anchored_cut(window.before, called, window.after, contigs[set], why,
                                      at_bound);
                counted.refused_at_bound += !allele && at_bound ? 1 : 0;
                if (allele) {
                    why.clear();
                }
            }
            optional<Placement> placed;
            if (allele) {
                placed = place_on_called_walk(graph, window.walk,
                                              parts.sites->get_site_start(site.net),
                                              parts.sites->get_site_end(site.net), *allele);
                if (!placed) {
                    why = "placement on the called walk refused";
                }
            }
            cerr << "[vg call] assembly: site " << site.id << " strand " << strand << ": "
                 << assembled.reads << " reads, " << contigs[set].size() << " primary contigs, ";
            if (!placed) {
                cerr << "refused: " << why;
                ++counted.refused;
            } else {
                ++counted.alleles;
                const bool large = has_large_change(*placed);
                cerr << "allele of " << allele->size() << " bases, " << placed->edits.size()
                     << " changes to the called walk, " << (large ? "kept" : "dropped: no large indel");
                if (large) {
                    ++counted.kept;
                    proposals.push_back(AlleleProposal{.record_key = site.record_key,
                                                       .strand = strand, .allele = *allele,
                                                       .assembled = true, .walk = window.walk,
                                                       .edits = std::move(placed->edits)});
                } else {
                    ++counted.dropped;
                }
            }
            cerr << ", " << assembled.seconds << " seconds to assemble" << endl;
        }
        if (!proposals.empty()) {
            optional<Window> pair[2] = {both[0], both[1]};
            realign(parts, site, pair, region_of(parts, site, both), proposals);
        }
        if (!proposals.empty()) {
            proposed.push_back(SiteProposals{.run = SiteRun{{unit.members[k]}, {}},
                                             .proposals = std::move(proposals)});
        }
    }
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
                         .threads = (size_t)std::max(1, omp_get_max_threads()),
                         .giraffe_arguments = {"-b", AssemblyOptions::giraffe_preset}};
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


}
