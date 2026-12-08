#include <algorithm>
#include <chrono>
#include <thread>
#include <tuple>
#include <set>
#include <deque>
#include <system_error>
#include <mutex>
#include <condition_variable>
#include <cmath>
#include <array>
#include <functional>
#include <numeric>
#include <omp.h>
#include <cstdlib>
#include <filesystem>
#include <fstream>
#include <iostream>
#include <cctype>
#include <map>
#include <sstream>
#include <unordered_map>

#include <sys/stat.h>

#include "assembly_proposer.hpp"
#include "allele_placement.hpp"
#include "allele_realign.hpp"
#include "external_program.hpp"
#include "proposal_step.hpp"
#include "read_strand_table.hpp"
#include "../src/utility.hpp"

namespace vg::multipass {

using namespace std;

/// A site is assembled where, on either strand, at least this share of the strand's reads over
/// one stretch of `signal_window` bases of its called walk have a large indel there (see
/// `local_share`).
static constexpr double min_share = 0.1;
static constexpr size_t signal_window = 1000;
/// A strand's reads are those with a record that has `min_window_bases` bases or more on the
/// nodes the strand's walk takes within `flank_bases` bases of the site, on either strand.
static constexpr size_t flank_bases = 300000;
static constexpr size_t min_window_bases = 1000;
/// The region's reads, those with a record on the nodes either strand's walk takes within this
/// many bases of the site, are aligned to each new allele with this many bases of its strand on
/// either side, and the anchors of a cut are found in these bases.
static constexpr size_t realign_flank = 100000;
static constexpr size_t flank_max = realign_flank;
/// The fewest threads the assembler runs on.
static constexpr int assembler_threads = 4;
/// The most units whose reads are written at once: each holds its reads in memory.
static constexpr int preparing_threads = 8;
/// The most threads a unit's finish starts with: what it runs on them, the placement of its
/// alleles and their indexes, gains little from more, and its realignment is handed out as runs
/// of giraffe, which take threads of their own.
static constexpr int finish_threads = 16;
/// The most reads in one run of giraffe, and the most threads a run asks for: one thread for
/// each 125 of its reads, and no fewer than `assembler_threads`.
static constexpr size_t realign_batch = 1000;
static constexpr int realign_threads = 8;

struct AssemblyProposer::StrandWalks {
    /// The top-level site a walk enters at each node, as the node is read on entering, and
    /// whether it enters at the site's end bound, reading the site backwards.
    unordered_map<handle_t, pair<const StagedSite*, bool>> entered;
    /// The top-level edit sites with a phase on each node.
    unordered_map<nid_t, vector<const StagedSite*>> edits_on;
};

struct AssemblyProposer::Window {
    /// The walk the strand takes across the site, from its start bound node to its end bound
    /// node.
    Traversal walk;
    /// The nodes of the window, each once.
    vector<nid_t> nodes;
    /// The nodes of the window within `realign_flank` bases of the site.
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

struct AssemblyProposer::Assembly {
    /// The directory it runs in, and its contigs or why it failed.
    string directory;
    ReadAssembler::Contigs result;
    /// The strand whose reads it assembles, or none where it assembles all of a unit's.
    optional<int> strand;
};

struct AssemblyProposer::Unit {
    /// The sites, as indices of the sites the proposer was given, and their windows.
    vector<size_t> members;
    vector<array<optional<Window>, 2>> windows;
    /// The directory of the unit's reads, empty where it has no reads.
    string directory;
    /// The unit's assemblies: one of all its reads, in `directory`, or, where each strand's reads
    /// are assembled apart, one for each strand with reads, in `strand0` or `strand1` under it.
    vector<Assembly> assemblies;
    /// Whether one read's record visits both bound nodes of every site of the unit.
    bool spanned = false;
    /// Whether each strand's reads were asked to be assembled apart but could not be told apart.
    bool unseparated = false;
    /// The unit's name for its report and kept directory: its first site's id, made safe for a
    /// file name.
    string name;
    /// The index of each member in the top-level sites.
    vector<size_t> top_members;
    /// The run of a unit of several sites, where they can be one site.
    unique_ptr<Span> span;
    /// Its report line on its reads, under `AssemblyOptions::report`, written once all units'
    /// reads are.
    string report;
};

struct AssemblyProposer::Span {
    /// The run, its members as indices in the top-level sites, and those sites in its order.
    SiteRun run;
    vector<const StagedSite*> sites;
    /// The record keys of the edit sites inside the nodes of the junctions.
    vector<size_t> edits_between;
    /// How many of them have a change called and no phase, which no strand's called bases carry.
    size_t unphased_edits = 0;
    /// Each strand's window across the run, from the first site's start bound to the last
    /// site's end bound.
    array<optional<Window>, 2> windows;
    /// The name of the run in the report and the kept files.
    string label;
};

void walk_on(const PathPositionHandleGraph& graph, const AlleleSplicer& splicer,
             const unordered_map<handle_t, pair<const StagedSite*, bool>>& entered,
             const unordered_map<nid_t, vector<const StagedSite*>>& edits_on, path_handle_t path,
             handle_t from, int strand, const StagedSite* left,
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
    const int64_t flank = flank_bases;
    const int64_t near = realign_flank;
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
    /// The read's bases and qualities.
    string sequence;
    string quality;
    /// Whether the read has more than one record, and so is not taken.
    bool several = false;
};

/// Write `names` of `reads` to `directory`, as `reads.fq` (or `reads.fa` where a read has no
/// qualities) and `reads.names`, in the order of their names.
static void write_reads(const string& directory, const map<string, TakenRead>& reads,
                        const vector<string>& names) {
    const bool qualities = std::ranges::all_of(names, [&](const string& name) {
        return reads.at(name).quality.size() == reads.at(name).sequence.size();
    });
    ofstream out(directory + (qualities ? "/reads.fq" : "/reads.fa"));
    ofstream listed(directory + "/reads.names");
    for (const string& name : names) {
        const TakenRead& read = reads.at(name);
        write_read(out, name, read.sequence, read.quality, qualities);
        listed << name << '\n';
    }
}

/// Return the contigs of the contig GFA `file`, each its name there and its bases, in the order of
/// the file: none where it cannot be read.
static vector<pair<string, string>> gfa_contigs(const string& file) {
    vector<pair<string, string>> contigs;
    ifstream in(file);
    string line;
    while (getline(in, line)) {
        if (line.size() < 2 || line[0] != 'S' || line[1] != '\t') {
            continue;
        }
        const size_t name_end = line.find('\t', 2);
        if (name_end == string::npos) {
            continue;
        }
        const size_t bases_end = line.find('\t', name_end + 1);
        contigs.emplace_back(line.substr(2, name_end - 2),
                             line.substr(name_end + 1, bases_end == string::npos
                                                           ? string::npos
                                                           : bases_end - name_end - 1));
    }
    return contigs;
}

optional<string> HifiasmAssembler::missing() const {
    if (find_program(program)) {
        return std::nullopt;
    }
    return string(program) + " on PATH";
}

ReadAssembler::Contigs HifiasmAssembler::assemble(const string& directory, const string& reads,
                                                  int threads, bool haplotypes) const {
    Contigs contigs;
    const ExternalProgramResult ran = run_program(ExternalProgram{
        .arguments = {program, "--ont", "-t", std::to_string(threads), "-f0", "-o", "asm", reads},
        .directory = directory, .stdout_file = "hifiasm.out", .stderr_file = "hifiasm.log"});
    if (!ran.ok()) {
        contigs.error = ran.error;
        return contigs;
    }
    if (haplotypes) {
        contigs.haplotypes[0] = gfa_contigs(directory + "/asm.bp.hap1.p_ctg.gfa");
        contigs.haplotypes[1] = gfa_contigs(directory + "/asm.bp.hap2.p_ctg.gfa");
    } else {
        contigs.primary = gfa_contigs(directory + "/asm.bp.p_ctg.gfa");
    }
    return contigs;
}

/// Put `counts`' counts of strands (alleles, kept, dropped, refused, realign_failed) back to
/// `before`.
static void restore_strands(AssemblyCounts& counts, const array<size_t, 5>& before) {
    counts.alleles = before[0];
    counts.kept = before[1];
    counts.dropped = before[2];
    counts.refused = before[3];
    counts.realign_failed = before[4];
}

AssemblyCounts& AssemblyCounts::operator+=(const AssemblyCounts& other) {
    sites += other.sites;
    selected += other.selected;
    units += other.units;
    assemblies += other.assemblies;
    contigs += other.contigs;
    unit_lines.insert(unit_lines.end(), other.unit_lines.begin(), other.unit_lines.end());
    alleles += other.alleles;
    kept += other.kept;
    dropped += other.dropped;
    refused += other.refused;
    realign_failed += other.realign_failed;
    several += other.several;
    merged += other.merged;
    run_sites += other.run_sites;
    between += other.between;
    for (size_t i = 0; i < apart.size(); ++i) {
        apart[i] += other.apart[i];
    }
    unphased_edits += other.unphased_edits;
    return *this;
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

array<bool, 2> strands_to_propose(const array<optional<Placement>, 2>& placed,
                                  const array<bool, 2>& differs) {
    const bool large = std::ranges::any_of(placed, [](const optional<Placement>& strand) {
        return strand && has_large_change(*strand);
    });
    array<bool, 2> proposed{false, false};
    for (size_t strand = 0; strand < 2; ++strand) {
        proposed[strand] = large && placed[strand] && differs[strand];
    }
    return proposed;
}

double AssemblyProposer::share_at(const Parts& parts, const AlleleSplicer& splicer,
                                  const StagedSite& site, double (&shares)[2]) const {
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
    for (int strand = 0; strand < 2; ++strand) {
        shares[strand] = local_share(lengths[strand], marks[strand], signal_window);
    }
    return std::max(shares[0], shares[1]);
}

struct AssemblyProposer::Selected {
    StrandWalks walks;
    /// The units, by their first site.
    map<size_t, Unit> units;
};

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
        double shares[2];
        chosen[i] = share_at(parts, splicer, *sites[i], shares) >= min_share;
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
        if (reached && first <= reach && root(k) != root(reacher)) {
            unit_of[std::max(root(k), root(reacher))] = std::min(root(k), root(reacher));
        }
        if (!reached || last > reach) {
            reached = true;
            reach = last;
            reacher = k;
        }
    }
    map<size_t, Unit>& units = selection.held->units;
    unordered_map<const StagedSite*, size_t> top_index;
    for (size_t t = 0; t < top_level.size(); ++t) {
        top_index[top_level[t]] = t;
    }
    for (size_t k = 0; k < selected.size(); ++k) {
        Unit& unit = units[root(k)];
        unit.members.push_back(selected[k]);
        unit.top_members.push_back(top_index.at(sites[selected[k]]));
        unit.windows.push_back(std::move(windows[k]));
    }
    counted.units = units.size();
    find_spans(parts, splicer, top_level, *selection.held);
    return selection;
}

void AssemblyProposer::find_spans(const Parts& parts, const AlleleSplicer& splicer,
                                  const vector<StagedSite*>& top_level, Selected& selected) {
    if (std::ranges::none_of(selected.units, [](const auto& unit) {
            return unit.second.members.size() > 1;
        })) {
        return;
    }
    const PathPositionHandleGraph& graph = *parts.graph;
    // The top-level sites by their bounds, the start bounds of the top-level sites with no phase
    // or call, and the edit sites on each node.
    vector<handle_t> ends;
    unordered_map<handle_t, size_t> starts;
    for (size_t t = 0; t < top_level.size(); ++t) {
        ends.push_back(parts.sites->get_site_end(top_level[t]->net));
        starts[parts.sites->get_site_start(top_level[t]->net)] = t;
    }
    unordered_set<handle_t> uncalled;
    unordered_map<nid_t, vector<const StagedSite*>> edits_on;
    parts.staged_sites->for_each([&](StagedSite& site) {
        if (parts.sites->is_edit(site.net)) {
            if (!site.dropped && !site.alleles.walks.empty()) {
                for (const handle_t& node : site.alleles.walks.front()) {
                    edits_on[graph.get_id(node)].push_back(&site);
                }
            }
        } else if (site.placement.level == 0) {
            const handle_t start = parts.sites->get_site_start(site.net);
            if (!starts.contains(start)) {
                uncalled.insert(start);
            }
        }
    });
    // Each unit of several sites is walked on its own thread, as nothing it reads changes, the
    // biggest windows first, since a run over many megabases takes the longest; why each one is
    // refused is counted afterwards, in the order of the units.
    vector<Unit*> several;
    for (auto& [first, unit] : selected.units) {
        if (unit.members.size() > 1) {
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
        const optional<SiteRun> run = chain_run(graph, ends, starts, uncalled, unit.top_members,
                                                window, flank_bases, why);
        if (!run) {
            refuse(why);
            continue;
        }
        bool alike = placed_alike(top_level, *run);
        for (size_t m = 1; alike && m < run->members.size(); ++m) {
            alike = same_phase(*parts.phase_table, *top_level[run->members[m - 1]],
                               *top_level[run->members[m]]);
        }
        if (!alike) {
            refuse(SpanRefusal::phase);
            continue;
        }
        auto span = std::make_unique<Span>();
        span->run = *run;
        for (const size_t t : run->members) {
            span->sites.push_back(top_level[t]);
        }
        const StagedSite& head = *span->sites.front();
        const StagedSite& tail = *span->sites.back();
        auto position = [&](size_t t) {
            return (size_t)(std::ranges::find(unit.top_members, t) - unit.top_members.begin());
        };
        const array<optional<Window>, 2>& head_windows = unit.windows[position(run->members.front())];
        const array<optional<Window>, 2>& tail_windows = unit.windows[position(run->members.back())];
        bool walked = graph.has_path(head.reference.path_name);
        for (int strand = 0; strand < 2 && walked; ++strand) {
            const size_t crossing = std::ranges::count_if(unit.windows, [&](const auto& both) {
                return both[strand].has_value();
            });
            if (crossing == 0) {
                continue;
            }
            walked = crossing == unit.windows.size();
            // The strand's walk across the run: its walk across each site, with the junctions.
            Traversal expected;
            for (size_t m = 0; walked && m < run->members.size(); ++m) {
                Traversal walk;
                StepSequences steps;
                walked = splicer.strand_walk(*span->sites[m], strand, walk, steps)
                         && walk.size() >= 2;
                if (m > 0) {
                    expected.insert(expected.end(), run->junctions[m - 1].begin() + 1,
                                    run->junctions[m - 1].end());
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
            // Its nodes are those of every site's window and of the walk, each once.
            unordered_set<nid_t> seen;
            vector<nid_t> nodes;
            vector<nid_t> near;
            auto add = [&](vector<nid_t>& into, nid_t id) {
                if (seen.insert(id).second) {
                    into.push_back(id);
                }
            };
            for (const array<optional<Window>, 2>& both : unit.windows) {
                for (const nid_t id : both[strand]->nodes) {
                    add(nodes, id);
                }
            }
            for (const handle_t& node : across.walk) {
                add(nodes, graph.get_id(node));
            }
            seen.clear();
            for (const array<optional<Window>, 2>& both : unit.windows) {
                for (const nid_t id : both[strand]->near) {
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
            refuse(SpanRefusal::walk);
            continue;
        }
        // A change called at an edit site between two sites is in the strands' bases across the
        // run where the site has a phase, which says which strand carries it. One with no phase
        // does not keep the sites apart: it is counted, and removed with the run.
        edits_between(graph, *parts.phase_table, edits_on, span->run, span->edits_between,
                      &span->unphased_edits);
        span->label = head.id + ".." + tail.id;
        unit.span = std::move(span);
    }
    counted.several += several.size();
    for (const optional<SpanRefusal>& why : refused) {
        if (why) {
            ++counted.apart[(size_t)*why];
        }
    }
}

vector<SiteProposals> AssemblyProposer::propose(const Parts& parts,
                                                const vector<StagedSite*>& sites,
                                                Selection&& selection,
                                                const function<void(SiteProposals&)>& build) {
    vector<SiteProposals> proposed;
    if (!selection.held) {
        return proposed;
    }
    map<size_t, Unit>& units = selection.held->units;
    // Each unit's reads are written, assembled, and then its alleles are cut, placed and aligned,
    // as many units at once as the threads allow.
    vector<Unit*> to_prepare;
    for (auto& [first, unit] : units) {
        to_prepare.push_back(&unit);
    }
    const size_t unit_count = to_prepare.size();
    const PathPositionHandleGraph& graph = *parts.graph;
    // The bases of each unit's windows, which its reads cover about evenly, stand for the size of
    // its reads until they are written. The reads are written the biggest window first, so that
    // the reads that take longest to write, and the assemblies that take longest, start first.
    vector<double> window_bases(unit_count, 0.0);
#pragma omp parallel for schedule(dynamic, 1)
    for (size_t u = 0; u < unit_count; ++u) {
        unordered_set<nid_t> nodes;
        for (const array<optional<Window>, 2>& both : to_prepare[u]->windows) {
            for (const optional<Window>& strand : both) {
                if (strand) {
                    nodes.insert(strand->nodes.begin(), strand->nodes.end());
                }
            }
        }
        if (to_prepare[u]->span) {
            for (const optional<Window>& across : to_prepare[u]->span->windows) {
                if (across) {
                    nodes.insert(across->nodes.begin(), across->nodes.end());
                }
            }
        }
        for (const nid_t id : nodes) {
            window_bases[u] += (double)graph.get_length(graph.get_handle(id));
        }
    }
    vector<size_t> write_order(unit_count);
    std::iota(write_order.begin(), write_order.end(), 0);
    std::ranges::stable_sort(write_order, std::greater<>(),
                             [&](size_t u) { return window_bases[u]; });
    // The jobs: writing each unit's reads, on one thread, as many at once as
    // `preparing_threads`, since each holds its unit's reads in memory; each of the unit's
    // assemblies, which can start once its reads are written; and the unit's finish, which can
    // start once its assemblies end. A job's weight is the square of the size of its reads: an
    // assembly's time grows faster than its reads, and a finish aligns its unit's reads. A unit
    // whose reads are not written yet weighs what its window bases would at the bytes of reads per
    // window base of the units written so far.
    struct Job {
        /// The unit, by its index in `to_prepare`.
        size_t unit = 0;
        /// The unit's assembly it runs, or -1 for the unit's reads or its finish.
        int assembly = -1;
        /// Whether it writes the unit's reads.
        bool writing = false;
        int threads = 0;
    };
    vector<char> written(unit_count, 0);
    vector<char> ended(unit_count, 0);
    vector<double> unit_weight(unit_count, 0.0);
    vector<size_t> assemblies_left(unit_count, 0);
    vector<string> unit_reports(unit_count);
    double written_bytes = 0.0;
    double written_window_bases = 0.0;
    auto weight_of = [&](size_t u) {
        if (written[u]) {
            return unit_weight[u];
        }
        const double bytes = written_window_bases > 0.0
                                 ? window_bases[u] * written_bytes / written_window_bases
                                 : 0.0;
        return bytes * bytes;
    };
    // The weight of every unit, and of the units not yet finished.
    auto all_weight = [&]() {
        double total = 0.0;
        for (size_t u = 0; u < unit_count; ++u) {
            total += weight_of(u);
        }
        return total;
    };
    auto unended_weight = [&]() {
        double total = 0.0;
        for (size_t u = 0; u < unit_count; ++u) {
            total += ended[u] ? 0.0 : weight_of(u);
        }
        return total;
    };
    // The assembler makes the same contigs on any number of threads, and giraffe the same
    // alignments. So each assembly gets a share of the threads in proportion to its weight among
    // all units', no fewer than `assembler_threads`, and each finish, as it starts, the same share
    // by its weight among the units not yet finished, so that the finishes that end the step get
    // the most.
    const int threads = std::max(omp_get_max_threads(), assembler_threads);
    auto share = [&](double weight, double total) {
        return total > 0.0 ? std::clamp((int)std::lround(threads * weight / total),
                                        assembler_threads, threads)
                           : assembler_threads;
    };
    // The assemblies whose reads are written, and the finishes ready to start, the largest first.
    std::set<std::tuple<double, size_t, int>> ready_assemblies;
    std::set<pair<double, size_t>> ready;
    // The jobs start one at a time: the largest ready finish; otherwise the next unit's reads, while
    // fewer than `preparing_threads` are being written; otherwise the largest assembly whose reads
    // are written; each once its threads are free. The jobs after it wait for it, so that a job
    // that needs many threads is not kept waiting by jobs that need few. A finish is the end of its
    // unit's chain of jobs, so it goes first, and the runs of giraffe it hands out go before any
    // job: it waits for them. Each unit's proposals and counts are kept apart and taken in the
    // order of the units at the end, so they do not depend on when it ended, and the units' report
    // lines on their reads are written once all are, in the order of the units.
    vector<vector<SiteProposals>> unit_proposed(unit_count);
    vector<AssemblyCounts> unit_counts(unit_count);
    std::mutex guard;
    std::mutex reporting;
    std::condition_variable changed;
    size_t next_write = 0;
    size_t writing = 0;
    size_t units_written = 0;
    size_t units_ended = 0;
    int free_threads = threads;
    // The runs of giraffe handed out, in turn, each with its threads and the count of its
    // finish's runs not yet ended.
    struct Queued {
        RealignTask* task = nullptr;
        int threads = 0;
        size_t* left = nullptr;
    };
    std::deque<Queued> queued;
    // Whether the first run of giraffe handed out can start: on the threads it asks for, or on
    // fewer that are free, no fewer than `assembler_threads`, since giraffe aligns a read the
    // same way on any number.
    auto queued_can_start = [&]() {
        return !queued.empty()
               && free_threads >= std::min(queued.front().threads, assembler_threads);
    };
    // Run the first run of giraffe handed out, on this thread. The lock is held on entry and on
    // return.
    auto run_queued = [&](std::unique_lock<std::mutex>& lock) {
        const Queued one = queued.front();
        queued.pop_front();
        const int given = std::min(one.threads, free_threads);
        free_threads -= given;
        lock.unlock();
        one.task->run((size_t)given);
        lock.lock();
        free_threads += given;
        --*one.left;
        changed.notify_all();
    };
    auto work = [&]() {
        std::unique_lock<std::mutex> lock(guard);
        while (true) {
            if (!queued.empty()) {
                if (queued_can_start()) {
                    run_queued(lock);
                } else {
                    changed.wait(lock);
                }
                continue;
            }
            if (units_ended == unit_count) {
                break;
            }
            Job job;
            if (!ready.empty()) {
                const size_t u = ready.begin()->second;
                job = Job{u, -1, false,
                          std::min(finish_threads, share(unit_weight[u], unended_weight()))};
            } else if (next_write < unit_count && writing < (size_t)preparing_threads) {
                job = Job{write_order[next_write], -1, true, 1};
            } else if (!ready_assemblies.empty()) {
                const auto& [negative, u, a] = *ready_assemblies.begin();
                job = Job{u, a, false, share(-negative, all_weight())};
            } else {
                // The jobs left wait for reads being written, or for assemblies running.
                changed.wait(lock);
                continue;
            }
            if (job.threads > free_threads) {
                changed.wait(lock);
                continue;
            }
            if (job.writing) {
                ++next_write;
                ++writing;
            } else if (job.assembly < 0) {
                ready.erase(ready.begin());
            } else {
                ready_assemblies.erase(ready_assemblies.begin());
            }
            free_threads -= job.threads;
            // The threads the job holds: a finish gives its threads to its runs of giraffe while
            // it waits for them, and helps run them.
            int held = job.threads;
            auto run_tasks = [&](vector<RealignTask>& tasks) {
                std::unique_lock<std::mutex> waiting(guard);
                free_threads += held;
                held = 0;
                size_t left = tasks.size();
                for (RealignTask& task : tasks) {
                    queued.push_back(Queued{
                        &task,
                        std::min(threads, std::clamp((int)(task.reads / 125), assembler_threads,
                                                     realign_threads)),
                        &left});
                }
                changed.notify_all();
                while (left > 0) {
                    if (queued_can_start()) {
                        run_queued(waiting);
                    } else {
                        changed.wait(waiting);
                    }
                }
            };
            lock.unlock();
            // What the job runs on OpenMP, the placement of an allele and the indexes of an
            // allele, takes the job's threads.
            omp_set_num_threads(job.threads);
            Unit& unit = *to_prepare[job.unit];
            // The sizes of the reads of each of the unit's assemblies, once written.
            vector<double> sizes;
            if (job.writing) {
                prepare(parts, sites, unit);
                for (const Assembly& assembly : unit.assemblies) {
                    double size = 0.0;
                    std::error_code missing;
                    for (const char* name : {"/reads.fq", "/reads.fa"}) {
                        const uintmax_t bytes = std::filesystem::file_size(assembly.directory + name,
                                                                           missing);
                        if (!missing) {
                            size = (double)bytes;
                            break;
                        }
                    }
                    sizes.push_back(size);
                }
            } else if (job.assembly >= 0) {
                assemble(unit.assemblies[job.assembly], job.threads);
            } else {
                std::ostringstream report;
                finish(parts, sites, unit, unit_proposed[job.unit], build, unit_counts[job.unit],
                       report, run_tasks);
                // The unit's windows and contigs are let go once its alleles are made.
                unit = Unit();
                // Each unit's report lines are written together, as the unit ends.
                const string lines = report.str();
                if (!lines.empty()) {
                    std::scoped_lock writing_lines(reporting);
                    cerr << lines;
                }
            }
            lock.lock();
            free_threads += held;
            const size_t u = job.unit;
            if (job.writing) {
                --writing;
                double bytes = 0.0;
                for (size_t a = 0; a < sizes.size(); ++a) {
                    bytes += sizes[a];
                    unit_weight[u] += sizes[a] * sizes[a];
                    ready_assemblies.emplace(-sizes[a] * sizes[a], u, (int)a);
                }
                written[u] = 1;
                written_bytes += bytes;
                written_window_bases += window_bases[u];
                assemblies_left[u] = sizes.size();
                counted.assemblies += sizes.size();
                unit_reports[u] = std::move(unit.report);
                if (assemblies_left[u] == 0) {
                    ready.emplace(-unit_weight[u], u);
                }
                if (++units_written == unit_count) {
                    std::scoped_lock writing_lines(reporting);
                    for (const string& line : unit_reports) {
                        cerr << line;
                    }
                }
            } else if (job.assembly >= 0) {
                if (--assemblies_left[u] == 0) {
                    ready.emplace(-unit_weight[u], u);
                }
            } else {
                ended[u] = 1;
                ++units_ended;
            }
            changed.notify_all();
        }
    };
    // A worker runs one job at a time: as many as there are of the largest number of assemblies
    // and finishes the threads can hold at once, and of the units' reads written at once.
    const size_t workers = std::max<size_t>(
        1, std::min<size_t>(3 * unit_count,
                            (size_t)(threads / assembler_threads + preparing_threads)));
    vector<std::thread> running;
    for (size_t w = 0; w < workers; ++w) {
        running.emplace_back(work);
    }
    for (std::thread& worker : running) {
        worker.join();
    }
    for (size_t u = 0; u < to_prepare.size(); ++u) {
        counted += unit_counts[u];
        std::ranges::move(unit_proposed[u], std::back_inserter(proposed));
    }
    std::ranges::sort(proposed, {}, [](const SiteProposals& run) { return run.run.members.front(); });
    return proposed;
}

array<bool, 2> read_sets_of(const optional<pair<int, size_t>>& strand, size_t phase_set,
                            const array<bool, 2>& has) {
    array<bool, 2> sets = has;
    if (strand && phase_set != NO_PHASE_SET && strand->second == phase_set && has[0] && has[1]) {
        sets[1 - strand->first] = false;
    }
    return sets;
}

bool assembled_apart(bool per_strand, size_t phase_set, const array<bool, 2>& has) {
    return per_strand && !(phase_set == NO_PHASE_SET && has[0] && has[1]);
}

/// Return `name` with each character other than a letter, digit, `.` or `-` made `_`.
static string file_safe(const string& name) {
    string safe = name;
    for (char& c : safe) {
        if (!std::isalnum((unsigned char)c) && c != '.' && c != '-') {
            c = '_';
        }
    }
    return safe;
}

/// Return the N50 of `lengths`.
static size_t n50_of(vector<size_t> lengths) {
    std::ranges::sort(lengths, std::greater<>());
    const size_t total = std::accumulate(lengths.begin(), lengths.end(), size_t(0));
    size_t sum = 0;
    for (const size_t length : lengths) {
        sum += length;
        if (2 * sum >= total) {
            return length;
        }
    }
    return 0;
}

void AssemblyProposer::prepare(const Parts& parts, const vector<StagedSite*>& sites,
                               Unit& unit) const {
    const PathPositionHandleGraph& graph = *parts.graph;
    unordered_set<nid_t> in_window;
    // The bound nodes of the unit's sites, which a read spanning the unit visits.
    unordered_set<nid_t> bounds;
    for (const array<optional<Window>, 2>& both : unit.windows) {
        for (int strand = 0; strand < 2; ++strand) {
            if (both[strand]) {
                in_window.insert(both[strand]->nodes.begin(), both[strand]->nodes.end());
                bounds.insert(graph.get_id(both[strand]->walk.front()));
                bounds.insert(graph.get_id(both[strand]->walk.back()));
            }
        }
    }
    // A unit made one site also takes the reads on the strands' walks across its run.
    if (unit.span) {
        for (const optional<Window>& across : unit.span->windows) {
            if (across) {
                in_window.insert(across->nodes.begin(), across->nodes.end());
            }
        }
    }
    const vector<pair<nid_t, nid_t>> ranges = id_ranges(in_window);
    map<string, TakenRead> taken;
    // The reads the mapping quality floor drops, which are assembled and scored nowhere.
    map<string, TakenRead> below_floor;
    auto take = [&](const SiteRead& read, map<string, TakenRead>& into, bool scored) {
        const Alignment& aln = *read.aln;
        unordered_set<nid_t> nodes;
        for (const Mapping& mapping : aln.path().mapping()) {
            nodes.insert(mapping.position().node_id());
        }
        size_t on_window = 0;
        for (const nid_t id : nodes) {
            on_window += in_window.contains(id) ? graph.get_length(graph.get_handle(id)) : 0;
        }
        unit.spanned = unit.spanned || (scored && std::ranges::all_of(bounds, [&](nid_t id) {
            return nodes.contains(id);
        }));
        if (on_window < min_window_bases) {
            return;
        }
        const auto [kept, first] = into.try_emplace(aln.name());
        kept->second.several = !first;
        kept->second.sequence = aln.sequence();
        kept->second.quality = aln.quality();
    };
    parts.read_source->for_each_read_uncounted(
        ranges, [&](const SiteRead& read) { take(read, taken, true); });
    parts.read_source->for_each_read_below_floor(
        ranges, [&](const SiteRead& read) { take(read, below_floor, false); });
    // A read below the floor is taken where no record of it passes.
    size_t added = 0;
    for (auto& [read_name, read] : below_floor) {
        const bool several = read.several;
        if (taken.try_emplace(read_name, std::move(read)).second && !several) {
            ++added;
        }
    }
    unit.name = file_safe(sites[unit.members.front()]->id);
    // For the report and the kept directory: each read's strand, phase set and the strands it
    // counts on at each site of the unit, and whether it was taken.
    const bool keep = !options.keep_directory.empty();
    size_t several = 0;
    for (const auto& read : taken) {
        several += read.second.several ? 1 : 0;
    }
    vector<string> read_lines;
    if (options.report || keep) {
        vector<size_t> lengths;
        size_t bases = 0, labelled[2] = {0, 0}, unlabelled = 0;
        for (const auto& [read_name, read] : taken) {
            const auto strand = parts.read_strands->read_strand_of(read_name);
            string line = read_name + '\t' + (strand ? std::to_string(strand->first) : "-") + '\t'
                          + (strand ? std::to_string(strand->second) : "-") + '\t';
            for (size_t k = 0; k < unit.members.size(); ++k) {
                const StagedSite& site = *sites[unit.members[k]];
                const array<bool, 2> sets = read_sets_of(
                    strand, parts.read_strands->phase_set_of(site.record_key),
                    {unit.windows[k][0].has_value(), unit.windows[k][1].has_value()});
                line += (k == 0 ? "" : ";") + site.id + ":" + (sets[0] ? "0" : "")
                        + (sets[1] ? "1" : "");
            }
            line += read.several ? "\tdiscarded-several-records" : "\tassembled";
            read_lines.push_back(std::move(line));
            if (read.several) {
                continue;
            }
            lengths.push_back(read.sequence.size());
            bases += read.sequence.size();
            ++(strand ? labelled[strand->first] : unlabelled);
        }
        if (options.report) {
            std::ostringstream line;
            line << "[vg call] assembly unit " << unit.name << ": " << unit.members.size()
                 << " sites, reads " << lengths.size() << " bases " << bases << " N50 "
                 << n50_of(lengths) << " strand0 " << labelled[0] << " strand1 " << labelled[1]
                 << " unlabelled " << unlabelled << " discarded-several " << several
                 << " below-floor " << added << '\n';
            unit.report = line.str();
        }
    }
    std::erase_if(taken, [](const auto& read) { return read.second.several; });
    if (taken.empty()) {
        return;
    }
    vector<string> names;
    for (const auto& [read_name, read] : taken) {
        names.push_back(read_name);
    }
    unit.directory = temp_file::create_directory();
    // The unit's phase set, where all its sites share one, and the strands its sites have.
    size_t phase_set = parts.read_strands->phase_set_of(sites[unit.members.front()]->record_key);
    array<bool, 2> has{false, false};
    for (size_t k = 0; k < unit.members.size(); ++k) {
        if (parts.read_strands->phase_set_of(sites[unit.members[k]]->record_key) != phase_set) {
            phase_set = NO_PHASE_SET;
        }
        for (int strand = 0; strand < 2; ++strand) {
            has[strand] = has[strand] || unit.windows[k][strand].has_value();
        }
    }
    unit.unseparated = options.per_strand && !assembled_apart(options.per_strand, phase_set, has);
    if (!assembled_apart(options.per_strand, phase_set, has)) {
        write_reads(unit.directory, taken, names);
        unit.assemblies.push_back(Assembly{.directory = unit.directory});
    } else {
        // Each strand's reads: those `read_sets_of` puts on it.
        vector<string> strand_names[2];
        for (const string& read_name : names) {
            const array<bool, 2> sets =
                read_sets_of(parts.read_strands->read_strand_of(read_name), phase_set, has);
            for (int strand = 0; strand < 2; ++strand) {
                if (sets[strand]) {
                    strand_names[strand].push_back(read_name);
                }
            }
        }
        for (int strand = 0; strand < 2; ++strand) {
            if (strand_names[strand].empty()) {
                continue;
            }
            const string directory = unit.directory + "/strand" + std::to_string(strand);
            std::filesystem::create_directory(directory);
            write_reads(directory, taken, strand_names[strand]);
            unit.assemblies.push_back(Assembly{.directory = directory, .strand = strand});
        }
    }
    if (keep) {
        ofstream out(unit.directory + "/reads.tsv");
        out << "name\tstrand\tphase_set\tsite_read_sets\ttaken\n";
        for (const string& line : read_lines) {
            out << line << '\n';
        }
    }
}

void AssemblyProposer::assemble(Assembly& assembly, int threads) const {
    const bool qualities = std::filesystem::exists(assembly.directory + "/reads.fq");
    assembly.result = options.assembler->assemble(assembly.directory,
                                                  qualities ? "reads.fq" : "reads.fa", threads,
                                                  !assembly.strand.has_value());
}

vector<Alignment> AssemblyProposer::region_of(const Parts& parts,
                                              const vector<const StagedSite*>& scored,
                                              const array<optional<Window>, 2>& windows) const {
    const HandleGraph& graph = *parts.graph;
    // The site's nodes, which the reads scored at it visit, and the nodes near it.
    unordered_set<nid_t> on_site;
    unordered_set<nid_t> near;
    for (const StagedSite* site : scored) {
        for (const Traversal& walk : site->alleles.walks) {
            for (const handle_t& node : walk) {
                on_site.insert(graph.get_id(node));
            }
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
    const vector<pair<nid_t, nid_t>> ranges = id_ranges(near);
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

/// Return the bases a strand's walk across a site with step bases `steps` is called as between
/// the site's bounds: those of its steps other than the bound nodes.
static string called_bases(const StepSequences& steps) {
    string called;
    for (size_t step = 1; step + 1 < steps.size(); ++step) {
        called += steps[step];
    }
    return called;
}

void AssemblyProposer::finish(const Parts& parts, const vector<StagedSite*>& sites, Unit& unit,
                              vector<SiteProposals>& proposed,
                              const function<void(SiteProposals&)>& build, AssemblyCounts& counts,
                              ostream& report,
                              const function<void(vector<RealignTask>&)>& run_tasks) const {
    const PathPositionHandleGraph& graph = *parts.graph;
    // Each site's strands' alleles, scaffolded from the unit's contigs, and those across the
    // unit's run.
    vector<array<optional<ScaffoldedAllele>, 2>> scaffolded(unit.members.size());
    array<optional<ScaffoldedAllele>, 2> across;
    if (!unit.directory.empty()) {
        // The haplotype contigs of an assembly of all the unit's reads, or the primary contigs
        // of each strand's, which serve that strand.
        vector<ScaffoldContig> contigs;
        bool ran = false;
        for (const Assembly& assembly : unit.assemblies) {
            if (!assembly.result.error.empty()) {
                continue;
            }
            ran = true;
            if (!assembly.strand) {
                for (int haplotype = 0; haplotype < 2; ++haplotype) {
                    for (const auto& [name, bases] : assembly.result.haplotypes[haplotype]) {
                        contigs.push_back(ScaffoldContig{
                            .name = "hap" + std::to_string(haplotype + 1) + ":" + name,
                            .bases = bases, .strand = nullopt});
                    }
                }
            } else {
                for (const auto& [name, bases] : assembly.result.primary) {
                    contigs.push_back(ScaffoldContig{
                        .name = "strand" + std::to_string(*assembly.strand) + ":" + name,
                        .bases = bases, .strand = assembly.strand});
                }
            }
        }
        if (ran) {
            counts.contigs += contigs.size();
            counts.unit_lines.push_back(
                sites[unit.members.front()]->id + " " + std::to_string(unit.members.size())
                + " sites: " + std::to_string(contigs.size()) + " haplotype contigs; "
                + (unit.spanned ? "a read spans the unit" : "no read spans the unit")
                + (unit.unseparated ? "; strands not separable, assembled together" : ""));
            auto scaffold = [&](const array<optional<Window>, 2>& windows) {
                array<optional<ScaffoldGuide>, 2> guides;
                for (int strand = 0; strand < 2; ++strand) {
                    if (const optional<Window>& window = windows[strand]) {
                        guides[strand] = ScaffoldGuide{window->before, called_bases(window->steps),
                                                       window->after};
                    }
                }
                return contigs.empty() ? array<optional<ScaffoldedAllele>, 2>()
                                       : scaffold_alleles(guides, contigs);
            };
            for (size_t k = 0; k < unit.members.size(); ++k) {
                scaffolded[k] = scaffold(unit.windows[k]);
            }
            if (unit.span) {
                across = scaffold(unit.span->windows);
            }
        }
        if (!options.keep_directory.empty()) {
            // Keep the assembler's work, with each site strand's bases before, at and after the
            // site, as the scaffolder sees them, and the allele scaffolded for it, with where
            // each stretch of the allele comes from.
            ofstream fasta(unit.directory + "/site_strands.fa");
            ofstream alleles(unit.directory + "/site_alleles.fa");
            ofstream provenance(unit.directory + "/site_alleles.prov");
            // A unit made one site has its run last.
            const size_t written = unit.members.size() + (unit.span ? 1 : 0);
            for (size_t k = 0; k < written; ++k) {
                const bool run = k == unit.members.size();
                const array<optional<Window>, 2>& windows = run ? unit.span->windows
                                                                : unit.windows[k];
                const array<optional<ScaffoldedAllele>, 2>& built = run ? across : scaffolded[k];
                for (int strand = 0; strand < 2; ++strand) {
                    const string label = (run ? unit.span->label : sites[unit.members[k]]->id)
                                         + "_strand" + std::to_string(strand);
                    if (const optional<Window>& window = windows[strand]) {
                        fasta << '>' << label << "_before\n" << window->before << '\n'
                              << '>' << label << "_called\n" << called_bases(window->steps) << '\n'
                              << '>' << label << "_after\n" << window->after << '\n';
                    }
                    if (const optional<ScaffoldedAllele>& allele = built[strand]) {
                        alleles << '>' << label << '\n' << allele->bases << '\n';
                        for (const ScaffoldInterval& stretch : allele->provenance) {
                            provenance << label << '\t' << stretch.from << '\t' << stretch.to << '\t'
                                       << (stretch.from_contig ? "contig" : "fill") << '\t'
                                       << stretch.source << '\t' << stretch.source_from << '\t'
                                       << stretch.source_to << '\n';
                        }
                    }
                }
            }
            fasta.close();
            alleles.close();
            provenance.close();
            const string kept = options.keep_directory + "/" + unit.name;
            std::error_code error;
            std::filesystem::create_directories(options.keep_directory, error);
            std::filesystem::copy(unit.directory, kept,
                                  std::filesystem::copy_options::recursive
                                      | std::filesystem::copy_options::overwrite_existing,
                                  error);
            if (error) {
                report << "[vg call] assembly: cannot keep " << unit.directory << " as " << kept
                     << ": " << error.message() << endl;
            }
        }
        // The assembler's work is let go once its contigs are read.
        temp_file::remove(unit.directory);
    }
    if (unit.span) {
        // The unit as one site across its run: its strands' proposals are made, and the run is
        // made one site (`build`), here.
        const Span& span = *unit.span;
        const StagedSite& first = *span.sites.front();
        SiteProposals run{.run = span.run, .edits_between = span.edits_between};
        // A unit is counted by what it files: the run's strands only where its site is filed.
        const array<size_t, 5> strands_before{counts.alleles, counts.kept, counts.dropped,
                                              counts.refused, counts.realign_failed};
        run.proposals = propose_strands(
            parts, unit.name, span.label, first.record_key, span.sites,
            parts.sites->get_site_start(first.net),
            parts.sites->get_site_end(span.sites.back()->net), span.windows, across, counts,
            report, run_tasks);
        SpanRefusal why = SpanRefusal::none_kept;
        if (!run.proposals.empty()) {
            // What each strand is called as across the run: its bases across the window, with
            // the changes called at the edit sites between the sites.
            for (int strand = 0; strand < 2; ++strand) {
                if (const optional<Window>& window = span.windows[strand]) {
                    AlleleProposal called{.record_key = first.record_key, .strand = strand,
                                          .allele = called_bases(window->steps),
                                          .walk = window->walk};
                    for (size_t i = 0; i < window->walk.size(); ++i) {
                        const string node = graph.get_sequence(window->walk[i]);
                        if (window->steps[i] != node) {
                            called.edits.push_back(AlleleEdit{.step = i, .at = 0,
                                                              .removed = node.size(),
                                                              .added = window->steps[i]});
                        }
                    }
                    run.called.push_back(std::move(called));
                }
            }
            build(run);
            why = SpanRefusal::not_made;
        }
        if (run.site) {
            ++counts.merged;
            counts.run_sites += span.run.members.size();
            counts.between += span.run.members.size() - unit.members.size();
            counts.unphased_edits += span.unphased_edits;
            if (options.report && span.unphased_edits > 0) {
                report << "[vg call] assembly unit " << unit.name << " site " << span.label << ": "
                       << span.unphased_edits << " edit sites with an unphased change called"
                       << " between its snarls, removed with them and written only where an"
                       << " assembled allele carries the change" << endl;
            }
            proposed.push_back(std::move(run));
            return;
        }
        ++counts.apart[(size_t)why];
        restore_strands(counts, strands_before);
        if (options.report) {
            report << "[vg call] assembly unit " << unit.name << " site " << span.label << ": "
                   << (why == SpanRefusal::none_kept ? "no allele kept" : "not made")
                   << ", so its lines above are not counted and its snarls are proposed one by one"
                   << endl;
        }
    }
    for (size_t k = 0; k < unit.members.size(); ++k) {
        const StagedSite& site = *sites[unit.members[k]];
        vector<AlleleProposal> proposals = propose_strands(
            parts, unit.name, site.id, site.record_key, {&site},
            parts.sites->get_site_start(site.net), parts.sites->get_site_end(site.net),
            unit.windows[k], scaffolded[k], counts, report, run_tasks);
        if (!proposals.empty()) {
            proposed.push_back(SiteProposals{.run = SiteRun{{unit.top_members[k]}, {}},
                                             .proposals = std::move(proposals)});
        }
    }
    // Each site proposed on its own is made here too, and one that is not made is left out, to
    // go to read consensus.
    for (SiteProposals& one : proposed) {
        build(one);
    }
    std::erase_if(proposed, [](const SiteProposals& one) { return !one.site; });
}

vector<AlleleProposal> AssemblyProposer::propose_strands(
        const Parts& parts, const string& unit_name, const string& label, size_t record_key,
        const vector<const StagedSite*>& scored, const handle_t& start, const handle_t& end,
        const array<optional<Window>, 2>& both,
        const array<optional<ScaffoldedAllele>, 2>& scaffolded, AssemblyCounts& counts,
        ostream& report, const function<void(vector<RealignTask>&)>& run_tasks) const {
    const PathPositionHandleGraph& graph = *parts.graph;
    vector<AlleleProposal> proposals;
    // Each strand's allele and where it is placed on the strand's called walk.
    array<optional<Placement>, 2> placements;
    string alleles[2];
    // Whether each strand's allele differs from the bases it is called as, those of its steps.
    array<bool, 2> differs{false, false};
    for (int strand = 0; strand < 2; ++strand) {
        if (!both[strand]) {
            continue;
        }
        const Window& window = *both[strand];
        const string called = called_bases(window.steps);
        // An allele no contig gives a base is not proposed.
        const optional<ScaffoldedAllele>& built = scaffolded[strand];
        const bool assembled = built && built->contig_bases > 0;
        optional<Placement> placed;
        if (assembled) {
            placed = place_on_called_walk(graph, window.walk, start, end, built->bases);
        }
        if (options.report) {
            report << "[vg call] assembly unit " << unit_name << " site " << label
                 << " strand " << strand << ": before " << window.before.size() << " called "
                 << called.size() << " after " << window.after.size() << " contigs ";
            if (built && !built->contigs.empty()) {
                for (size_t i = 0; i < built->contigs.size(); ++i) {
                    report << (i == 0 ? "" : ",") << built->contigs[i];
                }
                report << " junctions ";
                for (size_t i = 0; i < built->junctions.size(); ++i) {
                    report << (i == 0 ? "" : ",") << junction_name(built->junctions[i]);
                }
            } else {
                report << "none";
            }
            report << " contig-bases " << (built ? built->contig_bases : 0) << " fill-bases "
                 << (built ? built->fill_bases : 0) << " allele "
                 << (assembled ? std::to_string(built->bases.size()) : string("none")) << ' '
                 << (placed ? "placed" : "refused") << endl;
        }
        if (!placed) {
            ++counts.refused;
        } else {
            ++counts.alleles;
            differs[strand] = built->bases != called;
            alleles[strand] = built->bases;
            placements[strand] = std::move(placed);
        }
    }
    const array<bool, 2> kept = strands_to_propose(placements, differs);
    if (options.report) {
        for (int strand = 0; strand < 2; ++strand) {
            if (placements[strand]) {
                report << "[vg call] assembly unit " << unit_name << " site " << label
                     << " strand " << strand << ": "
                     << (kept[strand] ? "kept" : "dropped")
                     << (differs[strand] ? "" : " same-as-called") << endl;
            }
        }
    }
    for (int strand = 0; strand < 2; ++strand) {
        if (!placements[strand]) {
            continue;
        }
        if (!kept[strand]) {
            ++counts.dropped;
            continue;
        }
        ++counts.kept;
        proposals.push_back(AlleleProposal{.record_key = record_key, .strand = strand,
                                           .allele = std::move(alleles[strand]),
                                           .assembled = true, .walk = both[strand]->walk,
                                           .edits = std::move(placements[strand]->edits)});
    }
    if (!proposals.empty()) {
        realign(parts, both, region_of(parts, scored, both), proposals, counts, run_tasks);
    }
    return proposals;
}

void AssemblyProposer::realign(const Parts& parts, const array<optional<Window>, 2>& windows,
                               const vector<Alignment>& region,
                               vector<AlleleProposal>& proposals, AssemblyCounts& counts,
                               const function<void(vector<RealignTask>&)>& run_tasks) const {
    vector<string> targets;
    vector<shared_ptr<RealignedReads>> realigned;
    for (auto proposal = proposals.begin(); proposal != proposals.end(); ++proposal) {
        const Window& window = *windows[proposal->strand];
        auto reads = make_shared<RealignedReads>();
        reads->site_from = window.before.size() - window.start_bound;
        reads->site_to = window.before.size() + proposal->allele.size() + window.end_bound;
        targets.push_back(window.before + proposal->allele + window.after);
        reads->length = targets.back().size();
        realigned.push_back(std::move(reads));
    }
    // The runs of giraffe are handed to `run_tasks`, which gives each its threads.
    RealignParams params{.vg = own_executable().value_or("vg"),
                         .threads = (size_t)std::max(1, omp_get_max_threads()),
                         .batch_reads = realign_batch,
                         .run_tasks = run_tasks};
    Realigned aligned = realign_reads(targets, region, params);
    if (!aligned.error.empty()) {
        // Without the reads aligned to them, the new alleles cannot be scored as the design
        // asks, so the site keeps none.
        ++counts.realign_failed;
        proposals.clear();
        return;
    }
    for (size_t k = 0; k < realigned.size(); ++k) {
        realigned[k]->by_read = std::move(aligned.by_allele[k]);
        proposals[k].realigned = std::move(realigned[k]);
    }
}


}
