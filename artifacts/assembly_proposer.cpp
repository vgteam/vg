#include <algorithm>
#include <chrono>
#include <thread>
#include <tuple>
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
#include <iomanip>
#include <iostream>
#include <cctype>
#include <map>
#include <set>
#include <sstream>
#include <string_view>
#include <unordered_map>
#include <unordered_set>

#include <sys/stat.h>

#include "assembly_proposer.hpp"
#include "allele_placement.hpp"
#include "allele_realign.hpp"
#include "external_program.hpp"
#include "output_file.hpp"
#include "proposal_step.hpp"
#include "read_strand_table.hpp"
#include "repeat_content.hpp"
#include "../src/snarls.hpp"
#include "../src/statistics.hpp"
#include "../src/utility.hpp"

namespace vg::multipass {

using namespace std;

/// A site is assembled where, on either strand, at least this share of the strand's reads over
/// one stretch of `signal_window` bases of its called walk have a large indel there (see
/// `local_share`).
static constexpr double min_share = 0.1;
static constexpr size_t signal_window = 1000;
/// A strand's reads are those with a record that has `min_window_bases` bases or more on the
/// nodes the strand's walk takes within `flank_bases` bases of the site, on either strand. The
/// strand's guide for the scaffolder has as many bases on either side.
static constexpr size_t flank_bases = 300000;
static constexpr size_t min_window_bases = 1000;
/// The region's reads, those with a record on the nodes either strand's walk takes within this
/// many bases of the site, are aligned to each new allele with this many bases of its strand on
/// either side.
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
/// The fewest reads in a run of giraffe where an allele's reads are split into several runs so
/// that more can go at once, and the most threads a run asks for: one thread for each 125 of its
/// reads, and no fewer than `assembler_threads`.
static constexpr size_t realign_batch = 300;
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
    /// The strand's bases up to the end of the start bound node, and from the start of the end
    /// bound node, `flank_bases` of each where its called walk has them: the scaffolder's guide.
    string guide_before;
    string guide_after;
    /// The start bound node of each top-level site before the site, read forwards, that the
    /// guide spells as the node's own bases, and where it ends on the guide.
    unordered_map<handle_t, size_t> start_ends;
    /// The end bound node of each top-level site after the site, likewise, and where it starts,
    /// counted from the start of `guide_after`.
    unordered_map<handle_t, size_t> end_starts;
    /// The bases of the start and end bound nodes on the strand.
    size_t start_bound = 0;
    size_t end_bound = 0;
    /// The bases of each step of `walk`.
    StepSequences steps;
};

struct AssemblyProposer::Assembly {
    /// The directory it runs in, and its contigs or why it failed. A copy of its run moved to the
    /// lane runs in `lane` under it.
    string directory;
    ReadAssembler::Contigs result;
    /// The strand whose reads it assembles, or none where it assembles all of a unit's.
    optional<int> strand;
    /// The bases of its reads.
    size_t bases = 0;
    /// The copies of the unit's region its reads cover: the fewest of its sites' ploidies for all of
    /// the unit's reads, and one for one strand's.
    int copies = 2;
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
    /// The records left out of the unit's reads for having fewer than `min_window_bases` bases
    /// on its window.
    LimitCount short_reads;
    /// The nodes its reads are taken on beyond its windows' (`unit_read_nodes`).
    size_t site_nodes = 0;
    /// The unit's name for its report and kept directory: its first site's id, made safe for a
    /// file name.
    string name;
    /// The index of each member in the top-level sites.
    vector<size_t> top_members;
    /// The run of a unit of several sites, where they can be one site.
    unique_ptr<Span> span;
    /// Whether the unit was made of several by `AssemblyOptions::pools`: its sites are never made
    /// one site.
    bool pooled = false;
    /// Its report line on its reads, under `AssemblyOptions::report`, written once all units'
    /// reads are.
    string report;
    /// The alleles its finish offered for proposal, scaffolded.
    vector<ScaffoldedAllele> alleles;
    /// The top-level sites in a site its finish made again with an assembled allele. A unit's
    /// growths reach only sites on its own windows, which no other unit's share, so each unit
    /// keeps its own.
    unordered_set<size_t> claimed;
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

/// Return the bases strand `strand` calls on `node`, read as `node` reads it, where a walk gives
/// it `bases`: the node's own bases with the changes the strand carries at the top-level edit
/// sites on it, or `bases` where they are not the node's own (a site under the walk's site
/// changes them). Every bases a strand is given on a node come from here, whichever walk reaches
/// the node and whichever way it is read.
static string called_on(const HandleGraph& graph, const AlleleSplicer& splicer,
                        const unordered_map<nid_t, vector<const StagedSite*>>& edits_on,
                        handle_t node, string bases, int strand) {
    const auto on_node = edits_on.find(graph.get_id(node));
    if (on_node == edits_on.end() || bases != graph.get_sequence(node)) {
        return bases;
    }
    return splicer.node_sequence(node, on_node->second, strand);
}

void walk_on(const PathPositionHandleGraph& graph, const AlleleSplicer& splicer,
             const unordered_map<handle_t, pair<const StagedSite*, bool>>& entered,
             const unordered_map<nid_t, vector<const StagedSite*>>& edits_on, path_handle_t path,
             handle_t from, int strand, const StagedSite* left,
             const function<bool(handle_t, const string&)>& visit, bool* off_walk) {
    handle_t at = from;
    while (true) {
        const auto entering = entered.find(at);
        Traversal walk;
        StepSequences steps;
        const bool entered_site = entering != entered.end() && entering->second.first != left;
        if (entered_site && splicer.strand_walk(*entering->second.first, strand, walk, steps)
            && walk.size() >= 2) {
            // Cross the site along the strand's walk, from its second step to its last.
            const bool backwards = entering->second.second;
            const size_t count = walk.size();
            for (size_t k = 1; k < count; ++k) {
                const size_t i = backwards ? count - 1 - k : k;
                const handle_t node = backwards ? graph.flip(walk[i]) : walk[i];
                string bases =
                    called_on(graph, splicer, edits_on, walk[i],
                              steps.empty() ? graph.get_sequence(walk[i]) : steps[i], strand);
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
        if (entered_site && off_walk != nullptr) {
            *off_walk = true;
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
        const handle_t step_node = graph.get_handle_of_step(
            along ? graph.get_next_step(*on_path) : graph.get_previous_step(*on_path));
        const handle_t node = along ? step_node : graph.flip(step_node);
        if (!visit(node, called_on(graph, splicer, edits_on, node, graph.get_sequence(node),
                                   strand))) {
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
    for (const handle_t& node : window.walk) {
        window.nodes.push_back(graph.get_id(node));
    }
    window.near = window.nodes;
    // The strand's bases on each step, as `walk_on` gives them on every node it reaches.
    for (size_t k = 0; k < window.walk.size(); ++k) {
        window.steps.push_back(called_on(
            graph, splicer, walks.edits_on, window.walk[k],
            steps.empty() ? graph.get_sequence(window.walk[k]) : steps[k], strand));
    }
    auto step_length = [&](size_t i) { return window.steps[i].size(); };
    auto step_bases = [&](size_t i) { return window.steps[i]; };
    window.before = step_bases(0);
    window.after = step_bases(window.walk.size() - 1);
    window.start_bound = window.before.size();
    window.end_bound = window.after.size();
    window.guide_before = window.before;
    window.guide_after = window.after;
    if (!graph.has_path(site.reference.path_name)) {
        return window;
    }
    const path_handle_t path = graph.get_path_handle(site.reference.path_name);
    const int64_t flank = flank_bases;
    const int64_t near = realign_flank;
    // Whether `node`, as the walk reads it, is a bound node of a top-level site the walk enters
    // at `entering`, and the guide spells it as the node's own bases.
    auto bound_spelled = [&](const handle_t& entering, const handle_t& node, const string& bases) {
        return walks.entered.contains(entering) && bases == graph.get_sequence(node);
    };
    // After the end bound: the nodes that start fewer than `flank` bases after it starts. The
    // guide goes on as far as the strand's called walk does.
    bool off_walk = false;
    int64_t at = (int64_t)step_length(window.walk.size() - 1);
    walk_on(graph, splicer, walks.entered, walks.edits_on, path, window.walk.back(), strand,
            &site, [&](handle_t node, const string& bases) {
                if (window.after.size() < flank_max) {
                    window.after += bases;
                }
                const bool guiding = !off_walk && window.guide_after.size() < flank_bases;
                if (guiding) {
                    if (bound_spelled(graph.flip(node), node, bases)) {
                        window.end_starts.emplace(node, window.guide_after.size());
                    }
                    window.guide_after += bases;
                }
                if (at >= flank) {
                    return window.after.size() < flank_max
                           || (!off_walk && window.guide_after.size() < flank_bases);
                }
                window.nodes.push_back(graph.get_id(node));
                if (at < near) {
                    window.near.push_back(graph.get_id(node));
                }
                at += (int64_t)bases.size();
                return true;
            }, &off_walk);
    // Before the start bound: the nodes that start no more than `flank` bases before it ends.
    // The bases before it are gathered read leftwards, and turned at the end.
    off_walk = false;
    at = -(int64_t)step_length(0);
    string leftwards;
    string guide_leftwards;
    // The start bound nodes on the guide, read forwards, and the guide bases after their ends.
    vector<pair<handle_t, size_t>> start_ends;
    walk_on(graph, splicer, walks.entered, walks.edits_on, path, graph.flip(window.walk.front()),
            strand, &site, [&](handle_t node, const string& bases) {
                if (leftwards.size() + window.start_bound < flank_max) {
                    leftwards += bases;
                }
                const bool guiding =
                    !off_walk && guide_leftwards.size() + window.start_bound < flank_bases;
                if (guiding) {
                    if (bound_spelled(graph.flip(node), node, bases)) {
                        start_ends.emplace_back(graph.flip(node),
                                                guide_leftwards.size() + window.start_bound);
                    }
                    guide_leftwards += bases;
                }
                if (at - (int64_t)bases.size() < -flank) {
                    return leftwards.size() + window.start_bound < flank_max
                           || (!off_walk
                               && guide_leftwards.size() + window.start_bound < flank_bases);
                }
                window.nodes.push_back(graph.get_id(node));
                if (at - (int64_t)bases.size() >= -near) {
                    window.near.push_back(graph.get_id(node));
                }
                at -= (int64_t)bases.size();
                return true;
            }, &off_walk);
    window.before = reverse_complement(leftwards) + window.before;
    if (window.before.size() > flank_max) {
        window.before.erase(0, window.before.size() - flank_max);
    }
    window.after.resize(std::min(window.after.size(), flank_max));
    window.guide_before = reverse_complement(guide_leftwards) + window.guide_before;
    if (window.guide_before.size() > flank_bases) {
        window.guide_before.erase(0, window.guide_before.size() - flank_bases);
    }
    window.guide_after.resize(std::min(window.guide_after.size(), flank_bases));
    // Only the bound nodes wholly on the guide are kept.
    for (const auto& [node, after_end] : start_ends) {
        if (after_end + graph.get_length(node) <= window.guide_before.size()) {
            window.start_ends.emplace(node, window.guide_before.size() - after_end);
        }
    }
    std::erase_if(window.end_starts, [&](const auto& found) {
        return found.second + graph.get_length(found.first) > window.guide_after.size();
    });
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
/// qualities) and `reads.names`, in the order of their names. Return the bases of the reads written. Throw
/// where a file cannot be written.
static size_t write_reads(const string& directory, const map<string, TakenRead>& reads,
                          const vector<string>& names) {
    const bool qualities = std::ranges::all_of(names, [&](const string& name) {
        return reads.at(name).quality.size() == reads.at(name).sequence.size();
    });
    const string reads_path = directory + (qualities ? "/reads.fq" : "/reads.fa");
    const string names_path = directory + "/reads.names";
    ofstream out = open_output_file(reads_path);
    ofstream listed = open_output_file(names_path);
    size_t bases = 0;
    for (const string& name : names) {
        const TakenRead& read = reads.at(name);
        write_read(out, name, read.sequence, read.quality, qualities);
        listed << name << '\n';
        bases += read.sequence.size();
    }
    close_output_file(out, reads_path);
    close_output_file(listed, names_path);
    return bases;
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

bool HifiasmAssembler::well_under_way(const string& directory) const {
    // hifiasm writes "==> corrected reads for round 1" to its log as its first round of read
    // correction ends.
    ifstream log(directory + "/hifiasm.log");
    string line;
    while (getline(log, line)) {
        if (line.find("corrected reads for round 1") != string::npos) {
            return true;
        }
    }
    return false;
}

AssemblerDatasheet HifiasmAssembler::datasheet() const {
    // Fitted to the runs of hifiasm 0.25.0-r726 on the 247 read sets of a whole-genome call of HG002
    // (ONT reads at 44x) on CHM13, given no genome size. On the 199 read sets whose stretch of CHM13
    // was known, a least-squares fit gives log CPU time = c + 1.24 log(read bases) + log(11) x (the
    // repeated share of the stretch), with leave-one-out R2 0.86. It ranks the costly read sets
    // apart from the rest, but cannot tell the costliest among them: chr19's centromere took two
    // thirds of hifiasm's CPU time and was eleventh by predicted cost. 27 read sets had 1 Mb or more
    // of high-copy bases in their stretch (the least of them 1.16 Mb; of the rest, the most had
    // 0.24 Mb), and the 23 costliest read sets were among them. chr19's and chr11's centromeres and
    // the long arm of chrY were the three costliest, and each of the other 24 took 8 CPU hours or
    // less. A read set of 50 Mb of reads (100 MB of FASTQ) or less took half a minute at the median
    // on four threads, and five minutes at the most.
    static_assert(RepeatContent::kmer_length == 31 && RepeatContent::minimizer_window == 50
                      && RepeatContent::repeated_places == 10
                      && RepeatContent::high_copy_places == 100,
                  "hifiasm's numbers were fitted to repeat content measured with these settings");
    return AssemblerDatasheet{.cost_size_power = 1.24,
                              .cost_repeat_factor = 11.0,
                              .far_more_high_copy_bases = 1e6,
                              .lane_after = std::chrono::minutes(10),
                              .short_run_bases = 50e6,
                              .short_run_wait = std::chrono::minutes(5)};
}

size_t assembly_genome_size(size_t bases, double coverage, int copies) {
    if (!(coverage > 0.0) || copies < 2) {
        return 0;
    }
    const double size = (double)bases / (coverage * copies / 2.0);
    return size >= 1.0 && size < 1e15 ? (size_t)std::llround(size) : 0;
}

ReadAssembler::Contigs HifiasmAssembler::assemble(const string& directory, const string& reads,
                                                  int threads, bool haplotypes, size_t genome_size,
                                                  const std::atomic<bool>* stop) const {
    Contigs contigs;
    vector<string> arguments = {program, "--ont", "-t", std::to_string(threads), "-f0"};
    if (genome_size > 0) {
        // hifiasm reads a genome size only with a suffix such as k. Given one, it takes the k-mer
        // coverage peak nearest the reads' bases over the genome size.
        std::ostringstream size;
        size << std::fixed << std::setprecision(3) << (double)genome_size / 1000.0 << "k";
        arguments.emplace_back("--hg-size");
        arguments.push_back(size.str());
    }
    arguments.insert(arguments.end(), {"-o", "asm", reads});
    const ExternalProgramResult ran = run_program(ExternalProgram{
        .arguments = arguments,
        .directory = directory, .stdout_file = "hifiasm.out", .stderr_file = "hifiasm.log",
        .stop = stop});
    if (!ran.ok()) {
        contigs.error = ran.error;
        contigs.stopped = ran.stopped;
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

ReadDepth two_copy_read_depth(StagedSiteTable& staged, const EditSnarlDecompositionOverlay& sites) {
    // The number of sites with each read count.
    map<size_t, size_t> sites_with;
    staged.for_each([&sites_with, &sites](const StagedSite& site) {
        if (site.placement.level == 0 && !sites.is_edit(site.net) && site.ploidy == 2
            && !site.genotype.empty() && site.score != nullptr && site.score->n_reads > 0) {
            ++sites_with[site.score->n_reads];
        }
    });
    const SummaryStatistics statistics = summary_statistics(sites_with);
    return ReadDepth{.median = statistics.median, .sites = statistics.number_of_values};
}

AssemblyCoverage assembly_coverage(const optional<double>& given,
                                   const function<ReadDepth()>& measure, size_t min_sites) {
    if (given.has_value()) {
        return AssemblyCoverage{.coverage = *given, .measured = std::nullopt};
    }
    const ReadDepth depth = measure();
    return AssemblyCoverage{.coverage = depth.sites >= min_sites ? depth.median : 0.0,
                            .measured = depth};
}

unordered_set<nid_t> unit_read_nodes(const HandleGraph& graph,
                                     const vector<pair<handle_t, handle_t>>& site_bounds,
                                     unordered_set<nid_t> window) {
    for (const auto& [start, end] : site_bounds) {
        const unordered_set<nid_t> inside = site_contents(graph, start, end, true).first;
        window.insert(inside.begin(), inside.end());
    }
    return window;
}

string reference_stretch(const PathPositionHandleGraph& graph, path_handle_t path,
                         const unordered_set<nid_t>& nodes) {
    // The first and the last step of the path on the nodes, each with where it starts on the path.
    optional<pair<size_t, step_handle_t>> first;
    optional<pair<size_t, step_handle_t>> last;
    for (const nid_t id : nodes) {
        graph.for_each_step_on_handle(graph.get_handle(id), [&](const step_handle_t& step) {
            if (graph.get_path_handle_of_step(step) != path) {
                return true;
            }
            const size_t start = graph.get_position_of_step(step);
            if (!first || start < first->first) {
                first.emplace(start, step);
            }
            if (!last || start > last->first) {
                last.emplace(start, step);
            }
            return false;
        });
    }
    string bases;
    if (!first) {
        return bases;
    }
    for (step_handle_t step = first->second; step != graph.path_end(path);
         step = graph.get_next_step(step)) {
        bases += graph.get_sequence(graph.get_handle_of_step(step));
        if (step == last->second) {
            break;
        }
    }
    return bases;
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

/// Add the counts of `more` to `into`.
static void add_counters(ScaffoldCounters& into, const ScaffoldCounters& more) {
    into.bridges += more.bridges;
    into.bound_moves += more.bound_moves;
    into.far_moves += more.far_moves;
    into.refused_moves += more.refused_moves;
    into.outvoted_bridges += more.outvoted_bridges;
    into.contained += more.contained;
    into.stray_landings += more.stray_landings;
    into.misplaced_flank_landings += more.misplaced_flank_landings;
    into.other_orientation_flank_landings += more.other_orientation_flank_landings;
    into.fold_backs += more.fold_backs;
    into.skipped_bridges += more.skipped_bridges;
    into.skipped_bridge_bases += more.skipped_bridge_bases;
    into.flankless_contigs += more.flankless_contigs;
    into.flankless_bases += more.flankless_bases;
    into.end_flank_stops += more.end_flank_stops;
    into.no_anchor += more.no_anchor;
    into.min_anchors += more.min_anchors;
    into.jump += more.jump;
    into.flank_edge += more.flank_edge;
    into.band += more.band;
}

AssemblyCounts& AssemblyCounts::operator+=(const AssemblyCounts& other) {
    sites += other.sites;
    selected += other.selected;
    units += other.units;
    assemblies += other.assemblies;
    contigs += other.contigs;
    units_assembled += other.units_assembled;
    abut_joins += other.abut_joins;
    fill_joins += other.fill_joins;
    fill_bases += other.fill_bases;
    contigs_left_out += other.contigs_left_out;
    partition_rescaffolds += other.partition_rescaffolds;
    left_out_bases += other.left_out_bases;
    unit_lines.insert(unit_lines.end(), other.unit_lines.begin(), other.unit_lines.end());
    alleles += other.alleles;
    kept += other.kept;
    dropped += other.dropped;
    refused += other.refused;
    realign_failed += other.realign_failed;
    programs_failed += other.programs_failed;
    several += other.several;
    merged += other.merged;
    run_sites += other.run_sites;
    between += other.between;
    for (size_t i = 0; i < apart.size(); ++i) {
        apart[i] += other.apart[i];
    }
    grown += other.grown;
    grown_sites += other.grown_sites;
    for (size_t i = 0; i < growth_refused.size(); ++i) {
        growth_refused[i] += other.growth_refused[i];
    }
    candidates_stopped += other.candidates_stopped;
    unused.insert(unused.end(), other.unused.begin(), other.unused.end());
    add_counters(scaffolder, other.scaffolder);
    short_reads += other.short_reads;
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

void count_joins(const ScaffoldedAllele& allele, AssemblyCounts& counts) {
    counts.abut_joins += std::ranges::count(allele.junctions, ScaffoldJunction::abut);
    counts.fill_joins += std::ranges::count(allele.junctions, ScaffoldJunction::fill);
    counts.fill_bases += allele.fill_bases;
}

void note_left_out(const string& unit, const vector<ScaffoldContig>& contigs,
                   const vector<ScaffoldedAllele>& alleles, AssemblyCounts& counts) {
    // A contig is used under its name with its orientation, `+` or `-`, after it.
    unordered_set<string> used;
    vector<string> bases;
    for (const ScaffoldedAllele& allele : alleles) {
        for (const string& placed : allele.contigs) {
            used.insert(placed.substr(0, placed.size() - 1));
        }
        bases.push_back(allele.bases);
    }
    for (const ScaffoldContig& contig : contigs) {
        if (used.contains(contig.name)) {
            continue;
        }
        const size_t missing = bases_not_in(contig.bases, bases);
        ++counts.contigs_left_out;
        counts.left_out_bases += missing;
        counts.unit_lines.push_back(unit + " contig " + contig.name + " left out: "
                                    + std::to_string(contig.bases.size()) + " bases, "
                                    + std::to_string(missing) + " bases not in either allele");
    }
}

string join_summary(const AssemblyCounts& counts) {
    return "[vg call] assembly: joins: " + std::to_string(counts.abut_joins) + " abut, "
           + std::to_string(counts.fill_joins) + " fill with " + std::to_string(counts.fill_bases)
           + " fill bases; " + std::to_string(counts.contigs_left_out)
           + " contigs left out, with " + std::to_string(counts.left_out_bases)
           + " bases not in either allele; " + std::to_string(counts.partition_rescaffolds)
           + " sites scaffolded again without contigs given to another site";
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
    /// The splicer that gives the strands' walks, which outlives the selection.
    const AlleleSplicer* splicer = nullptr;
    StrandWalks walks;
    /// The units, by their first site.
    map<size_t, Unit> units;
    /// The top-level sites with a phase and a call, and their start and end bounds as their
    /// chain reads them.
    vector<StagedSite*> top_level;
    vector<handle_t> starts_of;
    vector<handle_t> ends_of;
    /// Each of them by its start bound, and by its end bound read backwards.
    unordered_map<handle_t, size_t> starts;
    unordered_map<handle_t, size_t> flipped_ends;
    /// The start bounds of the top-level sites with no phase or call.
    unordered_set<handle_t> uncalled;
    /// The edit sites on each node, with or without a phase.
    unordered_map<nid_t, vector<const StagedSite*>> edits_on;
    /// The selected sites, as indices in `top_level`, by the IDs of their bound nodes.
    unordered_map<nid_t, vector<size_t>> selected_bounds;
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

static string file_safe(const string& name);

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

/// Run `work` on `count` threads at once, and return once each has returned. The threads are
/// made once and kept until the process ends. A thread that runs OpenMP code is an OpenMP root,
/// and when it ends libomp frees the memory of the tasks it made, though threads of its teams
/// that ran those tasks still list that memory as theirs to give back, and give it back on a
/// later task: so a thread of the scheduler must not end.
static void run_on_kept_threads(size_t count, const function<void()>& work) {
    struct Kept {
        std::mutex guard;
        std::condition_variable changed;
        const function<void()>* work = nullptr;
        size_t to_start = 0;
        size_t running = 0;
        size_t made = 0;
    };
    // Never destroyed, since its threads wait on it until the process ends.
    static Kept* const kept = new Kept();
    static std::mutex one_call;
    std::scoped_lock one_at_a_time(one_call);
    std::unique_lock<std::mutex> lock(kept->guard);
    for (; kept->made < count; ++kept->made) {
        std::thread([]() {
            std::unique_lock<std::mutex> waiting(kept->guard);
            while (true) {
                kept->changed.wait(waiting, []() { return kept->to_start > 0; });
                --kept->to_start;
                const function<void()>& given = *kept->work;
                waiting.unlock();
                given();
                waiting.lock();
                --kept->running;
                kept->changed.notify_all();
            }
        }).detach();
    }
    kept->work = &work;
    kept->to_start = count;
    kept->running = count;
    kept->changed.notify_all();
    kept->changed.wait(lock, []() { return kept->running == 0; });
}

/// Return the report line on a run of an assembly that `job` starts, of the unit named
/// `unit_name` with `footprint`.
static string assembly_start_line(const string& unit_name, const AssemblyJobDispatcher::Job& job,
                                  const WindowFootprint& footprint) {
    const bool moved = job.kind == AssemblyJobDispatcher::Job::Kind::move_to_lane;
    std::ostringstream line;
    line << "[vg call] assembly unit " << unit_name
         << (moved ? ": moved to the lane, on " : ": assembled on ") << job.threads << " threads";
    if (moved) {
        line << ", its run off the lane stopped";
    } else if (job.lane) {
        line << ", in the lane";
    }
    if (job.short_run) {
        line << ", while a costlier assembly waits for threads";
    }
    line << " (reference span " << (size_t)footprint.span_bases << " bp, repeated "
         << footprint.repeats.repeated << " bp, high-copy " << footprint.repeats.high_copy << " bp)";
    return line.str();
}

WindowFootprint AssemblyProposer::footprint(const Parts& parts, const StagedSite& site,
                                            const Unit& unit) const {
    const PathPositionHandleGraph& graph = *parts.graph;
    unordered_set<nid_t> nodes;
    auto add = [&nodes](const optional<Window>& strand) {
        if (strand) {
            nodes.insert(strand->nodes.begin(), strand->nodes.end());
        }
    };
    for (const array<optional<Window>, 2>& both : unit.windows) {
        std::ranges::for_each(both, add);
    }
    if (unit.span) {
        std::ranges::for_each(unit.span->windows, add);
    }
    WindowFootprint found;
    for (const nid_t id : nodes) {
        found.window_bases += (double)graph.get_length(graph.get_handle(id));
    }
    const string& path_name = site.reference.path_name;
    if (graph.has_path(path_name)) {
        const string bases = reference_stretch(graph, graph.get_path_handle(path_name), nodes);
        found.span_bases = (double)bases.size();
        found.repeats = RepeatContent::of(bases);
    }
    return found;
}

/**
 * The crew of worker threads that runs the jobs of one call of `propose()`, in the order and on the
 * threads that its dispatcher says.
 *
 * Each worker asks the dispatcher for a job, runs it with the lock let go, and then tells the
 * dispatcher that it ended. A finish hands its runs of giraffe to the crew's queue and helps run
 * them. It gives its threads back to the dispatcher as it first queues runs, and does not take them
 * back. A worker runs a queued run of giraffe, on threads the dispatcher lends, before it asks for a
 * job. Each unit's proposals and counts are kept apart and taken in the order of the units, whenever
 * each unit ended. The units' report lines on their reads are written in the order of the units once
 * all are written, and a finish writes its unit's other report lines as the unit ends.
 */
class AssemblyProposer::Crew {
public:
    /**
     * Make a crew for `proposer` that runs the jobs of `units`, the units of `selected` made from
     * `sites`, as `dispatcher` orders them. `build` makes each proposal's site. The genome size
     * given to each assembly is computed from `coverage`.
     */
    Crew(const AssemblyProposer& proposer, const Parts& parts, const vector<StagedSite*>& sites,
         const Selected& selected, const function<void(SiteProposals&)>& build,
         const vector<Unit*>& units, AssemblyJobDispatcher&& dispatcher, double coverage);

    /// Run every job on `workers` worker threads, and return once every unit is finished. The
    /// worker threads are made once and live until the process ends (`run_on_kept_threads`).
    void run(size_t workers);

    /// Add each unit's proposals to `proposed`, and what its jobs did to `counts`, in the order of
    /// the units.
    void take_results(vector<SiteProposals>& proposed, AssemblyCounts& counts);

private:
    using Job = AssemblyJobDispatcher::Job;
    using Order = AssemblyJobDispatcher::Order;

    /// What a job made: the bases of each assembly's reads, where it wrote a unit's reads, and the
    /// contigs, where it ran an assembly.
    struct JobResult {
        vector<double> read_bases;
        ReadAssembler::Contigs contigs;
    };

    /// What a unit's jobs made: its proposals, what its finish did, and its report lines on its
    /// reads.
    struct UnitResult {
        vector<SiteProposals> proposed;
        AssemblyCounts counts;
        string reads_report;
    };

    /// The stop flags of a running assembly: its first run's, and its copy's, where it moved to the
    /// lane.
    struct StopFlags {
        shared_ptr<std::atomic<bool>> first = make_shared<std::atomic<bool>>(false);
        shared_ptr<std::atomic<bool>> copy;
    };

    /// A run of giraffe that a finish handed out: the run, the threads it asks for, and the count of
    /// the finish's runs not yet ended.
    struct QueuedRun {
        RealignTask* task = nullptr;
        int threads = 0;
        size_t* left = nullptr;
    };

    /// Run queued runs of giraffe, and the jobs the dispatcher orders, until it says all are done.
    void work();

    /// Return the stop flag of the assembler run that `job` starts, or nothing for a job that runs
    /// no assembler. A move to the lane sets the stop flag of the assembly's first run. The lock is
    /// held.
    shared_ptr<std::atomic<bool>> stop_flag_for(const Job& job);

    /**
     * Run `job` with the lock let go, holding `held` of the threads besides the lane's. Its
     * assembler run, where it has one, stops once `stop` is true. A finish sets `held` to 0 as it
     * gives its threads back.
     *
     * @return The bases of the reads of the unit's assemblies, where the job wrote them, and the
     * run's contigs, where it ran an assembly.
     */
    JobResult run_job(const Job& job, int& held, const std::atomic<bool>* stop);

    /// Tell the dispatcher that `job` ended, and keep what it made, `made`: the bases of a unit's
    /// reads, or a run's contigs. The caller has given back the job's threads and holds the lock.
    /// Return the report lines to write once the lock is let go, if any.
    string job_ended(const Job& job, JobResult& made);

    /// Queue `tasks`, the runs of giraffe of a finish that holds `held` threads, give the finish's
    /// threads back to the dispatcher, and help run the queue until all of `tasks` have ended.
    /// TODO: the rest of the finish runs on its job's threads, which the dispatcher counts as free
    /// from then on. Should the finish take them back once its runs of giraffe end?
    void run_giraffe(vector<RealignTask>& tasks, int& held);

    /// Return whether the first queued run of giraffe can start: on the threads it asks for, or on
    /// fewer that are free, since giraffe aligns a read the same way on any number. The lock is
    /// held.
    bool giraffe_can_start() const;

    /// Run the first queued run of giraffe on this thread. The lock is held on entry and on return.
    void run_first_giraffe(std::unique_lock<std::mutex>& lock);

    const AssemblyProposer& proposer;
    const Parts& parts;
    const vector<StagedSite*>& sites;
    const Selected& selected;
    const function<void(SiteProposals&)>& build;
    /// The units, by their index among the dispatcher's.
    vector<Unit*> units;
    /// The dispatcher that says which job starts next, and on how many threads.
    AssemblyJobDispatcher dispatcher;
    /// The coverage that the genome size given to each assembly is computed from.
    const double coverage;
    /// What each unit's jobs made, by unit.
    vector<UnitResult> results;
    /// How many units' reads are written.
    size_t units_written = 0;
    /// How many assemblies the written units' reads make.
    size_t assemblies = 0;
    /// The stop flags of each running assembly, by unit and assembly.
    std::map<pair<size_t, int>, StopFlags> stop_flags;
    /// The runs of giraffe handed out, in the order they were handed out.
    std::deque<QueuedRun> queued;
    /// Held while the dispatcher, the queue, the stop flags, the counts of units written and of
    /// assemblies, or the units' report lines on their reads are used, and while the assemblies'
    /// contigs are set.
    std::mutex guard;
    /// Signalled when a job or a run of giraffe ends, runs of giraffe are queued, or the lane
    /// closes.
    std::condition_variable changed;
    /// Held while report lines are written, so that each unit's lines stay together.
    std::mutex reporting;
};

AssemblyProposer::Crew::Crew(const AssemblyProposer& proposer, const Parts& parts,
                             const vector<StagedSite*>& sites, const Selected& selected,
                             const function<void(SiteProposals&)>& build,
                             const vector<Unit*>& units, AssemblyJobDispatcher&& dispatcher,
                             double coverage)
    : proposer(proposer), parts(parts), sites(sites), selected(selected), build(build),
      units(units), dispatcher(std::move(dispatcher)), coverage(coverage),
      results(units.size()) {}

void AssemblyProposer::Crew::run(size_t workers) {
    run_on_kept_threads(workers, [this]() { work(); });
}

void AssemblyProposer::Crew::take_results(vector<SiteProposals>& proposed, AssemblyCounts& counts) {
    counts.assemblies += assemblies;
    for (UnitResult& result : results) {
        counts += result.counts;
        std::ranges::move(result.proposed, std::back_inserter(proposed));
    }
}

void AssemblyProposer::Crew::work() {
    std::unique_lock<std::mutex> lock(guard);
    while (true) {
        if (giraffe_can_start()) {
            run_first_giraffe(lock);
            continue;
        }
        const Order order = dispatcher.next(AssemblyJobDispatcher::Clock::now(), !queued.empty());
        if (order.kind == Order::Kind::done) {
            return;
        }
        if (order.kind == Order::Kind::lane_closed) {
            changed.notify_all();
            if (proposer.options.report) {
                // The line is written with the lock let go, so that no other worker waits on it.
                const int lane_threads = dispatcher.lane_threads();
                lock.unlock();
                {
                    std::scoped_lock writing_lines(reporting);
                    cerr << "[vg call] assembly: no unit left to assemble can use the lane, so its "
                         << lane_threads << " threads go to the other jobs" << endl;
                }
                lock.lock();
            }
            continue;
        }
        if (order.kind == Order::Kind::wait) {
            // A wait ends at least every half minute, to see an assembly that has run off the lane
            // long enough to move to it.
            changed.wait_for(lock, std::chrono::seconds(30));
            continue;
        }
        const Job job = order.job;
        const shared_ptr<std::atomic<bool>> stop = stop_flag_for(job);
        // The report line on a run is made with the lock held, and written after it is let go.
        string start_line;
        if (stop && proposer.options.report) {
            start_line = assembly_start_line(units[job.unit]->name, job, dispatcher.footprint(job.unit));
        }
        int held = job.held;
        lock.unlock();
        if (!start_line.empty()) {
            std::scoped_lock writing_lines(reporting);
            cerr << start_line << endl;
        }
        JobResult made = run_job(job, held, stop.get());
        lock.lock();
        dispatcher.release(job, held);
        const string lines = job_ended(job, made);
        changed.notify_all();
        if (!lines.empty()) {
            lock.unlock();
            {
                std::scoped_lock writing_lines(reporting);
                cerr << lines;
            }
            lock.lock();
        }
    }
}

shared_ptr<std::atomic<bool>> AssemblyProposer::Crew::stop_flag_for(const Job& job) {
    if (job.kind == Job::Kind::assemble) {
        return stop_flags[{job.unit, job.assembly}].first;
    }
    if (job.kind == Job::Kind::move_to_lane) {
        // The first run stops, and the copy's contigs are kept, unless the first run ends before it
        // sees its flag.
        StopFlags& flags = stop_flags.at({job.unit, job.assembly});
        flags.copy = make_shared<std::atomic<bool>>(false);
        flags.first->store(true);
        return flags.copy;
    }
    return nullptr;
}

AssemblyProposer::Crew::JobResult AssemblyProposer::Crew::run_job(const Job& job, int& held,
                                                                  const std::atomic<bool>* stop) {
    // What the job runs on OpenMP, the placement of an allele and the indexes of an allele, takes
    // the job's threads.
    omp_set_num_threads(job.threads);
    Unit& unit = *units[job.unit];
    JobResult made;
    if (job.kind == Job::Kind::write_reads) {
        proposer.prepare(parts, sites, unit);
        for (const Assembly& assembly : unit.assemblies) {
            made.read_bases.push_back((double)assembly.bases);
        }
    } else if (job.kind == Job::Kind::finish) {
        UnitResult& result = results[job.unit];
        std::ostringstream report;
        proposer.finish(parts, sites, unit, selected, result.proposed, build, result.counts, report,
                        // As many runs of giraffe can go at once as there are threads for runs
                        // that ask for the most.
                        RealignRunner{[this, &held](vector<RealignTask>& tasks) {
                                          run_giraffe(tasks, held);
                                      },
                                      (size_t)std::max(1, (dispatcher.threads() + realign_threads
                                                           - 1) / realign_threads)});
        // The unit's windows and contigs are let go once its alleles are made.
        unit = Unit();
        // Each unit's report lines are written together, as the unit ends.
        const string lines = report.str();
        if (!lines.empty()) {
            std::scoped_lock writing_lines(reporting);
            cerr << lines;
        }
    } else {
        // A copy moved to the lane runs in a directory of its own under the assembly's, on its
        // reads.
        const Assembly& assembly = unit.assemblies[job.assembly];
        const bool copy = job.kind == Job::Kind::move_to_lane;
        const string directory = copy ? assembly.directory + "/lane" : assembly.directory;
        if (copy) {
            std::error_code failed;
            std::filesystem::create_directories(directory, failed);
            if (failed) {
                made.contigs.error = "could not make " + directory + ": " + failed.message();
                return made;
            }
        }
        made.contigs = proposer.assemble(assembly, directory, job.threads, coverage, stop);
    }
    return made;
}

string AssemblyProposer::Crew::job_ended(const Job& job, JobResult& made) {
    Unit& unit = *units[job.unit];
    string lines;
    if (job.kind == Job::Kind::write_reads) {
        dispatcher.reads_written(job.unit, made.read_bases);
        assemblies += made.read_bases.size();
        results[job.unit].reads_report = std::move(unit.report);
        results[job.unit].counts.short_reads += unit.short_reads;
        // The units' report lines on their reads are written once all are, in the order of the
        // units.
        if (++units_written == units.size()) {
            for (const UnitResult& result : results) {
                lines += result.reads_report;
            }
        }
    } else if (job.kind == Job::Kind::finish) {
        dispatcher.finish_ended(job.unit);
    } else {
        // The first run of the assembly to end without being stopped gives the contigs, and stops
        // the other run where one still runs. The first run of an assembly moved to the lane can
        // end before it sees its stop flag.
        const AssemblyJobDispatcher::RunEnd end = dispatcher.run_ended(job, made.contigs.stopped);
        const StopFlags& flags = stop_flags.at({job.unit, job.assembly});
        if (end.contigs) {
            unit.assemblies[job.assembly].result = std::move(made.contigs);
        }
        if (end.stop_other) {
            (job.kind == Job::Kind::move_to_lane ? flags.first : flags.copy)->store(true);
        }
        if (end.last) {
            stop_flags.erase({job.unit, job.assembly});
        }
    }
    return lines;
}

void AssemblyProposer::Crew::run_giraffe(vector<RealignTask>& tasks, int& held) {
    std::unique_lock<std::mutex> waiting(guard);
    dispatcher.give_back(held);
    held = 0;
    size_t left = tasks.size();
    for (RealignTask& task : tasks) {
        queued.push_back(QueuedRun{&task,
                                   std::min(dispatcher.threads(),
                                            std::clamp((int)(task.reads / 125), assembler_threads,
                                                       realign_threads)),
                                   &left});
    }
    changed.notify_all();
    while (left > 0) {
        if (giraffe_can_start()) {
            run_first_giraffe(waiting);
        } else {
            changed.wait(waiting);
        }
    }
}

bool AssemblyProposer::Crew::giraffe_can_start() const {
    return !queued.empty() && dispatcher.can_lend(queued.front().threads);
}

void AssemblyProposer::Crew::run_first_giraffe(std::unique_lock<std::mutex>& lock) {
    const QueuedRun one = queued.front();
    queued.pop_front();
    const int given = dispatcher.lend(one.threads);
    lock.unlock();
    one.task->run((size_t)given);
    lock.lock();
    dispatcher.give_back(given);
    --*one.left;
    changed.notify_all();
}

vector<SiteProposals> AssemblyProposer::propose(const Parts& parts,
                                                const vector<StagedSite*>& sites,
                                                Selection&& selection,
                                                const function<void(SiteProposals&)>& build) {
    vector<SiteProposals> proposed;
    if (!selection.held) {
        return proposed;
    }
    // Each unit's reads are written, assembled, and then its alleles are cut, placed and aligned,
    // as many units at once as the threads allow, each job when and on the threads the dispatcher
    // says.
    vector<Unit*> units;
    for (auto& [first, unit] : selection.held->units) {
        units.push_back(&unit);
    }
    // With no unit, no assembly takes a genome size, so the staged sites are not walked and no
    // depth is reported.
    const AssemblyCoverage chosen = units.empty() ? AssemblyCoverage{} : chosen_coverage(parts);
    vector<WindowFootprint> footprints(units.size());
#pragma omp parallel for schedule(dynamic, 1)
    for (size_t u = 0; u < units.size(); ++u) {
        footprints[u] = footprint(parts, *sites[units[u]->members.front()], *units[u]);
    }
    const int threads = std::max(omp_get_max_threads(), assembler_threads);
    AssemblyJobDispatcher dispatcher(
        footprints, options.assembler->datasheet(),
        AssemblyJobDispatcher::Limits{.threads = threads, .least = assembler_threads,
                                      .finish_most = finish_threads, .writers = preparing_threads},
        [this, &units](size_t unit, int assembly) {
            return options.assembler->well_under_way(units[unit]->assemblies[assembly].directory);
        });
    Crew crew(*this, parts, sites, *selection.held, build, units, std::move(dispatcher),
              chosen.coverage);
    // A worker runs one job at a time: as many as there are of the largest number of assemblies
    // and finishes the threads can hold at once, and of the units' reads written at once.
    crew.run(std::max<size_t>(1, std::min<size_t>(3 * units.size(),
                                                  (size_t)(threads / assembler_threads
                                                           + preparing_threads))));
    crew.take_results(proposed, counted);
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

unordered_set<nid_t> AssemblyProposer::read_nodes(const Parts& parts, const vector<StagedSite*>& sites,
                                                const vector<size_t>& members,
                                                const vector<const array<optional<Window>, 2>*>& windows,
                                                const Span* span, unordered_set<nid_t>& bounds,
                                                size_t& window_nodes) const {
    const PathPositionHandleGraph& graph = *parts.graph;
    unordered_set<nid_t> in_window;
    for (const array<optional<Window>, 2>* pointed : windows) {
        const array<optional<Window>, 2>& both = *pointed;
        for (int strand = 0; strand < 2; ++strand) {
            if (both[strand]) {
                in_window.insert(both[strand]->nodes.begin(), both[strand]->nodes.end());
                bounds.insert(graph.get_id(both[strand]->walk.front()));
                bounds.insert(graph.get_id(both[strand]->walk.back()));
            }
        }
    }
    // A unit made one site also takes the reads on the strands' walks across its run.
    if (span) {
        for (const optional<Window>& across : span->windows) {
            if (across) {
                in_window.insert(across->nodes.begin(), across->nodes.end());
            }
        }
    }
    // Every node of the unit's sites, and of the sites its run crosses, whatever walk is called
    // there: a read placed on any of them is the unit's.
    window_nodes = in_window.size();
    if (!options.walk_reads) {
        vector<pair<handle_t, handle_t>> site_bounds;
        auto add = [&](const StagedSite& site) {
            if (!parts.sites->is_edit(site.net)) {
                site_bounds.emplace_back(parts.sites->get_site_start(site.net),
                                         parts.sites->get_site_end(site.net));
            }
        };
        for (const size_t member : members) {
            add(*sites[member]);
        }
        if (span) {
            for (const StagedSite* site : span->sites) {
                add(*site);
            }
        }
        in_window = unit_read_nodes(graph, site_bounds, std::move(in_window));
    }
    return in_window;
}

void AssemblyProposer::prepare(const Parts& parts, const vector<StagedSite*>& sites,
                               Unit& unit) const {
    const PathPositionHandleGraph& graph = *parts.graph;
    // The bound nodes of the unit's sites, which a read spanning the unit visits.
    unordered_set<nid_t> bounds;
    size_t window_nodes = 0;
    vector<const array<optional<Window>, 2>*> windows;
    for (const array<optional<Window>, 2>& both : unit.windows) {
        windows.push_back(&both);
    }
    const unordered_set<nid_t> in_window = read_nodes(parts, sites, unit.members, windows,
                                                      unit.span.get(), bounds, window_nodes);
    unit.site_nodes = in_window.size() - window_nodes;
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
            unit.short_reads.note(0, on_window, min_window_bases);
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
                 << " below-floor " << added << " site-nodes " << unit.site_nodes << '\n';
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
        // Reads of a unit whose sites differ in ploidy cover the fewest copies of any of them.
        int copies = sites[unit.members.front()]->ploidy;
        for (const size_t member : unit.members) {
            copies = std::min(copies, sites[member]->ploidy);
        }
        const size_t bases = write_reads(unit.directory, taken, names);
        unit.assemblies.push_back(
            Assembly{.directory = unit.directory, .bases = bases, .copies = copies});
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
            const size_t bases = write_reads(directory, taken, strand_names[strand]);
            unit.assemblies.push_back(
                Assembly{.directory = directory, .strand = strand, .bases = bases, .copies = 1});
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

AssemblyCoverage AssemblyProposer::chosen_coverage(const Parts& parts) const {
    const AssemblyCoverage chosen = assembly_coverage(
        options.coverage,
        [&parts]() { return two_copy_read_depth(*parts.staged_sites, *parts.sites); },
        options.min_depth_sites);
    if (!options.report || !chosen.measured.has_value()) {
        return chosen;
    }
    const ReadDepth& depth = *chosen.measured;
    // Format the line in its own stream, so that `std::fixed` and the precision stay off `cerr`.
    std::ostringstream line;
    line << "[vg call] assembly: ";
    if (depth.sites == 0) {
        line << "no top-level site called at two copies has reads";
    } else {
        line << "the median read depth (DP) of " << depth.sites << " top-level site"
             << (depth.sites == 1 ? "" : "s") << " called at two copies is " << std::fixed
             << std::setprecision(1) << depth.median << "x";
    }
    if (chosen.coverage > 0.0) {
        line << ", taken as the base coverage";
    } else {
        if (depth.sites > 0 && depth.sites < options.min_depth_sites) {
            line << "; it is taken as the base coverage only from " << options.min_depth_sites
                 << " sites or more";
        }
        line << ", so the assembler finds each assembly's coverage itself";
    }
    cerr << line.str() << endl;
    return chosen;
}

ReadAssembler::Contigs AssemblyProposer::assemble(const Assembly& assembly, const string& directory,
                                                  int threads, double coverage,
                                                  const std::atomic<bool>* stop) const {
    const bool qualities = std::filesystem::exists(assembly.directory + "/reads.fq");
    const string reads = qualities ? "reads.fq" : "reads.fa";
    // A copy runs in a directory of its own, so it is given the path of the assembly's reads.
    const string path = directory == assembly.directory
                            ? reads
                            : std::filesystem::absolute(assembly.directory + "/" + reads).string();
    return options.assembler->assemble(
        directory, path, threads, !assembly.strand.has_value(),
        assembly_genome_size(assembly.bases, coverage, assembly.copies), stop);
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

struct AssemblyProposer::Scaffolding {
    /// The site or run scaffolded: its name in the report and the kept files, its top-level
    /// sites, and its strands' windows, whose guides the scaffolder is given.
    string label;
    vector<size_t> members;
    const array<optional<Window>, 2>* windows = nullptr;
    /// The places its bounds may move to, before it and after it, and their pairs, sorted.
    array<vector<BoundCandidate>, 2> candidates;
    vector<ScaffoldBoundPair> pairs;
    /// What the scaffolder made of it, with its bounds where they are where a move could not
    /// be made.
    ScaffoldResult result;
    /// Its sides whose candidate list stops at the bound of another site or run the proposer
    /// assembles.
    size_t candidates_stopped = 0;
};

AssemblyProposer::Scaffolding AssemblyProposer::scaffold(const Parts& parts,
                                                         const Selected& selected,
                                                         const vector<ScaffoldContig>& contigs,
                                                         const string& label,
                                                         const vector<size_t>& members,
                                                         const array<optional<Window>, 2>& windows) const {
    const PathPositionHandleGraph& graph = *parts.graph;
    Scaffolding done{.label = label, .members = members, .windows = &windows};
    array<optional<ScaffoldGuide>, 2> guides;
    array<size_t, 2> site_ends{0, 0};
    for (int strand = 0; strand < 2; ++strand) {
        if (const optional<Window>& window = windows[strand]) {
            guides[strand] = ScaffoldGuide{window->guide_before, called_bases(window->steps),
                                           window->guide_after};
            site_ends[strand] = guides[strand]->before.size() + guides[strand]->called.size();
        }
    }
    if (contigs.empty()) {
        return done;
    }
    // A bound may move to the outer bound node of a top-level site of the chain beyond it, where
    // each strand's guide has the node, up to the bound of another site or run the proposer
    // assembles.
    auto stops = [&](const handle_t& node) {
        const auto found = selected.selected_bounds.find(graph.get_id(node));
        return found != selected.selected_bounds.end()
               && std::ranges::any_of(found->second, [&](size_t t) {
                      return std::ranges::find(members, t) == members.end();
                  });
    };
    auto position = [&](int side, const handle_t& node) -> optional<ScaffoldBoundPair> {
        ScaffoldBoundPair pair{0, 0};
        bool any = false;
        for (int strand = 0; strand < 2; ++strand) {
            if (const optional<Window>& window = windows[strand]) {
                const unordered_map<handle_t, size_t>& on = side == 0 ? window->start_ends
                                                                      : window->end_starts;
                const auto found = on.find(node);
                if (found == on.end()) {
                    return std::nullopt;
                }
                pair[strand] = side == 0 ? found->second : site_ends[strand] + found->second;
                any = true;
            }
        }
        return any ? optional<ScaffoldBoundPair>(pair) : std::nullopt;
    };
    done.candidates = bound_candidates(graph, selected.starts_of, selected.ends_of,
                                       selected.starts, selected.flipped_ends, members.front(),
                                       members.back(), flank_bases, stops, position,
                                       done.candidates_stopped);
    for (const vector<BoundCandidate>& side : done.candidates) {
        for (const BoundCandidate& candidate : side) {
            done.pairs.push_back(candidate.pair);
        }
    }
    std::ranges::sort(done.pairs);
    done.result = scaffold_alleles(guides, contigs, done.pairs,
                                   ScaffoldOptions{.flank_partition = options.partition});
    return done;
}

optional<SpanRefusal> AssemblyProposer::file_run(
        const Parts& parts, Unit& unit, const Span& span, const ScaffoldResult& built,
        vector<SiteProposals>& proposed, const function<void(SiteProposals&)>& build,
        AssemblyCounts& counts, ostream& report,
        const RealignRunner& run_tasks) const {
    const PathPositionHandleGraph& graph = *parts.graph;
    const StagedSite& first = *span.sites.front();
    SiteProposals run{.run = span.run, .edits_between = span.edits_between};
    // A run is counted by what it files: its strands, their joins and their alleles only where
    // its site is filed.
    const array<size_t, 8> strands_before{counts.alleles, counts.kept, counts.dropped,
                                          counts.refused, counts.realign_failed,
                                          counts.abut_joins, counts.fill_joins,
                                          counts.fill_bases};
    const size_t alleles_before = unit.alleles.size();
    run.proposals = propose_strands(
        parts, unit.name, span.label, first.record_key, span.sites,
        parts.sites->get_site_start(first.net),
        parts.sites->get_site_end(span.sites.back()->net), span.windows, built.alleles, counts,
        unit.alleles, report, run_tasks);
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
        counts.unphased_edits += span.unphased_edits;
        if (options.report && span.unphased_edits > 0) {
            report << "[vg call] assembly unit " << unit.name << " site " << span.label << ": "
                   << span.unphased_edits << " edit sites with an unphased change called between"
                   << " its snarls, removed with them and written only where an assembled"
                   << " allele carries the change" << endl;
        }
        proposed.push_back(std::move(run));
        return std::nullopt;
    }
    counts.alleles = strands_before[0];
    counts.kept = strands_before[1];
    counts.dropped = strands_before[2];
    counts.refused = strands_before[3];
    counts.realign_failed = strands_before[4];
    counts.abut_joins = strands_before[5];
    counts.fill_joins = strands_before[6];
    counts.fill_bases = strands_before[7];
    unit.alleles.resize(alleles_before);
    return why;
}

unique_ptr<AssemblyProposer::Span> AssemblyProposer::grow(
        const Parts& parts, Unit& unit, const Selected& selected,
        const vector<ScaffoldContig>& contigs, Scaffolding& done,
        const array<optional<Window>, 2>& head_windows,
        const array<optional<Window>, 2>& tail_windows,
        const vector<const array<optional<Window>, 2>*>& windows,
        vector<SiteProposals>& proposed, const function<void(SiteProposals&)>& build,
        AssemblyCounts& counts, ostream& report,
        const RealignRunner& run_tasks) const {
    const ScaffoldResult& result = done.result;
    if (!result.moves[0] && !result.moves[1]) {
        return nullptr;
    }
    const PathPositionHandleGraph& graph = *parts.graph;
    const array<optional<Window>, 2>& given = *done.windows;
    // The sites whose outer bounds the moved bounds are at.
    array<size_t, 2> ends{done.members.front(), done.members.back()};
    SpanRefusal why = SpanRefusal::chain;
    bool found = true;
    for (int side = 0; side < 2; ++side) {
        if (const optional<ScaffoldBoundMove>& move = result.moves[side]) {
            const auto at = std::ranges::find_if(done.candidates[side], [&](const auto& candidate) {
                for (int strand = 0; strand < 2; ++strand) {
                    if (given[strand] && candidate.pair[strand] != move->pair[strand]) {
                        return false;
                    }
                }
                return true;
            });
            found = found && at != done.candidates[side].end();
            if (at != done.candidates[side].end()) {
                ends[side] = at->site;
            }
        }
    }
    // The windows of the sites the run now starts and ends at, and every window its nodes hold.
    array<array<optional<Window>, 2>, 2> moved_windows;
    vector<const array<optional<Window>, 2>*> all = windows;
    for (int side = 0; side < 2 && found; ++side) {
        if (result.moves[side]) {
            for (int strand = 0; strand < 2; ++strand) {
                moved_windows[side][strand] = window_of(parts, *selected.splicer, selected.walks,
                                                        *selected.top_level[ends[side]], strand);
            }
            all.insert(side == 0 ? all.begin() : all.end(), &moved_windows[side]);
        }
    }
    unique_ptr<Span> grown;
    if (found) {
        unordered_set<nid_t> window;
        for (const array<optional<Window>, 2>* both : all) {
            for (const optional<Window>& strand : *both) {
                if (strand) {
                    window.insert(strand->nodes.begin(), strand->nodes.end());
                }
            }
        }
        vector<size_t> chosen = done.members;
        if (result.moves[0]) {
            chosen.insert(chosen.begin(), ends[0]);
        }
        if (result.moves[1]) {
            chosen.push_back(ends[1]);
        }
        const optional<SiteRun> run =
            run_of(graph, *parts.phase_table, selected.top_level, selected.ends_of,
                   selected.starts, selected.uncalled, chosen, window, flank_bases,
                   unit.claimed, why);
        if (run) {
            grown = make_span(parts, *selected.splicer, selected, *run,
                              result.moves[0] ? moved_windows[0] : head_windows,
                              result.moves[1] ? moved_windows[1] : tail_windows, all);
            why = SpanRefusal::walk;
        }
    }
    // Where a strand's called bases are not the guide's: which strand, and where they differ.
    string unspelled;
    if (grown) {
        // Each strand's called bases across the grown run are the guide's between the bounds
        // its allele was built for.
        for (int strand = 0; strand < 2 && grown; ++strand) {
            const optional<ScaffoldedAllele>& allele = result.alleles[strand];
            if (!allele || !given[strand]) {
                continue;
            }
            const Window& guide = *given[strand];
            const string joined = guide.guide_before + called_bases(guide.steps) + guide.guide_after;
            if (!grown->windows[strand] || allele->end < allele->start
                || allele->end > joined.size()) {
                grown.reset();
                why = SpanRefusal::spelled;
                unspelled = "strand " + std::to_string(strand)
                            + " has no window or bounds on the guide";
                continue;
            }
            const string called = called_bases(grown->windows[strand]->steps);
            const std::string_view between =
                std::string_view(joined).substr(allele->start, allele->end - allele->start);
            if (called != between) {
                const size_t differ =
                    std::mismatch(called.begin(), called.end(), between.begin(), between.end()).first
                    - called.begin();
                grown.reset();
                why = SpanRefusal::spelled;
                unspelled = "strand " + std::to_string(strand) + " called "
                            + std::to_string(called.size()) + " bases, guide " + std::to_string(between.size()) + " from "
                            + std::to_string(allele->start) + ", first difference at "
                            + std::to_string(differ);
            }
        }
    }
    if (grown) {
        if (const optional<SpanRefusal> refused = file_run(parts, unit, *grown, result, proposed,
                                                           build, counts, report, run_tasks)) {
            grown.reset();
            why = *refused;
        }
    }
    if (options.report) {
        report << "[vg call] assembly unit " << unit.name << " site " << done.label
               << ": bounds moved";
        for (int side = 0; side < 2; ++side) {
            if (result.moves[side]) {
                report << (side == 0 ? " start to " : " end to ")
                       << (found ? selected.top_level[ends[side]]->id : string("?"));
            }
        }
        if (grown) {
            report << ", made one site as " << grown->label << endl;
        } else {
            report << ", not made" << (unspelled.empty() ? "" : " (" + unspelled + ")")
                   << ", so scaffolded again with its bounds where they were" << endl;
        }
    }
    if (grown) {
        ++counts.grown;
        counts.grown_sites += grown->run.members.size();
        unit.claimed.insert(grown->run.members.begin(), grown->run.members.end());
        return grown;
    }
    ++counts.growth_refused[(size_t)why];
    // The site or run is scaffolded again with its bounds where they are.
    array<optional<ScaffoldGuide>, 2> guides;
    for (int strand = 0; strand < 2; ++strand) {
        if (given[strand]) {
            guides[strand] = ScaffoldGuide{given[strand]->guide_before,
                                           called_bases(given[strand]->steps),
                                           given[strand]->guide_after};
        }
    }
    done.result = scaffold_alleles(guides, contigs, {});
    return nullptr;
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

map<string, ContigUse> contig_uses(const ScaffoldResult& result,
                                   const unordered_map<string, size_t>& lengths) {
    map<string, ContigUse> uses;
    for (const optional<ScaffoldedAllele>& allele : result.alleles) {
        if (!allele) {
            continue;
        }
        for (const ScaffoldInterval& piece : allele->provenance) {
            // The source is the contig's name with its orientation, `+` or `-`, and its
            // coordinates are in that orientation.
            if (!piece.from_contig || piece.to <= piece.from || piece.source.size() < 2) {
                continue;
            }
            const string name = piece.source.substr(0, piece.source.size() - 1);
            ContigUse& use = uses[name];
            use.bases += piece.to - piece.from;
            int64_t from = piece.source_from;
            int64_t to = piece.source_to;
            if (const auto length = lengths.find(name);
                piece.source.back() == '-' && length != lengths.end()) {
                from = int64_t(length->second) - piece.source_to;
                to = int64_t(length->second) - piece.source_from;
            }
            use.pieces.emplace_back(from, to);
        }
    }
    return uses;
}

/// Return whether two sites' uses of one contig take stretches of it that overlap by
/// `SCAFFOLD_KMER + SCAFFOLD_MIN_ANCHORS - 1` bases or more, enough for a flank landing.
static bool stretches_overlap(const ContigUse& a, const ContigUse& b) {
    const int64_t least = SCAFFOLD_KMER + SCAFFOLD_MIN_ANCHORS - 1;
    for (const auto& [a_from, a_to] : a.pieces) {
        for (const auto& [b_from, b_to] : b.pieces) {
            if (std::min(a_to, b_to) - std::max(a_from, b_from) >= least) {
                return true;
            }
        }
    }
    return false;
}

vector<vector<string>> contigs_given_elsewhere(const vector<map<string, ContigUse>>& uses) {
    vector<std::set<string>> barred(uses.size());
    for (size_t i = 0; i < uses.size(); ++i) {
        for (size_t j = i + 1; j < uses.size(); ++j) {
            for (const auto& [name, at_i] : uses[i]) {
                const auto at_j = uses[j].find(name);
                if (at_j != uses[j].end() && stretches_overlap(at_i, at_j->second)) {
                    // The site with fewer of its bases gives it up, the later one on a tie.
                    barred[at_j->second.bases > at_i.bases ? i : j].insert(name);
                }
            }
        }
    }
    vector<vector<string>> elsewhere;
    for (const std::set<string>& names : barred) {
        elsewhere.emplace_back(names.begin(), names.end());
    }
    return elsewhere;
}

vector<vector<ScaffoldContig>> AssemblyProposer::rescaffold_apart(
    const Parts& parts, const Selected& selected, const vector<StagedSite*>& sites,
    const Unit& unit, const vector<ScaffoldContig>& contigs, vector<Scaffolding>& done,
    AssemblyCounts& counts) const {
    const size_t members = unit.members.size();
    vector<vector<ScaffoldContig>> site_contigs(members, contigs);
    unordered_map<string, size_t> lengths;
    for (const ScaffoldContig& contig : contigs) {
        lengths[contig.name] = contig.bases.size();
    }
    // The contigs each site has given up so far.
    vector<unordered_set<string>> barred(members);
    for (size_t round = 0; round < members; ++round) {
        vector<map<string, ContigUse>> given;
        for (size_t k = 0; k < members; ++k) {
            given.push_back(contig_uses(done[k].result, lengths));
        }
        const vector<vector<string>> elsewhere = contigs_given_elsewhere(given);
        if (std::ranges::all_of(elsewhere, [](const vector<string>& names) { return names.empty(); })) {
            break;
        }
        for (size_t k = 0; k < members; ++k) {
            if (elsewhere[k].empty()) {
                continue;
            }
            barred[k].insert(elsewhere[k].begin(), elsewhere[k].end());
            ++counts.partition_rescaffolds;
            site_contigs[k].clear();
            std::ranges::copy_if(contigs, std::back_inserter(site_contigs[k]),
                                 [&](const ScaffoldContig& contig) {
                                     return !barred[k].contains(contig.name);
                                 });
            done[k] = scaffold(parts, selected, site_contigs[k], sites[unit.members[k]]->id,
                               {unit.top_members[k]}, unit.windows[k]);
        }
    }
    return site_contigs;
}

void AssemblyProposer::finish(const Parts& parts, const vector<StagedSite*>& sites, Unit& unit,
                              const Selected& selected, vector<SiteProposals>& proposed,
                              const function<void(SiteProposals&)>& build, AssemblyCounts& counts,
                              ostream& report,
                              const RealignRunner& run_tasks) const {
    // The haplotype contigs of an assembly of all the unit's reads, or the primary contigs of
    // each strand's, which serve that strand.
    vector<ScaffoldContig> contigs;
    bool ran = false;
    unit.alleles.clear();
    for (const Assembly& assembly : unit.assemblies) {
        if (!assembly.result.error.empty()) {
            // The unit's sites have no allele from this assembly.
            ++counts.programs_failed;
            report << "[vg call] assembly unit " << unit.name << " failed: "
                   << assembly.result.error << "\nIts files are "
                   << (options.keep_directory.empty()
                           ? keep_failed_run(assembly.directory)
                           : "kept in " + options.keep_directory + "/" + unit.name)
                   << endl;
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
    // Each site's strands' alleles, scaffolded from the unit's contigs, and those across the
    // unit's run, last.
    if (ran) {
        ++counts.units_assembled;
        counts.contigs += contigs.size();
        counts.unit_lines.push_back(
            sites[unit.members.front()]->id + " " + std::to_string(unit.members.size())
            + " sites: " + std::to_string(contigs.size()) + " haplotype contigs; "
            + (unit.spanned ? "a read spans the unit" : "no read spans the unit")
            + (unit.unseparated ? "; strands not separable, assembled together" : "")
            + (unit.pooled ? "; pooled" : ""));
    }
    // A site or run is counted where its scaffold is used, once, as first scaffolded (the bound
    // moves a growth tries): a unit's sites only where its run is not made one site.
    vector<Scaffolding> done;
    auto count_used = [&](size_t candidates_stopped, const ScaffoldCounters& scaffolded) {
        counts.candidates_stopped += candidates_stopped;
        add_counters(counts.scaffolder, scaffolded);
    };
    auto add = [&](const string& label, const vector<size_t>& members,
                   const array<optional<Window>, 2>& windows) {
        done.push_back(ran ? scaffold(parts, selected, contigs, label, members, windows)
                           : Scaffolding{.label = label, .members = members, .windows = &windows});
    };
    for (size_t k = 0; k < unit.members.size(); ++k) {
        add(sites[unit.members[k]]->id, {unit.top_members[k]}, unit.windows[k]);
    }
    // The contigs each site is scaffolded from: all the unit's, unless the flank partition takes
    // some away.
    vector<vector<ScaffoldContig>> site_contigs(unit.members.size(), contigs);
    if (ran && options.partition && unit.members.size() > 1) {
        site_contigs = rescaffold_apart(parts, selected, sites, unit, contigs, done, counts);
    }
    if (unit.span) {
        add(unit.span->label, unit.span->run.members, unit.span->windows);
    }
    auto position = [&](size_t t) {
        return (size_t)(std::ranges::find(unit.top_members, t) - unit.top_members.begin());
    };
    bool run_made = false;
    if (unit.span) {
        // The unit as one site across its run, which is proposed where it keeps an allele and is
        // made; across the run grown to where the scaffolder moved its bounds, where it can be.
        const Span& span = *unit.span;
        // As first scaffolded, before a growth not made scaffolds it again.
        const ScaffoldCounters scaffolded = done.back().result.counters;
        vector<const array<optional<Window>, 2>*> windows;
        for (const array<optional<Window>, 2>& both : unit.windows) {
            windows.push_back(&both);
        }
        const unique_ptr<Span> grown =
            grow(parts, unit, selected, contigs, done.back(),
                 unit.windows[position(span.run.members.front())],
                 unit.windows[position(span.run.members.back())], windows, proposed, build,
                 counts, report, run_tasks);
        const Span& made = grown ? *grown : span;
        optional<SpanRefusal> why;
        if (!grown) {
            why = file_run(parts, unit, span, done.back().result, proposed, build, counts,
                           report, run_tasks);
        }
        if (!why) {
            run_made = true;
            count_used(done.back().candidates_stopped, scaffolded);
            ++counts.merged;
            counts.run_sites += made.run.members.size();
            counts.between += std::ranges::count_if(span.run.members, [&](size_t t) {
                return std::ranges::find(unit.top_members, t) == unit.top_members.end();
            });
            unit.claimed.insert(made.run.members.begin(), made.run.members.end());
        } else {
            ++counts.apart[(size_t)*why];
            if (options.report) {
                report << "[vg call] assembly unit " << unit.name << " site " << span.label
                       << ": " << (*why == SpanRefusal::none_kept ? "no allele kept" : "not made")
                       << ", so its lines above are not counted and its snarls are proposed one"
                       << " by one" << endl;
            }
        }
    }
    for (size_t k = 0; k < unit.members.size() && !run_made; ++k) {
        const StagedSite& site = *sites[unit.members[k]];
        count_used(done[k].candidates_stopped, done[k].result.counters);
        if (grow(parts, unit, selected, site_contigs[k], done[k], unit.windows[k], unit.windows[k],
                 {&unit.windows[k]}, proposed, build, counts, report, run_tasks)) {
            continue;
        }
        string why_none;
        vector<AlleleProposal> proposals = propose_strands(
            parts, unit.name, site.id, site.record_key, {&site},
            parts.sites->get_site_start(site.net), parts.sites->get_site_end(site.net),
            unit.windows[k], done[k].result.alleles, counts, unit.alleles, report, run_tasks,
            &why_none);
        if (!proposals.empty()) {
            unit.claimed.insert(unit.top_members[k]);
            proposed.push_back(SiteProposals{.run = SiteRun{{unit.top_members[k]}, {}},
                                             .proposals = std::move(proposals)});
        } else if (ran) {
            mark_unused(parts, site, why_none, counts);
        }
    }
    // Each site proposed on its own is made here too, and one that is not made is left out, to
    // go to read consensus. A run made one site is made already.
    for (SiteProposals& one : proposed) {
        if (!one.site) {
            build(one);
            if (!one.site && ran) {
                mark_unused(parts, *selected.top_level[one.run.members.front()], "not_made",
                            counts);
            }
        }
    }
    std::erase_if(proposed, [](const SiteProposals& one) { return !one.site; });
    if (ran) {
        note_left_out(unit.name, contigs, unit.alleles, counts);
    }
    if (unit.directory.empty()) {
        return;
    }
    if (!options.keep_directory.empty()) {
        // Keep the assembler's work, with each site strand's guide, its bases before, at and
        // after the site as the scaffolder sees them, the bound pairs offered, and the allele
        // scaffolded for it, with where each stretch of the allele comes from and the bounds on
        // the guide it replaces. A unit made one site has its run last.
        ofstream fasta(unit.directory + "/site_strands.fa");
        ofstream alleles(unit.directory + "/site_alleles.fa");
        ofstream provenance(unit.directory + "/site_alleles.prov");
        ofstream pairs(unit.directory + "/site_pairs.tsv");
        for (const Scaffolding& one : done) {
            if (one.windows == nullptr) {
                continue;
            }
            for (const ScaffoldBoundPair& pair : one.pairs) {
                pairs << pair[0] << '\t' << pair[1] << '\t' << one.label << '\n';
            }
            for (int strand = 0; strand < 2; ++strand) {
                const string label = one.label + "_strand" + std::to_string(strand);
                if (const optional<Window>& window = (*one.windows)[strand]) {
                    fasta << '>' << label << "_before\n" << window->guide_before << '\n'
                          << '>' << label << "_called\n" << called_bases(window->steps) << '\n'
                          << '>' << label << "_after\n" << window->guide_after << '\n';
                }
                if (const optional<ScaffoldedAllele>& allele = one.result.alleles[strand]) {
                    alleles << '>' << label << '\n' << allele->bases << '\n';
                    for (const ScaffoldInterval& stretch : allele->provenance) {
                        provenance << label << '\t' << stretch.from << '\t' << stretch.to << '\t'
                                   << (stretch.from_contig ? "contig" : "fill") << '\t'
                                   << stretch.source << '\t' << stretch.source_from << '\t'
                                   << stretch.source_to << '\t' << allele->start << '\t'
                                   << allele->end << '\n';
                    }
                }
            }
        }
        fasta.close();
        alleles.close();
        provenance.close();
        pairs.close();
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
    // The assembler's work is let go once the unit is proposed.
    temp_file::remove(unit.directory);
}

vector<AlleleProposal> AssemblyProposer::propose_strands(
        const Parts& parts, const string& unit_name, const string& label, size_t record_key,
        const vector<const StagedSite*>& scored, const handle_t& start, const handle_t& end,
        const array<optional<Window>, 2>& both,
        const array<optional<ScaffoldedAllele>, 2>& scaffolded, AssemblyCounts& counts,
        vector<ScaffoldedAllele>& offered, ostream& report,
        const RealignRunner& run_tasks, string* why_none) const {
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
            count_joins(*built, counts);
            offered.push_back(*built);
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
        // The stretches of the allele no contig gives, which keep the called bases.
        AlleleFill fill{.length = alleles[strand].size()};
        for (const ScaffoldInterval& stretch : scaffolded[strand]->provenance) {
            if (stretch.from_contig || stretch.to <= stretch.from) {
                continue;
            }
            if (!fill.stretches.empty() && fill.stretches.back().second == stretch.from) {
                fill.stretches.back().second = stretch.to;
            } else {
                fill.stretches.emplace_back(stretch.from, stretch.to);
            }
        }
        proposals.push_back(AlleleProposal{.record_key = record_key, .strand = strand,
                                           .allele = std::move(alleles[strand]),
                                           .assembled = true, .fill = std::move(fill),
                                           .walk = both[strand]->walk,
                                           .edits = std::move(placements[strand]->edits)});
    }
    if (!proposals.empty() && !options.no_realign) {
        realign(parts, "unit " + unit_name + " site " + label, both,
                region_of(parts, scored, both), proposals, counts, report, run_tasks);
    }
    if (proposals.empty() && why_none != nullptr) {
        // The words of the proposer's report: no strand placed, none kept, or the reads not
        // aligned to those kept.
        const bool placed = placements[0] || placements[1];
        *why_none = !placed ? "refused" : !kept[0] && !kept[1] ? "dropped" : "realign_failed";
    }
    return proposals;
}

void AssemblyProposer::mark_unused(const Parts& parts, const StagedSite& site,
                                   const string& reason, AssemblyCounts& counts) const {
    if (site.reference.no_reference) {
        return;
    }
    const optional<ReferenceSpan> span =
        reference_span(*parts.graph, parts.sites->get_site_start(site.net),
                       parts.sites->get_site_end(site.net), site.reference.path_name,
                       site.reference.offset);
    if (span) {
        counts.unused.push_back(RegionMark{.path = span->contig, .start = span->start,
                                           .end = span->end, .kind = MarkKind::assembly_dropped,
                                           .reason = reason});
    }
}

void AssemblyProposer::realign(const Parts& parts, const string& name,
                               const array<optional<Window>, 2>& windows,
                               const vector<Alignment>& region,
                               vector<AlleleProposal>& proposals, AssemblyCounts& counts,
                               ostream& report, const RealignRunner& run_tasks) const {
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
                         .runs_at_once = run_tasks.at_once,
                         .run_tasks = run_tasks.run,
                         .max_chain_predecessors = options.chain_predecessors};
    Realigned aligned = realign_reads(targets, region, params);
    if (!aligned.error.empty()) {
        // Without the reads aligned to them, the new alleles cannot be scored as the design
        // asks, so the site keeps none.
        ++counts.realign_failed;
        ++counts.programs_failed;
        report << "[vg call] assembly " << name << ": the reads could not be aligned to its"
               << " alleles: " << aligned.error << endl;
        proposals.clear();
        return;
    }
    for (size_t k = 0; k < realigned.size(); ++k) {
        realigned[k]->by_read = std::move(aligned.by_allele[k]);
        proposals[k].realigned = std::move(realigned[k]);
    }
}


}
