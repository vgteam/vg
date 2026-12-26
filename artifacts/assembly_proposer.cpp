#include "assembly_proposer.hpp"
#include "assembly_crew.hpp"
#include "assembly_proposer_internal.hpp"
#include "allele_placement.hpp"
#include "allele_realign.hpp"
#include "external_program.hpp"
#include "output_file.hpp"
#include "proposal_step.hpp"
#include "read_strand_table.hpp"
#include "repeat_content.hpp"
#include "region_marks.hpp"
#include "site_read_source.hpp"
#include "string_aligner.hpp"
#include "walk_alignment.hpp"
#include "../src/snarls.hpp"
#include "../src/statistics.hpp"
#include "../src/utility.hpp"

#include <algorithm>
#include <array>
#include <atomic>
#include <cctype>
#include <cstdint>
#include <cstdio>
#include <filesystem>
#include <fstream>
#include <functional>
#include <iomanip>
#include <iostream>
#include <iterator>
#include <map>
#include <memory>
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

size_t write_reads(const string& directory, const map<string, TakenRead>& reads,
                          const vector<string>& names) {
    const bool qualities = std::ranges::all_of(names, [&](const string& name) {
        return reads.at(name).quality.size() == reads.at(name).sequence.size();
    });
    const string reads_path = directory + (qualities ? "/reads.fq" : "/reads.fa");
    ofstream out = open_output_file(reads_path);
    size_t bases = 0;
    for (const string& name : names) {
        const TakenRead& read = reads.at(name);
        write_read(out, name, read.sequence, read.quality, qualities);
        bases += read.sequence.size();
    }
    close_output_file(out, reads_path);
    return bases;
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

string file_safe(const string& name) {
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
        parts, unit.name, span.label, span.sites,
        parts.sites->get_site_start(first.net),
        parts.sites->get_site_end(span.sites.back()->net), span.windows, built.alleles, counts,
        unit.alleles, report, run_tasks);
    SpanRefusal why = SpanRefusal::none_kept;
    if (!run.proposals.empty()) {
        // What each strand is called as across the run: its bases across the window, with
        // the changes called at the edit sites between the sites.
        for (int strand = 0; strand < 2; ++strand) {
            if (const optional<Window>& window = span.windows[strand]) {
                AlleleProposal called{.strand = strand,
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
            parts, unit.name, site.id, {&site},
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
        const Parts& parts, const string& unit_name, const string& label,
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
        proposals.push_back(AlleleProposal{.strand = strand,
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
