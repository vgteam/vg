#include "assembly_marks.hpp"

#include <algorithm>
#include <fstream>

#include "output_file.hpp"

/** \file
 * Implements the marks of the assembled sites.
 */

namespace vg::multipass {

void AssemblyMarks::collect(StagedSiteTable& staged_sites) {
    marks.clear();
    fill_marks_of.clear();
    flat_fill.clear();
    if (!enabled) {
        return;
    }
    staged_sites.for_each([&](const StagedSite& site) {
        if (!site.has_assembled_alleles() || site.reference.no_reference || sites.is_edit(site.net)) {
            return;
        }
        const optional<ReferenceSpan> span =
            reference_span(graph, sites.get_site_start(site.net), sites.get_site_end(site.net),
                           site.reference.path_name, site.reference.offset);
        if (!span) {
            return;
        }
        // The strands are those the render writes, from the phase it writes them in.
        bool carried = false;
        for (int strand = 0; strand < 2; ++strand) {
            const optional<int> trav = splicer.strand_traversal(site, strand);
            if (!trav || !site.is_assembled_allele(*trav)) {
                continue;
            }
            carried = true;
            const AlleleFill* fill = site.fill_of(*trav);
            if (fill == nullptr || fill->stretches.empty()) {
                continue;
            }
            fill_marks_of[site.record_key].push_back(marks.size());
            marks.push_back(RegionMark{.path = span->contig, .start = span->start, .end = span->end,
                                       .kind = MarkKind::fill, .strand = strand, .fill = *fill});
        }
        if (!carried) {
            // The words of the proposer's report: filed again, but not called with an assembled
            // allele.
            marks.push_back(RegionMark{.path = span->contig, .start = span->start,
                                       .end = span->end, .kind = MarkKind::assembly_dropped,
                                       .reason = "not_called"});
        }
    });
    // Each fill mark of a site in a run of flat records, placed on the run's strand: where the
    // strand's walk across the site lies in the strand's walk along the run.
    staged_sites.for_each([&](const StagedSite& site) {
        const auto found = fill_marks_of.find(site.record_key);
        if (found == fill_marks_of.end() || !site.flat) {
            return;
        }
        const FlatRun& run = *site.flat->run;
        StrandFill& on_run =
            flat_fill.try_emplace(&run, run.strands.size(), Stretches()).first->second;
        for (const size_t index : found->second) {
            const RegionMark& mark = marks[index];
            const auto strand = (size_t)mark.strand;
            if (strand >= on_run.size() || !on_run[strand]) {
                continue;
            }
            Traversal walk;
            StepSequences steps;
            optional<size_t> at;
            if (splicer.strand_walk(site, mark.strand, walk, steps)) {
                string interior;
                for (size_t k = 1; k + 1 < walk.size(); ++k) {
                    interior += steps.empty() ? graph.get_sequence(walk[k]) : steps[k];
                }
                if (interior.size() == mark.fill.length) {
                    at = interior_offset(run.strands[strand].walk, run.strands[strand].sequence,
                                         walk, interior);
                }
            }
            if (!at) {
                on_run[strand].reset();
                continue;
            }
            for (const auto& [from, to] : mark.fill.stretches) {
                on_run[strand]->emplace_back(*at + from, *at + to);
            }
            std::ranges::sort(*on_run[strand]);
        }
    });
}

void AssemblyMarks::add_fill_field(const StagedSite& site, SiteRecord& record) const {
    vcflib::Variant& variant = record.variant;
    if (!enabled || !variant.infoFlags.contains("AS")) {
        return;
    }
    vector<string> values(variant.alt.size(), record.alleles_merged ? "." : "0");
    const auto found = fill_marks_of.find(site.record_key);
    if (record.alleles_merged || found == fill_marks_of.end()) {
        variant.info[FILL_BASES_INFO] = values;
        return;
    }
    // The bases the alleles lost from their start when they were trimmed.
    const int64_t trimmed = variant.position - record.unflattened_position;
    for (const size_t index : found->second) {
        const RegionMark& mark = marks[index];
        const optional<int> trav = splicer.strand_traversal(site, mark.strand);
        const auto allele = trav ? record.trav_to_allele.find(*trav) : record.trav_to_allele.end();
        if (allele == record.trav_to_allele.end() || allele->second <= 0
            || allele->second > (int)variant.alt.size()) {
            continue;
        }
        string& value = values[allele->second - 1];
        if (value == ".") {
            continue;
        }
        Traversal walk;
        StepSequences steps;
        const optional<size_t> bases =
            splicer.strand_walk(site, mark.strand, walk, steps)
                ? walk_fill_bases(graph, walk, steps, mark.fill, trimmed,
                                  variant.alt[allele->second - 1])
                : std::nullopt;
        value = bases ? std::to_string(std::max<size_t>(std::stoull(value), *bases)) : ".";
    }
    variant.info[FILL_BASES_INFO] = values;
}

void AssemblyMarks::write(const string& path, const optional<NoPanelMarks>& no_panel,
                          const vector<RegionMark>& unused) const {
    if (path.empty()) {
        return;
    }
    vector<RegionMark> table = marks;
    if (no_panel.has_value()) {
        for (const NoPanelMarks::Block& block : no_panel->blocks()) {
            table.push_back(RegionMark{.path = block.contig, .start = block.first - 1,
                                       .end = block.last, .kind = MarkKind::nopanel});
        }
    }
    table.insert(table.end(), unused.begin(), unused.end());
    ofstream out = open_output_file(path);
    vg::multipass::write_marks(out, table);
    close_output_file(out, path);
}

const StrandFill* AssemblyMarks::fill_of_run(const FlatRun& run) const {
    // The fill on the run's strands, which a run with none has on no strand.
    static const StrandFill no_fill;
    if (!enabled) {
        return nullptr;
    }
    const auto found = flat_fill.find(&run);
    return found == flat_fill.end() ? &no_fill : &found->second;
}

void AssemblyMarks::clear_sites() {
    flat_fill.clear();
    fill_marks_of.clear();
}

}
