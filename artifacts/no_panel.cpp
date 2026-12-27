#include "no_panel.hpp"

#include <algorithm>
#include <stdexcept>

#include "../src/path.hpp"
#include "vcf_record.hpp"

namespace vg::multipass {

namespace {

/// Parse a whole decimal number, or return false.
bool parse_offset(const string& text, size_t& value) {
    if (text.empty() || !std::all_of(text.begin(), text.end(), ::isdigit)) {
        return false;
    }
    try {
        value = std::stoull(text);
    } catch (const std::out_of_range&) {
        return false;
    }
    return true;
}

}

vector<ReferenceOnlyStretch> parse_reference_only(const string& value) {
    vector<ReferenceOnlyStretch> stretches;
    if (value.empty()) {
        return stretches;
    }
    size_t at = 0;
    while (at <= value.size()) {
        const size_t comma = std::min(value.find(',', at), value.size());
        const string entry = value.substr(at, comma - at);
        at = comma + 1;
        // The path name can itself hold ':', so the offsets follow the last one.
        const size_t colon = entry.rfind(':');
        const size_t dash = colon == string::npos ? string::npos : entry.find('-', colon);
        ReferenceOnlyStretch stretch;
        if (colon == string::npos || colon == 0 || dash == string::npos
            || !parse_offset(entry.substr(colon + 1, dash - colon - 1), stretch.start)
            || !parse_offset(entry.substr(dash + 1), stretch.end) || stretch.end <= stretch.start) {
            throw std::invalid_argument("entry '" + entry + "' is not <path>:<start>-<end> with "
                                        "start before end");
        }
        stretch.path = entry.substr(0, colon);
        stretches.push_back(std::move(stretch));
    }
    return stretches;
}

NoPanelMarks::NoPanelMarks(const vector<ReferenceOnlyStretch>& stretches,
                           const PathPositionHandleGraph& graph,
                           const ReferencePathTable& ref_paths) {
    if (stretches.empty()) {
        return;
    }
    // Each stretch and each called path, as bases [begin, end) of their base path.
    struct BaseStretch {
        size_t begin;
        size_t end;
    };
    unordered_map<string, vector<BaseStretch>> on_base;
    for (const ReferenceOnlyStretch& stretch : stretches) {
        subrange_t subrange;
        const string base = Paths::strip_subrange(stretch.path, &subrange);
        const size_t offset = subrange == PathMetadata::NO_SUBRANGE ? 0 : subrange.first;
        on_base[base].push_back({offset + stretch.start, offset + stretch.end});
    }
    graph.for_each_path_handle([&](const path_handle_t& path) {
        const string name = graph.get_path_name(path);
        if (!ref_paths.contains(name)) {
            return;
        }
        subrange_t subrange;
        const auto found = on_base.find(Paths::strip_subrange(name, &subrange));
        if (found == on_base.end()) {
            return;
        }
        const size_t path_begin = subrange == PathMetadata::NO_SUBRANGE ? 0 : subrange.first;
        const size_t path_end = path_begin + graph.get_path_length(path);
        const string contig = record_contig(name).first;
        // A base at offset x of the base path has POS x + 1 plus the path's offset, as the
        // records along the path are placed.
        const int64_t shift = 1 + (int64_t)ref_paths.offset_of(name);
        for (const BaseStretch& stretch : found->second) {
            const size_t begin = std::max(stretch.begin, path_begin);
            const size_t end = std::min(stretch.end, path_end);
            if (begin < end) {
                placed.push_back(Block{.path = path,
                                       .along = begin - path_begin,
                                       .contig = contig,
                                       .first = (int64_t)begin + shift,
                                       .last = (int64_t)end - 1 + shift});
            }
        }
    });
    std::sort(placed.begin(), placed.end(), [](const Block& a, const Block& b) {
        return std::tie(a.contig, a.first) < std::tie(b.contig, b.first);
    });
    for (const Block& block : placed) {
        vector<pair<int64_t, int64_t>>& spans = by_contig[block.contig];
        if (!spans.empty() && block.first <= spans.back().second + 1) {
            spans.back().second = std::max(spans.back().second, block.last);
        } else {
            spans.emplace_back(block.first, block.last);
        }
    }
}

bool NoPanelMarks::covers(const string& contig, int64_t first, int64_t last) const {
    const auto found = by_contig.find(contig);
    if (found == by_contig.end()) {
        return false;
    }
    // The spans are sorted and do not overlap, so their ends are sorted too: the first span that
    // ends at or after `first` is the only one that can start by `last` and still reach `first`.
    const vector<pair<int64_t, int64_t>>& spans = found->second;
    auto it = std::lower_bound(spans.begin(), spans.end(), first,
                               [](const pair<int64_t, int64_t>& span, int64_t pos) {
                                   return span.second < pos;
                               });
    return it != spans.end() && it->first <= last;
}

void NoPanelMarks::mark(vcflib::Variant& record) const {
    const int64_t last = record.position + std::max<int64_t>((int64_t)record.ref.size(), 1) - 1;
    if (!covers(record.sequenceName, record.position, last)) {
        return;
    }
    if (record.filter.empty() || record.filter == "." || record.filter == "PASS") {
        record.filter = NO_PANEL_FILTER;
        return;
    }
    // Leave a record that already has the filter as it is, so that marking twice is marking once.
    size_t at = 0;
    while (at <= record.filter.size()) {
        const size_t end = std::min(record.filter.find(';', at), record.filter.size());
        if (record.filter.compare(at, end - at, NO_PANEL_FILTER) == 0) {
            return;
        }
        at = end + 1;
    }
    record.filter += ";";
    record.filter += NO_PANEL_FILTER;
}

void NoPanelMarks::add_header_lines(SortedVCFWriter& output) {
    output.add_info_line(
        "##INFO=<ID=END,Number=1,Type=Integer,Description=\"The last base of the stretch a "
        "block record covers\">");
    output.add_filter_line(
        "##FILTER=<ID=nopanel,Description=\"The sampled graph carries only reference sequence "
        "over this stretch and no panel haplotype has that sequence across it, so the panel "
        "gives no support here and calls rest on the reads alone. The stretch's block record "
        "has a missing genotype\">");
    output.add_alt_line(
        "##ALT=<ID=*,Description=\"Any allele: the block record of a stretch over which the "
        "sampled graph carries only reference sequence and no panel haplotype has that "
        "sequence across it\">");
}

void NoPanelMarks::write_blocks(const PathPositionHandleGraph& graph,
                                const ReferencePathTable& ref_paths,
                                const PloidyRegions& ploidy_regions,
                                SortedVCFWriter& output) const {
    for (const NoPanelMarks::Block& block : placed) {
        const string name = graph.get_path_name(block.path);
        const int fallback = ref_paths.ploidy_of(name);
        // Split the stretch into one block record per run of constant ploidy, each with the
        // genotype of its run. The runs are taken in 0-based positions along the contig, as the
        // ploidy BED has them; block.first - 1 is the stretch's first base.
        const size_t stretch_begin = (size_t)(block.first - 1);
        const size_t stretch_end = (size_t)block.last;
        size_t begin = stretch_begin;
        while (begin < stretch_end) {
            const int ploidy = ploidy_regions.region_ploidy(name, begin, fallback);
            size_t end = std::min(ploidy_regions.next_boundary(name, begin), stretch_end);
            while (end < stretch_end && ploidy_regions.region_ploidy(name, end, fallback) == ploidy) {
                end = std::min(ploidy_regions.next_boundary(name, end), stretch_end);
            }
            // A run of ploidy 0 is a run of which the sample has no copy, so it has no genotype
            // to be missing.
            if (ploidy != 0) {
                const size_t along = block.along + (begin - stretch_begin);
                const step_handle_t step = graph.get_step_at_position(block.path, along);
                const handle_t handle = graph.get_handle_of_step(step);
                const size_t into = along - graph.get_position_of_step(step);
                const char ref = graph.get_base(handle, into);
                const string line = block.contig + "\t" + std::to_string(begin + 1) + "\t.\t"
                                    + string(1, ref) + "\t<*>\t.\t" + NO_PANEL_FILTER + "\tEND="
                                    + std::to_string(end) + "\tGT\t" + no_call_gt_text(ploidy);
                output.add_line(block.contig, begin + 1, ".", line);
            }
            begin = end;
        }
    }
}

}
