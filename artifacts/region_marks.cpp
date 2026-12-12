#include "region_marks.hpp"

#include <algorithm>
#include <tuple>

#include "vcf_record.hpp"

namespace vg::multipass {

size_t AlleleFill::bases() const {
    size_t total = 0;
    for (const auto& [from, to] : stretches) {
        total += to - from;
    }
    return total;
}

const char* mark_kind_name(MarkKind kind) {
    switch (kind) {
    case MarkKind::nopanel:
        return "nopanel";
    case MarkKind::fill:
        return "fill";
    case MarkKind::assembly_dropped:
        return "assembly-dropped";
    }
    return "";
}

string RegionMark::detail() const {
    switch (kind) {
    case MarkKind::nopanel:
        return ".";
    case MarkKind::fill: {
        string text = "haplotype=" + std::to_string(strand)
                      + ";length=" + std::to_string(fill.length)
                      + ";fill=" + std::to_string(fill.bases()) + ";stretches=";
        for (size_t i = 0; i < fill.stretches.size(); ++i) {
            text += (i == 0 ? "" : ",") + std::to_string(fill.stretches[i].first) + "-"
                    + std::to_string(fill.stretches[i].second);
        }
        return text;
    }
    case MarkKind::assembly_dropped:
        return "reason=" + reason;
    }
    return ".";
}

size_t fill_bases_in(const Stretches& stretches, size_t begin, size_t end) {
    size_t total = 0;
    for (const auto& [from, to] : stretches) {
        const size_t low = std::max(from, begin);
        const size_t high = std::min(to, end);
        total += high > low ? high - low : 0;
    }
    return total;
}

optional<size_t> site_fill_bases(const string& spelled, size_t before, const AlleleFill& fill,
                                 int64_t trimmed, const string& alt) {
    if (spelled.size() < before + fill.length || trimmed < 0
        || (size_t)trimmed + alt.size() > spelled.size()
        || spelled.compare((size_t)trimmed, alt.size(), alt) != 0) {
        return std::nullopt;
    }
    // The ALT's bases as offsets in the allele; the bound bases hold no fill.
    const int64_t from = trimmed - (int64_t)before;
    const int64_t to = from + (int64_t)alt.size();
    return fill_bases_in(fill.stretches, (size_t)std::max<int64_t>(from, 0),
                         (size_t)std::max<int64_t>(to, 0));
}

optional<size_t> walk_fill_bases(const HandleGraph& graph, const vector<handle_t>& walk,
                                 const vector<string>& steps, const AlleleFill& fill,
                                 int64_t trimmed, const string& alt) {
    if (walk.size() < 2 || (!steps.empty() && steps.size() != walk.size())) {
        return std::nullopt;
    }
    string spelled;
    for (size_t k = 0; k < walk.size(); ++k) {
        spelled += steps.empty() ? graph.get_sequence(walk[k]) : steps[k];
    }
    const size_t before = steps.empty() ? graph.get_length(walk.front()) : steps.front().size();
    const size_t after = steps.empty() ? graph.get_length(walk.back()) : steps.back().size();
    if (spelled.size() != before + fill.length + after) {
        return std::nullopt;
    }
    return site_fill_bases(spelled, before, fill, trimmed, alt);
}

optional<ReferenceSpan> reference_span(const PathPositionHandleGraph& graph, const handle_t& start,
                                       const handle_t& end, const string& path_name,
                                       int64_t offset) {
    if (!graph.has_path(path_name)) {
        return std::nullopt;
    }
    const auto interval = get_ref_interval(graph, start, end, path_name);
    if (get<0>(interval) < 0) {
        return std::nullopt;
    }
    // The last step of the interval is the bound node read last along the path, whose bases the
    // reference allele ends with.
    const int64_t last_length = (int64_t)graph.get_length(graph.get_handle_of_step(get<4>(interval)));
    const auto [contig, basepath_offset] = record_contig(path_name);
    const int64_t first = get<0>(interval) + offset + basepath_offset;
    return ReferenceSpan{contig, first, get<1>(interval) + offset + basepath_offset + last_length};
}

void sort_marks(vector<RegionMark>& marks) {
    std::ranges::sort(marks, [](const RegionMark& a, const RegionMark& b) {
        const string a_kind = mark_kind_name(a.kind);
        const string b_kind = mark_kind_name(b.kind);
        if (std::tie(a.path, a.start, a_kind, a.end) != std::tie(b.path, b.start, b_kind, b.end)) {
            return std::tie(a.path, a.start, a_kind, a.end) < std::tie(b.path, b.start, b_kind, b.end);
        }
        return a.detail() < b.detail();
    });
}

void write_marks(ostream& out, const vector<RegionMark>& marks) {
    vector<RegionMark> sorted = marks;
    sort_marks(sorted);
    out << "#path\tstart\tend\tkind\tdetail\n";
    for (const RegionMark& mark : sorted) {
        out << mark.path << '\t' << mark.start << '\t' << mark.end << '\t'
            << mark_kind_name(mark.kind) << '\t' << mark.detail() << '\n';
    }
}

}
