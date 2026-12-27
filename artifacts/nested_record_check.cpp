#include "nested_record_check.hpp"
#include "block_records.hpp"
#include "vcf_record.hpp"
#include "../src/site_emitter.hpp"
#include "../src/utility.hpp"

#include <algorithm>
#include <iostream>
#include <map>
#include <numeric>
#include <unordered_map>

namespace vg::multipass {

optional<WrittenLine> parse_written_line(const string& text) {
    const vector<string> fields = split_delims(text, "\t", 10);
    if (fields.size() < 5) {
        return std::nullopt;
    }
    WrittenLine line{fields[0], std::stoll(fields[1]), fields[2], split_delims(fields[3] + "," + fields[4], ","), ".", {}};
    if (fields.size() >= 10 && fields[8].starts_with("GT")) {
        line.gt = fields[9].substr(0, fields[9].find(':'));
    }
    if (fields.size() >= 8) {
        const string& info_field = fields[7];
        const size_t at = info_field.starts_with("RT=") ? 0 : info_field.find(";RT=");
        if (at != string::npos) {
            const size_t from = at == 0 ? 3 : at + 4;
            line.routes = split_delims(info_field.substr(from, info_field.find(';', from) - from), ",");
        }
    }
    return line;
}

namespace {

/// Return the allele that `line` gives strand `strand` of a region with `strands` strands: its
/// number, 0 where it leaves the strand as it is, or -1 where the GT does not say.
int allele_on(const WrittenLine& line, int strand, int strands) {
    const vector<int> alleles = gt_alleles(line.gt);
    auto number = [&](int a) { return a >= (int)line.alleles.size() ? -1 : a < 0 || line.alleles[a] == "*" ? 0 : a; };
    const int mine = (size_t)strand < alleles.size() ? number(alleles[strand]) : 0;
    const bool unphased = line.gt.find('/') != string::npos;
    if ((alleles.size() == 1 && strands == 2 && number(alleles[0]) != 0)
        || (unphased && std::ranges::any_of(alleles, [&](int a) { return number(a) != mine; }))) {
        return -1;
    }
    return mine;
}

int64_t end_of(const StrandRegion& region) {
    return region.position + (int64_t)region.ref.size();
}

/// Puts parents back (see `NestedRecordCheck`), noting the lines on fragments it applies.
struct RouteExpander {
    const vector<WrittenLine>& lines;
    /// The lines on each contig, by position.
    map<string, vector<size_t>> on_contig;
    vector<bool> applied;
    vector<string> failures;

    explicit RouteExpander(const vector<WrittenLine>& lines) : lines(lines), applied(lines.size(), false) {
        for (size_t l = 0; l < lines.size(); ++l) {
            on_contig[lines[l].contig].push_back(l);
        }
        for (auto& [contig, at] : on_contig) {
            std::ranges::sort(at, {}, [&](size_t l) { return lines[l].position; });
        }
    }

    /// Return allele `a` of line `l` as strand `strand` has it, with each route piece changed by
    /// the lines on its fragment, or nothing where they do not apply.
    optional<string> expand(size_t l, int a, int strand) {
        const WrittenLine& line = lines[l];
        string allele = line.alleles[a];
        if ((size_t)a > line.routes.size() || line.routes[a - 1] == ".") {
            return allele;
        }
        auto fail = [&](const string& why) {
            failures.push_back(line.contig + ":" + std::to_string(line.position) + " strand " + std::to_string(strand)
                               + ": " + why);
            return std::nullopt;
        };
        // The pieces, last first, so that changing one leaves the offsets of those before it.
        vector<string> pieces = split_delims(line.routes[a - 1], "|");
        std::ranges::reverse(pieces);
        for (const string& piece : pieces) {
            const size_t colon = piece.rfind(':');
            const size_t dash = piece.find('-', colon);
            const size_t sign = piece.find('@', dash);
            if (colon == string::npos || dash == string::npos || sign == string::npos) {
                return fail("route piece " + piece + " is not F:start-end@offset");
            }
            const string contig = piece.substr(0, colon);
            const int64_t start = std::stoll(piece.substr(colon + 1, dash - colon - 1));
            const int64_t end = std::stoll(piece.substr(dash + 1, sign - dash - 1));
            const size_t offset = std::stoul(piece.substr(sign + 1));
            const auto length = (size_t)(end - start + 1);
            if (offset + length > allele.size()) {
                return fail("route piece " + piece + " is past the end of the ALT");
            }
            const string fragment = allele.substr(offset, length);
            string spelled;
            size_t next = 0;
            const auto found = on_contig.find(contig);
            for (size_t k = 0; found != on_contig.end() && k < found->second.size(); ++k) {
                const size_t child = found->second[k];
                const WrittenLine& on = lines[child];
                const vector<int> alleles = gt_alleles(on.gt);
                const int mine = (size_t)strand < alleles.size() ? alleles[strand] : -1;
                if (on.position < start || on.position > end || mine <= 0 || mine >= (int)on.alleles.size()
                    || on.alleles[mine] == "*") {
                    continue;
                }
                const auto at = (size_t)(on.position - start);
                const string& ref = on.alleles[0];
                if (at < next || at + ref.size() > fragment.size() || fragment.compare(at, ref.size(), ref) != 0) {
                    return fail("the line at " + contig + ":" + std::to_string(on.position)
                                + " does not apply to the route piece " + piece);
                }
                const optional<string> bases = expand(child, mine, strand);
                if (!bases) {
                    return std::nullopt;
                }
                applied[child] = true;
                spelled += fragment.substr(next, at - next) + *bases;
                next = at + ref.size();
            }
            spelled += fragment.substr(next);
            allele.replace(offset, length, spelled);
        }
        return allele;
    }
};

}

vector<string> NestedRecordCheck::check(size_t& unphased) const {
    // Each parent, put back as a line for each strand with an ALT, and the lines on fragments
    // that the parents apply, left out.
    RouteExpander expander(this->lines);
    vector<WrittenLine> to_apply;
    vector<vector<WrittenLine>> expanded(this->lines.size());
    for (size_t l = 0; l < this->lines.size(); ++l) {
        const WrittenLine& line = this->lines[l];
        if (line.routes.empty()) {
            continue;
        }
        const vector<int> alleles = gt_alleles(line.gt);
        for (int strand = 0; strand < (int)alleles.size(); ++strand) {
            const int a = alleles[strand];
            if (a <= 0 || a >= (int)line.alleles.size() || line.alleles[a] == "*") {
                continue;
            }
            const optional<string> allele = expander.expand(l, a, strand);
            WrittenLine one = line;
            one.alleles = {line.alleles[0], allele.value_or(line.alleles[a])};
            one.routes.clear();
            // Only this strand has the ALT.
            one.gt.clear();
            for (int other = 0; other < (int)alleles.size(); ++other) {
                one.gt += (other > 0 ? string(1, line.gt.find('/') != string::npos ? '/' : '|') : string())
                          + (other == strand ? "1" : "0");
            }
            expanded[l].push_back(std::move(one));
        }
    }
    vector<string> failures = std::move(expander.failures);
    for (size_t l = 0; l < this->lines.size(); ++l) {
        if (expander.applied[l]) {
            continue;
        }
        if (this->lines[l].routes.empty()) {
            to_apply.push_back(this->lines[l]);
        } else {
            std::ranges::move(expanded[l], std::back_inserter(to_apply));
        }
    }
    unphased = 0;
    // The sites by place, then the edit sites, each a region of its own.
    vector<StrandRegion> all = regions;
    auto by_place = [](const StrandRegion& r) { return pair(r.contig, r.position); };
    std::ranges::sort(all, {}, by_place);
    const auto sites_end = (ptrdiff_t)all.size();
    unordered_map<string, size_t> edit_of;
    for (const StrandRegion& edit : edit_sites) {
        edit_of[edit.id] = all.size();
        all.push_back(edit);
    }
    vector<string> failed(all.size());
    auto fail = [&](size_t r, int strand, const string& why) {
        if (failed[r].empty()) {
            failed[r] = all[r].id + " " + all[r].contig + ":" + std::to_string(all[r].position) + " strand "
                        + std::to_string(strand) + ": " + why;
        }
    };
    // Each line's region, in order: its edit site's, or else the site that starts last at or
    // before it.
    vector<size_t> order(to_apply.size());
    std::iota(order.begin(), order.end(), 0);
    std::ranges::sort(order, {}, [&](size_t l) { return pair(to_apply[l].contig, to_apply[l].position); });
    vector<size_t> region_of(to_apply.size(), all.size());
    vector<vector<size_t>> in_region(all.size());
    for (size_t l : order) {
        auto edit = edit_of.find(to_apply[l].id);
        if (edit == edit_of.end()) {
            // A flat record of an edit site has the site's ID with its index appended.
            edit = edit_of.find(block_site_name(to_apply[l].id));
        }
        const auto after = std::upper_bound(all.begin(), all.begin() + sites_end, pair(to_apply[l].contig, to_apply[l].position),
                                            [&](const auto& place, const StrandRegion& r) { return place < by_place(r); });
        if (edit != edit_of.end()) {
            region_of[l] = edit->second;
        } else if (after != all.begin() && (after - 1)->contig == to_apply[l].contig) {
            region_of[l] = after - 1 - all.begin();
        } else {
            failures.push_back(to_apply[l].contig + ":" + std::to_string(to_apply[l].position) + ": a line in no region");
            continue;
        }
        in_region[region_of[l]].push_back(l);
    }
    // Two lines that change one base of a strand, in one region or in two.
    for (int strand = 0; strand < 2; ++strand) {
        vector<size_t> changing;
        std::ranges::copy_if(order, std::back_inserter(changing), [&](size_t l) {
            return region_of[l] < all.size() && allele_on(to_apply[l], strand, all[region_of[l]].strands[1] ? 2 : 1) > 0;
        });
        for (size_t k = 1, last = 0; k < changing.size(); ++k) {
            const WrittenLine& before = to_apply[changing[last]];
            const WrittenLine& line = to_apply[changing[k]];
            if (before.contig == line.contig && line.position < before.position + (int64_t)before.alleles[0].size()) {
                const string why = "lines at " + std::to_string(before.position) + " and " + std::to_string(line.position) + " change one base";
                fail(region_of[changing[last]], strand, why);
                fail(region_of[changing[k]], strand, why);
            }
            if (before.contig != line.contig
                || line.position + line.alleles[0].size() > before.position + before.alleles[0].size()) {
                last = k;
            }
        }
    }
    // Apply each region's lines to its reference bases, and compare with each strand.
    for (size_t r = 0; r < all.size(); ++r) {
        const StrandRegion& region = all[r];
        if (!region.strands[0] && !region.strands[1]) {
            ++unphased;
            continue;
        }
        for (int strand = 0; strand < 2; ++strand) {
            string spelled;
            size_t next = 0;
            for (size_t l : in_region[r]) {
                const WrittenLine& line = to_apply[l];
                const int allele = allele_on(line, strand, region.strands[1] ? 2 : 1);
                const auto at = (size_t)(line.position - region.position);
                const string& ref = line.alleles[0];
                if (allele < 0) {
                    fail(r, strand, "the GT of the line at " + std::to_string(line.position) + " does not say");
                } else if (allele > 0 && (at < next || at + ref.size() > region.ref.size() || region.ref.compare(at, ref.size(), ref) != 0)) {
                    fail(r, strand, "the REF of the line at " + std::to_string(line.position) + " is not the reference");
                } else if (allele > 0) {
                    spelled += region.ref.substr(next, at - next) + line.alleles[allele];
                    next = at + ref.size();
                }
            }
            spelled += region.ref.substr(std::min(next, region.ref.size()));
            const string wanted = region.strands[strand].value_or(region.ref);
            if (spelled != wanted) {
                const auto differ = std::ranges::mismatch(spelled, wanted).in1 - spelled.begin();
                fail(r, strand, "the lines do not spell the strand, from base " + std::to_string(differ) + " of "
                                    + std::to_string(wanted.size()) + " (" + std::to_string(spelled.size()) + " spelled)");
            }
        }
        if (!failed[r].empty()) {
            failures.push_back(failed[r]);
        }
    }
    return failures;
}

void NestedRecordCheck::add_site(const PathPositionHandleGraph& graph,
                                 const EditSnarlDecompositionOverlay& sites,
                                 const AlleleSplicer& splicer, const StagedSite& site) {
    // The site is placed as its record is, for its contig and position.
    SiteRecord placed{};
    place_record(graph,
                 CalledSite{sites.get_site_start(site.net), sites.get_site_end(site.net),
                            site.reference.path_name, site.reference.offset, site.genotype, 0, 0, 0},
                 nullptr, placed);
    StrandRegion region{site.id, placed.variant.sequenceName, placed.variant.position,
                        {}, {}};
    if (site.flat) {
        const FlatRun& run = *site.flat->run;
        region.ref = run.reference;
        for (size_t strand = 0; strand < 2; ++strand) {
            if (strand < run.strands.size() && run.phase_set >= 0) {
                region.strands[strand] = run.strands[strand].sequence;
            }
        }
    } else {
        region.ref = site.alleles.sequence(graph, site.alleles.ref_allele);
        region.strands = {splicer.strand_sequence(site, 0), splicer.strand_sequence(site, 1)};
    }
    (sites.is_edit(site.net) ? edit_sites : regions)
        .push_back(std::move(region));
}

void NestedRecordCheck::check_output(const SortedVCFWriter& output) {
    output.for_each_line([&](const string& text) {
        if (optional<WrittenLine> line = parse_written_line(text)) {
            lines.push_back(std::move(*line));
        }
    });
    size_t unphased = 0;
    const vector<string> failures = check(unphased);
    cerr << "[vg call] nested check: " << lines.size() << " lines, " << failures.size() << " FAILED; "
         << unphased << " regions with no phase not checked" << endl;
    for (const string& failure : failures) {
        cerr << "[vg call] nested check FAILED: " << failure << endl;
    }
}

}
