#include "nested_record_check.hpp"
#include "block_records.hpp"
#include "../src/utility.hpp"

#include <algorithm>
#include <numeric>
#include <unordered_map>

namespace vg::multipass {

optional<WrittenLine> parse_written_line(const string& text) {
    const vector<string> fields = split_delims(text, "\t", 10);
    if (fields.size() < 5) {
        return std::nullopt;
    }
    WrittenLine line{fields[0], std::stoll(fields[1]), fields[2], split_delims(fields[3] + "," + fields[4], ","), "."};
    if (fields.size() >= 10 && fields[8].starts_with("GT")) {
        line.gt = fields[9].substr(0, fields[9].find(':'));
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

}

vector<string> NestedRecordCheck::check(size_t& unphased) const {
    vector<string> failures;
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
    vector<size_t> order(lines.size());
    std::iota(order.begin(), order.end(), 0);
    std::ranges::sort(order, {}, [&](size_t l) { return pair(lines[l].contig, lines[l].position); });
    vector<size_t> region_of(lines.size(), all.size());
    vector<vector<size_t>> in_region(all.size());
    for (size_t l : order) {
        auto edit = edit_of.find(lines[l].id);
        if (edit == edit_of.end()) {
            // A flat record of an edit site has the site's ID with its index appended.
            edit = edit_of.find(block_site_name(lines[l].id));
        }
        const auto after = std::upper_bound(all.begin(), all.begin() + sites_end, pair(lines[l].contig, lines[l].position),
                                            [&](const auto& place, const StrandRegion& r) { return place < by_place(r); });
        if (edit != edit_of.end()) {
            region_of[l] = edit->second;
        } else if (after != all.begin() && (after - 1)->contig == lines[l].contig) {
            region_of[l] = after - 1 - all.begin();
        } else {
            failures.push_back(lines[l].contig + ":" + std::to_string(lines[l].position) + ": a line in no region");
            continue;
        }
        in_region[region_of[l]].push_back(l);
    }
    // Two lines that change one base of a strand, in one region or in two.
    for (int strand = 0; strand < 2; ++strand) {
        vector<size_t> changing;
        std::ranges::copy_if(order, std::back_inserter(changing), [&](size_t l) {
            return region_of[l] < all.size() && allele_on(lines[l], strand, all[region_of[l]].strands[1] ? 2 : 1) > 0;
        });
        for (size_t k = 1, last = 0; k < changing.size(); ++k) {
            const WrittenLine& before = lines[changing[last]];
            const WrittenLine& line = lines[changing[k]];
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
                const WrittenLine& line = lines[l];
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

}
