#include "nested_record_check.hpp"

#include <algorithm>
#include <sstream>
#include <unordered_map>

namespace vg::multipass {

optional<WrittenLine> parse_written_line(const string& text) {
    vector<string> fields;
    stringstream in(text);
    for (string field; std::getline(in, field, '\t');) {
        fields.push_back(field);
    }
    if (fields.size() < 5) {
        return std::nullopt;
    }
    WrittenLine line{fields[0], std::stoll(fields[1]), fields[2], {fields[3]}, "."};
    stringstream alts(fields[4]);
    for (string alt; std::getline(alts, alt, ',');) {
        line.alleles.push_back(alt);
    }
    if (fields.size() >= 10) {
        stringstream keys(fields[8]);
        stringstream values(fields[9]);
        for (string key, value; std::getline(keys, key, ':') && std::getline(values, value, ':');) {
            if (key == "GT") {
                line.gt = value;
            }
        }
    }
    return line;
}

void NestedRecordCheck::add_region(StrandRegion region) {
    regions.push_back(std::move(region));
}

void NestedRecordCheck::add_edit_site(StrandRegion edit_site) {
    edit_sites.push_back(std::move(edit_site));
}

void NestedRecordCheck::add_line(WrittenLine line) {
    lines.push_back(std::move(line));
}

namespace {

/// Return the allele that `line` gives strand `strand` of a region with `strands` strands: its
/// number, 0 where it leaves the strand as it is, or -1 where the GT does not say.
int allele_on(const WrittenLine& line, int strand, int strands) {
    vector<string> entries(1);
    bool unphased = false;
    for (const char c : line.gt) {
        if (c == '|' || c == '/') {
            unphased = unphased || c == '/';
            entries.emplace_back();
        } else {
            entries.back().push_back(c);
        }
    }
    auto number = [&](const string& entry) {
        if (entry == "." || entry.empty()) {
            return 0;
        }
        const int a = std::stoi(entry);
        return a >= (int)line.alleles.size() ? -1 : line.alleles[a] == "*" ? 0 : a;
    };
    const int mine = (size_t)strand < entries.size() ? number(entries[strand]) : 0;
    if (entries.size() == 1 && strands == 2 && number(entries[0]) != 0) {
        return -1;
    }
    if (unphased && std::ranges::any_of(entries, [&](const string& e) { return number(e) != mine; })) {
        return -1;
    }
    return mine;
}

int64_t end_of(const StrandRegion& region) {
    return region.position + (int64_t)region.ref.size();
}

}

NestedRecordCheck::Result NestedRecordCheck::check() const {
    Result result;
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
    // Each line's region: its edit site's, or else the site that starts last at or before it.
    vector<size_t> region_of(lines.size(), all.size());
    vector<vector<size_t>> in_region(all.size());
    for (size_t l = 0; l < lines.size(); ++l) {
        const auto edit = edit_of.find(lines[l].id);
        const auto after = std::upper_bound(all.begin(), all.begin() + sites_end, pair(lines[l].contig, lines[l].position),
                                            [&](const auto& place, const StrandRegion& r) { return place < by_place(r); });
        if (edit != edit_of.end()) {
            region_of[l] = edit->second;
        } else if (after != all.begin() && (after - 1)->contig == lines[l].contig) {
            region_of[l] = after - 1 - all.begin();
        } else {
            result.failures.push_back(lines[l].contig + ":" + std::to_string(lines[l].position) + ": a line in no region");
            continue;
        }
        in_region[region_of[l]].push_back(l);
        ++result.lines;
    }
    for (vector<size_t>& held : in_region) {
        std::ranges::sort(held, {}, [&](size_t l) { return lines[l].position; });
    }
    // Two lines that change one base of a strand, in one region or in two.
    for (int strand = 0; strand < 2; ++strand) {
        vector<size_t> changing;
        for (size_t l = 0; l < lines.size(); ++l) {
            if (region_of[l] < all.size() && allele_on(lines[l], strand, all[region_of[l]].strands[1] ? 2 : 1) > 0) {
                changing.push_back(l);
            }
        }
        std::ranges::sort(changing, {}, [&](size_t l) { return pair(lines[l].contig, lines[l].position); });
        for (size_t k = 1, last = 0; k < changing.size(); ++k) {
            const WrittenLine& before = lines[changing[last]];
            const WrittenLine& line = lines[changing[k]];
            if (before.contig == line.contig && line.position < before.position + (int64_t)before.alleles[0].size()) {
                const string why = "lines at " + std::to_string(before.position) + " and "
                                   + std::to_string(line.position) + " change one base";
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
            ++result.unphased;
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
        ++result.regions;
        if (!failed[r].empty()) {
            result.failures.push_back(failed[r]);
        }
    }
    return result;
}

}
