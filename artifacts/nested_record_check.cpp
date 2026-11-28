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
    WrittenLine line;
    line.contig = fields[0];
    line.position = std::stoll(fields[1]);
    line.alleles.push_back(fields[3]);
    stringstream alts(fields[4]);
    for (string alt; std::getline(alts, alt, ',');) {
        line.alleles.push_back(alt);
    }
    line.gt = ".";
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

void NestedRecordCheck::add_line(WrittenLine line) {
    lines.push_back(std::move(line));
}

namespace {

/// The allele a line gives strand `strand` of a region whose strand 1 is `two_strands`: its
/// number, or 0 where the line leaves the strand as it is, or nothing with `why` set where the GT
/// does not say.
optional<int> allele_on(const WrittenLine& line, int strand, bool two_strands, string& why) {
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
        return a < (int)line.alleles.size() && line.alleles[a] != "*" ? a : 0;
    };
    if (entries.size() == 1) {
        if (two_strands && number(entries[0]) > 0) {
            why = "a one-field GT in a region with two strands";
            return std::nullopt;
        }
        return strand == 0 ? number(entries[0]) : 0;
    }
    if (unphased && std::ranges::any_of(entries, [&](const string& e) { return number(e) != number(entries[0]); })) {
        why = "an unphased heterozygous line";
        return std::nullopt;
    }
    return (size_t)strand < entries.size() ? number(entries[strand]) : 0;
}

}

NestedRecordCheck::Result NestedRecordCheck::check() const {
    Result result;
    // The regions of each contig, by start.
    unordered_map<string, vector<size_t>> by_contig;
    for (size_t r = 0; r < regions.size(); ++r) {
        by_contig[regions[r].contig].push_back(r);
    }
    for (auto& [contig, list] : by_contig) {
        std::ranges::sort(list, {}, [&](size_t r) { return regions[r].position; });
    }
    // Each region's first failure, or else its first reason for not being checked.
    vector<string> failed(regions.size());
    vector<string> unchecked(regions.size());
    auto fail = [&](size_t r, int strand, const string& why) {
        if (failed[r].empty()) {
            failed[r] = regions[r].id + " " + regions[r].contig + ":" + std::to_string(regions[r].position)
                        + " strand " + std::to_string(strand) + ": " + why;
        }
    };
    // The lines in each region.
    vector<vector<size_t>> in_region(regions.size());
    vector<size_t> region_of(lines.size(), regions.size());
    for (size_t l = 0; l < lines.size(); ++l) {
        const WrittenLine& line = lines[l];
        const auto found = by_contig.find(line.contig);
        if (found == by_contig.end()) {
            ++result.counts["lines not checked: on a contig with no region"];
            continue;
        }
        const vector<size_t>& list = found->second;
        auto after = std::ranges::upper_bound(list, line.position, {}, [&](size_t r) { return regions[r].position; });
        if (after == list.begin()) {
            ++result.counts["lines not checked: before the first region"];
            continue;
        }
        const int64_t line_end = line.position + (int64_t)line.alleles[0].size();
        auto holds = [&](size_t c) { return line_end <= regions[c].position + (int64_t)regions[c].ref.size(); };
        // Of the last few regions to start, the latest that holds it, other than an edit site
        // where there is one; else the last.
        size_t r = *(after - 1);
        const auto first = after - std::min<ptrdiff_t>(after - list.begin(), 8);
        for (const bool edit_site : {true, false}) {
            for (auto it = first; it != after; ++it) {
                if (regions[*it].edit_site == edit_site && holds(*it)) {
                    r = *it;
                }
            }
        }
        region_of[l] = r;
        in_region[r].push_back(l);
        ++result.counts["lines checked"];
        if (line_end > regions[r].position + (int64_t)regions[r].ref.size()) {
            fail(r, 0, "a line at " + std::to_string(line.position) + " runs past the region's end");
        }
    }
    // Each strand's changes along each contig, to find two lines that change one base, in one
    // region or in two.
    for (int strand = 0; strand < 2; ++strand) {
        unordered_map<string, vector<size_t>> changing;
        for (size_t l = 0; l < lines.size(); ++l) {
            const size_t r = region_of[l];
            string why;
            if (r < regions.size()) {
                const optional<int> allele = allele_on(lines[l], strand, regions[r].strands[1].has_value(), why);
                if (allele && *allele > 0) {
                    changing[lines[l].contig].push_back(l);
                }
            }
        }
        for (auto& [contig, list] : changing) {
            std::ranges::sort(list, {}, [&](size_t l) { return lines[l].position; });
            int64_t end = 0;
            size_t last = lines.size();
            for (size_t l : list) {
                if (lines[l].position < end) {
                    fail(region_of[l], strand, "lines at " + std::to_string(lines[last].position) + " and "
                                                   + std::to_string(lines[l].position) + " change one base");
                    fail(region_of[last], strand, "lines at " + std::to_string(lines[last].position) + " and "
                                                      + std::to_string(lines[l].position) + " change one base");
                }
                if (lines[l].position + (int64_t)lines[l].alleles[0].size() > end) {
                    end = lines[l].position + (int64_t)lines[l].alleles[0].size();
                    last = l;
                }
            }
        }
    }
    // Apply each region's lines to its reference bases, and compare with each strand.
    for (size_t r = 0; r < regions.size(); ++r) {
        const StrandRegion& region = regions[r];
        if (region.edit_site) {
            unchecked[r] = "an edit site";
        } else if (!region.strands[0] && !region.strands[1]) {
            unchecked[r] = "no phase";
        }
        std::ranges::sort(in_region[r], {}, [&](size_t l) { return lines[l].position; });
        for (int strand = 0; strand < 2 && unchecked[r].empty(); ++strand) {
            string spelled;
            size_t next = 0;
            bool changed = false;
            for (size_t l : in_region[r]) {
                const WrittenLine& line = lines[l];
                string why;
                const optional<int> allele = allele_on(line, strand, region.strands[1].has_value(), why);
                if (!allele) {
                    unchecked[r] = why;
                    break;
                }
                if (*allele == 0) {
                    continue;
                }
                const auto at = (size_t)(line.position - region.position);
                const string& ref = line.alleles[0];
                if (at < next || at + ref.size() > region.ref.size() || region.ref.compare(at, ref.size(), ref) != 0) {
                    fail(r, strand, at < next ? "two lines change one base" : "the REF of the line at "
                                                    + std::to_string(line.position) + " is not the reference");
                    break;
                }
                spelled += region.ref.substr(next, at - next) + line.alleles[*allele];
                next = at + ref.size();
                changed = true;
            }
            spelled += region.ref.substr(std::min(next, region.ref.size()));
            if (!unchecked[r].empty()) {
                break;
            }
            if (!region.strands[strand]) {
                if (changed) {
                    fail(r, strand, "lines change a strand that does not cross the region");
                }
            } else if (spelled != *region.strands[strand]) {
                const string& wanted = *region.strands[strand];
                const auto differ = std::ranges::mismatch(spelled, wanted).in1 - spelled.begin();
                fail(r, strand, "the lines do not spell the strand, from base " + std::to_string(differ) + " of "
                                    + std::to_string(wanted.size()) + " (" + std::to_string(spelled.size()) + " spelled)");
            }
        }
        if (!failed[r].empty()) {
            ++result.counts["regions FAILED"];
            result.failures.push_back(failed[r]);
        } else if (!unchecked[r].empty()) {
            ++result.counts["regions not checked: " + unchecked[r]];
        } else {
            ++result.counts["regions checked"];
        }
    }
    return result;
}

}
