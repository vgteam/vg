#include "gaf_fetch.hpp"

#include <algorithm>
#include <cctype>
#include <chrono>
#include <cstdint>
#include <cstring>
#include <string>
#include <string_view>
#include <utility>
#include <vector>

namespace vg {

using namespace std;

namespace {

/// The most node IDs between two ranges that are looked up together, in the tabix index or in one
/// gaf-base query.
///
/// A site whose nodes are scattered over a wide span of IDs then costs a few lookups rather than
/// one per range, without reading every record in the whole span.
constexpr nid_t TABIX_RUN_GAP = 1000;

} // namespace

const char* find_path_column(const char* line, const char* stop) {
    const char* path = line;
    for (int column = 1; column < 6; ++column) {
        path = (const char*)memchr(path, '\t', stop - path);
        if (path == nullptr) {
            return nullptr;
        }
        ++path;
    }
    return path;
}

bool scan_plain_path(const char* path, const char* path_end,
                     const vector<pair<nid_t, nid_t>>& merged, NodeInterval& interval,
                     bool& may_touch) {
    const char* p = path;
    while (p < path_end) {
        // A leading zero is not plain, since strtoll's base 0 would read the ID as octal.
        if ((*p != '>' && *p != '<') || p + 1 >= path_end || !isdigit((unsigned char)p[1]) ||
            (p[1] == '0' && p + 2 < path_end && isdigit((unsigned char)p[2]))) {
            return false;
        }
        ++p;
        int64_t id = 0;
        for (; p < path_end && isdigit((unsigned char)*p); ++p) {
            id = id * 10 + (*p - '0');
        }
        interval.add(id);
        if (!may_touch && WindowedSiteReadSource::in_ranges((nid_t)id, merged)) {
            may_touch = true;
        }
    }
    return true;
}

uint64_t micros_since(std::chrono::steady_clock::time_point start) {
    return (uint64_t)std::chrono::duration_cast<std::chrono::microseconds>(
        std::chrono::steady_clock::now() - start).count();
}

vector<pair<nid_t, nid_t>> nearby_runs(const vector<pair<nid_t, nid_t>>& merged) {
    vector<pair<nid_t, nid_t>> runs;
    for (const auto& range : merged) {
        if (!runs.empty() && range.first <= runs.back().second + TABIX_RUN_GAP) {
            runs.back().second = max(runs.back().second, range.second);
        } else {
            runs.push_back(range);
        }
    }
    return runs;
}

bool is_secondary_record(const char* text, size_t length) {
    static const string mark = "\ttp:A:S";
    const string_view line(text, length);
    const size_t at = line.find(mark);
    return at != string_view::npos
           && (at + mark.size() == line.size() || line[at + mark.size()] == '\t'
               || line[at + mark.size()] == '\n');
}

}
