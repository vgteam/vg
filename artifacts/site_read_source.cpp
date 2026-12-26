#include "site_read_source.hpp"

#include <algorithm>
#include <cstdint>
#include <functional>
#include <unordered_set>
#include <utility>
#include <vector>

namespace vg {

using namespace std;

vector<pair<nid_t, nid_t>> id_ranges(const unordered_set<nid_t>& ids) {
    vector<nid_t> sorted(ids.begin(), ids.end());
    std::ranges::sort(sorted);
    vector<pair<nid_t, nid_t>> ranges;
    for (const nid_t id : sorted) {
        if (!ranges.empty() && ranges.back().second + 1 == id) {
            ranges.back().second = id;
        } else {
            ranges.emplace_back(id, id);
        }
    }
    return ranges;
}

void SiteReadSource::for_each_read_start(
    const vector<nid_t>& nodes,
    const function<void(int32_t mapq, size_t reads, size_t bases)>& iteratee) const {

    // Coalesce the nodes into ID ranges. The source visits each read once however many ranges it
    // touches.
    vector<pair<nid_t, nid_t>> ranges;
    for (nid_t id : nodes) {
        if (!ranges.empty() && ranges.back().second + 1 == id) {
            ranges.back().second = id;
        } else {
            ranges.emplace_back(id, id);
        }
    }
    if (ranges.empty()) {
        return;
    }
    for_each_alignment(ranges, [&](const Alignment& aln) {
        // The fetch also returns reads that only pass through the nodes.
        if (aln.path().mapping_size() == 0) {
            return;
        }
        if (nid_t start_node = aln.path().mapping(0).position().node_id();
            !std::ranges::binary_search(nodes, start_node)) {
            return;
        }
        iteratee(aln.mapping_quality(), 1, aln.sequence().size());
    });
}

}
