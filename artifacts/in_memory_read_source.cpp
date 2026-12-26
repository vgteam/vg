#include "in_memory_read_source.hpp"
#include "../src/annotation.hpp"
#include "../src/utility.hpp"

#include <functional>
#include <mutex>
#include <string>
#include <unordered_set>
#include <utility>
#include <vector>

#include <vg/io/alignment_io.hpp>
#include <vg/io/stream.hpp>

namespace vg {

using namespace std;

void InMemorySiteReadSource::add_read(const Alignment& aln, const Filter& filter) {
    // Secondary and unmapped alignments are always dropped. A secondary alignment repeats a read
    // that is already counted, which would break the independence of reads that the genotype
    // likelihood assumes.
    // A GAF record marks a secondary as `tp:A:S`, which loading keeps as an annotation.
    if (aln.is_secondary()
        || (has_annotation(aln, "tp") && get_annotation<string>(aln, "tp") == "S")) {
        ++filtered_count;
        return;
    }
    if (aln.mapping_quality() < filter.min_mapq) {
        ++filtered_count;
        return;
    }
    if (aln.path().mapping_size() == 0) {
        ++filtered_count;
        return;
    }

    size_t read_index = reads.size();
    reads.push_back(aln);

    // Index the read once under every node it touches, though it can visit a node more than once.
    nid_t prev_node = 0;
    bool have_prev = false;
    for (const auto& mapping : reads[read_index].path().mapping()) {
        nid_t node_id = mapping.position().node_id();
        if (have_prev && node_id == prev_node) {
            // Consecutive mappings on one node: already indexed.
            continue;
        }
        auto& bucket = reads_by_node[node_id];
        if (bucket.empty() || bucket.back() != read_index) {
            bucket.push_back(read_index);
        }
        prev_node = node_id;
        have_prev = true;
    }
}

void InMemorySiteReadSource::add(const Alignment& aln, const Filter& filter) {
    add_read(aln, filter);
}

void InMemorySiteReadSource::load_gam(const string& filename, const Filter& filter) {
    // Load serially, since add_read fills a map with no lock.
    get_input_file(filename, [&](istream& in) {
        vg::io::for_each<Alignment>(in, [&](const Alignment& aln) {
            add_read(aln, filter);
        });
    });
}

void InMemorySiteReadSource::load_gaf(const HandleGraph& graph, const string& filename, const Filter& filter) {
    vg::io::gaf_unpaired_for_each(graph, filename, [&](const Alignment& aln) {
        add_read(aln, filter);
    });
}

void InMemorySiteReadSource::for_each_read(const vector<pair<nid_t, nid_t>>& ranges,
                                          const function<void(const SiteRead&)>& iteratee) const {

    // The reads visited so far, so that a read touching several of the ranges is visited once.
    unordered_set<size_t> seen;

    for (const auto& range : ranges) {
        // Look up each ID in the inclusive range. That suits the small ranges a snarl produces.
        // TODO: A range spanning much of the graph would be better served by scanning the map.
        for (nid_t node_id = range.first; node_id <= range.second; ++node_id) {
            auto it = reads_by_node.find(node_id);
            if (it == reads_by_node.end()) {
                continue;
            }
            for (size_t read_index : it->second) {
                if (seen.insert(read_index).second) {
                    SiteRead read;
                    read.aln = &reads[read_index];
                    iteratee(read);
                }
            }
        }
    }
}

size_t InMemorySiteReadSource::get_read_count() const {
    return reads.size();
}

size_t InMemorySiteReadSource::get_filtered_count() const {
    return filtered_count;
}

void InMemorySiteReadSource::count_edits(const HandleGraph* graph, const EditCountParams& params) {
    edit_graph = graph;
    edit_params = params;
}

const vector<EditCandidate>& InMemorySiteReadSource::all_edits() const {
    std::call_once(edits_counted, [&]() {
        if (edit_graph == nullptr) {
            return;
        }
        edits = vg::count_edits(
            *edit_graph,
            [&](const function<void(const Alignment&)>& visit) {
                for (const Alignment& aln : reads) {
                    visit(aln);
                }
            },
            [](nid_t) { return true; }, edit_params);
    });
    return edits;
}

void InMemorySiteReadSource::for_each_edit_candidate(
    const vector<nid_t>& nodes, const function<void(const EditCandidate&)>& iteratee) const {
    for_each_candidate_on(all_edits(), nodes, iteratee);
}

vector<EditCandidate> InMemorySiteReadSource::counted_edit_candidates() const {
    return all_edits();
}

}
