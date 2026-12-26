#include "anchor_collector.hpp"
#include "read_strand_table.hpp"
#include "../src/utility.hpp"

#include <algorithm>
#include <cstdint>
#include <iostream>
#include <memory>
#include <ostream>
#include <string>
#include <string_view>
#include <unordered_map>
#include <utility>
#include <vector>

namespace vg {

using namespace std;

void AnchorCollector::configure(string_view anchor_path, const AnchorParams& anchor_params,
                                string_view graph, string_view reads, double mismap_floor) {
    path = anchor_path;
    params = anchor_params;
    if (params.counters == nullptr) {
        params.counters = &owned_counters;
    }
    graph_name = graph;
    reads_source = reads;
    mismap_min = mismap_floor;
    if (!path.empty()) {
        // Make one queue per OpenMP thread, since the passes that fill it are parallel.
        writer = make_unique<AnchorWriter>((size_t)max(1, get_thread_count()));
    }
}

void AnchorCollector::collect(const AnchorSiteEvidence& evidence, const AnchorCall& call,
                              const string& site_name, bool is_leaf,
                              const multipass::ReadStrandTable& strands, size_t record_key) {
    if (path.empty() || writer == nullptr) {
        return;
    }
    if (params.leaf_only && !is_leaf) {
        return;
    }
    // The site's own log-odds for each read, built on the first lookup and shared by the rest, so
    // that looking up every read at a site costs one pass over its reads rather than one per
    // read.
    unordered_map<uint64_t, double> site_own;
    // 0 when `site_own` is not built yet, 1 when it is, and 2 when the site has nothing to leave
    // out.
    int site_own_state = 0;
    auto strand_log_odds = [&](std::string_view read_name) {
        if (site_own_state == 0) {
            site_own_state = strands.site_own_strand_log_odds(record_key, site_own) ? 1 : 2;
        }
        return strands.read_strand_log_odds(record_key, read_name,
                                            site_own_state == 1 ? &site_own : nullptr);
    };
    const vector<int>& genotype = call.genotype;
    // Each read's strand log-odds, leaving out this site.
    vector<double> read_strand;
    // Fill it only where `build_site_anchors` reads it: at a diploid homozygote that may be split,
    // or at a heterozygous site with `phase_hets` on. `build_site_anchors` checks the length of the
    // vector, so an empty one is ignored.
    const bool splittable_hom = genotype.size() == 2 && genotype[0] == genotype[1];
    if (const bool tiltable_het = params.phase_hets && genotype.size() == 2
                                  && genotype[0] != genotype[1];
        (params.hom_split && splittable_hom) || tiltable_het) {
        read_strand.reserve(evidence.reads.size());
        for (const AnchorRead& read : evidence.reads) {
            read_strand.push_back(strand_log_odds(read_names().name(read.read)));
        }
    }
    vector<AnchorWriter::Anchor> anchors;
    build_site_anchors(evidence, call, site_name, params, anchors,
                       (params.hom_split || params.phase_hets) ? &read_strand : nullptr);
    for (AnchorWriter::Anchor& anchor : anchors) {
        writer->add(std::move(anchor));
    }
}

void AnchorCollector::add(AnchorWriter::Anchor&& anchor) {
    if (path.empty() || writer == nullptr) {
        return;
    }
    writer->add(std::move(anchor));
}

void AnchorCollector::write(const string& sample_name) {
    if (path.empty() || writer == nullptr) {
        return;
    }
    writer->write(path, graph_name, sample_name, reads_source, mismap_min, params);
    cerr << "[vg call] anchors: " << writer->tally().anchors_written << " written over "
         << writer->tally().placements_written << " read placements to " << path << "; "
         << writer->tally().placements_left_out << " off-panel read placements left out because a "
         << "snarl's anchor or an earlier off-panel anchor holds the same read point, and then "
         << writer->tally().anchors_left_out << " off-panel anchors below the minimum reads" << endl;
    if (params.fill_spacing > 0) {
        const AnchorWriter::Tally& tally = writer->tally();
        cerr << "[vg call] fill anchors: " << tally.fill_placements_left_out
             << " read placements left out because a snarl's, an off-panel or an earlier fill "
             << "anchor holds the same read point, and then " << tally.fill_anchors_left_out
             << " fill anchors below the minimum reads" << endl;
        cerr << "[vg call] anchors written by kind:";
        for (size_t k = 0; k < ANCHOR_KIND_COUNT; ++k) {
            cerr << (k == 0 ? " " : ", ") << anchor_kind_name((AnchorKind)k) << " "
                 << tally.written_by_kind[k];
        }
        cerr << endl;
    }
    if (params.counters != nullptr) {
        params.counters->report(cerr);
    }
}

}
