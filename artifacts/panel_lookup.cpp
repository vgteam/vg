#include <omp.h>

#include "panel_lookup.hpp"

#include <atomic>
#include <chrono>
#include <cstdlib>
#include <set>
#include <unordered_set>

#include "linkage_model.hpp"
#include "../src/gref.hpp"

namespace vg {

/// Nanoseconds spent in `PanelLookup::alleles`, summed over threads.
static std::atomic<uint64_t> lookup_nanos{0};

double panel_lookup_seconds() {
    return (double)lookup_nanos.load() * 1e-9;
}

bool stage_times_enabled() {
    static const bool on = std::getenv("VG_STAGE_TIMES") != nullptr;
    return on;
}

/// Whether VG_LOCATE_MEMO=1 asks for the memoised locate.
static bool locate_memo_enabled() {
    static const bool on = [] {
        const char* v = std::getenv("VG_LOCATE_MEMO");
        return v != nullptr && std::string(v) == "1";
    }();
    return on;
}

PanelLookup::PanelLookup(const HandleGraph* graph, const gbwt::GBWT* gbwt,
                         const vector<size_t>* sequence_to_haplotype, size_t panel_size)
    : graph(graph), index(gbwt), haplotype_of_sequence(sequence_to_haplotype),
      panel_size(panel_size) {
    if (gbwt != nullptr) {
        cache.reserve(omp_get_max_threads());
        for (int i = 0; i < omp_get_max_threads(); ++i) {
            cache.emplace_back(*gbwt);
        }
        cache_origin.assign(omp_get_max_threads(), 0);
        locate_memo.resize(omp_get_max_threads());
    }
}

void PanelLookup::recenter_cache(const vector<Traversal>& travs) const {
    // Windows are in node ID order, so a thread does not come back to an earlier one. Clearing
    // the cache once the site is more than about a fetch window from its origin keeps the cache
    // to about one window, while adjacent snarls still share records.
    static const nid_t CACHE_ANCHOR_SPAN = 4096;
    const int thread = omp_get_thread_num();
    if ((size_t)thread >= cache.size() || (size_t)thread >= cache_origin.size() || travs.empty()) {
        return;
    }
    const nid_t lead = travs[0].empty() ? 0 : graph->get_id(travs[0].front());
    if (lead == 0) {
        return;
    }
    nid_t& anchor = cache_origin[thread];
    if (anchor == 0 || lead > anchor + CACHE_ANCHOR_SPAN || lead + CACHE_ANCHOR_SPAN < anchor) {
        cache[thread].clearCache();
        if ((size_t)thread < locate_memo.size()) {
            locate_memo[thread].clear();
        }
        anchor = lead;
    }
}

vector<gbwt::size_type> PanelLookup::sequences_following(const Traversal& walk) const {
    // Search the thread's cache when it has one, which gives the same answers as the index but
    // keeps records decompressed between sites. A lookup built without a GBWT has no caches.
    const int thread = omp_get_thread_num();
    const bool cached = (size_t)thread < cache.size();
    gbwt::SearchState state;
    for (size_t i = 0; i < walk.size(); ++i) {
        gbwt::node_type node = gbwt::Node::encode(graph->get_id(walk[i]),
                                                  graph->get_is_reverse(walk[i]));
        if (cached) {
            const gbwt::CachedGBWT& c = cache[thread];
            state = (i == 0) ? c.find(node) : c.extend(state, node);
        } else {
            state = (i == 0) ? index->find(node) : index->extend(state, node);
        }
        if (state.empty()) {
            return {};
        }
    }
    if (cached && locate_memo_enabled() && (size_t)thread < locate_memo.size()) {
        return memo_locate(cache[thread], state, thread);
    }
    return cached ? cache[thread].locate(state) : index->locate(state);
}

vector<gbwt::size_type> PanelLookup::memo_locate(const gbwt::CachedGBWT& c,
                                                 gbwt::SearchState state, int thread) const {
    vector<gbwt::size_type> result;
    if (!c.contains(state)) {
        return result;
    }
    auto& memo = locate_memo[thread];
    // Bound the memo between clears, since a thread may stay near one anchor for long.
    if (memo.size() > 8000000) {
        memo.clear();
    }
    vector<gbwt::edge_type> walked;
    for (gbwt::size_type i = state.range.first; i <= state.range.second; ++i) {
        gbwt::edge_type pos(state.node, i);
        walked.clear();
        gbwt::size_type seq = gbwt::invalid_sequence();
        while (true) {
            auto hit = memo.find(pos);
            if (hit != memo.end()) {
                seq = hit->second;
                break;
            }
            walked.push_back(pos);
            seq = c.tryLocate(pos);
            if (seq != gbwt::invalid_sequence()) {
                break;
            }
            pos = c.LF(pos);
            if (pos.first == gbwt::ENDMARKER || pos == gbwt::invalid_edge()) {
                break;
            }
        }
        if (seq == gbwt::invalid_sequence()) {
            continue;
        }
        for (const gbwt::edge_type& w : walked) {
            memo.emplace(w, seq);
        }
        result.push_back(seq);
    }
    // As `CachedGBWT::locate` returns them: sorted, without duplicates.
    gbwt::removeDuplicates(result, false);
    return result;
}

vector<int> PanelLookup::alleles(const CandidateAlleles& candidates) const {
    const vector<Traversal>& travs = candidates.walks;
    vector<int> out;
    if (index == nullptr || haplotype_of_sequence == nullptr) {
        return out;
    }
    // A haplotype whose path ends inside the site carries no allele there, which is different
    // from carrying the reference.
    const size_t row = panel_size > 0 ? panel_size : haplotype_of_sequence->size();
    out.assign(row, -1);
    const bool timed = stage_times_enabled();
    const auto started = timed ? std::chrono::steady_clock::now()
                               : std::chrono::steady_clock::time_point{};

    recenter_cache(travs);

    for (size_t a = 0; a < travs.size(); ++a) {
        const Traversal& walk = travs[a];
        if (walk.empty() || !candidates.spelled_by_walk(a)) {
            continue;
        }
        for (gbwt::size_type seq : sequences_following(walk)) {
            if (seq >= haplotype_of_sequence->size()) {
                continue;
            }
            size_t hap = (*haplotype_of_sequence)[seq];
            if (hap < out.size()) {
                // A haplotype stored as several fragments can traverse one site twice, by two
                // traversals. The last one written wins.
                out[hap] = (int)a;
            }
        }
    }
    if (timed) {
        lookup_nanos += (uint64_t)std::chrono::duration_cast<std::chrono::nanoseconds>(
                            std::chrono::steady_clock::now() - started).count();
    }
    return out;
}

size_t count_panel_haplotypes(const PathHandleGraph& graph) {
    set<pair<string, size_t>> haplotypes;
    graph.for_each_path_of_sense(PathSense::HAPLOTYPE, [&](const path_handle_t& path) {
        haplotypes.emplace(graph.get_sample_name(path), graph.get_haplotype(path));
    });
    return haplotypes.size();
}

/// Return whether the linkage panel leaves out a GBWT path, because it is part of a gRef cover.
///
/// The fragment paths of a cover all share one sample and phase, so they would make one haplotype
/// stitched together from many donors. The gRef copy of a base reference path is left out only if
/// the sample of the base path is in `base_samples`, so that the reference is in the panel once.
static bool is_left_out_of_panel(const gbwt::Metadata& meta, const gbwt::PathName& name,
                                 const unordered_set<string>& base_samples) {
    const string path_sample = (size_t)name.sample < meta.sample_names.size()
                                   ? meta.sample(name.sample) : string();
    const string path_contig = (size_t)name.contig < meta.contig_names.size()
                                   ? meta.contig(name.contig) : string();
    const bool gref_fragment = GrefCover::is_gref_derived(path_sample)
                               && GrefCover::is_gref_name(path_contig);
    const bool gref_shadowing_base =
        GrefCover::is_gref_derived(path_sample) && !gref_fragment
        && base_samples.contains(path_sample.substr(GrefCover::gref_prefix.size()));
    return gref_fragment || gref_shadowing_base;
}

map<PanelHaplotype, size_t> number_panel_haplotypes(const gbwt::GBWT& gbwt_index,
                                                    vector<size_t>& sequence_to_haplotype) {
    const gbwt::Metadata& meta = gbwt_index.metadata;
    // The samples that are not gRef-derived.
    unordered_set<string> base_samples;
    for (gbwt::size_type i = 0; i < meta.sample_names.size(); ++i) {
        const string s = meta.sample(i);
        if (!GrefCover::is_gref_derived(s)) {
            base_samples.insert(s);
        }
    }
    map<PanelHaplotype, size_t> hap_index;
    sequence_to_haplotype.assign(gbwt_index.sequences(), 0);
    for (gbwt::size_type path = 0; path < meta.paths(); ++path) {
        const gbwt::PathName& name = meta.path(path);
        size_t index = LinkageModel::NO_HAPLOTYPE;
        if (!is_left_out_of_panel(meta, name, base_samples)) {
            // try_emplace numbers a new haplotype and finds an old one.
            index = hap_index.try_emplace(make_pair((size_t)name.sample, (size_t)name.phase),
                                          hap_index.size()).first->second;
        }
        for (gbwt::size_type orientation = 0; orientation < 2; ++orientation) {
            gbwt::size_type seq = gbwt::Path::encode(path, orientation);
            if (seq < sequence_to_haplotype.size()) {
                sequence_to_haplotype[seq] = index;
            }
        }
    }
    return hap_index;
}

vector<string> panel_haplotype_names(const gbwt::Metadata& meta,
                                     const map<PanelHaplotype, size_t>& hap_index) {
    vector<string> hap_names(hap_index.size());
    for (const auto& [haplotype, index] : hap_index) {
        const auto& [sample_number, phase] = haplotype;
        string sample = sample_number < meta.sample_names.size()
                            ? meta.sample(sample_number)
                            : string("sample") + std::to_string(sample_number);
        hap_names[index] = sample + "#" + std::to_string(phase);
    }
    return hap_names;
}

}
