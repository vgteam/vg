/**
 * \file repeat_content.cpp
 * Implementation of the repeat content of a stretch of bases.
 */

#include "repeat_content.hpp"

#include <algorithm>
#include <cstdint>
#include <unordered_map>
#include <utility>
#include <vector>

#include <gbwtgraph/minimizer.h>

namespace vg::multipass {

static_assert(RepeatContent::kmer_length <= gbwtgraph::Key64::KMER_MAX_LENGTH,
              "the minimizer finder takes k-mers of at most this length");

RepeatContent RepeatContent::of(const std::string& bases) {
    RepeatContent content;
    // A minimizer index finds the minimizers of a string. This one is never given a k-mer to hold,
    // so it keeps no payload with them.
    constexpr size_t no_payload = 0;
    const gbwtgraph::DefaultMinimizerIndex finder(kmer_length, minimizer_window, no_payload);
    const auto minimizers = finder.minimizers(bases);
    // Each minimizer by where its k-mer starts. A k-mer read on the reverse strand is given by its
    // last base.
    std::vector<std::pair<size_t, std::uint64_t>> seeds;
    seeds.reserve(minimizers.size());
    std::unordered_map<std::uint64_t, size_t> places;
    for (const auto& minimizer : minimizers) {
        const size_t start =
            minimizer.is_reverse ? minimizer.offset + 1 - kmer_length : minimizer.offset;
        const std::uint64_t kmer = minimizer.key.get_key();
        seeds.emplace_back(start, kmer);
        ++places[kmer];
    }
    std::ranges::sort(seeds);
    for (size_t i = 0; i < seeds.size(); ++i) {
        // A minimizer stands for the bases up to the next one. Where the bases between are all A,
        // C, G or T, the next one starts at most `minimizer_window` bases on, so the cap shortens
        // only a minimizer's bases before a run of other characters, such as N.
        const size_t next = i + 1 < seeds.size() ? seeds[i + 1].first : bases.size();
        const size_t stands_for = std::min(next - seeds[i].first, minimizer_window);
        const size_t at = places.at(seeds[i].second);
        if (at >= repeated_places) {
            content.repeated += stands_for;
        }
        if (at >= high_copy_places) {
            content.high_copy += stands_for;
        }
    }
    return content;
}

}
