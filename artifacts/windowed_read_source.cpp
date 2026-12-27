#include "windowed_read_source.hpp"
#include "windowed_read_source_internal.hpp"
#include "limit_counts.hpp"
#include "../src/path.hpp"

#include <algorithm>
#include <cassert>
#include <compare>
#include <cstdint>
#include <functional>
#include <iterator>
#include <limits>
#include <memory>
#include <mutex>
#include <optional>
#include <string>
#include <unordered_map>
#include <unordered_set>
#include <utility>
#include <vector>

namespace vg {

using namespace std;

namespace {

/**
 * One hold of `SiteReadSource::hold_reads`, which keeps reads on one thread for the sites of a
 * subtree.
 *
 * The first wide fetch on the thread within the hold fills it. A query is answered from the hold
 * when the hold kept every read on the queried nodes.
 */
struct ReadHold {
    /// The reads beginning on one node with one mapping quality.
    struct Start {
        nid_t node = 0;
        int32_t mapq = 0;
        /// How many reads.
        size_t reads = 0;
        /// Their total sequence length.
        size_t bases = 0;
    };

    /// One mapping of one held read, given by its node, the index of the read in `alignments` and
    /// the index of the mapping in the read's path.
    struct Visit {
        nid_t node = 0;
        uint32_t read = 0;
        uint32_t mapping = 0;
        /// Order by node, then read, then mapping.
        auto operator<=>(const Visit& other) const = default;
    };

    /// The source whose reads are held.
    const void* source = nullptr;
    /// The bar that decides which off-panel candidates become edit sites.
    EditCallBar bar;
    /// Whether a fetch has filled the hold.
    bool filled = false;
    /// Whether the hold kept every read its fetch delivered.
    ///
    /// A fetch from the backend by the site's ranges keeps every read, since the sites below would
    /// fetch them again. A fetch from cached windows keeps only the reads on `nodes`, since the
    /// sites below find the windows cached.
    bool all_reads = false;
    /// Whether the fetch kept every read on the nodes it covered, as a fetch of some of those nodes
    /// would deliver them.
    ///
    /// A fetch that drops a read for having the name and start of an earlier read can lack a read
    /// that a fetch of fewer nodes, which the earlier read misses, delivers.
    bool exact = false;
    /// The nodes on which the hold kept every read, as merged ranges.
    ///
    /// With off-panel detection, these are the site's nodes on candidates that `bar` admits.
    /// Without it, this is empty.
    vector<pair<nid_t, nid_t>> nodes;
    /// The nodes the fetch covered, as merged ranges, kept with off-panel detection or when the
    /// hold is exact.
    vector<pair<nid_t, nid_t>> fetched;
    /// The read starts on the fetched nodes, sorted by node, then mapping quality.
    vector<Start> starts;

    /// The held reads, in fetch order.
    vector<Alignment> alignments;
    /// Every mapping of the held reads, sorted.
    ///
    /// A site below asks for a few of thousands of held reads, and finds them by binary search, so
    /// that its work grows with its own size rather than with the hold's.
    vector<Visit> visits;
    /// The read offset before each mapping, and after the last, for every held read end to end.
    vector<uint32_t> offsets;
    /// Where each read's run of `offsets` starts, and one more entry for the end of the last.
    vector<uint32_t> offset_start;

    /// Add read starts of one read each, summing those that share a node and a mapping quality.
    void add_starts(vector<Start> new_starts) {
        std::ranges::sort(new_starts, [](const Start& a, const Start& b) {
            return a.node != b.node ? a.node < b.node : a.mapq < b.mapq;
        });
        for (const Start& start : new_starts) {
            if (!starts.empty() && starts.back().node == start.node
                && starts.back().mapq == start.mapq) {
                starts.back().reads += start.reads;
                starts.back().bases += start.bases;
            } else {
                starts.push_back(start);
            }
        }
    }

    /// Take and index the reads, which come in fetch order, each with its place in the fetch.
    void hold(vector<pair<size_t, Alignment>>& reads) {
        alignments.reserve(reads.size());
        for (auto& [place, aln] : reads) {
            const auto r = (uint32_t)alignments.size();
            offset_start.push_back((uint32_t)offsets.size());
            uint32_t offset = 0;
            const Path& path = aln.path();
            for (int64_t i = 0; i < path.mapping_size(); ++i) {
                visits.push_back(Visit{path.mapping(i).position().node_id(), r, (uint32_t)i});
                offsets.push_back(offset);
                offset += (uint32_t)mapping_to_length(path.mapping(i));
            }
            offsets.push_back(offset);
            alignments.push_back(std::move(aln));
        }
        offset_start.push_back((uint32_t)offsets.size());
        std::ranges::sort(visits);
    }
};

/// This thread's holds, innermost last.
thread_local vector<ReadHold> read_holds;

/**
 * A sieve for the reads of a wide site's fetch, which hands each read to the site and keeps back
 * the reads that off-panel counting or a hold needs.
 *
 * Kept reads keep their places in the fetch, so that a hold gets them in fetch order.
 */
class WideFetchSieve {
public:
    /// Make a sieve for a site.
    ///
    /// @param merged The site's nodes, as merged ranges.
    /// @param to_count The site's nodes that no fetch has counted, as merged ranges.
    /// @param known The site's nodes on candidates the hold's bar admits, among those counted so
    /// far, as merged ranges.
    /// @param filling The hold to fill, or null.
    /// @param iteratee The site's callback.
    WideFetchSieve(const vector<pair<nid_t, nid_t>>& merged,
                   const vector<pair<nid_t, nid_t>>& to_count, vector<pair<nid_t, nid_t>> known,
                   ReadHold* filling, const function<void(const SiteRead&)>& iteratee)
        : merged(merged), to_count(to_count), known(std::move(known)), filling(filling),
          iteratee(iteratee) {}

    /// Hand a read to the site, keeping it if counting or the hold needs it.
    ///
    /// `owned` is the same read where it may be moved from, or null.
    void take(const Alignment& aln, Alignment* owned) {
        ++n_delivered;
        if (filling != nullptr) {
            // The filter drops reads with no mappings.
            const nid_t first = aln.path().mapping(0).position().node_id();
            if (WindowedSiteReadSource::in_ranges(first, merged)) {
                starts.push_back({first, aln.mapping_quality(), 1, aln.sequence().size()});
            }
        }
        // The read goes without an index. A wide site is rare, and an index for a read the site
        // sees once would cost as much as the walk it saves.
        SiteRead read;
        read.aln = &aln;
        iteratee(read);
        const bool count = !to_count.empty() && WindowedSiteReadSource::touches(aln, to_count);
        const bool keep = filling != nullptr
                          && (keep_all
                              || (!known.empty() && WindowedSiteReadSource::touches(aln, known)));
        if (!count && !keep) {
            return;
        }
        Alignment taken = owned != nullptr ? Alignment(std::move(*owned)) : Alignment(aln);
        if (count) {
            kept_at.push_back(n_delivered);
            kept.push_back(std::move(taken));
        } else {
            held.emplace_back(n_delivered, std::move(taken));
        }
    }

    /// Fill `hold` from now on, with every read.
    void keep_all_for(ReadHold* hold) {
        filling = hold;
        keep_all = true;
    }

    /// Return how many reads were handed to the site.
    size_t delivered() const { return n_delivered; }

    /// Count the off-panel candidates on the uncounted nodes, in the reads kept for counting.
    ///
    /// The hold also gets the kept reads on the nodes of the candidates its bar admits, which
    /// become edit sites.
    vector<EditCandidate> count_edits(const HandleGraph& graph, const EditCountParams& params) {
        vector<EditCandidate> counted = vg::count_edits(
            graph,
            [&](const function<void(const Alignment&)>& visit) {
                for (const Alignment& aln : kept) {
                    visit(aln);
                }
            },
            [&](nid_t node) { return WindowedSiteReadSource::in_ranges(node, to_count); }, params);
        if (filling != nullptr) {
            learn_nodes(counted);
            hold_kept();
        }
        kept.clear();
        return counted;
    }

    /// Fill the hold, if there is one, with the reads kept for it.
    ///
    /// @param exact Whether the fetch kept every read on the nodes it covered.
    /// @param off_panel Whether off-panel detection is on.
    void fill_hold(bool exact, bool off_panel) {
        if (filling == nullptr) {
            return;
        }
        filling->filled = true;
        filling->all_reads = keep_all;
        filling->exact = exact;
        if (off_panel) {
            filling->nodes = std::move(known);
            filling->fetched = merged;
        } else if (exact) {
            filling->fetched = merged;
        }
        filling->add_starts(std::move(starts));
        filling->hold(held);
    }

private:
    /// Add the site's nodes on the newly counted candidates that the hold's bar admits to `known`.
    void learn_nodes(const vector<EditCandidate>& counted) {
        for (const EditCandidate& c : counted) {
            if (!filling->bar.admits(c)) {
                continue;
            }
            known.emplace_back(c.node, c.node);
            for (nid_t node : c.walk) {
                known.emplace_back(node, node);
            }
        }
        std::erase_if(known, [&](const pair<nid_t, nid_t>& r) {
            return r.first == r.second && !WindowedSiteReadSource::in_ranges(r.first, merged);
        });
        known = WindowedSiteReadSource::merge_ranges(std::move(known));
    }

    /// Move the reads kept for counting that the hold wants among those held for it.
    void hold_kept() {
        // Each list is in fetch order, so the two are merged rather than sorted.
        const size_t first_kept = held.size();
        for (size_t i = 0; i < kept.size(); ++i) {
            if (keep_all || WindowedSiteReadSource::touches(kept[i], known)) {
                held.emplace_back(kept_at[i], std::move(kept[i]));
            }
        }
        std::inplace_merge(held.begin(), held.begin() + first_kept, held.end(),
                           [](const pair<size_t, Alignment>& a, const pair<size_t, Alignment>& b) {
                               return a.first < b.first;
                           });
    }

    const vector<pair<nid_t, nid_t>>& merged;
    const vector<pair<nid_t, nid_t>>& to_count;
    /// The site's nodes on candidates the hold's bar admits, as merged ranges.
    vector<pair<nid_t, nid_t>> known;
    /// The hold being filled, or null.
    ReadHold* filling;
    /// Whether the hold gets every read.
    bool keep_all = false;
    const function<void(const SiteRead&)>& iteratee;
    /// How many reads were handed to the site.
    size_t n_delivered = 0;
    /// The reads kept for counting.
    vector<Alignment> kept;
    /// The places of the reads kept for counting, counting from 1, in step with `kept`.
    vector<size_t> kept_at;
    /// The reads kept for the hold alone, each with its place.
    vector<pair<size_t, Alignment>> held;
    /// The read starts on the site's nodes, one per read.
    vector<ReadHold::Start> starts;
};

/// Return whether all the nodes of the first merged ranges are among those of the second.
bool ranges_within(const vector<pair<nid_t, nid_t>>& inner, const vector<pair<nid_t, nid_t>>& outer) {
    return std::ranges::all_of(inner, [&](const pair<nid_t, nid_t>& r) {
        auto it = std::ranges::upper_bound(outer, make_pair(r.first, numeric_limits<nid_t>::max()));
        return it != outer.begin() && std::prev(it)->first <= r.first
               && r.second <= std::prev(it)->second;
    });
}

/// Add the nodes of the candidate that lie in the merged ranges to `found`, if `bar` admits it.
void add_admitted_nodes(const EditCandidate& c, const EditCallBar& bar,
                        const vector<pair<nid_t, nid_t>>& merged,
                        vector<pair<nid_t, nid_t>>& found) {
    if (!bar.admits(c)) {
        return;
    }
    if (WindowedSiteReadSource::in_ranges(c.node, merged)) {
        found.emplace_back(c.node, c.node);
    }
    for (nid_t node : c.walk) {
        if (WindowedSiteReadSource::in_ranges(node, merged)) {
            found.emplace_back(node, node);
        }
    }
}

/// Hand the caller each read among the hits, with the index of its hit mappings, and return how
/// many reads were handed over.
///
/// `hits` holds a read's index and a mapping's index for each hit mapping, sorted. A read's
/// alignment is in `alignments`, and its read offsets start at `offsets[offset_start[read]]`.
size_t deliver_hits(const vector<pair<uint32_t, uint32_t>>& hits, const Alignment* alignments,
                    const uint32_t* offsets, const uint32_t* offset_start,
                    const function<void(const SiteRead&)>& iteratee) {
    vector<uint32_t> mappings;
    mappings.reserve(hits.size());
    for (const auto& hit : hits) {
        mappings.push_back(hit.second);
    }
    size_t n_delivered = 0;
    size_t i = 0;
    while (i < hits.size()) {
        size_t j = i;
        while (j < hits.size() && hits[j].first == hits[i].first) {
            ++j;
        }
        SiteRead read;
        read.aln = &alignments[hits[i].first];
        read.mappings = &mappings[i];
        read.mapping_count = j - i;
        read.read_offsets = &offsets[offset_start[hits[i].first]];
        iteratee(read);
        ++n_delivered;
        i = j;
    }
    return n_delivered;
}

} // namespace

string name_and_start(const Alignment& aln) {
    string key = aln.name();
    if (aln.path().mapping_size() > 0) {
        const Position& pos = aln.path().mapping(0).position();
        key += "\t" + to_string(pos.node_id()) + "\t" + to_string(pos.offset()) +
               (pos.is_reverse() ? "-" : "+");
    }
    return key;
}

WindowedSiteReadSource::WindowCache::WindowCache(size_t capacity) : capacity(capacity) {
}

shared_ptr<const WindowedSiteReadSource::CacheEntry>
WindowedSiteReadSource::WindowCache::find_or_claim(size_t window, unique_lock<std::mutex>& lock) {
    auto found = slots.end();
    filled.wait(lock, [&]() {
        found = slots.find(window);
        return found == slots.end() || found->second.entry != nullptr;
    });
    if (found == slots.end()) {
        slots.try_emplace(window);
        return nullptr;
    }
    found->second.last_use = ++clock;
    return found->second.entry;
}

void WindowedSiteReadSource::WindowCache::release_claim(size_t window) {
    slots.erase(window);
    filled.notify_all();
}

void WindowedSiteReadSource::WindowCache::store(size_t window, shared_ptr<const CacheEntry> entry,
                                                vector<shared_ptr<const CacheEntry>>& dropped) {
    Slot& slot = slots[window];
    slot.entry = std::move(entry);
    slot.last_use = ++clock;

    // Drop the least recently used fetched windows other than this one, while there are too many.
    // A claimed window has no entry and does not count.
    while (true) {
        size_t held = 0;
        auto oldest = slots.end();
        for (auto it = slots.begin(); it != slots.end(); ++it) {
            if (!it->second.entry) {
                continue;
            }
            ++held;
            if (it->first != window && (oldest == slots.end()
                                        || it->second.last_use < oldest->second.last_use)) {
                oldest = it;
            }
        }
        if (held <= capacity || oldest == slots.end()) {
            break;
        }
        dropped.push_back(std::move(oldest->second.entry));
        slots.erase(oldest);
    }
    filled.notify_all();
}

vector<shared_ptr<const WindowedSiteReadSource::CacheEntry>>
WindowedSiteReadSource::WindowCache::take_all() {
    unordered_map<size_t, Slot> taken;
    taken.swap(slots);
    vector<shared_ptr<const CacheEntry>> entries;
    entries.reserve(taken.size());
    for (auto& [window, slot] : taken) {
        if (slot.entry) {
            entries.push_back(std::move(slot.entry));
        }
    }
    return entries;
}

WindowedSiteReadSource::WindowedSiteReadSource(const SiteReadFilter& filter,
                                               size_t window_nodes,
                                               size_t max_cached_windows)
    : filter(filter),
      window_size(max<size_t>(1, window_nodes)),
      cache(max<size_t>(1, max_cached_windows)) {
}

size_t WindowedSiteReadSource::window_of(nid_t id) const {
    return (size_t)(id / (nid_t)window_size);
}

thread_local bool below_floor_fetch = false;
thread_local bool secondary_fetch = false;
bool quiet_fetch() {
    return below_floor_fetch || secondary_fetch;
}

namespace {

/// Sets a flag of this thread for as long as it lives, so that a fetch that throws leaves the flag
/// as it was.
class FetchMode {
public:
    explicit FetchMode(bool& flag) : flag(flag) { flag = true; }
    ~FetchMode() { flag = false; }
    FetchMode(const FetchMode&) = delete;
    FetchMode& operator=(const FetchMode&) = delete;

private:
    bool& flag;
};

} // namespace

bool WindowedSiteReadSource::passes_filter(const Alignment& aln) const {
    if (secondary_fetch) {
        return aln.is_secondary() && aln.path().mapping_size() != 0;
    }
    if (below_floor_fetch) {
        return !aln.is_secondary() && aln.mapping_quality() < filter.min_mapq
               && aln.path().mapping_size() != 0;
    }
    if (aln.is_secondary()) {
        // A secondary record (`tp:A:S`) places a read that has its primary record elsewhere. It
        // is no read of its own, so it is not counted as a filtered read either.
        return false;
    }
    if (aln.mapping_quality() < filter.min_mapq) {
        ++counters.filtered;
        return false;
    }
    if (aln.path().mapping_size() == 0) {
        ++counters.filtered;
        return false;
    }
    return true;
}

void WindowedSiteReadSource::count_fetched() const {
    if (!quiet_fetch()) {
        ++counters.fetched;
    }
}

vector<pair<nid_t, nid_t>> WindowedSiteReadSource::merge_ranges(vector<pair<nid_t, nid_t>> ranges) {
    std::ranges::sort(ranges);
    // Compact in place. The ranges kept so far all lie before the one being read.
    size_t kept = 0;
    for (const auto& range : ranges) {
        if (kept > 0 && range.first <= ranges[kept - 1].second + 1) {
            ranges[kept - 1].second = max(ranges[kept - 1].second, range.second);
        } else {
            ranges[kept++] = range;
        }
    }
    ranges.resize(kept);
    return ranges;
}

bool WindowedSiteReadSource::in_ranges(nid_t node_id, const vector<pair<nid_t, nid_t>>& ranges) {
    // Merged ranges neither overlap nor touch, so only the last range starting at or before the ID
    // can hold it.
    auto after = std::ranges::upper_bound(ranges, node_id, std::less<>(),
                                          [](const pair<nid_t, nid_t>& range) {
                                              return range.first;
                                          });
    return after != ranges.begin() && node_id <= (after - 1)->second;
}

bool WindowedSiteReadSource::touches(const Alignment& aln,
                                    const vector<pair<nid_t, nid_t>>& ranges) {
    return std::ranges::any_of(aln.path().mapping(), [&](const Mapping& mapping) {
        return in_ranges(mapping.position().node_id(), ranges);
    });
}

void WindowedSiteReadSource::for_each_read(
    const vector<pair<nid_t, nid_t>>& ranges,
    const function<void(const SiteRead&)>& iteratee) const {

    if (ranges.empty()) {
        return;
    }

    nid_t min_id = ranges.front().first;
    nid_t max_id = ranges.front().second;
    for (const auto& [first, last] : ranges) {
        min_id = min(min_id, first);
        max_id = max(max_id, last);
    }

    const bool wide = window_of(min_id) != window_of(max_id);
    if (!read_holds.empty() && deliver_held(ranges, wide, iteratee)) {
        return;
    }
    if (wide) {
        deliver_wide(ranges, min_id, max_id, iteratee);
        return;
    }

    // A site inside one window usually finds it cached, when sites are visited in node-ID order
    // (GraphCaller::set_snarl_batching).
    bool was_fetched = false;
    shared_ptr<const CacheEntry> entry = get_window(window_of(min_id), was_fetched);
    if (was_fetched) {
        ++counters.cache_misses;
    } else {
        ++counters.cache_hits;
    }
    deliver(*entry, ranges, iteratee);
}

bool WindowedSiteReadSource::for_each_read_uncounted(
    const vector<pair<nid_t, nid_t>>& ranges,
    const function<void(const SiteRead&)>& iteratee) const {

    if (ranges.empty()) {
        return false;
    }
    nid_t min_id = ranges.front().first;
    nid_t max_id = ranges.front().second;
    for (const auto& [first, last] : ranges) {
        min_id = min(min_id, first);
        max_id = max(max_id, last);
    }
    if (window_of(min_id) == window_of(max_id)) {
        bool was_fetched = false;
        shared_ptr<const CacheEntry> entry = get_window(window_of(min_id), was_fetched, false);
        deliver(*entry, ranges, iteratee);
        return entry->dropped_repeats > 0;
    }
    return for_each_read_uncached(ranges, iteratee);
}

bool WindowedSiteReadSource::for_each_read_uncached(
    const vector<pair<nid_t, nid_t>>& ranges,
    const function<void(const SiteRead&)>& iteratee) const {

    if (ranges.empty()) {
        return false;
    }
    const vector<pair<nid_t, nid_t>> merged = merge_ranges(ranges);
    return fetch_span_keyed(ranges, [&](Alignment& aln, uint64_t) {
        if (touches(aln, merged)) {
            SiteRead read;
            read.aln = &aln;
            iteratee(read);
        }
    }) > 0;
}

void WindowedSiteReadSource::for_each_read_below_floor(
    const vector<pair<nid_t, nid_t>>& ranges,
    const function<void(const SiteRead&)>& iteratee) const {
    if (ranges.empty() || filter.min_mapq <= 0) {
        return;
    }
    const vector<pair<nid_t, nid_t>> merged = merge_ranges(ranges);
    const FetchMode mode(below_floor_fetch);
    fetch_span_keyed(ranges, [&](Alignment& aln, uint64_t) {
        if (touches(aln, merged)) {
            SiteRead read;
            read.aln = &aln;
            iteratee(read);
        }
    });
}

void WindowedSiteReadSource::for_each_secondary(const vector<pair<nid_t, nid_t>>& ranges,
                                                const function<void(const Alignment&)>& iteratee) const {
    if (ranges.empty()) {
        return;
    }
    const vector<pair<nid_t, nid_t>> merged = merge_ranges(ranges);
    const FetchMode mode(secondary_fetch);
    fetch_span_keyed(ranges, [&](const Alignment& aln, uint64_t) {
        if (touches(aln, merged)) {
            iteratee(aln);
        }
    });
}

void WindowedSiteReadSource::deliver_wide(const vector<pair<nid_t, nid_t>>& ranges, nid_t min_id,
                                          nid_t max_id,
                                          const function<void(const SiteRead&)>& iteratee) const {
    // Either way the site gets the same reads in the same order. Reads from the site's windows
    // let neighbouring sites read them once. A site over many windows is fetched by its ranges,
    // since a region of unbounded size is not worth caching. The ranges go to the backend as they
    // are, rather than as one span, since a snarl's nodes can be spread thinly over a wide span of
    // IDs.
    vector<pair<nid_t, nid_t>> merged = merge_ranges(ranges);
    vector<size_t> windows;
    const bool few = few_windows(merged, windows);

    // Fill the innermost hold on this thread, if this is the first wide fetch within it.
    ReadHold* hold = nullptr;
    if (!read_holds.empty() && read_holds.back().source == this && !read_holds.back().filled) {
        hold = &read_holds.back();
    }
    vector<pair<nid_t, nid_t>> to_count;
    vector<pair<nid_t, nid_t>> known;
    if (edit_graph != nullptr) {
        std::scoped_lock guard(cache_mutex);
        to_count = uncounted(merged);
        if (hold != nullptr) {
            known = candidate_nodes(merged, hold->bar);
        }
    }
    // Reads from cached windows fill a hold only with off-panel detection. Without it, the sites
    // below find the windows cached.
    WideFetchSieve sieve(merged, to_count, std::move(known),
                         few && edit_graph == nullptr ? nullptr : hold, iteratee);

    size_t n_scanned = 0;
    size_t dropped = 0;
    bool from_windows = false;
    if (few) {
        from_windows = for_each_window_read(merged, windows,
                                            [&](const Alignment& aln) {
                                                ++n_scanned;
                                                sieve.take(aln, nullptr);
                                            },
                                            dropped);
    }
    if (from_windows) {
        ++counters.wide_from_windows;
    } else {
        sieve.keep_all_for(hold);
        ++counters.cache_misses;
        ++counters.straddles;
        counters.straddle_nodes += (size_t)(max_id - min_id + 1);
        size_t wanted = 0;
        for (const auto& [first, last] : ranges) {
            wanted += (size_t)(last - first + 1);
        }
        counters.straddle_wanted += wanted;
        dropped = fetch_span_keyed(ranges, [&](Alignment& aln, uint64_t) {
            ++n_scanned;
            if (touches(aln, merged)) {
                sieve.take(aln, &aln);
            }
        });
    }
    counters.scanned += n_scanned;
    counters.delivered += sieve.delivered();
    if (!to_count.empty()) {
        // Threads may count the same nodes of wide sites at once, and which do depends on timing,
        // so the limits this count fires are dropped: only window counts report them.
        HeldLimitCounts dropped_limits;
        vector<EditCandidate> counted = sieve.count_edits(*edit_graph, edit_params);
        record_span_edits(std::move(to_count), counted);
    }
    sieve.fill_hold(has_record_keys() && dropped == 0, edit_graph != nullptr);
}

void WindowedSiteReadSource::record_span_edits(vector<pair<nid_t, nid_t>> counted_nodes,
                                               const vector<EditCandidate>& counted) const {
    std::scoped_lock guard(cache_mutex);
    // Another thread may have counted some of the same nodes meanwhile. It found the same
    // candidates there, and the copies are merged away.
    counted_nodes.insert(counted_nodes.end(), span_counted.begin(), span_counted.end());
    span_counted = merge_ranges(std::move(counted_nodes));
    span_edits.insert(span_edits.end(), counted.begin(), counted.end());
    std::ranges::sort(span_edits);
    auto repeats = std::ranges::unique(span_edits);
    span_edits.erase(repeats.begin(), repeats.end());
}

shared_ptr<const WindowedSiteReadSource::CacheEntry>
WindowedSiteReadSource::get_window(size_t window, bool& was_fetched, bool counted) const {
    was_fetched = false;
    // A window cached by wide sites' fetches alone is cached unsummarized. This use summarizes it,
    // as fetching it would have.
    shared_ptr<const CacheEntry> found_entry;
    {
        unique_lock<std::mutex> lock(cache_mutex);
        found_entry = cache.find_or_claim(window, lock);
        if (found_entry && (!counted || summarized(window))) {
            return found_entry;
        }
    }

    shared_ptr<CacheEntry> entry;
    if (!found_entry) {
        entry = load_claimed_window(window);
    }
    bool tallied = false;
    bool edits_counted = true;
    {
        std::scoped_lock guard(cache_mutex);
        tallied = starts.contains(window);
        edits_counted = edit_graph == nullptr || edits.contains(window);
    }
    if (!found_entry && tallied) {
        ++counters.refetches;
    }

    // Only this thread can be fetching the window now. Other threads finding it cached may
    // summarize it at the same time, and find the same tallies and candidates.
    const CacheEntry& reads = found_entry ? *found_entry : *entry;
    vector<StartTally> tallies;
    const bool tally = counted && !tallied;
    if (tally) {
        tallies = tally_starts(reads);
    }
    vector<EditCandidate> window_candidates;
    const bool count = counted && !edits_counted;
    // Another thread may count the window at the same time, so the limits counting it fires are
    // held, and kept only by the thread whose candidates are kept.
    optional<HeldLimitCounts> window_limits;
    if (count) {
        window_limits.emplace();
        window_candidates = count_window_edits(reads);
    }

    // Free the windows dropped from the cache after releasing the lock. Freeing a window's reads
    // takes long enough that other threads would queue on the lock.
    vector<shared_ptr<const CacheEntry>> dropped;
    {
        std::scoped_lock guard(cache_mutex);
        if (tally) {
            starts.try_emplace(window, std::move(tallies));
        }
        if (count) {
            if (edits.try_emplace(window, std::move(window_candidates)).second) {
                window_limits->keep();
            }
        }
        if (found_entry) {
            return found_entry;
        }
        was_fetched = true;
        cache.store(window, entry, dropped);
    }
    dropped.clear();
    if (window_observer) {
        const auto first = (nid_t)(window * window_size);
        window_observer(first, first + (nid_t)window_size - 1,
                        [&](const vector<pair<nid_t, nid_t>>& ranges,
                            const function<void(const SiteRead&)>& iteratee) {
                            deliver(*entry, ranges, iteratee);
                        });
    }
    return entry;
}

void WindowedSiteReadSource::set_window_observer(WindowObserver observer) const {
    window_observer = std::move(observer);
}

shared_ptr<WindowedSiteReadSource::CacheEntry>
WindowedSiteReadSource::load_claimed_window(size_t window) const {
    try {
        return make_shared<CacheEntry>(load_window(window));
    } catch (...) {
        std::scoped_lock guard(cache_mutex);
        cache.release_claim(window);
        throw;
    }
}

bool WindowedSiteReadSource::examined(nid_t id) const {
    std::scoped_lock guard(cache_mutex);
    return starts.contains(window_of(id)) || in_ranges(id, span_counted);
}

bool WindowedSiteReadSource::summarized(size_t window) const {
    return starts.contains(window) && (edit_graph == nullptr || edits.contains(window));
}

WindowedSiteReadSource::CacheEntry WindowedSiteReadSource::load_window(size_t window) const {
    CacheEntry entry;
    entry.window = window;
    auto lo = (nid_t)(window * window_size);
    nid_t hi = lo + (nid_t)window_size - 1;
    entry.dropped_repeats = fetch_span_keyed({{lo, hi}}, [&](Alignment& aln, uint64_t key) {
        // Take the alignment rather than copy it. The backends reuse one Alignment per record and
        // clear it before the next.
        index_read(aln, (uint32_t)entry.reads.size(), entry);
        entry.reads.push_back(std::move(aln));
        entry.keys.push_back(key);
    });
    entry.offset_start.push_back((uint32_t)entry.offsets.size());
    // Sort once per fetch rather than per site query.
    std::ranges::sort(entry.node_index);
    ++counters.whole_fetches;
    counters.whole_fetch_reads += entry.reads.size();
    return entry;
}

vector<WindowedSiteReadSource::StartTally>
WindowedSiteReadSource::tally_starts(const CacheEntry& entry) const {
    vector<StartTally> tallies;
    for (const Alignment& aln : entry.reads) {
        // The fetch filtered the reads, and the filter drops reads with no mappings.
        nid_t node = aln.path().mapping(0).position().node_id();
        if (window_of(node) != entry.window) {
            // Tallied under its own window instead.
            continue;
        }
        StartTally tally;
        tally.node = node;
        tally.mapq = aln.mapping_quality();
        tally.reads = 1;
        tally.bases = aln.sequence().size();
        tallies.push_back(tally);
    }
    std::ranges::sort(tallies, [](const StartTally& a, const StartTally& b) {
        return a.node != b.node ? a.node < b.node : a.mapq < b.mapq;
    });
    // Sum the reads sharing a node and a mapping quality, compacting in place.
    size_t kept = 0;
    for (const StartTally& tally : tallies) {
        if (kept > 0 && tallies[kept - 1].node == tally.node
            && tallies[kept - 1].mapq == tally.mapq) {
            tallies[kept - 1].reads += tally.reads;
            tallies[kept - 1].bases += tally.bases;
        } else {
            tallies[kept++] = tally;
        }
    }
    tallies.resize(kept);
    return tallies;
}

const vector<WindowedSiteReadSource::StartTally>&
WindowedSiteReadSource::window_starts(size_t window) const {
    {
        std::scoped_lock guard(cache_mutex);
        if (auto found = starts.find(window); found != starts.end()) {
            return found->second;
        }
    }
    // The window was never tallied. get_window tallies it before returning. This is not a site
    // query, so it is not counted as a cache hit or miss.
    bool was_fetched = false;
    get_window(window, was_fetched);
    std::scoped_lock guard(cache_mutex);
    return starts.at(window);
}

void WindowedSiteReadSource::count_edits(const HandleGraph* graph,
                                         const EditCountParams& params) {
    edit_graph = graph;
    edit_params = params;
}

vector<EditCandidate> WindowedSiteReadSource::count_window_edits(const CacheEntry& entry) const {
    return vg::count_edits(
        *edit_graph,
        [&](const function<void(const Alignment&)>& visit) {
            for (const Alignment& aln : entry.reads) {
                visit(aln);
            }
        },
        [&](nid_t node) { return window_of(node) == entry.window; }, edit_params);
}

const vector<EditCandidate>& WindowedSiteReadSource::window_edits(size_t window) const {
    {
        std::scoped_lock guard(cache_mutex);
        if (auto found = edits.find(window); found != edits.end()) {
            return found->second;
        }
    }
    // get_window counts the window before returning, unless it was cached before counting was
    // turned on.
    bool was_fetched = false;
    shared_ptr<const CacheEntry> entry = get_window(window, was_fetched);
    if (was_fetched) {
        ++counters.edit_fetches;
    }
    {
        std::scoped_lock guard(cache_mutex);
        if (auto found = edits.find(window); found != edits.end()) {
            return found->second;
        }
    }
    // As in `get_window`, the limits counted are kept only with the candidates.
    HeldLimitCounts window_limits;
    vector<EditCandidate> counted = count_window_edits(*entry);
    std::scoped_lock guard(cache_mutex);
    const auto [kept, added] = edits.try_emplace(window, std::move(counted));
    if (added) {
        window_limits.keep();
    }
    return kept->second;
}

void WindowedSiteReadSource::hold_reads(const EditCallBar& bar) const {
    read_holds.emplace_back();
    read_holds.back().source = this;
    read_holds.back().bar = bar;
}

void WindowedSiteReadSource::release_reads() const {
    assert(!read_holds.empty() && read_holds.back().source == this);
    read_holds.pop_back();
}

bool WindowedSiteReadSource::deliver_held(const vector<pair<nid_t, nid_t>>& ranges, bool wide,
                                          const function<void(const SiteRead&)>& iteratee) const {
    if (std::ranges::none_of(read_holds, [&](const ReadHold& hold) {
            return hold.source == this && hold.filled;
        })) {
        return false;
    }
    const vector<pair<nid_t, nid_t>> merged = merge_ranges(ranges);
    for (auto hold = read_holds.rbegin(); hold != read_holds.rend(); ++hold) {
        if (hold->source != this || !hold->filled) {
            continue;
        }
        // The hold has every read on the queried nodes if they all lie on its `nodes`. A wide
        // query would be fetched like the hold's fetch, so it also gets the same reads from a hold
        // that kept every read its fetch delivered, if that fetch covered the query's nodes.
        if (!ranges_within(merged, hold->nodes)
            && !(wide && hold->all_reads && hold->exact && ranges_within(merged, hold->fetched))) {
            continue;
        }
        // Collect the held mappings on the queried nodes, and sort them by read, then by mapping,
        // so that reads are delivered in fetch order and each read's mappings form an ascending
        // run.
        vector<pair<uint32_t, uint32_t>> hits;
        for (const auto& [first, last] : merged) {
            ReadHold::Visit probe;
            probe.node = first;
            auto it = std::ranges::lower_bound(hold->visits, probe);
            for (; it != hold->visits.end() && it->node <= last; ++it) {
                hits.emplace_back(it->read, it->mapping);
            }
        }
        std::ranges::sort(hits);
        // Take the hold's buffers before handing out reads. The caller's code can start a hold of
        // its own, which can move the ReadHold but not its buffers.
        const size_t n_delivered = deliver_hits(hits, hold->alignments.data(), hold->offsets.data(),
                                                hold->offset_start.data(), iteratee);
        ++counters.held_queries;
        counters.scanned += hits.size();
        counters.delivered += n_delivered;
        return true;
    }
    return false;
}

vector<pair<nid_t, nid_t>> WindowedSiteReadSource::candidate_nodes(
    const vector<pair<nid_t, nid_t>>& merged, const EditCallBar& bar) const {
    vector<pair<nid_t, nid_t>> found;
    for (const auto& [first, last] : merged) {
        for (auto it = std::ranges::lower_bound(span_edits, first, std::less<>(),
                                                &EditCandidate::node);
             it != span_edits.end() && it->node <= last; ++it) {
            add_admitted_nodes(*it, bar, merged, found);
        }
        for (size_t w = window_of(first); w <= window_of(last); ++w) {
            auto counted = edits.find(w);
            if (counted == edits.end()) {
                continue;
            }
            for (const EditCandidate& c : counted->second) {
                if (c.node >= first && c.node <= last) {
                    add_admitted_nodes(c, bar, merged, found);
                }
            }
        }
    }
    return merge_ranges(std::move(found));
}

vector<pair<nid_t, nid_t>>
WindowedSiteReadSource::uncounted(const vector<pair<nid_t, nid_t>>& merged) const {
    vector<pair<nid_t, nid_t>> left;
    for (const auto& [first, last] : merged) {
        for (nid_t id = first; id <= last; ++id) {
            if (edits.contains(window_of(id)) || in_ranges(id, span_counted)) {
                continue;
            }
            if (!left.empty() && left.back().second + 1 == id) {
                left.back().second = id;
            } else {
                left.emplace_back(id, id);
            }
        }
    }
    return left;
}

void WindowedSiteReadSource::for_each_edit_candidate(
    const vector<nid_t>& nodes, const function<void(const EditCandidate&)>& iteratee) const {
    if (edit_graph == nullptr) {
        return;
    }
    size_t i = 0;
    while (i < nodes.size()) {
        // The nodes are sorted, so each window's nodes are consecutive.
        const size_t window = window_of(nodes[i]);
        size_t j = i;
        while (j < nodes.size() && window_of(nodes[j]) == window) {
            ++j;
        }
        const vector<nid_t> in_window(nodes.begin() + i, nodes.begin() + j);
        i = j;
        // Take the candidates from wide sites' fetches where those counted all the nodes and the
        // window was never counted, so that looking them up fetches nothing.
        vector<EditCandidate> spanned;
        bool from_span = false;
        {
            std::scoped_lock guard(cache_mutex);
            from_span = !edits.contains(window) && std::ranges::all_of(in_window, [&](nid_t node) {
                return in_ranges(node, span_counted);
            });
            if (from_span) {
                // Search by node alone. A probe compared field by field would sort after the
                // node's candidates at offset 0 of a lower kind or ALT, and skip them.
                for (auto it = std::ranges::lower_bound(span_edits, in_window.front(),
                                                        std::less<>(), &EditCandidate::node);
                     it != span_edits.end() && it->node <= in_window.back(); ++it) {
                    spanned.push_back(*it);
                }
            }
        }
        for_each_candidate_on(from_span ? spanned : window_edits(window), in_window, iteratee);
    }
}

bool WindowedSiteReadSource::fetched_together(nid_t a, nid_t b) const {
    return window_of(a) == window_of(b);
}

vector<EditCandidate> WindowedSiteReadSource::counted_edit_candidates() const {
    vector<EditCandidate> all;
    std::scoped_lock guard(cache_mutex);
    for (const auto& [window, candidates] : edits) {
        all.insert(all.end(), candidates.begin(), candidates.end());
    }
    // A node counted by a wide site's fetch and by its window's has the same candidates in both.
    all.insert(all.end(), span_edits.begin(), span_edits.end());
    std::ranges::sort(all);
    auto repeats = std::ranges::unique(all);
    all.erase(repeats.begin(), repeats.end());
    return all;
}

void WindowedSiteReadSource::for_each_read_start(
    const vector<nid_t>& nodes,
    const function<void(int32_t mapq, size_t reads, size_t bases)>& iteratee) const {

    // Answer from a hold on this thread whose fetch covered every node, since it tallied their
    // starts as their windows would.
    //
    // A backend may keep only the first of the reads sharing a name and a start. They all start
    // on one node, so any fetch covering that node keeps one of them. The hold and the window
    // then count the same number of reads there. They can differ in which read they keep, and so
    // in its mapping quality and length, where the backend returns the reads in a different order
    // for different nodes. Neither choice is more right.
    for (auto hold = read_holds.rbegin(); hold != read_holds.rend(); ++hold) {
        if (hold->source != this || !hold->filled
            || !std::ranges::all_of(nodes, [&](nid_t node) { return in_ranges(node, hold->fetched); })) {
            continue;
        }
        for (nid_t node : nodes) {
            auto it = std::ranges::lower_bound(hold->starts, node, std::less<>(), &ReadHold::Start::node);
            for (; it != hold->starts.end() && it->node == node; ++it) {
                iteratee(it->mapq, it->reads, it->bases);
            }
        }
        ++counters.held_queries;
        return;
    }

    size_t i = 0;
    while (i < nodes.size()) {
        // The nodes are sorted, so each window's nodes are consecutive.
        size_t window = window_of(nodes[i]);
        const vector<StartTally>& tallies = window_starts(window);
        for (; i < nodes.size() && window_of(nodes[i]) == window; ++i) {
            auto it = std::ranges::lower_bound(tallies, nodes[i], std::less<>(), &StartTally::node);
            for (; it != tallies.end() && it->node == nodes[i]; ++it) {
                iteratee(it->mapq, it->reads, it->bases);
            }
        }
    }
}

size_t WindowedSiteReadSource::drop_cached_windows() {
    // Take the windows under the lock and free them after it. Freeing a window's reads takes long
    // enough that other threads would queue on the lock.
    vector<shared_ptr<const CacheEntry>> entries;
    {
        std::scoped_lock guard(cache_mutex);
        entries = cache.take_all();
    }
    size_t reads = 0;
    for (const auto& entry : entries) {
        reads += entry->reads.size();
    }
    // Free the windows on several threads. On a whole genome they hold tens of gigabytes of
    // alignments, which are slow to free on one thread.
#pragma omp parallel for schedule(dynamic, 1)
    for (size_t i = 0; i < entries.size(); ++i) {
        entries[i].reset();
    }
    return reads;
}

void WindowedSiteReadSource::index_read(const Alignment& aln, uint32_t read_index,
                                       CacheEntry& entry) {
    entry.offset_start.push_back((uint32_t)entry.offsets.size());
    uint32_t offset = 0;
    const Path& path = aln.path();
    for (int64_t i = 0; i < path.mapping_size(); ++i) {
        const Mapping& mapping = path.mapping(i);
        entry.node_index.push_back(IndexEntry{mapping.position().node_id(), read_index,
                                              (uint32_t)i});
        entry.offsets.push_back(offset);
        offset += (uint32_t)mapping_to_length(mapping);
    }
    // Add the end of the last mapping too.
    entry.offsets.push_back(offset);
}

bool WindowedSiteReadSource::few_windows(const vector<pair<nid_t, nid_t>>& merged,
                                         vector<size_t>& windows) const {
    // The windows' reads must be put back in file order, as a fetch of the ranges delivers them,
    // so the backend must key them.
    windows.clear();
    if (!has_record_keys()) {
        return false;
    }
    // The ranges are sorted and apart, so the windows come out ascending.
    for (const auto& [first, last] : merged) {
        size_t last_window = window_of(last);
        size_t w = window_of(first);
        if (!windows.empty() && w <= windows.back()) {
            w = windows.back() + 1;
        }
        for (; w <= last_window; ++w) {
            if (windows.size() == WIDE_QUERY_MAX_WINDOWS) {
                windows.clear();
                return false;
            }
            windows.push_back(w);
        }
    }
    return true;
}

bool WindowedSiteReadSource::for_each_window_read(
    const vector<pair<nid_t, nid_t>>& merged, const vector<size_t>& windows,
    const function<void(const Alignment&)>& iteratee, size_t& dropped) const {

    // Hold the windows until the reads are delivered, even if the cache drops them meanwhile.
    vector<shared_ptr<const CacheEntry>> entries;
    entries.reserve(windows.size());
    for (size_t w : windows) {
        bool was_fetched = false;
        entries.push_back(get_window(w, was_fetched, false));
        if (entries.back()->dropped_repeats > 0) {
            // The window's fetch dropped a read for having the name and start of an earlier read.
            // If the earlier read touches the window but not the ranges, a fetch of the ranges
            // delivers the dropped read.
            return false;
        }
    }

    // Find every read touching the ranges, from each window's node index. A read in several of
    // the windows is the same record, with the same key, in each.
    struct Hit {
        uint64_t key;
        uint32_t entry;
        uint32_t read;
    };
    vector<Hit> hits;
    vector<uint32_t> found;
    for (uint32_t e = 0; e < (uint32_t)entries.size(); ++e) {
        const CacheEntry& entry = *entries[e];
        const auto lo = (nid_t)(entry.window * window_size);
        const nid_t hi = lo + (nid_t)window_size - 1;
        found.clear();
        for (const auto& [first, last] : merged) {
            if (last < lo || first > hi) {
                continue;
            }
            IndexEntry probe{first, 0, 0};
            auto it = std::ranges::lower_bound(entry.node_index, probe);
            for (; it != entry.node_index.end() && it->node <= last; ++it) {
                found.push_back(it->read);
            }
        }
        std::ranges::sort(found);
        auto repeats = std::ranges::unique(found);
        found.erase(repeats.begin(), repeats.end());
        for (uint32_t r : found) {
            hits.push_back(Hit{entry.keys[r], e, r});
        }
    }
    std::ranges::sort(hits, [](const Hit& a, const Hit& b) {
        return a.key != b.key ? a.key < b.key : a.entry < b.entry;
    });

    // Deliver them as a fetch of the ranges would: in file order, once each, and only the first of
    // reads sharing a name and a start.
    unordered_set<string> seen;
    dropped = 0;
    for (size_t i = 0; i < hits.size(); ++i) {
        if (i > 0 && hits[i].key == hits[i - 1].key) {
            continue;
        }
        const Alignment& aln = entries[hits[i].entry]->reads[hits[i].read];
        if (!seen.insert(name_and_start(aln)).second) {
            ++dropped;
            continue;
        }
        iteratee(aln);
    }
    return true;
}

void WindowedSiteReadSource::deliver(const CacheEntry& entry,
                                     const vector<pair<nid_t, nid_t>>& ranges,
                                     const function<void(const SiteRead&)>& iteratee) const {
    // Use local buffers, since the iteratee is caller code that might query the source again.
    vector<pair<uint32_t, uint32_t>> hits;
    // Merge the ranges, so that ranges that overlap find each index entry once.
    for (const auto& [first, last] : merge_ranges(ranges)) {
        IndexEntry probe{first, 0, 0};
        auto it = std::ranges::lower_bound(entry.node_index, probe);
        for (; it != entry.node_index.end() && it->node <= last; ++it) {
            hits.emplace_back(it->read, it->mapping);
        }
    }

    // Sort by read, then by mapping, so reads are delivered in fetch order and each read's
    // mappings form an ascending run. There is one index entry per mapping.
    std::ranges::sort(hits);

    const size_t n_delivered = deliver_hits(hits, entry.reads.data(), entry.offsets.data(),
                                            entry.offset_start.data(), iteratee);

    // Add once per site query, to keep atomic increments off the per-entry path.
    counters.scanned += hits.size();
    counters.delivered += n_delivered;
}

size_t WindowedSiteReadSource::get_read_count() const {
    return counters.fetched.load();
}

WindowedSiteReadSource::FetchStats WindowedSiteReadSource::fetch_stats() const {
    FetchStats stats;
    stats.fetched = counters.fetched.load();
    stats.filtered = counters.filtered.load();
    stats.cache_hits = counters.cache_hits.load();
    stats.cache_misses = counters.cache_misses.load();
    stats.scanned = counters.scanned.load();
    stats.delivered = counters.delivered.load();
    stats.straddles = counters.straddles.load();
    stats.wide_from_windows = counters.wide_from_windows.load();
    stats.straddle_nodes = counters.straddle_nodes.load();
    stats.straddle_wanted = counters.straddle_wanted.load();
    stats.whole_fetches = counters.whole_fetches.load();
    stats.refetches = counters.refetches.load();
    stats.edit_fetches = counters.edit_fetches.load();
    stats.held_queries = counters.held_queries.load();
    stats.whole_fetch_reads = counters.whole_fetch_reads.load();
    return stats;
}

void WindowedSiteReadSource::finish_fetching(const Logger* logger) {
    const size_t freed = drop_cached_windows();
    if (logger != nullptr) {
        logger->info() << "Freed the read cache: " << freed << " reads" << endl;
    }
}

void WindowedSiteReadSource::log_stats(const Logger& logger, bool off_panel) const {
    const WindowedSiteReadSource::FetchStats stats = fetch_stats();
    const size_t hits = stats.cache_hits;
    const size_t misses = stats.cache_misses;
    const size_t total = hits + misses;
    const string label = string(backend_name()) + ": ";
    logger.info() << label
                  << stats.fetched << " reads fetched, "
                  << hits << "/" << total << " site queries served from cache"
                  << (total > 0 ? " (" + std::to_string((int)(100.0 * hits / total)) + "%)" : "")
                  << endl;
    // Reads examined by site queries, against reads delivered to sites.
    const size_t seen = stats.scanned;
    const size_t used = stats.delivered;
    logger.info() << label
                  << seen << " read candidates examined, " << used << " delivered"
                  << (seen > 0 ? " (" + std::to_string((int)(100.0 * used / seen)) + "%)" : "")
                  << endl;
    // A site across a few windows is served from those windows. A wider one is fetched uncached,
    // by its exact node ranges.
    logger.info() << label
                  << stats.wide_from_windows << " site queries across windows "
                  << "answered from the cached windows" << endl;
    logger.info() << label
                  << stats.straddles << " site queries too wide for a "
                  << "window, fetched uncached over " << stats.straddle_wanted
                  << " node IDs (spanning " << stats.straddle_nodes << ")"
                  << endl;
    logger.info() << label
                  << stats.whole_fetches << " windows fetched whole, holding "
                  << stats.whole_fetch_reads << " reads" << endl;
    if (off_panel) {
        logger.info() << label << stats.refetches
                      << " of the whole fetches were of a window the cache had dropped, and "
                      << stats.edit_fetches
                      << " only to count a window's off-panel candidates; "
                      << stats.held_queries
                      << " site and read-start queries were answered from reads held for edit sites"
                      << endl;
    }
}

}
