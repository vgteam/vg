#ifndef VG_WINDOWED_READ_SOURCE_HPP_INCLUDED
#define VG_WINDOWED_READ_SOURCE_HPP_INCLUDED

/** \file windowed_read_source.hpp
 *
 * The base of the read sources that fetch on demand from an index: a shared cache of windows of
 * node IDs, the counting of off-panel candidates in each window, and state for each thread.
 * Each backend is a subclass that supplies the fetch.
 */

#include <algorithm>
#include <atomic>
#include <compare>
#include <condition_variable>
#include <cstdint>
#include <functional>
#include <memory>
#include <mutex>
#include <thread>
#include <unordered_map>
#include <utility>
#include <vector>

#include <omp.h>

#include "site_read_source.hpp"

namespace vg {

using namespace std;

/// Reads in the order they were fetched, with an index of their mappings.
///
/// A site asks for a few of thousands of reads, and finds them, and which of their mappings it
/// wants, by binary search, so that its work grows with its own size.
struct IndexedReads {
    /// One mapping of one read, given by its node, the index of the read in `reads` and the index
    /// of the mapping in the read's path.
    struct Entry {
        nid_t node = 0;
        uint32_t read = 0;
        uint32_t mapping = 0;
        /// Order by node, then read, then mapping.
        auto operator<=>(const Entry& other) const = default;
    };

    vector<Alignment> reads;
    /// Every mapping of the reads, sorted once `sort_index` is called.
    vector<Entry> node_index;
    /// The read offset before each mapping, for every read end to end.
    ///
    /// Read r has one entry more than its path, from `offset_start[r]`, so the end of the last
    /// mapping is readable too.
    vector<uint32_t> offsets;
    /// Where each read's run of `offsets` starts.
    vector<uint32_t> offset_start;

    /// Take a read and add its mappings to the index.
    void add(Alignment&& aln);

    /// Sort the index, once every read is added.
    void sort_index() { std::ranges::sort(node_index); }

    /// Hand the caller each read that touches the merged ranges, in the order they were fetched,
    /// with the index of its mappings there. `iteratee` may move this object, but not free it.
    ///
    /// @return The number of mappings found and the number of reads handed over.
    pair<size_t, size_t> deliver(const vector<pair<nid_t, nid_t>>& merged,
                                 const function<void(const SiteRead&)>& iteratee) const;
};

/// The reads beginning on one node with one mapping quality.
struct ReadStarts {
    nid_t node = 0;
    int32_t mapq = 0;
    /// How many reads.
    size_t reads = 0;
    /// Their total sequence length.
    size_t bases = 0;
};

/**
 * Base for on-demand sources, which fetch reads in fixed windows of consecutive node IDs and keep
 * the most recently used windows in a cache that all threads share.
 *
 * A backend query costs much more than one site's reads, because the backend over-fetches or
 * starts a process. So each window is fetched once and serves the sites inside it. That works when
 * sites are visited in node-ID order; see GraphCaller::set_snarl_batching. The cache is shared
 * because a thread also needs windows that other threads are working through, such as those
 * holding the reference nodes near its sites.
 *
 * A site whose nodes lie in more than one window is "wide". It gets its reads by a fetch of its
 * own, from its windows or from the backend directly.
 *
 * With off-panel detection, each window's reads are counted for candidates on the window's own
 * nodes, the first time a query other than a wide site's fetch uses the window. A wide site's fetch
 * counts its nodes that no window has counted. Either way each node is counted once, from every
 * read on it.
 *
 * Subclasses supply fetch_span() and its per-thread resources. The windowing, the cache, and the
 * narrowing of a window's reads to the requested ranges live here, so that all backends interpret
 * a query the same way.
 */
class WindowedSiteReadSource : public SiteReadSource {
public:

    void for_each_read(const vector<pair<nid_t, nid_t>>& ranges,
                       const function<void(const SiteRead&)>& iteratee) const final;

    /// Visit the reads touching the ranges without tallying or counting any window.
    ///
    /// A query inside one window gets the window from the cache, or fetches and caches it
    /// unsummarized, as a wide site's fetch does. A query over several windows is fetched by its
    /// ranges, and its reads come without an index of their mappings.
    bool for_each_read_uncounted(const vector<pair<nid_t, nid_t>>& ranges,
                                 const function<void(const SiteRead&)>& iteratee) const final;
    bool for_each_read_uncached(const vector<pair<nid_t, nid_t>>& ranges,
                                const function<void(const SiteRead&)>& iteratee) const final;

    /// Fetched by the ranges, as a query over several windows is.
    void for_each_read_below_floor(const vector<pair<nid_t, nid_t>>& ranges,
                                   const function<void(const SiteRead&)>& iteratee) const final;

    /// Fetched by the ranges, as a query over several windows is.
    void for_each_secondary(const vector<pair<nid_t, nid_t>>& ranges,
                            const function<void(const Alignment&)>& iteratee) const final;

    /// Call `observer` with each window this source fetches whole, once it is cached.
    void set_window_observer(WindowObserver observer) const final;

    /// Visit the read starts on the nodes, from tallies of each window's read starts.
    ///
    /// A window is tallied the first time a query other than a wide site's fetch uses it, and the
    /// tallies are kept for the whole run. So a query fetches only windows that were never
    /// tallied.
    void for_each_read_start(
        const vector<nid_t>& nodes,
        const function<void(int32_t mapq, size_t reads, size_t bases)>& iteratee) const final;

    /// Return how many reads have been fetched from the backend so far, across all threads.
    ///
    /// An on-demand backend never knows the size of the read set.
    size_t get_read_count() const override;

    /// Turn on off-panel detection.
    ///
    /// The candidates are kept for the whole run.
    void count_edits(const HandleGraph* graph, const EditCountParams& params) final;
    void for_each_edit_candidate(const vector<nid_t>& nodes,
                                 const function<void(const EditCandidate&)>& iteratee) const final;
    /// Return whether the two nodes lie in one window.
    bool fetched_together(nid_t a, nid_t b) const final;
    /// Return whether the reads on the node have been examined: its window's read starts are
    /// tallied, or a wide site's fetch counted it. Fetches that count nothing do not examine.
    bool examined(nid_t id) const final;
    bool fetches_by_window() const final { return true; }

    /// Drop every cached window (see `drop_cached_windows`).
    void finish_fetching(const Logger* logger) override;
    void log_stats(const Logger& logger, bool off_panel) const override;

    vector<EditCandidate> counted_edit_candidates() const final;
    void hold_reads(const EditCallBar& bar) const final;
    void release_reads() const final;

    /**
     * A tally of the fetches and queries of a windowed source, for logging.
     *
     * The source keeps one with atomic counts, which every thread adds to, and hands out a
     * snapshot as a `FetchStats`.
     */
    template<typename Count>
    struct FetchTally {
        /// Reads fetched from the backend.
        Count fetched{0};
        /// Reads rejected by the filter.
        Count filtered{0};
        /// Site queries inside one window that found it cached.
        Count cache_hits{0};
        /// Site queries that fetched from the backend.
        Count cache_misses{0};
        /// Index entries examined for site queries.
        ///
        /// A read can appear under several of the nodes a site asks about, so the ratio of this to
        /// `delivered` says how much of the index a site reads again.
        Count scanned{0};
        /// Reads handed to site queries.
        Count delivered{0};
        /// Wide site queries fetched from the backend by their own ranges.
        Count straddles{0};
        /// Wide site queries answered from their windows.
        Count wide_from_windows{0};
        /// The total node-ID span, from lowest to highest, of the wide sites fetched by their own
        /// ranges.
        Count straddle_nodes{0};
        /// The total number of node IDs those sites asked for.
        Count straddle_wanted{0};
        /// Windows fetched whole.
        Count whole_fetches{0};
        /// Whole-window fetches of a window tallied before, which the cache had dropped.
        Count refetches{0};
        /// Whole-window fetches made only to count a window's off-panel candidates.
        Count edit_fetches{0};
        /// Site and read-start queries answered from held reads.
        Count held_queries{0};
        /// Reads in the windows fetched whole.
        Count whole_fetch_reads{0};
    };
    /// A snapshot of the tally of a source's fetches and queries.
    using FetchStats = FetchTally<size_t>;

    /// Return a snapshot of the tally of the fetches and queries so far, across all threads.
    FetchStats fetch_stats() const;

    /// Drop every cached window and return how many reads they held.
    ///
    /// Call this when calling is done. Otherwise the cache keeps its windows through the passes
    /// that follow calling, when the run uses the most memory. A later query fetches its window
    /// again.
    size_t drop_cached_windows();

    /// Return the name of the backend, which starts each line of `log_stats`.
    virtual const char* backend_name() const { return "Windowed reads"; }

    /// Sort the ranges and merge overlapping and adjacent ones.
    ///
    /// The result covers the same node IDs, and can be searched by `in_ranges` and `touches`.
    static vector<pair<nid_t, nid_t>> merge_ranges(vector<pair<nid_t, nid_t>> ranges);

    /// Return whether the node ID is in one of the ranges.
    ///
    /// @pre `ranges` comes from merge_ranges.
    static bool in_ranges(nid_t node_id, const vector<pair<nid_t, nid_t>>& ranges);

    /// Return whether the read has a mapping onto a node in the ranges.
    ///
    /// @pre `ranges` comes from merge_ranges.
    static bool touches(const Alignment& aln, const vector<pair<nid_t, nid_t>>& ranges);

    /// Return whether all the nodes of `inner` are in `outer`.
    ///
    /// @pre Both come from merge_ranges.
    static bool ranges_within(const vector<pair<nid_t, nid_t>>& inner,
                              const vector<pair<nid_t, nid_t>>& outer);

protected:

    /// Make a source with windows of `window_nodes` node IDs, caching at most `max_cached_windows`
    /// windows in all.
    WindowedSiteReadSource(const SiteReadFilter& filter, size_t window_nodes,
                           size_t max_cached_windows);

    /// Visit every read with a mapping onto a node in any of the inclusive ranges, having applied
    /// the filter, with a key for each. Return how many reads the fetch dropped for having the name
    /// and start of an earlier read.
    ///
    /// A read's key is its position in the backend's file. It is the same for a read whichever
    /// fetch returns it, so reads from several fetches can be put back in file order, once each.
    /// For a backend whose `has_record_keys` is false, the keys are all 0 and no dropped reads are
    /// reported.
    virtual size_t fetch_span_keyed(const vector<pair<nid_t, nid_t>>& ranges,
                                    const function<void(Alignment&, uint64_t)>& iteratee) const {
        fetch_span(ranges, [&](Alignment& aln) { iteratee(aln, 0); });
        return 0;
    }
    /// Return whether `fetch_span_keyed` gives reads real keys.
    virtual bool has_record_keys() const { return false; }

    /// Visit every read with a mapping onto a node in any of the inclusive ranges, having applied
    /// the filter.
    ///
    /// Each read must be visited at most once. Must be safe to call concurrently, so
    /// implementations own their per-thread resources. This takes ranges rather than one span,
    /// because a snarl's nodes can be spread thinly over a wide span of IDs.
    ///
    /// The iteratee takes a mutable reference, so the caller may move from the alignment. It is
    /// the backend's per-record scratch.
    virtual void fetch_span(const vector<pair<nid_t, nid_t>>& ranges,
                            const function<void(Alignment&)>& iteratee) const = 0;

    /// Apply the filter to a read, counting a rejection. Within `for_each_read_below_floor`, pass
    /// only the reads the filter drops for their mapping quality alone, counting nothing.
    ///
    /// Subclasses call this on each candidate read before handing it to fetch_span's iteratee.
    bool passes_filter(const Alignment& aln) const;

    /// Count a read as fetched; within `for_each_read_below_floor`, count nothing.
    ///
    /// This is separate from passes_filter so a subclass can decide the order in which it filters
    /// and counts.
    void count_fetched() const;

private:

    /// The reads touching the nodes of one fetched window, in the order the backend returned them.
    ///
    /// It is not changed once fetched, so threads read it without a lock.
    struct CacheEntry : IndexedReads {
        size_t window = 0;
        /// Each read's key (see `fetch_span_keyed`), in step with `reads`.
        vector<uint64_t> keys;
        /// How many reads the window's fetch dropped for having the name and start of an earlier
        /// read.
        size_t dropped_repeats = 0;
    };

    /**
     * A table of the fetched windows the source keeps, which drops the least recently used
     * beyond its capacity.
     *
     * A thread claims a window before fetching it, so that other threads wanting the window wait
     * for that fetch rather than fetching it again. A claimed window has a slot but no entry.
     * Call every method holding the source's `cache_mutex`.
     */
    class WindowCache {
    public:
        /// Make a table holding at most `capacity` fetched windows.
        explicit WindowCache(size_t capacity);

        /// Return the window's entry, marking it used, or claim the window and return null.
        ///
        /// While another thread has the window claimed, this waits, releasing `lock`.
        shared_ptr<const CacheEntry> find_or_claim(size_t window, unique_lock<std::mutex>& lock);

        /// Give up a claim on a window whose fetch failed, so that a thread waiting for the window
        /// fetches it itself.
        void release_claim(size_t window);

        /// Store the entry of a window this thread claimed, and drop the least recently used
        /// windows beyond the capacity.
        ///
        /// The dropped entries are moved into `dropped`, for the caller to free after releasing
        /// the lock. A thread still reading a dropped window keeps it alive through its own
        /// pointer.
        void store(size_t window, shared_ptr<const CacheEntry> entry,
                   vector<shared_ptr<const CacheEntry>>& dropped);

        /// Empty the table, returning the entries it held.
        vector<shared_ptr<const CacheEntry>> take_all();

    private:
        /// A window in the table. It has no entry while a thread is fetching it.
        struct Slot {
            shared_ptr<const CacheEntry> entry;
            /// When a query last used the window, as a value of `clock`.
            size_t last_use = 0;
        };

        /// The most fetched windows the table holds.
        size_t capacity;
        /// The windows in the table, by window index.
        unordered_map<size_t, Slot> slots;
        /// The number of uses so far, which orders them for eviction.
        size_t clock = 0;
        /// Signalled when a claimed window is stored or released.
        std::condition_variable filled;
    };

    /// Return the window's reads, from the cache or fetched now.
    ///
    /// Sets `was_fetched` if this call did the fetch. The entry stays valid while the caller holds
    /// it, even if the cache drops it meanwhile.
    ///
    /// Unless `counted` is false, this tallies the window's read starts and counts its off-panel
    /// candidates, if that has not been done. A wide site's fetch passes false, which leaves the
    /// read starts of its windows untallied and their candidates uncounted until another query
    /// uses them.
    shared_ptr<const CacheEntry> get_window(size_t window, bool& was_fetched,
                                            bool counted = true) const;

    /// Fetch a window this thread claimed, releasing the claim if the fetch throws.
    shared_ptr<CacheEntry> load_claimed_window(size_t window) const;

    /// Return whether the window's read starts are tallied and, with off-panel detection, its
    /// candidates counted.
    ///
    /// Call holding `cache_mutex`.
    bool summarized(size_t window) const;

    /// Hand the entry's reads that touch the ranges to the caller, in the order they were fetched.
    ///
    /// Reads are found through the entry's node index.
    void deliver(const CacheEntry& entry,
                 const vector<pair<nid_t, nid_t>>& ranges,
                 const function<void(const SiteRead&)>& iteratee) const;

    /// Hand a wide site's reads to the caller, from a fetch of its own.
    ///
    /// The reads come in file order, from the site's windows if there are few of them, or else
    /// from the backend by the site's ranges. This fills the innermost hold on this thread, if it
    /// is unfilled, and counts the site's nodes that no fetch has counted.
    void deliver_wide(const vector<pair<nid_t, nid_t>>& ranges, nid_t min_id, nid_t max_id,
                      const function<void(const SiteRead&)>& iteratee) const;

    /// Return which window a node ID falls in.
    size_t window_of(nid_t id) const;

    /// Fetch a whole window from the backend and index it.
    CacheEntry load_window(size_t window) const;

    /// Find the windows holding the merged ranges' nodes, ascending, and return whether a query
    /// over them can be answered from them.
    ///
    /// That needs at most `WIDE_QUERY_MAX_WINDOWS` windows, and a backend that keys its reads.
    bool few_windows(const vector<pair<nid_t, nid_t>>& merged, vector<size_t>& windows) const;

    /// Visit the reads touching the merged ranges from the windows holding their nodes, as a fetch
    /// of the ranges from the backend would deliver them.
    ///
    /// The windows are fetched whole and cached like any other, but their read starts are left
    /// untallied and their candidates uncounted until another query uses them. The reads come in
    /// file order, each once. A read with the name and start of an earlier one is dropped and
    /// counted in `dropped`.
    ///
    /// @return false, having visited nothing, if one of the windows' own fetches dropped a read.
    /// That window can then lack a read that the fetch by ranges delivers.
    bool for_each_window_read(const vector<pair<nid_t, nid_t>>& merged,
                              const vector<size_t>& windows,
                              const function<void(const Alignment&)>& iteratee,
                              size_t& dropped) const;

    /// Tally the read starts of a fetched window, sorted by node, then mapping quality.
    ///
    /// A read is tallied under the window holding its first node. A window's fetch also returns
    /// reads that begin in other windows, and those are left for their own windows.
    vector<ReadStarts> tally_starts(const CacheEntry& entry) const;

    /// Return the window's read-start tallies, fetching the window if it was never tallied.
    ///
    /// The tallies are kept for the whole run and never changed, so the reference stays valid.
    const vector<ReadStarts>& window_starts(size_t window) const;

    /// Count the off-panel candidates on the window's own nodes, in its reads.
    ///
    /// Every read on one of the window's nodes is among its reads.
    vector<EditCandidate> count_window_edits(const CacheEntry& entry) const;

    /// Return the candidates of the window, fetching it if it was never counted.
    const vector<EditCandidate>& window_edits(size_t window) const;

    /// Answer the query from the innermost of this thread's filled holds that can answer it (see
    /// `hold_reads`), and return whether there was one.
    ///
    /// `wide` says whether the query is too wide for one window.
    bool deliver_held(const vector<pair<nid_t, nid_t>>& ranges, bool wide,
                      const function<void(const SiteRead&)>& iteratee) const;

    /// Return, as merged ranges, the nodes in the merged ranges that are on a candidate `bar`
    /// admits, among those counted so far.
    ///
    /// Call holding `cache_mutex`.
    vector<pair<nid_t, nid_t>> candidate_nodes(const vector<pair<nid_t, nid_t>>& merged,
                                               const EditCallBar& bar) const;

    /// Return, as merged ranges, the nodes in the merged ranges that no fetch has counted.
    ///
    /// Call holding `cache_mutex`.
    vector<pair<nid_t, nid_t>> uncounted(const vector<pair<nid_t, nid_t>>& merged) const;

    /// Record the candidates a wide site's fetch counted on the nodes `counted_nodes`.
    void record_span_edits(vector<pair<nid_t, nid_t>> counted_nodes,
                           const vector<EditCandidate>& counted) const;

    /// The rule for which fetched reads are kept.
    SiteReadFilter filter;

    /// How many node IDs each window holds.
    size_t window_size;

    /// The windows fetched and kept.
    mutable WindowCache cache;

    /// The tally of the fetches and queries, which `fetch_stats` reports.
    mutable FetchTally<atomic<size_t>> counters;

    /// Read-start tallies by window, added when a window is first tallied and kept for the whole
    /// run.
    mutable unordered_map<size_t, vector<ReadStarts>> starts;

    /// The graph the reads are counted on, or null when off-panel detection is off.
    const HandleGraph* edit_graph = nullptr;
    /// How the reads are counted.
    EditCountParams edit_params;
    /// The off-panel candidates by window, added when a window is first counted and kept for the
    /// whole run.
    mutable unordered_map<size_t, vector<EditCandidate>> edits;
    /// The nodes counted by wide sites' fetches, as merged ranges.
    mutable vector<pair<nid_t, nid_t>> span_counted;
    /// The candidates on `span_counted`, sorted.
    mutable vector<EditCandidate> span_edits;

    /// Guards `cache`, `starts`, `edits`, `span_counted` and `span_edits`.
    ///
    /// Fetches run without it.
    mutable std::mutex cache_mutex;

    /// Called with each window fetched whole and cached, or empty. See `set_window_observer`.
    mutable WindowObserver window_observer;
};

/**
 * A locker for each thread, holding the resources a backend gives each thread, such as an open
 * file that seeks.
 *
 * A thread gets its own `State` on its first call to `mine`, and keeps it for the life of the
 * lockers. Lockers are keyed by system thread, not OpenMP thread number. Threads in different
 * nested OpenMP teams can share a thread number, but each still needs a locker of its own.
 */
template<typename State>
class PerThreadStates {
public:

    /// Return the calling thread's state, made at the thread's first call.
    ///
    /// The reference stays valid until the lockers are destroyed, while other threads add theirs.
    State& mine() {
        std::scoped_lock guard(mutex);
        unique_ptr<State>& state = by_thread[std::this_thread::get_id()];
        if (!state) {
            state = make_unique<State>();
        }
        return *state;
    }

    /// Visit every thread's state.
    ///
    /// Call only when no thread is using its state, as when tearing down.
    template<typename Visit>
    void for_each(const Visit& visit) const {
        for (const auto& entry : by_thread) {
            visit(*entry.second);
        }
    }

private:

    /// Guards `by_thread`.
    std::mutex mutex;
    /// Each thread's state, by thread.
    ///
    /// The states are held by pointer, so adding a thread never moves one another thread is using.
    unordered_map<std::thread::id, unique_ptr<State>> by_thread;
};

}

#endif
