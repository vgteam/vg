#ifndef VG_SITE_READ_SOURCE_HPP_INCLUDED
#define VG_SITE_READ_SOURCE_HPP_INCLUDED

/** \file site_read_source.hpp
 *
 * Sources of read alignments by graph locality: given the node IDs of a site, deliver the reads
 * aligned to them. The read-likelihood genotyper uses these to score each read at each site.
 */

#include <cstdint>
#include <functional>
#include <unordered_set>
#include <utility>
#include <vector>

#include <vg/vg.pb.h>

#include "off_panel.hpp"
#include "../src/handle.hpp"
#include "../src/log.hpp"

namespace vg {

using namespace std;

/// Return `ids` as runs of consecutive IDs, in ascending order: the ranges a read query takes.
vector<pair<nid_t, nid_t>> id_ranges(const unordered_set<nid_t>& ids);

/**
 * The rule for which reads count as evidence.
 *
 * Base qualities filter nothing, since the scoring weighs each base by its own quality.
 */
struct SiteReadFilter {
    /// Drop reads with mapping quality below this.
    int min_mapq = 0;
};

/**
 * A read handed to a site query, with an index of its mappings on the queried nodes.
 *
 * With the index, the work of scoring a read at a site grows with the read's overlap with the
 * site rather than with the read's length, which matters for long reads. A source that does not
 * index leaves `mappings` and `read_offsets` null, and consumers then walk the alignment.
 */
struct SiteRead {
    /// The alignment itself. Valid only for the duration of the callback.
    const Alignment* aln = nullptr;

    /// Ascending indices of the mappings whose node lies in the queried ranges, or null if this
    /// source does not index.
    const uint32_t* mappings = nullptr;
    /// How many indices `mappings` holds.
    size_t mapping_count = 0;

    /// How many read bases come before each mapping, by mapping index, or null if this source
    /// does not index.
    ///
    /// It has one more entry than the path has mappings, so the end of the last mapping can be
    /// read too.
    const uint32_t* read_offsets = nullptr;

    /// Whether the index is present.
    ///
    /// Sources supply both halves of the index or neither, so consumers have one condition to
    /// branch on.
    bool indexed() const { return mappings != nullptr && read_offsets != nullptr; }
};

/**
 * Random-access source of read alignments by graph locality.
 *
 * Implementations must be safe for concurrent read access: GraphCaller visits snarls on several
 * threads at once, so several threads ask for reads at different sites at the same time. Any
 * loading or index building must happen up front, before calling begins.
 *
 * Reads are handed to a callback rather than returned in a vector. Then a backend holding reads in
 * memory need not copy every read for every site, and a backend that decodes reads on demand can
 * hand out a transient reference. Sites are visited many times over a run, so this is the hot path.
 */
class SiteReadSource {
public:
    virtual ~SiteReadSource() = default;

    /// Visit every read with at least one mapping onto a node in any of the given inclusive node ID
    /// ranges.
    ///
    /// Each read is visited at most once, even if it touches several of the ranges. Must be safe
    /// to call concurrently.
    virtual void for_each_read(const vector<pair<nid_t, nid_t>>& ranges,
                               const function<void(const SiteRead&)>& iteratee) const = 0;

    /// Visit every read touching the ranges, as `for_each_read` does, while adding nothing to the
    /// source's tallies of read starts or to its off-panel candidates. Read holds are not used.
    ///
    /// A query made after the sites are genotyped uses this, so that the off-panel candidates
    /// reported are the ones the sites were genotyped with. The default calls `for_each_read`,
    /// which suits a source that counts nothing as it fetches. Must be safe to call concurrently.
    ///
    /// @return Whether the fetch left out a read for having the name and start of an earlier
    /// one, so that a fetch of fewer nodes could deliver a read this one did not. The default
    /// says no.
    virtual bool for_each_read_uncounted(const vector<pair<nid_t, nid_t>>& ranges,
                                         const function<void(const SiteRead&)>& iteratee) const {
        for_each_read(ranges, iteratee);
        return false;
    }

    /// Visit every read touching the ranges, as `for_each_read_uncounted` does, fetching those
    /// reads alone and caching nothing. This suits a few scattered queries, for each of which
    /// fetching a whole window would be wasted. The default calls `for_each_read_uncounted`.
    virtual bool for_each_read_uncached(const vector<pair<nid_t, nid_t>>& ranges,
                                        const function<void(const SiteRead&)>& iteratee) const {
        return for_each_read_uncounted(ranges, iteratee);
    }

    /// Call `iteratee` with each read touching the given ranges that the filter drops for its
    /// mapping quality alone, each with a distinct name and start, without caching or counting
    /// them. A source that drops such reads as it loads them has none to give. Must be safe to
    /// call concurrently.
    virtual void for_each_read_below_floor(const vector<pair<nid_t, nid_t>>& /*ranges*/,
                                           const function<void(const SiteRead&)>& /*iteratee*/) const {
    }

    /// Call `iteratee` with each secondary record (a GAF record with `tp:A:S`) touching the given
    /// ranges, without caching or counting them.
    ///
    /// Every other fetch leaves secondary records out. The assembly proposer uses them to find
    /// units that share reads. This base version gives none. Must be safe to call concurrently.
    virtual void for_each_secondary(const vector<pair<nid_t, nid_t>>& /*ranges*/,
                                    const function<void(const Alignment&)>& /*iteratee*/) const {
        // A source that does not keep secondary records has none to give.
    }

    /// Visits the reads of one window that touch the given ranges, each once, as `for_each_read`
    /// would.
    using WindowReads = function<void(const vector<pair<nid_t, nid_t>>& ranges,
                                      const function<void(const SiteRead&)>& iteratee)>;
    /// Called with each window of node IDs that a source fetches whole: the window's first and
    /// last node IDs, and its reads.
    using WindowObserver = function<void(nid_t first, nid_t last, const WindowReads& reads)>;

    /**
     * From now on, call `observer` with each window this source fetches whole, once the window is
     * cached, on the thread that fetched it. An empty `observer` turns this off.
     *
     * Several threads can call `observer` at once. A window the cache dropped is passed again when
     * it is fetched again, so `observer` must pass over windows it has seen. The reads it visits
     * add nothing to the read-start tallies or the off-panel candidates. Not safe to call while
     * reads are being fetched.
     *
     * A source that does not fetch reads by window calls nothing, which is the default.
     */
    virtual void set_window_observer(WindowObserver /*observer*/) const {
        // Nothing to do
    }

    /// Visit the alignment of every read touching the ranges, once each.
    ///
    /// This is named differently rather than overloaded, since a lambda converts to either
    /// `function` type.
    void for_each_alignment(const vector<pair<nid_t, nid_t>>& ranges,
                            const function<void(const Alignment&)>& iteratee) const {
        for_each_read(ranges, [&](const SiteRead& read) { iteratee(*read.aln); });
    }

    /// Visit the reads whose first mapping is onto one of the nodes, in groups.
    ///
    /// `nodes` must be sorted and free of duplicates. Each group shares a mapping quality, and
    /// comes as its number of reads and their total sequence length. Neither the grouping nor the
    /// order is fixed, so a caller can only add the groups up.
    ///
    /// The default fetches the reads touching the nodes and keeps those that begin on one.
    virtual void for_each_read_start(
        const vector<nid_t>& nodes,
        const function<void(int32_t mapq, size_t reads, size_t bases)>& iteratee) const;

    /// Return how many reads this source holds or can see, for logging.
    ///
    /// May be 0 if the backend cannot cheaply say.
    virtual size_t get_read_count() const = 0;

    /// Turn on off-panel detection, counting the reads' substitutions and indels on `graph`.
    ///
    /// Each read is counted once, while it is in memory. `graph` must outlive this. Call before
    /// any query.
    virtual void count_edits(const HandleGraph* graph, const EditCountParams& params) {
        // A source that cannot count edits finds no candidates.
    }

    /// Visit the off-panel candidates on `nodes`, in order.
    ///
    /// `nodes` must be sorted and free of duplicates. A node's candidates come from all the reads
    /// on it: reads not yet counted are fetched and counted first. Nothing is visited unless
    /// `count_edits` was called.
    virtual void for_each_edit_candidate(
        const vector<nid_t>& nodes, const function<void(const EditCandidate&)>& iteratee) const {
        // A source that cannot count edits has no candidates to visit.
    }

    /// Return whether a site query on node `a` also fetches the reads on node `b`.
    ///
    /// The default says yes, which is right where every read is in memory.
    virtual bool fetched_together(nid_t a, nid_t b) const { return true; }

    /// Return every off-panel candidate counted so far, sorted.
    virtual vector<EditCandidate> counted_edit_candidates() const { return {}; }

    /// Start holding reads on this thread for the sites of a subtree, until the matching
    /// `release_reads`.
    ///
    /// Holds nest, and are released innermost first. Within the innermost hold, the first fetch on
    /// this thread for a site too wide for one cached window keeps reads for the sites below it.
    /// Later queries on this thread are answered from the kept reads, with no fetch, when those
    /// include every read on the queried nodes. Read-start queries are answered from them the
    /// same way. With off-panel detection, the hold keeps at least the reads on the nodes of the
    /// candidates `bar` admits, since those nodes become edit sites that are queried later.
    ///
    /// The default holds nothing.
    virtual void hold_reads(const EditCallBar& bar) const {
        // A source that keeps every read in memory has nothing to hold.
    }

    /// End the innermost hold on this thread, dropping its reads.
    virtual void release_reads() const {
        // A source that holds nothing has nothing to release.
    }

    /// Return whether the source fetches reads as they are asked for, by windows of node IDs, so
    /// that sites are best called in node-ID order (see `WindowedSiteReadSource`). A source that
    /// does not has every read in memory.
    virtual bool fetches_by_window() const { return false; }

    /// Return whether the reads on the node have been examined. A source with every read in memory
    /// examines them all.
    virtual bool examined(nid_t /*id*/) const { return true; }

    /**
     * Free what the source keeps only to fetch reads, once no more are needed for a while. A later
     * fetch still works. Must not run while a thread fetches.
     *
     * @param logger Where to log what was freed, or null to log nothing.
     */
    virtual void finish_fetching(const Logger* /*logger*/) {
        // A source with every read in memory keeps nothing for fetching.
    }

    /// Log how the fetches and the cache performed, if the source has any, with the counts of
    /// off-panel detection where `off_panel`.
    virtual void log_stats(const Logger& /*logger*/, bool /*off_panel*/) const {
        // A source with every read in memory fetches nothing.
    }

};

}

#endif
