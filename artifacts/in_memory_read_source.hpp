#ifndef VG_IN_MEMORY_READ_SOURCE_HPP_INCLUDED
#define VG_IN_MEMORY_READ_SOURCE_HPP_INCLUDED

/** \file in_memory_read_source.hpp
 *
 * The read source that loads every read of a GAM or GAF file up front, and indexes the reads by
 * node ID.
 */

#include <functional>
#include <mutex>
#include <string>
#include <unordered_map>
#include <utility>
#include <vector>

#include "site_read_source.hpp"

namespace vg {

using namespace std;

/**
 * Reads held in memory, indexed by the node IDs they touch.
 *
 * Built in one pass over a GAM or GAF, with no index file. All the reads are held in memory, so a
 * whole-genome read set at ordinary depth will not fit. get_read_count() is logged so that the
 * size is visible.
 */
class InMemorySiteReadSource : public SiteReadSource {
public:

    /// Which reads are eligible.
    using Filter = SiteReadFilter;

    InMemorySiteReadSource() = default;

    /// Stream a GAM, retaining the reads that pass the filter.
    void load_gam(const string& filename, const Filter& filter = Filter());

    /// Stream a GAF, retaining the reads that pass the filter.
    ///
    /// The graph turns GAF records into Alignments.
    void load_gaf(const HandleGraph& graph, const string& filename, const Filter& filter = Filter());

    /// Retain a single read if it passes the filter, as loading would.
    ///
    /// This lets a source be assembled without a file.
    void add(const Alignment& aln, const Filter& filter = Filter());

    /// Visit the reads touching the ranges, without an index of their mappings.
    ///
    /// This source keeps every read for the whole run, and an index would add several bytes per
    /// mapping to that.
    void for_each_read(const vector<pair<nid_t, nid_t>>& ranges,
                       const function<void(const SiteRead&)>& iteratee) const override;

    size_t get_read_count() const override;

    /// Return how many reads the filter rejected, for logging.
    size_t get_filtered_count() const;

    /// Turn on off-panel detection.
    ///
    /// Every read is in memory, so all of them are counted at once, at the first query.
    void count_edits(const HandleGraph* graph, const EditCountParams& params) override;
    void for_each_edit_candidate(const vector<nid_t>& nodes,
                                 const function<void(const EditCandidate&)>& iteratee) const override;
    vector<EditCandidate> counted_edit_candidates() const override;

private:

    /// Retain a read if it passes the filter, indexing it by every node it touches.
    ///
    /// Not safe to call concurrently.
    void add_read(const Alignment& aln, const Filter& filter);

    /// Return the off-panel candidates of all the reads, counting them at the first call.
    const vector<EditCandidate>& all_edits() const;
    /// The graph the reads are counted on, or null when off-panel detection is off.
    const HandleGraph* edit_graph = nullptr;
    /// How the reads are counted.
    EditCountParams edit_params;
    /// Set once `edits` is filled.
    mutable std::once_flag edits_counted;
    /// The off-panel candidates of all the reads.
    mutable vector<EditCandidate> edits;

    /// The reads themselves, owned here and referenced by index below.
    vector<Alignment> reads;

    /// The indices into `reads` of the reads touching each node, by node ID.
    ///
    /// A read appears under every node it touches, so a read spanning n nodes costs n entries.
    unordered_map<nid_t, vector<size_t>> reads_by_node;

    /// Reads rejected by the filter.
    size_t filtered_count = 0;
};

}

#endif
