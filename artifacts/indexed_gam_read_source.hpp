#ifndef VG_INDEXED_GAM_READ_SOURCE_HPP_INCLUDED
#define VG_INDEXED_GAM_READ_SOURCE_HPP_INCLUDED

/** \file indexed_gam_read_source.hpp
 *
 * The windowed read source over a sorted GAM file and its .gai index.
 */

#include <fstream>
#include <functional>
#include <memory>
#include <string>
#include <utility>
#include <vector>

#include "windowed_read_source.hpp"
#include "../src/stream_index.hpp"

namespace vg {

using namespace std;

/**
 * Reads fetched on demand from a sorted GAM and its `.gai` index (`vg gamsort -i`), so memory is
 * bounded by what one window needs.
 *
 * Two properties of StreamIndex shape the implementation:
 *
 * * One cursor per thread. Concurrent `find()` calls are safe, but a cursor seeks, so it cannot
 *   be shared. Cursors are created per thread on first use, as `vg chunk` does.
 * * It over-fetches. The index points to the first group of reads that may touch a node, not to
 *   the reads themselves, so a query reads groups in file order until their smallest node ID
 *   passes the query's. The windows of the base class limit the cost.
 */
class IndexedGamSiteReadSource : public WindowedSiteReadSource {
public:

    /// Make a source over a GAM sorted by `vg gamsort -i`, and its index.
    ///
    /// window_size is in node IDs, and cache_entries is how many windows the cache shared by all
    /// threads holds.
    IndexedGamSiteReadSource(const string& gam_filename, const string& index_filename,
                             const SiteReadFilter& filter = SiteReadFilter(),
                             size_t window_size = 256,
                             size_t cache_entries = 2);

    const char* backend_name() const override { return "Indexed GAM"; }

protected:

    void fetch_span(const vector<pair<nid_t, nid_t>>& ranges,
                    const function<void(Alignment&)>& iteratee) const override;

private:

    /// One thread's open GAM and the index cursor reading it.
    struct ThreadState {
        unique_ptr<ifstream> stream;
        unique_ptr<GAMIndex::cursor_t> cursor;
    };

    /// Return this thread's state, opening its cursor on first use.
    ThreadState& thread_state() const;

    string gam_filename;
    unique_ptr<GAMIndex> index;

    /// Each thread's state.
    mutable PerThreadStates<ThreadState> threads;
};

}

#endif
