#ifndef VG_TABIX_GAF_READ_SOURCE_HPP_INCLUDED
#define VG_TABIX_GAF_READ_SOURCE_HPP_INCLUDED

/** \file tabix_gaf_read_source.hpp
 *
 * The windowed read source over a bgzipped GAF file, sorted by node ID, and its tabix index.
 */

#include <atomic>
#include <cstdint>
#include <functional>
#include <string>
#include <utility>
#include <vector>

#include <htslib/hts.h>
#include <htslib/tbx.h>

#include "windowed_read_source.hpp"

namespace vg {

using namespace std;

struct GafRecordScan;
struct GatheredGafRecord;

/**
 * Reads fetched on demand from a bgzipped GAF sorted by node ID, through its tabix index.
 *
 * The index comes from `tabix -p gaf`, which indexes each record by the smallest and largest node
 * ID on its path. The reads are read in vg's own threads. A query seeks to the compressed blocks
 * holding the records whose node interval overlaps it, so only those blocks are decompressed and
 * only those records parsed. A whole window costs one index lookup, and a read is decoded only for
 * the windows it touches. Reads come back in file order, as GAF-Base returns them from a database
 * built from the same sorted GAF.
 */
class TabixGafSiteReadSource : public WindowedSiteReadSource {
public:

    /// Make a source over a sorted, bgzipped GAF and its tabix index.
    ///
    /// graph must outlive this, and must be the graph the alignments were made against. It
    /// supplies the node sequences that turn GAF back into Alignments. index_filename is the
    /// `.tbi` or `.csi` beside gaf_filename. window_size is in node IDs, and cache_entries is how
    /// many windows the cache shared by all threads holds.
    TabixGafSiteReadSource(const HandleGraph& graph,
                           const string& gaf_filename,
                           const string& index_filename,
                           const SiteReadFilter& filter = SiteReadFilter(),
                           size_t window_size = 16384,
                           size_t cache_entries = 2);

    ~TabixGafSiteReadSource() override;

    /// Close every thread's handle on the GAF, freeing the decompressed blocks it keeps.
    ///
    /// Each handle keeps up to `BLOCK_CACHE_BYTES` of blocks, so call this once no more reads are
    /// needed for a while. A thread's next fetch opens its handle again. Must not run while a
    /// thread fetches.
    void close_handles();

    /// Close the handles as well, since each keeps blocks it decompressed.
    void finish_fetching(const Logger* logger) override;
    void log_stats(const Logger& logger, bool off_panel) const override;
    const char* backend_name() const override { return "Indexed GAF"; }

    /// Return how many index lookups were made.
    ///
    /// A fetch makes one per group of nearby node IDs it asks for.
    size_t get_query_count() const { return queries.load(); }

    /// Return how many records were dropped because their path visits none of a fetch's nodes.
    ///
    /// The index returns such a record when its node interval overlaps the fetch's ranges. Most
    /// of them are dropped before being parsed (see get_unparsed_count).
    size_t get_skipped_count() const { return skipped.load(); }

    /// Return how many reads a fetch returned more than once and dropped.
    ///
    /// Reads are identified by name and start.
    size_t get_duplicate_count() const { return duplicates_dropped.load(); }

    /// Return how many of the skipped records were dropped from their path text alone, before
    /// being parsed.
    size_t get_unparsed_count() const { return unparsed.load(); }

    /// Return the time all threads spent reading records through the index, seeking and
    /// decompressing.
    double get_read_seconds() const { return read_us.load() / 1e6; }
    /// Return the time all threads spent parsing records into Alignments.
    double get_parse_seconds() const { return parse_us.load() / 1e6; }
    /// Return the bytes of GAF read.
    size_t get_gaf_bytes() const { return gaf_bytes.load(); }

protected:

    void fetch_span(const vector<pair<nid_t, nid_t>>& ranges,
                    const function<void(Alignment&)>& iteratee) const override;

    /// Visit every read with a mapping onto a node in any of the inclusive ranges, having applied
    /// the filter, keyed by its record's virtual file offset after it was read.
    ///
    /// That offset is the same whichever lookup reads the record, and increases in file order.
    size_t fetch_span_keyed(const vector<pair<nid_t, nid_t>>& ranges,
                            const function<void(Alignment&, uint64_t)>& iteratee) const override;
    bool has_record_keys() const override { return true; }

private:

    /// One thread's handle on the GAF.
    ///
    /// A handle seeks, so it cannot be shared. The index can.
    struct ThreadState {
        htsFile* file = nullptr;
    };

    /// The most bytes of decompressed blocks each thread's handle keeps: 16 MiB for each
    /// thread, so 1 GiB with 64 threads. Keeping blocks saves decompressing them again where
    /// fetches overlap: with 64 MiB for each thread, about 68 CPU seconds of a chr20 call with
    /// 6 threads, --read-consensus and flat records. With 16 MiB, a whole-genome call with 64
    /// threads holds 2.5 to 6.6 GiB less in the steps where every thread fetches reads, in the
    /// same time, and a chr20 call with 32 threads 1.3 to 2.0 GiB less, taking 2% longer.
    static constexpr int BLOCK_CACHE_BYTES = 16 << 20;

    /// Return this thread's state, opening its handle if it has none.
    ThreadState& thread_state() const;

    /// Read the records the index returns for one run of node IDs, handing each to `visit` with
    /// the file offset the reader reached after it.
    ///
    /// `scan` notes, for each record, whether it may touch the fetch's ranges. Adds the time spent
    /// reading to `read_time_us`. Throws if the index cannot be queried or the file cannot be read.
    void for_each_record_in_run(htsFile* file, const pair<nid_t, nid_t>& run, GafRecordScan& scan,
                                kstring_t& line, uint64_t& read_time_us,
                                const function<void(const kstring_t&, uint64_t)>& visit,
                                bool count_query = true) const;

    /// Read the records the index returns for each of `pieces`, the pieces of a fetch's runs in
    /// order, on the threads, each piece through a handle of its own, as many pieces at once as
    /// there are threads. Hand each record to `visit` on this thread, piece by piece in order, with
    /// its text where it may touch `merged`, the fetch's ranges, whether it may, and the file
    /// offset the reader reached after it. Only the records of the pieces read at once are held.
    ///
    /// Adds the time spent reading to `read_time_us`, and the bytes read to `bytes`. Throws if a
    /// piece cannot be read. Must be called outside any parallel region.
    void read_pieces(const vector<pair<nid_t, nid_t>>& pieces,
                     const vector<pair<nid_t, nid_t>>& merged,
                     const function<void(const string&, bool, uint64_t)>& visit,
                     uint64_t& read_time_us, size_t& bytes) const;

    const HandleGraph& graph;
    string gaf_filename;
    tbx_t* index = nullptr;

    /// Each thread's state.
    mutable PerThreadStates<ThreadState> threads;
    /// The counts and times the getters report.
    mutable atomic<size_t> queries{0};
    mutable atomic<size_t> skipped{0};
    mutable atomic<size_t> unparsed{0};
    mutable atomic<size_t> duplicates_dropped{0};
    mutable atomic<uint64_t> read_us{0};
    mutable atomic<uint64_t> parse_us{0};
    mutable atomic<size_t> gaf_bytes{0};
};

}

#endif
