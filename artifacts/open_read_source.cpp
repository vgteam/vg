#include "open_read_source.hpp"
#include "windowed_read_source_internal.hpp"
#include "gaf_base_read_source.hpp"
#include "in_memory_read_source.hpp"
#include "indexed_gam_read_source.hpp"
#include "tabix_gaf_read_source.hpp"
#include "../src/utility.hpp"

#include <algorithm>
#include <exception>
#include <memory>
#include <ostream>
#include <sstream>
#include <string>
#include <vector>

namespace vg {

using namespace std;

// The default --read-window, in node IDs, of each read source that fetches reads by node-ID
// window. The window size changes the order in which a site sees its reads, and so the last
// digits of likelihoods summed over them.

/// A GAM index query is a seek in an open file, so its window is narrow, to avoid fetching reads
/// that no site needs.
const size_t DEFAULT_GAM_INDEX_WINDOW = 256;
/// A GAF-Base query decodes whole blocks of alignments in a gaf-base process, so its window is
/// wide, to serve many sites per query. It is also much wider than the node-ID span of a long read,
/// so that few reads cross a window boundary and are fetched twice.
const size_t DEFAULT_GAF_BASE_WINDOW = 16384;
/// An indexed GAF query is a seek, but its window is as wide as that of GAF-Base, so that the two
/// fetch the same windows, and few long reads cross a window boundary and are decoded twice.
const size_t DEFAULT_GAF_INDEX_WINDOW = 16384;

size_t default_read_window(const ReadInputOptions& reads) {
    if (!reads.gaf_base.empty()) {
        return DEFAULT_GAF_BASE_WINDOW;
    }
    if (!reads.gaf_index.empty()) {
        return DEFAULT_GAF_INDEX_WINDOW;
    }
    if (!reads.gam_index.empty()) {
        return DEFAULT_GAM_INDEX_WINDOW;
    }
    return 0;
}

unique_ptr<SiteReadSource> open_site_read_source(const PathHandleGraph& graph,
                                                 const ReadInputOptions& reads,
                                                 const SiteReadFilter& read_filter,
                                                 bool show_progress, const Logger& logger) {
    // Each windowed source caches whole windows of reads, in one cache that all threads share. A
    // larger cache fetches fewer windows again, but holds more reads in memory. A GAF-Base source
    // keeps four windows per thread until one per thread is measured with it; each window it
    // fetches again costs a query to the thread's gaf-base process. An indexed GAM source also
    // keeps four, since its windows are narrow and hold few reads.
    const size_t threads = (size_t)vg::get_thread_count();
    const size_t cached_windows = 4 * threads;
    if (!reads.gaf_base.empty()) {
        vector<string> batch_arguments;
        istringstream words(reads.gaf_base_args);
        for (string word; words >> word;) {
            batch_arguments.push_back(word);
        }
        unique_ptr<GafBaseSiteReadSource> gaf_base_source;
        // Check the setup now, so that a missing binary or unreadable database is reported as a
        // user error rather than as a crash.
        try {
            gaf_base_source = make_unique<GafBaseSiteReadSource>(graph, reads.gaf_base, read_filter,
                                                                 reads.window_size, cached_windows,
                                                                 reads.gaf_base_binary,
                                                                 batch_arguments,
                                                                 reads.gaf_base_locking,
                                                                 reads.gaf_base_progress_dir,
                                                                 reads.gaf_base_query_log);
            gaf_base_source->check_setup();
        } catch (const std::exception& e) {
            logger.error() << e.what() << endl;
        }
        if (show_progress) {
            string extra;
            for (const string& argument : batch_arguments) {
                extra += " " + argument;
            }
            logger.info() << "Using GAF-Base " << reads.gaf_base << " via '"
                          << reads.gaf_base_binary << " batch" << extra << "', one process per thread"
                          << endl;
            logger.info() << "GAF-Base: database opened by gaf-base "
                          << (gaf_base_source->immutable_database()
                              ? "as a SQLite immutable URI, without file locking"
                              : "as a plain path, with SQLite file locking (--gaf-base-locking)")
                          << endl;
        }
        return gaf_base_source;
    }
    if (!reads.gaf_index.empty()) {
        // The top-level sites are called in batches, one per window (see `SiteScheduler`), so each
        // thread works through one window at a time. An indexed GAF source therefore keeps one
        // window per thread. It keeps at least as many windows as one wide site's reads can come
        // from, so that one wide site's windows fit in the cache.
        const size_t gaf_cached_windows = std::max(threads, WIDE_QUERY_MAX_WINDOWS);
        unique_ptr<SiteReadSource> source;
        try {
            source = make_unique<TabixGafSiteReadSource>(graph, reads.gaf, reads.gaf_index,
                                                         read_filter, reads.window_size,
                                                         gaf_cached_windows);
        } catch (const std::exception& e) {
            logger.error() << e.what() << endl;
        }
        if (show_progress) {
            logger.info() << "Using indexed GAF " << reads.gaf
                          << " with index " << reads.gaf_index << endl;
        }
        return source;
    }
    if (!reads.gam_index.empty()) {
        auto source = make_unique<IndexedGamSiteReadSource>(reads.gam, reads.gam_index, read_filter,
                                                            reads.window_size, cached_windows);
        if (show_progress) {
            logger.info() << "Using indexed GAM " << reads.gam
                          << " with index " << reads.gam_index << endl;
        }
        return source;
    }
    auto in_memory_source = make_unique<InMemorySiteReadSource>();
    if (!reads.gam.empty()) {
        in_memory_source->load_gam(reads.gam, read_filter);
    } else {
        in_memory_source->load_gaf(graph, reads.gaf, read_filter);
    }
    if (show_progress) {
        logger.info() << "Loaded " << in_memory_source->get_read_count()
                      << " reads (" << in_memory_source->get_filtered_count()
                      << " filtered out)" << endl;
    }
    return in_memory_source;
}

void log_windowed_read_source_stats(const Logger& logger,
                                    const WindowedSiteReadSource& windowed, bool off_panel) {
    const WindowedSiteReadSource::FetchStats stats = windowed.fetch_stats();
    const size_t hits = stats.cache_hits;
    const size_t misses = stats.cache_misses;
    const size_t total = hits + misses;
    const auto* gaf_base = dynamic_cast<const GafBaseSiteReadSource*>(&windowed);
    const auto* tabix_gaf = dynamic_cast<const TabixGafSiteReadSource*>(&windowed);
    const char* label = "Indexed GAM: ";
    if (gaf_base != nullptr) {
        label = "GAF-Base: ";
    } else if (tabix_gaf != nullptr) {
        label = "Indexed GAF: ";
    }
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
    if (gaf_base != nullptr) {
        auto totals = gaf_base->get_query_totals();
        logger.info() << "GAF-Base: " << totals.processes << " gaf-base processes answered "
                      << totals.queries << " queries; " << gaf_base->get_skipped_count()
                      << " records lay between a fetch's ranges without touching its nodes; "
                      << gaf_base->get_duplicate_count() << " duplicate reads dropped" << endl;
        // Where the time went. The processes' CPU and memory are known once they have stopped.
        constexpr double GIB = 1024.0 * 1024.0 * 1024.0;
        logger.info() << "GAF-Base: threads waited " << totals.wait_s / 3600 << " h for answers and "
                      << "spent " << totals.parse_s / 3600 << " h parsing their "
                      << totals.gaf_bytes / 1e9 << " GB of GAF; the processes used "
                      << totals.child_user_s / 3600 << " h of CPU in their own code and "
                      << totals.child_system_s / 3600 << " h in the kernel, and at most "
                      << totals.child_max_rss / GIB << " GiB of memory each ("
                      << totals.child_rss_sum / GIB << " GiB added up)" << endl;
    }
    if (tabix_gaf != nullptr) {
        logger.info() << "Indexed GAF: " << tabix_gaf->get_query_count() << " index lookups; "
                      << tabix_gaf->get_skipped_count() << " records overlapped a fetch's node "
                      << "interval without touching its nodes; "
                      << tabix_gaf->get_duplicate_count() << " duplicate reads dropped" << endl;
        logger.info() << "Indexed GAF: of those records, " << tabix_gaf->get_unparsed_count()
                      << " were dropped from their path text without being parsed; threads spent "
                      << tabix_gaf->get_read_seconds() / 3600 << " h reading "
                      << tabix_gaf->get_gaf_bytes() / 1e9 << " GB of GAF through the index and "
                      << tabix_gaf->get_parse_seconds() / 3600 << " h parsing it" << endl;
    }
}

}
