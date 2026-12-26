#ifndef VG_OPEN_READ_SOURCE_HPP_INCLUDED
#define VG_OPEN_READ_SOURCE_HPP_INCLUDED

/** \file open_read_source.hpp
 *
 * Opens the read source that the read options ask for, with its default window size, and logs
 * what a windowed source fetched.
 */

#include <memory>
#include <string>

#include "windowed_read_source.hpp"
#include "../src/log.hpp"

namespace vg {

using namespace std;

/// The reads given to the read-likelihood genotyper, and how to fetch them. A file name is empty
/// when the file was not given.
struct ReadInputOptions {
    /// Reads in GAM (--gam).
    string gam;
    /// The index of the GAM (--gam-index).
    string gam_index;
    /// Reads in GAF (--gaf-reads).
    string gaf;
    /// The tabix index of the sorted GAF (--gaf-index).
    string gaf_index;
    /// A GAF-Base database of reads (--gaf-base).
    string gaf_base;
    /// The gaf-base program, which answers GAF-Base queries (--gaf-base-binary).
    string gaf_base_binary = "gaf-base";
    /// Extra arguments for each gaf-base process, such as the sizes of its caches, separated by
    /// spaces (--gaf-base-args).
    string gaf_base_args;
    /// Whether gaf-base opens the database with SQLite's file locking (--gaf-base-locking).
    bool gaf_base_locking = false;
    /// The directory to keep each gaf-base process's stderr in, or empty
    /// (--gaf-base-progress-dir).
    string gaf_base_progress_dir;
    /// The file to log the gaf-base queries to, or empty (--gaf-base-query-log).
    string gaf_base_query_log;
    /// The width, in node IDs, of the windows that reads are fetched by (--read-window), or 0 for
    /// the default of the read source.
    size_t window_size = 0;

    /// Get the name of the file the reads come from.
    const string& reads_file() const {
        if (!gaf_base.empty()) {
            return gaf_base;
        }
        if (!gaf.empty()) {
            return gaf;
        }
        return gam;
    }
};

/// Return the default --read-window of the read source that `reads` selects, or 0 for a source
/// that loads every read at once.
size_t default_read_window(const ReadInputOptions& reads);

/**
 * Open the read source that `reads` selects.
 *
 * GAF-Base, an indexed GAF and an indexed GAM fetch reads as the sites need them, in windows of
 * `reads.window_size` node IDs. Otherwise every read is loaded into memory now. A source that
 * cannot be set up is a user error, which exits.
 */
unique_ptr<SiteReadSource> open_site_read_source(const PathHandleGraph& graph,
                                                 const ReadInputOptions& reads,
                                                 const SiteReadFilter& read_filter,
                                                 bool show_progress, const Logger& logger);

/// Log how the fetches and the cache of a windowed read source performed.
void log_windowed_read_source_stats(const Logger& logger,
                                    const WindowedSiteReadSource& windowed, bool off_panel);

}

#endif
