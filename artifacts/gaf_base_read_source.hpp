#ifndef VG_GAF_BASE_READ_SOURCE_HPP_INCLUDED
#define VG_GAF_BASE_READ_SOURCE_HPP_INCLUDED

/** \file gaf_base_read_source.hpp
 *
 * The windowed read source over a GAF-base database, which it queries through gaf-base child
 * processes.
 */

#include <atomic>
#include <cstdint>
#include <cstdio>
#include <functional>
#include <memory>
#include <mutex>
#include <string>
#include <utility>
#include <vector>

#include "windowed_read_source.hpp"

namespace vg {

using namespace std;

/**
 * Reads fetched on demand from a GAF-Base database, through `gaf-base batch` processes.
 *
 * <https://github.com/jltsiren/gbz-base> stores the alignments of a sorted GAF in SQLite, in blocks
 * of consecutive alignments. GAF-Base has no C API, and its file format may change behind a version
 * check, so we run its own binary rather than decode the format here. This needs `gaf-base` at run
 * time only when this source is used, and nothing at build time.
 *
 * `gaf-base batch` keeps the database open and answers one query after another. A query is a line
 * with the first and last node ID of a range. The answer is the GAF line of each alignment with a
 * node in the range, in database order, followed by an empty line. Each thread that fetches starts
 * a process at its first fetch and keeps it, so a fetch costs a query rather than a process start.
 * The GAF is parsed, filtered, windowed and cached like that of the other sources.
 *
 * vg asks gaf-base to tag each line with its position: the database row of its block (`ri`) and its
 * offset in the block (`ro`). The database keeps the order of the GAF it was built from, so this
 * position increases in file order and is the same whichever query returns the read. Keyed by it,
 * reads from several fetches can be put back in file order, once each.
 */
class GafBaseSiteReadSource : public WindowedSiteReadSource {
public:

    /// Make a source over a GAF-Base database.
    ///
    /// graph must outlive this, and must be the graph the alignments were made against. It
    /// supplies the node lengths and sequences that turn GAF back into Alignments, so the database
    /// can be reference-based. window_size is in node IDs, and cache_entries is how many windows
    /// the cache shared by all threads holds. binary is the gaf-base executable, as a path or a
    /// name to look up on PATH. batch_arguments go on each process's command line, such as the
    /// sizes of its caches. locking gives gaf-base the plain database path, so that SQLite locks the
    /// file. progress_dir is the directory each process's stderr is kept in, and query_log_path the
    /// file the queries are logged to; either is empty for none.
    GafBaseSiteReadSource(const HandleGraph& graph,
                          const string& gaf_base_filename,
                          const SiteReadFilter& filter = SiteReadFilter(),
                          size_t window_size = 16384,
                          size_t cache_entries = 2,
                          const string& binary = "gaf-base",
                          const vector<string>& batch_arguments = {},
                          bool locking = false,
                          const string& progress_dir = "",
                          const string& query_log_path = "");

    /// Stop the processes that are still running.
    ~GafBaseSiteReadSource() override;

    /// Run one query up front, to check that the binary runs and can read the database.
    ///
    /// A broken setup then fails immediately rather than on the first snarl in a worker thread.
    /// Throws with an actionable message on failure.
    void check_setup() const;

    /// Stop every thread's process, adding its CPU time and peak memory to the totals.
    ///
    /// Each process holds caches, so call this once no more reads are needed. A later fetch starts
    /// a new process. Must not run while a thread fetches.
    void stop_processes();

    /// Stop the processes as well, since they hold caches of their own.
    void finish_fetching(const Logger* logger) override;
    void log_stats(const Logger& logger, bool off_panel) const override;
    const char* backend_name() const override { return "GAF-Base"; }

    /// Return whether gaf-base is handed the database as a SQLite immutable URI (see `immutable`).
    bool immutable_database() const { return immutable; }

    /// Where the time of the queries went, summed over every query so far.
    struct QueryTotals {
        /// gaf-base processes started.
        size_t processes = 0;
        /// Queries answered, one per run of nearby node IDs fetched.
        size_t queries = 0;
        /// How long the calling threads waited for answers to arrive.
        double wait_s = 0;
        /// The time spent parsing the answers into Alignments.
        double parse_s = 0;
        /// The bytes of GAF in the answers.
        size_t gaf_bytes = 0;
        /// The CPU time the stopped processes spent in their own code.
        double child_user_s = 0;
        /// The CPU time the stopped processes spent in the kernel.
        double child_system_s = 0;
        /// The largest peak resident memory of one stopped process, in bytes.
        size_t child_max_rss = 0;
        /// The peak resident memories of the stopped processes, added up, in bytes.
        size_t child_rss_sum = 0;
    };

    /// Return where the time of the queries went so far.
    QueryTotals get_query_totals() const;

    /// Return how many records were dropped because their path visits none of a fetch's nodes.
    ///
    /// Nearby ranges of a fetch are asked for as one range, so the answer also holds the reads on
    /// the node IDs between them.
    size_t get_skipped_count() const { return skipped.load(); }

    /// Return how many reads a fetch returned more than once and dropped.
    ///
    /// Reads are identified by name and start, as in the other sources.
    size_t get_duplicate_count() const { return duplicates_dropped.load(); }

protected:

    void fetch_span(const vector<pair<nid_t, nid_t>>& ranges,
                    const function<void(Alignment&)>& iteratee) const override;

    /// Visit every read with a mapping onto a node in any of the inclusive ranges, having applied
    /// the filter, keyed by its position in the database.
    ///
    /// The position is the same whichever query returns the read, and increases in file order.
    size_t fetch_span_keyed(const vector<pair<nid_t, nid_t>>& ranges,
                            const function<void(Alignment&, uint64_t)>& iteratee) const override;
    bool has_record_keys() const override { return true; }

private:

    /// A running `gaf-base batch`, and the ends of the pipes vg talks to it through.
    struct Process {
        pid_t pid = 0;
        /// Which process this is, counting from 0 in the order they were started.
        size_t number = 0;
        /// Where queries are written: a socket that is the process's stdin.
        ///
        /// A socket rather than a pipe, so that writing to a process that has died is an error
        /// rather than a SIGPIPE, which would end vg without a word.
        int query_fd = -1;
        /// Where answers are read from: a pipe that is the process's stdout.
        int answer_fd = -1;
        /// The file the process's stderr goes to.
        string err_path;
        /// Whether `err_path` is kept when the process stops (see `progress_dir`).
        bool keep_err = false;
        /// Answer bytes read and not yet handed out, in `buffer[begin, end)`.
        vector<char> buffer;
        size_t begin = 0;
        size_t end = 0;
        /// How far from `begin` the buffer is known to hold no newline.
        size_t scanned = 0;
    };

    /// One thread's processes, started at the thread's first fetch.
    ///
    /// A fetch hands reads to its caller as they arrive, so the caller could start another fetch
    /// on the thread before the first is answered in full. Each fetch in progress on the thread
    /// uses a process of its own, so that their queries do not interleave. Usually there is one.
    struct ThreadState {
        vector<unique_ptr<Process>> processes;
        /// How many fetches are in progress on the thread.
        size_t depth = 0;
    };

    /// Start a `gaf-base batch` on the database. Throws if it cannot be started.
    unique_ptr<Process> start_process() const;

    /// Ask the process for the alignments with a node from `first` to `last`, and hand each line of
    /// the answer to `visit`, without its newline.
    ///
    /// A line is valid only during its visit. Adds the time spent waiting for the answer to
    /// `wait_time_us`. Throws if the process fails.
    void query(Process& process, nid_t first, nid_t last, uint64_t& wait_time_us,
               const function<void(const char*, size_t)>& visit) const;

    /// Read the next line of an answer into `line` and `length`, without its newline, and return
    /// false at end of file. Adds the time spent waiting for it to `wait_time_us`.
    bool read_line(Process& process, const char*& line, size_t& length,
                   uint64_t& wait_time_us) const;

    /// Stop a process, adding its CPU time and peak memory to the totals. Return what went wrong,
    /// or "" if it ended cleanly.
    string stop_process(Process& process) const;

    /// Return what the process wrote to stderr, to quote in an error.
    static string process_errors(const Process& process);

    const HandleGraph& graph;
    string gaf_base_filename;
    /// The gaf-base executable, as a path or a name to look up on PATH.
    string binary;
    /// Extra arguments for every process.
    vector<string> batch_arguments;
    /// The directory each process's stderr is kept in, with its progress lines
    /// (--gaf-base-progress-dir), or empty, when stderr goes to a temporary file.
    string progress_dir;

    /// Whether the database is handed to gaf-base as a SQLite immutable URI.
    ///
    /// SQLite takes a POSIX advisory lock on the database file around every read transaction, and
    /// gaf-base looks up records in transactions of their own. With one process per calling thread,
    /// all of those lock and unlock calls land on the same file, and the kernel's bookkeeping for
    /// them took most of every query's time in the per-query gbz-base processes this source
    /// replaced. vg only reads the database, so by default it hands it over as an immutable URI,
    /// which takes no locks. --gaf-base-locking passes the plain path instead.
    bool immutable = true;
    /// The database argument gaf-base is given: the plain path, or `file:<path>?immutable=1`.
    string database_argument;
    /// Return `file:<absolute path>?immutable=1` for a SQLite database, or the path unchanged for
    /// any other file.
    static string immutable_uri(const string& path);

    /// Each thread's process.
    mutable PerThreadStates<ThreadState> threads;

    /// The parts of QueryTotals, as counts, microseconds or bytes.
    mutable atomic<size_t> processes{0};
    mutable atomic<size_t> queries{0};
    mutable atomic<uint64_t> wait_us{0};
    mutable atomic<uint64_t> parse_us{0};
    mutable atomic<uint64_t> gaf_bytes{0};
    /// The parts of QueryTotals that come from stopped processes, guarded by `stopped_mutex`.
    mutable uint64_t child_user_us = 0;
    mutable uint64_t child_system_us = 0;
    mutable size_t child_max_rss = 0;
    mutable size_t child_rss_sum = 0;
    mutable std::mutex stopped_mutex;

    mutable atomic<size_t> skipped{0};
    mutable atomic<size_t> duplicates_dropped{0};

    /// The query log, when --gaf-base-query-log names a file, or null.
    ///
    /// It has one line per query. The columns are named in its header line.
    FILE* query_log = nullptr;
    /// Guards `query_log`.
    mutable std::mutex query_log_mutex;
};

}

#endif
