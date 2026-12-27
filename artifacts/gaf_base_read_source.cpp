#include "gaf_base_read_source.hpp"
#include "gaf_fetch.hpp"
#include "windowed_read_source_internal.hpp"
#include "../src/utility.hpp"

#include <algorithm>
#include <array>
#include <cctype>
#include <cerrno>
#include <chrono>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <exception>
#include <fstream>
#include <functional>
#include <iostream>
#include <limits>
#include <memory>
#include <mutex>
#include <ostream>
#include <sstream>
#include <stdexcept>
#include <string>
#include <unordered_set>
#include <utility>
#include <vector>

#include <sys/time.h>
#include <unistd.h>

namespace vg {

using namespace std;

namespace {

/// The tag in which gaf-base batch gives the database row of each alignment's block.
constexpr char GAF_BASE_ROW_TAG[] = "ri";
/// The tag in which gaf-base batch gives each alignment's offset in its block.
constexpr char GAF_BASE_OFFSET_TAG[] = "ro";

/// Return the value of the integer tag `tag` on a GAF line, or -1 if the line has none.
///
/// gaf-base writes its position tags last, so the search runs from the end of the line. A field
/// holds no tab, so each tab starts a field.
int64_t find_int_tag(const char* line, size_t length, const char* tag) {
    for (size_t i = length; i-- > 0;) {
        if (line[i] != '\t' || i + 6 > length) {
            continue;
        }
        if (line[i + 1] == tag[0] && line[i + 2] == tag[1] && line[i + 3] == ':' && line[i + 4] == 'i'
            && line[i + 5] == ':') {
            int64_t value = 0;
            size_t j = i + 6;
            for (; j < length && j < i + 6 + 18 && isdigit((unsigned char)line[j]); ++j) {
                value = value * 10 + (line[j] - '0');
            }
            return j > i + 6 ? value : -1;
        }
    }
    return -1;
}

/// Return the key of a line from gaf-base batch, made from its position tags: the row of the
/// alignment's block in the high 32 bits and its offset in the block in the low 32 bits.
///
/// Keys order lines as the database holds them, which is the order of the GAF it was built from.
/// Throws if the line has no position.
uint64_t gaf_base_record_key(const char* line, size_t length) {
    const int64_t row = find_int_tag(line, length, GAF_BASE_ROW_TAG);
    const int64_t offset = find_int_tag(line, length, GAF_BASE_OFFSET_TAG);
    constexpr int64_t most = numeric_limits<uint32_t>::max();
    if (row < 0 || offset < 0 || row > most || offset > most) {
        throw runtime_error("gaf-base returned a line without its position in the database "
                            "(the ri and ro tags of --ids): " + string(line, min<size_t>(length, 60)));
    }
    return ((uint64_t)row << 32) | (uint64_t)offset;
}

/// Return whether the path of a GAF line may visit a node in the merged ranges, from its text.
///
/// It is false only when every step of the path is a plain node ID outside the ranges.
bool line_may_touch(const char* line, size_t length, const vector<pair<nid_t, nid_t>>& merged) {
    const char* stop = line + length;
    const char* path = find_path_column(line, stop);
    if (path == nullptr) {
        // Let the parser report the line.
        return true;
    }
    const auto* path_end = (const char*)memchr(path, '\t', stop - path);
    if (path_end == nullptr) {
        path_end = stop;
    }
    NodeInterval interval;
    bool may_touch = false;
    if (!scan_plain_path(path, path_end, merged, interval, may_touch)) {
        return true;
    }
    return may_touch;
}

/// Count a fetch as in progress on its thread for as long as this exists (see
/// GafBaseSiteReadSource::ThreadState).
struct FetchDepth {
    size_t& depth;
    explicit FetchDepth(size_t& fetches) : depth(fetches) { ++depth; }
    ~FetchDepth() { --depth; }
};

} // namespace

GafBaseSiteReadSource::GafBaseSiteReadSource(const HandleGraph& graph,
                                             const string& gaf_base_filename,
                                             const SiteReadFilter& filter,
                                             size_t window_size,
                                             size_t cache_entries,
                                             const string& binary,
                                             const vector<string>& batch_arguments,
                                             bool locking,
                                             const string& progress_dir,
                                             const string& query_log_path)
    : WindowedSiteReadSource(filter, window_size, cache_entries),
      graph(graph),
      gaf_base_filename(gaf_base_filename),
      immutable(!locking),
      command{.binary = binary, .arguments = batch_arguments,
              .database = locking ? gaf_base_filename : immutable_uri(gaf_base_filename),
              .progress_dir = progress_dir} {

    if (!query_log_path.empty()) {
        query_log = fopen(query_log_path.c_str(), "w");
        if (query_log == nullptr) {
            throw runtime_error("cannot write --gaf-base-query-log " + query_log_path + ": " +
                                strerror(errno));
        }
        // Buffer by line, so the log is complete up to the last finished query however vg ends.
        setvbuf(query_log, nullptr, _IOLBF, 0);
        fprintf(query_log, "#start_epoch\tprocess\tfirst_node\tlast_node\tlines\tgaf_bytes\twait_s\t"
                           "total_s\n");
    }
}

GafBaseSiteReadSource::~GafBaseSiteReadSource() {
    stop_processes();
    if (query_log != nullptr) {
        fclose(query_log);
    }
}

string GafBaseSiteReadSource::immutable_uri(const string& path) {
    // Only a SQLite database takes locks. gaf-base passes the database argument straight to
    // SQLite, which reads a `file:` name as a URI. Any other file keeps its path, so gaf-base can
    // say what is wrong with it.
    {
        static constexpr array<char, 16> SQLITE_HEADER{'S', 'Q', 'L', 'i', 't', 'e', ' ', 'f',
                                                       'o', 'r', 'm', 'a', 't', ' ', '3', '\0'};
        array<char, 16> header{};
        ifstream in(path, ios::binary);
        if (!in.read(header.data(), header.size()) || header != SQLITE_HEADER) {
            return path;
        }
    }
    // realpath allocates its result with malloc, so it is released with free.
    char* real = realpath(path.c_str(), nullptr);
    if (real == nullptr) {
        throw runtime_error("cannot resolve database path " + path + ": " + strerror(errno));
    }
    string absolute = real;
    free(real);
    if (absolute.find_first_of("?#%") != string::npos) {
        // These characters would have to be escaped in a URI. Rather than get that subtly wrong,
        // refuse, and say how to go back to plain paths.
        throw runtime_error("database path " + absolute + " contains ?, # or %; use "
                            "--gaf-base-locking to give gaf-base the plain path");
    }
    return "file:" + absolute + "?immutable=1";
}

void GafBaseSiteReadSource::stop_processes() {
    threads.for_each([&](ThreadState& state) {
        for (const unique_ptr<GafBaseProcess>& process : state.processes) {
            GafBaseProcess::Usage usage;
            string problem = process->stop(usage);
            {
                std::scoped_lock guard(stopped_mutex);
                child_user_us += usage.user_us;
                child_system_us += usage.system_us;
                child_max_rss = max(child_max_rss, usage.peak_rss);
                child_rss_sum += usage.peak_rss;
            }
            if (!problem.empty()) {
                // The reads it returned were all used, so this is worth a word but not a failure.
                cerr << "warning[vg::GafBaseSiteReadSource] " << problem << endl;
            }
        }
        state.processes.clear();
    });
}

void GafBaseSiteReadSource::query(GafBaseProcess& process, nid_t first, nid_t last,
                                  uint64_t& wait_time_us,
                                  const function<void(const char*, size_t)>& visit) const {
    auto started = std::chrono::steady_clock::now();
    // gaf-base reads node IDs as unsigned, and IDs start from 1.
    first = max<nid_t>(0, first);
    last = max<nid_t>(0, last);
    const GafBaseProcess::Answer answer = process.query(first, last, visit);
    queries += quiet_fetch() ? 0 : 1;
    wait_time_us += answer.waited_us;

    if (query_log != nullptr && !below_floor_fetch) {
        double total_s = micros_since(started) / 1e6;
        struct timeval now;
        gettimeofday(&now, nullptr);
        double started_epoch = now.tv_sec + now.tv_usec / 1e6 - total_s;
        std::scoped_lock lock(query_log_mutex);
        fprintf(query_log, "%.6f\t%zu\t%lld\t%lld\t%zu\t%zu\t%.6f\t%.6f\n", started_epoch,
                process.number(), (long long)first, (long long)last, answer.lines, answer.bytes,
                answer.waited_us / 1e6, total_s);
    }
}

void GafBaseSiteReadSource::fetch_span(const vector<pair<nid_t, nid_t>>& ranges,
                                       const function<void(Alignment&)>& iteratee) const {
    fetch_span_keyed(ranges, [&](Alignment& aln, uint64_t) { iteratee(aln); });
}

size_t GafBaseSiteReadSource::fetch_span_keyed(
    const vector<pair<nid_t, nid_t>>& ranges,
    const function<void(Alignment&, uint64_t)>& iteratee) const {
    // Reads dropped for having the name and start of an earlier read.
    size_t fetch_dropped = 0;
    // A fetch happens inside the OpenMP parallel region that visits the sites, which an exception
    // must not leave. A failed fetch also means a site cannot be scored, so report it and exit.
    try {
        ThreadState& state = threads.mine();
        if (state.depth == state.processes.size()) {
            state.processes.push_back(make_unique<GafBaseProcess>(command, processes++));
        }
        GafBaseProcess& process = *state.processes[state.depth];
        FetchDepth in_fetch(state.depth);

        // Merge the ranges, to test records against by binary search, since a site can name tens
        // of thousands of ranges.
        const vector<pair<nid_t, nid_t>> merged = merge_ranges(ranges);
        // gaf-base's position tags say where the database keeps a read, not what the read is.
        GafFetchParser parser(graph, merged, {GAF_BASE_ROW_TAG, GAF_BASE_OFFSET_TAG});

        // Pass on only the first read with each name and start. TabixGafSiteReadSource does the
        // same.
        unordered_set<string> seen;
        auto handle_record = [&](const char* text, size_t length, bool may_touch, uint64_t record_key) {
            Alignment* aln = parser.parse(text, length, may_touch);
            if (aln == nullptr || !passes_filter(*aln)) {
                return;
            }
            count_fetched();
            if (!seen.insert(name_and_start(*aln)).second) {
                duplicates_dropped += quiet_fetch() ? 0 : 1;
                ++fetch_dropped;
                return;
            }
            iteratee(*aln, record_key);
        };

        // Ask for each run of nearby node IDs once, as the tabix source looks each up once. With one
        // run the reads arrive in file order and are handled as they come, while gaf-base decodes
        // the next ones. With several, a read can come back for more than one run, and a later run
        // can return a read that lies earlier in the file. So they are gathered with their keys,
        // and handled in file order once all are in.
        const vector<pair<nid_t, nid_t>> runs = nearby_runs(merged);
        const bool gather = runs.size() > 1;
        struct Gathered {
            uint64_t key;
            string text;
            bool may_touch;
        };
        vector<Gathered> gathered;
        uint64_t fetch_wait_us = 0;
        size_t fetch_bytes = 0;
        for (const auto& run : runs) {
            // gaf-base returns the reads with a node anywhere in the run, which takes in the IDs
            // between its ranges. A run of a single range needs no look at the paths.
            auto range = std::ranges::lower_bound(merged, run.first, std::less<>(),
                                                  &pair<nid_t, nid_t>::first);
            const bool one_range = range != merged.end() && *range == run;
            // The key of the last line of the answer, to check that the answer is in file order.
            uint64_t last_key = 0;
            bool any = false;
            query(process, run.first, run.second, fetch_wait_us, [&](const char* line, size_t length) {
                fetch_bytes += length + 1;
                const uint64_t key = gaf_base_record_key(line, length);
                const bool may_touch = one_range || line_may_touch(line, length, merged);
                if (gather) {
                    // Keep whole only a record that may touch the site. Keep the rest as their
                    // key, to be counted once.
                    gathered.push_back(Gathered{key, may_touch ? string(line, length) : string(),
                                                may_touch});
                } else {
                    // gaf-base answers in the order of its index of node intervals, which is the
                    // database's order only when it was built from a GAF sorted by that interval.
                    // Reads handled as they come must be in file order, or the calls would depend
                    // on how the windows fell.
                    if (any && key <= last_key) {
                        throw runtime_error("the GAF-Base " + gaf_base_filename + " returned reads "
                                            "out of order: build it from a GAF sorted by "
                                            "'vg gamsort -G' or 'gaf-base sort'");
                    }
                    last_key = key;
                    any = true;
                    handle_record(line, length, may_touch, key);
                }
            });
        }

        if (gather) {
            std::ranges::sort(gathered, std::less<>(), &Gathered::key);
            for (size_t i = 0; i < gathered.size(); ++i) {
                if (i > 0 && gathered[i].key == gathered[i - 1].key) {
                    continue;
                }
                handle_record(gathered[i].text.c_str(), gathered[i].text.size(), gathered[i].may_touch,
                              gathered[i].key);
            }
        }
        // A fetch of the reads below the floor counts nothing.
        if (!quiet_fetch()) {
            wait_us += fetch_wait_us;
            parse_us += parser.parse_time_us();
            gaf_bytes += fetch_bytes;
            skipped += parser.skipped_count();
        }
    } catch (const std::exception& e) {
        cerr << "error[vg::GafBaseSiteReadSource] " << e.what() << endl;
        exit(EXIT_FAILURE);
    }
    return fetch_dropped;
}

void GafBaseSiteReadSource::check_setup() const {
    // Query the first node in the graph. A missing binary, a gaf-base whose batch cannot tag lines
    // with their positions, or an unreadable database fails here.
    nid_t probe = 0;
    graph.for_each_handle((function<bool(const handle_t&)>)[&](const handle_t& handle) {
        probe = graph.get_id(handle);
        return false;
    });
    if (probe == 0) {
        return;
    }

    ThreadState& state = threads.mine();
    if (state.processes.empty()) {
        state.processes.push_back(make_unique<GafBaseProcess>(command, processes++));
    }
    GafBaseProcess& process = *state.processes.front();
    uint64_t waited = 0;
    try {
        query(process, probe, probe, waited, [](const char*, size_t) {
            // Only whether the query runs matters.
        });
    } catch (const std::exception&) {
        const string errors = process.errors();
        if (errors.find("unrecognized subcommand") != string::npos
            || errors.find("--ids") != string::npos) {
            throw runtime_error(command.binary + " is too old: vg needs `gaf-base batch --ids`, in gbz-base "
                                "from October 2026 (https://github.com/jltsiren/gbz-base). It said: " +
                                errors);
        }
        throw;
    }
}

GafBaseSiteReadSource::QueryTotals GafBaseSiteReadSource::get_query_totals() const {
    QueryTotals totals;
    totals.processes = processes.load();
    totals.queries = queries.load();
    totals.wait_s = wait_us.load() / 1e6;
    totals.parse_s = parse_us.load() / 1e6;
    totals.gaf_bytes = gaf_bytes.load();
    std::scoped_lock guard(stopped_mutex);
    totals.child_user_s = child_user_us / 1e6;
    totals.child_system_s = child_system_us / 1e6;
    totals.child_max_rss = child_max_rss;
    totals.child_rss_sum = child_rss_sum;
    return totals;
}

void GafBaseSiteReadSource::finish_fetching(const Logger* logger) {
    WindowedSiteReadSource::finish_fetching(logger);
    stop_processes();
    if (logger != nullptr) {
        logger->info() << "Stopped the gaf-base processes" << endl;
    }
}

void GafBaseSiteReadSource::log_stats(const Logger& logger, bool off_panel) const {
    WindowedSiteReadSource::log_stats(logger, off_panel);
    const QueryTotals totals = get_query_totals();
    logger.info() << "GAF-Base: " << totals.processes << " gaf-base processes answered "
                  << totals.queries << " queries; " << get_skipped_count()
                  << " records lay between a fetch's ranges without touching its nodes; "
                  << get_duplicate_count() << " duplicate reads dropped" << endl;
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

}
