#include "tabix_gaf_read_source.hpp"
#include "gaf_fetch.hpp"
#include "windowed_read_source_internal.hpp"

#include <algorithm>
#include <chrono>
#include <cstdint>
#include <cstdlib>
#include <cstring>
#include <exception>
#include <functional>
#include <iostream>
#include <memory>
#include <ostream>
#include <stdexcept>
#include <string>
#include <unordered_set>
#include <utility>
#include <vector>

#include <htslib/bgzf.h>
#include <htslib/kstring.h>

namespace vg {

using namespace std;

/// What the record reader notes about the last record it read, for the fetch reading it.
struct GafRecordScan {
    /// The fetch's ranges, from merge_ranges.
    const vector<pair<nid_t, nid_t>>* merged = nullptr;
    /// Whether the last record's path may visit a node in the ranges.
    ///
    /// It is false only when every step of the path is a node ID outside the ranges.
    bool may_touch = true;
};

namespace {

/// Return the interval of a path as tbx_parse1 reads it, from the number strtoll finds after each
/// step's first character.
NodeInterval tabix_path_interval(const char* path, const char* path_end) {
    NodeInterval interval;
    const char* p = path + 1;
    while (p < path_end) {
        char* after = nullptr;
        interval.add(strtoll(p, &after, 0));
        p = after + 1;
    }
    return interval;
}

/// Read one record for the tabix iterator, in place of tabix's own reader (tbx_readrec).
///
/// The record's interval is the smallest and largest number on its path, as tbx_parse1 reads them.
/// While reading the path, this also notes in the GafRecordScan `data` whether a step visits a node
/// of the fetch, so that a path is read once rather than twice.
int gaf_readrec(BGZF* fp, void* data, void* r, int* tid, hts_pos_t* beg, hts_pos_t* end) {
    auto* line = static_cast<kstring_t*>(r);
    auto* scan = static_cast<GafRecordScan*>(data);
    int ret = bgzf_getline(fp, '\n', line);
    if (ret < 0) {
        return ret;
    }
    const char* stop = line->s + line->l;
    const char* path = find_path_column(line->s, stop);
    if (path == nullptr) {
        // tbx_readrec cannot place a record without a sixth column either.
        return -2;
    }
    const auto* path_end = (const char*)memchr(path, '\t', stop - path);
    if (path_end == nullptr) {
        path_end = stop;
    }

    NodeInterval interval;
    bool may_touch = false;
    if (!scan_plain_path(path, path_end, *scan->merged, interval, may_touch)) {
        // Some step is not a plain node ID. Take the interval exactly as tbx_parse1 does, and let
        // the record be parsed and tested properly.
        interval = tabix_path_interval(path, path_end);
        may_touch = true;
    }
    if (interval.lowest < 0 || interval.highest < 0) {
        return -2;
    }
    *tid = 0;
    *beg = interval.lowest;
    *end = interval.highest;
    scan->may_touch = may_touch;
    return ret;
}

/// The fewest node IDs a fetch's runs span for the fetch to be read on several threads.
constexpr nid_t SPLIT_FETCH_SPAN = 65536;
/// The fewest node IDs in a piece of a fetch read on several threads.
constexpr nid_t SPLIT_FETCH_PIECE = 8192;

/// Cut `runs` into pieces to read on the threads, about four for each, of no fewer than
/// SPLIT_FETCH_PIECE node IDs. Return no pieces where the fetch is made inside a parallel region,
/// has one thread, or spans fewer than SPLIT_FETCH_SPAN node IDs.
vector<pair<nid_t, nid_t>> split_runs_for_threads(const vector<pair<nid_t, nid_t>>& runs) {
    vector<pair<nid_t, nid_t>> pieces;
    const int threads = omp_get_max_threads();
    if (omp_in_parallel() || threads < 2) {
        return pieces;
    }
    nid_t span = 0;
    for (const auto& [first, last] : runs) {
        span += last - first + 1;
    }
    if (span < SPLIT_FETCH_SPAN) {
        return pieces;
    }
    const nid_t piece = max<nid_t>(SPLIT_FETCH_PIECE, span / (4 * threads) + 1);
    for (const auto& [first, last] : runs) {
        for (nid_t start = first; start <= last; start += piece) {
            pieces.emplace_back(start, min<nid_t>(last, start + piece - 1));
        }
    }
    return pieces;
}

} // namespace

/// A record that a piece of a fetch has read: the file offset the reader reached after it, which
/// identifies the record, and its text, kept only where it may touch the fetch's ranges.
struct GatheredGafRecord {
    uint64_t offset;
    string text;
    bool may_touch;
};

namespace {

/// An htslib line buffer, freed when it goes out of scope.
struct LineBuffer {
    kstring_t line = KS_INITIALIZE;
    LineBuffer() = default;
    LineBuffer(const LineBuffer&) = delete;
    LineBuffer& operator=(const LineBuffer&) = delete;
    ~LineBuffer() { ks_free(&line); }
};

} // namespace

TabixGafSiteReadSource::TabixGafSiteReadSource(const HandleGraph& graph,
                                               const string& gaf_filename,
                                               const string& index_filename,
                                               const SiteReadFilter& filter,
                                               size_t window_size,
                                               size_t cache_entries)
    : WindowedSiteReadSource(filter, window_size, cache_entries),
      graph(graph),
      gaf_filename(gaf_filename) {

    index = tbx_index_load2(gaf_filename.c_str(), index_filename.c_str());
    if (index == nullptr) {
        throw runtime_error("could not load the tabix index " + index_filename + " of " + gaf_filename);
    }
    if ((index->conf.preset & 0xffff) != TBX_GAF) {
        tbx_destroy(index);
        index = nullptr;
        throw runtime_error("the tabix index " + index_filename + " was not built for GAF: "
                            "index the GAF with 'tabix -p gaf'");
    }
    // An index addresses a bgzipped file, and a gzipped or plain one cannot be read through it.
    // Check now, so that a wrong file fails here rather than in a worker thread on the first site.
    htsFile* probe = hts_open(gaf_filename.c_str(), "r");
    bool bgzipped = probe != nullptr && hts_get_format(probe)->compression == bgzf;
    if (probe != nullptr) {
        hts_close(probe);
    }
    if (!bgzipped) {
        tbx_destroy(index);
        index = nullptr;
        throw runtime_error(gaf_filename + " cannot be read through an index: it must be the "
                            "sorted GAF compressed with bgzip");
    }
}

TabixGafSiteReadSource::~TabixGafSiteReadSource() {
    close_handles();
    if (index != nullptr) {
        tbx_destroy(index);
    }
}

void TabixGafSiteReadSource::close_handles() {
    threads.for_each([](ThreadState& state) {
        if (state.file != nullptr) {
            hts_close(state.file);
            state.file = nullptr;
        }
    });
}

TabixGafSiteReadSource::ThreadState& TabixGafSiteReadSource::thread_state() const {
    ThreadState& state = threads.mine();
    if (state.file == nullptr) {
        state.file = hts_open(gaf_filename.c_str(), "r");
        if (state.file == nullptr) {
            throw runtime_error("could not open " + gaf_filename + " for reading");
        }
        // Keep the blocks the thread decompressed, since neighbouring and overlapping fetches,
        // as the read-consensus step makes, read many of the same blocks again.
        bgzf_set_cache_size(hts_get_bgzfp(state.file), BLOCK_CACHE_BYTES);
    }
    return state;
}

void TabixGafSiteReadSource::fetch_span(const vector<pair<nid_t, nid_t>>& ranges,
                                        const function<void(Alignment&)>& iteratee) const {
    fetch_span_keyed(ranges, [&](Alignment& aln, uint64_t) { iteratee(aln); });
}

void TabixGafSiteReadSource::for_each_record_in_run(
    htsFile* file, const pair<nid_t, nid_t>& run, GafRecordScan& scan, kstring_t& line,
    uint64_t& read_time_us, const function<void(const kstring_t&, uint64_t)>& visit,
    bool count_query) const {
    // The index holds each record as [smallest node, largest node), and returns a record when that
    // interval overlaps the query's half-open interval. Widening the run by one ID at each end
    // returns every record whose smallest node is at most the run's last and whose largest node is
    // at least the run's first, including a record on a single node.
    hts_itr_t* itr = hts_itr_query(index->idx, 0, max<nid_t>(0, run.first - 1), run.second + 1,
                                   gaf_readrec);
    queries += quiet_fetch() || !count_query ? 0 : 1;
    if (itr == nullptr) {
        throw runtime_error("the tabix index of " + gaf_filename + " cannot be queried for "
                            "node IDs " + to_string(run.first) + "-" + to_string(run.second));
    }
    int ret;
    while (true) {
        auto read_start = std::chrono::steady_clock::now();
        ret = hts_itr_next(hts_get_bgzfp(file), itr, &line, &scan);
        read_time_us += micros_since(read_start);
        if (ret < 0) {
            break;
        }
        visit(line, (uint64_t)itr->curr_off);
    }
    tbx_itr_destroy(itr);
    if (ret < -1) {
        throw runtime_error("error reading " + gaf_filename + " through its tabix index");
    }
}

void TabixGafSiteReadSource::read_pieces(const vector<pair<nid_t, nid_t>>& pieces,
                                         const vector<pair<nid_t, nid_t>>& merged,
                                         const function<void(const string&, bool, uint64_t)>& visit,
                                         uint64_t& read_time_us, size_t& bytes) const {
    // Each piece's handle, closed when the piece is done or its reading throws.
    auto close = [](htsFile* file) { hts_close(file); };
    const auto at_once = (size_t)std::max(1, omp_get_max_threads());
    for (size_t from = 0; from < pieces.size(); from += at_once) {
        const size_t count = std::min(at_once, pieces.size() - from);
        vector<vector<GatheredGafRecord>> found(count);
        vector<uint64_t> piece_us(count, 0);
        vector<size_t> piece_bytes(count, 0);
        vector<string> errors(count);
#pragma omp parallel for schedule(dynamic, 1)
        for (size_t p = 0; p < count; ++p) {
            // An exception must not leave the parallel region, so each piece's error is kept.
            try {
                unique_ptr<htsFile, decltype(close)> file(hts_open(gaf_filename.c_str(), "r"), close);
                if (file == nullptr) {
                    throw runtime_error("could not open " + gaf_filename + " for reading");
                }
                LineBuffer buffer;
                GafRecordScan scan;
                scan.merged = &merged;
                for_each_record_in_run(file.get(), pieces[from + p], scan, buffer.line, piece_us[p],
                                       [&](const kstring_t& line, uint64_t offset) {
                    piece_bytes[p] += line.l;
                    found[p].emplace_back(offset,
                                          scan.may_touch ? string(line.s, line.l) : string(),
                                          scan.may_touch);
                }, false);
            } catch (const std::exception& e) {
                errors[p] = e.what();
            }
        }
        for (const string& error : errors) {
            if (!error.empty()) {
                throw runtime_error(error);
            }
        }
        for (size_t p = 0; p < count; ++p) {
            read_time_us += piece_us[p];
            bytes += piece_bytes[p];
            for (const GatheredGafRecord& record : found[p]) {
                visit(record.text, record.may_touch, record.offset);
            }
            vector<GatheredGafRecord>().swap(found[p]);
        }
    }
}

size_t TabixGafSiteReadSource::fetch_span_keyed(
    const vector<pair<nid_t, nid_t>>& ranges,
    const function<void(Alignment&, uint64_t)>& iteratee) const {
    // Reads dropped for having the name and start of an earlier read.
    size_t fetch_dropped = 0;
    // A fetch happens inside the OpenMP parallel region that visits the sites, which an exception
    // must not leave. A failed fetch also means a site cannot be scored, so report it and exit.
    try {
        ThreadState& state = thread_state();

        // Merge the ranges, to test records against by binary search, since a site can name tens
        // of thousands of ranges.
        const vector<pair<nid_t, nid_t>> merged = merge_ranges(ranges);
        GafFetchParser parser(graph, merged);

        // Pass on only the first read with each name and start. GafBaseSiteReadSource does the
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

        // Look up each run of nearby node IDs once, in order. A fetch over many node IDs made
        // outside any parallel region, as an assembled site over megabases makes, is read on
        // several threads: its runs are cut into pieces, each read through its own file handle,
        // and handed on in order.
        const vector<pair<nid_t, nid_t>> runs = nearby_runs(merged);
        const vector<pair<nid_t, nid_t>> pieces = split_runs_for_threads(runs);
        // With several runs or pieces, a record can come back for more than one, and is handled
        // where it first comes, known by the file offset the iterator reached after it. The runs
        // and pieces are disjoint and in order, and the file is sorted by each record's smallest
        // node. A run returns every record whose smallest node is at most its last and whose
        // largest is at least its first, so a record a later run returns, and no earlier one did,
        // has a smaller node greater than that of every record an earlier run returned: it comes
        // later in the file. So the records are handled in file order, as one run hands them on,
        // without holding them.
        const bool several = runs.size() > 1 || !pieces.empty();
        unordered_set<uint64_t> handled;
        uint64_t last_offset = 0;
        auto visit = [&](const char* text, size_t length, bool may_touch, uint64_t offset) {
            if (several) {
                if (!handled.insert(offset).second) {
                    return;
                }
                if (offset < last_offset) {
                    throw runtime_error(gaf_filename + " is not sorted by node: a record at offset "
                                        + to_string(offset) + " comes after one at "
                                        + to_string(last_offset));
                }
                last_offset = offset;
            }
            handle_record(text, length, may_touch, offset);
        };
        LineBuffer buffer;
        GafRecordScan scan;
        scan.merged = &merged;
        uint64_t fetch_read_us = 0;
        size_t fetch_bytes = 0;
        if (!pieces.empty()) {
            read_pieces(pieces, merged,
                        [&](const string& text, bool may_touch, uint64_t offset) {
                            visit(text.c_str(), text.size(), may_touch, offset);
                        },
                        fetch_read_us, fetch_bytes);
            // The lookups are counted as the runs they were cut from.
            queries += quiet_fetch() ? 0 : runs.size();
        }
        for (const auto& run : pieces.empty() ? runs : vector<pair<nid_t, nid_t>>()) {
            for_each_record_in_run(state.file, run, scan, buffer.line, fetch_read_us,
                                   [&](const kstring_t& line, uint64_t offset) {
                fetch_bytes += line.l;
                visit(line.s, line.l, scan.may_touch, offset);
            });
        }
        // A fetch of the reads below the floor counts nothing.
        if (!quiet_fetch()) {
            read_us += fetch_read_us;
            parse_us += parser.parse_time_us();
            gaf_bytes += fetch_bytes;
            skipped += parser.skipped_count();
            unparsed += parser.unparsed_count();
        }
    } catch (const std::exception& e) {
        cerr << "error[vg::TabixGafSiteReadSource] " << e.what() << endl;
        exit(EXIT_FAILURE);
    }
    return fetch_dropped;
}

void TabixGafSiteReadSource::finish_fetching(const Logger* logger) {
    WindowedSiteReadSource::finish_fetching(logger);
    close_handles();
}

void TabixGafSiteReadSource::log_stats(const Logger& logger, bool off_panel) const {
    WindowedSiteReadSource::log_stats(logger, off_panel);
    logger.info() << "Indexed GAF: " << get_query_count() << " index lookups; "
                  << get_skipped_count() << " records overlapped a fetch's node "
                  << "interval without touching its nodes; "
                  << get_duplicate_count() << " duplicate reads dropped" << endl;
    logger.info() << "Indexed GAF: of those records, " << get_unparsed_count()
                  << " were dropped from their path text without being parsed; threads spent "
                  << get_read_seconds() / 3600 << " h reading "
                  << get_gaf_bytes() / 1e9 << " GB of GAF through the index and "
                  << get_parse_seconds() / 3600 << " h parsing it" << endl;
}

}
