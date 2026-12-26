#ifndef VG_GAF_FETCH_HPP_INCLUDED
#define VG_GAF_FETCH_HPP_INCLUDED

/** \file gaf_fetch.hpp
 *
 * What the two windowed GAF backends share: the scan of a record's path, the division of a
 * fetch into runs of node IDs, and the parsing of the fetched records into alignments.
 */

#include <algorithm>
#include <chrono>
#include <cstdint>
#include <string>
#include <utility>
#include <vector>

#include <vg/io/alignment_io.hpp>

#include "windowed_read_source.hpp"
#include "windowed_read_source_internal.hpp"

namespace vg {

using namespace std;

/// Return the microseconds since `start`.
uint64_t micros_since(std::chrono::steady_clock::time_point start);

/// Group merged ranges into runs, joining ranges less than TABIX_RUN_GAP node IDs apart.
vector<pair<nid_t, nid_t>> nearby_runs(const vector<pair<nid_t, nid_t>>& merged);

/// The smallest and largest node ID on a path, read step by step.
struct NodeInterval {
    /// The smallest ID, or -1 before any step is read.
    int64_t lowest = -1;
    /// The largest ID, or -1 before any step is read.
    int64_t highest = -1;

    /// Widen the interval to hold the ID.
    void add(int64_t id) {
        if (lowest == -1) {
            lowest = id;
            highest = id;
        } else {
            lowest = min(lowest, id);
            highest = max(highest, id);
        }
    }
};

/// Return the start of the sixth tab-separated column of the line, which holds the path, or null
/// if the line has fewer columns.
const char* find_path_column(const char* line, const char* stop);

/// Read a path of plain steps into `interval`, setting `may_touch` if a step visits a node in
/// `merged`, and return false at the first step that is not plain.
///
/// A plain step is an orientation followed by a node ID with no leading zero.
bool scan_plain_path(const char* path, const char* path_end,
                     const vector<pair<nid_t, nid_t>>& merged, NodeInterval& interval,
                     bool& may_touch);

/// Return whether a GAF line carries `tp:A:S`, the mark of a secondary record.
bool is_secondary_record(const char* text, size_t length);

/**
 * A parser that turns the GAF records of one fetch into Alignments, and drops the records whose
 * path visits none of the fetch's nodes.
 *
 * A tabix index says only that a record's node interval overlaps the fetch, and gaf-base is asked
 * for runs of nearby ranges as one range. Either way a record's path can step over every node the
 * fetch names. Most such records are dropped from what the reader saw on their path, without being
 * parsed.
 */
class GafFetchParser {
public:
    /// Make a parser for a fetch of the merged ranges, on the graph the reads were aligned to.
    ///
    /// The optional fields named in `dropped_tags` are left out of the Alignments. They are
    /// about where the backend keeps a record, not about the read.
    GafFetchParser(const HandleGraph& graph, const vector<pair<nid_t, nid_t>>& merged,
                   vector<string> dropped_tags = {})
        : graph(graph), merged(merged), dropped_tags(std::move(dropped_tags)) {}

    /// Parse a record, and return its alignment, or null if the record is a header or visits none
    /// of the fetch's nodes.
    ///
    /// `may_touch` is false where the reader found from the path text alone that the record visits
    /// none of them. The alignment is overwritten by the next call, and the caller may move from
    /// it.
    Alignment* parse(const char* text, size_t length, bool may_touch) {
        if (gafkluge::is_gaf_header_line(text)) {
            return nullptr;
        }
        if (!may_touch) {
            ++skipped;
            ++unparsed;
            return nullptr;
        }
        // A fetch of secondary records parses only the records marked as one.
        if (secondary_fetch && !is_secondary_record(text, length)) {
            ++skipped;
            ++unparsed;
            return nullptr;
        }
        auto parse_start = std::chrono::steady_clock::now();
        gafkluge::parse_gaf_record(string(text, length), record);
        for (const string& tag : dropped_tags) {
            // An unknown tag would otherwise go into the Alignment's annotations.
            record.opt_fields.erase(tag);
        }
        // The record's type, `tp:A:P` for a primary and `tp:A:S` for a secondary, is read and
        // left out of the Alignment, which is then as it would be without the tag.
        bool secondary = false;
        if (const auto type = record.opt_fields.find("tp"); type != record.opt_fields.end()) {
            secondary = type->second.second == "S";
            record.opt_fields.erase(type);
        }
        vg::io::gaf_to_alignment(graph, record, aln);
        aln.set_is_secondary(secondary);
        parse_us += micros_since(parse_start);
        if (!WindowedSiteReadSource::touches(aln, merged)) {
            ++skipped;
            return nullptr;
        }
        return &aln;
    }

    /// Return how many records were dropped for visiting none of the fetch's nodes.
    size_t skipped_count() const { return skipped; }
    /// Return how many of those were dropped without being parsed.
    size_t unparsed_count() const { return unparsed; }
    /// Return the time spent parsing, in microseconds.
    uint64_t parse_time_us() const { return parse_us; }

private:
    const HandleGraph& graph;
    const vector<pair<nid_t, nid_t>>& merged;
    /// The optional fields left out of the Alignments.
    vector<string> dropped_tags;
    /// The record being parsed.
    gafkluge::GafRecord record;
    /// The alignment of the last record parsed.
    Alignment aln;
    size_t skipped = 0;
    size_t unparsed = 0;
    uint64_t parse_us = 0;
};

}

#endif
