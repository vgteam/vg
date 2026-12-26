#ifndef VG_ANCHOR_COLLECTOR_HPP_INCLUDED
#define VG_ANCHOR_COLLECTOR_HPP_INCLUDED

/** \file anchor_collector.hpp
 *
 * AnchorCollector, which builds the anchors of each site as its records are rendered, and
 * writes them once the sites are done.
 */

#include <memory>
#include <string>
#include <string_view>

#include "anchor_pins.hpp"
#include "anchor_writer.hpp"
#include "site_anchors.hpp"

namespace vg {

using namespace std;

namespace multipass {
class ReadStrandTable;
}

/**
 * A collector that turns each chosen site into anchors as the sites are rendered, and writes the
 * anchor file at the end of the run.
 *
 * It collects nothing until `configure` gives it a path. It is not copyable, since its parameters
 * can point at its own counters.
 */
class AnchorCollector {
public:
    AnchorCollector() = default;
    AnchorCollector(const AnchorCollector&) = delete;
    AnchorCollector& operator=(const AnchorCollector&) = delete;

    /**
     * Set up to write anchors to a file. Call before any thread collects.
     *
     * Where `anchor_params` has no counters, as in a unit test, this collector counts into its
     * own.
     *
     * @param anchor_params Which sites and reads qualify.
     * @param graph Names the graph in the file header.
     * @param reads Names the reads in the file header.
     * @param mismap_floor The floor on the mismapping probability, which bounds a read's anchor
     * confidence, for the file header.
     */
    void configure(string_view anchor_path, const AnchorParams& anchor_params, string_view graph,
                   string_view reads, double mismap_floor);

    /// Return whether anchors are being collected.
    bool is_enabled() const { return !path.empty(); }

    /// Return whether `collect` needs each site's leaf status, which has a cost to find.
    bool wants_leaf_test() const { return !path.empty() && params.leaf_only; }

    /**
     * Turn one chosen site into anchors.
     *
     * Safe to call from many threads, but not from inside a nested parallel region.
     *
     * @param evidence The reads' evidence the genotyper kept for the site.
     * @param call The phased call at the site. A NaN `gqn` is written as `.`.
     * @param site_name Names the site in the file.
     * @param is_leaf Whether the site has no child sites. Used only when `wants_leaf_test`.
     * @param strands Gives each read's strand log-odds from the sites other than `record_key`.
     */
    void collect(const AnchorSiteEvidence& evidence, const AnchorCall& call,
                 const string& site_name, bool is_leaf, const multipass::ReadStrandTable& strands,
                 size_t record_key);

    /// Add an anchor that belongs to no site, such as a fill anchor. Do nothing unless anchors
    /// are being collected.
    void add(AnchorWriter::Anchor&& anchor);

    /// Write the anchor file, naming `sample_name`, and report the counters. Do nothing unless
    /// anchors are being collected.
    void write(const string& sample_name);

private:
    /// The anchor file, or empty when anchors are not collected.
    string path;
    /// Which sites and reads qualify. Its counters are never null after `configure`.
    AnchorParams params;
    /// The counters, when `configure` was given none.
    AnchorCounters owned_counters;
    /// Names the graph in the file header.
    string graph_name;
    /// Names the reads in the file header.
    string reads_source;
    /// Collects the anchors and writes the file. Null until `configure` is given a path.
    unique_ptr<AnchorWriter> writer;
    /// The floor on the mismapping probability, for the file header.
    double mismap_min = 0.0;
};

}

#endif
