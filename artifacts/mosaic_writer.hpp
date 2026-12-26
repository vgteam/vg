#ifndef VG_MOSAIC_WRITER_HPP_INCLUDED
#define VG_MOSAIC_WRITER_HPP_INCLUDED

/** \file mosaic_writer.hpp
 *
 * The writer of the mosaic file, which says which panel haplotype each called strand copies
 * along each contig.
 */

#include <atomic>
#include <string>
#include <unordered_set>
#include <utility>
#include <vector>

#include "called_paths.hpp"
#include "linkage_collector.hpp"
#include "panel_lookup.hpp"
#include "../src/handle.hpp"

namespace vg::multipass {

using namespace std;

/// Where and how to write the mosaic.
struct MosaicParams {
    /// Where to write the mosaic; empty for none.
    string path;
    /// The graph the mosaic is to be read against, for the header.
    string graph_name;
    /// Panel index -> "sample#phase", the unit the linkage model works in: a haplotype stored as
    /// several GBWT paths is one haplotype. With a row's contig, that is enough to find its paths.
    /// The index means nothing outside this run, so the header writes the whole mapping.
    vector<string> haplotype_names;
    /// The full names of the reference paths called against, such as `CHM13#0#chr20`. The rows
    /// give only the contig as the VCF names it, and a graph can hold several references, so the
    /// header lists them.
    vector<string> reference_paths;
    /// Fill a gap across which no panel haplotype can be followed with the reference, so that a
    /// strand stays one walk. The fill is marked `ref` in the file.
    bool patch_gaps = true;
    /// Include nested sites in the runs, so that a switch of haplotype at a nested site starts a
    /// new row. Off leaves nested sites out, so a strand follows its enclosing site's haplotype
    /// through them, and its walk need not spell the nested sites' called alleles. Recorded in the
    /// file's #nested header.
    bool keep_nested = true;
    /// Carry the flanking haplotype through a stretch the panel cannot explain, rather than
    /// writing an unwalkable row and breaking the path. It gives up the called alleles across
    /// those sites for a contiguous path.
    bool connect_unexplained = true;
    /// Rebuild each strand as the mosaic gives it and keep its phased stretches as called paths
    /// (see `MosaicWriter::called_paths`), for the output graph and GAF. The file is written only
    /// where `path` is set.
    bool called_paths = false;
};

/// Counters for the mosaic writer, reported when it writes the mosaic.
struct MosaicCounters {
    /// Runs with no position to walk from. Panel haplotypes are often fragments, so this is
    /// reported rather than expected to be zero.
    std::atomic<size_t> unwalkable{0};
    /// Of those, the ones that are only a head: the run could be walked from a later site, so the
    /// walkable rest is written separately.
    std::atomic<size_t> head_clipped{0};
    /// Run boundaries closed by following the first run's haplotype to the next run.
    std::atomic<size_t> extended{0};
    /// Run boundaries that no haplotype could cross, left as a gap that starts a new fragment.
    std::atomic<size_t> gap_left{0};
    /// Run boundaries that no panel haplotype could cross, filled with the reference.
    std::atomic<size_t> patched{0};
    /// Rows whose own haplotype does not span them, rewritten as a reference substitution.
    std::atomic<size_t> row_to_ref{0};
    /// Rows with a haplotype that neither it nor the reference walks across, in either
    /// orientation. Each loses its steps from the mosaic, so it is reported when not zero.
    std::atomic<size_t> rows_unwalked{0};
    /// Run boundaries where the walk enters a child snarl, stated at the child's start node.
    std::atomic<size_t> nested_enter{0};
    /// Run boundaries where the walk leaves a child snarl, stated at the child's end node.
    std::atomic<size_t> nested_leave{0};
    /// Rows the carried direction could not walk but the other direction could, as at an inversion.
    std::atomic<size_t> direction_broken{0};
    /// Run boundaries closed by following the second run's haplotype back to the first run.
    std::atomic<size_t> extended_left{0};

    // The rest count the `A` rows.

    /// `A` rows written.
    std::atomic<size_t> allele_rows{0};
    /// Of those, the rows of one node, which give the changes of edit sites to it.
    std::atomic<size_t> allele_rows_node{0};
    /// Of those, the rows that give bases, since a step of the walk does not spell its node, or
    /// is not followed by an edge of the graph.
    std::atomic<size_t> allele_rows_with_bases{0};
    /// Of those, the rows of sites that have no VCF line.
    std::atomic<size_t> allele_rows_unwritten{0};
    /// Strands of top-level snarls that were compared with the strand's walk.
    std::atomic<size_t> strands_compared{0};
    /// Strands of top-level snarls whose bounds the strand's walk does not cross, so that no
    /// row could put the strand's allele on it.
    std::atomic<size_t> strands_not_crossed{0};
    /// Strands of top-level snarls that the strand's walk crosses from end to start, which get
    /// no row.
    std::atomic<size_t> strands_backward{0};
    /// Nodes that a strand's edit sites change where no row could say so: the strand's walk
    /// does not visit the node, or visits it inside a top-level snarl.
    std::atomic<size_t> node_changes_unwritten{0};
};

/**
 * A writer of the mosaic, a file that describes each strand of the sample as panel haplotypes.
 *
 * Each row of the mosaic is a run of sites over which one strand copies one panel haplotype. A row
 * is located by node IDs and a GBWT position, so that a consumer can rebuild the strand by walking
 * the haplotype through the GBWT.
 */
class MosaicWriter {
public:
    /// Where and how to write the mosaic. No mosaic is written until a path is given.
    void set_params(MosaicParams new_params) { params = std::move(new_params); }

    /// Whether a mosaic is to be written.
    bool is_enabled() const { return !params.path.empty() || params.called_paths; }


    /// The phased stretches of every strand, in the order of the contigs and then of each
    /// strand's walk, once `write` has run with `MosaicParams::called_paths`.
    ///
    /// A strand's walk is cut into stretches where the `PS` of its top-level sites changes, and
    /// around a top-level site whose record has no phase, or which has one copy, on strand 1.
    /// Two stretches cut at a site share the visit of its start bound node; the stretch before
    /// an unphased site ends at its start bound and the next one starts at its end bound.
    /// Stretches of one strand have different phase blocks (see `CalledPath::phase_block`).
    vector<CalledPath>& called_paths() { return paths; }

    /// The records whose genotypes are not phased, for `called_paths`.
    std::unordered_set<size_t>& unphased_records() { return unphased; }

    /// What each strand carries at each top-level site, which the `A` rows are written from.
    StrandAlleles& strand_alleles() { return alleles; }

    /// Write the mosaic of `phasing`, the phase calls of the sites that have a VCF line, in the
    /// order the linkage model produced them. The runs are walked through `panel`'s GBWT, and the
    /// header names `sample_name`. Reports the counters on stderr. Throws where the file cannot be
    /// opened or written.
    ///
    /// `genotyped` holds the phase calls of every genotyped site in the same order, with or
    /// without a line. The sequences of nodes come from `graph`.
    void write(const vector<LinkageCollector::PhaseCall>& phasing, const PanelLookup& panel,
               const string& sample_name,
               const vector<LinkageCollector::PhaseCall>& genotyped, const HandleGraph& graph);

private:
    MosaicParams params;
    MosaicCounters counters;
    StrandAlleles alleles;
    vector<CalledPath> paths;
    std::unordered_set<size_t> unphased;
};

}

#endif
