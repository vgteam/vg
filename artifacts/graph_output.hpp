#ifndef VG_GRAPH_OUTPUT_HPP_INCLUDED
#define VG_GRAPH_OUTPUT_HPP_INCLUDED

#include <cstddef>
#include <map>
#include <string>
#include <utility>
#include <vector>

#include <gbwt/gbwt.h>

#include "allele_splicer.hpp"
#include "edit_snarl_decomposition_overlay.hpp"
#include "graph_out.hpp"
#include "read_strand_table.hpp"
#include "reference_path_table.hpp"
#include "staged_site.hpp"
#include "../src/handle.hpp"

/** \file
 * Writes the output graph, GAF and FASTA of a run.
 */

namespace vg::multipass {

using namespace std;

/**
 * The writer of the output graph, its GAF and the called strands' FASTA (see `OutputGraph`).
 *
 * The render frees the sites, so before it `note_strands` and `note_rebuilt_reads` keep what the
 * outputs need of each top-level site. `write` runs after the mosaic, whose called paths it writes.
 */
class GraphOutput {
public:
    /// Make a writer of nothing, for the sites of `sites`, whose strands `splicer` spells. Nothing
    /// is owned.
    GraphOutput(const PathPositionHandleGraph& graph, const EditSnarlDecompositionOverlay& sites,
                const AlleleSplicer& splicer) :
        graph(graph), sites(sites), splicer(splicer) {}

    /// Set which files to write, and how.
    void set_params(const GraphOutParams& new_params) { params = new_params; }

    /// Return whether any file is written.
    bool enabled() const { return params.enabled(); }

    /// Return whether the GAF is written.
    bool writes_gaf() const { return !params.gaf_path.empty(); }

    /// Return whether the called paths are checked, which needs `note_strands`.
    bool checks_paths() const { return params.enabled() && params.check; }

    /// Keep what each strand spells across the snarl `site`, or the run of flat records that it is
    /// the first site of.
    void note_strands(const StagedSite& site) { strands_across.push_back(strand_across(site)); }

    /// Keep the reads aligned to allele `trav` of `site`, if it has any, which `strand` carries
    /// along `walk`.
    void note_rebuilt_reads(const StagedSite& site, int strand, int trav, const Traversal& walk);

    /**
     * Write the files, check them where that was asked for, and report on stderr.
     *
     * @param paths The mosaic's called paths, which are run to the ends of the reference paths.
     * @param phase_set_ids The ID that `read_strands` has for each contig and phase set.
     */
    void write(vector<CalledPath>& paths, const ReferencePathTable& ref_paths,
               const gbwt::GBWT& panel, const ReadStrandTable& read_strands,
               const map<pair<string, size_t>, size_t>& phase_set_ids, const string& sample_name);

private:
    /// Return what each strand spells across top-level site `site`, or across the run of flat
    /// records that it is the first site of, between its bound nodes.
    StrandAcross strand_across(const StagedSite& site) const;

    const PathPositionHandleGraph& graph;
    const EditSnarlDecompositionOverlay& sites;
    const AlleleSplicer& splicer;

    GraphOutParams params;

    /// The reads aligned to each strand's rebuilt allele at a top-level site.
    vector<RebuiltSiteReads> rebuilt_reads;
    /// With `--check-output`, what each strand spells across each top-level site, for the
    /// check of the called paths (see `check_graph_out`).
    vector<StrandAcross> strands_across;
};

}

#endif
