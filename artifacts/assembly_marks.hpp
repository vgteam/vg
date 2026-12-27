#ifndef VG_ASSEMBLY_MARKS_HPP_INCLUDED
#define VG_ASSEMBLY_MARKS_HPP_INCLUDED

#include <cstddef>
#include <optional>
#include <string>
#include <unordered_map>
#include <vector>

#include "allele_splicer.hpp"
#include "block_records.hpp"
#include "edit_snarl_decomposition_overlay.hpp"
#include "no_panel.hpp"
#include "region_marks.hpp"
#include "staged_site.hpp"
#include "vcf_record.hpp"
#include "../src/handle.hpp"

/** \file
 * Collects the marks of the assembled sites, and writes them as INFO/FB and in the marks table.
 */

namespace vg::multipass {

using namespace std;

/**
 * The marks of the sites with assembled alleles: where each strand holds fill, and which sites'
 * assemblies are not used.
 *
 * `collect` reads the final phase, so it runs after the flat records are planned and before any
 * site is rendered. It collects nothing unless `enable` was called.
 */
class AssemblyMarks {
public:
    /// Make the marks of the sites of `sites`, whose strands `splicer` spells. Nothing is owned.
    AssemblyMarks(const PathPositionHandleGraph& graph, const EditSnarlDecompositionOverlay& sites,
                  const AlleleSplicer& splicer) :
        graph(graph), sites(sites), splicer(splicer) {}

    /// Collect the marks, since sites can have assembled alleles.
    void enable() { enabled = true; }

    /**
     * Before the render, add to the marks each strand of a site that the render writes with an
     * assembled allele holding fill, and each site with assembled alleles whose strands carry
     * none of them (`not_called`). Place the fill of each run of flat records on its strands, for
     * their INFO/FB.
     */
    void collect(StagedSiteTable& staged_sites);

    /// Give the record of `site`, where it has INFO/AS, INFO/FB from the fill marks of the site's
    /// strands: for each ALT, the number of its bases that lie in fill, the largest over the
    /// strands that carry it, and "." for each ALT where similar alleles were merged or a strand's
    /// allele is not spelled as its marks say.
    void add_fill_field(const StagedSite& site, SiteRecord& record) const;

    /// Return the fill of the strands of `run`, for its records' INFO/FB, or null where the
    /// records have no such field.
    const StrandFill* fill_of_run(const FlatRun& run) const;

    /// Forget what the records of the sites are given, once they are written. The runs of flat
    /// records are freed with their sites.
    void clear_sites();

    /// Write the table of marks to `path`, with the stretches of `no_panel` and the marks `unused`
    /// of the assembly proposer. Do nothing where `path` is empty.
    void write(const string& path, const optional<NoPanelMarks>& no_panel,
               const vector<RegionMark>& unused) const;

private:
    const PathPositionHandleGraph& graph;
    const EditSnarlDecompositionOverlay& sites;
    const AlleleSplicer& splicer;

    /// Whether to collect marks.
    bool enabled = false;

    /// The marks `collect` adds. The INFO/FB of each record is read from them.
    vector<RegionMark> marks;
    /// By the record key of a site, the indices in `marks` of the fill marks of its strands.
    unordered_map<size_t, vector<size_t>> fill_marks_of;
    /// The fill of each run of flat records with fill, placed on its strands.
    unordered_map<const FlatRun*, StrandFill> flat_fill;
};

}

#endif
