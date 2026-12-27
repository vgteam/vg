#ifndef VG_FLAT_RECORD_PLANNER_HPP_INCLUDED
#define VG_FLAT_RECORD_PLANNER_HPP_INCLUDED

#include <cstddef>
#include <unordered_map>
#include <unordered_set>
#include <utility>
#include <vector>

#include "allele_splicer.hpp"
#include "block_records.hpp"
#include "edit_snarl_decomposition_overlay.hpp"
#include "genotype_linker.hpp"
#include "linkage_collector.hpp"
#include "phase_table.hpp"
#include "read_strand_table.hpp"
#include "staged_site.hpp"
#include "../src/handle.hpp"
#include "../src/sorted_vcf_writer.hpp"

/** \file
 * Decides which sites are written as flat records, in which runs, and aligns the runs.
 */

namespace vg::multipass {

using namespace std;

/// Return whether `phase` orders the two strands of its site, so that the site's record claims a
/// phase.
bool orders_strands(const LinkageCollector::PhaseCall& phase, const ReadStrandTable& read_strands,
                    const AlleleSplicer& splicer);

/**
 * The planner of the flat records: the base-level differences of each strand from the reference,
 * over a run of neighbouring sites (see `BlockRecordWriter::write_flat`).
 *
 * `plan` gives each site of a run its part of the run's records, in `StagedSite::flat`. It runs
 * once the phase is final and the splicer is indexed, and before any site is rendered.
 */
class FlatRecordPlanner {
public:
    /// What the planner reads. Nothing is owned, and all of it must outlive the planner.
    struct Parts {
        const PathPositionHandleGraph& graph;
        const EditSnarlDecompositionOverlay& sites;
        const AlleleSplicer& splicer;
        const GenotypeLinker& linker;
        const PhaseTable& phase_table;
        const ReadStrandTable& read_strands;
        /// The staged sites the render writes, by record key.
        const unordered_map<size_t, StagedSite*>& rendered_sites;
        /// Aligns the runs, and counts them and the sites refused.
        const BlockRecordWriter& block_records;
        /// Where the records go, whose node translation names the runs.
        const SortedVCFWriter& output;
    };

    /// Make a planner that has planned nothing.
    explicit FlatRecordPlanner(const Parts& parts);

    /// Set whether the records claim phases. They do not unless this is called.
    void set_emit_phasing(bool emit) { emit_phasing = emit; }

    /**
     * Decide, before any record is written, which top-level sites are written as flat records,
     * in which runs, and so which other sites get no line.
     *
     * The line of a site nested in a site of a run, or of an edit site between two sites of a
     * run, is left out only once the run is known to align. A run of several sites that does
     * not is written as a run for each of its sites. A site alone that does not is written as
     * it is without flat records, with the sites nested in it.
     */
    void plan(StagedSiteTable& staged_sites);

    /// Return whether the records `site` has without flat records are kept out of the
    /// output: those of a site written as flat records, of a site nested in one, of an edit
    /// site between two sites of a run, and of a site under a merged site, which has no child
    /// chains and so spells its whole run.
    ///
    /// Such a site is still rendered, with its lines dropped, so that the linkage model, the
    /// anchors and the mosaic are told what they are told without flat records.
    bool withholds_lines(const StagedSite& site) const {
        if (site.flat.has_value() || withheld.contains(site.record_key)) {
            return true;
        }
        for (auto up = rendered_sites.find(site.placement.parent_record_key); up != rendered_sites.end();
             up = rendered_sites.find(up->second->placement.parent_record_key)) {
            if (sites.is_merged_site(up->second->net)) {
                return true;
            }
        }
        return false;
    }

    /// Return whether the lines of the site with `record_key` itself are left out of the output.
    bool is_withheld(size_t record_key) const { return withheld.contains(record_key); }

    /// Forget the plan, once the records are written.
    void clear() { withheld.clear(); }

private:
    /// A run of sites written together as flat records, before its strands are spelled.
    struct FlatRunPlan {
        /// The sites that write the run's records: neighbouring top-level snarls of one chain,
        /// in the order of the chain, or one top-level edit site.
        vector<StagedSite*> sites;
        /// The nodes from each site's end bound to the next site's start bound, both included.
        vector<vector<handle_t>> junctions;
        /// The top-level edit sites in the nodes of the junctions.
        vector<StagedSite*> between;
    };

    /**
     * Return whether the strands of the top-level site `site` can be spelled for flat records,
     * counting why not.
     *
     * They can where the site has a genotype and a phase whose strands carry it, and its
     * resolved reference is its reference allele, which its records are placed by.
     */
    bool can_flatten(const StagedSite& site) const;

    /**
     * Group the top-level sites `roots` into the runs that are written as flat records.
     *
     * A run is a longest series of snarls that follow each other in a chain, where at most
     * `flat_run_join_bases` bases lie in the nodes from one's end bound to the next one's start
     * bound, one phase orders the strands of all of them, the reference path reads them one
     * after another, and the run's reference has no more than `flat_run_max_bases` bases. The
     * edit sites in the nodes between two sites of a run are in the run, and two snarls with an
     * edit site between them that cannot be are in no run together. Every other site that can
     * be written as flat records is a run of its own.
     *
     * @param can Whether each site of `roots` can be written as flat records.
     */
    vector<FlatRunPlan> flat_runs(const vector<StagedSite*>& roots, const vector<char>& can) const;

    /**
     * Spell each strand along the run of `plan`, align it to the run's reference, and give each
     * site of the run, and each site that owns a record (see `flat_owners`), its part of the
     * run's records, in `StagedSite::flat`.
     *
     * A strand is spelled by the splicer, from the first site's start bound to the last site's
     * end bound, with every site of the run in it.
     *
     * @param refused Set to why not, where false is returned.
     * @return False, giving no site anything, if a strand cannot be spelled or aligned.
     */
    bool align_flat_run(const FlatRunPlan& plan, FlatRefusal& refused) const;

    /**
     * Estimate, in bases, the work of aligning the strands of `plan`. Count the junctions between
     * its sites and each site's longest allele: its walk's bases, less those its changes remove,
     * plus those they add.
     */
    size_t flat_run_bases(const FlatRunPlan& plan) const;

    /**
     * Return the site that writes each record of `run`, the flat run of `plan`, with the
     * offset in the run's reference of the first base of the site's reference allele.
     *
     * It is the innermost site at or under the run's sites whose reference allele holds the
     * record's difference, on the run's path, and whose record gives each of the `ploidy`
     * strands an allele. A difference is held where the site's reference allele has the bases
     * it replaces, or for an insertion the base on either side of it. Where several sites side
     * by side hold it, it is the site they are under. Where no site holds it, or only top-level
     * sites side by side do, it is the run's first site.
     * The record takes its quality, ID and evidence from that site's record.
     */
    vector<pair<StagedSite*, size_t>> flat_owners(const FlatRunPlan& plan, const FlatRun& run,
                                                  size_t ploidy) const;

    /// The most bases that the nodes from one site's end bound to the next site's start bound,
    /// both included, can have for the two to be in one run of flat records.
    static constexpr size_t flat_run_join_bases = 500;
    /// The most bases the reference of a run of several sites can have.
    static constexpr size_t flat_run_max_bases = 50000;

    const PathPositionHandleGraph& graph;
    const EditSnarlDecompositionOverlay& sites;
    const AlleleSplicer& splicer;
    const GenotypeLinker& linker;
    const PhaseTable& phase_table;
    const ReadStrandTable& read_strands;
    const unordered_map<size_t, StagedSite*>& rendered_sites;
    const BlockRecordWriter& block_records;
    const SortedVCFWriter& output;

    /// Whether the records claim phases.
    bool emit_phasing = false;

    /// The record keys of the sites in the render queues whose lines are kept out of the
    /// output, because the flat records of a run spell them: the sites nested in a site of the
    /// run, and the edit sites between two of its sites.
    unordered_set<size_t> withheld;
};

}

#endif
