#ifndef VG_STAGED_SITE_EMITTER_HPP_INCLUDED
#define VG_STAGED_SITE_EMITTER_HPP_INCLUDED

#include <atomic>
#include <cstddef>
#include <cstdint>
#include <map>
#include <mutex>
#include <string>
#include <unordered_map>
#include <unordered_set>
#include <vector>

#include "Variant.h"

#include "allele_splicer.hpp"
#include "assembly_marks.hpp"
#include "block_records.hpp"
#include "edit_snarl_decomposition_overlay.hpp"
#include "flat_record_planner.hpp"
#include "genotype_linker.hpp"
#include "phase_table.hpp"
#include "read_likelihood_caller.hpp"
#include "read_strand_table.hpp"
#include "record_renderer.hpp"
#include "staged_site.hpp"
#include "../src/handle.hpp"
#include "../src/site_emitter.hpp"
#include "../src/sorted_vcf_writer.hpp"

/** \file
 * Writes the records of a staged site.
 */

namespace vg::multipass {

using namespace std;

/**
 * The writer of the record of a staged site.
 *
 * It finds the staged site of each called site by its ID, among the sites the render is
 * writing. It does symbolic collapsing with nested calling, phasing from the linkage model,
 * block records, the quality fields of a genotype the linkage model moved, and telling the
 * linkage model the site's allele numbering. Each does nothing when its part is turned off.
 *
 * Threads can write different sites at once.
 */
class StagedSiteEmitter : public SiteEmitter {
public:
    /// What the emitter reads, and the writer its records go to. Nothing is owned, and all of it
    /// must outlive the emitter.
    struct Parts {
        const PathPositionHandleGraph& graph;
        const EditSnarlDecompositionOverlay& sites;
        /// Writes its fields into each record.
        ReadLikelihoodSnarlCaller& genotyper;
        const AlleleSplicer& splicer;
        /// It is told which sites have a line.
        const GenotypeLinker& linker;
        const PhaseTable& phase_table;
        const ReadStrandTable& read_strands;
        /// The staged sites the render writes, by record key.
        const unordered_map<size_t, StagedSite*>& rendered_sites;
        const FlatRecordPlanner& flat_records;
        const BlockRecordWriter& block_records;
        const AssemblyMarks& assembly_marks;
        const string& sample_name;
        SortedVCFWriter& output;
    };

    /// Which parts are on. See the settings of `MultiPassCaller` of the same names.
    struct Options {
        bool nested_calling = false;
        bool flatten_records = false;
        bool emit_phasing = false;
        /// Whether to keep the records written with no phase, for `take_unphased_records`.
        bool keep_unphased = false;
        /// Whether sites can have alleles built from the reads, and alleles assembled from them.
        bool consensus_alleles = false;
        bool assembled_alleles = false;
        /// The GQN below which a record whose GQN is recomputed gets FILTER `lowconf`, or 0.
        double min_confidence = 0.0;
    };

    /// Make an emitter with every part off.
    explicit StagedSiteEmitter(const Parts& parts);

    /// Turn on the parts `new_options` says. Call it before writing a site.
    void configure(const Options& new_options) { options = new_options; }

    /// Add to the output the header lines of the fields the emitter writes, INFO/OP among them with
    /// `off_panel`. Call it after `configure`.
    void add_header_lines(bool off_panel);

    /// Write the records of a staged site at `genotype`, during the render, and return how they
    /// numbered its alleles, or nothing where the site got no line.
    RecordRenderer::WrittenAlleles write_site(StagedSite& site, const vector<int>& genotype);

    /// Take the record keys of the phased sites whose records claim no phase.
    unordered_set<size_t> take_unphased_records() { return std::move(unphased_records); }

    /// Report the phases and quality fields refused by the records, if any was, to stderr.
    void report_declined() const;

protected:
    bool same_as_reference(const CalledSite& site, int trav) override;
    int64_t phase(const CalledSite& site, const vector<int>& genotype,
                  const map<int, int>& trav_to_allele, string& gt) override;
    bool withholds_record(const CalledSite& site) override;
    int write_blocks(const PathPositionHandleGraph& site_graph, const CalledSite& site,
                     const SiteRecord& record) override;
    void finish_record(const CalledSite& site, SiteRecord& record) override;
    void on_site_done(const CalledSite& site, bool has_line) override;

private:
    /// Get the staged site that the render is writing as `site`.
    const StagedSite& rendered_site(const CalledSite& site) const;

    /// Give `record` the quality fields of its chosen genotype, if the linkage model moved its
    /// site's genotype (see ReadLikelihoodSnarlCaller::rewrite_quality_for_chosen_genotype).
    void finish_moved_record(vcflib::Variant& record);

    /// Return true if walk `trav_idx` of `site` takes the same route through the site as the
    /// reference walk and differs only inside child chains.
    ///
    /// Return false when nested calling is off.
    bool is_symbolically_reference(const StagedSite& site, int trav_idx, int ref_trav_idx) const;

    /**
     * Phase a record's genotype from the linkage model's phase call for the site.
     *
     * Replace `gt` with the phased genotype, and return the phase set to write as PS, or -1 for
     * none. The phased genotype must be a permutation of the record's own, so that phasing cannot
     * change a genotype. A call that is not is counted as declined, and leaves `gt` unchanged.
     */
    int64_t phase_record_genotype(size_t record_key, const vector<int>& site_genotype,
                                  const map<int, int>& trav_to_allele, string& gt);

    const PathPositionHandleGraph& graph;
    const EditSnarlDecompositionOverlay& sites;
    ReadLikelihoodSnarlCaller& genotyper;
    const AlleleSplicer& splicer;
    const GenotypeLinker& linker;
    const PhaseTable& phase_table;
    const ReadStrandTable& read_strands;
    const unordered_map<size_t, StagedSite*>& rendered_sites;
    const FlatRecordPlanner& flat_records;
    const BlockRecordWriter& block_records;
    const AssemblyMarks& assembly_marks;
    const string& sample_name;

    Options options;

    /// The number of records whose genotype the linkage model changed but which have no FORMAT
    /// fields for the sample.
    ///
    /// They keep the per-site GQ.
    std::atomic<size_t> quality_declined{0};

    /// The number of phases refused while rendering because the record's genotype was not a
    /// permutation of the phased pair.
    std::atomic<size_t> phase_declined{0};

    /// The record keys of the phased sites whose records claim no phase, where they are kept.
    std::mutex unphased_mutex;
    unordered_set<size_t> unphased_records;
};

}

#endif
