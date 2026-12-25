#ifndef VG_UNITTEST_PHASED_HET_SITES_HPP_INCLUDED
#define VG_UNITTEST_PHASED_HET_SITES_HPP_INCLUDED

/** \file
 * Staged heterozygous sites with the read evidence of a sample's two strands, for tests of the
 * passes that read it.
 */

#include <map>
#include <memory>
#include <string>
#include <utility>
#include <vector>

#include "../../phase_table.hpp"
#include "../../read_likelihood_caller.hpp"
#include "../../read_phasing.hpp"
#include "../../staged_site.hpp"

namespace vg {
namespace unittest {

using namespace std;

/// Staged sites of one contig, with two alleles each, and their phase.
struct PhasedHetSites {
    /// The number of reads of each strand. Reads 0 to `depth` - 1 are of strand 0.
    static constexpr size_t depth = 20;

    multipass::StagedSiteTable staged;
    multipass::PhaseTable phases;

    PhasedHetSites() { staged.start(1); }

    /// Stage a site whose reads of strand 0 fit allele `strand0_allele` and the others the other
    /// allele, the allele a read does not fit scoring `other_fit` of the one it fits.
    ///
    /// Read keys are counted from `first_read`. The phase puts allele 0 on strand 0.
    void add(size_t key, size_t position, int strand0_allele, float other_fit = 0.0F,
             uint64_t first_read = 0) {
        multipass::StagedSite site;
        site.id = "site" + std::to_string(key);
        site.record_key = key;
        site.genotype = {0, 1};
        site.score = make_unique<multipass::SiteScore>();
        site.score->genotype_lls = {{{0, 0}, -100.0}, {{0, 1}, 0.0}, {{1, 1}, -100.0}};
        auto evidence = make_unique<PhaseReadEvidence>();
        evidence->n_alleles = 2;
        evidence->allele_length = {1, 1};
        evidence->mean_read_length = 100.0F;
        for (size_t r = 0; r < 2 * depth; ++r) {
            const int fits = r < depth ? strand0_allele : 1 - strand0_allele;
            evidence->read_key.push_back(first_read + r);
            evidence->mismap.push_back(1e-4F);
            evidence->rel.push_back(fits == 0 ? 1.0F : other_fit);
            evidence->rel.push_back(fits == 1 ? 1.0F : other_fit);
        }
        site.score->phase_evidence = std::move(evidence);
        staged.add_top_level(std::move(site));
        call(key, position);
    }

    /// Phase the site `key`, with allele 0 on strand 0.
    LinkageCollector::PhaseCall& call(size_t key, size_t position) {
        LinkageCollector::PhaseCall made;
        made.record_key = key;
        made.contig = "ref";
        made.position = position;
        made.trav_first = 0;
        made.trav_second = 1;
        phases.calls().push_back(made);
        return phases.calls().back();
    }

    /// Get the staged site `key`.
    multipass::StagedSite& site(size_t key) { return *staged.by_key().at(key); }

    /// Number the phase sets of the one contig.
    static size_t phase_set_id(const string& /*contig*/, size_t phase_set) { return phase_set; }
};

}
}

#endif
