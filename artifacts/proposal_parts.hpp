#ifndef VG_PROPOSAL_PARTS_HPP_INCLUDED
#define VG_PROPOSAL_PARTS_HPP_INCLUDED

/** \file
 * The objects of the read-likelihood caller that the proposers of new alleles and their commit
 * read and write.
 */

#include "edit_snarl_decomposition_overlay.hpp"
#include "genotype_linker.hpp"
#include "phase_table.hpp"
#include "read_likelihood_caller.hpp"
#include "read_strand_table.hpp"
#include "site_read_source.hpp"
#include "staged_site.hpp"
#include "tree_genotyper.hpp"

namespace vg::multipass {

/// The objects a proposer of new alleles and the commit of its proposals read and write. None of
/// them is owned.
struct ProposalParts {
    const PathPositionHandleGraph* graph = nullptr;
    /// The overlay of sites that the staged sites' net handles are in.
    const EditSnarlDecompositionOverlay* sites = nullptr;
    /// The genotyper that called the sites, whose calculator fetches their reads.
    ReadLikelihoodSnarlCaller* genotyper = nullptr;
    /// Genotypes a site again with its added alleles.
    const TreeGenotyper* tree_genotyper = nullptr;
    /// Files a site in the linkage model again.
    const GenotypeLinker* linker = nullptr;
    StagedSiteTable* staged_sites = nullptr;
    /// The phase of each site. The step fills and then empties its render phases.
    PhaseTable* phase_table = nullptr;
    /// The strand of each read, with its sums built (`ReadStrandTable::build_lambda`).
    const ReadStrandTable* read_strands = nullptr;
    /// The reads, as the genotyper fetches them.
    const SiteReadSource* read_source = nullptr;
};

}

#endif
