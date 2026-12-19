#ifndef VG_ALLELE_PROPOSAL_HPP_INCLUDED
#define VG_ALLELE_PROPOSAL_HPP_INCLUDED

/** \file
 * A new allele for one strand of a site, as a proposer makes it and the commit enters it, and the
 * alleles proposed for one site.
 */

#include <cstddef>
#include <map>
#include <optional>
#include <string>
#include <vector>

#include <vg/vg.pb.h>

#include "materialized_site.hpp"
#include "staged_site.hpp"

namespace vg::multipass {

using namespace std;

/**
 * A new allele for one strand of one staged site, with what is needed to score it.
 *
 * A proposer, such as the read-consensus step, makes it. The commit makes it an allele of the
 * site, genotypes the site again and files it in place of the old one.
 */
struct AlleleProposal {
    /// The record key of the staged site the allele is for.
    size_t record_key = 0;
    /// The strand the allele is for, 0 or 1.
    int strand = 0;
    /// The bases the allele has between the site's two bounds.
    string allele;
    /// Whether the allele was assembled from the reads of its strand, rather than built as the
    /// consensus of the reads that span the site.
    bool assembled = false;
    /// Of an assembled allele, where it keeps the bases the strand was called as because no
    /// contig is placed there.
    AlleleFill fill;
    /// The allele in the graph: a walk from the site's first bound node to its last, and
    /// changes to the bases of its steps so that it spells `allele` between the bounds (see
    /// `CandidateAlleles::edits`). The changes are empty where the walk spells `allele`. There
    /// is no walk where the allele is given by its bases alone (see `add_sequence_allele`).
    optional<Traversal> walk;
    vector<AlleleEdit> edits;
    /// The reads of the site and its flanks, each aligned to the allele with its flanks. It is
    /// null where the reads are scored against the allele by their own alignments.
    shared_ptr<const RealignedReads> realigned;
};

/**
 * Neighbouring staged sites of one chain, which become one site with the alleles proposed for
 * them, from the first one's start bound to the last one's end bound. A site on its own is a run
 * of one.
 */
struct SiteRun {
    /// The members, as indices of the sites the proposer was given, in the order of their chain.
    vector<size_t> members;
    /// The nodes from each member's end bound to the next member's start bound, both included.
    /// It is the one node where the two share a bound.
    vector<vector<handle_t>> junctions;
};

/// The alleles proposed for one run, and the site the commit makes of them.
struct SiteProposals {
    SiteRun run;
    /// The record keys of the edit sites inside the nodes between the members, which the site
    /// takes the place of.
    vector<size_t> edits_between;
    /// The proposals, each for the first member's record key.
    vector<AlleleProposal> proposals;
    /// What each strand is called as across the run, where the proposer gives it, as the walk
    /// the strand takes with changes to its steps; otherwise the commit spells it.
    vector<AlleleProposal> called;
    /// The site with the proposals as alleles, genotyped, once the commit has made it.
    optional<StagedSite> site;
    /// The proposals the site has as a walk with changes, and as bases alone.
    size_t threaded = 0;
    size_t unspelled = 0;
};

}

#endif
