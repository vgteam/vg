#ifndef VG_ALLELE_PROPOSAL_HPP_INCLUDED
#define VG_ALLELE_PROPOSAL_HPP_INCLUDED

/** \file
 * A new allele for one strand of a site, as a proposer makes it and the commit enters it.
 */

#include <cstddef>
#include <map>
#include <optional>
#include <string>
#include <vector>

#include <vg/vg.pb.h>

#include "materialized_site.hpp"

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
    /// The allele in the graph: a walk from the site's first bound node to its last, and
    /// changes to the bases of its steps so that it spells `allele` between the bounds (see
    /// `CandidateAlleles::edits`). The changes are empty where the walk spells `allele`. There
    /// is no walk where the allele is given by its bases alone (see `add_sequence_allele`).
    optional<Traversal> walk;
    vector<AlleleEdit> edits;
    /// The reads of the site and its flanks, each aligned to the allele with its flanks, by
    /// read name. It is empty where the reads are scored against `allele` by their bases.
    map<string, vector<Alignment>> realigned;
};

}

#endif
