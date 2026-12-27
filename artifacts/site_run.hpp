#ifndef VG_SITE_RUN_HPP_INCLUDED
#define VG_SITE_RUN_HPP_INCLUDED

#include <cstddef>
#include <functional>
#include <optional>
#include <string>
#include <unordered_map>
#include <vector>

#include "allele_proposal.hpp"
#include "allele_splicer.hpp"
#include "phase_table.hpp"
#include "proposal_parts.hpp"
#include "staged_site.hpp"
#include "string_aligner.hpp"
#include "../src/handle.hpp"

/** \file
 * What a run of neighbouring staged sites spells, and whether it can be one site (see `SiteRun`).
 * The proposers and the commit of their proposals share it.
 */

namespace vg::multipass {

using namespace std;

/// Return the bases `sequence` has between its first `before` and its last `after`, or nothing
/// if it has fewer bases than those.
optional<string> bases_between(const string& sequence, size_t before, size_t after);

/// Return the bases `walk` has between its first node and its last, or nothing if it has fewer
/// bases than those two nodes. The walk has a node.
optional<string> walk_interior(const HandleGraph& graph, const Traversal& walk);

/// Return the walk across `run` that takes the walk `pick` names at each member, of `sites`, or
/// nothing if it names none at one of them.
optional<Traversal> join_walks(const vector<StagedSite*>& sites, const SiteRun& run,
                               const function<optional<int>(const StagedSite&)>& pick);

/// Give `allele` the walk `walk` where that spells its bases between its first and last node,
/// and `walk` with changes to its steps where it does not. Leave it with no walk where there is
/// no `walk`, or the bases cannot be aligned to it with `aligner`.
void place_on_walk(const HandleGraph& graph, const optional<Traversal>& walk,
                   const StringAlignerParams& aligner, AlleleProposal& allele);

/// Return whether one phase orders the strands of `a` and `b`: their render phases in `phases`
/// have one contig, phase set, ploidy and nested strand.
bool same_phase(const PhaseTable& phases, const StagedSite& a, const StagedSite& b);

/// Return whether the members of `run`, of `sites`, can be one site: each is placed on the
/// reference and in the nesting tree as the first is, with its ploidy, and has a reference
/// allele where a reference path visits it.
bool placed_alike(const vector<StagedSite*>& sites, const SiteRun& run);

/// Add to `found` the record key of each edit site of `edits_on` (by node ID) inside a node of
/// the junctions of `run`, each once, and return whether a change is called at one of them: its
/// render phase, or its genotype where it has none, has an allele other than its reference one.
/// Where `unphased` is given, add to it the number of those edit sites found with a change called
/// and no render phase.
bool edits_between(const HandleGraph& graph, const PhaseTable& phases,
                   const unordered_map<nid_t, vector<const StagedSite*>>& edits_on,
                   const SiteRun& run, vector<size_t>& found, size_t* unphased = nullptr);

/// Fill `called` with what each strand is called as across `run`, of `sites`: its called
/// sequence at each member, with the junctions between them, where `crosses` says it
/// crosses every member. Clear `crosses` where it does not.
void spell_called(const ProposalParts& parts, const AlleleSplicer& splicer,
                  const vector<StagedSite*>& sites, const SiteRun& run, string (&called)[2],
                  bool (&crosses)[2]);

}

#endif
