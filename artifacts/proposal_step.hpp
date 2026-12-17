#ifndef VG_PROPOSAL_STEP_HPP_INCLUDED
#define VG_PROPOSAL_STEP_HPP_INCLUDED

/** \file
 * The step of the read-likelihood caller that puts the alleles a proposer builds into the calls.
 */

#include <functional>
#include <iostream>
#include <optional>
#include <unordered_map>
#include <vector>

#include "allele_proposal.hpp"
#include "assembly_proposer.hpp"
#include "read_consensus_step.hpp"

namespace vg::multipass {

using namespace std;

/// Return the bases `sequence` has between its first `before` and its last `after`, or nothing
/// if it has fewer bases than those.
optional<string> bases_between(const string& sequence, size_t before, size_t after);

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

/// What the commit did, for the report.
struct CommitCounts {
    /// Runs of several snarls that were treated: each is to become one site.
    size_t runs_treated = 0;
    /// Those that became one site.
    size_t runs_merged = 0;
    /// Snarls that gained an allele, and sites made of a run.
    size_t sites_changed = 0;
    /// Those whose chosen genotype has a proposed allele, after the last linkage pass.
    size_t sites_called = 0;
    /// Proposed alleles entered as the walk their strand takes across the site, with changes to
    /// its steps.
    size_t threaded = 0;
    /// Those entered as their bases between the bounds, because the strand has no walk across
    /// the site.
    size_t unspelled = 0;
    /// Assembled sites filed again, and those whose chosen genotype has an assembled allele,
    /// after the last linkage pass.
    size_t assembled_filed = 0;
    size_t assembled_called = 0;
};

/**
 * The step that puts proposed alleles into the calls.
 *
 * It runs after the first linkage pass and read phasing. Dispatch chooses the staged sites each
 * proposer is given, once, before either runs. There are two proposers: the read-consensus step
 * (`ReadConsensusStep`), which proposes alleles for runs of snarls, and the assembly proposer
 * (`AssemblyProposer`), which proposes alleles for top-level sites.
 *
 * Assembly is given the top-level sites read consensus cannot take (`ReadConsensusStep::spanned`)
 * and runs first. Read consensus is then given every snarl with a phase and a call except the
 * sites that keep an assembled allele and the sites under them.
 *
 * The commit has two parts. While the proposer's thread still holds the reads it fetched for a
 * run, `build_site` makes the run's one site, with the reference across the run, what each
 * strand is called as and each proposal as its alleles, and genotypes it. Once every run is
 * done, `commit` files each site in place of its run's first member, in the order of the first
 * members, and removes the other members, the sites under them and the edit sites between them.
 * The caller then runs the linkage pass and read phasing again.
 */
class ProposalStep {
public:
    using Parts = ProposalParts;

    /// Fill `called` with what each strand is called as across `run`, of `sites`: its called
    /// sequence at each member, with the junctions between them, where `crosses` says it
    /// crosses every member. Clear `crosses` where it does not.
    static void spell_called(const Parts& parts, const AlleleSplicer& splicer,
                             const vector<StagedSite*>& sites, const SiteRun& run,
                             string (&called)[2], bool (&crosses)[2]);

    /// The staged sites the proposers are given.
    struct Dispatched {
        /// The snarls with a phase and a call: the top-level sites and then the nested ones, each
        /// in the order of the lower of the IDs of a site's two boundary nodes, then the higher,
        /// then its record key. The order the sites were staged in plays no part.
        vector<StagedSite*> phased;
        /// The top-level sites with a phase and a call, where assembly is on, in the order of
        /// `phased`.
        vector<StagedSite*> top_level;
        /// The top-level sites read consensus cannot take, which assembly is given, in the order
        /// of `phased`.
        vector<StagedSite*> candidates;
        /// The place of each snarl of `phased`.
        unordered_map<const StagedSite*, size_t> order;
    };

    /// What the two selection tests select: runs of snarls for read consensus, and units of
    /// top-level sites for assembly.
    struct Selection {
        optional<ReadConsensusStep::Selection> consensus;
        AssemblyProposer::Selection assembly;
    };

    /**
     * Run read consensus's selection at `consensus_sites` and assembly's at the candidates of
     * `dispatched`, each where it is not null. Assembly is selected and proposes first, so that
     * read consensus is selected at the snarls that keep no assembled allele.
     */
    static Selection select(const Parts& parts, const AlleleSplicer& splicer,
                            ReadConsensusStep& consensus, AssemblyProposer& assembly,
                            const vector<StagedSite*>* consensus_sites,
                            const Dispatched* dispatched);

    /// Return the snarls with a phase and a call, and the sites assembly is given where it is on.
    static Dispatched dispatch(const Parts& parts, const AlleleSplicer& splicer,
                               ReadConsensusStep& consensus, const AssemblyProposer& assembly);

    /**
     * Run each proposer that is on over the sites dispatched to it, and commit the proposals of
     * read consensus.
     *
     * Never call this inside a parallel region.
     *
     * @return The number of sites filed again.
     */
    size_t run(ReadConsensusStep& consensus, AssemblyProposer& assembly, const Parts& parts);

    /// Count the sites filed again whose chosen genotype has a proposed allele, once the last
    /// linkage pass has chosen the genotypes.
    void count_called(const Parts& parts);

    /// Write the one-line report of the read-consensus step, which `proposed` counts, and of the
    /// commit of its proposals.
    void report(ostream& out, const ReadConsensusCounts& proposed) const;

    /// Write the one-line report of the assembly proposer, which `proposed` counts, and of the
    /// commit of its proposals.
    void report_assembly(ostream& out, const AssemblyCounts& proposed) const;

    /// Get what the commit did.
    const CommitCounts& counts() const { return counted; }

    /// Set whether the reads realigned to each assembled allele are kept once its site is
    /// genotyped. Writing a GAF with the reads moved onto the rebuilt alleles (`--gaf-out`) needs
    /// them, and nothing else reads them then. They are kept unless this says otherwise.
    void set_keep_realigned(bool keep) { keep_realigned = keep; }

private:
    /// Make the one site that `proposed.run`, of `sites`, becomes, with what each strand is
    /// called as across the run and each proposal as its alleles, and genotype it, into
    /// `proposed.site`. Count how each proposal is entered. Leave it without a site if no
    /// proposal is a new allele, or the site could not be genotyped. With `pin`, an assembled
    /// site's genotype is then set, each strand taking its proposal, or what it is called as
    /// where it has none, and its score is pinned to it (`ReadLikelihoodCallInfo::pinned`).
    static void build_site(const Parts& parts, const AlleleSplicer& splicer,
                           const vector<StagedSite*>& sites, const StringAlignerParams& aligner,
                           SiteProposals& proposed, bool pin = false);

    /**
     * File the site of each of `proposed` in place of its run's first member, in the order of
     * the first members, and then remove what the sites take the place of from the staged sites
     * and the linkage model.
     *
     * @return The number of sites filed.
     */
    size_t commit(const Parts& parts, const vector<StagedSite*>& sites,
                  vector<SiteProposals>& proposed);

    CommitCounts counted;
    bool keep_realigned = true;
    /// The record keys of the sites filed again with read consensus's proposals, and with
    /// assembly's.
    vector<size_t> changed;
    vector<size_t> changed_assembled;
};

}

#endif
