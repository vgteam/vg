#ifndef VG_ASSEMBLY_PROPOSER_HPP_INCLUDED
#define VG_ASSEMBLY_PROPOSER_HPP_INCLUDED

/** \file
 * The proposer that assembles the reads of each strand of a large top-level site that too few
 * reads span.
 */

#include <cstddef>
#include <iostream>
#include <string>
#include <unordered_set>
#include <vector>

#include "allele_proposal.hpp"
#include "allele_splicer.hpp"
#include "external_program.hpp"
#include "proposal_parts.hpp"

namespace vg::multipass {

using namespace std;

/// The settings of the assembly proposer.
struct AssemblyOptions {
    /// Whether the proposer runs.
    bool enabled = false;
    /// The assembler: a path, or a name looked up on PATH.
    string assembler = "hifiasm";

    /// A top-level site is assembled where a strand is called as this many bases or more
    /// between its bounds, and too few reads span it for read consensus.
    static constexpr size_t min_called = 8000;
    /// A strand's reads are those with a record that has `min_window_bases` bases or more on
    /// the nodes the strand's walk takes within `flank` bases of the site, on either strand.
    static constexpr size_t flank = 300000;
    static constexpr size_t min_window_bases = 1000;
    /// The region's reads, those with a record on the nodes either strand's walk takes within
    /// this many bases of the site, are aligned to each new allele with this many bases of its
    /// strand on either side.
    static constexpr size_t realign_flank = 100000;
    /// The arguments giraffe aligns the region's reads with, besides its indexes, as suit the
    /// reads.
    vector<string> giraffe_arguments{"-b", "r10"};
};

/// What the assembly proposer did, for its report.
struct AssemblyCounts {
    /// Top-level sites given to the proposer.
    size_t sites = 0;
    /// Read sets written: one per strand, or one for both strands of a site whose strands take
    /// one walk.
    size_t read_sets = 0;
    /// Strands given an allele cut out of their assembly.
    size_t alleles = 0;
    /// Strands left as called: the assembler failed, or no allele could be cut out.
    size_t refused = 0;
    /// Strands whose allele is their called allele with pieces cut out at the sites under the
    /// site, where it could not be cut out at the site's own bounds.
    size_t composites = 0;
};

/**
 * The proposer that builds a new allele for each strand of a top-level site by assembling the
 * strand's reads.
 *
 * It is given the top-level sites that too few reads span for read consensus and that have a
 * strand called as `AssemblyOptions::min_called` bases or more.
 *
 * ## The reads of a strand
 *
 * A strand's whole called walk is the walk it takes across every top-level site of its contig.
 * A node is the strand's own where the strand's whole walk visits it and the other strand's
 * does not. The window of a strand is the nodes its walk takes from `flank` bases before the
 * site's start bound ends to `flank` bases after its end bound starts, counted along that walk:
 * along the reference path between top-level sites, and along the strand's walk across each.
 *
 * A read is taken where one of its records has `min_window_bases` bases or more on the nodes of
 * the two strands' windows, each node counted once with all its bases. It goes to the strand
 * that has more bases of the read's own nodes, summed over the records that take it; with none,
 * or a tie, it goes to both. Where the two strands take one walk across the site, both strands
 * have one set: every read taken. A read is written whole, with the bases its alignment leaves
 * unaligned at either end.
 *
 * ## The region's reads
 *
 * The reads with a record on the nodes either strand's walk takes within
 * `AssemblyOptions::realign_flank` bases of the site are aligned with giraffe, as another run of
 * this program, to each strand's new allele with that many bases of the strand on either side
 * (`realign_reads`), so that each read can be scored against a new allele by an alignment to it
 * (`AlleleProposal::realigned`). Where that fails, the site keeps no new allele.
 *
 * ## The allele
 *
 * Each read set is assembled with hifiasm, and the strand's allele is cut out of the primary
 * contigs. The start bound is found by a probe: the strand's bases up to the end of the start
 * bound node, the fewest of 64, 128, and so on doubling to 4096, that occur once in a contig in
 * either orientation. The end bound is found likewise from the start of the end bound node. The
 * allele is the contig's bases between the two, read the way the probes read. A strand is left
 * as called where the assembler fails, or two contigs give different alleles. Where no contig
 * holds both bounds in one orientation and in order, the strand's allele is what it is called as,
 * with the allele of each site under the site that can be cut out of the contigs at that site's
 * own bounds in its place (`composite`), and it is left as called where none can.
 */
class AssemblyProposer {
public:
    using Parts = ProposalParts;

    /// Set the proposer's settings.
    void set_options(const AssemblyOptions& new_options) { options = new_options; }

    /// Get the proposer's settings.
    const AssemblyOptions& get_options() const { return options; }

    /// Return whether the proposer runs.
    bool enabled() const { return options.enabled; }

    /// Get what the proposer did.
    const AssemblyCounts& counts() const { return counted; }

    /// Return whether a strand of the top-level site `site` is called as
    /// `AssemblyOptions::min_called` bases or more between its bounds.
    bool long_enough(const Parts& parts, const AlleleSplicer& splicer,
                     const StagedSite& site) const;

    /**
     * Assemble the reads of each strand of each of `sites`, and propose the alleles cut out of
     * the assemblies.
     *
     * @param top_level The top-level sites with a phase and a call, whose strand walks make up
     * the strands' whole walks.
     * @return The proposals of each site that has any, as a run of one whose member is its index
     * in `sites`. They have no walk.
     */
    vector<SiteProposals> propose(const Parts& parts, const AlleleSplicer& splicer,
                                  const vector<StagedSite*>& top_level,
                                  const vector<StagedSite*>& sites);

private:
    /// The strands' walks across the top-level sites of a contig.
    struct StrandWalks;
    /// One strand's walk through and around a site.
    struct Window;

    /// Return the window of strand `strand` at `site`, or nothing where the strand does not
    /// cross the site.
    optional<Window> window_of(const Parts& parts, const AlleleSplicer& splicer,
                               const StrandWalks& walks, const StagedSite& site,
                               int strand) const;

    /// One site's work, from its read sets to its alleles.
    struct SiteWork;

    /// Write the reads of each strand of `site` to a directory of its own, or return nothing
    /// where neither strand crosses it.
    optional<SiteWork> prepare(const Parts& parts, const AlleleSplicer& splicer,
                               const StrandWalks& walks, const StagedSite& site);

    /// Assemble the reads of read set `set` of `work` in its directory.
    void assemble_set(SiteWork& work, size_t set) const;

    /// Cut each strand's allele of `work` out of its assembly, place it, align the region's
    /// reads to it, and add it to `proposals`.
    void finish(const Parts& parts, const AlleleSplicer& splicer, SiteWork& work,
                vector<AlleleProposal>& proposals);

    /// Align `region`, the records of the reads of `site`'s region, to each of `site`'s
    /// proposals in `proposals` with flanks from `windows`, and set their `realigned`. Remove the
    /// site's proposals where that fails.
    void realign(const Parts& parts, const StagedSite& site, const optional<Window> (&windows)[2],
                 const vector<Alignment>& region, vector<AlleleProposal>& proposals) const;

    /**
     * Return the bases between `site`'s bounds that the strand of `window` is called as, with the
     * bases between the bounds of each site under it, where the strand's walk visits both, put
     * in as the contigs of `contigs` give them, cut out between probes taken from the strand's
     * bases as at the site itself. A site under one put in is passed over. Return nothing, and
     * set `why`, where no site can be cut out.
     */
    optional<string> composite(const Parts& parts, const AlleleSplicer& splicer,
                               const StagedSite& site, const Window& window,
                               const map<string, string>& contigs, string& why) const;

    AssemblyOptions options;
    AssemblyCounts counted;
};

}

#endif
