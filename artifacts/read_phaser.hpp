#ifndef VG_READ_PHASER_HPP_INCLUDED
#define VG_READ_PHASER_HPP_INCLUDED

#include <functional>
#include <string>

#include "read_phasing.hpp"
#include "phase_table.hpp"
#include "read_strand_table.hpp"
#include "staged_site.hpp"

namespace vg::multipass {

using namespace std;

/// What `set_guide_junctions` did, counted in junctions: a site with assembled alleles has one at
/// each of its two bounds.
struct GuideJunctions {
    /// Junctions set from the guides.
    size_t set = 0;
    /// Of those, the junctions whose pairing the phase had the other way round.
    size_t changed = 0;
    /// Junctions with no heterozygous site outside the bound that still calls an allele it had
    /// in the guides' phase, left as they were.
    size_t unusable = 0;
    /// Junctions the contigs crossed (see `ScaffoldEndVotes`), and those with no contig votes.
    size_t crossed = 0;
    size_t no_votes = 0;
    /// Junctions a read links across, left to the passes' phase, not counted above.
    size_t left_to_reads = 0;
    /// Junctions set with contig votes, of those set.
    size_t from_contig_votes = 0;
};

/**
 * Join each site with assembled alleles to the sites outside its bounds as its guides were, at
 * each junction no read links across: where a read of `strands` has evidence both at the site and
 * at a site of its phase set outside the bound, read phasing joined them, and the passes' phase
 * stands.
 *
 * Each assembled allele continues, at each end, the flank of the guide strand the contigs vote
 * for there: the strand it was built for, or at an end the contigs cross (see
 * `ScaffoldEndVotes`), the other one; the guides were walked in the rendered phase `frame`. At
 * each bound, the nearest heterozygous site outside it, in the site's phase set, that had a pair
 * in `frame` in the guides' phase set and still calls the allele that guide strand carried there,
 * is put on the same strand as the allele that continues it. Where it is not, every diploid site
 * of the phase set past the bound (with the site and what is inside it, at the start bound) is
 * swapped, so the sites beyond it follow, and nested strands follow their parents (see
 * `PhaseTable::swap_strands`); each swapped site is also toggled in `strands.flips()`, the sites
 * whose pair read phasing reversed, so the reads' strands follow. Each junction set is reported
 * on standard error with its contig votes, the reads of `strands` that link the site to the
 * sites outside the bound, with or against the passes' phase, and whether the passes' phase
 * stands. A site whose called alleles name no strand, or the same one, is left as it is.
 *
 * It only reorients phased genotypes, so it runs after re-genotyping, which reads the phase.
 */
GuideJunctions set_guide_junctions(StagedSiteTable& staged, PhaseTable& phases,
                                   const GuideFrame& frame, ReadStrandTable& strands);

/**
 * A phaser that orders the strands at heterozygous sites by the reads that span several sites.
 *
 * It decides which strand carries which allele at each diploid heterozygous site, and swaps the
 * strands of the linkage model's phase where the reads disagree with it (see read_phasing.hpp).
 * It does not change genotypes.
 */
class ReadPhaser {
public:
    /// Turn read phasing on or off, and set its parameters.
    void configure(bool enable, const ReadPhasingParams& settings);

    /// Return whether read phasing is on.
    bool enabled() const { return on; }

    /**
     * Re-phase `phases` from the reads of `staged`, and report what changed.
     *
     * The read evidence of each diploid heterozygous site goes to `strands.sites()`, the record
     * keys of the sites whose strands the reads swap go to `strands.flips()`, and the
     * correlations between the runs of the sites go to `strands.run_correlations()`. The swaps are
     * then made in `phases`, and carried down to the nested sites.
     *
     * This does nothing when read phasing is off or `phases` is empty. When no site has read
     * evidence, it leaves `strands.flips()` as it was, so a later round keeps an earlier round's
     * swaps.
     *
     * @param phase_set_id Returns the run-wide ID of a phase set of a contig.
     */
    void phase(StagedSiteTable& staged, PhaseTable& phases, ReadStrandTable& strands,
               const function<size_t(const string& contig, size_t phase_set)>& phase_set_id);

private:
    /// Fill `sites` with the read evidence of each diploid heterozygous site, in record order.
    ///
    /// `phase_index` is `phases.index()`.
    void collect_sites(StagedSiteTable& staged, const PhaseTable& phases,
                       const unordered_map<size_t, size_t>& phase_index,
                       vector<PhaseSite>& sites,
                       const function<size_t(const string& contig, size_t phase_set)>&
                           phase_set_id) const;

    /// Write what the last `phase()` did to standard error.
    void report() const;

    /// Whether read phasing is on.
    bool on = false;
    /// The parameters of read phasing.
    ReadPhasingParams params;
    /// What the last `phase()` did.
    ReadPhasingCounters counters;
};

}

#endif
