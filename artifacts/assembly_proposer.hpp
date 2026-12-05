#ifndef VG_ASSEMBLY_PROPOSER_HPP_INCLUDED
#define VG_ASSEMBLY_PROPOSER_HPP_INCLUDED

/** \file
 * The proposer that assembles the reads of each strand of a top-level site that read consensus
 * cannot take and whose reads disagree with the call.
 */

#include <array>
#include <cstddef>
#include <functional>
#include <iostream>
#include <map>
#include <memory>
#include <optional>
#include <string>
#include <unordered_map>
#include <unordered_set>
#include <vector>

#include "allele_placement.hpp"
#include "allele_proposal.hpp"
#include "allele_splicer.hpp"
#include "contig_scaffold.hpp"
#include "external_program.hpp"
#include "proposal_parts.hpp"

namespace vg::multipass {

using namespace std;

/// The settings of the assembly proposer.
struct AssemblyOptions {
    /// Whether the proposer runs.
    bool enabled = false;
    /// Whether each unit's reads, contigs and cuts are reported on stderr.
    bool report = false;
    /// Where each unit's assembler directory is kept, with its site strands' bases and its reads'
    /// strands, instead of being removed; empty to remove it.
    string keep_directory;
    /// Whether each strand's reads are assembled apart, instead of all of a unit's reads
    /// together.
    bool per_strand = false;
    /// The assembler, found on PATH: it is run on ONT reads.
    static constexpr const char* assembler = "hifiasm";
};

/// What the assembly proposer did, for its report.
struct AssemblyCounts {
    /// Top-level sites given to the proposer, and those its reads select.
    size_t sites = 0;
    size_t selected = 0;
    /// Groups of selected sites whose read windows overlap, each assembled once.
    size_t units = 0;
    /// Assemblies run: one per unit with reads, or, where each strand's reads are assembled apart,
    /// one per strand of a unit with reads.
    size_t assemblies = 0;
    /// Haplotype contigs the assemblies gave.
    size_t contigs = 0;
    /// For each unit, a line on its contigs and whether a read spans the unit.
    vector<string> unit_lines;
    /// Site strands with an allele scaffolded from their assembly and placed on the called walk,
    /// and those of them kept, at a site where a strand's allele has a large indel, and dropped.
    size_t alleles = 0;
    size_t kept = 0;
    size_t dropped = 0;
    /// Site strands with no allele: the assembler failed, no contig gives the allele a base, or
    /// the allele could not be placed.
    size_t refused = 0;
    /// Sites whose reads could not be aligned to their kept alleles, which keep none.
    size_t realign_failed = 0;
};

/// The visits of one read to the steps of a walk, by step index, and the steps at which it has
/// a large indel.
struct ReadMarks {
    vector<size_t> visited;
    vector<size_t> events;
};

/**
 * Return the share of the reads over one stretch of `window` bases of a walk whose steps have
 * `step_lengths` bases that have a large indel there: in the stretch where most of `reads` have
 * one, that number over the number of reads that visit a step of the stretch. Return 0 where no
 * read has one.
 */
double local_share(const vector<size_t>& step_lengths, const vector<ReadMarks>& reads,
                   size_t window);

/// Return the steps of `aln`'s path, by mapping index, at which it has an insertion or a
/// deletion of `LARGE_INDEL_MIN_LENGTH` bases or more, an unaligned end among them.
vector<size_t> large_indel_mappings(const Alignment& aln);

/// Return which strands of a site a read counts on when the site is selected: the strand the
/// read strand table puts it on (`ReadStrandTable::read_strand_of`, `strand`), where that is in
/// the site's phase set `phase_set`, and otherwise both. A strand the site has no window for
/// (`has`) counts no read.
array<bool, 2> read_sets_of(const optional<pair<int, size_t>>& strand, size_t phase_set,
                            const array<bool, 2>& has);

/// Return whether each strand's reads of a unit are assembled apart, where that is asked for
/// (`per_strand`): where the unit, with the phase set `phase_set` and the strands `has`, does
/// not have both strands with no phase set, in which case its reads cannot be told apart.
bool assembled_apart(bool per_strand, size_t phase_set, const array<bool, 2>& has);

/// Return whether `placed` changes the walk by an insertion or deletion of
/// `LARGE_INDEL_MIN_LENGTH` bases or more.
bool has_large_change(const Placement& placed);

/// Return which strands of a site, each with its allele's placement on its called walk where it
/// has one, and whether the allele `differs` from the bases the strand is called as, get their
/// allele proposed: where either placement has a large indel, each strand whose allele differs;
/// otherwise neither. Read consensus no longer takes a site that is made again with an assembled
/// allele, so the other strand needs its own.
array<bool, 2> strands_to_propose(const array<optional<Placement>, 2>& placed,
                                  const array<bool, 2>& differs);

/// Visit the steps that strand `strand` takes after `from`, reading on the way `from` faces:
/// along the reference path `path`, with the strand's allele of each edit site of `edits_on`
/// on it, and along the strand's walk across each top-level site of `entered` that it enters,
/// other than `left`. Visit each step's node, read the way the walk reads it, and its bases,
/// until `visit` returns false or the path ends. The path nodes that edit sites cover give
/// their bases with the last of them.
void walk_on(const PathPositionHandleGraph& graph, const AlleleSplicer& splicer,
             const unordered_map<handle_t, pair<const StagedSite*, bool>>& entered,
             const unordered_map<nid_t, vector<const StagedSite*>>& edits_on, path_handle_t path,
             handle_t from, int strand, const StagedSite* left,
             const function<bool(handle_t, const string&)>& visit);

/**
 * The proposer that builds a new allele for each strand of a top-level site by assembling the
 * strand's reads.
 *
 * It is given the top-level sites that read consensus cannot take: too few reads span them, or
 * a strand is called as more bases than the scorer aligns of a read.
 *
 * ## Which sites
 *
 * A read counts on the strands `read_sets_of` gives. A site is selected
 * where, on either strand, enough of the strand's reads have a large indel or
 * an unaligned end inside the site in one stretch of its called walk (`local_share`,
 * `min_share`). The selected sites whose read windows (below) share a node are
 * one unit, assembled once.
 *
 * ## The reads of a strand
 *
 * The window of a strand at a site is the nodes its walk takes from `flank` bases
 * before the site's start bound ends to `flank` bases after its end bound starts, counted along
 * that walk: along the reference path between top-level sites, and along the strand's walk
 * across each. A unit's window is its sites' windows together.
 *
 * A read is taken where its one record has `min_window_bases` bases or more on the nodes of the
 * unit's window, each node counted once with all its bases, whatever its strand. The reads the
 * read source drops for their mapping quality alone (`SiteReadSource::for_each_read_below_floor`)
 * are taken the same way where no record of theirs passes; they are assembled and scored
 * nowhere. A read is written whole, with the bases its alignment leaves unaligned at either end.
 *
 * ## The allele
 *
 * The unit's reads are assembled once with hifiasm. Its haplotype contigs, those of
 * `asm.bp.hap1.p_ctg.gfa` and `asm.bp.hap2.p_ctg.gfa` together, are laid along each site's two
 * strands by `scaffold_alleles`, which gives each contig a strand and builds each strand's
 * allele between the site's bounds from the contigs of that strand, with the strand's called
 * bases filling where no contig reaches. Where each strand's reads are assembled apart
 * (`AssemblyOptions::per_strand`), a strand's reads are those `read_sets_of` puts on it, with
 * the unit's phase set, and the primary contigs of each strand's assembly (`asm.bp.p_ctg.gfa`)
 * serve that strand; a read with no strand in that phase set, which includes every read below
 * the mapping quality floor, goes to both strands' assemblies. A unit with both strands whose
 * sites do not all share one phase set cannot have its reads told apart, and is assembled as
 * if they were not asked apart, the scaffolder giving its contigs their strands. A site strand is refused where the assembler fails,
 * where no contig gives its allele a base, or where the allele cannot be placed on the strand's
 * called walk. Where either strand's allele changes its walk by a large indel
 * (`has_large_change`), each strand's allele that differs from the bases the strand is called as
 * (its steps' bases) is kept; where neither does, none is. A site that is not made again with a
 * kept allele is left to read consensus as if it had not been given to the proposer.
 *
 * ## The region's reads
 *
 * The reads with a record on the site's nodes, which are the reads scored there, are aligned,
 * each with its records on the nodes either strand's walk takes within
 * `realign_flank` bases of the site, with giraffe, as another run of
 * this program, to each kept allele with that many bases of the strand on either side
 * (`realign_reads`), so that each read can be scored against a new allele by an alignment to it
 * (`AlleleProposal::realigned`). Where that fails, the site keeps no new allele.
 */
class AssemblyProposer {
public:
    using Parts = ProposalParts;

    /// Set the proposer's settings.
    void set_options(const AssemblyOptions& new_options) { options = new_options; }

    /// Return whether the proposer runs.
    bool enabled() const { return options.enabled; }

    /// Get what the proposer did.
    const AssemblyCounts& counts() const { return counted; }

    /// What a selection holds.
    struct Selected;
    /// The sites selected and their units, from `select` to `propose`.
    class Selection {
    public:
        Selection();
        Selection(Selection&&) noexcept;
        Selection& operator=(Selection&&) noexcept;
        ~Selection();

    private:
        friend class AssemblyProposer;
        unique_ptr<Selected> held;
    };

    /**
     * Select among `sites` those whose reads show a large indel, and group them into units.
     *
     * @param top_level The top-level sites with a phase and a call, whose strand walks make up
     * the strands' whole walks.
     */
    Selection select(const Parts& parts, const AlleleSplicer& splicer,
                     const vector<StagedSite*>& top_level, const vector<StagedSite*>& sites);

    /**
     * Assemble the units of `selection`, made by `select` from `sites`, and propose the alleles
     * kept.
     *
     * @return The proposals of each site that keeps any, as a run of one whose member is its
     * index in `sites`.
     */
    vector<SiteProposals> propose(const Parts& parts, const vector<StagedSite*>& sites,
                                  Selection&& selection);

private:
    /// The strands' walks across the top-level sites of a contig.
    struct StrandWalks;
    /// One strand's walk through and around a site.
    struct Window;
    /// The selected sites whose read windows share a node, from their reads to their alleles.
    struct Unit;
    /// An assembly of a unit's reads.
    struct Assembly;

    /// Return the window of strand `strand` at `site`, or nothing where the strand does not
    /// cross the site.
    optional<Window> window_of(const Parts& parts, const AlleleSplicer& splicer,
                               const StrandWalks& walks, const StagedSite& site,
                               int strand) const;

    /// Return the larger of the two strands' `local_share` at `site`, from the reads on it.
    double share_at(const Parts& parts, const AlleleSplicer& splicer, const StagedSite& site,
                    double (&shares)[2]) const;

    /// Write the reads of `unit` to a directory of its own.
    void prepare(const Parts& parts, const vector<StagedSite*>& sites, Unit& unit);

    /// Assemble the reads of `assembly`, one of a unit's, in its directory.
    void assemble(Assembly& assembly) const;

    /// Build each site strand's allele of `unit` from its assembly, place it, keep it where it
    /// has a large indel, and align the region's reads to the site's kept alleles. Add each
    /// site's kept proposals to `proposed`.
    void finish(const Parts& parts, const vector<StagedSite*>& sites, Unit& unit,
                vector<SiteProposals>& proposed);

    /// Return the records of the reads that can be scored at `site` against an allele aligned to
    /// with flanks from `windows`: every record on the nodes either strand's walk takes within
    /// `realign_flank` bases of the site, of each read with a record on the
    /// site's nodes.
    vector<Alignment> region_of(const Parts& parts, const StagedSite& site,
                                const array<optional<Window>, 2>& windows) const;

    /// Align `region`, the records of the reads of `site`'s region, to each of `site`'s
    /// proposals in `proposals` with flanks from `windows`, and set their `realigned`. Remove the
    /// site's proposals where that fails.
    void realign(const Parts& parts, const StagedSite& site,
                 const array<optional<Window>, 2>& windows, const vector<Alignment>& region,
                 vector<AlleleProposal>& proposals);

    AssemblyOptions options;
    AssemblyCounts counted;
};

}

#endif
