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
#include "external_program.hpp"
#include "proposal_parts.hpp"

namespace vg::multipass {

using namespace std;

/// The settings of the assembly proposer.
struct AssemblyOptions {
    /// Whether the proposer runs.
    bool enabled = false;
    /// The assembler, found on PATH, and how it is run: on ONT reads.
    static constexpr const char* assembler = "hifiasm";

    /// A site is assembled where, on either strand, at least this share of the strand's reads
    /// over one stretch of `signal_window` bases of its called walk have a large indel there
    /// (see `local_share`).
    static constexpr double min_share = 0.1;
    static constexpr size_t signal_window = 1000;
    /// A strand's reads are those with a record that has `min_window_bases` bases or more on
    /// the nodes the strand's walk takes within `flank` bases of the site, on either strand.
    static constexpr size_t flank = 300000;
    static constexpr size_t min_window_bases = 1000;
    /// The region's reads, those with a record on the nodes either strand's walk takes within
    /// this many bases of the site, are aligned to each new allele with this many bases of its
    /// strand on either side.
    static constexpr size_t realign_flank = 100000;
    /// The giraffe preset the region's reads are aligned with: ONT reads.
    static constexpr const char* giraffe_preset = "r10";
};

/// What the assembly proposer did, for its report.
struct AssemblyCounts {
    /// Top-level sites given to the proposer, and those its reads select.
    size_t sites = 0;
    size_t selected = 0;
    /// Groups of selected sites whose read windows overlap, each assembled once per strand.
    size_t units = 0;
    /// Read sets assembled: one per strand of a unit, or one where its strands take one walk.
    size_t read_sets = 0;
    /// Site strands with an allele cut out of their assembly and placed on the called walk, and
    /// those of them kept, at a site where a strand's allele has a large indel, and dropped.
    size_t alleles = 0;
    size_t kept = 0;
    size_t dropped = 0;
    /// Site strands with no allele: the assembler failed, no contig holds both bounds, or a
    /// bound's nearest anchor is not followed base for base to the bound.
    size_t refused = 0;
    size_t refused_at_bound = 0;
    /// Sites whose reads could not be aligned to their kept alleles, which keep none.
    size_t realign_failed = 0;
    /// The time the assemblies and the alignments to kept alleles took, and the most memory
    /// one alignment run used, in bytes.
    double assemble_seconds = 0.0;
    double realign_seconds = 0.0;
    size_t realign_peak_bytes = 0;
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

/**
 * Return the allele `contigs` give a strand between a site's bounds, where `before` is the
 * strand's bases up to the end of the start bound node, `called` what it is called as between
 * the bounds and `after` its bases from the start of the end bound node. At each bound, where the
 * nearest anchor outside it is followed base for base to the bound, the contig is cut at the
 * bound; otherwise the called bases are kept from the bound to the nearest anchor inside the
 * site, and the contig is used from there (see `AssemblyProposer`). Of several contigs, the one
 * with the longest chain of anchors is cut. Where no contig gives a cut at both bounds, set
 * `why`, and `at_bound` where an outside anchor not followed to its bound left no inside anchor
 * to fall back on, and return nothing.
 */
optional<string> anchored_cut(const string& before, const string& called, const string& after,
                              const map<string, string>& contigs, string& why, bool& at_bound);

/// Return whether `placed` changes the walk by an insertion or deletion of
/// `LARGE_INDEL_MIN_LENGTH` bases or more.
bool has_large_change(const Placement& placed);

/// Return which strands of a site, each with its allele's placement on its called walk where it
/// has one, get their allele proposed: where either placement has a large indel, each strand
/// whose placement changes its walk; otherwise neither. Read consensus no longer takes a site
/// that is made again with an assembled allele, so the other strand needs its own.
array<bool, 2> strands_to_propose(const array<optional<Placement>, 2>& placed);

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
 * A site is selected where, on either strand, enough of the strand's reads have a large indel or
 * an unaligned end inside the site in one stretch of its called walk (`local_share`,
 * `AssemblyOptions::min_share`). The selected sites whose read windows (below) share a node are
 * one unit, assembled once per strand.
 *
 * ## The reads of a strand
 *
 * A strand's whole called walk is the walk it takes across every top-level site of its contig.
 * A node is the strand's own where the strand's whole walk visits it and the other strand's
 * does not. The window of a strand at a site is the nodes its walk takes from `flank` bases
 * before the site's start bound ends to `flank` bases after its end bound starts, counted along
 * that walk: along the reference path between top-level sites, and along the strand's walk
 * across each. A unit's window is its sites' windows together.
 *
 * A read is taken where one of its records has `min_window_bases` bases or more on the nodes of
 * the unit's window, each node counted once with all its bases. It goes to the strand that has
 * more bases of the read's own nodes, summed over the records that take it; with none, or a
 * tie, it goes to both. Where the two strands take one walk across every site of the unit, both
 * strands have one set: every read taken. A read is written whole, with the bases its alignment
 * leaves unaligned at either end.
 *
 * ## The allele
 *
 * Each read set is assembled with hifiasm. A site strand's allele is cut out of a primary contig
 * by anchors: the 31-mers that occur once in the contig and once in the strand's bases around
 * the site, in the longest chain that goes forward in both (`chained_matches`). At each bound,
 * where the nearest anchor outside it is followed base for base to the bound, the contig is cut
 * at the bound; otherwise the strand's called bases are kept from the bound to the nearest
 * anchor inside the site, and the contig is used from there. A site strand is refused where the
 * assembler fails or gives no primary contig, where no contig gives a cut at both bounds, or
 * where the allele cannot be placed on the called walk. The allele is placed on the strand's
 * called walk. Where either strand's allele changes its walk by a large indel
 * (`has_large_change`), each strand's allele that differs from its called walk is kept; where
 * neither does, none is. A site that is not made again with a kept allele is left to read
 * consensus as if it had not been given to the proposer.
 *
 * ## The region's reads
 *
 * The reads with a record on the site's nodes, which are the reads scored there, are aligned,
 * each with its records on the nodes either strand's walk takes within
 * `AssemblyOptions::realign_flank` bases of the site, with giraffe, as another run of
 * this program, to each kept allele with that many bases of the strand on either side
 * (`realign_reads`), so that each read can be scored against a new allele by an alignment to it
 * (`AlleleProposal::realigned`). Where that fails, the site keeps no new allele.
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
    /// The selected sites whose read windows share a node, from their read sets to their
    /// alleles.
    struct Unit;

    /// Return the window of strand `strand` at `site`, or nothing where the strand does not
    /// cross the site.
    optional<Window> window_of(const Parts& parts, const AlleleSplicer& splicer,
                               const StrandWalks& walks, const StagedSite& site,
                               int strand) const;

    /// Return the larger of the two strands' `local_share` at `site`, from the reads on it.
    double share_at(const Parts& parts, const AlleleSplicer& splicer, const StrandWalks& walks,
                    const StagedSite& site, double (&shares)[2]) const;

    /// Write the reads of each strand of `unit` to a directory of its own.
    void prepare(const Parts& parts, const StrandWalks& walks,
                 const vector<StagedSite*>& sites, Unit& unit);

    /// Assemble the reads of read set `set` of `unit` in its directory.
    void assemble_set(Unit& unit, size_t set) const;

    /// Cut each site strand's allele of `unit` out of its assembly, place it, keep it where it
    /// has a large indel, and align the region's reads to the site's kept alleles. Add each
    /// site's kept proposals to `proposed`.
    void finish(const Parts& parts, const vector<StagedSite*>& sites, Unit& unit,
                vector<SiteProposals>& proposed);

    /// Return the records of the reads that can be scored at `site` against an allele aligned to
    /// with flanks from `windows`: every record on the nodes either strand's walk takes within
    /// `AssemblyOptions::realign_flank` bases of the site, of each read with a record on the
    /// site's nodes.
    vector<Alignment> region_of(const Parts& parts, const StagedSite& site,
                                const array<optional<Window>, 2>& windows) const;

    /// Align `region`, the records of the reads of `site`'s region, to each of `site`'s
    /// proposals in `proposals` with flanks from `windows`, and set their `realigned`. Remove the
    /// site's proposals where that fails.
    void realign(const Parts& parts, const StagedSite& site, const optional<Window> (&windows)[2],
                 const vector<Alignment>& region, vector<AlleleProposal>& proposals);

    AssemblyOptions options;
    AssemblyCounts counted;
};

}

#endif
