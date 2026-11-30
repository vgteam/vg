#ifndef VG_BLOCK_RECORDS_HPP_INCLUDED
#define VG_BLOCK_RECORDS_HPP_INCLUDED

#include <array>
#include <atomic>
#include <functional>
#include <memory>
#include <mutex>
#include <string>
#include <unordered_map>
#include <vector>

#include "../src/handle.hpp"
#include "../src/snarls.hpp"
#include "string_aligner.hpp"
#include "symbolic_allele.hpp"
#include "vcf_genotype_likelihoods.hpp"
#include "vcf_record.hpp"

namespace vg::multipass {

using namespace std;

/// Why `BlockRecordWriter::write` declined a site, so that the site's single record is written
/// instead. The value indexes `AtomizeCounters::refuse` and the report's list of reasons.
enum class AtomizeRefusal : size_t {
    NoGenotype,
    NoReferenceTraversal,
    Unresolvable,
    EmptyReferenceProjection,
    StepMapLength,
    NoDifferenceBlocks,
    NoAnchorBase,
    AnchorWithoutSequence,
    ReferenceBasesOnly,
    SameAsSiteRecord,
    AllelesMerged,
    StrandsDisagree,
    ChainCrossedTwice,
    BoundChanged,
    /// The number of reasons.
    Count
};

/// Counters for block emission, for the report.
struct AtomizeCounters {
    /// Sites that reached `BlockRecordWriter::count_site`, so that the report can tell "nothing
    /// refused" from "never ran".
    std::atomic<size_t> sites{0};
    /// Sites whose snarl does not resolve, so that their projection has no chain symbols.
    std::atomic<size_t> site_unresolvable{0};
    /// Sites that resolve only as the reversal of a snarl.
    std::atomic<size_t> site_reversed{0};
    /// Sites written as blocks.
    std::atomic<size_t> split_sites{0};
    /// Lines written for sites written as blocks.
    std::atomic<size_t> split_lines{0};
    /// Chains whose own record is not written because the ALT of a block already spells them.
    std::atomic<size_t> child_inlined{0};
    /// Sites `BlockRecordWriter::write` declined, by reason.
    std::array<std::atomic<size_t>, (size_t)AtomizeRefusal::Count> refuse{};
};

/// A walk of the graph that spells a sequence, with where each step starts in it.
struct SpelledWalk {
    Traversal steps;
    /// The offset in the sequence of the first base of each step, then the sequence's length.
    vector<size_t> starts;

    /// Return the steps that spell bases [begin, end) of the sequence, or none where `begin` or
    /// `end` falls inside a step.
    Traversal steps_spelling(size_t begin, size_t end) const;
};

/// A selected gRef fragment that a route can name (see `RoutePiece`).
struct RouteFragment {
    /// The fragment's VCF contig name.
    string contig;
    /// The coordinate on the contig of the path's first base, which is not 0 where the path is
    /// a clipped subrange of the fragment.
    int64_t offset = 0;
    /// The steps of the fragment's path, and where each starts.
    SpelledWalk walk;
};

/// The selected gRef fragments of at least `RouteFragments::MIN_BASES` bases, by node.
struct RouteFragments {
    /// The fewest bases a stretch of a strand on a fragment has for its difference to be a parent.
    static constexpr size_t MIN_BASES = 50;
    vector<RouteFragment> fragments;
    /// The fragment and the step of it on each node of a fragment.
    unordered_map<nid_t, pair<size_t, size_t>> step_of;
};

/**
 * Index the gRef fragments among the paths of `graph` that `selected` takes, each named as a
 * contig of the VCF is and placed in its unclipped coordinates, plus `offset_of` its name.
 */
RouteFragments index_route_fragments(const PathHandleGraph& graph,
                                     const function<bool(const string&)>& selected,
                                     const function<int64_t(const string&)>& offset_of);

/// A stretch of a strand that follows a fragment, as a parent record names it: the fragment's
/// bases [begin, end), counted along its path, are at `alt_offset` in the parent's ALT.
struct RoutePiece {
    size_t fragment;
    size_t begin;
    size_t end;
    size_t alt_offset;

    bool operator==(const RoutePiece&) const = default;
};

/// One place where a strand of a run of sites differs from the run's reference: a longest run of
/// columns of their alignment that are not matches.
struct FlatDifference {
    /// The offset in the reference of the first base the strand replaces.
    size_t ref_begin;
    /// The offset in the reference after the last base the strand replaces, which is `ref_begin`
    /// where the strand only inserts bases.
    size_t ref_end;
    /// The bases the strand has in their place, which are none where it only deletes bases. In a
    /// parent, each stretch of `route` has the fragment's own bases.
    string alt;
    /// Where the difference is a parent: the stretches of the strand on fragments that `alt`
    /// gives the fragment's bases for, in ALT order, and the strand's own bases.
    vector<RoutePiece> route;
    string own;

    /// Return the number of the strand's own bases the difference has.
    size_t own_size() const { return route.empty() ? alt.size() : own.size(); }

    /// Return whether a record of the difference alone needs the reference base before it, as VCF
    /// requires where the reference or the strand has no bases.
    bool needs_anchor() const { return ref_begin == ref_end || alt.empty(); }
};

/// One flat record of a run, before it is written: the reference bases it covers, and what each
/// strand has there.
struct FlatCut {
    /// The difference of the first strand that has one at the record's reference bases.
    FlatDifference difference;
    /// The difference each strand has that covers the record's reference bases, if it has one.
    vector<optional<FlatDifference>> on_strand;
    /// Whether each strand without such a difference has one in another record of the run that
    /// covers some of the record's reference bases, so that its allele is "*".
    vector<bool> star;
    /// The runs of the stretches of the strands on fragments that the record is a parent of
    /// (indices in `FlatRun::routes`), which the record's owner writes.
    vector<size_t> routes;

    /// Return the offset in the reference of the first base the record covers, which is the
    /// base before the difference where a record of it needs one.
    int begin() const {
        return (int)difference.ref_begin - (difference.needs_anchor() ? 1 : 0);
    }
};


/// Bases that a strand of a run and the run's reference both spell from one step of the graph.
struct FlatAnchor {
    /// The offsets of the first base in the reference and in the strand.
    size_t reference;
    size_t strand;
    size_t length;
};

/// One strand of a run of sites, aligned base by base to the run's reference.
struct FlatStrand {
    /// The strand's sequence over the run (see `AlleleSplicer::sequence_along`).
    string sequence;
    /// Where the strand differs from the reference, in reference order. No two touch.
    vector<FlatDifference> differences;
    /// The strand's walk along the run, if it is known.
    SpelledWalk walk;
};

/**
 * The strands of a run of neighbouring top-level sites, in the order of the sites' phase, aligned
 * to the run's reference. A site on its own is a run of one. Flat records are cut from it (see
 * `BlockRecordWriter::write_flat`).
 */
struct FlatRun {
    /// The ID that the run's records share, before their indices: that of the run's one site,
    /// or the ID of a site from the start bound of its first site to the end bound of its last.
    string id;
    /// The reference: what the reference allele of each site and the nodes between the sites
    /// spell, from the first base of the first site's reference allele.
    string reference;
    /// The walk the reference spells, if it is known.
    SpelledWalk reference_walk;
    /// The strands, strand 0 first.
    vector<FlatStrand> strands;
    /// The phase set the strands are ordered in, or -1 where their order is not known.
    int64_t phase_set = -1;
    /// The run's records, in reference order (see `cut_differences`).
    vector<FlatCut> cuts;
    /// Of a run cut against a fragment: the fragment, and the offset along its path of the
    /// first base of `reference`.
    optional<size_t> fragment;
    size_t fragment_begin = 0;
    /// Of a run cut against a fragment: whether each strand is not on it, so has no allele.
    vector<bool> absent;
    /// The runs of the stretches of the strands on fragments that its records are parents of,
    /// each cut against its fragment (see `BlockRecordWriter::route_flat`).
    vector<shared_ptr<FlatRun>> routes;
    /// Whether the called genotype of a site of the run, or of a site nested in one, has an
    /// allele that is a consensus of reads.
    bool consensus_called = false;
    /// Whether the called genotype of a site of the run, or of a site nested in one, has an
    /// allele assembled from the reads of a strand.
    bool assembled_called = false;

    /**
     * Set `cuts` from the differences of the strands.
     *
     * The differences of the strands that cover the same reference bases, with the base before
     * a difference that needs one, are one record. A strand with no difference there has "*"
     * where a record of another of its differences covers some of those bases.
     */
    void cut_differences();

    /// The records that the sites of the run have written, and the number of sites still to
    /// write theirs, for the check of the run's records. A site adds its records under the lock.
    mutable std::mutex check_lock;
    mutable vector<vcflib::Variant> check_records;
    mutable size_t check_waiting = 0;
};

/// The part of the flat records of a run that one site writes: the records it owns (see
/// `MultiPassCaller::flat_owners`).
struct FlatSite {
    /// The run. Its sites share it.
    shared_ptr<const FlatRun> run;
    /// The offset in the run's reference of the first base of the site's reference allele,
    /// which is where the site's record is placed.
    size_t origin = 0;
    /// The traversal of the site that each strand carries. A flat record that the site writes
    /// takes its AD and GL from the site allele of the traversal of each strand.
    vector<int> travs;
    /// The indices in `run->cuts` of the records the site writes, in order.
    vector<size_t> cuts;
};

/// Why a site is not written as flat records, so that it and the sites nested in it are written
/// as they are without `--flatten-records`, or why a run of several sites is not written as one,
/// so that each of its sites is written as a run of its own. The value indexes
/// `FlatCounters::refuse` and `FlatCounters::run_refuse`, and the report's list of reasons.
enum class FlatRefusal : size_t {
    NoGenotype,
    NoPhase,
    PhaseDiffers,
    ReferenceDiffers,
    AlignerLimit,
    NoAnchorBase,
    /// A strand cannot be spelled along the run.
    Unspelled,
    /// The number of reasons.
    Count
};

/// Counters for flat records, for the report.
struct FlatCounters {
    /// Runs written as flat records, and the sites in them.
    std::atomic<size_t> runs{0};
    std::atomic<size_t> sites{0};
    /// Of the runs, those of two or more sites.
    std::atomic<size_t> long_runs{0};
    /// Flat records written.
    std::atomic<size_t> lines{0};
    /// Runs whose strands all spell the reference, which write nothing.
    std::atomic<size_t> reference_runs{0};
    /// Nested sites with no line because the flat records of an enclosing site spell them.
    std::atomic<size_t> withheld{0};
    /// Edit sites in the nodes between two sites of a run, with no line because the run's flat
    /// records spell them.
    std::atomic<size_t> withheld_between{0};
    /// Runs whose flat records were checked against their strands.
    std::atomic<size_t> checked{0};
    /// Checked runs whose flat records do not spell their strands.
    std::atomic<size_t> check_failed{0};
    /// Stretches of strands that follow a selected gRef fragment for at least
    /// `RouteFragments::MIN_BASES` bases and meet a difference of their strand, and the records
    /// whose strand differs from the fragment in such a stretch.
    std::atomic<size_t> route_stretches{0};
    std::atomic<size_t> route_nested{0};
    /// Parent records made, and those of them made of several records of a strand, or of
    /// overlapping records of the strands.
    std::atomic<size_t> route_parents{0};
    std::atomic<size_t> route_merged{0};
    /// Runs left without parents, because a strand follows a stretch twice, a stretch cannot
    /// be aligned to its fragment, a difference from a fragment would lie partly outside any
    /// parent, or a parent would spell the reference.
    std::atomic<size_t> route_refused{0};
    /// Records written on fragments.
    std::atomic<size_t> route_lines{0};
    /// Sites not written as flat records, by reason.
    std::array<std::atomic<size_t>, (size_t)FlatRefusal::Count> refuse{};
    /// Runs of two or more sites written as a run for each site, by reason.
    std::array<std::atomic<size_t>, (size_t)FlatRefusal::Count> run_refuse{};
};

/// A site of a flat run as the guide of a strand's alignment sees it (see `flat_guide`).
struct GuideSite {
    /// The offsets in the run's reference of the first and of the last base between the
    /// site's bound nodes.
    size_t first;
    size_t last;
    /// The site's start and end nodes, as the run reads them.
    handle_t start;
    handle_t end;
};

/**
 * Return the corners that guide a strand's alignment to a flat run's reference (see
 * `align_guided`). The strand, which `walk` spells, reaches the first base between each of
 * `sites`' bound nodes after its step on the start node, and the last before its step on the
 * end node, whatever bases those steps spell. The corners stop at a site the walk does not cross.
 */
vector<pair<size_t, size_t>> flat_guide(const SpelledWalk& walk, const vector<GuideSite>& sites);

/// Return the allele of each field of the GT text `gt`, or -1 for ".".
inline vector<int> gt_alleles(const string& gt) {
    vector<int> alleles;
    for (size_t at = 0; at <= gt.size();) {
        const size_t end = std::min(gt.find_first_of("|/", at), gt.size());
        const string field = gt.substr(at, end - at);
        alleles.push_back(field.empty() || field == "." ? -1 : std::stoi(field));
        at = end + 1;
    }
    return alleles;
}

/**
 * A writer that writes a site as block records instead of one site record, and decides which
 * child chains those blocks already report.
 *
 * A block record covers a cluster of difference blocks between the reference and the symbolic
 * alleles of the called strands. Deciding which chains the blocks report lets each variant be
 * reported once.
 *
 * Block emission needs nested calling, without which no site has child chains to project. The
 * writer counts what it does, for the report. The counters are atomic, so the const methods can
 * be called from many threads.
 */
class BlockRecordWriter {
public:
    /// Set whether nested calling is on. Off turns block emission and the site counts off.
    void set_nested(bool nested_on) { this->nested = nested_on; }

    /// Turn block emission on or off. Off by default.
    void set_enabled(bool enabled_on) { this->enabled = enabled_on; }

    /// Return whether block emission was turned on, for the VCF header.
    bool is_enabled() const { return enabled; }

    /**
     * The parts of the test of `chain_reported_inline` that are the same for every child of a
     * site.
     *
     * These are the projection of the reference, the projection of each called ALT, and the
     * difference blocks between them. They are built once per site, since aligning them is the
     * costly part.
     */
    struct ChainInlineContext {
        /// Whether the test can say yes for any child. It cannot when block emission is off, the
        /// genotype is empty, the site does not resolve, or a strand carries the reference.
        bool usable = false;
        /// The projection of the reference traversal.
        SymbolicAllele sref;
        /// A called ALT, aligned to the reference.
        struct Alt {
            /// The projection of the ALT.
            SymbolicAllele salt;
            /// The difference blocks between `sref` and `salt`.
            vector<DiffBlock> blocks;
        };
        /// The called ALTs, in genotype order.
        vector<Alt> alts;
    };

    /// Build the parts of the inline test that are the same for every child of a site with
    /// children `children` and genotype `genotype` over `travs`.
    ChainInlineContext chain_inline_context(const HandleGraph& graph,
                                            const SiteChildren& children,
                                            const vector<Traversal>& travs,
                                            const vector<int>& genotype,
                                            int ref_trav_idx) const;

    /// Return whether the block records of the site already report the child chain `chain`.
    ///
    /// They do when every called strand crosses the chain only inside a difference block, whose
    /// ALT spells the route through it. A chain the reference does not cross is for the caller to
    /// handle.
    bool chain_reported_inline(const HandleGraph& graph, const ChainInlineContext& ctx,
                               const ChildChain& chain) const;

    /// Restart the count of chains reported inline, before a pass decides them all again.
    void restart_inline_count() { counters.child_inlined = 0; }

    /// Count a site with children `children` for the report, before its record is built, by
    /// whether the decomposition knows it.
    void count_site(const SiteChildren& children, const vector<Traversal>& travs,
                    int ref_trav_idx) const;

    /**
     * Write a site as block records, giving each to `add_line` with its index. Return the number
     * of lines `add_line` accepted, or -1 if the site record is to be written instead.
     *
     * The site record is written instead when block emission is off or declines the site. The
     * lines are written for `sample_name`, with nodes named by `translation` if it is not null.
     *
     * `record` must be the finished site record, after the fields of the snarl caller are written
     * and the alleles are trimmed, since each block record copies every field it does not
     * redefine. A site whose alleles were merged is declined, since it then numbers its alleles
     * differently from `record.trav_to_allele`, and its blocks would spell the merged alleles
     * apart.
     *
     * An allele is spelled by its step sequences in `sequences`, where it has them. With
     * `own_steps`, they are the changes the alleles make themselves, which no record of another
     * site reports, so a step whose bases differ from its node's differs from the reference.
     *
     * Where `spelled` is given, each child chain that a written record spells by a strand's own
     * route, inside that strand's difference block, is added to it with that strand's GT field.
     *
     * @throws std::out_of_range if an entry of `genotype` is neither an allele marker nor the
     * number of a traversal in `called_traversals`.
     */
    int write(const PathPositionHandleGraph& graph, const SiteChildren& children,
              const vector<Traversal>& called_traversals, const vector<int>& genotype,
              int ref_trav_idx, const string& sample_name, const NodeTranslation* translation,
              const SiteRecord& record, GLLayout gl_layout, bool genotype_snarls,
              const function<bool(vcflib::Variant&, size_t)>& add_line,
              const AlleleSequences* sequences = nullptr, bool own_steps = false,
              vector<pair<nid_t, int>>* spelled = nullptr) const;

    /// Set the costs and limits of the aligner that `align_flat` uses, and the most cells of the
    /// band of an alignment that does not fit `params.max_cells`, if that is more.
    void set_flat_aligner(const StringAlignerParams& params, size_t wide_cells = 0) {
        flat_aligner = params;
        flat_wide_cells = std::max(params.max_cells, wide_cells);
    }

    /// Set whether `write_flat` checks each run's records with `flat_records_spell`, once every
    /// site of the run has written its own, and counts the result for the report.
    void set_flat_check(bool on) { flat_check = on; }

    /// Set the selected gRef fragments that `route_flat` makes parents for, which must outlive
    /// the writer's use, or none.
    void set_route_fragments(const RouteFragments* fragments) { route_fragments = fragments; }

    /// Return whether gRef fragments are selected, so that records can have routes.
    bool has_route_fragments() const {
        return route_fragments != nullptr && !route_fragments->fragments.empty();
    }

    /**
     * Make the differences of `run` that hold variation nested in a selected gRef fragment
     * parents, in place.
     *
     * A piece of a difference is the part of it that a stretch of its strand on a fragment F
     * (see `stretches_of`) follows, where that is at least `RouteFragments::MIN_BASES` of F's
     * bases. A difference is a parent where it has a piece on a route, a stretch of F, on which
     * some strand's difference differs from F. The parent keeps the difference's reference
     * bases; its ALT is the strand's bases with each piece given F's bases, which
     * `FlatDifference::route` places. Overlapping parents are one, which takes in the
     * differences of its strands that touch it, and a parent takes in the difference beside it
     * where a difference of the strand from F would reach into it. Each route's stretches are
     * aligned to F, and the differences inside the parents' pieces are the records of a run of
     * their own in `run.routes`, which a parent writes, and made parents in turn. Where that
     * cannot be done, or a parent would spell the reference, the run is left as it is.
     *
     * `run`'s walks must be set. With no fragment selected, nothing changes.
     */
    void route_flat(const HandleGraph& graph, FlatRun& run) const;

    /// The cells by which the region a flat run's sites guide each strand's alignment in is
    /// widened on each side (see `align_guided`).
    static constexpr size_t FLAT_GUIDE_MARGIN = 256;

    /**
     * Align each strand of a run of sites to the run's reference `reference`.
     *
     * `strands` gives the sequence of each strand of the run, in the order of the phase. Each
     * strand is aligned by itself at the least cost (see `align_global`), or, where `guides`
     * gives it corners, at the least cost inside the region they guide, widened by
     * `FLAT_GUIDE_MARGIN` (see `align_guided`). Its gaps are then moved as far left as they go
     * without leaving the first base of the run. An alignment that does not fit the aligner's
     * cells is made again with up to `flat_wide_cells`, one such alignment at a time, since the
     * aligner keeps a byte for each cell. Where that does not fit either and `anchors` is given,
     * the strand is aligned between the anchors that `anchors` returns for it, from the strand's
     * index and sequence and the reference (see `align_anchored`).
     *
     * @param refused Set to why, where nothing is returned.
     * @return Nothing if the aligner reaches its limit, or if a difference that needs the
     * reference base before it starts at the first base of the run.
     */
    shared_ptr<FlatRun> align_flat(
        string reference, vector<string> strands, FlatRefusal& refused,
        const vector<vector<pair<size_t, size_t>>>& guides = {},
        const function<vector<FlatAnchor>(size_t, const string&, const string&)>& anchors = {})
        const;

    /// Count a site that is not written as flat records for `reason`.
    void count_flat_refusal(FlatRefusal reason) const { ++flat_counters.refuse[(size_t)reason]; }

    /// Count a run of two or more sites that is not written as one run for `reason`.
    void count_flat_run_refusal(FlatRefusal reason) const {
        ++flat_counters.run_refuse[(size_t)reason];
    }

    /// Count a run of `sites` sites that is to be written as flat records.
    void count_flat_run(const FlatRun& run, size_t sites) const;

    /// Count the sites left without a line because the flat records of a run spell them:
    /// `nested` sites nested in a site of a run, and `between` edit sites in the nodes between
    /// two sites of a run.
    void count_flat_withheld(size_t nested, size_t between) const {
        flat_counters.withheld += nested;
        flat_counters.withheld_between += between;
    }

    /**
     * Write the flat records of a run that the site of `flat` writes, giving each to `add_line`
     * with its index, and return the number of lines `add_line` accepted.
     *
     * A flat record holds the differences of the strands from the run's reference that cover
     * the same reference bases (see `FlatRun::cut_differences`). A difference is a longest run
     * of bases a strand does not match: a run of mismatches, a gap, with the reference base
     * before it, or a gap with the mismatches that touch it. The GT lists the strands in order,
     * each with the allele of its difference, or with 0, or "*" where another record of the
     * strand covers some of the record's bases. A run whose strands all spell the reference
     * writes nothing.
     *
     * A record is placed by its offset in the reference from the site's first base, which is
     * at `record.unflattened_position`. It copies every field of `record`, the finished record
     * of the site, that it does not redefine, as a block record does: it takes the site's ID
     * with its index among the site's records appended, INFO/SB with that index and the number
     * of the site's records, and AD and GL through the site allele of each strand's traversal.
     * Its GT is phased, with the run's phase set as PS, where the run's strands are ordered. It
     * has INFO/FL. The AT of an allele is the walk of the reference, or of the first strand
     * with the allele, that spells exactly its bases, and "." where no whole steps do.
     * `add_line` takes each record with its index among the run's records.
     */
    int write_flat(const PathPositionHandleGraph& graph, const FlatSite& flat,
                   const string& sample_name, const NodeTranslation* translation,
                   const SiteRecord& record, GLLayout gl_layout,
                   const function<bool(vcflib::Variant&, size_t)>& add_line) const;

    /**
     * Return whether `records`, in position order, spell every strand of `run`.
     *
     * Each strand is rebuilt from the reference of `run`, whose first base is at position
     * `first_position`, by putting in place of the REF of each record whose GT gives the strand
     * an ALT that ALT. The entries of the GT of `sample_name` are taken as the strands in
     * order, whichever separator it has.
     */
    static bool flat_records_spell(const FlatRun& run, const vector<vcflib::Variant>& records,
                                   int64_t first_position, const string& sample_name);

    /// Print the counters to stderr. Print nothing when no site was counted.
    void report() const;

private:
    /**
     * Return an alignment of all of `sequence` to all of `reference` that matches the bases of
     * each of `anchors`, which follow one another in both, and between two anchors is an
     * alignment of least cost of the bases between them within `flat_aligner`'s cells. Bases
     * between two anchors that do not fit those cells are one deletion and one insertion.
     */
    vector<AlignmentRun> align_anchored(const string& reference, const string& sequence,
                                        const vector<FlatAnchor>& anchors) const;

    /**
     * Cut the records of `flat` from `bare`, the site record without its alleles, placed at the
     * first base of the site, and add them to `built`, each followed by the records of its
     * routes on their fragments, and their index in the run's records to `cut_of`, or the
     * largest `size_t` for a record on a fragment. See `write_flat`.
     */
    void cut_flat(const PathPositionHandleGraph& graph, const FlatSite& flat, const SiteRecord& bare,
                  const string& sample_name, const NodeTranslation* translation, GLLayout gl_layout,
                  vector<vcflib::Variant>& built, vector<size_t>& cut_of) const;

    /// Count a site declined for `reason`, and return -1, which `write` returns for it.
    int refuse(AtomizeRefusal reason) const;

    /// Print the declined sites to stderr, by reason, if there are any.
    void report_refusals() const;

    /// Whether nested calling is on.
    bool nested = false;
    /// Whether block emission is on.
    bool enabled = false;
    /// What the writer has done, for the report.
    mutable AtomizeCounters counters;
    /// The costs and limits of the aligner that `align_flat` uses. A mismatch costs 40, and a gap
    /// of L bases the lesser of 78 + 7L and 162 + 3L. Those are the scores minimap2 aligns two
    /// assemblies of one species with (asm5: match 1, mismatch -19, gaps -39 - 3L and -81 - L),
    /// as the costs of an alignment from end to end in which a match costs nothing, doubled so
    /// that they are whole numbers.
    StringAlignerParams flat_aligner{.mismatch = 40,
                                     .gap_open = 78,
                                     .gap_extend = 7,
                                     .long_gap_open = 162,
                                     .long_gap_extend = 3};
    /// The most cells of a band that `align_flat` traces for an alignment that does not fit
    /// those of `flat_aligner`, and the lock that one such alignment at a time holds. A site
    /// with a deletion of 10,000 of its 14,000 reference bases needs 140 million cells.
    size_t flat_wide_cells = (size_t)1 << 30;
    mutable std::mutex flat_wide_lock;
    /// Whether `write_flat` checks the records it writes.
    bool flat_check = false;
    /// The selected gRef fragments, if any.
    const RouteFragments* route_fragments = nullptr;
    /// What the writer has done with flat records, for the report.
    mutable FlatCounters flat_counters;

    /// Print the counters of flat records to stderr, if any site was counted.
    void report_flat() const;
};

}

#endif
