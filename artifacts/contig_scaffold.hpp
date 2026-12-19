#ifndef VG_CONTIG_SCAFFOLD_HPP_INCLUDED
#define VG_CONTIG_SCAFFOLD_HPP_INCLUDED

/** \file
 * The scaffolder that builds each strand's allele at a site from assembled contigs, laid along
 * the strand's bases around the site.
 */

#include <array>
#include <cstddef>
#include <cstdint>
#include <optional>
#include <string>
#include <utility>
#include <vector>

#include "limit_counts.hpp"

namespace vg::multipass {

using namespace std;

/// One strand's bases at a site: up to the end of the start bound node, what it is called as
/// between the bounds, and from the start of the end bound node.
struct ScaffoldGuide {
    string before;
    string called;
    string after;
};

/// A contig given to the scaffolder: its name, its bases, and the strand it serves where that
/// is fixed.
struct ScaffoldContig {
    string name;
    string bases;
    optional<int> strand;
};

/// A place a site bound may move to: a position on strand 0's guide and the same place on strand
/// 1's (a position counts the guide bases before it). With one strand, only its own counts.
using ScaffoldBoundPair = array<size_t, 2>;

/// How a piece of an allele joins what comes before it.
enum class ScaffoldJunction { fill, bound, flank, dovetail, abut };

/// Return the name of `junction`.
const char* junction_name(ScaffoldJunction junction);

/// A stretch of an allele and where its bases come from: a contig, as placed (its name with `+`
/// or `-`, coordinates in that orientation), or the strand's guide (`called`, coordinates from
/// the site's start as given, so negative before it).
struct ScaffoldInterval {
    size_t from = 0;
    size_t to = 0;
    bool from_contig = false;
    string source;
    int64_t source_from = 0;
    int64_t source_to = 0;
};

/// A strand's allele, and how it was built.
struct ScaffoldedAllele {
    string bases;
    /// The allele's stretches, in order, covering it exactly.
    vector<ScaffoldInterval> provenance;
    size_t contig_bases = 0;
    size_t fill_bases = 0;
    /// The contigs used, as placed, in order, and the junction of each piece, with the junction
    /// at the end bound last.
    vector<string> contigs;
    vector<ScaffoldJunction> junctions;
    /// The bounds the allele replaces, on the strand's guide.
    size_t start = 0;
    size_t end = 0;
    /// Reported only: the share of the 31-mers that occur once between the bounds found in the
    /// allele, in either orientation, and of those that occur once in the allele found between
    /// the bounds; not a number where there are none.
    double span_in_allele = 0;
    double allele_in_span = 0;
};

/// A site bound moved: the pair it moved to, and the strand that asked for the move.
struct ScaffoldBoundMove {
    ScaffoldBoundPair pair;
    int strand = 0;
};

/// What the scaffolder counted at a site.
struct ScaffoldCounters {
    /// Contigs taken as bridges.
    size_t bridges = 0;
    /// Bounds moved.
    size_t bound_moves = 0;
    /// Moves sought from the farthest point, where the contig never agrees with the strand again.
    size_t far_moves = 0;
    /// Moves sought that no candidate pair could take.
    size_t refused_moves = 0;
    /// Bridges left out, or taken by their placement, for contigs inside their span.
    size_t outvoted_bridges = 0;
    /// Contigs left out as contained in those before them.
    size_t contained = 0;
    /// Site landings off a contig's line, left out.
    size_t stray_landings = 0;
    /// Flank landings, or the landings they pass, left out for a flank landing not at the
    /// contig's end.
    size_t misplaced_flank_landings = 0;
    /// Flank landings in the orientation the contig is not taken in.
    size_t other_orientation_flank_landings = 0;
    /// Contigs whose bases land in a flank in both orientations.
    size_t fold_backs = 0;
    /// Bridges the walk took no bases from, left out with the walk made again, and the site bases
    /// they covered.
    size_t skipped_bridges = 0;
    size_t skipped_bridge_bases = 0;
    /// Under `ScaffoldOptions::flank_partition`: contigs placed on a guide but landing in no flank
    /// of the site as a contig serving it must, left out, and their bases; and walks ended at a
    /// contig's own end flank cut where a later contig would have joined it.
    size_t flankless_contigs = 0;
    size_t flankless_bases = 0;
    size_t end_flank_stops = 0;
    /// The limits of the scaffolder that fired (see `limit_counts.hpp`): contigs with no 31-mer
    /// anchor on any guide they may serve, and their bases; chain pieces and landing pieces set
    /// aside for fewer than `SCAFFOLD_MIN_ANCHORS` anchors, and the contig bases they span; chains
    /// cut by a jump, the jumps, and the smallest excess of a jump over three times the shorter
    /// gap; placements, chains and bridge spans that reach the end of a flank cut at
    /// `SCAFFOLD_NEAR_FLANK`; and cuts aligned, the alignments, and the widest band. Chains are
    /// counted each time one is made; cuts, and the chains between contigs that the walk makes,
    /// as the other counts of the walk are, in its last pass only.
    LimitCount no_anchor;
    LimitCount min_anchors;
    LimitCount jump;
    LimitCount flank_edge;
    LimitCount band;
};

/// How the scaffolder takes contigs.
struct ScaffoldOptions {
    /// Whether a contig serves a site only where it lands in the site's flanks.
    ///
    /// A contig lands in a flank where it has a run of at least `SCAFFOLD_MIN_ANCHORS` co-linear
    /// 31-mer anchors unique in the flank and in the contig, in the orientation the contig is
    /// taken in. A contig serves the site where it lands in both flanks. It also serves the site
    /// where it lands in one flank and its other end is projected inside the site, or past the
    /// other bound by fewer than `SCAFFOLD_KMER + SCAFFOLD_MIN_ANCHORS - 1` bases, too few to
    /// land. At a chromosome's end, where a flank is shorter than `SCAFFOLD_SHORT_FLANK`, a
    /// contig may run past that bound without landing. Any other contig is left out. A walk then
    /// ends at the first contig with an end flank landing, at its own cut, which no overlap join
    /// to a later contig overrides.
    bool flank_partition = true;
};

/// The alleles of a site's strands, where its bounds moved, and what was counted.
struct ScaffoldResult {
    array<optional<ScaffoldedAllele>, 2> alleles;
    /// The move of the start bound and of the end bound, where one was made.
    array<optional<ScaffoldBoundMove>, 2> moves;
    ScaffoldCounters counters;
    /// Under `ScaffoldOptions::flank_partition`, the names of the contigs placed on a guide that
    /// landed in no flank, left out.
    vector<string> flankless;
};

/**
 * Return each strand's allele from `contigs`, where `guides` holds each strand's bases at a site,
 * and nothing for a strand with none; the bounds of the site may move to one of `candidates`,
 * sorted, and stay where they are without one.
 *
 * Each strand's guide is its `before`, `called` and `after` bases together; the site is the
 * `called` bases on it. Anchors are the 31-mers that occur exactly once in each of the two
 * strings compared. A chain of anchors is the longest that goes forward in both; it is cut into
 * segments where the gaps between consecutive anchors on its two sides differ by more than 3
 * times the shorter and `SCAFFOLD_JUMP` (a jump); a segment with fewer than
 * `SCAFFOLD_MIN_ANCHORS` anchors is dropped, and so is one that is collapsed: one side spans more
 * than twice the other and more than `SCAFFOLD_JUMP`. A chain's best run is the run of
 * consecutive kept segments with the most anchors that is not collapsed as a whole.
 *
 * 1. Placement. The near guide is the guide with each flank cut to `SCAFFOLD_NEAR_FLANK` bases.
 *    A contig is placed on a strand by the best run of its chain against the near guide, in the
 *    orientation that gives more anchors.
 * 2. Strands. A placed contig's evidence for a strand is the number of distinct 31-mers of it, in
 *    either orientation, in that strand's near guide and not the other's. Two placed contigs
 *    conflict by the number of guide positions both use as anchors, on both strands together.
 *    Each placed contig serves the strand that maximises the sum of each contig's evidence for
 *    its strand and the conflicts between contigs given different strands. Each starts on the
 *    strand it has more evidence for (strand 0 on a tie); the contig whose move to the other
 *    strand gains most is moved, until no move gains, a contig moving only to a strand it is
 *    placed on. A contig with a fixed strand serves it.
 * 3. Landings of a contig on its strand. Candidates, in each orientation: each segment of the best
 *    run of its chain against `before` alone (a start flank landing) and against `after` alone
 *    (an end flank landing), and each segment of its chain against the guide cut to the anchors
 *    inside the site, where at least `SCAFFOLD_MIN_ANCHORS` remain (a site landing). The contig
 *    is taken in the orientation of its flank candidate with the most anchors; where the largest
 *    flank candidates of the two orientations share contig bases (a fold-back), or there is no
 *    flank candidate, in that of its placement. Flank candidates of the other orientation are
 *    dropped. Candidates are taken by anchors, most first; where one shares contig bases with a
 *    landing taken, the one with more anchors on the shared bases keeps them (the landing taken on
 *    a tie), and the other loses its anchors there and is split there, keeping pieces with at
 *    least `SCAFFOLD_MIN_ANCHORS` anchors. Landings are ordered along the contig; one in the other
 *    orientation is reversed, and a reversed flank landing is taken as a site landing. Kept are
 *    the flank landings, the site landing with the most anchors and site landings continuing a
 *    kept neighbour (the next along the contig, reversed alike, no jump between them); the rest
 *    are stray. Flank landings must be at the contig's ends: where other landings follow the
 *    first end flank landing, the side with more anchors stays, and so for landings before the
 *    last start flank landing.
 * 4. In line or bridge. A contig is in line when no landing is reversed and consecutive landings,
 *    other than two flank landings of one side, have no jump between them; it then spans from its
 *    placement's first anchor to its last, and projects by its bases beyond them. Otherwise it is
 *    a bridge: it spans its landings' anchors (those of site landings inside the site), from the
 *    first not more than `SCAFFOLD_NEAR_FLANK` before the site; it projects from its first
 *    landing's first anchor where that landing is a start flank landing, or is not reversed and
 *    starts the span, and else from the span's start, and the mirror image at the end. A bridge
 *    covers the guide under each of its landings, flank landings included, within the site. An
 *    in-line contig whose placement is in the other orientation spans and projects as a bridge
 *    does, and is walked as in line.
 * 5. The allele. Contigs that serve the strand and project into the site are taken. A bridge with
 *    more than one contig anchored in no flank wholly inside its span is outvoted: it is taken by
 *    its placement, as a contig anchored in no flank, where that projects into the site, and else
 *    left out. Then, in the order of their span starts, a contig whose span does not end past
 *    those before it is left out as contained. The allele is walked
 *    from the start of the site. A contig's cut at a bound is made by its chain against the
 *    `SCAFFOLD_NEAR_FLANK` guide bases beyond the bound: where the contig equals the guide base
 *    for base from an anchor of that chain to the bound, the nearest such anchor puts the cut
 *    (`bound`); otherwise the candidates are its anchors nearest the bound, one per diagonal, back
 *    to its most common diagonal; from each, the guide from the anchor to the bound is aligned
 *    whole to the contig from the anchor, the contig's end free, at unit costs, and the candidate
 *    with the fewest edits per guide base, the nearest on a tie, cuts where its alignment ends
 *    (`flank`). The first contig used starts the allele at its cut at the start of the site;
 *    without one, called bases fill to its first anchor wholly inside the site and it is used
 *    from there (`fill`); a contig with neither is not used. Each later contig: where it projects
 *    to start at or past the position reached, called bases fill to there (`fill`); otherwise,
 *    by the chain of the previous contig against it, of the segments that are end-to-end
 *    overlaps, neither unanchored tail longer than the segment's span, the last anchor before the
 *    previous contig's end puts the base it is used from (`dovetail`), and without one it is used
 *    whole (`abut`). A contig that projects past the end of the site, and has an end flank
 *    landing where any contig taken has one, ends the walk at its cut at the end (`bound` or
 *    `flank`), and without one at its last anchor wholly inside the site, called bases filling
 *    the rest (`fill`); a contig with neither is not used. After an in-line contig the walk
 *    resumes at its projected end; after a bridge, at the end of the covered stretch it entered.
 *    The walk ends where it reaches the end of the site and no later contig has an end flank
 *    landing. Called bases fill what remains, only where no bridge taken covers the guide. A
 *    bridge the walk takes no bases from is left out, and the walk is made again, until every
 *    bridge taken gives bases.
 * 6. Bound moves. A first pass of the walk finds each strand's first contig, where it has a start
 *    flank landing, out of line at the start of the site when its landing next to that flank
 *    landing is reversed or a jump away (by structure), or else when it has no exact cut there;
 *    and the mirror image at the end. Along the flank landing nearest the site, from the bound
 *    out, a run is a stretch of anchors at consecutive positions on one diagonal; the contig
 *    agrees with the strand again at the first run at least as long as its distance from the
 *    bound and at least `SCAFFOLD_KMER + SCAFFOLD_MIN_ANCHORS - 1` bases. The bound may move to
 *    the first candidate pair from that run on outwards; where no run agrees, to the first
 *    candidate pair from the farthest anchor of the landing inwards. A
 *    candidate taken lies between the bounds the landing's nearest and farthest anchors give,
 *    its other strand's position lies in that strand's flank, and the contig can be cut there
 *    (its chain against the guide beyond it is not empty). At each side, the move that goes
 *    farthest is made, on both strands, and both are walked again.
 *
 * 7. Left-out contigs. Where both strands have guides, a contig with no fixed strand that neither
 *    allele uses, and that has `SCAFFOLD_RETRY_MIN_BASES` bases or more in a 31-mer in neither
 *    allele, is tried fixed to strand 0 and then to strand 1, the whole scaffold made again each
 *    time; the first try whose allele of that strand uses it and which leaves fewer bases of all
 *    the contigs out of both alleles is kept. The guides' evidence for a strand comes from the
 *    panel's haplotypes, and where the sample differs from all of them in structure it can send a
 *    contig to the strand where another contig covers it.
 *
 * Contigs are taken in the order of their names, and ties are broken by that order.
 */
ScaffoldResult scaffold_alleles(const array<optional<ScaffoldGuide>, 2>& guides,
                                const vector<ScaffoldContig>& contigs,
                                const vector<ScaffoldBoundPair>& candidates,
                                const ScaffoldOptions& options = {});

/**
 * Return how many bases of `bases` lie in a 31-mer of it that is in none of `alleles`, in either
 * orientation.
 */
size_t bases_not_in(const string& bases, const vector<string>& alleles);

/**
 * Return the fewest unit-cost edits that align all of `x` to a prefix of `y`, if at most `most`,
 * and the length of that prefix: of the prefixes with those edits, the one nearest `x`'s length,
 * the shorter on a tie. It takes time in the length of `x` over 64 times that of the prefixes
 * of `y` up to `most` longer than `x`.
 */
optional<pair<int64_t, int64_t>> prefix_edits(const string& x, const string& y, int64_t most);

/// The length of the anchors.
static constexpr size_t SCAFFOLD_KMER = 31;
/// The fewest anchors a kept chain segment has.
static constexpr size_t SCAFFOLD_MIN_ANCHORS = 50;
/// The difference in the bases between anchors, on a chain's two sides, that cuts or collapses it.
static constexpr size_t SCAFFOLD_JUMP = 50000;
/// The flank placement, strands and bound cuts are found in.
static constexpr size_t SCAFFOLD_NEAR_FLANK = 100000;
/// The fewest bases in a 31-mer in neither allele for a contig neither allele uses to be tried on
/// each strand in turn.
static constexpr size_t SCAFFOLD_RETRY_MIN_BASES = 10000;
/// A guide flank shorter than this, at the end of a chromosome, is one a contig need not land in
/// to reach past its bound (`ScaffoldOptions::flank_partition`).
static constexpr size_t SCAFFOLD_SHORT_FLANK = 1000;

}

#endif
