#ifndef VG_CONTIG_SCAFFOLD_HPP_INCLUDED
#define VG_CONTIG_SCAFFOLD_HPP_INCLUDED

/** \file
 * The scaffolder that builds each strand's allele at a site from assembled contigs, laid along
 * the strand's bases around the site.
 */

#include <array>
#include <cstddef>
#include <optional>
#include <string>
#include <vector>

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

/// How a piece of an allele joins what comes before it.
enum class ScaffoldJunction { fill, bound, flank, dovetail, abut };

/// Return the name of `junction`.
const char* junction_name(ScaffoldJunction junction);

/// A stretch of an allele and where its bases come from: a contig, as placed (its name with `+`
/// or `-`, coordinates in that orientation), or the strand's called bases (`called`).
struct ScaffoldInterval {
    size_t from = 0;
    size_t to = 0;
    bool from_contig = false;
    string source;
    size_t source_from = 0;
    size_t source_to = 0;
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
    /// The strand-specific 31-mers of the strand's `before` found in the first contig used, for
    /// this strand and the other, and those of its `after` in the last contig used.
    array<size_t, 2> left_agreement{0, 0};
    array<size_t, 2> right_agreement{0, 0};
};

/**
 * Return each strand's allele between the bounds of a site from `contigs`, where `guides` holds
 * each strand's bases at the site, and nothing for a strand with none.
 *
 * Each strand's guide is its `before`, `called` and `after` bases together; the site is the
 * `called` bases on it. Anchors are the 31-mers that occur exactly once in each of the two
 * strings compared.
 *
 * 1. Placement. For each contig, strand and orientation of the contig, the anchors between the
 *    guide and the contig make a longest colinear chain. The chain is cut into segments where
 *    the gaps between consecutive anchors on its two sides differ by more than 3 times the
 *    shorter and `SCAFFOLD_JUMP`; a segment with fewer than `SCAFFOLD_MIN_ANCHORS` anchors is
 *    dropped, and so is one that is collapsed: one side spans more than twice the other and more
 *    than `SCAFFOLD_JUMP`. The run of consecutive kept segments with the most anchors that is not
 *    collapsed as a whole places the contig; the orientation with more anchors in it wins. The
 *    anchored span is from its first to its last anchor on the guide; the projected span extends
 *    it by the contig's bases before the first anchor and after the last.
 * 2. Evidence. A placed contig's evidence for a strand is the number of distinct 31-mers of it,
 *    in either orientation, in that strand's guide and not the other's. Two placed contigs
 *    conflict by the number of guide positions both use as anchors, on both strands together.
 * 3. Strands. Each placed contig serves the strand that maximises the sum of each contig's
 *    evidence for its strand and the conflicts between contigs given different strands. Each
 *    starts on the strand it has more evidence for (strand 0 on a tie); the contig whose move to
 *    the other strand gains most is moved, until no move gains. A contig with a fixed strand
 *    serves that strand, and steps 2 and 3 do not move it.
 * 4. The allele. The contigs that serve the strand, are placed on it and whose projected span
 *    meets the site are taken in the order of their anchored starts; one whose anchored end is
 *    not past those before it is dropped as contained. The allele is walked from the start of
 *    the site, the guide position reached. Each end of the allele is cut from the flank on that
 *    side: the flank chain of a contig is the flank (`before` or `after`) alone chained against
 *    it, cut and filtered as in 1. Where the contig equals the guide base for base from an anchor
 *    of the flank chain to the bound, the nearest such anchor puts the cut (`bound`), so that
 *    bases inserted at the bound, even ones the flank could also explain, are kept. Otherwise the
 *    candidates are the anchors of the flank chain nearest the bound, one per diagonal, back to
 *    the chain's most common diagonal; from each, the guide from the anchor to the bound is
 *    aligned whole to the contig from the anchor, with the contig's end free and unit costs; the
 *    candidate with the fewest edits per guide base, the nearest on a tie, cuts where its
 *    alignment ends (`flank`). The first contig used starts the allele at its cut at the start of
 *    the site; without a flank chain, the called bases fill from the start of the site to its
 *    first anchor that lies wholly inside the site, and it is used from that anchor (`fill`); a
 *    contig with neither is not used. For each later contig: where its projected start is at or past the position
 *    reached, the called bases fill to it (`fill`) and the contig is used from its start;
 *    otherwise the previous contig is chained against this one, cut and filtered as in 1, and of
 *    the segments that are end-to-end overlaps, neither unanchored tail longer than the segment's
 *    span, the last anchor before the previous contig's end puts the base this contig is used
 *    from (`dovetail`); without one this contig is used whole (`abut`). A contig whose projected
 *    end passes the end of the site ends the walk, and so ends the allele: at its cut at the end
 *    of the site (`bound` or `flank`); without a flank chain, it is used up to the end of its last
 *    anchor that lies wholly inside the site, and the called bases fill from there (`fill`); a
 *    contig with neither is not used. A cut from a flank chain overrides anchors inside the site. Called bases fill the rest of the
 *    site after the last contig. So at the bounds no contig gives a base of the flanks and no
 *    base of the site is lost.
 * 5. Flank agreement, reported only: the 31-mers of the strand's `before` that are not in the
 *    other strand's `before`, found in the first contig used, for this strand and the other;
 *    and so for `after` and the last contig.
 *
 * Contigs are taken in the order of their names, and ties are broken by that order.
 */
array<optional<ScaffoldedAllele>, 2> scaffold_alleles(const array<optional<ScaffoldGuide>, 2>& guides,
                                                      const vector<ScaffoldContig>& contigs);

/// The length of the anchors.
static constexpr size_t SCAFFOLD_KMER = 31;
/// The fewest anchors a kept chain segment has.
static constexpr size_t SCAFFOLD_MIN_ANCHORS = 50;
/// The difference in the bases between anchors, on a chain's two sides, that cuts or collapses it.
static constexpr size_t SCAFFOLD_JUMP = 50000;

}

#endif
