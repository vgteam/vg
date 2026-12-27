#ifndef VG_OFF_PANEL_HPP_INCLUDED
#define VG_OFF_PANEL_HPP_INCLUDED

/** \file off_panel.hpp
 *
 * Off-panel detection: finding the substitutions and short indels that recur in the reads but that
 * no graph walk spells, while a window of reads is in memory. Each surviving candidate later
 * becomes an edit site (`edit_site_of`), genotyped, phased and written like any other site.
 */

#include <algorithm>
#include <cmath>
#include <compare>
#include <cstdint>
#include <functional>
#include <string>
#include <tuple>
#include <vector>

#include <vg/vg.pb.h>

#include "../src/handle.hpp"

namespace vg {

using namespace std;

struct EditCallBar;

/// The floors a candidate must pass to be kept, which are lower than the call bar.
struct EditCountParams {
    /// Reads below this mapping quality are not counted.
    int min_mapq = 5;
    /// Bases below this quality are not counted, as the REF or the ALT. A read with no base
    /// qualities is counted whole.
    int min_base_quality = 20;
    /// The fewest fragments carrying the ALT.
    size_t min_fragments = 3;
    /// The smallest share of the fragments covering the base that carry the ALT.
    double min_fraction = 0.15;
    /// The longest indel counted.
    uint32_t max_indel_length = 49;
    /// Where not null, the candidates on one node that it admits and whose changed bases touch are
    /// merged into one, of kind 'M'.
    const EditCallBar* bar = nullptr;
};

/// A change the reads make to a walk of the graph: a substitution, the node's base `ref` read as
/// `alt` at one base of one node, or an insertion or deletion of any length. The offset and the
/// bases are along the node's forward strand. Fragments are counted once however many of their
/// reads cover the change, by read name, which mates share; a fragment whose reads disagree about
/// it is counted in `discordant_fragments` and nowhere else.
///
/// An indel is placed as far left along the walk as it stays the same change, and `node` and
/// `offset` give its anchor, the base before it, so that an indel the aligner put anywhere in its
/// repeat tract has one key. A read covering the anchor and the first base after the tract counts
/// as the ALT if its one indel there is this one, as the REF if it has none there, and as other if
/// it has another.
///
/// A merged candidate (kind 'M') replaces the bases `sequence` from `offset` on along `walk` with
/// each of its ALTs, which are what the reads spell there; see `count_edits`.
struct EditCandidate {
    nid_t node = 0;
    uint32_t offset = 0;
    char ref = 'N';
    /// For a substitution, the base read; 0 for an indel.
    char alt = 'N';
    /// 'S' for a substitution, 'D' for a deletion, 'I' for an insertion, 'M' for a merged change.
    char kind = 'S';
    /// For an indel, the bases it deletes or inserts, along the forward strand; for a merged
    /// change, the bases it replaces.
    string sequence;
    /// For a merged change, its ALTs, along the forward strand.
    vector<string> alts;
    /// For an indel, the nodes from the anchor's to that of the first base after the tract, each
    /// read forward: the walk its edit site takes.
    vector<nid_t> walk;
    /// For an indel, the bases from the anchor to the first base after the tract, the tract's
    /// length plus 1; for a merged change, the bases it replaces.
    uint32_t span = 0;
    /// For an indel, the length of the run of one base its tract starts with.
    uint32_t homopolymer = 0;
    uint32_t alt_fragments = 0;
    uint32_t ref_fragments = 0;
    /// Fragments with a third base.
    uint32_t other_fragments = 0;
    uint32_t discordant_fragments = 0;

    /// The share of the fragments covering the base, discordant ones aside, that carry the ALT.
    double fraction() const;

    bool is_indel() const {
        return kind == 'D' || kind == 'I';
    }

    /// Order candidates by the change they make: by node, offset, kind, ALT base and sequence.
    std::strong_ordering operator<=>(const EditCandidate& other) const {
        return std::tie(node, offset, kind, alt, sequence)
               <=> std::tie(other.node, other.offset, other.kind, other.alt, other.sequence);
    }

    /// Whether two candidates make the same change, whatever their counts.
    bool operator==(const EditCandidate& other) const {
        return (*this <=> other) == 0;
    }
};

/// The call bar: which candidates become edit sites, and which of those are staged once genotyped.
///
/// It applies after the floors of `EditCountParams`. The defaults suit a sample whose heterozygous
/// changes are on more fragments than the bar asks for; `scale_to_coverage` lowers the bar for one
/// read less deeply.
struct EditCallBar {
    /// The fewest fragments carrying the ALT.
    size_t min_alt_fragments = 7;
    /// The smallest ALT fraction.
    double min_fraction = 0.25;
    /// The lowest GQ at which a site called with the ALT is staged.
    double min_gq = 0.0;
    /// The highest depth ratio (DR) at which a site called with the ALT is staged, or 0 for no
    /// limit.
    ///
    /// DR is the number of reads at the site over the number its called genotype predicts. A
    /// collapsed repeat piles the reads of several copies onto one walk, and the edits that tell
    /// the copies apart then look like variants.
    double max_depth_ratio = 3.0;
    /// The fewest fragments carrying the ALT of an indel.
    size_t indel_min_alt_fragments = 7;
    /// The smallest ALT fraction of an indel.
    double indel_min_fraction = 0.25;
    /// No indel is called whose tract starts with a run of this many of one base or more; 0 for
    /// no limit, and 1 calls no indel.
    uint32_t indel_max_homopolymer = 0;

    /// Lower each fewest-fragments floor to what a sample read at `coverage`, both copies of a
    /// diploid region together, can show: a floor K with fraction F becomes
    /// min(K, max(`candidate_floor`, ceil(F x `coverage`))), so that a heterozygous ALT, on about
    /// half the fragments, still clears it. The fractions and the homopolymer limit are unchanged.
    void scale_to_coverage(double coverage, size_t candidate_floor) {
        auto scaled = [&](size_t floor, double fraction) {
            // The tolerance keeps a product that is a whole number in exact arithmetic from
            // rounding up past it.
            const double expected = std::ceil(fraction * coverage - 1e-9);
            if (!(expected < static_cast<double>(floor))) {
                return floor;
            }
            return std::max(std::min(floor, candidate_floor),
                            static_cast<size_t>(std::max(expected, 0.0)));
        };
        min_alt_fragments = scaled(min_alt_fragments, min_fraction);
        indel_min_alt_fragments = scaled(indel_min_alt_fragments, indel_min_fraction);
    }

    /// Whether `candidate` clears the bar for its kind.
    ///
    /// A merged change always does, since each of its ALTs cleared it already.
    bool admits(const EditCandidate& candidate) const {
        if (candidate.kind == 'M') {
            return true;
        }
        if (candidate.is_indel()) {
            return candidate.alt_fragments >= indel_min_alt_fragments
                   && candidate.fraction() >= indel_min_fraction
                   && (indel_max_homopolymer == 0
                       || candidate.homopolymer < indel_max_homopolymer);
        }
        return candidate.alt_fragments >= min_alt_fragments
               && candidate.fraction() >= min_fraction;
    }
};

/// What became of one candidate that passed the call bar.
struct EditOutcome {
    /// The candidate's kind.
    char kind = 'S';
    /// "top" or "nested" where the site was genotyped, or why it was not.
    string placed;
    /// Whether it was staged, to be phased and written like any other site.
    bool staged = false;
};

/// A ledger of edit outcomes, which each OpenMP thread files into its own list, so that filing
/// needs no lock.
class EditOutcomes {
public:
    /// Make a ledger for thread numbers below `threads`.
    explicit EditOutcomes(size_t threads) : by_thread(threads) {}
    /// File an outcome from the calling OpenMP thread.
    void add(EditOutcome&& outcome);
    /// Every outcome, in no set order.
    vector<EditOutcome> all() const;
private:
    vector<vector<EditOutcome>> by_thread;
};

/// Count the substitutions and indels that the reads `for_each_read` visits make, keyed on the
/// nodes `owns` accepts, and return those that pass `params`, sorted. A change that another walk
/// of the graph spells, as the other branch of a bubble does, is a panel allele the mapper did not
/// take, and is left out. An indel is keyed on its anchor once left-aligned, and every read that
/// covers the anchor is fetched with the anchor's node, so each window counts the indels anchored
/// on its own nodes in full, wherever its reads first placed them.
///
/// With `params.bar`, the candidates on one node that it admits whose changed bases touch or
/// overlap are merged: a substitution changes its base, an indel its repeat tract. The ALTs are the
/// spellings the reads on the longest of their walks give between the bases on either side, each
/// admitted as a candidate of its own would be, and changing the length only with a walk base on
/// each side. They are not merged where they are all indels at one anchor, or where one is in no
/// ALT.
vector<EditCandidate> count_edits(
    const HandleGraph& graph,
    const function<void(const function<void(const Alignment&)>&)>& for_each_read,
    const function<bool(nid_t)>& owns, const EditCountParams& params);

/// Visit the candidates in `sorted` that lie on the nodes `nodes`. `sorted` is sorted by node,
/// and `nodes` is sorted and free of duplicates.
void for_each_candidate_on(const vector<EditCandidate>& sorted, const vector<nid_t>& nodes,
                           const function<void(const EditCandidate&)>& iteratee);

}

#endif
