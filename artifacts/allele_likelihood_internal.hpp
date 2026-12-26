#ifndef VG_ALLELE_LIKELIHOOD_INTERNAL_HPP_INCLUDED
#define VG_ALLELE_LIKELIHOOD_INTERNAL_HPP_INCLUDED

/** \file allele_likelihood_internal.hpp
 *
 * The parts of GraphAlignedAlleleLikelihoodCalculator that its .cpp files share and that no
 * other module needs.
 */

#include <algorithm>
#include <cstdint>
#include <functional>
#include <limits>
#include <string>
#include <unordered_map>
#include <unordered_set>
#include <utility>
#include <vector>

#include "allele_likelihood.hpp"
#include "walk_alignment.hpp"
#include "string_aligner.hpp"

namespace vg {

using namespace std;

/// Return the stretch of an alignment that lies in a site.
///
/// The stretch runs from the first mapping on a node of `site_nodes` to the last, with the read
/// sequence and qualities cut to match. Flipping only this stretch of a reverse-strand read keeps
/// the cost of flipping proportional to the site rather than to the read, which matters for long
/// reads.
///
/// Flipping the stretch gives the same scores as flipping the whole read. A step at read offset
/// `off` with length `len` moves to `to - off - len` in the flipped stretch and to
/// `total - off - len` in the flipped read. The two differ by the constant `total - to`, and so do
/// the two flipped sequences, so each step still indexes the same bases.
Alignment site_span_of(const SiteRead& read, const unordered_set<nid_t>& site_nodes);

/// Return a visit, a node ID and an orientation, packed into one integer.
///
/// Sorted vectors of these keys answer membership by binary search, which is cheaper than a hash
/// lookup for the short traversals of most sites.
static inline int64_t step_key(nid_t node, bool backward) {
    return ((int64_t)node << 1) | (int64_t)backward;
}

/// Return the number of bases of `a` outside the longest prefix and suffix it shares with `b`.
size_t bases_not_shared(const string& a, const string& b);

/**
 * A record of how the alleles of a site inside nodes change the one walk they all take.
 *
 * The record compares the step sequences of each allele with the spelling of the walk. An allele
 * whose step sequences differ from the walk by one indel is an *indel allele*. It is scored as
 * its walk, and then each read's row is set by what the read says about the indel (see
 * `observe_indel`). We cannot compare its spelling base by base with a read aligned to the walk,
 * once the two differ in length. And the aligner may have put the read's own copy of the indel
 * anywhere in its repeat tract, on another node too.
 *
 * A site with an allele that both deletes and inserts, or with several alleles with step
 * sequences of which one changes the length, is *window scored* instead. Every allele is scored
 * as the walk. Then each allele is judged by what it costs to align the read's bases in the
 * window, between the unchanged bases around the change, to the allele's own bases there.
 *
 * For any other site the record is empty, and changes nothing.
 */
struct GraphAlignedAlleleLikelihoodCalculator::WalkChanges {
    /// An indel allele, with the rates of the read errors that would show or hide its indel.
    struct IndelAllele {
        size_t allele;
        WalkIndel indel;
        /// The end of the repeat tract of the indel, from `tract_end`.
        int64_t after;
        /// The ln of the rate of the error that turns the walk's sequence into the read's, for a
        /// read with the indel.
        double ln_shown;
        /// The ln of the rate of the error that turns the allele's sequence into the read's, for a
        /// read without the indel.
        double ln_hidden;
        /// Whether the indel has `LARGE_INDEL_MIN_LENGTH` bases or more, and is matched loosely.
        bool large;
    };

    /// The spelling of the walk.
    string walk_spelling;
    /// Where each step of the walk starts in `walk_spelling`, followed by the spelling's length.
    vector<int64_t> walk_starts;
    /// The index of each step of the walk, by `step_key`.
    unordered_map<int64_t, size_t> walk_index;
    /// The first walk base that the alleles change, counting the whole repeat tract of an indel.
    int64_t changed_lo = numeric_limits<int64_t>::max();
    /// The end of the walk bases that the alleles change, exclusive.
    ///
    /// In a window-scored site it is at most the last walk base, so that a read always has an
    /// aligned base at it to end the window.
    int64_t changed_hi = -1;
    /// The indel alleles, which are empty in a window-scored site.
    vector<IndelAllele> indel_alleles;
    /// Whether each allele is an indel allele.
    vector<bool> is_indel_allele;
    /// Whether the site is window scored.
    bool window_scored = false;
    /// The bases of each allele in the window, in a window-scored site.
    vector<string> window;

    /// Compare the alleles of `site` to their walk.
    WalkChanges(const HandleGraph& graph, const MaterializedSite& site, const Params& params);

    /// Return whether reads at the site need their rows changed by `adjust_row`.
    bool changes_reads() const { return !indel_alleles.empty() || window_scored; }

    /// Return whether allele `allele` is scored as the walk, rather than as its step sequences.
    bool scored_as_walk(size_t allele) const {
        return window_scored || is_indel_allele[allele];
    }

    /// Return a function that gives each base of the walk spelling, by offset.
    ///
    /// The function refers to this record, and must not outlive it.
    function<char(int64_t)> base_lookup() const {
        return [this](int64_t x) { return walk_spelling[x]; };
    }

    /**
     * Return the pin at walk point `point`, on the step holding walk base `base`.
     *
     * The pin is the offset of the point along the forward strand of the step's node.
     *
     * @param handle Gets the step's handle.
     */
    int64_t pin_at(const HandleGraph& graph, const Traversal& walk, int64_t point, int64_t base,
                   handle_t& handle) const;

    /**
     * Change the row of a read that follows the walk, by what it says about the changes.
     *
     * @param read_steps The read's visits inside the site.
     * @param sequence The read's bases, in the direction of the walk.
     * @param read_scorer The scorer that scored the row.
     * @param plain_scorer The scorer that charges alignments to window bases.
     * @param insertion_gap_nats The nats added for each gap of read bases an allele lacks.
     */
    void adjust_row(const vector<ReadStep>& read_steps, const string& sequence,
                    const EditAlignmentScorer& read_scorer,
                    const EditAlignmentScorer& plain_scorer, double insertion_gap_nats,
                    vector<double>& row) const;

private:
    /// Widen the changed bases to every place an aligner could put the length change of an
    /// allele that replaces the `deleted` walk bases from `prefix` with `inserted` of its own.
    void widen_for_replacement(const string& spelled, size_t prefix, size_t deleted,
                               size_t inserted);

    /// Record allele `allele`, which deletes `deleted` walk bases from `prefix` or inserts
    /// `inserted` of its own there, as an indel allele.
    void add_indel_allele(size_t allele, const string& spelled, size_t prefix, size_t deleted,
                          size_t inserted, const Params& params);

    /// Fill `window` with the bases of each allele in the window.
    void cut_windows(const HandleGraph& graph, const vector<Traversal>& traversals,
                     const AlleleSequences& sequences);

    /// Find the mappings of a read whose visits follow consecutive steps of the walk, and where
    /// each of their steps starts in the walk spelling.
    ///
    /// @return False if the read leaves the walk.
    bool follow_walk(const vector<ReadStep>& read_steps, vector<const Mapping*>& mappings,
                     vector<int64_t>& starts, size_t& first, size_t& last) const;

    /// Charge each allele in `row` with what it costs to align the read's window bases to the
    /// allele's own.
    void charge_window(const WalkAlignment& walked, const string& sequence,
                       const EditAlignmentScorer& plain_scorer, vector<double>& row) const;

    /// Set the row entries of each indel allele, and of the alleles scored as the walk, by
    /// whether the read shows the indel.
    ///
    /// The read covers the walk bases [reach_begin, reach_end), and runs on past either end that
    /// is a large sentinel.
    void observe_indels(const WalkAlignment& walked, int64_t reach_begin, int64_t reach_end,
                        const EditAlignmentScorer& read_scorer, double insertion_gap_nats,
                        vector<double>& row) const;
};

/// The two boundary nodes of a snarl, as its alleles read them.
struct GraphAlignedAlleleLikelihoodCalculator::SnarlBounds {
    /// The nodes of the two bounds, and the way the alleles read them.
    nid_t start = 0;
    bool start_backward = false;
    nid_t end = 0;
    bool end_backward = false;

    /// Set the bounds to those of the snarl `site`.
    void set(const HandleGraph& graph, const MaterializedSite& site);

    /// Return whether a read with the visits `read_steps` spans the snarl: it enters on the
    /// start bound's node, leaves on the end bound's, visits neither in between, and its
    /// visits are consecutive in the read.
    bool spanned_by(const vector<ReadStep>& read_steps) const;

    /**
     * Return where the bases that a read spanning the snarl has between the bounds begin and
     * end in the read.
     *
     * They are the bases after the read's last base on the start bound's node and before its
     * first base on the end bound's, with any bases the read inserts after the one or before
     * the other.
     *
     * @param on_insertion Called with the number of bases of each such insertion.
     */
    template<typename OnInsertion>
    static pair<size_t, size_t> bases_between(const ReadStep& first, const ReadStep& last,
                                              OnInsertion&& on_insertion);

    /// Return the length of the longest gap a read has inside the node of its visit `step`: a
    /// run of bases it inserts between two bases of the node, or a run of the node's bases it
    /// lacks. The bases it inserts before the node's first base or after its last are not
    /// inside the node.
    static size_t longest_gap(const ReadStep& step);

    /// Return the longest gap that a read with the path `path` has on one side of its mapping
    /// `at`, a visit to a bound: in the bases that mapping inserts on that side, and in its
    /// mappings to the nodes that every walk takes from the bound on that side and that are no
    /// bound themselves, for up to `reach` node bases. It is 0 where another site starts at the
    /// bound. The side is before the mapping if `back` and after it otherwise.
    static size_t gap_beyond(const HandleGraph& graph, const Path& path, int64_t at, bool back,
                             size_t reach);
};

template<typename OnInsertion>
pair<size_t, size_t> GraphAlignedAlleleLikelihoodCalculator::SnarlBounds::bases_between(
    const ReadStep& first, const ReadStep& last, OnInsertion&& on_insertion) {
    auto inserted = [&](const Edit& edit) -> size_t {
        if (edit.from_length() != 0 || edit.to_length() <= 0) {
            return 0;
        }
        on_insertion((size_t)edit.to_length());
        return (size_t)edit.to_length();
    };
    size_t from = first.read_offset + first.read_length;
    for (int64_t i = first.mapping->edit_size() - 1; i >= 0; --i) {
        const size_t moved = inserted(first.mapping->edit(i));
        if (moved == 0) {
            break;
        }
        from -= moved;
    }
    size_t to = last.read_offset;
    for (int64_t i = 0; i < last.mapping->edit_size(); ++i) {
        const size_t moved = inserted(last.mapping->edit(i));
        if (moved == 0) {
            break;
        }
        to += moved;
    }
    return make_pair(from, to);
}

/**
 * The bases of each allele between the bounds of a snarl that has a sequence allele, whose
 * reads are scored by alignment.
 *
 * A sequence allele is an allele of a snarl with changes to the sequences of its walk (see
 * `add_sequence_allele`). Its walk does not spell it, so the nodes a read visits do not say how
 * well the read fits it. The table is empty for any other site.
 */
struct GraphAlignedAlleleLikelihoodCalculator::SequenceAlleles : SnarlBounds {
    /// Whether each allele is a sequence allele. Empty when the site has none and was given no
    /// read's bases.
    vector<bool> is_sequence;
    /// Whether the site has a sequence allele.
    bool has_sequence = false;
    /// Whether the reads that span the snarl are scored by alignment. Where the site has a
    /// sequence allele and this is false, no read can be placed on a sequence allele.
    bool aligned = false;
    /// The bases of each allele between the bounds, where `aligned`.
    vector<string> interiors;
    SequenceAlleles(const HandleGraph& graph, const MaterializedSite& site,
                    const EditAlignmentScorer& scorer);

    /// Return whether the site has a sequence allele.
    bool any() const { return has_sequence; }

    /// Set the entries of the sequence alleles in the row of a read that was not aligned: the
    /// greatest entry of the other alleles where spanning reads are aligned, so that the read
    /// says nothing about the sequence alleles, and -inf where they are not.
    void fill_unaligned(vector<double>& row) const;
};

struct GraphAlignedAlleleLikelihoodCalculator::EndPieces {
    /// The bound nodes of the site, which every allele with steps starts and ends on.
    nid_t start = 0;
    nid_t end = 0;
    /// For a read on the alleles' strand ([0]) and on the other ([1]), each allele's bases after
    /// the bound the read enters through, in the read's direction.
    vector<string> after_entry[2];
    /// Likewise, each allele's bases before the bound the read leaves through, last base first.
    vector<string> before_exit_reversed[2];
    /// For a read on each strand, whether each allele's bases after the bound the read enters
    /// through are known: the allele has steps, and spells that bound node as the graph does,
    /// so that the read's bases up to the bound are placed as under the graph.
    vector<bool> entry_known[2];
    /// Likewise, for the bound the read leaves through.
    vector<bool> exit_known[2];

    /// Take each allele's bases from the sequence of each of its steps, where the bound nodes
    /// spell `start_bases` and `end_bases`.
    EndPieces(nid_t start, nid_t end, const string& start_bases, const string& end_bases,
              const vector<StepSequences>& steps)
        : start(start), end(end) {
        for (const StepSequences& allele : steps) {
            string spelled;
            for (const string& step : allele) {
                spelled += step;
            }
            const bool start_kept = !allele.empty() && spelled.starts_with(start_bases);
            const bool end_kept = !allele.empty() && spelled.ends_with(end_bases);
            const string after_start = start_kept ? spelled.substr(start_bases.size()) : "";
            const string before_end =
                end_kept ? spelled.substr(0, spelled.size() - end_bases.size()) : "";
            entry_known[0].push_back(start_kept);
            entry_known[1].push_back(end_kept);
            exit_known[0].push_back(end_kept);
            exit_known[1].push_back(start_kept);
            after_entry[0].push_back(after_start);
            after_entry[1].push_back(reverse_complement(before_end));
            before_exit_reversed[0].emplace_back(before_end.rbegin(), before_end.rend());
            const string after_start_rc = reverse_complement(after_start);
            before_exit_reversed[1].emplace_back(after_start_rc.rbegin(), after_start_rc.rend());
        }
    }
};

}

#endif
