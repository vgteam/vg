/** \file walk_changes.cpp
 *
 * What separates an allele from the walk a read was aligned to: the substitutions and indels of
 * each allele, and the charge a read pays or is spared for them. Methods of
 * GraphAlignedAlleleLikelihoodCalculator::WalkChanges.
 */

#include "allele_likelihood.hpp"
#include "allele_likelihood_internal.hpp"

#include <algorithm>
#include <cctype>
#include <cmath>
#include <cstdint>
#include <functional>
#include <limits>
#include <string>
#include <utility>
#include <vector>

namespace vg {

using namespace std;

/// Return the lengths of the longest prefix and the longest suffix that `a` and `b` share, which
/// do not overlap in either string.
static pair<size_t, size_t> shared_ends(const string& a, const string& b) {
    const size_t limit = min(a.size(), b.size());
    size_t prefix = 0;
    while (prefix < limit && a[prefix] == b[prefix]) {
        ++prefix;
    }
    size_t suffix = 0;
    while (suffix < limit - prefix && a[a.size() - 1 - suffix] == b[b.size() - 1 - suffix]) {
        ++suffix;
    }
    return {prefix, suffix};
}

size_t bases_not_shared(const string& a, const string& b) {
    const auto [prefix, suffix] = shared_ends(a, b);
    return a.size() - prefix - suffix;
}

/// Return what it costs to align all of `read` to all of `allele`.
///
/// A mismatch costs the match score less the mismatch score of `scorer`, and each base of a gap
/// costs its one-base gap penalty.
static int32_t edit_cost(const string& read, const string& allele,
                         const EditAlignmentScorer& scorer) {
    const int32_t substitution = (int32_t)scorer.match + (int32_t)scorer.mismatch;
    const int32_t gap = -scorer.score_gap(1);
    vector<int32_t> cost(allele.size() + 1);
    for (size_t j = 0; j <= allele.size(); ++j) {
        cost[j] = gap * (int32_t)j;
    }
    for (size_t i = 1; i <= read.size(); ++i) {
        int32_t diagonal = cost[0];
        cost[0] = gap * (int32_t)i;
        for (size_t j = 1; j <= allele.size(); ++j) {
            const int32_t up = cost[j];
            cost[j] = std::min({diagonal + (read[i - 1] == allele[j - 1] ? 0 : substitution),
                                up + gap, cost[j - 1] + gap});
            diagonal = up;
        }
    }
    return cost[allele.size()];
}

GraphAlignedAlleleLikelihoodCalculator::WalkChanges::WalkChanges(
    const HandleGraph& graph, const MaterializedSite& site, const Params& params)
    : is_indel_allele(site.alleles.walks.size(), false) {
    const vector<Traversal>& traversals = site.alleles.walks;
    if (!site.bounds_inside_nodes(graph) || site.alleles.edits.empty()
        || !std::ranges::all_of(traversals,
                                [&](const Traversal& t) { return t == traversals.front(); })) {
        return;
    }
    for (size_t i = 0; i < traversals.front().size(); ++i) {
        const handle_t& h = traversals.front()[i];
        walk_starts.push_back((int64_t)walk_spelling.size());
        walk_index[step_key(graph.get_id(h), graph.get_is_reverse(h))] = i;
        walk_spelling += graph.get_sequence(h);
    }
    walk_starts.push_back((int64_t)walk_spelling.size());

    bool resized = false;
    size_t own_alleles = 0;
    for (size_t a = 0; a < traversals.size(); ++a) {
        if (site.alleles.spelled_by_walk(a)) {
            continue;
        }
        const string spelled = site.alleles.sequence(graph, a);
        if (spelled == walk_spelling) {
            continue;
        }
        const auto [prefix, suffix] = shared_ends(spelled, walk_spelling);
        changed_lo = std::min(changed_lo, (int64_t)prefix);
        changed_hi = std::max(changed_hi, (int64_t)(walk_spelling.size() - suffix));
        ++own_alleles;
        if (spelled.size() == walk_spelling.size()) {
            continue;
        }
        resized = true;
        const size_t deleted = walk_spelling.size() - prefix - suffix;
        const size_t inserted = spelled.size() - prefix - suffix;
        if (deleted > 0 && inserted > 0) {
            window_scored = true;
            widen_for_replacement(spelled, prefix, deleted, inserted);
        } else {
            add_indel_allele(a, spelled, prefix, deleted, inserted, params);
        }
    }
    window_scored = window_scored || (resized && own_alleles > 1);
    if (window_scored) {
        const AlleleSequences sequences = site.alleles.all_step_sequences(graph);
        cut_windows(graph, traversals, sequences);
    }
}

void GraphAlignedAlleleLikelihoodCalculator::WalkChanges::widen_for_replacement(
    const string& spelled, size_t prefix, size_t deleted, size_t inserted) {
    // The length change lies in the repeat at one end of the replaced bases or the other,
    // wherever a read's aligner put it, so cover the repeat at both ends.
    const function<char(int64_t)> base = base_lookup();
    const size_t shift = std::min(deleted, inserted);
    const size_t change = std::max(deleted, inserted) - shift;
    for (const size_t at : {prefix, prefix + shift}) {
        WalkIndel moved;
        moved.at = (int64_t)at;
        moved.deleted = deleted > inserted ? (uint32_t)change : 0;
        moved.inserted = deleted > inserted ? "" : spelled.substr(at, change);
        left_align(moved, 1, base);
        changed_lo = std::min(changed_lo, moved.at);
        changed_hi = std::max(changed_hi, tract_end(moved, (int64_t)walk_spelling.size(), base));
    }
}

void GraphAlignedAlleleLikelihoodCalculator::WalkChanges::add_indel_allele(
    size_t allele, const string& spelled, size_t prefix, size_t deleted, size_t inserted,
    const Params& params) {
    const function<char(int64_t)> base = base_lookup();
    IndelAllele entry;
    entry.allele = allele;
    entry.indel.at = (int64_t)prefix;
    entry.indel.deleted = (uint32_t)deleted;
    entry.indel.inserted = spelled.substr(prefix, inserted);
    left_align(entry.indel, 1, base);
    entry.after = tract_end(entry.indel, (int64_t)walk_spelling.size(), base);
    if (entry.after >= (int64_t)walk_spelling.size()) {
        // No read can cover a walk base after the repeat tract, which `observe_indel` needs, so
        // leave the allele scored as its step sequences.
        return;
    }
    changed_lo = std::min(changed_lo, entry.indel.at);
    changed_hi = std::max(changed_hi, entry.after);
    // Take the rate of a large indel as that of an error the size of its repeat tract, not of its
    // length.
    entry.large = entry.indel.length() >= LARGE_INDEL_MIN_LENGTH;
    const auto tract = (double)std::max<int64_t>(
        1, entry.after - entry.indel.at - (entry.large ? (int64_t)deleted : 0));
    const double insertion = std::min(0.5, params.indel_insertion_rate * tract);
    const double deletion = std::min(0.5, params.indel_deletion_rate * tract);
    entry.ln_shown = log(deleted > 0 ? deletion : insertion);
    entry.ln_hidden = log(deleted > 0 ? insertion : deletion);
    // The allele is scored as its walk, and measured as its walk too. A read must cover the tract
    // on either allele to tell them apart, so neither has bases of its own that only its reads
    // cover, and the mixture weights are even.
    is_indel_allele[allele] = true;
    indel_alleles.push_back(std::move(entry));
}

void GraphAlignedAlleleLikelihoodCalculator::WalkChanges::cut_windows(
    const HandleGraph& graph, const vector<Traversal>& traversals,
    const AlleleSequences& sequences) {
    indel_alleles.clear();
    changed_hi = std::min(changed_hi, (int64_t)walk_spelling.size() - 1);
    for (size_t a = 0; a < traversals.size(); ++a) {
        const string spelled = allele_sequence(graph, traversals[a], own_sequences(&sequences, a));
        // Every allele agrees with the walk outside the window.
        window.push_back(spelled.substr(
            changed_lo, spelled.size() - (walk_spelling.size() - changed_hi) - changed_lo));
    }
}

int64_t GraphAlignedAlleleLikelihoodCalculator::WalkChanges::pin_at(
    const HandleGraph& graph, const Traversal& walk, int64_t point, int64_t base,
    handle_t& handle) const {
    const size_t step = std::ranges::upper_bound(walk_starts, base) - walk_starts.begin() - 1;
    handle = walk[step];
    const int64_t k = point - walk_starts[step];
    return graph.get_is_reverse(handle) ? (int64_t)graph.get_length(handle) - k : k;
}

bool GraphAlignedAlleleLikelihoodCalculator::WalkChanges::follow_walk(
    const vector<ReadStep>& read_steps, vector<const Mapping*>& mappings,
    vector<int64_t>& starts, size_t& first, size_t& last) const {
    for (size_t j = 0; j < read_steps.size(); ++j) {
        auto found = walk_index.find(step_key(read_steps[j].node_id, read_steps[j].backward));
        if (found == walk_index.end() || (j > 0 && found->second != last + 1)) {
            return false;
        }
        if (j == 0) {
            first = found->second;
        }
        last = found->second;
        mappings.push_back(read_steps[j].mapping);
        starts.push_back(walk_starts[found->second]);
    }
    return !mappings.empty();
}

void GraphAlignedAlleleLikelihoodCalculator::WalkChanges::charge_window(
    const WalkAlignment& walked, const string& sequence, const EditAlignmentScorer& plain_scorer,
    vector<double>& row) const {
    const int64_t r0 = walked.read_offset_at(changed_lo - 1);
    const int64_t r1 = walked.read_offset_at(changed_hi);
    if (r0 < 0 || r1 <= r0) {
        // The read does not cover the window and a base on each side.
        return;
    }
    string bases = sequence.substr(r0 + 1, r1 - r0 - 1);
    for (char& b : bases) {
        b = (char)toupper(b);
    }
    // Take the cost from the read's score on the walk, which every allele shares here.
    for (size_t b = 0; b < row.size(); ++b) {
        row[b] -= plain_scorer.get_log_base() * (double)edit_cost(bases, window[b], plain_scorer);
    }
}

void GraphAlignedAlleleLikelihoodCalculator::WalkChanges::observe_indels(
    const WalkAlignment& walked, int64_t reach_begin, int64_t reach_end,
    const EditAlignmentScorer& read_scorer, double insertion_gap_nats,
    vector<double>& row) const {
    const double log_base = read_scorer.get_log_base();
    for (const IndelAllele& entry : indel_alleles) {
        if (!(row[entry.allele] > -numeric_limits<double>::infinity())) {
            continue;
        }
        int clip = 0;
        const IndelObservation seen =
            entry.large ? observe_large_indel(walked, entry.indel, entry.after, LargeIndelParams(),
                                              reach_begin, reach_end, &clip)
                        : observe_indel(walked, entry.indel, entry.after);
        if (seen == IndelObservation::ALT) {
            // The allele explains the read without the gap of its indel, and the walk explains
            // it only by an error that shows the indel. A read clipped at the end of the indel
            // paid no gap.
            double fit = row[entry.allele];
            if (clip == 0) {
                const double gap_nats = entry.indel.deleted == 0 ? insertion_gap_nats : 0.0;
                fit = row[entry.allele]
                      - log_base * (double)read_scorer.score_gap(entry.indel.length())
                      - gap_nats;
            }
            row[entry.allele] = fit;
            for (size_t b = 0; b < row.size(); ++b) {
                if (!is_indel_allele[b] && row[b] > -numeric_limits<double>::infinity()) {
                    row[b] = fit + entry.ln_shown;
                }
            }
        } else if (seen == IndelObservation::REF) {
            // The allele explains the read only by an error that hides the indel.
            row[entry.allele] += entry.ln_hidden;
        }
    }
}

void GraphAlignedAlleleLikelihoodCalculator::WalkChanges::adjust_row(
    const vector<ReadStep>& read_steps, const string& sequence,
    const EditAlignmentScorer& read_scorer, const EditAlignmentScorer& plain_scorer,
    double insertion_gap_nats, vector<double>& row) const {
    vector<const Mapping*> mappings;
    vector<int64_t> starts;
    size_t first = 0;
    size_t last = 0;
    if (!follow_walk(read_steps, mappings, starts, first, last)) {
        return;
    }
    WalkAlignment walked = walk_alignment(mappings, starts, read_steps.front().read_offset,
                                          sequence);
    left_align(walked, base_lookup());
    if (window_scored) {
        charge_window(walked, sequence, plain_scorer, row);
    }
    // The alignment's clips are real only at the ends of the read itself. Where the read goes on
    // past an end of the walk, it covers everything beyond that end.
    const ReadStep& final_step = read_steps.back();
    const bool starts_read = read_steps.front().read_offset == 0;
    const bool ends_read = final_step.read_offset + final_step.read_length >= sequence.size();
    if (!starts_read) {
        walked.clip_begin = 0;
    }
    if (!ends_read) {
        walked.clip_end = 0;
    }
    const int64_t reach_begin = !starts_read && first == 0 && walked.begin == 0
                                    ? numeric_limits<int64_t>::min() / 4
                                    : walked.begin;
    const int64_t reach_end = !ends_read && last + 1 == walk_starts.size() - 1
                                      && walked.end == (int64_t)walk_spelling.size()
                                  ? numeric_limits<int64_t>::max() / 4
                                  : walked.end;
    observe_indels(walked, reach_begin, reach_end, read_scorer, insertion_gap_nats, row);
}

}
