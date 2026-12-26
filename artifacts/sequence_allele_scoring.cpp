/** \file sequence_allele_scoring.cpp
 *
 * Scores reads against the alleles of a snarl that has an allele given as a sequence rather
 * than a walk, by aligning the bases a read has between the snarl's bounds. Methods of
 * GraphAlignedAlleleLikelihoodCalculator.
 */

#include "allele_likelihood.hpp"
#include "allele_likelihood_internal.hpp"
#include "limit_counts.hpp"

#include <algorithm>
#include <cctype>
#include <cmath>
#include <cstdint>
#include <limits>
#include <numeric>
#include <optional>
#include <string>
#include <type_traits>
#include <utility>
#include <vector>

namespace vg {

using namespace std;

void GraphAlignedAlleleLikelihoodCalculator::SnarlBounds::set(const HandleGraph& graph,
                                                             const MaterializedSite& site) {
    start = graph.get_id(site.start);
    start_backward = graph.get_is_reverse(site.start);
    end = graph.get_id(site.end);
    end_backward = graph.get_is_reverse(site.end);
}

size_t GraphAlignedAlleleLikelihoodCalculator::SnarlBounds::longest_gap(const ReadStep& step) {
    const Mapping& mapping = *step.mapping;
    auto inserts = [&](int64_t i) {
        return mapping.edit(i).from_length() == 0 && mapping.edit(i).to_length() > 0;
    };
    int64_t from = 0;
    int64_t to = mapping.edit_size();
    while (from < to && inserts(from)) {
        ++from;
    }
    while (to > from && inserts(to - 1)) {
        --to;
    }
    size_t longest = 0;
    for (int64_t i = from; i < to; ++i) {
        const Edit& edit = mapping.edit(i);
        if (edit.from_length() != edit.to_length()) {
            longest = std::max(longest, (size_t)std::max(edit.from_length(), edit.to_length()));
        }
    }
    return longest;
}

size_t GraphAlignedAlleleLikelihoodCalculator::SnarlBounds::gap_beyond(
    const HandleGraph& graph, const Path& path, int64_t at, bool back, size_t reach) {
    auto node_of = [&](int64_t i) {
        const Position& position = path.mapping((int)i).position();
        return graph.get_handle(position.node_id(), position.is_reverse());
    };
    // Every walk takes a node from the bound where it is the only node on that side of the
    // one before it, has only that one before it, and only one node after it.
    if (graph.get_degree(node_of(at), back) != 1) {
        return 0;
    }
    size_t longest = 0;
    const Mapping& bound = path.mapping((int)at);
    const int64_t step = back ? -1 : 1;
    for (int64_t e = back ? 0 : bound.edit_size() - 1;
         e >= 0 && e < bound.edit_size() && bound.edit((int)e).from_length() == 0; e -= step) {
        longest = std::max(longest, (size_t)bound.edit((int)e).to_length());
    }
    size_t bases = 0;
    for (int64_t i = at + step; i >= 0 && i < path.mapping_size() && bases < reach; i += step) {
        if (graph.get_degree(node_of(i), !back) != 1 || graph.get_degree(node_of(i), back) != 1) {
            break;
        }
        for (const Edit& edit : path.mapping((int)i).edit()) {
            if (edit.from_length() != edit.to_length()) {
                longest = std::max(longest,
                                   (size_t)std::max(edit.from_length(), edit.to_length()));
            }
            bases += (size_t)edit.from_length();
        }
    }
    return longest;
}

/// The nats below a read's best score at which the read's entry for an allele is taken as 0.
/// The entry, e^(score - best), is then below 2^-150, which is 0 as a float, as read phasing
/// keeps it (`PhaseReadEvidence::rel` in read_phasing.hpp, and `AnchorSiteEvidence::rel` in
/// anchor_pins.hpp), and far below what the chance that the read is mismapped adds to it.
static constexpr double SEQUENCE_ALLELE_MARGIN = 104.0;
static_assert(std::is_same_v<decltype(PhaseReadEvidence::rel)::value_type, float>
                  && std::is_same_v<decltype(AnchorSiteEvidence::rel)::value_type, float>,
              "SEQUENCE_ALLELE_MARGIN assumes read phasing keeps an entry as a float");
static_assert(SEQUENCE_ALLELE_MARGIN
                  >= -(numeric_limits<float>::min_exponent - numeric_limits<float>::digits - 1)
                         * 0.6931471805599453,
              "e^-SEQUENCE_ALLELE_MARGIN must round to 0 as a float");

/// Return the costs that make the string aligner find the alignment of a read's bases to a
/// sequence that `scorer` scores highest (see `score_spanned`).
static StringAlignerParams sequence_aligner(const EditAlignmentScorer& scorer) {
    StringAlignerParams aligner;
    aligner.mismatch = 2 * ((int32_t)scorer.match + (int32_t)scorer.mismatch);
    aligner.gap_open = 2 * std::max(0, (int32_t)scorer.gap_open - (int32_t)scorer.gap_extension);
    aligner.gap_extend = 2 * (int32_t)scorer.gap_extension + (int32_t)scorer.match;
    aligner.long_gaps = false;
    aligner.wavefront = true;
    return aligner;
}

GraphAlignedAlleleLikelihoodCalculator::SequenceAlleles::SequenceAlleles(
    const HandleGraph& graph, const MaterializedSite& site, const EditAlignmentScorer& scorer) {
    const CandidateAlleles& alleles = site.alleles;
    bool found = false;
    for (size_t a = 0; a < alleles.walks.size(); ++a) {
        found = found || !alleles.spelled_by_walk(a);
    }
    if (!found || site.bounds_inside_nodes(graph)) {
        return;
    }
    has_sequence = found;
    for (size_t a = 0; a < alleles.walks.size(); ++a) {
        is_sequence.push_back(!alleles.spelled_by_walk(a));
    }
    set(graph, site);
    if (start == end) {
        return;
    }
    const size_t before = graph.get_length(site.start);
    const size_t after = graph.get_length(site.end);
    for (size_t a = 0; a < alleles.walks.size(); ++a) {
        const Traversal& walk = alleles.walks[a];
        const string spelled = alleles.sequence(graph, a);
        if (walk.size() < 2 || walk.front() != site.start || walk.back() != site.end
            || spelled.size() < before + after) {
            interiors.clear();
            return;
        }
        interiors.push_back(spelled.substr(before, spelled.size() - before - after));
    }
    aligned = true;
}

bool GraphAlignedAlleleLikelihoodCalculator::SnarlBounds::spanned_by(
    const vector<ReadStep>& read_steps) const {
    if (read_steps.size() < 2 || read_steps.front().node_id != start
        || read_steps.front().backward != start_backward || read_steps.back().node_id != end
        || read_steps.back().backward != end_backward) {
        return false;
    }
    for (size_t i = 1; i < read_steps.size(); ++i) {
        const ReadStep& step = read_steps[i];
        if (step.read_offset != read_steps[i - 1].read_offset + read_steps[i - 1].read_length) {
            return false;
        }
        if (i + 1 < read_steps.size() && (step.node_id == start || step.node_id == end)) {
            return false;
        }
    }
    return true;
}

void GraphAlignedAlleleLikelihoodCalculator::SequenceAlleles::fill_unaligned(
    vector<double>& row) const {
    double fill = -numeric_limits<double>::infinity();
    if (aligned) {
        for (size_t a = 0; a < row.size(); ++a) {
            if (!is_sequence[a]) {
                fill = std::max(fill, row[a]);
            }
        }
    }
    for (size_t a = 0; a < row.size(); ++a) {
        if (is_sequence[a]) {
            row[a] = fill;
        }
    }
}

optional<GraphAlignedAlleleLikelihoodCalculator::SpannedBases>
GraphAlignedAlleleLikelihoodCalculator::spanned_bases(
    const Alignment& aln, const vector<ReadStep>& read_steps,
    const EditAlignmentScorer& read_scorer) const {
    const ReadStep& first = read_steps.front();
    const ReadStep& last = read_steps.back();
    double nats = 0.0;
    int32_t score = score_shared_node(aln, first, read_scorer, nats)
                    + score_shared_node(aln, last, read_scorer, nats);
    // The bases the read inserts after the last base of the start bound's node, or before the
    // first base of the end bound's, lie between the bounds. Take back what they were charged
    // as gaps on the boundary nodes.
    const auto [from, to] = SnarlBounds::bases_between(first, last, [&](size_t bases) {
        score -= read_scorer.score_gap(bases);
        nats -= params.insertion_gap_nats;
    });
    if (to < from || to > aln.sequence().size()) {
        return std::nullopt;
    }
    if (to - from > params.sequence_allele_max_bases) {
        count_limit(Limit::seq_span_bases, 0, to - from, params.sequence_allele_max_bases);
        return std::nullopt;
    }
    SpannedBases spanned{aln.sequence().substr(from, to - from),
                         read_scorer.get_log_base() * (double)score + nats};
    for (char& b : spanned.bases) {
        b = (char)toupper(b);
    }
    return spanned;
}

bool GraphAlignedAlleleLikelihoodCalculator::score_spanned(const SpannedBases& spanned,
                                                           const SequenceAlleles& sequences,
                                                           vector<double>& row) const {
    // The alleles in order of how near their length is to the read's, which the read is
    // likeliest to fit best. Each after the first is aligned only as far as it can score within
    // `SEQUENCE_ALLELE_MARGIN` nats of the best so far: below that, its entry of the matrix,
    // e^(score - best), is 0 as a float, and it is stored as 0.
    vector<size_t> order(row.size());
    std::iota(order.begin(), order.end(), 0);
    std::ranges::stable_sort(order, {}, [&](size_t a) {
        const size_t length = sequences.interiors[a].size();
        return length > spanned.bases.size() ? length - spanned.bases.size()
                                             : spanned.bases.size() - length;
    });
    vector<double> aligned(row.size());
    double best = -numeric_limits<double>::infinity();
    for (const size_t a : order) {
        const optional<double> interior = sequence_nats(
            spanned.bases, sequences.interiors[a],
            std::isfinite(best) ? optional<double>(best - SEQUENCE_ALLELE_MARGIN - spanned.boundary)
                                : std::nullopt);
        if (!interior) {
            return false;
        }
        aligned[a] = spanned.boundary + *interior;
        best = std::max(best, aligned[a]);
    }
    row = std::move(aligned);
    return true;
}

optional<double> GraphAlignedAlleleLikelihoodCalculator::sequence_nats(
    const string& bases, const string& sequence, optional<double> at_least) const {
    StringAlignerParams aligner = sequence_aligner(plain_scorer);
    // Each unit of cost takes this much from the score at least: an insertion gap gives back
    // `insertion_gap_nats`, and costs what a gap of one base does or more.
    const double per_cost = 0.5 * plain_scorer.get_log_base()
                            - std::max(params.insertion_gap_nats, 0.0)
                                  / (double)aligner.gap_cost(1);
    if (at_least && per_cost > 0.0) {
        const double matched = 0.5 * plain_scorer.get_log_base() * (double)plain_scorer.match
                               * (double)(sequence.size() + bases.size());
        aligner.max_cost = (int64_t)std::ceil(std::max(matched - *at_least, 0.0) / per_cost);
        // Every alignment has a gap of the bases one of the two has more than the other.
        const size_t apart = bases.size() > sequence.size() ? bases.size() - sequence.size()
                                                            : sequence.size() - bases.size();
        if (aligner.gap_cost(apart) > aligner.max_cost) {
            return -numeric_limits<double>::infinity();
        }
    }
    // The cost of the alignment, and its gaps of read bases: runs of bases the read has and
    // the sequence lacks.
    optional<StringAlignment> alignment = align_global(sequence, bases, aligner);
    if (!alignment) {
        return aligner.max_cost < 0 ? std::nullopt
                                    : optional<double>(-numeric_limits<double>::infinity());
    }
    // The gaps are counted with each as far left as it goes, where gaps that touch are one, so
    // that the count is the same whichever alignment of the least cost was found.
    left_align_gaps(sequence, bases, alignment->runs);
    const int64_t cost = alignment->cost;
    const size_t gaps = (size_t)std::ranges::count(alignment->runs, AlignmentOp::Insertion,
                                                   &AlignmentRun::op);
    const double interior = 0.5 * ((double)plain_scorer.match
                                       * (double)(sequence.size() + bases.size())
                                   - (double)cost);
    return plain_scorer.get_log_base() * interior + params.insertion_gap_nats * (double)gaps;
}

}
