/** \file read_pairing.cpp
 *
 * Scores a read against an allele by pairing the steps of their two walks: by the greedy
 * pairing, or by the best pairing in a banded grid. Methods of
 * GraphAlignedAlleleLikelihoodCalculator.
 */

#include "allele_likelihood.hpp"
#include "allele_likelihood_internal.hpp"
#include "../src/path.hpp"
#include "../src/alignment.hpp"
#include "limit_counts.hpp"

#include <algorithm>
#include <cassert>
#include <cstdint>
#include <limits>
#include <string>
#include <unordered_map>
#include <unordered_set>
#include <utility>
#include <vector>

namespace vg {

using namespace std;

vector<GraphAlignedAlleleLikelihoodCalculator::AlleleStep>
GraphAlignedAlleleLikelihoodCalculator::get_allele_steps(const Traversal& walk,
                                                         const StepSequences* own) const {
    vector<AlleleStep> steps;
    steps.reserve(walk.size());
    for (size_t i = 0; i < walk.size(); ++i) {
        AlleleStep step;
        step.node_id = graph.get_id(walk[i]);
        step.backward = graph.get_is_reverse(walk[i]);
        step.sequence = graph.get_sequence(walk[i]);
        if (own != nullptr && own->at(i) != step.sequence) {
            step.sequence = own->at(i);
            step.own_sequence = true;
        }
        steps.push_back(std::move(step));
    }
    return steps;
}

size_t GraphAlignedAlleleLikelihoodCalculator::spelled_length(const vector<AlleleStep>& steps,
                                                              size_t from, size_t to) {
    size_t length = 0;
    for (size_t j = from; j < to; ++j) {
        length += steps[j].sequence.size();
    }
    return length;
}

Alignment site_span_of(const SiteRead& read, const unordered_set<nid_t>& site_nodes) {
    const Alignment& aln = *read.aln;
    const Path& path = aln.path();
    int64_t first = -1;
    int64_t last = -1;
    size_t from = 0;
    size_t to = 0;
    if (read.indexed()) {
        // Take both ends from the mappings the source found, and the read offset before each,
        // without walking the rest of the read.
        for (size_t k = 0; k < read.mapping_count; ++k) {
            auto i = (int64_t)read.mappings[k];
            if (!site_nodes.contains(path.mapping(i).position().node_id())) {
                continue;
            }
            if (first < 0) {
                first = i;
                from = read.read_offsets[i];
            }
            last = i;
            to = (size_t)read.read_offsets[i] + (size_t)mapping_to_length(path.mapping(i));
        }
    } else {
        size_t offset = 0;
        for (int64_t i = 0; i < path.mapping_size(); ++i) {
            auto to_length = (size_t)mapping_to_length(path.mapping(i));
            if (site_nodes.contains(path.mapping(i).position().node_id())) {
                if (first < 0) {
                    first = i;
                    from = offset;
                }
                last = i;
                to = offset + to_length;
            }
            offset += to_length;
        }
    }
    if (first < 0) {
        // The caller has already found that the read visits the site, so this cannot happen.
        // Flipping the whole alignment would still give the same scores.
        return aln;
    }

    Alignment span;
    span.set_name(aln.name());
    span.set_mapping_quality(aln.mapping_quality());
    to = min(to, aln.sequence().size());
    if (from < to) {
        span.set_sequence(aln.sequence().substr(from, to - from));
        if (aln.quality().size() >= to) {
            span.set_quality(aln.quality().substr(from, to - from));
        }
    }
    Path* out = span.mutable_path();
    for (int64_t i = first; i <= last; ++i) {
        *out->add_mapping() = path.mapping(i);
    }
    return span;
}

bool GraphAlignedAlleleLikelihoodCalculator::get_read_steps(
    const SiteRead& read, const unordered_set<nid_t>& site_nodes,
    const unordered_set<nid_t>& boundary_nodes, vector<ReadStep>& steps_out) const {

    steps_out.clear();
    const Alignment& aln = *read.aln;
    const Path& path = aln.path();

    bool touches_interior = false;

    auto take = [&](int64_t i, size_t read_offset) {
        const Mapping& mapping = path.mapping(i);
        nid_t node_id = mapping.position().node_id();
        if (!site_nodes.contains(node_id)) {
            return;
        }
        ReadStep step;
        step.node_id = node_id;
        step.backward = mapping.position().is_reverse();
        step.read_offset = read_offset;
        step.read_length = (size_t)mapping_to_length(mapping);
        step.mapping = &mapping;
        step.mapping_index = i;
        steps_out.push_back(step);

        if (!boundary_nodes.contains(node_id)) {
            touches_interior = true;
        }
    };

    if (read.indexed()) {
        // Take the mappings the source found inside the queried ranges, which it hands over in
        // ascending order, with their read offsets.
        for (size_t k = 0; k < read.mapping_count; ++k) {
            take((int64_t)read.mappings[k], read.read_offsets[read.mappings[k]]);
        }
    } else {
        // Count the read offset across every mapping, including those outside the site, so that
        // the offsets of the ones inside are right.
        size_t read_offset = 0;
        for (int64_t i = 0; i < path.mapping_size(); ++i) {
            take(i, read_offset);
            read_offset += (size_t)mapping_to_length(path.mapping(i));
        }
    }

    if (steps_out.empty()) {
        return false;
    }

    // A read can tell the alleles apart if it touches an interior node, or if it moves between
    // two different nodes of the site. The second case includes a read that crosses straight from
    // one boundary node to the other, which supports an allele that deletes the site's interior.
    bool uses_internal_edge = false;
    for (size_t i = 1; i < steps_out.size(); ++i) {
        if (steps_out[i].node_id != steps_out[i - 1].node_id) {
            uses_internal_edge = true;
            break;
        }
    }

    if (!touches_interior && !uses_internal_edge) {
        // The read stays inside one boundary node, and fits every allele equally.
        steps_out.clear();
        return false;
    }

    return true;
}

bool GraphAlignedAlleleLikelihoodCalculator::read_is_reverse_of_alleles(
    const vector<ReadStep>& read_steps,
    const unordered_map<nid_t, bool>& allele_orientations) const {

    // Vote over the read's visits, so that one node the alleles visit in different orientations
    // cannot decide it.
    size_t agree = 0;
    size_t disagree = 0;
    for (const ReadStep& step : read_steps) {
        auto found = allele_orientations.find(step.node_id);
        if (found == allele_orientations.end()) {
            continue;
        }
        if (found->second == step.backward) {
            ++agree;
        } else {
            ++disagree;
        }
    }
    return disagree > agree;
}

int32_t GraphAlignedAlleleLikelihoodCalculator::score_shared_node(
    const Alignment& aln, const ReadStep& step, const EditAlignmentScorer& read_scorer,
    double& nat_adjust, const AlleleStep* allele_step) const {

    int32_t score = 0;
    const string& seq = aln.sequence();
    const string& qual = aln.quality();
    size_t read_pos = step.read_offset;
    const string* own = (allele_step != nullptr && allele_step->own_sequence)
                            ? &allele_step->sequence : nullptr;
    auto node_pos = (size_t)step.mapping->position().offset();

    for (int64_t i = 0; i < step.mapping->edit_size(); ++i) {
        const Edit& edit = step.mapping->edit(i);
        auto to_len = (size_t)edit.to_length();
        auto from_len = (size_t)edit.from_length();

        if (read_pos + to_len > seq.size()) {
            // The alignment is malformed. Do not read past the sequence.
            break;
        }

        if (from_len == to_len && own != nullptr) {
            score += score_substitution(aln, read_pos, to_len, *own, node_pos, read_scorer);
        } else if (from_len == to_len) {
            auto begin = seq.begin() + read_pos;
            auto end = begin + to_len;
            auto qual_begin = qual.empty() ? seq.begin() : qual.begin() + read_pos;
            if (edit.sequence().empty()) {
                score += read_scorer.score_exact_match(begin, end, qual_begin);
            } else {
                score += read_scorer.score_mismatch(begin, end, qual_begin);
            }
        } else if (from_len > to_len) {
            // The read lacks bases of the node.
            score += read_scorer.score_gap(from_len - to_len);
        } else {
            // The read carries bases the node lacks.
            score += read_scorer.score_gap(to_len - from_len);
            nat_adjust += params.insertion_gap_nats;
        }

        read_pos += to_len;
        node_pos += from_len;
    }

    return score;
}

int32_t GraphAlignedAlleleLikelihoodCalculator::score_substitution(
    const Alignment& aln, size_t read_offset, size_t length, const string& allele_bases,
    size_t allele_offset, const EditAlignmentScorer& read_scorer) const {

    int32_t score = 0;
    const string& seq = aln.sequence();
    const string& qual = aln.quality();

    // Walk the two sequences together, and score each run of equal bases, or of differing
    // bases, in one call.
    size_t i = 0;
    while (i < length) {
        if (read_offset + i >= seq.size() || allele_offset + i >= allele_bases.size()) {
            break;
        }
        bool matching = seq[read_offset + i] == allele_bases[allele_offset + i];
        size_t run = 1;
        while (i + run < length && read_offset + i + run < seq.size() &&
               allele_offset + i + run < allele_bases.size() &&
               (seq[read_offset + i + run] == allele_bases[allele_offset + i + run]) == matching) {
            ++run;
        }

        auto begin = seq.begin() + read_offset + i;
        auto end = begin + run;
        auto qual_begin = qual.empty() ? seq.begin() : qual.begin() + read_offset + i;
        score += matching ? read_scorer.score_exact_match(begin, end, qual_begin)
                          : read_scorer.score_mismatch(begin, end, qual_begin);
        i += run;
    }

    return score;
}

int32_t GraphAlignedAlleleLikelihoodCalculator::score_node_substitution(
    const Alignment& aln, const ReadStep& read_step, const AlleleStep& allele_step,
    const EditAlignmentScorer& read_scorer, double& nat_adjust) const {

    // Score the overlapping bases one by one, so that an equal-length pair of nodes, as at a SNP,
    // costs mismatches rather than two gaps.
    const size_t shared = min(read_step.read_length, allele_step.sequence.size());
    int32_t score = score_substitution(aln, read_step.read_offset, shared, allele_step.sequence, 0,
                                       read_scorer);

    // Charge the difference in length as a gap.
    const size_t difference = read_step.read_length > allele_step.sequence.size()
                                  ? read_step.read_length - allele_step.sequence.size()
                                  : allele_step.sequence.size() - read_step.read_length;
    if (difference > 0) {
        score += read_scorer.score_gap(difference);
        if (read_step.read_length > allele_step.sequence.size()) {
            nat_adjust += params.insertion_gap_nats;
        }
    }
    return score;
}

void GraphAlignedAlleleLikelihoodCalculator::prepare_read_scratch(
    const Alignment& aln, const vector<ReadStep>& read_steps,
    const EditAlignmentScorer& read_scorer, ReadScratch& scratch) const {

    const size_t m = read_steps.size();
    scratch.own.assign(m, 0);
    scratch.own_nats.assign(m, 0.0);
    scratch.keys.clear();
    scratch.keys.reserve(m);
    for (size_t i = 0; i < m; ++i) {
        double nats = 0.0;
        scratch.own[i] = score_shared_node(aln, read_steps[i], read_scorer, nats);
        scratch.own_nats[i] = nats;
        scratch.keys.push_back(step_key(read_steps[i].node_id, read_steps[i].backward));
    }
    std::ranges::sort(scratch.keys);
}

vector<int64_t> GraphAlignedAlleleLikelihoodCalculator::sorted_allele_keys(
    const vector<AlleleStep>& allele_steps) {

    vector<int64_t> keys;
    keys.reserve(allele_steps.size());
    for (const AlleleStep& a : allele_steps) {
        keys.push_back(step_key(a.node_id, a.backward));
    }
    std::ranges::sort(keys);
    return keys;
}

GraphAlignedAlleleLikelihoodCalculator::AlleleStepPositions
GraphAlignedAlleleLikelihoodCalculator::index_allele_steps(
    const vector<AlleleStep>& allele_steps) {
    AlleleStepPositions positions;
    positions.reserve(allele_steps.size() * 2);
    for (size_t j = 0; j < allele_steps.size(); ++j) {
        positions[step_key(allele_steps[j].node_id, allele_steps[j].backward)]
            .push_back((uint32_t)j);
    }
    return positions;
}

/// Return the first index at or after `from` at which `positions` lists the visit `key`, or the
/// largest size_t if there is none.
static size_t next_occurrence(const unordered_map<int64_t, vector<uint32_t>>& positions,
                              int64_t key, size_t from) {
    auto found = positions.find(key);
    if (found == positions.end()) {
        return numeric_limits<size_t>::max();
    }
    auto at = std::ranges::lower_bound(found->second, (uint32_t)from);
    return at == found->second.end() ? numeric_limits<size_t>::max() : *at;
}

int32_t GraphAlignedAlleleLikelihoodCalculator::score_by_greedy_pairing(
    const Alignment& aln, const vector<ReadStep>& read_steps,
    const vector<AlleleStep>& allele_steps, const AlleleStepPositions& allele_positions,
    const EditAlignmentScorer& read_scorer, double& nat_adjust) const {

    int32_t score = 0;
    size_t allele_index = 0;
    bool have_anchor = false;
    size_t bases_accounted = 0;

    // Make a run of unpaired read visits after the first same-visit pair one gap, as optimal
    // pairing does, so that a pairing scores the same whichever search found it. The first visit
    // of the run opens the gap and the others extend it. Before that pair, each unpaired read
    // visit is a gap of its own. A visit with no read bases is no gap, and neither starts nor ends
    // a run.
    const int32_t extend_per_base = read_scorer.score_gap(2) - read_scorer.score_gap(1);
    bool in_insertion = false;
    auto leave_unpaired = [&](const ReadStep& step) {
        if (step.read_length == 0) {
            return;
        }
        if (in_insertion) {
            score += (int32_t)step.read_length * extend_per_base;
        } else {
            score += read_scorer.score_gap(step.read_length);
            in_insertion = have_anchor;
        }
        nat_adjust += params.insertion_gap_nats;
        bases_accounted += step.read_length;
    };

    // Find the last read visit of each kind, to tell whether the read makes an allele visit later.
    unordered_map<int64_t, size_t> read_last_visit;
    read_last_visit.reserve(read_steps.size() * 2);
    for (size_t i = 0; i < read_steps.size(); ++i) {
        read_last_visit[step_key(read_steps[i].node_id, read_steps[i].backward)] = i;
    }

    for (size_t read_index = 0; read_index < read_steps.size(); ++read_index) {
        const ReadStep& read_step = read_steps[read_index];
        const int64_t read_key = step_key(read_step.node_id, read_step.backward);
        const size_t found = next_occurrence(allele_positions, read_key, allele_index);

        if (found != numeric_limits<size_t>::max()) {
            // The allele makes this read visit. Charge the allele visits skipped since the
            // previous pair as a deletion. Allele visits before the first pair are outside the
            // read and cost nothing, so that a read is not penalised for being short.
            const size_t deleted = have_anchor ? spelled_length(allele_steps, allele_index, found)
                                               : 0;
            if (deleted > 0) {
                score += read_scorer.score_gap(deleted);
            }
            score += score_shared_node(aln, read_step, read_scorer, nat_adjust,
                                       &allele_steps[found]);
            bases_accounted += read_step.read_length;
            have_anchor = true;
            in_insertion = false;
            allele_index = found + 1;
            continue;
        }

        if (allele_index >= allele_steps.size()) {
            // The allele is used up but the read goes on. Charge the rest of the read as an
            // insertion, so that every allele is scored over the same read bases.
            leave_unpaired(read_step);
            continue;
        }

        // A visit that the read and the allele both make may not be substituted for another, as
        // in optimal pairing. If the read makes the current allele visit anywhere, or the allele
        // made this read visit before the current allele visit, leave the read visit unpaired.
        // The allele visit stays to be paired later, or to be charged as a deletion at the next
        // pair.
        const AlleleStep& allele_step = allele_steps[allele_index];
        if (read_last_visit.contains(step_key(allele_step.node_id, allele_step.backward))
            || allele_positions.contains(read_key)) {
            leave_unpaired(read_step);
            continue;
        }

        // The read and the allele put different nodes here.
        score += score_node_substitution(aln, read_step, allele_step, read_scorer, nat_adjust);
        bases_accounted += read_step.read_length;
        in_insertion = false;
        ++allele_index;
    }

    // Check that every read base inside the site was scored, whatever the allele.
    size_t window_bases = 0;
    for (const ReadStep& read_step : read_steps) {
        window_bases += read_step.read_length;
    }
    assert(bases_accounted == window_bases);

    return score;
}

/**
 * A dynamic-programming grid that finds the optimal pairing of the visits of one read with those
 * of one allele.
 *
 * Base-level edits are still read off the mapper's alignment. Only the pairing of visits is
 * searched. Row i of the grid holds the best scores after the first i read visits, and column j
 * after the first j allele visits. Each cell has four states:
 *
 *   P  No shared visit is paired yet, in the leading flank. Allele visits cost nothing here, since
 *      allele sequence before the read is not the read's to explain. Read visits are still
 *      charged. Pairing a shared visit leaves P for M, and a substitution does not.
 *   M  This read visit is paired with this allele visit.
 *   I  We are inside a run of read visits the allele lacks.
 *   D  We are inside a run of allele visits the read lacks.
 *
 * Pairing the same visit scores the read's own edits in it. Pairing two visits that each appear
 * nowhere in the other sequence is a substitution. A visit the read and the allele share may not
 * be paired with a different visit, though it may be left unpaired.
 *
 * I and D may follow each other directly. Base-level alignment usually forbids that, as a
 * duplicate of a substitution. Here a substitution scores two different nodes base by base, which
 * gives a different score from a deletion next to an insertion.
 *
 * A run of inserted read visits after the first match is one gap, as in greedy pairing. A read
 * visit with no bases is no gap when left unpaired, and its row passes every state through.
 *
 * Each cell also carries the `insertion_gap_nats` total of its own best path.
 */
class GraphAlignedAlleleLikelihoodCalculator::PairingGrid {
public:
    PairingGrid(const GraphAlignedAlleleLikelihoodCalculator& calculator, const Alignment& aln,
                const vector<ReadStep>& read_steps, const vector<AlleleStep>& allele_steps,
                const ReadScratch& scratch, const vector<int64_t>& allele_keys,
                const EditAlignmentScorer& read_scorer)
        : calculator(calculator), aln(aln), read_steps(read_steps), allele_steps(allele_steps),
          scratch(scratch), allele_keys(allele_keys), read_scorer(read_scorer),
          extend_per_base(read_scorer.score_gap(2) - read_scorer.score_gap(1)) {
    }

    /**
     * Fill the grid and return the score of the best pairing.
     *
     * The best pairing ends in state P, M or I in the last row. It may not end in D, which has
     * charged allele visits after the read. It may end in P, so that a read that pairs nothing
     * still gets a finite score.
     *
     * @param nat_adjust Gets the `insertion_gap_nats` of the best pairing added to it.
     */
    int32_t best_score(double& nat_adjust);

private:
    /// A score in one state of one cell, with the `insertion_gap_nats` total of its path.
    struct Cell {
        int32_t score;
        double nats;
    };

    /// One row of the grid, with a cell for each column in each state.
    struct Row {
        vector<Cell> P;
        vector<Cell> M;
        vector<Cell> I;
        vector<Cell> D;

        /// Fill the row with `width` unreachable cells.
        void reset(size_t width);
        /// Make the cells in columns [from, to) unreachable.
        void clear(size_t from, size_t to);
    };

    /// The score of an unreachable state, low enough that adding to it cannot overflow.
    static constexpr int32_t NEG = numeric_limits<int32_t>::min() / 4;
    static constexpr Cell NONE{NEG, 0.0};

    /// The number of cells above which only a band of the grid is filled.
    static constexpr size_t BAND_THRESHOLD = 20000;
    /// How far the band extends on each side of the shared visits.
    static constexpr size_t BAND_WIDTH = 64;

    /// Return the higher-scoring cell, or `a` on a tie.
    static Cell better(const Cell& a, const Cell& b) { return a.score >= b.score ? a : b; }

    /// Return `c` with `d` added to its score and `dn` to its nats, or an unreachable cell.
    static Cell plus(const Cell& c, int32_t d, double dn) {
        return c.score == NEG ? Cell{NEG, 0.0} : Cell{c.score + d, c.nats + dn};
    }

    /// Fill `band_from` and `band_to` with the first and last column to fill in each row.
    void find_band();

    /// Return the score of pairing read visit `i` (from 1) with allele visit `as`, or NEG where
    /// the pairing is forbidden.
    int32_t pair_score(size_t i, const AlleleStep& as, bool is_match, double& pair_nats) const;

    /// Fill row `i` (from 1) of the grid from the row before it.
    void fill_row(size_t i, const Row& previous, Row& current) const;

    const GraphAlignedAlleleLikelihoodCalculator& calculator;
    const Alignment& aln;
    const vector<ReadStep>& read_steps;
    const vector<AlleleStep>& allele_steps;
    const ReadScratch& scratch;
    const vector<int64_t>& allele_keys;
    const EditAlignmentScorer& read_scorer;
    /// The cost of extending an open gap by one more base.
    ///
    /// We take it as the difference between a two-base and a one-base gap, because the scorer
    /// does not expose its gap extension score.
    const int32_t extend_per_base;
    /// Whether only a band of each row is filled.
    bool banded = false;
    /// The first column filled in each row, when banded.
    vector<size_t> band_from;
    /// The last column filled in each row, when banded.
    vector<size_t> band_to;
};

void GraphAlignedAlleleLikelihoodCalculator::PairingGrid::Row::reset(size_t width) {
    P.assign(width, NONE);
    M.assign(width, NONE);
    I.assign(width, NONE);
    D.assign(width, NONE);
}

void GraphAlignedAlleleLikelihoodCalculator::PairingGrid::Row::clear(size_t from, size_t to) {
    for (size_t j = from; j < to; ++j) {
        P[j] = NONE;
        M[j] = NONE;
        I[j] = NONE;
        D[j] = NONE;
    }
}

void GraphAlignedAlleleLikelihoodCalculator::PairingGrid::find_band() {
    // A read and an allele usually differ at a few nodes, so the best pairing stays near the path
    // through their shared visits. The match cell of a shared visit at read step i_s and allele
    // step j_s is (i_s + 1, j_s + 1). The band of row i spans the projections, along the
    // diagonal, of the last shared match cell in row i or earlier and of the first one after row
    // i, widened by BAND_WIDTH on each side. Between two shared visits the band therefore holds
    // every cell of a deletion or an insertion that joins them, however long. Where they share a
    // diagonal, the band is centred on it.
    const size_t m = read_steps.size();
    const size_t n = allele_steps.size();
    band_from.assign(m + 1, 0);
    band_to.assign(m + 1, 0);
    size_t a_index = 0;
    vector<pair<size_t, size_t>> shared;
    for (size_t i = 0; i < m; ++i) {
        for (size_t j = a_index; j < n; ++j) {
            if (allele_steps[j].node_id == read_steps[i].node_id &&
                allele_steps[j].backward == read_steps[i].backward) {
                shared.emplace_back(i + 1, j + 1);
                a_index = j + 1;
                break;
            }
        }
    }
    // shared[s - 1] is the last match cell in row i or earlier, and shared[s] the first after it.
    size_t s = 0;
    for (size_t i = 0; i <= m; ++i) {
        while (s < shared.size() && shared[s].first <= i) {
            ++s;
        }
        // With no shared visit at all, use the diagonal i == j.
        size_t from = i;
        size_t to = i;
        if (s > 0) {
            from = shared[s - 1].second + (i - shared[s - 1].first);
            to = from;
        }
        if (s < shared.size()) {
            const size_t ahead = shared[s].second - min(shared[s].second, shared[s].first - i);
            from = s > 0 ? min(from, ahead) : ahead;
            to = s > 0 ? max(to, ahead) : ahead;
        }
        from = min(from, n);
        to = min(to, n);
        band_from[i] = from > BAND_WIDTH ? from - BAND_WIDTH : 1;
        band_to[i] = min(n, to + BAND_WIDTH);
    }
}

int32_t GraphAlignedAlleleLikelihoodCalculator::PairingGrid::pair_score(
    size_t i, const AlleleStep& as, bool is_match, double& pair_nats) const {
    const ReadStep& rs = read_steps[i - 1];
    if (is_match && as.own_sequence) {
        // Score against the allele's own sequence, which the read's stored score of the node
        // does not know.
        return calculator.score_shared_node(aln, rs, read_scorer, pair_nats, &as);
    }
    if (is_match) {
        pair_nats = scratch.own_nats[i - 1];
        return scratch.own[i - 1];
    }
    // Membership is an exact test of sharing while neither sequence repeats a node. With a repeat
    // it forbids some substitutions it need not, so the result can be less than optimal, but is
    // still a valid pairing.
    if (!std::ranges::binary_search(allele_keys, step_key(rs.node_id, rs.backward)) &&
        !std::ranges::binary_search(scratch.keys, step_key(as.node_id, as.backward))) {
        return calculator.score_node_substitution(aln, rs, as, read_scorer, pair_nats);
    }
    return NEG;
}

void GraphAlignedAlleleLikelihoodCalculator::PairingGrid::fill_row(size_t i, const Row& previous,
                                                                   Row& current) const {
    const size_t n = allele_steps.size();
    const ReadStep& rs = read_steps[i - 1];
    const auto rlen = (int32_t)rs.read_length;
    const int32_t rgap = read_scorer.score_gap(rs.read_length);
    const double rnat = calculator.params.insertion_gap_nats;
    const bool no_bases = rs.read_length == 0;
    const Row& p = previous;
    Row& c = current;

    c.P[0] = no_bases ? p.P[0] : plus(p.P[0], rgap, rnat);
    c.M[0] = NONE;
    c.I[0] = no_bases ? p.I[0]
                      : better(plus(better(p.M[0], p.D[0]), rgap, rnat),
                               plus(p.I[0], rlen * extend_per_base, rnat));
    c.D[0] = NONE;

    size_t j_lo = 1;
    size_t j_hi = n;
    if (banded) {
        j_lo = band_from[i];
        j_hi = band_to[i];
        // Clear the cells outside the band, which hold values from two rows ago.
        c.clear(1, j_lo);
        c.clear(j_hi + 1, n + 1);
    }
    for (size_t j = j_lo; j <= j_hi; ++j) {
        const AlleleStep& as = allele_steps[j - 1];
        const auto alen = (int32_t)as.sequence.size();
        const int32_t agap = read_scorer.score_gap(as.sequence.size());
        const bool is_match = (as.node_id == rs.node_id && as.backward == rs.backward);

        double pair_nats = 0.0;
        const int32_t pair = pair_score(i, as, is_match, pair_nats);
        if (pair == NEG) {
            c.M[j] = NONE;
            c.P[j] = NONE;
        } else if (is_match) {
            // A match closes the flank, so it may be entered from P as well.
            c.M[j] = plus(better(better(p.M[j - 1], p.P[j - 1]), better(p.I[j - 1], p.D[j - 1])),
                          pair, pair_nats);
            c.P[j] = NONE;
        } else {
            c.M[j] = plus(better(p.M[j - 1], better(p.I[j - 1], p.D[j - 1])), pair, pair_nats);
            c.P[j] = plus(p.P[j - 1], pair, pair_nats);
        }
        // Delete leading allele visits for free.
        c.P[j] = better(c.P[j], c.P[j - 1]);

        if (no_bases) {
            // Leaving a visit with no bases unpaired keeps the state it follows.
            c.M[j] = better(c.M[j], p.M[j]);
            c.P[j] = better(c.P[j], p.P[j]);
            c.I[j] = p.I[j];
        } else {
            // Insert the read visit before any anchor.
            c.P[j] = better(c.P[j], plus(p.P[j], rgap, rnat));
            // A shared visit may be left unpaired, though it may not be substituted. A gap can
            // explain a read with poor edits inside a shared node better.
            c.I[j] = better(plus(better(p.M[j], p.D[j]), rgap, rnat),
                            plus(p.I[j], rlen * extend_per_base, rnat));
        }
        c.D[j] = better(plus(better(c.M[j - 1], c.I[j - 1]), agap, 0.0),
                        plus(c.D[j - 1], alen * extend_per_base, 0.0));
        if (no_bases) {
            c.D[j] = better(c.D[j], p.D[j]);
        }
    }
}

int32_t GraphAlignedAlleleLikelihoodCalculator::PairingGrid::best_score(double& nat_adjust) {
    const size_t m = read_steps.size();
    const size_t n = allele_steps.size();

    // Fill only a band of the grid at large sites. The band can miss the best pairing, so there
    // the search is an approximation.
    banded = m * n > BAND_THRESHOLD;
    if (banded) {
        find_band();
    }

    thread_local Row previous;
    thread_local Row current;
    previous.reset(n + 1);
    current.reset(n + 1);
    for (size_t j = 0; j <= n; ++j) {
        // Any allele prefix may be skipped for free.
        previous.P[j] = Cell{0, 0.0};
    }

    for (size_t i = 1; i <= m; ++i) {
        fill_row(i, previous, current);
        std::swap(previous, current);
    }

    // Each read visit is taken by exactly one transition, so every read base inside the site is
    // scored, whatever the allele.
    Cell best = NONE;
    for (size_t j = 0; j <= n; ++j) {
        best = better(best, better(previous.P[j], better(previous.M[j], previous.I[j])));
    }
    assert(best.score != NEG);
    if (banded) {
        // Whether a best cell of the last row lies on an edge of its band that cuts the grid. P
        // carries its best rightward along a row for free, so a P cell is at the edge only where
        // it did not take its score from the cell before it.
        auto best_at = [&](size_t j) {
            const bool p_here = previous.P[j].score == best.score
                                && (j == band_from[m] || previous.P[j - 1].score != best.score);
            return p_here || std::max(previous.M[j].score, previous.I[j].score) == best.score;
        };
        const bool at_edge = (band_from[m] > 1 && best_at(band_from[m]))
                             || (band_to[m] < n && best_at(band_to[m]));
        count_limit(Limit::pairing_band, at_edge ? 1 : 0, m * n, BAND_THRESHOLD);
    }
    nat_adjust += best.nats;
    return best.score;
}

int32_t GraphAlignedAlleleLikelihoodCalculator::score_by_optimal_pairing(
    const Alignment& aln, const vector<ReadStep>& read_steps,
    const vector<AlleleStep>& allele_steps, const ReadScratch& scratch,
    const vector<int64_t>& allele_keys, const EditAlignmentScorer& read_scorer,
    double& nat_adjust) const {
    PairingGrid grid(*this, aln, read_steps, allele_steps, scratch, allele_keys, read_scorer);
    return grid.best_score(nat_adjust);
}

}
