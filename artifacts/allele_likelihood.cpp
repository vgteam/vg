#include "allele_likelihood.hpp"
#include "allele_likelihood_internal.hpp"
#include "limit_counts.hpp"
#include "windowed_read_source.hpp"
#include "../src/alignment.hpp"
#include "../src/path.hpp"

#include <algorithm>
#include <cctype>
#include <cstdint>
#include <functional>
#include <iterator>
#include <limits>
#include <map>
#include <memory>
#include <optional>
#include <stdexcept>
#include <string>
#include <tuple>
#include <unordered_map>
#include <unordered_set>
#include <utility>
#include <vector>

#include <omp.h>

namespace vg {

using namespace std;

GraphAlignedAlleleLikelihoodCalculator::GraphAlignedAlleleLikelihoodCalculator(
    const PathHandleGraph& graph, const SiteReadSource& read_source,
    const EditAlignmentScorer& qual_scorer, const EditAlignmentScorer& plain_scorer, const Params& params)
    : graph(graph), read_source(read_source),
      qual_scorer(qual_scorer), plain_scorer(plain_scorer), params(params) {
}

/**
 * The two pins of a site, where the anchors place each read in the site's bounds.
 *
 * Each pin is an offset along the forward strand of its node. The start pin follows the start
 * node, and the end pin precedes the end node, in the site's direction. A site inside nodes puts
 * its start pin after the walk base before the bases its alleles change. It puts its end pin
 * before the base after them, or after the last of them where they end the walk. Where they
 * change no bases, its two pins are one.
 */
struct GraphAlignedAlleleLikelihoodCalculator::SitePins {
    handle_t start_handle;
    handle_t end_handle;
    int64_t start_pin;
    int64_t end_pin;
    /// Whether the end pin is resolved as an exit pin, against the base before it.
    ///
    /// This is so for a site inside nodes whose changed bases end the walk, leaving no base after
    /// them.
    bool end_exit;
    bool inside_node;

    /// Place the pins of `site`, whose alleles make the changes `changes`.
    SitePins(const HandleGraph& graph, const MaterializedSite& site, const WalkChanges& changes);

    /// Describe the pins in the anchor evidence of the site.
    void describe(const HandleGraph& graph, AnchorSiteEvidence& evidence) const;

    /// Return the anchor record of a read, with its mismapping probability `mismap`.
    AnchorRead anchor_read(const SiteRead& read, const HandleGraph& graph, double mismap,
                           AnchorCounters& counters) const;
};

GraphAlignedAlleleLikelihoodCalculator::SitePins::SitePins(const HandleGraph& graph,
                                                            const MaterializedSite& site,
                                                            const WalkChanges& changes)
    : start_handle(site.start), end_handle(site.end),
      start_pin(graph.get_is_reverse(site.start) ? 0 : (int64_t)graph.get_length(site.start)),
      end_pin(graph.get_is_reverse(site.end) ? (int64_t)graph.get_length(site.end) : 0),
      end_exit(site.bounds_inside_nodes(graph)
               && changes.changed_hi == (int64_t)changes.walk_spelling.size()),
      inside_node(site.bounds_inside_nodes(graph)) {
    if (!inside_node || changes.changed_lo > changes.changed_hi) {
        return;
    }
    const Traversal& walk = site.alleles.walks.front();
    const int64_t lo = changes.changed_lo;
    const int64_t hi = changes.changed_hi;
    start_pin = changes.pin_at(graph, walk, lo, std::max<int64_t>(lo - 1, 0), start_handle);
    end_handle = start_handle;
    if (lo != hi) {
        end_pin = changes.pin_at(graph, walk, hi, hi - (end_exit ? 1 : 0), end_handle);
    } else {
        end_pin = start_pin;
    }
}

void GraphAlignedAlleleLikelihoodCalculator::SitePins::describe(
    const HandleGraph& graph, AnchorSiteEvidence& evidence) const {
    evidence.start_node = graph.get_id(start_handle);
    evidence.end_node = graph.get_id(end_handle);
    evidence.inside_node = inside_node;
    evidence.start_pin = (uint32_t)start_pin;
    evidence.end_pin = (uint32_t)end_pin;
}

AnchorRead GraphAlignedAlleleLikelihoodCalculator::SitePins::anchor_read(
    const SiteRead& read, const HandleGraph& graph, double mismap,
    AnchorCounters& counters) const {
    AnchorRead record;
    record.read = read_names().intern(read.aln->name());
    record.mismap = (float)mismap;
    record.start_pin = resolve_anchor_pin(read, graph, graph.get_id(start_handle),
                                          graph.get_is_reverse(start_handle), true, counters,
                                          inside_node ? start_pin : -1);
    record.end_pin = resolve_anchor_pin(read, graph, graph.get_id(end_handle),
                                        graph.get_is_reverse(end_handle), end_exit, counters,
                                        inside_node ? end_pin : -1);
    return record;
}

/**
 * A table of the alleles of one site, as node visits with sequences, ready for scoring reads.
 */
struct GraphAlignedAlleleLikelihoodCalculator::SiteAlleles {
    /// The visits of each allele.
    vector<vector<AlleleStep>> steps;
    /// The sorted step keys of each allele.
    vector<vector<int64_t>> keys;
    /// Where each step key occurs in each allele, for greedy pairing only.
    vector<AlleleStepPositions> positions;
    /// The orientation in which every allele visits each node, for the nodes where they agree.
    ///
    /// A read aligned to the opposite strand is flipped into the alleles' reading direction by a
    /// vote of these nodes.
    unordered_map<nid_t, bool> orientations;

    /// Fill the keys, positions and orientations from `steps`.
    void index(bool greedy);

    /// Return the length that each allele spells.
    vector<size_t> spelled_lengths() const;

    /**
     * Return the length of each allele without the site's boundary nodes, T_a in the depth term.
     *
     * A read that lies inside one boundary node yields no row, so boundary sequence yields no
     * rows. An allele that deletes the whole interior gets length 0, and lambda then counts only
     * the R - 1 reads that span its junction. A step on a boundary node with its own sequence
     * counts the bases that sequence has more than the node, which are the bases a sequence
     * allele puts between the bounds.
     */
    vector<size_t> interior_lengths(const HandleGraph& graph,
                                    const unordered_set<nid_t>& boundary_nodes) const;

    /**
     * Return the number of bases of each allele that each other allele lacks.
     *
     * A node visited more than once by an allele counts once. A node both alleles visit, but
     * spelled differently by an allele's own sequence, counts the bases outside the longest
     * prefix and suffix the two spellings share.
     */
    vector<vector<size_t>> unique_lengths() const;
};

void GraphAlignedAlleleLikelihoodCalculator::SiteAlleles::index(bool greedy) {
    keys.reserve(steps.size());
    for (const auto& allele : steps) {
        keys.push_back(sorted_allele_keys(allele));
    }
    if (greedy) {
        positions.reserve(steps.size());
        for (const auto& allele : steps) {
            positions.push_back(index_allele_steps(allele));
        }
    }
    unordered_set<nid_t> ambiguous;
    for (const auto& allele : steps) {
        for (const AlleleStep& step : allele) {
            auto found = orientations.find(step.node_id);
            if (found == orientations.end()) {
                orientations[step.node_id] = step.backward;
            } else if (found->second != step.backward) {
                ambiguous.insert(step.node_id);
            }
        }
    }
    for (nid_t node_id : ambiguous) {
        orientations.erase(node_id);
    }
}

vector<size_t> GraphAlignedAlleleLikelihoodCalculator::SiteAlleles::spelled_lengths() const {
    vector<size_t> lengths;
    lengths.reserve(steps.size());
    for (const auto& allele : steps) {
        lengths.push_back(spelled_length(allele, 0, allele.size()));
    }
    return lengths;
}

vector<size_t> GraphAlignedAlleleLikelihoodCalculator::SiteAlleles::interior_lengths(
    const HandleGraph& graph, const unordered_set<nid_t>& boundary_nodes) const {
    vector<size_t> lengths;
    lengths.reserve(steps.size());
    for (const auto& allele : steps) {
        size_t len = 0;
        for (const AlleleStep& step : allele) {
            if (!boundary_nodes.contains(step.node_id)) {
                len += step.sequence.size();
            } else if (step.own_sequence) {
                const size_t node_length = graph.get_length(graph.get_handle(step.node_id));
                len += step.sequence.size() > node_length ? step.sequence.size() - node_length : 0;
            }
        }
        lengths.push_back(len);
    }
    return lengths;
}

vector<vector<size_t>> GraphAlignedAlleleLikelihoodCalculator::SiteAlleles::unique_lengths() const {
    vector<map<nid_t, const AlleleStep*>> content(steps.size());
    for (size_t a = 0; a < steps.size(); ++a) {
        for (const AlleleStep& step : steps[a]) {
            content[a][step.node_id] = &step;
        }
    }
    vector lengths(steps.size(), vector<size_t>(steps.size(), 0));
    for (size_t a = 0; a < content.size(); ++a) {
        for (size_t b = 0; b < content.size(); ++b) {
            if (a == b) {
                continue;
            }
            size_t total = 0;
            for (const auto& [node_id, step] : content[a]) {
                auto other = content[b].find(node_id);
                if (other == content[b].end()) {
                    total += step->sequence.size();
                } else if ((step->own_sequence || other->second->own_sequence)
                           && step->sequence != other->second->sequence) {
                    total += bases_not_shared(step->sequence, other->second->sequence);
                }
            }
            lengths[a][b] = total;
        }
    }
    return lengths;
}

const Alignment* GraphAlignedAlleleLikelihoodCalculator::orient_read(
    const SiteRead& read, const unordered_set<nid_t>& site_nodes,
    const unordered_set<nid_t>& boundary_nodes, const SiteAlleles& alleles,
    vector<ReadStep>& read_steps, Alignment& flipped, vector<ReadStep>* own_steps) const {
    if (!get_read_steps(read, site_nodes, boundary_nodes, read_steps)) {
        return nullptr;
    }
    if (!read_is_reverse_of_alleles(read_steps, alleles.orientations)) {
        return read.aln;
    }
    if (own_steps != nullptr) {
        std::swap(*own_steps, read_steps);
    }
    // Flip only the stretch of the read inside the site.
    function<int64_t(nid_t)> node_length = [&](nid_t node_id) {
        return (int64_t)graph.get_length(graph.get_handle(node_id));
    };
    flipped = reverse_complement_alignment(site_span_of(read, site_nodes), node_length);
    // The stretch holds only the site's mappings, so it needs no index.
    SiteRead flipped_read;
    flipped_read.aln = &flipped;
    if (!get_read_steps(flipped_read, site_nodes, boundary_nodes, read_steps)) {
        // Flipping keeps the nodes the read visits, so this cannot happen.
        return nullptr;
    }
    return &flipped;
}

void GraphAlignedAlleleLikelihoodCalculator::score_row(
    const Alignment& aln, const vector<ReadStep>& read_steps,
    const EditAlignmentScorer& read_scorer, const SiteAlleles& alleles, ReadScratch& scratch,
    vector<double>& row) const {
    const double log_base = read_scorer.get_log_base();
    if (params.optimal_pairing) {
        prepare_read_scratch(aln, read_steps, read_scorer, scratch);
    }
    for (size_t a = 0; a < alleles.steps.size(); ++a) {
        const vector<AlleleStep>& steps = alleles.steps[a];
        if (steps.empty()) {
            // An allele with no visits cannot place the read.
            row[a] = -numeric_limits<double>::infinity();
            continue;
        }
        double nat_adjust = 0.0;
        const int32_t score =
            params.optimal_pairing
                ? score_by_optimal_pairing(aln, read_steps, steps, scratch, alleles.keys[a],
                                           read_scorer, nat_adjust)
                : score_by_greedy_pairing(aln, read_steps, steps, alleles.positions[a],
                                          read_scorer, nat_adjust);
        row[a] = log_base * (double)score + nat_adjust;
    }
}

/// Collect the nodes of `site`, including its boundary nodes, and its boundary nodes alone.
///
/// A site inside nodes is made of the nodes its alleles walk, and has no boundary node. Its bounds
/// are inside its first and last nodes, so every read on them may tell its alleles apart, and
/// their bases all count towards the depth term.
static void collect_site_nodes(const HandleGraph& graph, const MaterializedSite& site,
                               unordered_set<nid_t>& site_nodes,
                               unordered_set<nid_t>& boundary_nodes) {
    if (site.bounds_inside_nodes(graph)) {
        site_nodes.insert(graph.get_id(site.start));
        for (const Traversal& walk : site.alleles.walks) {
            for (const handle_t& h : walk) {
                site_nodes.insert(graph.get_id(h));
            }
        }
    } else {
        const auto [nodes, edges] = site_contents(graph, site.start, site.end, true);
        site_nodes.insert(nodes.begin(), nodes.end());
        boundary_nodes = {graph.get_id(site.start), graph.get_id(site.end)};
    }
}

/// Put `kept`, which holds an entry for each read that the builder kept, in the order of the
/// rows of the matrix it built.
template<typename T>
static void put_in_row_order(vector<T>& kept, const vector<size_t>& order) {
    vector<T> reordered;
    reordered.reserve(order.size());
    for (size_t i : order) {
        reordered.push_back(std::move(kept[i]));
    }
    kept = std::move(reordered);
}

/// Make the read-phasing evidence of a site, before any read is added.
static unique_ptr<PhaseReadEvidence> new_phase_evidence(const vector<size_t>& spelled_lengths,
                                                        bool length_weighted) {
    auto evidence = make_unique<PhaseReadEvidence>();
    evidence->n_alleles = spelled_lengths.size();
    evidence->length_weighted = length_weighted;
    for (size_t length : spelled_lengths) {
        evidence->allele_length.push_back((uint32_t)length);
    }
    return evidence;
}

/// Make the anchor evidence of a site, before any read or pin is added.
static unique_ptr<AnchorSiteEvidence> new_anchor_evidence(const vector<size_t>& spelled_lengths,
                                                          bool length_weighted) {
    auto evidence = make_unique<AnchorSiteEvidence>();
    evidence->n_alleles = spelled_lengths.size();
    evidence->length_weighted = length_weighted;
    for (size_t length : spelled_lengths) {
        evidence->allele_length.push_back((uint32_t)length);
    }
    return evidence;
}

/**
 * Give `matrix` the evidence collected alongside its rows, in its row order.
 *
 * @param order The row order of the builder that made `matrix`.
 * @param anchor The anchor evidence, or null.
 * @param phase The read-phasing evidence, or null.
 */
static void attach_evidence(AlleleReadLikelihoods& matrix, const vector<size_t>& order,
                            unique_ptr<AnchorSiteEvidence> anchor,
                            unique_ptr<PhaseReadEvidence> phase) {
    if (anchor != nullptr) {
        if (anchor->reads.size() == order.size()) {
            put_in_row_order(anchor->reads, order);
        }
        matrix.attach_anchor_evidence(std::move(anchor));
    }
    if (phase != nullptr && phase->read_key.size() == order.size()) {
        put_in_row_order(phase->read_key, order);
    }
    if (phase != nullptr && phase->read_key.size() == matrix.num_reads()) {
        matrix.attach_phase_evidence(std::move(phase));
    }
    // Otherwise drop the phasing evidence. Padding the keys would give every padded read the same
    // key, so they would be taken for one fragment at every site.
}

double GraphAlignedAlleleLikelihoodCalculator::mismap_probability(const Alignment& aln) const {
    // vg's mappers build MAPQ from distinct graph placements, so it measures whether the read
    // could be at another locus, rather than whether another allele of this site fits too. That
    // is the meaning the mismapping term needs.
    return params.use_mismap_term ? phred_to_prob((double)aln.mapping_quality())
                                  : params.min_mismap_prob;
}

namespace {

/// The first fetch this thread holds, while it holds one (see
/// `AlleleLikelihoodCalculator::hold_first_fetch`).
thread_local optional<FirstFetchHold> first_fetch_hold;

} // namespace

void FirstFetchHold::visit(const vector<pair<nid_t, nid_t>>& ranges, const Fetch& fetch,
                           const function<void(const SiteRead&)>& iteratee) {
    const vector<pair<nid_t, nid_t>> merged = WindowedSiteReadSource::merge_ranges(ranges);
    if (!filled) {
        filled = true;
        held_ranges = merged;
        dropped = fetch(ranges, [&](const SiteRead& read) { reads.push_back(*read.aln); });
    }
    // Whether every range of `merged` lies in one of the held ranges.
    const bool within = std::ranges::all_of(merged, [&](const pair<nid_t, nid_t>& range) {
        auto holder = std::ranges::upper_bound(held_ranges, range.first, {},
                                               &pair<nid_t, nid_t>::first);
        return holder != held_ranges.begin() && std::prev(holder)->second >= range.second;
    });
    if (!within || dropped) {
        fetch(ranges, iteratee);
        return;
    }
    for (const Alignment& aln : reads) {
        if (WindowedSiteReadSource::touches(aln, merged)) {
            SiteRead read;
            read.aln = &aln;
            iteratee(read);
        }
    }
}

void GraphAlignedAlleleLikelihoodCalculator::hold_first_fetch(bool on) const {
    first_fetch_hold.reset();
    if (on) {
        first_fetch_hold.emplace();
    }
}

void GraphAlignedAlleleLikelihoodCalculator::visit_reads(
    const vector<pair<nid_t, nid_t>>& ranges,
    const function<void(const SiteRead&)>& iteratee) const {
    if (first_fetch_hold) {
        if (counted_fetches) {
            throw std::logic_error("a first fetch is held only while fetches count nothing");
        }
        first_fetch_hold->visit(ranges,
                                [&](const vector<pair<nid_t, nid_t>>& wanted,
                                    const function<void(const SiteRead&)>& visit) {
                                    return read_source.for_each_read_uncounted(wanted, visit);
                                },
                                iteratee);
    } else if (counted_fetches) {
        read_source.for_each_read(ranges, iteratee);
    } else {
        read_source.for_each_read_uncounted(ranges, iteratee);
    }
}

vector<AlleleLikelihoodCalculator::SpanningRead>
GraphAlignedAlleleLikelihoodCalculator::spanning_reads(const MaterializedSite& site) const {
    vector<SpanningRead> spanning;
    const vector<Traversal>& traversals = site.alleles.walks;
    if (traversals.empty() || site.bounds_inside_nodes(graph)
        || graph.get_id(site.start) == graph.get_id(site.end)) {
        return spanning;
    }
    unordered_set<nid_t> site_nodes;
    unordered_set<nid_t> boundary_nodes;
    collect_site_nodes(graph, site, site_nodes, boundary_nodes);
    // The walks say which way the alleles read each node, which is the way a read is turned.
    SiteAlleles alleles;
    alleles.steps.reserve(traversals.size());
    for (const Traversal& walk : traversals) {
        alleles.steps.push_back(get_allele_steps(walk));
    }
    alleles.index(!params.optimal_pairing);
    SnarlBounds bounds;
    bounds.set(graph, site);

    vector<ReadStep> read_steps;
    read_source.for_each_read_uncounted(id_ranges(site_nodes), [&](const SiteRead& read) {
        Alignment flipped;
        const Alignment* aln = orient_read(read, site_nodes, boundary_nodes, alleles, read_steps,
                                           flipped);
        if (aln == nullptr || !bounds.spanned_by(read_steps)) {
            return;
        }
        const auto [from, to] = SnarlBounds::bases_between(
            read_steps.front(), read_steps.back(), [](size_t /*bases*/) {
                // Only the range is wanted.
            });
        if (from > to || to > aln->sequence().size()) {
            return;
        }
        SpanningRead found;
        found.name = read.aln->name();
        found.length = to - from;
        found.is_reverse = (aln == &flipped);
        if (found.length <= params.sequence_allele_max_bases) {
            found.bases = aln->sequence().substr(from, found.length);
            for (char& b : found.bases) {
                b = (char)toupper(b);
            }
        }
        spanning.push_back(std::move(found));
    });
    std::ranges::sort(spanning, [](const SpanningRead& a, const SpanningRead& b) {
        return std::tie(a.name, a.length, a.is_reverse, a.bases)
               < std::tie(b.name, b.length, b.is_reverse, b.bases);
    });
    return spanning;
}

AlleleReadLikelihoods GraphAlignedAlleleLikelihoodCalculator::compute(
    const MaterializedSite& site, const vector<nid_t>& fallback_nodes, int region_ploidy) {
    const vector<Traversal>& traversals = site.alleles.walks;

    AlleleReadLikelihoodsBuilder builder(traversals.size(), params.min_mismap_prob,
                                        params.max_mismap_prob);
    if (traversals.empty()) {
        return builder.build();
    }

    unordered_set<nid_t> site_nodes;
    unordered_set<nid_t> boundary_nodes;
    collect_site_nodes(graph, site, site_nodes, boundary_nodes);
    if (site_nodes.empty()) {
        return builder.build();
    }
    const vector<pair<nid_t, nid_t>> ranges = id_ranges(site_nodes);

    const WalkChanges changes(graph, site, params);
    SiteAlleles alleles;
    alleles.steps.reserve(traversals.size());
    for (size_t a = 0; a < traversals.size(); ++a) {
        const StepSequences own = changes.scored_as_walk(a) ? StepSequences()
                                                            : site.alleles.step_sequences(graph, a);
        alleles.steps.push_back(get_allele_steps(traversals[a], own.empty() ? nullptr : &own));
    }
    alleles.index(!params.optimal_pairing);
    // The pieces each read's bases past a bound are compared on, where the site has two bounds.
    optional<EndPieces> end_pieces;
    if (!boundary_nodes.empty()
        && graph.get_id(site.start) != graph.get_id(site.end)) {
        // Each allele as it is spelled, with any changes inside its nodes.
        vector<StepSequences> spelled(traversals.size());
        for (size_t a = 0; a < traversals.size(); ++a) {
            spelled[a] = site.alleles.step_sequences(graph, a);
            if (spelled[a].empty()) {
                for (const AlleleStep& step : alleles.steps[a]) {
                    spelled[a].push_back(step.sequence);
                }
            }
        }
        end_pieces.emplace(graph.get_id(site.start), graph.get_id(site.end),
                           graph.get_sequence(site.start), graph.get_sequence(site.end), spelled);
    }

    vector<ReadStep> read_steps;
    // A flipped read's visits in its own alignment.
    vector<ReadStep> own_steps;
    SequenceAlleles sequences(graph, site, plain_scorer);
    if (sequences.aligned) {
        // Count the alignments the reads that span the snarl need, and do not offer the
        // sequence alleles if they are too many.
        size_t spanning = 0;
        visit_reads(ranges, [&](const SiteRead& read) {
            Alignment flipped;
            if (orient_read(read, site_nodes, boundary_nodes, alleles, read_steps, flipped)
                    != nullptr
                && sequences.spanned_by(read_steps)) {
                ++spanning;
            }
        });
        sequences.aligned = spanning * traversals.size() <= params.sequence_allele_max_alignments;
        if (!sequences.aligned) {
            count_limit(Limit::seq_alignments, spanning, spanning * traversals.size(),
                        params.sequence_allele_max_alignments);
        }
    }

    if (params.length_weighted_mixture) {
        builder.set_allele_lengths(alleles.spelled_lengths());
        builder.set_unique_lengths(alleles.unique_lengths());
    }
    // These lengths ask how much sequence yields reads, while the unique lengths of the mixture
    // weights ask which sequence tells the alleles apart.
    const vector<size_t> depth_lengths = alleles.interior_lengths(graph, boundary_nodes);
    const SitePins pins(graph, site, changes);

    // Collect the anchor evidence, if anchors are being written, with the reads in the order
    // `add_read` kept them. Give it the spelled lengths whatever the mixture setting, because the
    // anchors weight their own scores.
    unique_ptr<AnchorSiteEvidence> anchor_evidence;
    if (params.collect_anchors) {
        anchor_evidence = new_anchor_evidence(alleles.spelled_lengths(),
                                              params.length_weighted_mixture);
        pins.describe(graph, *anchor_evidence);
    }
    // Collect the `rel` rows for read phasing, if it is on and anchors are not being written,
    // since the anchor evidence already holds the rows.
    unique_ptr<PhaseReadEvidence> phase_evidence;
    if (params.collect_read_phasing && !params.collect_anchors) {
        phase_evidence = new_phase_evidence(alleles.spelled_lengths(),
                                            params.length_weighted_mixture);
    }

    // Count anchor pin resolutions into the run's counters where there are some, and into this
    // local otherwise, as when a unit test drives the calculator directly.
    AnchorCounters unowned_counters;
    AnchorCounters& anchor_pin_counters =
        params.anchor_counters != nullptr ? *params.anchor_counters : unowned_counters;

    ReadScratch read_scratch;
    vector<double> row(traversals.size());

    // The reads that span the snarl, and the nats they lose under their best alleles, if a
    // summary of them is kept.
    uint32_t spanning_reads = 0;
    double loss_nats = 0.0;
    // What the read at hand has between the bounds, if it spans the snarl: where its bases
    // there begin and end, and what its score on the two bound nodes charges for the bases it
    // inserts between the bounds.
    bool spans = false;
    size_t span_from = 0;
    size_t span_to = 0;
    int32_t edge_score = 0;
    double edge_nats = 0.0;
    // The longest gap each of those reads has inside the node of each bound.
    vector<uint32_t> start_gaps;
    vector<uint32_t> end_gaps;
    SnarlBounds bounds;
    const bool summarise_spans = (params.span_rank > 0 || params.run_span_rank > 0)
                                 && !boundary_nodes.empty()
                                 && graph.get_id(site.start) != graph.get_id(site.end);
    if (summarise_spans) {
        bounds.set(graph, site);
    }

    // Add a read's row, unless it places the read on no allele, and its evidence. Alleles the
    // read cannot tell apart, as `classes` gives them, score its best score among them. A row
    // with one score for every allele adds the same to every genotype's likelihood.
    auto add_row = [&](vector<double>& scored, const vector<size_t>& classes, double mismap,
                       const string& name, size_t length, const Position* start) {
        if (!classes.empty()) {
            vector<double> best(scored.size(), -numeric_limits<double>::infinity());
            for (size_t a = 0; a < scored.size(); ++a) {
                best[classes[a]] = std::max(best[classes[a]], scored[a]);
            }
            for (size_t a = 0; a < scored.size(); ++a) {
                scored[a] = best[classes[a]];
            }
        }
        if (!builder.add_read(scored, mismap, name, length, start)) {
            return false;
        }
        if (phase_evidence != nullptr) {
            // Keep only the hash of the name, because the names make the anchor evidence too
            // heavy to keep for phasing.
            phase_evidence->read_key.push_back((uint64_t)std::hash<string>{}(name));
        }
        return true;
    };
    // Where the sequence alleles are aligned to, a read's alignments to them are made once the
    // reads are fetched, so that other threads can make them, and its row is added then, in
    // the order of the reads. Not where anchors are written, which need the read itself.
    struct Pending {
        vector<double> row;
        vector<size_t> classes;
        double mismap;
        string name;
        size_t length;
        optional<Position> start;
        optional<SpannedBases> spanned;
        /// Whether the row is final: the read is scored by its alignments to new alleles.
        bool final = false;
    };
    const bool defer = sequences.aligned && anchor_evidence == nullptr;
    vector<Pending> pending;

    visit_reads(ranges, [&](const SiteRead& read) {
        Alignment flipped;
        const Alignment* scored_aln = orient_read(read, site_nodes, boundary_nodes, alleles,
                                                  read_steps, flipped, &own_steps);
        if (scored_aln == nullptr) {
            return;
        }
        // The classes of alleles the read cannot tell apart. A read that can tell none apart
        // keeps its row, with one score for every allele, so that it still counts in the depth.
        vector<size_t> classes;
        if (end_pieces) {
            const bool reversed = scored_aln != read.aln;
            classes = shift_equivalent_classes(*read.aln, reversed ? own_steps : read_steps,
                                               reversed, *end_pieces);
        }
        // Score a read with no base qualities with the scorer that does not need them.
        const EditAlignmentScorer& read_scorer =
            scored_aln->quality().empty() ? plain_scorer : qual_scorer;
        spans = false;
        if (summarise_spans && bounds.spanned_by(read_steps)) {
            edge_score = 0;
            edge_nats = 0.0;
            const auto [from, to] = SnarlBounds::bases_between(
                read_steps.front(), read_steps.back(), [&](size_t bases) {
                    edge_score += read_scorer.score_gap(bases);
                    edge_nats += params.insertion_gap_nats;
                });
            if (from <= to && to <= scored_aln->sequence().size()) {
                spans = true;
                span_from = from;
                span_to = to;
                ++spanning_reads;
                size_t start_gap = SnarlBounds::longest_gap(read_steps.front());
                size_t end_gap = SnarlBounds::longest_gap(read_steps.back());
                // The read's visits to the site are mappings of its path that follow each
                // other. Its gaps in the nodes before the first and after the last count too.
                const Path& path = scored_aln->path();
                int64_t first = 0;
                while (first < path.mapping_size()
                       && &path.mapping((int)first) != read_steps.front().mapping) {
                    ++first;
                }
                const int64_t last = first + (int64_t)read_steps.size() - 1;
                if (params.span_gap_reach > 0 && last < path.mapping_size()
                    && &path.mapping((int)last) == read_steps.back().mapping) {
                    start_gap = std::max(start_gap,
                                         SnarlBounds::gap_beyond(graph, path, first, true,
                                                                 params.span_gap_reach));
                    end_gap = std::max(end_gap,
                                       SnarlBounds::gap_beyond(graph, path, last, false,
                                                               params.span_gap_reach));
                }
                start_gaps.push_back((uint32_t)start_gap);
                end_gaps.push_back((uint32_t)end_gap);
            }
        }
        score_row(*scored_aln, read_steps, read_scorer, alleles, read_scratch, row);
        if (changes.changes_reads()) {
            changes.adjust_row(read_steps, scored_aln->sequence(), read_scorer, plain_scorer,
                               params.insertion_gap_nats, row);
        }
        const optional<int32_t> realigned_mapq =
            site.alleles.realigned.empty()
                ? std::nullopt
                : score_realigned(*read.aln, site_nodes, site.alleles, read_scorer, row);
        if (spans && params.span_loss_cap > 0.0) {
            // The read loses what its best allele's score between the bounds is below the score
            // of a read that an allele spells base for base there, up to the cap.
            // Its score between the bounds is its score less that on the two bound nodes.
            double bound_nats = 0.0;
            const int32_t bound_score =
                score_shared_node(*scored_aln, read_steps.front(), read_scorer, bound_nats)
                + score_shared_node(*scored_aln, read_steps.back(), read_scorer, bound_nats)
                - edge_score;
            const double log_base = read_scorer.get_log_base();
            const double fit = *std::ranges::max_element(row)
                               - (log_base * (double)bound_score + bound_nats - edge_nats);
            const double spelled = log_base * (double)read_scorer.score_exact_match(
                                                  *scored_aln, span_from, span_to - span_from);
            loss_nats += std::min(params.span_loss_cap, std::max(0.0, spelled - fit));
        }
        // A read scored by its alignments to new alleles keeps its row: its entries for alleles
        // with changes are its own record's, as for any other allele, not those of the sequence
        // alleles.
        const bool final_row = realigned_mapq.has_value();
        optional<SpannedBases> spanned;
        if (!final_row && sequences.aligned && sequences.spanned_by(read_steps)) {
            spanned = spanned_bases(*scored_aln, read_steps, read_scorer);
        }
        const Alignment& aln = *read.aln;
        double mismap = mismap_probability(aln);
        if (realigned_mapq) {
            // The mapping quality is that of its alignments, which is no more than the record's.
            Alignment lower;
            lower.set_mapping_quality(*realigned_mapq);
            mismap = mismap_probability(lower);
        }
        const Position* start =
            aln.path().mapping_size() > 0 ? &aln.path().mapping(0).position() : nullptr;
        if (defer) {
            pending.push_back(Pending{row, std::move(classes), mismap, aln.name(),
                                      aln.sequence().size(),
                                      start != nullptr ? optional<Position>(*start)
                                                       : std::nullopt,
                                      std::move(spanned), final_row});
            return;
        }
        if (sequences.any() && !final_row
            && !(spanned && score_spanned(*spanned, sequences, row))) {
            sequences.fill_unaligned(row);
        }
        if (!add_row(row, classes, mismap, aln.name(), aln.sequence().size(), start)) {
            return;
        }
        if (anchor_evidence != nullptr) {
            // Resolve the pins against the read's own alignment, whose offsets are in the read
            // file. The record's strand field gives the orientation.
            anchor_evidence->reads.push_back(
                pins.anchor_read(read, graph, mismap, anchor_pin_counters));
        }
    });

    // Align the pending reads, as tasks of the threads that are free, and add their rows.
    auto score_pending = [&](size_t i) {
        Pending& read = pending[i];
        if (read.final) {
            return;
        }
        if (!(read.spanned && score_spanned(*read.spanned, sequences, read.row))) {
            sequences.fill_unaligned(read.row);
        }
    };
    auto spawn = [&]() {
        for (size_t i = 0; i < pending.size(); ++i) {
#pragma omp task firstprivate(i)
            score_pending(i);
        }
    };
    // Inside a parallel region, the threads of its team take the tasks; outside one, a team is
    // made for them.
    if (omp_in_parallel()) {
#pragma omp taskgroup
        spawn();
    } else if (!pending.empty()) {
#pragma omp parallel
#pragma omp single
        spawn();
    }
    for (Pending& read : pending) {
        add_row(read.row, read.classes, read.mismap, read.name, read.length,
                read.start ? &*read.start : nullptr);
    }

    AlleleReadLikelihoods result = builder.build();
    if (summarise_spans) {
        AlleleReadLikelihoods::SpanSummary summary;
        summary.reads = spanning_reads;
        summary.loss = loss_nats;
        auto nth_gap = [](vector<uint32_t>& gaps, size_t rank) -> uint32_t {
            if (rank == 0 || gaps.size() < rank) {
                return 0;
            }
            std::ranges::nth_element(gaps, gaps.begin() + (rank - 1), std::greater<>());
            return gaps[rank - 1];
        };
        const size_t primary_rank = params.run_span_rank > 0 ? params.run_span_rank
                                                             : params.span_rank;
        summary.start_gap = nth_gap(start_gaps, params.span_rank);
        summary.end_gap = nth_gap(end_gaps, params.span_rank);
        if (primary_rank == params.span_rank) {
            summary.run_start_gap = summary.start_gap;
            summary.run_end_gap = summary.end_gap;
        } else {
            summary.run_start_gap = nth_gap(start_gaps, primary_rank);
            summary.run_end_gap = nth_gap(end_gaps, primary_rank);
        }
        result.set_span_summary(summary);
    }

    // Set R, the mean read length, for the depth term's lambda, the mixture weights and the anchor
    // slot weights. The builder's R is the mean over this site's reads, which over-represents long
    // reads, because a long read overlaps more sites. The rate window's mean counts each read once,
    // where it begins.
    WindowReadStats stats = local_read_stats(site, fallback_nodes, ranges);
    if (stats.mean_read_length > 0.0) {
        result.set_mean_read_length(stats.mean_read_length);
    }

    attach_evidence(result, builder.row_order(), std::move(anchor_evidence),
                    std::move(phase_evidence));
    if (!depth_lengths.empty()) {
        // Set the depth context whether or not the depth term is on, so that DR is always
        // written. The rate is per haplotype, and the window counts reads from every haplotype
        // in the region, not only those crossing the site. Where no read began in the window, as
        // in a small window at the end of a contig, take R from the site's own reads.
        int haplotypes = region_ploidy > 0 ? region_ploidy : params.depth_ploidy;
        result.set_depth_context(depth_lengths,
                                 stats.start_rate / (double)haplotypes,
                                 stats.mean_read_length > 0.0 ? stats.mean_read_length
                                                              : result.mean_read_length_estimate(),
                                 params.depth_weight, params.depth_effective_reads);
    }
    return result;
}

}
