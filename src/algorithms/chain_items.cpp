/**
 * \file chain_items.cpp
 * Non-template function implementations for chaining pieces of a read-to-graph alignment.
 */


#include "chain_items.hpp"
#include "crash.hpp"

#include <handlegraph/algorithms/dijkstra.hpp>
#include <structures/immutable_list.hpp>
#include <structures/min_max_heap.hpp>

#include <algorithm>

//#define debug_chaining
//#define debug_transition
//#define debug_dp

namespace vg {
namespace algorithms {

using namespace std;

ostream& operator<<(ostream& out, const Anchor& anchor) {
    // TODO: Just friend class to get these?
    size_t margin_left = anchor.read_start() - anchor.read_exclusion_start();
    size_t margin_right = anchor.read_exclusion_end() - anchor.read_end();
    if (margin_left) {
        out << "(" << margin_left << ")";
    }
    out << "{R:" << anchor.read_start() << "=G:" << anchor.graph_start() << "(+" << anchor.start_hint_offset() 
        << ")-"  << anchor.graph_end() << "(-" << anchor.end_hint_offset() << ")*" << anchor.length() << "}";
    if (margin_right) {
        out << "(" << margin_right << ")";
    }
    return out;
}

ostream& operator<<(ostream& out, const TracedScore& value) {
    if (value.source == TracedScore::nowhere()) {
        return out << value.score << " (eval +" << value.eval_bonus << ") from nowhere";
    }
    return out << value.score << " (eval +" << value.eval_bonus << ") from #" << value.source;
}


void TracedScore::max_in(const vector<TracedScore>& options, size_t option_number) {
    auto& option = options[option_number];
    if (option.score > this->score || this->source == nowhere()) {
        // This is the new winner.
        this->score = option.score;
        this->eval_bonus = option.eval_bonus;
        this->source = option_number;
        this->paths = option.paths;
    }
}

TracedScore TracedScore::score_from(const vector<TracedScore>& options, size_t option_number) {
    TracedScore got = options[option_number];
    got.source = option_number;
    got.paths = options[option_number].paths;
    return got;
}

TracedScore TracedScore::add_points(int adjustment) const {
    return {this->score + adjustment, this->eval_bonus, this->source, this->paths};
}

TracedScore TracedScore::set_shared_paths(const std::pair<size_t, size_t>& new_paths) const {
    size_t updated_paths;
    if(new_paths.first == new_paths.second) {
       // if the paths are the same, there is no recombination inside the anchor. check if there is a recombination between anchors now
        if ((this->paths & new_paths.first) == 0) {
           // there is a recombination between anchors, so we "reset" the current paths
            updated_paths = new_paths.first;
        } else {
            // there is no recombination between anchors, so we update the current paths
            updated_paths = this->paths & new_paths.first;
        }
    } else {
        // Otherwise, we have a recombinant anchor, we don't care about the recombination inside the anchor, we just "reset" the current paths
        updated_paths = new_paths.second;
    }
    return {
        this->score,
        this->eval_bonus,
        this->source,
        updated_paths
    };
}

void sort_anchor_indexes(const std::vector<Anchor>& items, std::vector<size_t>& indexes) {
    // Sort the indexes by read start ascending, and read end descending
    std::sort(indexes.begin(), indexes.end(), [&](const size_t& a, const size_t& b) {
        auto& a_item = items[a];
        auto& b_item = items[b];
        auto a_start = a_item.read_start();
        auto b_start = b_item.read_start();
        // a should be first if it starts earlier, or starts at the same place and ends later.
        return (a_start < b_start || (a_start == b_start && a_item.read_end() > b_item.read_end()));
    });
}

transition_iterator zip_tree_transition_iterator(const std::vector<SnarlDistanceIndexClusterer::Seed>& seeds,
                                                 const ZipCodeTree& zip_code_tree,
                                                 size_t max_graph_lookback_bases,
                                                 size_t max_read_lookback_bases,
                                                 bool allow_seed_overlaps,
                                                 size_t max_predecessors) {
    
    return [&seeds, &zip_code_tree, max_graph_lookback_bases, max_read_lookback_bases, allow_seed_overlaps,
            max_predecessors](
        const VectorView<Anchor>& to_chain,
        size_t max_indel_bases,
        const transition_iteratee& callback
    ) {

        // We need a way to map from the seeds that zip tree thinks about to the anchors that we think about.
        // So we need to index the anchors by leading/trailing seed.
        // TODO: Should we make someone else do the indexing so we can make the Anchor not need to remember the seed?
        std::vector<size_t> seed_to_starting(seeds.size(), numeric_limits<size_t>::max());
        std::vector<size_t> seed_to_ending(seeds.size(), numeric_limits<size_t>::max());
        for (size_t anchor_num = 0; anchor_num < to_chain.size(); anchor_num++) {
            seed_to_starting[to_chain[anchor_num].seed_start()] = anchor_num;
            seed_to_ending[to_chain[anchor_num].seed_end()] = anchor_num;
        }

        // If we find we are actually walking through the graph in opposition
        // to the read, we need to defer transitions from source on the read
        // forward strand to dest on the read forward strand, so we can go them
        // in order along the read forward strand.
        // So we collect them all, compactly.
        std::vector<compact_transition> forward_transitions;
        std::vector<compact_transition> reverse_transitions;
        generate_zip_tree_transitions(seeds, zip_code_tree, max_graph_lookback_bases,
                                      max_read_lookback_bases, max_indel_bases, allow_seed_overlaps,
                                      to_chain, seed_to_starting, seed_to_ending,
                                      forward_transitions, reverse_transitions, max_predecessors);
        // The anchor indexes are no longer needed.
        std::vector<size_t>().swap(seed_to_starting);
        std::vector<size_t>().swap(seed_to_ending);

        // Forward transitions were found in zip tree order, so each source
        // anchor usually has all its incoming transitions before its outgoing
        // ones. Reverse transitions are the other way around, so they usually
        // work backward. The two sets never connect. Check that this order
        // is one the DP can use (no transition into an anchor that has
        // already been a source); if not, sort by destination read position.
        bool usable = true;
        {
            std::vector<bool> used_as_source(to_chain.size(), false);
            for (auto& t : forward_transitions) {
                if (used_as_source[t.to_anchor]) {
                    usable = false;
                    break;
                }
                used_as_source[t.from_anchor] = true;
            }
            for (auto it = reverse_transitions.rbegin(); usable && it != reverse_transitions.rend(); ++it) {
                if (used_as_source[it->to_anchor]) {
                    usable = false;
                    break;
                }
                used_as_source[it->from_anchor] = true;
            }
        }
        if (usable) {
            for (auto& t : forward_transitions) {
                callback(transition_info(t.from_anchor, t.to_anchor, (size_t) t.indel_size));
            }
            std::vector<compact_transition>().swap(forward_transitions);
            for (auto it = reverse_transitions.rbegin(); it != reverse_transitions.rend(); ++it) {
                callback(transition_info(it->from_anchor, it->to_anchor, (size_t) it->indel_size));
            }
        } else {
            forward_transitions.insert(forward_transitions.end(), reverse_transitions.begin(), reverse_transitions.end());
            std::vector<compact_transition>().swap(reverse_transitions);
            // Order the transitions so we handle them in an allowed order for dynamic programming.
            sort_transitions_by_destination(forward_transitions, to_chain);
            for (auto& t : forward_transitions) {
                callback(transition_info(t.from_anchor, t.to_anchor, (size_t) t.indel_size));
            }
        }
    };
}

/// In-place MSD radix sort (American flag sort, 8-bit digits) of transitions
/// on the rank of their destination anchor.
static void radix_sort_transitions(compact_transition* begin, compact_transition* end,
                                   const uint32_t* rank, int shift) {
    size_t n = end - begin;
    if (n < 64) {
        // Insertion sort on the full rank
        for (compact_transition* i = begin + 1; i < end; ++i) {
            compact_transition v = *i;
            uint32_t k = rank[v.to_anchor];
            compact_transition* j = i;
            while (j > begin && rank[(j - 1)->to_anchor] > k) {
                *j = *(j - 1);
                --j;
            }
            *j = v;
        }
        return;
    }
    size_t head[256] = {0};
    for (compact_transition* p = begin; p < end; ++p) {
        head[(rank[p->to_anchor] >> shift) & 0xFF]++;
    }
    size_t tail[256];
    size_t total = 0;
    for (size_t d = 0; d < 256; d++) {
        size_t c = head[d];
        head[d] = total;
        total += c;
        tail[d] = total;
    }
    size_t bucket_start[257];
    for (size_t d = 0; d < 256; d++) {
        bucket_start[d] = head[d];
    }
    bucket_start[256] = n;
    for (size_t d = 0; d < 256; d++) {
        while (head[d] < tail[d]) {
            size_t to = (rank[begin[head[d]].to_anchor] >> shift) & 0xFF;
            if (to == d) {
                head[d]++;
            } else {
                std::swap(begin[head[d]], begin[head[to]++]);
            }
        }
    }
    if (shift > 0) {
        for (size_t d = 0; d < 256; d++) {
            if (bucket_start[d + 1] - bucket_start[d] > 1) {
                radix_sort_transitions(begin + bucket_start[d], begin + bucket_start[d + 1], rank, shift - 8);
            }
        }
    }
}

void sort_transitions_by_destination(std::vector<compact_transition>& transitions,
                                     const VectorView<Anchor>& to_chain) {
    size_t anchor_count = to_chain.size();
    if (transitions.size() < 2 || anchor_count < 2) {
        return;
    }
    // Rank anchors by read start; equal starts keep index order.
    std::vector<uint32_t> rank(anchor_count);
    {
        std::vector<uint32_t> order(anchor_count);
        for (size_t i = 0; i < anchor_count; i++) {
            order[i] = i;
        }
        std::stable_sort(order.begin(), order.end(), [&](uint32_t a, uint32_t b) {
            return to_chain[a].read_start() < to_chain[b].read_start();
        });
        for (size_t i = 0; i < anchor_count; i++) {
            rank[order[i]] = i;
        }
    }
    // Start at the highest 8-bit digit any rank uses.
    int bits = 64 - __builtin_clzll((unsigned long long) (anchor_count - 1));
    int shift = ((bits - 1) / 8) * 8;
    radix_sort_transitions(transitions.data(), transitions.data() + transitions.size(), rank.data(), shift);
}

/// The read coordinates of an anchor that transition legality needs, kept together so that
/// checking many sources against one destination reads little memory.
struct AnchorReadInfo {
    size_t read_start;
    size_t read_end;
    size_t read_exclusion_start;
    size_t read_exclusion_end;
    size_t start_hint_offset;
    size_t end_hint_offset;

    explicit AnchorReadInfo(const Anchor& anchor)
        : read_start(anchor.read_start()), read_end(anchor.read_end()),
          read_exclusion_start(anchor.read_exclusion_start()),
          read_exclusion_end(anchor.read_exclusion_end()),
          start_hint_offset(anchor.start_hint_offset()), end_hint_offset(anchor.end_hint_offset()) {}
};

/// Add the transition from anchor `from_anchor`, read as `source_anchor`, to anchor
/// `to_anchor`, read as `dest_anchor`, if it is legal: add_transition_if_legal() on the read
/// coordinates alone.
static inline void add_transition_if_legal(vector<compact_transition>& transitions,
                                           const AnchorReadInfo& source_anchor,
                                           const AnchorReadInfo& dest_anchor,
                                           size_t max_read_lookback_bases, size_t max_indel_bases,
                                           bool allow_seed_overlaps, size_t from_anchor,
                                           size_t to_anchor, size_t graph_distance);

void generate_zip_tree_transitions(
    const std::vector<SnarlDistanceIndexClusterer::Seed>& seeds,
    const ZipCodeTree& zip_code_tree,
    size_t max_graph_lookback_bases,
    size_t max_read_lookback_bases,
    size_t max_indel_bases,
    bool allow_seed_overlaps,
    const VectorView<Anchor>& to_chain,
    const std::vector<size_t>& seed_to_starting, 
    const std::vector<size_t>& seed_to_ending,
    std::vector<compact_transition>& forward_transitions,
    std::vector<compact_transition>& reverse_transitions,
    size_t max_predecessors) {

    crash_unless(to_chain.size() < std::numeric_limits<uint32_t>::max());
    forward_transitions.clear();
    reverse_transitions.clear();
    // Each anchor's read coordinates, in one array: legality is checked for every source of
    // every destination, and the anchors themselves are large and behind the view's index.
    std::vector<AnchorReadInfo> read_info;
    read_info.reserve(to_chain.size());
    for (size_t i = 0; i < to_chain.size(); i++) {
        read_info.emplace_back(to_chain[i]);
    }

    // Might be the start of an anchor if forward relative to the read,
    // or the end of an anchor if reverse relative to the read
    vector<pair<ZipCodeTree::oriented_seed_t, size_t>> dest_anchors;
    for (auto seed_itr = zip_code_tree.begin(); seed_itr != zip_code_tree.end(); ++seed_itr) {
        dest_anchors.clear();
        for (const auto& dest_seed : *seed_itr) {
            auto anchor = dest_seed.is_reversed ? seed_to_ending[dest_seed.seed]
                                                : seed_to_starting[dest_seed.seed];
            if (anchor != numeric_limits<size_t>::max()) {
                dest_anchors.emplace_back(dest_seed, anchor);
            }
        }

        if (dest_anchors.empty()) {
            // Only find transitions if we find an anchor for this seed
            continue;
        }

#ifdef debug_transition
        std::cerr << "Destination seed";
        if (dest_anchors.size() > 1) {
            std::cerr << "s";
        }
        pos_t cur_pos;
        string rev_string = "";
        for (const auto& cur_dest_anchor : dest_anchors) {
            auto dest_seed = cur_dest_anchor.first;
            std::cerr << " (S" << dest_seed.seed << "/anchor #" << cur_dest_anchor.second << ")";
            cur_pos = seeds[dest_seed.seed].pos;
            rev_string = dest_seed.is_reversed ? "rev" : "";
        }
        std::cerr  << " at " << cur_pos << rev_string << std::endl;
#endif

        // With a predecessor cap, sources come nearest first in the graph, and
        // we stop after max_predecessors in a row that give no transition with
        // a smaller indel than the best so far.
        size_t without_improvement = 0;
        size_t best_indel = std::numeric_limits<size_t>::max();
        for (auto source = zip_code_tree.find_distances(seed_itr, max_graph_lookback_bases); 
             !source.done(); ++source) {
            size_t forward_before = forward_transitions.size();
            size_t reverse_before = reverse_transitions.size();
            // For each source seed right to left
            ZipCodeTree::seed_result_t source_seed = *source;
            for (const auto& cur_dest_anchor : dest_anchors) {
#ifdef debug_transition
                std::cerr << "\tSource seed S" << source_seed.seed << " " << seeds[source_seed.seed].pos 
                          << (source_seed.is_reversed ? "rev" : "") << " at distance " << source_seed.distance
                            << "/" << max_graph_lookback_bases;
#endif
                if (!source_seed.is_reversed && !cur_dest_anchor.first.is_reversed) {
                    // Both were traversed in the same orientation as the read.
                    // They might not be at anchor borders though, so check.
                    auto source_anchor = seed_to_ending[source_seed.seed];
                    if (source_anchor != numeric_limits<size_t>::max()) {
                        // We can transition between these seeds
                        // without jumping to/from the middle of an anchor.
#ifdef debug_transition
                        std::cerr << " is anchor #" << source_anchor << std::endl;
                        std::cerr << "\t\tFound transition from #" << source_anchor
                                  << " to #" << cur_dest_anchor.second << std::endl;
#endif
                        add_transition_if_legal(forward_transitions, read_info[source_anchor],
                                                read_info[cur_dest_anchor.second],
                                                max_read_lookback_bases, max_indel_bases,
                                                allow_seed_overlaps, source_anchor,
                                                cur_dest_anchor.second, source_seed.distance);
                    } else {
#ifdef debug_transition
                        std::cerr << " does not represent an anchor." << std::endl;
#endif
                    }
                } else if (source_seed.is_reversed && cur_dest_anchor.first.is_reversed) {
                    // Both were traversed in the opposite orientation as the read.
                    // We need to save them flipped for later.
                    auto source_anchor = seed_to_starting[source_seed.seed];
                    if (source_anchor != numeric_limits<size_t>::max()) {
                        // We can transition between these seeds
                        // without jumping to/from the middle of an anchor.
                        // Queue them up, flipped
                            
#ifdef debug_transition
                        std::cerr << " is anchor #" << source_anchor << std::endl;
                        std::cerr << "\t\tFound backward transition from #" << cur_dest_anchor.second << " to #"
                                  << source_anchor << std::endl;
#endif
                        add_transition_if_legal(reverse_transitions,
                                                read_info[cur_dest_anchor.second],
                                                read_info[source_anchor],
                                                max_read_lookback_bases, max_indel_bases,
                                                allow_seed_overlaps, cur_dest_anchor.second,
                                                source_anchor, source_seed.distance);
                    } else {
#ifdef debug_transition
                        std::cerr << " does not represent an anchor." << std::endl;
#endif
                    }
                } else {
                    // We have a transition between different orientations
                    // relative to the read. That shouldn't happen.
                    crash_unless(source_seed.is_reversed == cur_dest_anchor.first.is_reversed);
                }
            }
            if (max_predecessors != 0) {
                bool improved = false;
                for (size_t i = forward_before; i < forward_transitions.size(); i++) {
                    if (forward_transitions[i].indel_size < best_indel) {
                        best_indel = forward_transitions[i].indel_size;
                        improved = true;
                    }
                }
                for (size_t i = reverse_before; i < reverse_transitions.size(); i++) {
                    if (reverse_transitions[i].indel_size < best_indel) {
                        best_indel = reverse_transitions[i].indel_size;
                        improved = true;
                    }
                }
                if (improved) {
                    without_improvement = 0;
                } else if (++without_improvement >= max_predecessors) {
                    break;
                }
            }
        }
    }

}

/// Append a transition in compact form, clamping the indel size to 32 bits.
static inline void push_compact(vector<compact_transition>& transitions, size_t from, size_t to, size_t indel) {
    transitions.push_back({(uint32_t) from, (uint32_t) to,
                           (uint32_t) std::min<size_t>(indel, std::numeric_limits<uint32_t>::max())});
}

/// Add the transition from anchor `from_anchor`, read as `source_anchor`, to anchor
/// `to_anchor`, read as `dest_anchor`, if it is legal: add_transition_if_legal() on the read
/// coordinates alone.
static inline void add_transition_if_legal(vector<compact_transition>& transitions,
                                           const AnchorReadInfo& source_anchor,
                                           const AnchorReadInfo& dest_anchor,
                                           size_t max_read_lookback_bases, size_t max_indel_bases,
                                           bool allow_seed_overlaps, size_t from_anchor,
                                           size_t to_anchor, size_t graph_distance) {
    size_t read_distance = dest_anchor.read_start < source_anchor.read_end
                               ? std::numeric_limits<size_t>::max()
                               : dest_anchor.read_start - source_anchor.read_end;
    // Do these anchors participate in a no-indel overlap?
    bool perfect_overlap = (dest_anchor.read_start + dest_anchor.start_hint_offset)
                           - (source_anchor.read_start + source_anchor.start_hint_offset) == graph_distance;
    if (read_distance == std::numeric_limits<size_t>::max()) {
        if (allow_seed_overlaps && perfect_overlap) {
            push_compact(transitions, from_anchor < to_anchor ? from_anchor : to_anchor,
                         from_anchor < to_anchor ? to_anchor : from_anchor, 0);
        }
        return;
    }

    if (read_distance > max_read_lookback_bases) {
        // Too far in read to consider
        return;
    }

    if (source_anchor.read_exclusion_end > dest_anchor.read_exclusion_start) {
        // The actual core anchor part is reachable in the read,
        // but we cut these down from overlapping minimizers.
        if (allow_seed_overlaps && perfect_overlap) {
            push_compact(transitions, from_anchor < to_anchor ? from_anchor : to_anchor,
                         from_anchor < to_anchor ? to_anchor : from_anchor, 0);
        }
        return;
    }

    // The zipcode tree is about point positions, but we need distances between whole anchors.
    // The stored zipcode positions will be at distances from the start/end of the associated
    // anchor, so back those out.
    size_t distance_to_remove = dest_anchor.start_hint_offset + source_anchor.end_hint_offset;
    if (distance_to_remove > graph_distance) {
        // We actually end further along the graph path to the next thing than where the next
        // thing starts, so we can't actually get there.
        return;
    }
    // Consume the length.
    graph_distance -= distance_to_remove;

    size_t indel_size = (read_distance > graph_distance) ? read_distance - graph_distance
                                                         : graph_distance - read_distance;
    if (indel_size > max_indel_bases) {
        return;
    }
    push_compact(transitions, from_anchor, to_anchor, indel_size);
}

void add_transition_if_legal(vector<compact_transition>& transitions, const VectorView<Anchor>& to_chain,
                             size_t max_read_lookback_bases, size_t max_indel_bases, bool allow_seed_overlaps,
                             size_t from_anchor, size_t to_anchor, size_t graph_distance) {
    add_transition_if_legal(transitions, AnchorReadInfo(to_chain[from_anchor]),
                            AnchorReadInfo(to_chain[to_anchor]), max_read_lookback_bases,
                            max_indel_bases, allow_seed_overlaps, from_anchor, to_anchor,
                            graph_distance);
}

/// Compute a gap score like minimap2.
///
/// They say they use the average anchor length, but really we need to use the
/// minimizer/base seed length here. Otherwise gaps cost more as your fragments
/// that you are chaining get longer, and cost more at chaining than at
/// fragmenting.
///
/// Returns a positive value (gap penalty).
int score_chain_gap(size_t distance_difference, size_t base_seed_length) {
    if (distance_difference == 0) {
        // Do nothing and score 0
        return 0;
    } else {
        // Compute the penalty
        return 0.01 * base_seed_length * distance_difference + 0.5 * log2(distance_difference);
    }
}

/// If the current anchor does not share paths with the chain, pay a penalty.
/// Returns a positive value (gap penalty)
int check_recombination(const TracedScore& from, const Anchor& to) {
    if ((from.paths & to.anchor_start_paths()) == 0) {
        return 1;
    } else {
        return 0;
    }
}

vector<TracedScore> chain_items_dp(const VectorView<Anchor>& to_chain,
                                   const transition_iterator& for_each_transition,
                                   const ChainScoringScheme& scoring_scheme,
                                   size_t max_indel_bases,
                                   bool show_work) {

#ifdef debug_chaining
    show_work = true;
#endif

    DiagramExplainer diagram(show_work);
    TSVExplainer dump(show_work, "chaindump");
    if (diagram) {
        diagram.add_globals({{"rankdir", "LR"}});
    }
   
    if (show_work) {
        cerr << "Chaining group of " << to_chain.size() << " items" << endl;
    }

    crash_unless(scoring_scheme.recombination_penalty >= 0);
    crash_unless(scoring_scheme.consistency_bonus >= 0);


    // Compute a base seed average length.
    // TODO: Weight anchors differently?
    // TODO: Will this always be the same for all anchors in practice?
    size_t base_seed_length = 0;
    for (auto& anchor : to_chain) {
        base_seed_length += anchor.base_seed_length();
    }
    base_seed_length /= to_chain.size();

    vector<TracedScore> chain_scores;
    chain_scores.resize(to_chain.size());

    // We want to prefer to come from seeds where the transition preserves
    // access to matching haplotypes, because we don't want to back ourselves
    // into a corner where we need a recombination when we don't really have
    // to. So we cheat on the dynamic programming by adding an "evaluation
    // bonus" to the scores of the different DP options when comparing them. We
    // keep this bonus out of the actual recorded scores because we don't want
    // it raising the scores we actually get the more transitions we take.
    //
    // We store the bonus used to select the current winning predecessor for
    // each seed in this vector, which runs alongside the DP table.
    //
    // Starting from nowhere means full path conservation, so bonus = scoring_scheme.consistency_bonus.
    for (size_t i = 0; i < to_chain.size(); i++) {
        // Set up DP table so we can start anywhere with that item's score, with bonus applied.
        chain_scores[i] = {to_chain[i].score() + scoring_scheme.item_bonus,
                           scoring_scheme.consistency_bonus,
                           TracedScore::nowhere(),
                           to_chain[i].anchor_end_paths()};
    }

    // We will run this over every transition in a good DP order.
    auto iteratee = [&](const transition_info& transition) {
        if (show_work) {
#ifdef debug_dp
            cerr << "DP: " << transition.from_anchor << "->" << transition.to_anchor 
                 << " indel " << transition.indel_size << endl;
#endif
        }
        
        crash_unless(chain_scores.size() > transition.to_anchor);
        crash_unless(chain_scores.size() > transition.from_anchor);
        
        // For each item
        auto& here = to_chain[transition.to_anchor];
        
        // How many points is it worth to collect?
        int item_points = here.score() + scoring_scheme.item_bonus;
        
        std::string here_gvnode;
        if (diagram) {
            here_gvnode = "i" + std::to_string(transition.to_anchor);
        }
        
        // For each source we could come from
        auto& source = to_chain[transition.from_anchor];

        if (source.read_end() > here.read_start()) {
            double percent_shared = (source.read_end() - here.read_start()) / here.length();
            item_points = (int) (item_points * (1 - percent_shared));
        }
            
        if (show_work) {
#ifdef debug_dp
            cerr << "\t\tCome from score " << chain_scores[transition.from_anchor]
                 << " across " << source << " to " << here << endl;
#endif
        }

        // Assign points for the assumed matches in the transition, and charge for the indel.
        //
        // The Minimap2 paper
        // <https://doi.org/10.1093/bioinformatics/bty191> at 2.1.1 says
        // that we ought to assign "α(j,i)=min{min{yi−yj,xi−xj},wi} is the
        // number of matching bases between the two anchors", minus the gap
        // penalty. Here, i is the destination anchor and j is the
        // predecessor, and x and y are read and query positions of the
        // *final* base in the anchor, while w is anchor width.
        //
        // As written, the gloss isn't really true; the number of matching
        // bases between the two anchors isn't bounded below by the width
        // of the second anchor. It looks more like we are counting the
        // number of new matching bases in the destination anchor that are
        // not overlapping matching bases in the source anchor.
        //
        // Our distances are between the end of the previous anchor and the
        // start of this one (not the end as in Minimap2's formulation).
        // And our anchors also thus never overlap. So we can just always
        // use the length of the destination anchor.
        //
        // But we account for anchor length in the item points, so don't use it
        // here.
        int jump_points = -score_chain_gap(transition.indel_size, base_seed_length) * scoring_scheme.gap_scale;

        // add recombination penalty if necessary
        jump_points -= check_recombination(chain_scores[transition.from_anchor], here) * scoring_scheme.recombination_penalty;
            
        // Get the score we are coming from
        TracedScore source_score = TracedScore::score_from(chain_scores, transition.from_anchor);
        
        // And the score with the transition and the points from the item
        TracedScore from_source_score = source_score.add_points(jump_points + item_points)
                                                    .set_shared_paths(here.anchor_paths());
        
        // Evaluate heuristic to preserve path flexibility without inflating actual scoring DP.
        // Bonus = fraction of conserved paths * scoring_scheme.consistency_bonus.
        // Bonus is 0 when recombination occurs (no shared paths).
        from_source_score.eval_bonus = 0;
        if (scoring_scheme.consistency_bonus > 0) {
            int pre_count = __builtin_popcountll(source_score.paths);
            if (pre_count > 0 && (source_score.paths & here.anchor_start_paths()) != 0) {
                // No recombination: bonus = fraction of paths conserved * penalty
                int post_count = __builtin_popcountll(from_source_score.paths);
                from_source_score.eval_bonus = (scoring_scheme.consistency_bonus * post_count) / pre_count;
            }
            // Recombination case (no shared paths): bonus stays 0
        }
                                        
        if (show_work) {
#ifdef debug_dp
            cerr << "\t\tWe can reach #" << transition.to_anchor << " with " << source_score << " + " << jump_points
                 << " from transition + " << item_points << " from item = " << from_source_score << endl;
#endif
        }

        if (from_source_score > chain_scores[transition.to_anchor]) {
            chain_scores[transition.to_anchor] = from_source_score;
        }
        
        if (diagram) {
            if (from_source_score.score > 0) {
                // Only explain edges that were actual candidates since we
                // won't let local score go negative
                
                std::string source_gvnode = "i" + std::to_string(transition.from_anchor);
                // Suggest that we have an edge, where the edges that are
                // the best routes here are the most likely to actually show up.
                diagram.suggest_edge(source_gvnode, here_gvnode, here_gvnode, from_source_score.score, {
                    {"label", std::to_string(jump_points)},
                    {"weight", std::to_string(std::max<int>(1, from_source_score.score))}
                });
            }
        }
        if (dump) {
            // Dump a TSV of source anchor description, dest anchor description, and score achieved.
            dump.line();
            std::stringstream source_stream;
            source_stream << source;
            dump.field(source_stream.str());
            std::stringstream here_stream;
            here_stream << here;
            dump.field(here_stream.str());
            dump.field(from_source_score.score);
        }
    };

    // Run our DP step over all the transitions.
    for_each_transition(to_chain,
                        max_indel_bases,
                        iteratee);
        
    if (show_work) {
        TracedScore best_score = TracedScore::unset();

        for (size_t to_anchor = 0; to_anchor < to_chain.size(); ++to_anchor) {
            // For each destination anchor, now that it is finished, see if it is the winner.
            auto& here = to_chain[to_anchor];

            cerr << "\tBest way to reach #" << to_anchor  << " " << to_chain[to_anchor]
                 << " is " << chain_scores[to_anchor] << endl;
            
            if (diagram) {
                // Draw the item in the diagram
                auto item_points = here.score() + scoring_scheme.item_bonus;
                std::string here_gvnode = "i" + std::to_string(to_anchor);
                std::stringstream label_stream;
                label_stream << "#" << to_anchor << " " << here << " = " << item_points
                            << "/" << chain_scores[to_anchor].score;
                diagram.add_node(here_gvnode, {
                    {"label", label_stream.str()}
                });
                auto graph_start = here.graph_start();
                std::string graph_gvnode = "n" + std::to_string(id(graph_start)) + (is_rev(graph_start) ? "r" : "f");
                diagram.ensure_node(graph_gvnode, {
                    {"label", std::to_string(id(graph_start)) + (is_rev(graph_start) ? "-" : "+")},
                    {"shape", "box"}
                });
                // Show the item as connected to its source graph node
                diagram.add_edge(here_gvnode, graph_gvnode, {{"color", "gray"}});
                // Make the next graph node along the same strand
                std::string graph_gvnode2 = ("n" + std::to_string(id(graph_start) 
                                            + (is_rev(graph_start) ? -1 : 1))
                                            + (is_rev(graph_start) ? "r" : "f"));
                diagram.ensure_node(graph_gvnode2, {
                    {"label", std::to_string(id(graph_start) + (is_rev(graph_start) ? -1 : 1)) 
                                            + (is_rev(graph_start) ? "-" : "+")},
                    {"shape", "box"}
                });
                // And show them as connected. 
                diagram.ensure_edge(graph_gvnode, graph_gvnode2, {{"color", "gray"}});
            }
            
            // See if this is the best overall
            best_score.max_in(chain_scores, to_anchor);

#ifdef debug_dp
            cerr << "\tBest chain end so far: " << best_score << endl; 
#endif
        }
#ifdef debug_chaining
        std::cerr << "[REC INFO] score: " << best_score.score << "\tpaths: " << best_score.paths << std::endl;
#endif
    }

    return chain_scores;
}

vector<SparseAnchorChain> chain_items_traceback(const vector<TracedScore>& chain_scores,
                                                const VectorView<Anchor>& to_chain,
                                                size_t item_bonus,
                                                size_t max_tracebacks) {
    // We will fill this in with all the tracebacks, and then sort and truncate.
    vector<SparseAnchorChain> tracebacks;
    tracebacks.reserve(chain_scores.size());
    
    // Get all of the places to start tracebacks, in score order.
    std::vector<size_t> starts_in_score_order;
    starts_in_score_order.resize(chain_scores.size());
    for (size_t i = 0; i < starts_in_score_order.size(); i++) {
        starts_in_score_order[i] = i;
    }
    std::sort(starts_in_score_order.begin(), starts_in_score_order.end(), [&](const size_t& a, const size_t& b) {
        return chain_scores[a].is_better_end(chain_scores[b]);
    });
    
    // We don't want to use an item multiple times
    vector<bool> item_is_used(chain_scores.size(), false);
    
    for (auto& trace_from : starts_in_score_order) {
        if (item_is_used[trace_from]) {
            // We can't trace back from here
            continue;
        }
        // For each unused item in score order, start a traceback stack (in reverse order)
        tracebacks.emplace_back();
        tracebacks.back().chain_score = chain_scores[trace_from].score;
        vector<size_t> cur_anchors = {trace_from};
        size_t here = trace_from;
#ifdef debug_chaining
        std::cerr << "[REC INFO] Starting traceback at item #" << here
                  << " with score: " << chain_scores[here].score << std::endl;
#endif
        while (here != TracedScore::nowhere()) {
#ifdef debug_chaining
            std::cerr << "\tpaths:\t" << std::bitset<64>(chain_scores[here].paths) << std::endl;
            std::cerr << "\t\tanchor #" << here << ": " << to_chain[here] << std::endl;
#endif
            // Mark here as used. Happens once per item, and so limits runtime.
            item_is_used[here] = true;
            size_t next = chain_scores[here].source;
            if (next != TracedScore::nowhere()) {
                if (item_is_used[next]) {
                    // We need to stop early and accrue an extra penalty.
                    // Take away all the points we got for coming from there and being ourselves.
                    tracebacks.back().chain_score -= chain_scores[here].score;
                    // But then re-add our score for just us
                    tracebacks.back().chain_score += (to_chain[here].score() + item_bonus);
                    // TODO: Score this more simply.
                    // TODO: find the edge to nowhere???
                    break;
                } else {
                    // Add to the traceback
                    cur_anchors.push_back(next);
                }
            }
            here = next;
        }

        // Make sure to order the steps left to right, and not right to left as we generated them.
        std::copy(cur_anchors.rbegin(), cur_anchors.rend(),
                  std::back_inserter(tracebacks.back().anchors));
    }
    
    // Sort the tracebacks by score
    std::sort(tracebacks.begin(), tracebacks.end(), 
    [](const SparseAnchorChain& a, const SparseAnchorChain& b) {
        // Return true if a has the larger score and belongs first
        return a.chain_score > b.chain_score;
    });
    
    if (tracebacks.size() > max_tracebacks) {
        // Limit to requested number
        tracebacks.resize(max_tracebacks);
    }

    return tracebacks;
}

void mark_rec_count(const VectorView<Anchor>& to_chain, vector<SparseAnchorChain>& chains) {
    for (SparseAnchorChain& cur_trace : chains) {
        // Compute the anchor indices in this chain that introduce an
        // inter-anchor recombination event. We simulate the path-bit
        // propagation along the chain using the same logic as
        // TracedScore::set_shared_paths (but without modifying the state).
        // Start with the endpoint paths of the first anchor.
        const Anchor& first_anchor = to_chain[cur_trace.anchors.front()];
        // Is the first anchor internally recombinant?
        cur_trace.rec_count = first_anchor.anchor_start_paths() != first_anchor.anchor_end_paths();

        // Walk the chain from the second anchor onward and apply the
        // same recombination-detection rules used in set_shared_paths.
        path_flags_t current_paths = first_anchor.anchor_end_paths();
        for (size_t i = 1; i < cur_trace.anchors.size(); ++i) {
            auto new_paths = to_chain[cur_trace.anchors[i]].anchor_paths();
            // If the anchor's start and end paths are equal, it's not an
            // internally recombinant anchor; check inter-anchor overlap.
            if (new_paths.first == new_paths.second) {
                if ((current_paths & new_paths.first) == 0) {
                    // No overlap -> inter-anchor recombination occurred here.
                    cur_trace.rec_count++;
                    // Reset current paths to the anchor's start paths.
                    current_paths = new_paths.first;
                } else {
                    // Intersect supported paths and continue.
                    current_paths &= new_paths.first;
                }
            } else {
                // Recombinant anchor: do not count as inter-anchor
                // recombination per original logic; reset paths to the
                // anchor's end paths.
                // TODO: since no fragmenting, probably unnecessary to track
                cur_trace.rec_count++;
                current_paths = new_paths.second;
            }
        }
    }
}

vector<SparseAnchorChain> find_best_chains(const VectorView<Anchor>& to_chain,
                                           const transition_iterator& for_each_transition,
                                           const ChainScoringScheme& scoring_scheme,
                                           size_t max_chains,
                                           size_t max_indel_bases,
                                           bool show_work) {

    if (to_chain.empty()) {
        throw runtime_error("Cannot chain an empty group of anchors!");
    }
        
    // We actually need to do DP
    vector<TracedScore> chain_scores = chain_items_dp(to_chain, for_each_transition,
                                                      scoring_scheme, max_indel_bases, show_work);
    
    // Then do the tracebacks
    vector<SparseAnchorChain> tracebacks = chain_items_traceback(chain_scores, to_chain, scoring_scheme.item_bonus, max_chains);
    
    if (tracebacks.empty()) {
        throw runtime_error("No tracebacks found during chaining.");
    }

    // Sort the tracebacks by optimal score
    std::sort(tracebacks.begin(), tracebacks.end(), 
    [](const SparseAnchorChain& a, const SparseAnchorChain& b) {
        // Return true if a has the larger score and belongs first
        return a.chain_score > b.chain_score;
    });

    mark_rec_count(to_chain, tracebacks);

    return tracebacks;
}

SparseAnchorChain find_best_chain(const VectorView<Anchor>& to_chain,
                                  const transition_iterator& for_each_transition,
                                  const ChainScoringScheme& scoring_scheme,
                                  size_t max_indel_bases) {
    return find_best_chains(to_chain,
                            for_each_transition,
                            scoring_scheme,
                            1, // only one chain!
                            max_indel_bases).front();
}

//#define skip_zipcodes
//#define debug
//#define double_check_distances
//#define stop_on_mismatch
//#define replace_on_mismatch
size_t get_graph_distance(const Anchor& from, const Anchor& to, const SnarlDistanceIndex& distance_index,
                          const HandleGraph& graph, size_t distance_limit) {
    auto from_pos = from.graph_end();
    auto& to_pos = to.graph_start();
    
    auto* from_hint = from.end_hint();
    auto* to_hint = to.start_hint();
    
    size_t distance;
    
#ifdef skip_zipcodes
    if (false) {
#else
    if (from_hint && to_hint) {
#endif
#ifdef debug
        #pragma omp critical (cerr)
        {
            std::cerr << "Finding distance from " << from_pos << " to " << to_pos << " using hints ";
            from_hint->dump(std::cerr);
            std::cerr << " and ";
            to_hint->dump(std::cerr);
            std::cerr << std::endl;
        }
#endif
    
        // Can use zip code based oriented distance
        distance = ZipCode::minimum_distance_between(*from_hint, from_pos, 
                                                     *to_hint, to_pos,
                                                     distance_index,
                                                     distance_limit,
                                                     false, 
                                                     &graph);

#ifdef debug
        #pragma omp critical (cerr)
        std::cerr << "Zipcodes report " << distance << std::endl;
#endif

#ifdef double_check_distances
        // Make sure the minimizers aren't way off from the distance index.
        size_t check_distance = distance_index.minimum_distance(
            id(from_pos), is_rev(from_pos), offset(from_pos),
            id(to_pos), is_rev(to_pos), offset(to_pos),
            false, &graph);

        if (check_distance > distance) {
#ifdef debug
            #pragma omp critical (cerr)
            std::cerr << "Distance index reports " << check_distance << " instead" << std::endl;
#endif  
          
#ifdef stop_on_mismatch
            throw std::runtime_error("Zipcode distance mismatch");
#endif
#ifdef replace_on_mismatch
            distance = check_distance;
#endif
    }

#endif
    } else {
        // Query the distance index directly.
        distance = distance_index.minimum_distance(
            id(from_pos), is_rev(from_pos), offset(from_pos),
            id(to_pos), is_rev(to_pos), offset(to_pos),
            false, &graph);
    }
    if (distance > distance_limit) {
        // Zip code logic can have to compute a number over the limit,
        // and in that case will return it.
        // Cut it off here.
        distance = std::numeric_limits<size_t>::max();
    }
    return distance;
}

size_t get_read_distance(const Anchor& from, const Anchor& to) {
    if (to.read_start() < from.read_end()) {
        return std::numeric_limits<size_t>::max();
    }
    return to.read_start() - from.read_end();
}

}
}
