#include "traversal_clusters.hpp"
#include "traversal_finder.hpp"
#include "integrated_snarl_finder.hpp"
#include "snarl_distance_index.hpp"
#include "snarls.hpp"
#include "clip.hpp"
#include "algorithms/dfs.hpp"

//#define debug

namespace vg {

using namespace bdsg;

namespace {

/// Return the similarity of two alleles from the total lengths of the intersection and the union
/// of their multisets of interior handles, and whether either multiset is empty. Both forms of
/// weighted_traversal_similarity() end here, so that they return the same double.
double similarity_from_lengths(int64_t isec_size, int64_t union_size, bool either_empty,
                               int64_t site_length) {
    int64_t denom = union_size;
    if (either_empty) {
        denom = std::max(site_length, union_size);
    }
    if (denom == 0) {
        // Both alleles and the site are empty, so the two alleles ARE the same allele.  Return 1,
        // not 0/0: a NaN fails both the > and the >= comparisons in cluster_traversals and would
        // make the traversal permanently unclusterable.
        return 1.0;
    }
    return (double)(denom - (union_size - isec_size)) / (double)denom;
}

}

/// Length-weighted similarity of two snarl alleles.  For two alleles that both carry sequence this
/// is the length-weighted Jaccard coefficient it has always been: |A n B| / |A u B| over multisets
/// of interior handles.
///
/// When one of them is a PURE DELETION -- a traversal straight from snarl start to snarl end, so its
/// interior is empty -- Jaccard has nothing to work with: the intersection is 0 whatever the other
/// allele is, so no threshold could ever merge two deletions.  There, and only there, we measure
/// against the site: sim(deletion, X) = 1 - |X| / max(|site|, |X|), the fraction of the site that
/// BOTH alleles delete.  A 59bp and a 60bp deletion of a 60bp site score 59/60; a deletion and the
/// reference score 0.  Restricting it to that case is the point -- scaling EVERY pair by the site
/// would make two unrelated alleles look similar merely because they sit in a big snarl.
///
/// `site_length` is the total length of the site's reference traversal interior; 0 means "unknown"
/// and falls back to the plain pairwise coefficient for every input.  It is a length rather than the
/// traversal itself because it is invariant across a whole clustering pass, and re-summing it per
/// comparison made every comparison against a pure deletion cost O(site) instead of O(allele).
/// Symmetric; in [0,1] structurally rather than by clamping; exactly 1 iff the two multisets are
/// equal, including two identical pure deletions.
///
/// cluster_traversals() uses the faster form on TraversalInterior. This one is the definition the
/// unit tests check the faster form against.
double weighted_traversal_similarity(const PathHandleGraph* graph,
                                     const multiset<handle_t>& target,
                                     const multiset<handle_t>& query,
                                     int64_t site_length) {
    vector<handle_t> intersection_handles;
    std::set_intersection(target.begin(), target.end(),
                          query.begin(), query.end(),
                          std::back_inserter(intersection_handles));
    vector<handle_t> union_handles;
    std::set_union(target.begin(), target.end(),
                   query.begin(), query.end(),
                   std::back_inserter(union_handles));

    auto total_length = [&](const vector<handle_t>& handles) {
        int64_t len = 0;
        for (const handle_t& handle : handles) {
            len += graph->get_length(handle);
        }
        return len;
    };
    int64_t isec_size = total_length(intersection_handles);
    int64_t union_size = total_length(union_handles);
    return similarity_from_lengths(isec_size, union_size, target.empty() || query.empty(), site_length);
}

TraversalInterior sort_traversal_interior(const HandleGraph* graph, const Traversal& trav) {
    assert(trav.size() >= 2);
    TraversalInterior interior;
    interior.handles.reserve(trav.size() - 2);
    for (int64_t j = 1; j + 1 < (int64_t)trav.size(); ++j) {
        int64_t length = graph->get_length(trav[j]);
        interior.handles.emplace_back(trav[j], length);
        interior.length += length;
    }
    // Copies of a handle have the same length, so the order among them does not matter.
    std::sort(interior.handles.begin(), interior.handles.end(),
              [](const pair<handle_t, int64_t>& a, const pair<handle_t, int64_t>& b) {
                  return a.first < b.first;
              });
    return interior;
}

double weighted_traversal_similarity(const TraversalInterior& target, const TraversalInterior& query,
                                     int64_t site_length) {
    // The intersection of two multisets holds each handle as many times as the one with fewer
    // copies, as std::set_intersection does. The union holds it as many times as the one with
    // more, so its length is the sum of the two lengths less the intersection's.
    int64_t isec_size = 0;
    auto t = target.handles.begin();
    auto q = query.handles.begin();
    while (t != target.handles.end() && q != query.handles.end()) {
        if (t->first < q->first) {
            ++t;
        } else if (q->first < t->first) {
            ++q;
        } else {
            isec_size += t->second;
            ++t;
            ++q;
        }
    }
    int64_t union_size = target.length + query.length - isec_size;
    return similarity_from_lengths(isec_size, union_size, target.handles.empty() || query.handles.empty(),
                                   site_length);
}

vector<int> get_traversal_order(const PathHandleGraph* graph,
                                const vector<Traversal>& traversals,
                                const vector<string>& trav_path_names,
                                const vector<int>& ref_travs,
                                int64_t ref_trav_idx, 
                                const vector<bool>& use_traversal,
                                const vector<string>& trav_sample_names) {
    set<int> ref_set(ref_travs.begin(), ref_travs.end());

    // we want to avoid cyclic references whenever possible, so we downweight in ranking
    vector<int> trav_to_occurrences(traversals.size(), 1);
    unordered_map<string, int> sample_to_occurrence;
    for (int i = 0; i < traversals.size(); ++i) {
        if (use_traversal[i] && !trav_path_names[i].empty()) {
            sample_to_occurrence[trav_sample_names.at(i)] += 1;
        }
    }
    // TODO: The counts are by sample name but are looked up here by path name, so nearly every
    // path gets 0 and none is downweighted.  Looking them up by sample name would change which
    // traversal comes first in a cluster.
    for (int i = 0; i < traversals.size(); ++i) {
        if (use_traversal[i] && !trav_path_names[i].empty()) {
            trav_to_occurrences[i] = sample_to_occurrence[trav_path_names[i]];
        }
    }

    function<bool(int, int)> trav_less = [&](int i, int j) {
        // give reference set preference priority
        bool iref = ref_set.count(i);
        bool jref = ref_set.count(j);
        if (iref != jref) {
            return iref;
        }
        // fall back to occurrences then name comparison 
        if (trav_to_occurrences[i] < trav_to_occurrences[j] ||
            (trav_to_occurrences[i] == trav_to_occurrences[j] && !trav_path_names[i].empty() && (trav_path_names[j].empty() || trav_path_names[i] < trav_path_names[j]))) {
            return true;
        }
        return false;
    };

    vector<int> sorted_travs;
    sorted_travs.reserve(traversals.size());
    for (int64_t i = 0; i < traversals.size(); ++i) {
        if (use_traversal[i] && (i == ref_trav_idx || !ref_set.count(i))) {
            sorted_travs.push_back(i);
        }
    }
#ifdef debug
    cerr << "names:";
    for (auto x : trav_path_names) cerr << " " << x;
    cerr << endl << "ref set:";
    for (auto x : ref_set) cerr << " " << x;
    cerr << endl << "before sort:";
    for (auto x : sorted_travs) cerr << " " << x;
#endif
    std::sort(sorted_travs.begin(), sorted_travs.end(), trav_less);
#ifdef debug
    cerr << endl << "after sort:";
    for (auto x : sorted_travs) cerr << " " << x;
    cerr << endl;
#endif
    assert(ref_travs.empty() || sorted_travs.empty() || ref_set.count(sorted_travs.front()));
    return sorted_travs;
}

vector<vector<int>> cluster_traversals(const PathHandleGraph* graph,
                                       const vector<Traversal>& traversals,
                                       const vector<int>& traversal_order,
                                       const vector<pair<handle_t, handle_t>>& child_snarls,                                       
                                       double min_jaccard,
                                       vector<pair<double, int64_t>>& out_info,
                                       vector<int>& out_child_snarl_to_trav,
                                       const Traversal* site_ref_trav) {
    
    assert(traversal_order.size() <= traversals.size());
    
    // the values are indexes in the input traversals vector
    // the "reference" traversal of each cluster (to which distance is computed)
    // is always its first element
    vector<vector<int>> clusters;

    out_info.resize(traversals.size(), make_pair(-1., 0));
    out_child_snarl_to_trav.resize(child_snarls.size(), -1);

    // keep track of which traversals cover which child snarls
    vector<vector<int>> trav_to_child_snarls = assign_child_snarls_to_traversals(graph, traversals, child_snarls);
    // keep track of which child snarls are covered
    unordered_set<int> uncovered_child_snarls;
    for (const vector<int>& child_snarls : trav_to_child_snarls) {
        for (int i : child_snarls) {
            uncovered_child_snarls.insert(i);
        }
    }
    
    // The site's reference allele, pruned the same way as the traversals.  It sets the scale a
    // pure deletion is measured on.  It is not itself clustered, so vg call can supply the VCF
    // reference even though it clusters ALTs only.
    int64_t site_length = 0;
    if (site_ref_trav != nullptr) {
        for (int64_t j = 1; j + 1 < (int64_t)site_ref_trav->size(); ++j) {
            site_length += graph->get_length((*site_ref_trav)[j]);
        }
    }

    // A traversal's similarity to another is exactly 1 when their interiors have the same handles
    // of nonzero length, the same number of times, and only then.  That is an equivalence, so at a
    // threshold of at most 1, at most one cluster's first traversal has similarity 1 to a
    // traversal, and it is found by looking up the sorted list of those handles.  Only when there
    // is none does the traversal need comparing with every cluster, and at a threshold of 1 it does
    // not need even that.
    struct HandleListHash {
        size_t operator()(const vector<handle_t>& handles) const {
            size_t hash = handles.size();
            for (const handle_t& handle : handles) {
                hash ^= wang_hash<handle_t>()(handle) + 0x9e3779b97f4a7c15ULL + (hash << 6) + (hash >> 2);
            }
            return hash;
        }
    };
    // The cluster whose first traversal has each sorted list of interior handles of nonzero length
    unordered_map<vector<handle_t>, size_t, HandleListHash> cluster_of_handles;
    // The interior of the first traversal of each cluster
    vector<TraversalInterior> cluster_interiors;

    for (const int& i : traversal_order) {
        // The boundary handles are left out, since every traversal shares them.  A pure deletion
        // has an empty interior, which is right: it carries no sequence.
        TraversalInterior interior = sort_traversal_interior(graph, traversals[i]);
        vector<handle_t> nonzero_handles;
        nonzero_handles.reserve(interior.handles.size());
        for (const auto& handle_and_length : interior.handles) {
            if (handle_and_length.second > 0) {
                nonzero_handles.push_back(handle_and_length.first);
            }
        }

        double max_jaccard = 0;
        int64_t max_cluster_idx = -1;
        auto found = cluster_of_handles.find(nonzero_handles);
        if (found != cluster_of_handles.end()) {
            max_jaccard = 1.0;
            max_cluster_idx = found->second;
        } else if (min_jaccard < 1.0) {
            for (int64_t j = 0; j < clusters.size(); ++j) {
                const TraversalInterior& cluster_interior = cluster_interiors[j];
                if (!interior.handles.empty() && !cluster_interior.handles.empty()) {
                    // Skip a cluster that cannot beat the best similarity so far.  With handles on
                    // both sides, the similarity is the intersection's length over the union's.
                    // The intersection is no longer than the shorter allele, and the union no
                    // shorter than the longer one, so the similarity is at most the length ratio,
                    // after rounding too.  Only a similarity above max_jaccard replaces it.
                    int64_t shorter = std::min(interior.length, cluster_interior.length);
                    int64_t longer = std::max(interior.length, cluster_interior.length);
                    if (longer > 0 && (double)shorter / (double)longer <= max_jaccard) {
                        continue;
                    }
                }
                double jac = weighted_traversal_similarity(interior, cluster_interior, site_length);
                if (jac > max_jaccard) {
                    max_jaccard = jac;
                    max_cluster_idx = j;
                }
            }
        }
        if (max_cluster_idx >= 0 && max_jaccard >= min_jaccard) {
            // we've found a suitably similar cluster, add it do that
            clusters[max_cluster_idx].push_back(i);
            out_info[i] = make_pair(max_jaccard, 0);
        } else {
            // there's no cluster close enough, need to start a new one.  A cluster with the same
            // handles can exist only at a threshold above 1, where every traversal starts a new
            // cluster, so it does not matter that the lookup keeps the older one.
            cluster_of_handles.emplace(std::move(nonzero_handles), clusters.size());
            cluster_interiors.push_back(std::move(interior));
            clusters.push_back({i});
            out_info[i] = make_pair(1.0, 0);
            // check off all the child snarls it covers
            for (const int& child_snarl_idx : trav_to_child_snarls[i]) {
                if (uncovered_child_snarls.count(child_snarl_idx)) {
                    uncovered_child_snarls.erase(child_snarl_idx);
                    out_child_snarl_to_trav[child_snarl_idx] = i;
                }
            }
        }
    }

    // break up clusters until all child snarls are covered
    // todo: can/should we factor child coverage into objective of original clustering??
    // todo todo: is it simpler to relax things so that a traversal can be used as a reference
    //            in a nested snarl, even if it doesn't have an exact allele (ie is a cluster reference)
    //            in the parent? -- for now we keep things simple -- all reference alleles are explictly represented in vcf
    vector<vector<int>> new_clusters;
    for (int64_t i = clusters.size() - 1; i >= 0 && !uncovered_child_snarls.empty(); --i) {
        for (int64_t j = clusters[i].size() -1; j > 0 && !uncovered_child_snarls.empty(); --j) {
            const vector<int>& trav_childs = trav_to_child_snarls[clusters[i][j]];
            bool uncovered = false;
            for (int k : trav_childs) {                
                if (uncovered_child_snarls.count(k)) {
                    uncovered = true;
                    uncovered_child_snarls.erase(k);
                    out_child_snarl_to_trav[k] = clusters[i][j];
                }
            }
            if (uncovered) {
                new_clusters.push_back({clusters[i][j]});
                clusters[i].erase(clusters[i].begin() + j);
            }            
        }
    }
    assert(uncovered_child_snarls.empty() || traversal_order.size() < traversals.size());

    // fill in the size deltas
    for (vector<int>& cluster : clusters) {
        // only non-zero for non-empty clusters
        if (cluster.size() > 1) {
            int64_t cluster_ref_length = -1;
            for (int64_t i = 1; i < cluster.size(); ++i) {
                if (out_info[cluster[i]].first < 1) {
                    // get the cluster reference length on-demand
                    if (cluster_ref_length == -1) {
                        cluster_ref_length = 0;
                        for (const handle_t& handle : traversals[cluster[0]]) {
                            cluster_ref_length += graph->get_length(handle);
                        }
                    }
                    // compute the length of the non-ref traversal
                    int64_t length = 0;
                    for (const handle_t& handle : traversals[cluster[i]]) {
                        length += graph->get_length(handle);
                    }
                    // store the delta
                   out_info[cluster[i]].second = length - cluster_ref_length;
                }
                
            }
        }
    }

    return clusters;
}

vector<vector<int>> assign_child_snarls_to_traversals(const PathHandleGraph* graph,
                                                      const vector<Traversal>& traversals,
                                                      const vector<pair<handle_t, handle_t>>& child_snarls) {

    // index the child snarls
    unordered_map<handle_t, vector<int>> handle_to_child;
    for (int64_t i = 0; i < child_snarls.size(); ++i) {
        handle_to_child[child_snarls[i].first].push_back(i);
        handle_to_child[child_snarls[i].second].push_back(i);
    }

    // use the index to find which snarls are fully contained in a given traversal
    // this is a linear scan of the traversal, with above index checked (twice) for each handle
    function<vector<int>(const Traversal&, bool)> get_contained_snarls = [&] (const Traversal& trav, bool fully_contained) {
        map<int, int> fw_count;
        map<int, int> rv_count;
        for (const handle_t& handle : trav) {
            if (handle_to_child.count(handle)) {
                for (int child : handle_to_child[handle]) {                    
                    fw_count[child] += 1;
                }
            }
            handle_t rhandle = graph->flip(handle);
            if (handle_to_child.count(rhandle)) {
                for (int child : handle_to_child[handle]) {
                    rv_count[child] += 1;
                }
            }
        }
        vector<int> contained_snarls;
        for (const auto& cs_count : fw_count) {
            assert(cs_count.second == 1 || cs_count.second >= 2);
            if (cs_count.second >= 2 || (!fully_contained && cs_count.second == 1)) {
                contained_snarls.push_back(cs_count.first);
            }
        }
        for (const auto& cs_count : rv_count) {
            assert(cs_count.second == 1 || cs_count.second >= 2);
            if (cs_count.second >= 2 || (!fully_contained && cs_count.second == 1)) {            
                contained_snarls.push_back(cs_count.first);
            }
        }        
        return contained_snarls;
    };

    // fill in the output map
    vector<vector<int>> trav_to_child_snarls(traversals.size());

    if (!child_snarls.empty()) {
        for (int64_t i = 0; i < traversals.size(); ++i) {
            trav_to_child_snarls[i] = get_contained_snarls(traversals[i], true);
        }        
    }

    return trav_to_child_snarls;
}

/**
 * Return true if two different walks through a snarl may have the same non-empty allele, ignoring
 * case.
 *
 * A walk starts at start_handle and follows edges. It stops at its first visit to end_handle, and
 * after start_handle it visits no node with an edge to the outer side of start_handle or of
 * end_handle. A walk's allele is the sequence of the handles it visits between start_handle and
 * end_handle.
 *
 * @return false only if no two different walks have the same non-empty allele. When the search
 * cannot decide, it returns true.
 */
static bool snarl_walks_may_share_alleles(const HandleGraph& graph, const handle_t& start_handle,
                                          const handle_t& end_handle) {
    // The nodes with an edge to the outer side of start_handle or of end_handle. A walk may visit
    // them only as end_handle. PathTraversalFinder::find_path_traversals() uses the same rule, and
    // the two must agree.
    unordered_set<nid_t> block_nodes;
    graph.follow_edges(start_handle, true, [&](const handle_t& prev) {
        block_nodes.insert(graph.get_id(prev));
    });
    graph.follow_edges(end_handle, false, [&](const handle_t& next) {
        block_nodes.insert(graph.get_id(next));
    });

    struct HandleInfo {
        // the handles a walk can visit next
        vector<handle_t> next;
        size_t length = 0;
        // the uppercase sequence, once a comparison needs it
        string sequence;
        bool have_sequence = false;
    };
    unordered_map<handle_t, HandleInfo> handle_info;
    auto get_info = [&](const handle_t& handle) -> HandleInfo& {
        auto found = handle_info.find(handle);
        if (found != handle_info.end()) {
            return found->second;
        }
        HandleInfo& info = handle_info[handle];
        info.length = graph.get_length(handle);
        if (handle != end_handle) {
            graph.follow_edges(handle, false, [&](const handle_t& next) {
                if (next == end_handle || !block_nodes.count(graph.get_id(next))) {
                    info.next.push_back(next);
                }
            });
        }
        return info;
    };
    auto upper_sequence = [&](const handle_t& handle) -> const string& {
        HandleInfo& info = get_info(handle);
        if (!info.have_sequence) {
            info.sequence = toUppercase(graph.get_sequence(handle));
            info.have_sequence = true;
        }
        return info.sequence;
    };

    // We search pairs of walks that have spelled the same bases so far. Each step moves the walk
    // behind to its next handle, or moves both walks when lag is 0. In a State, behind and ahead
    // are the last handles the two walks visited, and lag is how many more bases the walk ahead has
    // spelled. Those bases are the last lag bases of ahead, so a snarl with cycles still has
    // finitely many states. diverged says whether the walks have visited different handles yet.
    struct State {
        handle_t behind;
        handle_t ahead;
        size_t lag;
        bool diverged;
        bool operator==(const State& other) const {
            return behind == other.behind && ahead == other.ahead && lag == other.lag &&
                diverged == other.diverged;
        }
    };
    struct StateHash {
        size_t operator()(const State& state) const {
            size_t h = std::hash<handle_t>()(state.behind);
            hash_combine(h, state.ahead);
            hash_combine(h, 2 * state.lag + state.diverged);
            return h;
        }
    };
    // Many pairs of walks match, as in a tandem repeat. The search gives up when it has more than
    // base_max_states states, plus max_states_per_handle for each handle it has seen, so that its
    // cost stays linear in the handles it has seen.
    const size_t base_max_states = 1024;
    const size_t max_states_per_handle = 4;
    unordered_set<State, StateHash> seen;
    vector<State> stack;
    // Add a state to the search, unless it was seen before. Return false if the search has to stop
    // without proving the alleles unique: two different walks rejoin, or there are too many states.
    auto visit = [&](State state) -> bool {
        if (state.lag == 0) {
            if (state.diverged && state.behind == state.ahead) {
                // Two different walks have spelled the same bases and visit the same handle. Any
                // walk from this handle to end_handle completes both with the same allele.
                return false;
            }
            if (as_integer(state.ahead) < as_integer(state.behind)) {
                // With lag 0 the two walks are interchangeable, so we store them in one order.
                std::swap(state.behind, state.ahead);
            }
        }
        if (seen.insert(state).second) {
            stack.push_back(state);
        }
        return seen.size() <= base_max_states + max_states_per_handle * handle_info.size();
    };
    visit(State{start_handle, start_handle, 0, false});

    while (!stack.empty()) {
        State state = stack.back();
        stack.pop_back();
        if (state.lag > 0) {
            // The walk behind moves, to spell the bases the walk ahead has spelled beyond it.
            const string& ahead_sequence = upper_sequence(state.ahead);
            size_t pending = ahead_sequence.size() - state.lag;
            for (const handle_t& next : get_info(state.behind).next) {
                if (next == end_handle) {
                    // This walk ends with fewer bases than the walk ahead, so their alleles differ.
                    continue;
                }
                const string& sequence = upper_sequence(next);
                if (sequence.empty()) {
                    // Give up at an empty node. Returning true is always safe, and it keeps the
                    // search simple.
                    return true;
                }
                if (sequence.size() <= state.lag) {
                    if (ahead_sequence.compare(pending, sequence.size(), sequence) == 0 &&
                        !visit(State{next, state.ahead, state.lag - sequence.size(), true})) {
                        return true;
                    }
                } else if (sequence.compare(0, state.lag, ahead_sequence, pending, state.lag) == 0 &&
                           !visit(State{state.ahead, next, sequence.size() - state.lag, true})) {
                    return true;
                }
            }
        } else {
            // Both walks have spelled the same bases, so both move.
            const vector<handle_t>& next_behind = get_info(state.behind).next;
            const vector<handle_t>& next_ahead = get_info(state.ahead).next;
            for (size_t i = 0; i < next_behind.size(); ++i) {
                // Walks that have not diverged visit the same handle, so we try each pair of moves
                // in one order only.
                for (size_t j = state.diverged ? 0 : i; j < next_ahead.size(); ++j) {
                    const handle_t& a = next_behind[i];
                    const handle_t& b = next_ahead[j];
                    if (a == end_handle || b == end_handle) {
                        if (a == b && state.diverged) {
                            // two different walks have the same allele
                            return true;
                        }
                        if (a != b && get_info(a == end_handle ? b : a).length == 0) {
                            // The walk that has not ended is on an empty node, so it can still end
                            // with the same allele.
                            return true;
                        }
                        continue;
                    }
                    if (a == b) {
                        if (!visit(State{a, a, 0, state.diverged})) {
                            return true;
                        }
                        continue;
                    }
                    const string& sequence_a = upper_sequence(a);
                    const string& sequence_b = upper_sequence(b);
                    if (sequence_a.empty() || sequence_b.empty()) {
                        return true;
                    }
                    if (sequence_a.size() <= sequence_b.size()) {
                        if (sequence_b.compare(0, sequence_a.size(), sequence_a) == 0 &&
                            !visit(State{a, b, sequence_b.size() - sequence_a.size(), true})) {
                            return true;
                        }
                    } else if (sequence_a.compare(0, sequence_b.size(), sequence_b) == 0 &&
                               !visit(State{b, a, sequence_a.size() - sequence_b.size(), true})) {
                        return true;
                    }
                }
            }
        }
    }
    return false;
}

/**
 * Return true if two different traversals may spell the same non-empty allele, ignoring case.
 * Traversals are different if their sequences of handles differ.
 *
 * If this returns false, merge_equivalent_traversals_in_snarl() has nothing to merge among the
 * traversals.
 */
static bool traversals_may_share_alleles(const HandleGraph& graph, const vector<Traversal>& traversals) {
    // We compare a polynomial hash of each allele, modulo 2^64. The hash of a concatenation
    // follows from the hashes and lengths of its parts. So we hash each handle's sequence once, and
    // equal alleles get equal hashes however nodes divide them. Two different alleles with the same
    // hash only make us return true.
    const uint64_t base = 0x100000001b3ULL;
    struct SequenceHash {
        // the hash of the handle's uppercase sequence
        uint64_t hash;
        // base to the power of the sequence's length
        uint64_t power;
        size_t length;
    };
    unordered_map<handle_t, SequenceHash> handle_hashes;
    // The indexes of the traversals with each allele hash. Empty alleles are left out, since they
    // are never merged.
    unordered_map<uint64_t, vector<size_t>> traversals_by_hash;
    for (size_t i = 0; i < traversals.size(); ++i) {
        const Traversal& traversal = traversals[i];
        uint64_t allele_hash = 0;
        size_t allele_length = 0;
        for (size_t j = 1; j + 1 < traversal.size(); ++j) {
            auto found = handle_hashes.find(traversal[j]);
            if (found == handle_hashes.end()) {
                SequenceHash handle_hash{0, 1, 0};
                for (char c : toUppercase(graph.get_sequence(traversal[j]))) {
                    handle_hash.hash = handle_hash.hash * base + (unsigned char)c;
                    handle_hash.power *= base;
                    ++handle_hash.length;
                }
                found = handle_hashes.emplace(traversal[j], handle_hash).first;
            }
            allele_hash = allele_hash * found->second.power + found->second.hash;
            allele_length += found->second.length;
        }
        if (allele_length > 0) {
            traversals_by_hash[allele_hash].push_back(i);
        }
    }
    for (const auto& hash_and_traversals : traversals_by_hash) {
        const vector<size_t>& same_hash = hash_and_traversals.second;
        for (size_t k = 1; k < same_hash.size(); ++k) {
            if (traversals[same_hash[k]] != traversals[same_hash[0]]) {
                return true;
            }
        }
    }
    return false;
}

static void merge_equivalent_traversals_in_snarl(MutablePathHandleGraph* graph, const unordered_set<path_handle_t>& selected_paths,
                                                 PathTraversalFinder& path_trav_finder, 
                                                 const handle_t& start_handle, const handle_t& end_handle ) {
    // A path follows edges, so each traversal with a non-empty allele that PathTraversalFinder
    // reports is a walk as snarl_walks_may_share_alleles() defines it. Searching the walks costs
    // nothing per path, unlike finding the path traversals.
    // TODO: nothing checks that paths follow edges; a path over a missing edge breaks this.
    if (!snarl_walks_may_share_alleles(*graph, start_handle, end_handle)) {
        // no two different traversals can share an allele, so there is nothing to merge
        return;
    }

    // find the path traversals through the snarl
    vector<Traversal> path_travs;
    vector<PathInterval> path_intervals;
    std::tie(path_travs, path_intervals) = path_trav_finder.find_path_traversals(start_handle, end_handle);
    // Hashing the alleles costs less than building them as strings, as the code below does.
    if (!traversals_may_share_alleles(*graph, path_travs)) {
        // no two different traversals share an allele, so there is nothing to merge
        return;
    }
    vector<string> trav_names(path_travs.size());
    vector<path_handle_t> trav_paths(path_travs.size());
    vector<bool> trav_reversed(path_travs.size());

#ifdef debug
    cerr << "snarl " << graph_interval_to_string(graph, start_handle, end_handle) << endl;
#endif
    
    // organize paths by their alleles strings
    // todo: we could use a fancier index to save memory here (prob not necessary tho)
    unordered_map<string, vector<int64_t>> string_to_travs;
    for (int64_t i = 0; i < path_travs.size(); ++i) {
        const Traversal& trav = path_travs[i];
        string allele;
        for (int64_t j = 1; j < trav.size() - 1; ++j) {
            allele += toUppercase(graph->get_sequence(trav[j]));
        }
        string_to_travs[allele].push_back(i);
        trav_paths[i] = graph->get_path_handle_of_step(path_intervals[i].first);
        trav_names[i] = graph->get_path_name(trav_paths[i]);
        trav_reversed[i] = graph->get_is_reverse(graph->get_handle_of_step(path_intervals[i].first)) !=
            graph->get_is_reverse(start_handle);
#ifdef debug
        cerr << "trav " << i << ": "
             << "n=" << trav_names[i] << " "
             << "i=" << graph_interval_to_string(graph, graph->get_handle_of_step(path_intervals[i].first),
                                                 graph->get_handle_of_step(path_intervals[i].second))
             << " t=" << traversal_to_string(graph, trav)
             << " a=" << allele <<  " r=" << trav_reversed[i] << endl;
#endif
    }

    // rank the traversals, putting selected ones first otherwise alphabetical
    function<bool(int64_t, int64_t)> trav_idx_less = [&](int64_t i, int64_t j) {
        bool iref = selected_paths.count(trav_paths[i]);
        bool jref = selected_paths.count(trav_paths[j]);
        if (iref != jref) {
            return iref;
        }
        return trav_names[i] < trav_names[j];
    };

    // merge up the paths
    for (const auto& allele_travs : string_to_travs) {
        if (allele_travs.first.length() > 0 && allele_travs.second.size() > 1) {
            const vector<int64_t>& eq_travs = allele_travs.second;
            auto canonical_it = std::min_element(eq_travs.begin(), eq_travs.end(), trav_idx_less);
            assert(canonical_it != eq_travs.end());
            int64_t canonical_idx = *canonical_it;
            const Traversal& canonical_trav = path_travs[canonical_idx];
            Traversal canonical_trav_flip;
            for (auto i = canonical_trav.rbegin(); i != canonical_trav.rend(); ++i) {
                canonical_trav_flip.push_back(graph->flip(*i));
            }
                
            // edit it into every other path
            //
            // WARNING: in the case of loops, we could be editing the same path more than once
            //          so making the big undocumented assumption that step handles outside edit
            //          are unaffected!!
            for (int64_t i = 0; i < eq_travs.size(); ++i) {
                int64_t replace_idx = eq_travs[i];
                if (replace_idx != canonical_idx && path_travs[replace_idx] != path_travs[canonical_idx]) {
                    PathInterval interval_to_replace = path_intervals[replace_idx];
                    if (trav_reversed[replace_idx]) {
                        std::swap(interval_to_replace.first, interval_to_replace.second);
                    }
                    const Traversal& replacement_trav = trav_reversed[replace_idx] ? canonical_trav_flip : canonical_trav;
#ifdef debug
                    cerr << "editing interval of size " << path_travs[replace_idx].size()
                         << " from path " << trav_names[replace_idx] << " with canonical interval of size "
                         << replacement_trav.size() << " from path "
                         << trav_names[canonical_idx] << endl
                         << "--interval to replace: "
                         << graph_interval_to_string(graph, graph->get_handle_of_step(interval_to_replace.first),
                                                     graph->get_handle_of_step(interval_to_replace.second)) << endl
                         << "--interval coming in: " << traversal_to_string(graph, replacement_trav) << endl;

#endif
                    assert(graph->get_handle_of_step(interval_to_replace.first) == replacement_trav.front());
                    assert(graph->get_handle_of_step(interval_to_replace.second) == replacement_trav.back());
                    graph->rewrite_segment(interval_to_replace.first, graph->get_next_step(interval_to_replace.second),
                                           replacement_trav);
                }
            }
        }
    }
}

void merge_equivalent_traversals_in_graph(MutablePathHandleGraph* graph, const unordered_set<path_handle_t>& selected_paths,
                                          bool use_snarl_manager) {

    // only consider embedded paths that span snarl
    PathTraversalFinder path_trav_finder(*graph);

    if (use_snarl_manager) {
        // compute the snarls using the old snarl manager
        IntegratedSnarlFinder finder(*graph);
        SnarlManager snarl_manager(std::move(finder.find_snarls_parallel()));

        deque<const Snarl*> queue;
        snarl_manager.for_each_top_level_snarl([&](const Snarl* snarl) {
            queue.push_back(snarl);
        });

        while (!queue.empty()) {
            const Snarl* snarl = queue.front();
            queue.pop_front();
            handle_t start_handle = graph->get_handle(snarl->start().node_id(), snarl->start().backward());
            handle_t end_handle = graph->get_handle(snarl->end().node_id(), snarl->end().backward());
            merge_equivalent_traversals_in_snarl(graph, selected_paths, path_trav_finder, start_handle, end_handle);
            const vector<const Snarl*>& children = snarl_manager.children_of(snarl);
            for (const Snarl* child : children) {
                queue.push_back(child);
            }
        }
    } else {
        // compute the snarls using the distance index
        // this is what we want to do going forward since it uses the new api, no protobuf etc,
        // but unfortunately it seems way slower on some graphs, hence
        SnarlDistanceIndex distance_index;
        {
            IntegratedSnarlFinder snarl_finder(*graph);
            fill_in_distance_index(&distance_index, graph, &snarl_finder, 0);
        }

        // do every snarl top-down.  this is because it's possible (tho probably rare) for a child snarl to
        // be redundant after normalizing its parent. don't think the opposite (normalizing child)
        // causes redundant parent.. todo: can we guarantee?!
        net_handle_t root = distance_index.get_root();
        deque<net_handle_t> queue = {root};
    
        while (!queue.empty()) {
            net_handle_t net_handle = queue.front();
            queue.pop_front();
            if (distance_index.is_snarl(net_handle)) {
                net_handle_t start_bound = distance_index.get_bound(net_handle, false, true);
                net_handle_t end_bound = distance_index.get_bound(net_handle, true, false);
                handle_t start_handle = distance_index.get_handle(start_bound, graph);
                handle_t end_handle = distance_index.get_handle(end_bound, graph);
                merge_equivalent_traversals_in_snarl(graph, selected_paths, path_trav_finder, start_handle, end_handle);
            }        
            if (net_handle == root || distance_index.is_snarl(net_handle) || distance_index.is_chain(net_handle)) {
                distance_index.for_each_child(net_handle, [&](net_handle_t child_handle) {
                    queue.push_back(child_handle);
                });
            }
        }
    }
}

static bool simplify_snarl_using_traversals(MutablePathMutableHandleGraph* graph, PathTraversalFinder& path_trav_finder,
                                            const handle_t& start_handle, const handle_t& end_handle,
                                            unordered_map<path_handle_t, int64_t>& ref_path_to_rank,
                                            const unordered_map<path_handle_t, int64_t>& selected_ref_paths,
                                            int64_t level,
                                            int64_t max_snarl_length,
                                            double min_jaccard,
                                            int64_t min_fragment_length,
                                            unordered_set<nid_t>& nodes_to_remove,
                                            unordered_set<edge_t>& edges_to_remove) {
    
    // find the path traversals through the snarl
    vector<Traversal> path_travs;
    vector<PathInterval> path_intervals;
    std::tie(path_travs, path_intervals) = path_trav_finder.find_path_traversals(start_handle, end_handle);
    vector<string> trav_names(path_travs.size());
    vector<path_handle_t> trav_paths(path_travs.size());
    vector<int64_t> trav_lengths(path_travs.size(), 0);

#ifdef debug
    cerr << "snarl " << graph_interval_to_string(graph, start_handle, end_handle) << endl;
    cerr << "reference paths";
    for (const auto& rp : ref_paths) {
        cerr << " " << graph->get_path_name(rp);
    }
    cerr << endl;
#endif

    // fill out traversal information (copied from merge_equivalent_traversals_in_snarl() above)
    // and find the reference traversal
    int64_t min_rank = numeric_limits<int64_t>::max();
    int64_t alphabetically_first_ref_trav_idx = -1;
    int64_t max_trav_length = 0;
    for (int64_t i = 0; i < path_travs.size(); ++i) {
        const Traversal& trav = path_travs[i];
        trav_paths[i] = graph->get_path_handle_of_step(path_intervals[i].first);
        trav_names[i] = graph->get_path_name(trav_paths[i]);

#ifdef debug
        cerr << "trav " << i << ": "
             << "n=" << trav_names[i] << " "
             << "i=" << graph_interval_to_string(graph, graph->get_handle_of_step(path_intervals[i].first),
                                                 graph->get_handle_of_step(path_intervals[i].second))
             << " t=" << traversal_to_string(graph, trav, 100) << endl;
#endif

        // note: we are excluding snarl boundaries from length calc here
        for (int64_t j = 1; j < trav.size() - 1; ++j) {
            trav_lengths[i] += graph->get_length(trav[j]);
        }
        max_trav_length = max(max_trav_length, trav_lengths[i]);

        // determine level of path (ie are we seeing it now or was it found at a lower
        // snarl level)
        int64_t path_rank = level;
        if (ref_path_to_rank.count(trav_paths[i])) {
            path_rank = ref_path_to_rank[trav_paths[i]];
        } else {
            ref_path_to_rank[trav_paths[i]] = path_rank;                
        }
        min_rank = min(min_rank, path_rank);
    }

    // choose the reference path
    // the heuristic is used is minimum rank (ie path that spans the top-level snarl)
    // which will be the given reference if available since that comes in with rank 0
    // ties are broken with lexicograph order
    // then choosing the bigger path.
    vector<int64_t> ref_trav_candidates;
    for (int64_t i = 0; i < path_travs.size(); ++i) {
        if (ref_path_to_rank[trav_paths[i]] == min_rank) {
            ref_trav_candidates.push_back(i);
        }
    }
    sort(ref_trav_candidates.begin(), ref_trav_candidates.end(), [&](int64_t i, int64_t j) {
        // A path the user actually named with -P wins outright.  Rank cannot separate them: at a
        // top-level snarl every spanning path is first seen there and so ties with the reference at
        // rank == level == 0, leaving the name comparison below to decide.  Whatever wins becomes
        // ref_trav, which seeds the set of nodes and edges kept, so losing here means the -P
        // reference's own nodes are deleted and its path is left in fragments.
        bool i_selected = selected_ref_paths.count(trav_paths[i]) > 0;
        bool j_selected = selected_ref_paths.count(trav_paths[j]) > 0;
        if (i_selected != j_selected) {
            return i_selected;
        }
        if (trav_names[i] == trav_names[j]) {
            return trav_lengths[i] > trav_lengths[j];
        } else {
            return trav_names[i] < trav_names[j];
        }
    });

    // if there are no reference paths, we bail
    // todo: we could relax this by using the alphabetical path
    if (ref_trav_candidates.empty()) {
#ifdef debug
        cerr << "Level-" << level << " Snarl " << graph_interval_to_string(graph, start_handle, end_handle)
             << " has no reference path in {";
        for (const auto& p : ref_paths) {
            cerr << " " << graph->get_path_name(p);
        }
        cerr << "}" << endl;            
#endif
        return false;
    }

    // find the snarl contents
    // we do this because there's no guarantee in general (ex due to clipping) that every
    // node in the snarl is on a traversal.
    // todo: the old snarl manager had functions for all this (deep_contents). should implement
    // something similar in distance index.
    unordered_set<nid_t> snarl_nodes;
    algorithms::dfs(*graph,
                    [&](const handle_t& h) {
                        snarl_nodes.insert(graph->get_id(h));
                    },
                    [&](const handle_t& h) {},
                    {start_handle},
                    {end_handle, graph->flip(start_handle)});
    unordered_set<edge_t> snarl_edges;
    for (nid_t node_id : snarl_nodes) {
        handle_t handle = graph->get_handle(node_id);
        graph->follow_edges(handle, false, [&](const handle_t& next) {
            if (snarl_nodes.count(graph->get_id(next))) {
                snarl_edges.insert(graph->edge_handle(handle, next));
            }
        });
        graph->follow_edges(handle, true, [&](const handle_t& prev) {
            if (snarl_nodes.count(graph->get_id(prev))) {
                snarl_edges.insert(graph->edge_handle(prev, handle));
            }
        });
    }
                             
    if (path_travs.empty()) {
        cerr << "Snarl " << graph_interval_to_string(graph, start_handle, end_handle) << " contains "
             << snarl_nodes.size() << " nodes, but no path traversals span it and therefore it cannot be simplified" << endl;
        return false;
    }

    // these are the nodes we want to keep
    unordered_set<nid_t> ref_nodes;
    unordered_set<edge_t> ref_edges;
    const Traversal& ref_trav = path_travs[ref_trav_candidates[0]];
    for (int64_t i = 0; i < ref_trav.size(); ++i) {
        ref_nodes.insert(graph->get_id(ref_trav[i]));
        if (i > 0) {
            ref_edges.insert(graph->edge_handle(ref_trav[i-1], ref_trav[i]));
        }
    }

    bool simplify = false;

    // do the length simplification
    if (max_trav_length < max_snarl_length) {
        simplify = true;
    } else if (min_jaccard < 1.0) {
        // do snarl-clustering simplification. note this is only done
        // at the top level.  doing it nested can cause all sorts of weird conflicts.
        set<int64_t> ref_set;
        vector<int> traversal_order;
        for (const int64_t& rc: ref_trav_candidates) {
            traversal_order.push_back((int)rc);
            ref_set.insert(rc);
        }
        for (int i = 0; i < path_travs.size(); ++i) {
            if (!ref_set.count(i)) {
                traversal_order.push_back(i);
            }
        }
        vector<pair<double, int64_t>> info;
        vector<int> child_to_trav;
        // The scale a pure deletion is measured on must be a path the user actually named with -P.
        // ref_trav_candidates[0] is not: at a top-level snarl, level == 0 is the same rank a -P path
        // enters with, so every spanning path ties and the winner is just the alphabetically first
        // name -- which would make the merge depend on how the haplotypes happen to be named.
        // nullptr (no -P path spans this snarl) falls back to pairwise scoring, which merges less.
        const Traversal* site_trav = nullptr;
        for (const int64_t& rc : ref_trav_candidates) {
            if (selected_ref_paths.count(trav_paths[rc])) {
                site_trav = &path_travs[rc];
                break;
            }
        }
        vector<vector<int>> trav_clusters = cluster_traversals(graph, path_travs, traversal_order, {},
                                                               min_jaccard, info, child_to_trav,
                                                               site_trav);
        for (const pair<double, int64_t>& cluster_info : info) {
            if (cluster_info.first < 1.0) {
                simplify = true;
            }
        }

        // some clustering was done, we flag all cluster references to keep, and remove everything else
        assert(trav_clusters[0][0] == ref_trav_candidates[0]); // we've already added ref cluster
        for (int i = 1; i < trav_clusters.size(); ++i) {            
            const Traversal& cluster_ref_trav = path_travs[trav_clusters[i][0]];
            if (simplify) {
                for (int64_t j = 0; j < cluster_ref_trav.size(); ++j) {
                    ref_nodes.insert(graph->get_id(cluster_ref_trav[j]));
                    if (j > 0) {
                        ref_edges.insert(graph->edge_handle(cluster_ref_trav[j-1], cluster_ref_trav[j]));
                    }
                }
            }
        }
    }

    int64_t node_removed_count = 0;
    int64_t edge_removed_count = 0;
    if (simplify) {
        // if simplifyin snarl, flag everything non-reference for removal
        for (const nid_t& node_id : snarl_nodes) {
            if (!ref_nodes.count(node_id)) {
                nodes_to_remove.insert(node_id);
                ++node_removed_count;
            }
        }
        for (const edge_t& edge : snarl_edges) {
            if (!ref_edges.count(edge)) {
                edges_to_remove.insert(edge);
                ++edge_removed_count;
            }
        }
    }
#ifdef debug
    if (node_removed_count + edge_removed_count > 0) {
        cerr << "simplification will remove " << node_removed_count << "  / " << snarl_nodes.size() << " nodes and "
             << edge_removed_count << " edges for snarl "
             << graph_interval_to_string(graph, start_handle, end_handle) << endl;
    }
#endif

    return simplify;
}

void simplify_graph_using_traversals(MutablePathMutableHandleGraph* graph, const string& ref_path_prefix,
                                     int64_t max_snarl_length,
                                     double min_jaccard,
                                     int64_t max_iterations,
                                     int64_t min_fragment_length) {
    // only consider embedded paths that span snarl
    PathTraversalFinder path_trav_finder(*graph);

    // load up the reference paths
    unordered_map<path_handle_t, int64_t> ref_paths;
    std::unordered_map<nid_t, size_t> extra_node_weight;
    constexpr size_t EXTRA_WEIGHT = 10000000000;
    graph->for_each_path_of_sense({PathSense::REFERENCE, PathSense::GENERIC}, [&](path_handle_t path_handle) {
        string path_name = graph->get_path_name(path_handle);
        if (path_name.compare(0, ref_path_prefix.length(), ref_path_prefix) == 0) {
            ref_paths[path_handle] = 0;
            extra_node_weight[graph->get_id(graph->get_handle_of_step(graph->path_begin(path_handle)))] += EXTRA_WEIGHT;
            extra_node_weight[graph->get_id(graph->get_handle_of_step(graph->path_back(path_handle)))] += EXTRA_WEIGHT;
        }
    });

    if (ref_paths.empty()) {
        cerr << "error[vg simplify]: no paths with prefix, " << ref_path_prefix << ", found."
             << " Path simplication presently required at least one reference path to be selected with -P"
             << endl;
        exit(1);
    }

    // both types of normalization selected. we're going to double the iterations
    // and alternate between them
    int64_t input_max_snarl_length = max_snarl_length;
    double input_min_jaccard = min_jaccard;
    int64_t empty_count = 0;
    bool alternate = max_snarl_length > 0 && min_jaccard < 1.0;
    if (alternate) {
        max_iterations *= 2;        
    }
    
    for (int64_t iteration = 0; iteration < max_iterations; ++iteration) {

        // both types of normalization selected. we're going to double the iterations
        // and alternate between them        
        if (alternate) {
            if (iteration % 2 == 0) {
                max_snarl_length = input_max_snarl_length;
                min_jaccard = 1;
            } else {
                max_snarl_length = 0;
                min_jaccard = input_min_jaccard;
            }
        }

        // compute the distance index
        SnarlDistanceIndex distance_index;
        {
            IntegratedSnarlFinder snarl_finder(*graph, extra_node_weight);
            fill_in_distance_index(&distance_index, graph, &snarl_finder, 0);
        }
        
        // do every snarl top-down.
        // to do: there is a potential for overkill - ie a node can get delete by smoothing a top level
        // snarl, then again by a child.  could refactor to be more clever, but I don't yet know
        // if it would save much time in practice. 
        net_handle_t root = distance_index.get_root();
        deque<tuple<net_handle_t, int64_t, unordered_map<path_handle_t, int64_t>>> queue = {make_tuple(root, -1, ref_paths)};
        // we remove all the nodes in one batch to avoid collisions / unececssary path updates
        // todo: does this also need streamlining? also: this setup allows us to work in parallel
        // which could be a possible speedup.    
        unordered_set<nid_t> nodes_to_remove;
        unordered_set<edge_t> edges_to_remove;
    
        while (!queue.empty()) {
            net_handle_t net_handle;
            int64_t level;
            unordered_map<path_handle_t, int64_t> cur_ref_paths;
            std::tie(net_handle, level, cur_ref_paths) = queue.front();
            queue.pop_front();
            bool was_simplified = false;
            if (distance_index.is_snarl(net_handle)) {
                net_handle_t start_bound = distance_index.get_bound(net_handle, false, true);
                net_handle_t end_bound = distance_index.get_bound(net_handle, true, false);
                handle_t start_handle = distance_index.get_handle(start_bound, graph);
                handle_t end_handle = distance_index.get_handle(end_bound, graph);
                was_simplified = simplify_snarl_using_traversals(graph, path_trav_finder, start_handle, end_handle,
                                                                 cur_ref_paths, ref_paths, level,
                                                                 max_snarl_length, min_jaccard,
                                                                 min_fragment_length, nodes_to_remove, edges_to_remove);
            }        
            if (!was_simplified && (
                    net_handle == root || distance_index.is_snarl(net_handle) || distance_index.is_chain(net_handle))) {
                distance_index.for_each_child(net_handle, [&](net_handle_t child_handle) {
                    int64_t next_level = distance_index.is_snarl(child_handle) ? level + 1 : level;
                    queue.push_back(make_tuple(child_handle, next_level, cur_ref_paths));
                });
            }
        }

        if (!nodes_to_remove.empty() || !edges_to_remove.empty()) {
            cerr << "iteration " << iteration;
            if (max_snarl_length > 0) {
                cerr << " (filter snarls < " << max_snarl_length;
            } else {
                cerr << " (merging traversals with similarity > " << min_jaccard;
            }
            cerr << "): deleting " << nodes_to_remove.size() << " nodes and "
                 << edges_to_remove.size() << " edges" << endl;
            // delete the nodes
            delete_nodes_and_chop_paths(graph, nodes_to_remove, edges_to_remove, min_fragment_length, nullptr, true);
            empty_count = 0;
        } else {
            ++empty_count;
        }
        if ((alternate && empty_count > 1) || (!alternate && empty_count > 0)) {
            break;
        }
    }
}

unordered_map<string, vector<int>> add_star_traversals(vector<Traversal>& travs,
                                                       vector<string>& names,
                                                       vector<vector<int>>& trav_clusters,
                                                       vector<pair<double, int64_t>>& trav_cluster_info,
                                                       const unordered_map<string, vector<int>>& parent_haplotypes,
                                                       const set<string>& sample_names) {
    // Build a map of what haplotypes are already in the traversals
    unordered_map<string, vector<int>> sample_to_haps;

    assert(names.size() == travs.size());
    for (int64_t i = 0; i < names.size(); ++i) {
        string sample_name = PathMetadata::parse_sample_name(names[i]);
        // for backward compatibility
        if (sample_name.empty()) {
            sample_name = names[i];
        }
        auto phase = PathMetadata::parse_haplotype(names[i]);
        if (!sample_name.empty() && phase == PathMetadata::NO_HAPLOTYPE) {
            // This probably won't fit in an int. Use 0 instead.
            phase = 0;
        }
        sample_to_haps[sample_name].push_back(phase);
    }

    // Find everything that's in parent_haplotypes but not the traversals,
    // and add in dummy star-alleles for them
    for (const auto& parent_sample_haps : parent_haplotypes) {
        string parent_sample_name = PathMetadata::parse_sample_name(parent_sample_haps.first);
        if (parent_sample_name.empty()) {
            parent_sample_name = parent_sample_haps.first;
        }
        if (!sample_names.count(parent_sample_name)) {
            // don't bother for purely reference samples -- we don't need to force an allele for them.
            continue;
        }
        for (int parent_hap : parent_sample_haps.second) {
            bool found = false;
            if (sample_to_haps.count(parent_sample_haps.first)) {
                // note: this is brute-force search, but number of haplotypes usually tiny.
                for (int hap : sample_to_haps[parent_sample_haps.first]) {
                    if (parent_hap == hap) {
                        found = true;
                        break;
                    }
                }
            }
            if (!found) {
                travs.push_back(Traversal());
                names.push_back(PathMetadata::create_path_name(PathSense::REFERENCE,
                                                               parent_sample_haps.first,
                                                               "star",
                                                               parent_hap,
                                                               PathMetadata::NO_PHASE_BLOCK,
                                                               PathMetadata::NO_SUBRANGE));
                sample_to_haps[parent_sample_haps.first].push_back(parent_hap);
                trav_clusters.push_back({(int)travs.size() - 1});
                trav_cluster_info.push_back(make_pair(0, 0));
            }
        }
    }

    return sample_to_haps;
}


}
