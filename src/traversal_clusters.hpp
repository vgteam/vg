#include "handle.hpp"
#include "traversal_finder.hpp"

#pragma once


/** \file
* Utilities for finding and clustering similar snarl traversals
*/
namespace vg {
using namespace std;

// 
template <typename T>
class count_back_inserter {
    size_t &count;
public:
    typedef void value_type;
    typedef void difference_type;
    typedef void pointer;
    typedef void reference;
    typedef std::output_iterator_tag iterator_category;
    count_back_inserter(size_t &count) : count(count) {};
    void operator=(const T &){ ++count; }
    count_back_inserter &operator *(){ return *this; }
    count_back_inserter &operator++(){ return *this; }
};

// compute the jaccard coefficient (|intersection| / |union|) of two sets
// target and query should be sorted vectors (or something equivalent)
template <typename T, typename U>
inline double jaccard_coefficient(const T& target, const U& query) {
    size_t isec_size = 0;
    std::set_intersection(target.begin(), target.end(),
                          query.begin(), query.end(),
                          count_back_inserter<typename T::value_type>(isec_size));
    size_t union_size = 0;
    std::set_union(target.begin(), target.end(),
                   query.begin(), query.end(),
                   count_back_inserter<typename T::value_type>(union_size));
    return (double)isec_size / (double)union_size;
}

// length-weighted similarity of two snarl alleles, with a special case for pure deletions.
// see the definition for why.  site_length is the total length of the site's reference traversal
// interior; 0 means "unknown".  This form, on multisets of handles, is the definition that the
// faster form on TraversalInterior is tested against.
double weighted_traversal_similarity(const PathHandleGraph* graph, const multiset<handle_t>& target,
                                     const multiset<handle_t>& query, int64_t site_length);

/// The interior handles of a traversal, which are all its handles but the first and the last,
/// sorted by handle, each with its length.  A handle the traversal visits twice appears twice.
struct TraversalInterior {
    vector<pair<handle_t, int64_t>> handles;
    /// The total length of the interior.
    int64_t length = 0;
};

/// Return the interior of a traversal of at least two handles.
TraversalInterior sort_traversal_interior(const HandleGraph* graph, const Traversal& trav);

/// Return the length-weighted similarity of two traversal interiors, with a pure deletion
/// measured against site_length.  The result equals the multiset form's, bit for bit.  It takes
/// time linear in the two interiors and looks up no lengths.
double weighted_traversal_similarity(const TraversalInterior& target, const TraversalInterior& query,
                                     int64_t site_length);

// the information needed from the parent traversal in order to
// genotype a child traversal
struct ParentGenotypeInfo {
    Traversal ref_traversal;
    pair<step_handle_t, step_handle_t> ref_steps;
    unordered_map<string, int64_t> sample_to_ploidy; // to check/enforce consistency
};


/// sort the traversals, putting the reference first then using names
/// traversals masked out by use_traversal will be filrtered out entirely
/// (so the output vector may be smaller than the input...)
/// trav_sample_names holds the sample name of each traversal's path, as
/// PathMetadata::parse_sample_name() gives it.
vector<int> get_traversal_order(const PathHandleGraph* graph,
                                const vector<Traversal>& traversals,
                                const vector<string>& trav_path_names,
                                const vector<int>& ref_travs,
                                int64_t ref_trav_idx,
                                const vector<bool>& use_traversal,
                                const vector<string>& trav_sample_names);


/// cluster the traversals. The algorithm is:
/// - visit traversals in provided order
///   - if the traversal is <= min_jaccard away from the reference traversal of cluster, add to cluster
///   - else start a new cluster, with the given traversal as a reference
/// note that traversal_order can specify a subset of traversals
/// out_info are Simlarity/length-delta pairs comparing the traversal to its cluster reference
/// (if the traversal wasn't in traversal_order, it'll get -1)
/// if child snarls are given, then we make sure that every child snarl is contained in a reference
/// traversal (this guarantees the snarl nesting structure is exactly represented in the vcf alleles!)
/// if child snarls are given, then we also fill in the mapping of each child snarl to its
/// "reference" traversals -- ie first traversal in a cluster that contains both its endpoints
/// site_ref_trav is the site's reference traversal, used to scale the similarity of a PURE DELETION
/// (a 2-visit traversal, whose interior is empty) -- see weighted_traversal_similarity.  Pass
/// nullptr only when no reference traversal is available; a site with a pure deletion will then fall
/// back to pairwise scoring and that deletion can never be merged.  Deliberately has no default: a
/// caller that omits it would silently reintroduce that bug.
vector<vector<int>> cluster_traversals(const PathHandleGraph* graph,
                                       const vector<Traversal>& traversals,
                                       const vector<int>& traversal_order,
                                       const vector<pair<handle_t, handle_t>>& child_snarls,
                                       double min_jaccard,
                                       vector<pair<double, int64_t>>& out_info,
                                       vector<int>& out_child_snarl_to_trav,
                                       const Traversal* site_ref_trav);

/// assign a list of child snarls to traversals that fully conrtain them
/// the output is a list (for each traversal) of each child snarl that's contained in it
/// so otuput[i] = {x,y,z} means that child_snarls[x],[y],[z] are in traversals[i]
vector<vector<int>> assign_child_snarls_to_traversals(const PathHandleGraph* graph,
                                                      const vector<Traversal>& traversals,
                                                      const vector<pair<handle_t, handle_t>>& child_snarls);

/// For every top-level snarl in the graph, compute the traversal strings of every embedded path that spans it
/// If two or more traversals share an allele string, then a "canoncial" path is chosen and all remaining paths
/// are edited so that they share the exact same interval through the snarl as the canonical path's traversal.
/// A path is considered "canoncial" if it's in the "selected_paths" and the other paths are not
/// (otherwise the lowest name is used as a fallback)
///
/// Note: this doesn't modify the graph toplogy, so uncovered nodes and edges as a result of path editing
/// would usually need removale with vg clip afterwards
///
/// Paths are expected to follow edges of the graph. A traversal that steps between two nodes with
/// no edge between them may be left unmerged.
///
/// the use_snarl_manager toggles between distnace index and snarl manager for computing snarls
/// (adding this option to (hopefully) temporarily revert to the snarl manager for performance reasons)
void merge_equivalent_traversals_in_graph(MutablePathHandleGraph* graph, const unordered_set<path_handle_t>& selected_paths,
                                          bool use_snarl_manager=false);


/// for every snarl, bottom up, compute all the traversals through it.  choose a reference traversal
/// (using the prefix where possible), then if
void simplify_graph_using_traversals(MutablePathMutableHandleGraph* graph, const string& ref_path_prefix,
                                     int64_t min_snarl_length,
                                     double min_jaccard,
                                     int64_t max_iterations,
                                     int64_t min_fragment_length);

/**
 * Add star-allele traversals for haplotypes that appear in the parent snarl but are missing
 * from the current snarl's traversals. This is used for nested calling to ensure that
 * haplotypes spanning a parent site but not traversing a child site get a "*" allele.
 *
 * @param travs             Vector of traversals (modified in place to add star traversals)
 * @param names             Vector of path names corresponding to traversals (modified in place)
 * @param trav_clusters     Vector of cluster assignments (modified in place)
 * @param trav_cluster_info Vector of cluster info (similarity, length delta) (modified in place)
 * @param parent_haplotypes Map from sample name -> vector of haplotype phases in the parent
 * @param sample_names      Set of sample names to consider (reference-only samples are skipped)
 * @return                  Map from sample name -> vector of haplotype phases in all traversals
 */
unordered_map<string, vector<int>> add_star_traversals(vector<Traversal>& travs,
                                                       vector<string>& names,
                                                       vector<vector<int>>& trav_clusters,
                                                       vector<pair<double, int64_t>>& trav_cluster_info,
                                                       const unordered_map<string, vector<int>>& parent_haplotypes,
                                                       const set<string>& sample_names);

}
