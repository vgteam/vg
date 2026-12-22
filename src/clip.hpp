#ifndef VG_CLIP_HPP_INCLUDED
#define VG_CLIP_HPP_INCLUDED

/**
 * \file clip.hpp
 *
 * Clip regions out of a graph
 */

#include "handle.hpp"
#include "snarls.hpp"
#include "region.hpp"

namespace vg {

using namespace std;

/**
 * Visit each snarl if it is fully contained in at least one region from the input set.
 * Only the top-most snarl is visited.
 * The parameters to visit_fn are: 
 *    <the snarl, start_step, end_step, steps_reversed, the containing input region>
 */
void visit_contained_snarls(const PathPositionHandleGraph* graph, const vector<Region>& regions, SnarlManager& snarl_manager,
                            bool include_endpoints,
                            function<void(const Snarl*, step_handle_t, step_handle_t, int64_t, int64_t, bool, const Region*)> visit_fn);

/*
 * Cut nodes out of a graph, and chop up any paths that contain them, using (and resolving) supbath
 * naming conventions from Paths class in path.hpp
 * If a chopped path has a fragment with length < min_fragment_len, don't bother writing the new path
 * The fragments_per_path map is optional, and will collect some stats if present
 * With keep_short_at_deleted_nodes, fragments that end at a deleted node are written whatever their length
 * (vg simplify's behaviour, from when this was how min_fragment_len worked everywhere)
 */
void delete_nodes_and_chop_paths(MutablePathMutableHandleGraph* graph,
                                 const unordered_set<nid_t>& nodes_to_delete,
                                 const unordered_set<edge_t>& edges_to_delete,
                                 int64_t min_fragment_len,
                                 unordered_map<string, size_t>* fragments_per_path = nullptr,
                                 bool keep_short_at_deleted_nodes = false);


/**
 * If a given bed region spans a snarl (overlaps its end nodes, and forms a traversal)
 * then clip out all other nodes (ie nodes that don't lie on the traversal)
 *
 * IMPORTANT: for any given snarl, the first region that contains it is used.
 *            (but other reference paths now whitelisted via ref_prefixes)
 *
 * Update: now accepts some snarl complexity thresholds to ignore simple enough snarls
 */
void clip_contained_snarls(MutablePathMutableHandleGraph* graph, PathPositionHandleGraph* pp_graph, const vector<Region>& regions, 
                           SnarlManager& snarl_manager, bool include_endpoints, int64_t min_fragment_len,
                           size_t min_nodes, size_t min_edges, size_t min_bases, size_t min_nodes_shallow, size_t min_edges_shallow,
                           double min_avg_degree, size_t min_reflen, double max_reflen_prop, size_t max_reflen, bool only_net_edges, 
                           bool only_top_net_edges, bool out_bed, bool verbose);


/**
 * Clip out nodes that don't pass depth threshold (depth < min_depth).  
 * "depth" is the number of paths that step on the node. 
 * Nodes on path with given prefix ignored (todo: should really switch to regex or something)
 * iterate_handles is a hack to generalize this function to whole graphs or snarls
 */
void clip_low_depth_nodes_and_edges_generic(MutablePathMutableHandleGraph* graph,
                                            function<void(function<void(handle_t, const Region*)>)> iterate_handles,
                                            function<void(function<void(edge_t, const Region*)>)> iterate_edges,
                                            int64_t min_depth, const vector<string>& ref_prefixes,
                                            int64_t min_fragment_len, bool verbose);

/**
 * Run above function on graph
 */
void clip_low_depth_nodes_and_edges(MutablePathMutableHandleGraph* graph, int64_t min_depth, const vector<string>& ref_prefixes,
                          int64_t min_fragment_len, bool verbose);

/**
 * Or on contained snarls
 */
void clip_contained_low_depth_nodes_and_edges(MutablePathMutableHandleGraph* graph, PathPositionHandleGraph* pp_graph, const vector<Region>& regions,
                                              SnarlManager& snarl_manager, bool include_endpoints, int64_t min_depth, int64_t min_fragment_len,
                                              size_t min_nodes, size_t min_edges, size_t min_bases, size_t min_nodes_shallow, size_t min_edges_shallow,
                                              double min_avg_degree, size_t min_reflen, double max_reflen_prop, size_t max_reflen, bool only_net_edges,
                                              bool only_top_net_edges, bool out_bed, bool verbose);

/**
 * Options for clip_long_joins (vg clip -D)
 */
struct LongJoinOptions {
    /// a join is two consecutive anchored steps of a path whose reference places are this far apart or more
    /// (or on two reference contigs)
    int64_t min_span = 1000000;
    /// a join's support is the haplotypes with a join whose two ends are both this close to its ends
    int64_t support_window = 100000;
    /// the N search window runs from this far before the end of anchor a to this far after the start of anchor b
    int64_t gap_flank = 5000;
    /// joins with this much support cover their reference interval, for exposure
    int64_t exposure_support = 3;
    /// non-reference nodes that haplotypes carry at one reference place are anchors there too
    bool project = true;
    /// ... on a path, if this many haplotypes besides the path's own carry the node there
    int64_t min_place_haps = 1;
    /// support rule: cut joins this long or longer (-1: min_span; 0: rule off) ...
    int64_t span = -1;
    /// ... with at most this much support (0: any) ...
    int64_t max_support = 1;
    /// ... at least this much exposure ...
    int64_t min_exposure = 500000;
    /// ... and at most this many bp between the anchors (-1: any)
    int64_t max_between_bp = -1;
    /// gap rule: cut joins this long or longer (0: rule off, the default; -1: min_span) ... off by default, as on
    /// real chromosomes the joins only it chooses are ones the support rule leaves for their low exposure, in
    /// satellite blocks
    int64_t gap_span = 0;
    /// ... with a run of at least this many N near the junction ...
    int64_t gap_min_n = 10;
    /// ... with at most this much support (0: any) ...
    int64_t gap_max_support = 2;
    /// ... and at least this much exposure
    int64_t gap_min_exposure = 0;
    /// cut a join at the edge between its anchors with the least collateral, if the rule's edge has more
    bool use_alt = true;
    /// never cut an edge used by more than this many paths that have no join across it (-1: no limit)
    int64_t max_collateral = 5;
    /// never cut an edge used by this many non-reference paths or more (0: no limit)
    int64_t max_edge_paths = 0;
    /// rounds of cuts at most (joins are found again on the cut graph, until none is chosen)
    int64_t max_rounds = 5;
    /// paths whose names start with one of these (and that are not reference paths) are protected: never split,
    /// so no edge they walk is cut and their own joins are never chosen. they are ordinary haplotypes otherwise
    vector<string> protect_prefixes;
    /// if not empty, write every round's joins and what was chosen to this TSV file
    string table_path;
};

/**
 * Find long joins: places where a non-reference path goes from one reference place to one at least
 * options.min_span away, directly or through sequence that other haplotypes carry elsewhere. Cut the ones the
 * options' rules choose (removing one edge each and splitting the paths that use it, with fragments shorter
 * than min_fragment_len dropped), and repeat on the cut graph until none is chosen. Paths whose names start
 * with a prefix in ref_prefixes are the reference: they place nodes, and no edge they walk is cut. Other paths
 * whose names start with a prefix in options.protect_prefixes are never split.
 */
void clip_long_joins(MutablePathMutableHandleGraph* graph, const LongJoinOptions& options,
                     const vector<string>& ref_prefixes, int64_t min_fragment_len, bool verbose);

/**
* clip out stubs
*/
void clip_stubs(MutablePathMutableHandleGraph* graph, const vector<string>& ref_prefixes, int64_t min_fragment_len, bool verbose);

void clip_contained_stubs(MutablePathMutableHandleGraph* graph, PathPositionHandleGraph* pp_graph, const vector<Region>& regions,
                          SnarlManager& snarl_manager, bool include_endpoints, int64_t min_fragment_len, bool verbose);


/**
 * stubbify reference: clip the edges on the outer sides of the reference paths' first and last nodes
 * (except those a reference path walks). with keep_connected, only clip the ones that lead from an end back
 * into the graph, or tie a piece to more than one end: a piece hanging off one end stays attached, so no node
 * is cut off from the reference. a dead end of a piece that only loops gets a tip by having the edges on one
 * of its node sides cut, since vg haplotypes can't use a graph whose reference end leads only into cycles.
 */
void stubbify_ref_paths(MutablePathMutableHandleGraph* graph, const vector<string>& ref_prefixes, int64_t min_fragment_len,
                        bool keep_connected, bool verbose);

}


#endif
