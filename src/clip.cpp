#include "clip.hpp"
#include "traversal_finder.hpp"
#include "gref.hpp"
#include "log.hpp"
#include <unordered_map>
#include <atomic>
#include <chrono>
#include <ctime>
#include <fstream>
#include <map>
#include <memory>
#include <IntervalTree.h>
#include <structures/rank_pairing_heap.hpp>
#include <structures/union_find.hpp>
#include <BooPHF.h>
#include "bdsg/internal/hash_map.hpp"
#include "bdsg/internal/packed_structs.hpp"

//#define debug

namespace vg {

using namespace std;

// The graph reference (gref) paths that a GrefCover adds are passengers here, unless a reference
// prefix names them: coordinates laid over the haplotypes rather than sequence of their own, so they
// are no evidence that a node or edge is supported.  They never count toward its depth, and they are
// cut wherever a node or edge they use is removed, as every path is.  Clipping a graph that carries
// them then removes exactly what clipping it without them would, which is what lets a gref be
// carried through the clipping that makes a smaller graph from a bigger one, in the same coordinates.
// Every gref path, passenger or not, keeps its pieces shorter than min_fragment_len, where other
// paths drop them.
static unordered_set<path_handle_t> find_passengers(const PathHandleGraph* graph, const vector<string>& ref_prefixes) {
    unordered_set<path_handle_t> passengers;
    graph->for_each_path_handle([&](path_handle_t path_handle) {
            string path_name = graph->get_path_name(path_handle);
            if (!GrefCover::is_gref_derived(path_name)) {
                return;
            }
            for (const string& ref_prefix : ref_prefixes) {
                if (path_name.compare(0, ref_prefix.length(), ref_prefix) == 0) {
                    return;
                }
            }
            passengers.insert(path_handle);
        });
    return passengers;
}

// find the snarl's spanning interval on every reference path traversal through it
// as soon as one of these intervals is found that is contained within an interval in the input index
// then return it (or nullptr if none found)
// also return the snarl's interval (as pair of offsets) in the path
// this logic is mostly lifted from deconstructor which does the same thing to get vcf coordinates.
static tuple<const Region*, step_handle_t, step_handle_t, int64_t, int64_t, bool> get_containing_region(const PathPositionHandleGraph* graph,
                                                                                                        PathTraversalFinder& trav_finder,
                                                                                                        const Snarl* snarl,
                                                                                                        unordered_map<string, IntervalTree<int64_t, const Region*>>& contig_to_interval_tree,
                                                                                                        bool include_endpoints) {
    
    // every path through the snarl
    pair<vector<SnarlTraversal>, vector<pair<step_handle_t, step_handle_t> > > travs = trav_finder.find_path_traversals(*snarl);

    // we sort by (region-size, interval-size) to choose the biggest interval from the biggest contig
    // intuition: pggb graph with tons of unplaced contigs and one reference contig -- we want the reference contig
    // then in all the possible traversals of that reference contig, we take the biggest (which should fit better
    // with the other heuristics)
    multimap<pair<int64_t, int64_t>,
             tuple<const Region*, step_handle_t, step_handle_t, int64_t, int64_t, bool>> ranked_intervals;
    
    // check each one against the interval tree
    for (size_t i = 0; i < travs.first.size(); ++i) {
        auto& step_pair = travs.second[i];
        auto& ref_trav = travs.first[i];

        path_handle_t path_handle = graph->get_path_handle_of_step(step_pair.first);
        string path_name = graph->get_path_name(path_handle);
        int64_t path_offset = 0;
        subrange_t subrange;
        path_name = Paths::strip_subrange(path_name, &subrange);
        if (subrange != PathMetadata::NO_SUBRANGE) {
            path_offset = subrange.first;
        }

        if (contig_to_interval_tree.count(path_name)) {

            IntervalTree<int64_t, const Region*>& interval_tree = contig_to_interval_tree.at(path_name);

            // first_path_pos computation copied from deconstructor.cpp (it does not include the start node)
            step_handle_t start_step = step_pair.first;
            step_handle_t end_step = step_pair.second;
            handle_t start_handle = graph->get_handle_of_step(start_step);
            handle_t end_handle = graph->get_handle_of_step(end_step);
            size_t start_pos = graph->get_position_of_step(start_step);
            size_t end_pos = graph->get_position_of_step(end_step);
            bool use_start = start_pos < end_pos;
            handle_t first_path_handle = use_start ? start_handle : end_handle;
            int64_t first_path_pos = use_start ? start_pos : end_pos;
            // Get the first visit of our snarl traversal
            const Visit& first_trav_visit = use_start ? ref_trav.visit(0) : ref_trav.visit(ref_trav.visit_size() - 1);
            if ((use_start && first_trav_visit.backward() == graph->get_is_reverse(first_path_handle)) ||
                (!use_start && first_trav_visit.backward() != graph->get_is_reverse(first_path_handle))) {
                // Our path and traversal have consistent orientation.  leave off the end of the start node going forward
                first_path_pos += graph->get_length(first_path_handle);
            }

            size_t length_from_start = 0;
            for (size_t j = 1; j < ref_trav.visit_size() - 1; ++j) {
                length_from_start += graph->get_length(graph->get_handle(ref_trav.visit(j).node_id()));
            }

            if (include_endpoints) {
                first_path_pos -= graph->get_length(first_path_handle);
                length_from_start += graph->get_length(graph->get_handle(ref_trav.visit(ref_trav.visit_size() - 1).node_id()));
            }
            int64_t last_path_pos = length_from_start == 0 ? first_path_pos : first_path_pos + length_from_start - 1;
            auto overlapping_intervals = interval_tree.findOverlapping(first_path_pos, last_path_pos);
            int64_t traversal_interval_length = last_path_pos - first_path_pos + 1;            
            for (auto& interval : overlapping_intervals) {
                if (interval.start <= first_path_pos && interval.stop >= last_path_pos) {
                    int64_t region_interval_length = interval.stop - interval.start + 1;
                    ranked_intervals.insert(make_pair(make_pair(region_interval_length, traversal_interval_length),
                                            make_tuple(interval.value, start_step, end_step, first_path_pos, last_path_pos, !use_start)));
                }
            }
        }
    }

    
    if (!ranked_intervals.empty()) {
        return ranked_intervals.rbegin()->second;
    }
    return make_tuple(nullptr, step_handle_t(), step_handle_t(), -1, -1, false);
}

void visit_contained_snarls(const PathPositionHandleGraph* graph, const vector<Region>& regions, SnarlManager& snarl_manager,
                            bool include_endpoints,
                            function<void(const Snarl*, step_handle_t, step_handle_t, int64_t, int64_t, bool, const Region*)> visit_fn) {

    // make an interval tree of regions for each contig
    unordered_map<string, vector<IntervalTree<int64_t, const Region*>::interval>> region_intervals;
    for (const Region & region : regions) {
        vector<IntervalTree<int64_t, const Region*>::interval>& intervals = region_intervals[region.seq];
        intervals.push_back(IntervalTree<int64_t, const Region*>::interval(region.start, region.end, &region));
    }
    unordered_map<string, IntervalTree<int64_t, const Region*>> contig_to_interval_tree;
    for (auto seq_intervals : region_intervals) {
        IntervalTree<int64_t, const Region*> interval_tree(std::move(seq_intervals.second));
        contig_to_interval_tree[seq_intervals.first] = std::move(interval_tree);
    }
    region_intervals.clear();
    
    // make a path traversal finder for all affected reference paths taking into account
    // subpaths in the graph
    unordered_set<string> path_name_set;
    for (const Region& region : regions) {
        path_name_set.insert(region.seq);
    }
    unordered_set<string> graph_path_name_set;
    graph->for_each_path_handle([&](path_handle_t path_handle) {
            string graph_path_name = graph->get_path_name(path_handle);
            if (path_name_set.count(Paths::strip_subrange(graph_path_name))) {
                graph_path_name_set.insert(graph_path_name);
            }
        });
    vector<string> path_names;
    for (const string& path_name : graph_path_name_set) {
        path_names.push_back(path_name);
    }
    path_name_set.clear();
    graph_path_name_set.clear();
    PathTraversalFinder trav_finder(*graph, path_names);
    
    // Do the top-level snarls, the recurse as needed (framework copied from deconstructor.cpp)
    snarl_manager.for_each_top_level_snarl([&](const Snarl* snarl) {
            vector<const Snarl*> todo(1, snarl);
            vector<const Snarl*> next;
            while (!todo.empty()) {
                for (auto next_snarl : todo) {
                    auto containing_region_info = get_containing_region(graph, trav_finder, next_snarl, contig_to_interval_tree, include_endpoints);
                    if (get<0>(containing_region_info)  != nullptr) {
                        visit_fn(next_snarl, get<1>(containing_region_info), get<2>(containing_region_info), get<3>(containing_region_info),
                                 get<4>(containing_region_info), get<5>(containing_region_info), get<0>(containing_region_info));
                    } else {
                        const vector<const Snarl*>& children = snarl_manager.children_of(next_snarl);
                        next.insert(next.end(), children.begin(), children.end());
                    }
                }
                swap(todo, next);
                next.clear();
            }
        });
}

// note: the fragment is step_count steps from first_step
//       end_offset is one-past the interval
static path_handle_t create_path_fragment(MutablePathMutableHandleGraph* graph, const string& base_name, step_handle_t first_step,
                                          size_t step_count, int64_t start_offset, int64_t end_offset) {
    assert(end_offset > start_offset);
    PathSense sense;
    std::string sample;
    std::string locus;
    size_t haplotype;
    size_t phase_block;
    subrange_t subrange;
    PathMetadata::parse_path_name(base_name, sense, sample, locus, haplotype, phase_block, subrange);
    assert(subrange == PathMetadata::NO_SUBRANGE);
    subrange.first = start_offset;
    subrange.second = end_offset;
    string subpath_name = PathMetadata::create_path_name(sense, sample, locus, haplotype, phase_block, subrange);
#ifdef debug
    cerr << "making fragment " << subpath_name << endl;
#endif
    path_handle_t subpath_handle = graph->create_path_handle(subpath_name);
    step_handle_t step = first_step;
    for (size_t i = 0; i < step_count; ++i, step = graph->get_next_step(step)) {
        graph->append_step(subpath_handle, graph->get_handle_of_step(step));
    }
    return subpath_handle;
}

// write the pieces of one path that the given nodes and edges leave (see delete_nodes_and_chop_paths), and
// return whether it is chopped at all, in which case the caller destroys it. the pieces written are appended
// to fragments, if given. a circular path is chopped as the linear walk from its first step to its last, so its
// pieces are linear; if only its closing edge (last step to first) goes, it is not chopped but stops being circular
static bool chop_path(MutablePathMutableHandleGraph* graph, path_handle_t path_handle,
                      const unordered_set<nid_t>& nodes_to_delete, const unordered_set<edge_t>& edges_to_delete,
                      int64_t min_fragment_len, unordered_map<string, size_t>* fragments_per_path,
                      bool keep_short_at_deleted_nodes, vector<path_handle_t>* fragments = nullptr) {

    string path_name = graph->get_path_name(path_handle);
#ifdef debug
    cerr << "processing path " << path_name << endl;
#endif
    int64_t path_offset = 0;
    subrange_t subrange;
    path_name = Paths::strip_subrange(path_name, &subrange);
    if (subrange != PathMetadata::NO_SUBRANGE) {
        path_offset = subrange.first;
    }
    // a gref path keeps every piece, whether or not a reference prefix names it: its coordinates
    // are worth having on however short a stretch (see find_passengers)
    int64_t path_min_fragment_len = GrefCover::is_gref_derived(path_name) ? 0 : min_fragment_len;

    // counted, as get_next_step never reaches path_end on a circular path
    size_t step_count = graph->get_step_count(path_handle);
    if (step_count == 0) {
        return false;
    }
    int64_t cur_step_offset = path_offset;
    step_handle_t start_step = graph->path_begin(path_handle);
    size_t start_index = 0;
    int64_t start_step_offset = cur_step_offset;
    step_handle_t prev_step;
    bool in_path = !nodes_to_delete.count(graph->get_id(graph->get_handle_of_step(start_step)));
    bool was_chopped = false;
    step_handle_t cur_step = start_step;
    for (size_t i = 0; i < step_count; ++i, cur_step = graph->get_next_step(cur_step)) {
        handle_t cur_handle = graph->get_handle_of_step(cur_step);
        nid_t cur_id = graph->get_id(cur_handle);
        bool step_deleted = nodes_to_delete.count(cur_id);
        bool edge_deleted = false;
        if (in_path && cur_step_offset > start_step_offset) {
            if (!step_deleted) {
                edge_deleted = edges_to_delete.count(graph->edge_handle(graph->get_handle_of_step(prev_step), cur_handle));
            }
            if (step_deleted || edge_deleted) {
                // we hit a deleted node (or edge): make a path fragment for eveything to it
                if ((step_deleted && keep_short_at_deleted_nodes) || cur_step_offset - start_step_offset >= path_min_fragment_len) {
                    path_handle_t fragment = create_path_fragment(graph, path_name, start_step, i - start_index, start_step_offset, cur_step_offset);
                    if (fragments) {
                        fragments->push_back(fragment);
                    }
                    if (fragments_per_path) {
                        ++(*fragments_per_path)[path_name];
                    }
                }
            }
            if (edge_deleted) { // need to handle this case by popping off the path now
                in_path = false;
            }
        }
        if (!in_path && !step_deleted) {
            // we hit the first undeleted node after a run of deleteions, start a new fragment
            start_step_offset = cur_step_offset;
            start_step = cur_step;
            start_index = i;
        }
        in_path = !step_deleted;
        cur_step_offset += graph->get_length(cur_handle);
        prev_step = cur_step;
        was_chopped = was_chopped || step_deleted || edge_deleted;
    }

    if (was_chopped && in_path && cur_step_offset > start_step_offset) {
        // get that last fragment
        if (cur_step_offset - start_step_offset >= path_min_fragment_len) {
            path_handle_t fragment = create_path_fragment(graph, path_name, start_step, step_count - start_index, start_step_offset, cur_step_offset);
            if (fragments) {
                fragments->push_back(fragment);
            }
            if (fragments_per_path) {
                ++(*fragments_per_path)[path_name];
            }
        }
    }
    if (!was_chopped && graph->get_is_circular(path_handle) &&
        edges_to_delete.count(graph->edge_handle(graph->get_handle_of_step(graph->path_back(path_handle)),
                                                 graph->get_handle_of_step(graph->path_begin(path_handle))))) {
        graph->set_circularity(path_handle, false);
    }
    return was_chopped;
}

// note: clip-vg.cpp has a more general version (if ever needed) that can chop nodes on path positions
void delete_nodes_and_chop_paths(MutablePathMutableHandleGraph* graph, const unordered_set<nid_t>& nodes_to_delete,
                                 const unordered_set<edge_t>& edges_to_delete, int64_t min_fragment_len,
                                 unordered_map<string, size_t>* fragments_per_path, bool keep_short_at_deleted_nodes) {
      // chop the paths
    vector<path_handle_t> path_handles;
    graph->for_each_path_handle([&](path_handle_t path_handle) {
            path_handles.push_back(path_handle);
        });
    vector<path_handle_t> paths_to_destroy;
    for (path_handle_t& path_handle : path_handles) {
        if (chop_path(graph, path_handle, nodes_to_delete, edges_to_delete, min_fragment_len, fragments_per_path,
                      keep_short_at_deleted_nodes)) {
            paths_to_destroy.push_back(path_handle);
        }
    }

    // delete the paths
    graph->destroy_paths(paths_to_destroy);

    DeletableHandleGraph* del_graph = dynamic_cast<DeletableHandleGraph*>(graph);
    // delete the edges
    for (edge_t edge : edges_to_delete) {
        del_graph->destroy_edge(edge);
    }
    
    // finally, delete the nodes    
    for (nid_t node_id : nodes_to_delete) {
        handle_t handle = graph->get_handle(node_id);
        assert(graph->steps_of_handle(handle).empty());
        del_graph->destroy_handle(handle);
    }    

}

// determine if a snarl is complex enough to warrant flattening by measuring some very basic stats
static bool snarl_is_complex(PathPositionHandleGraph* graph, const Snarl* snarl,
                             const pair<unordered_set<id_t>, unordered_set<edge_t> >& contents,
                             const pair<unordered_set<id_t>, unordered_set<edge_t> >& contents_shallow,
                             int64_t ref_interval_length, const Region& region, path_handle_t path_handle,
                             size_t min_nodes, size_t min_edges, size_t min_bases,
                             size_t min_nodes_shallow, size_t min_edges_shallow,
                             double min_avg_degree, double min_reflen, double max_reflen_prop, size_t max_reflen,
                             double& out_avg_degree) {
    
    out_avg_degree = -1.;
    
    // if our snarl is to big vs the reference path, we do not process it
    double ref_prop = (double)ref_interval_length / (double)graph->get_path_length(path_handle);

    if (ref_prop > max_reflen_prop || ref_interval_length > max_reflen || ref_interval_length < min_reflen) {
#ifdef debug
        cerr << "skipping snarl " << pb2json(*snarl) << " with interval length " << ref_interval_length
             << " because its ref_prop of " << region.seq << " is " << ref_prop << " which is greater than " << max_reflen_prop
             << " or its ref length " << ref_interval_length << " is greater than " << max_reflen
             << " or its ref length " << ref_interval_length << " is less than " << min_reflen << endl;
#endif
        return false;
    }

    // check the stats
    bool filter_on = min_nodes > 0 || min_edges > 0 || min_bases > 0 ||
        min_nodes_shallow > 0 || min_edges_shallow > 0 || min_avg_degree > 0.;
    filter_on = filter_on || min_reflen > 0 || max_reflen_prop < 1. || max_reflen < numeric_limits<size_t>::max();
    bool complex_nodes = contents.first.size() > min_nodes;
    bool complex_edges = contents.second.size() > min_edges;
    bool complex_bases = false;
    size_t total_bases = 0;
    for (nid_t node_id : contents.first) {
        total_bases += graph->get_length(graph->get_handle(node_id));
        if (total_bases > min_bases) {
            complex_bases =true;
            break;
        }
    }
    bool complex_nodes_shallow = contents_shallow.first.size() > min_nodes_shallow;
    bool complex_edges_shallow = contents_shallow.second.size() > min_edges_shallow;
    size_t total_degree = 0;
    for (id_t node_id : contents.first) {
        handle_t handle = graph->get_handle(node_id);
        total_degree += graph->get_degree(handle, true) + graph->get_degree(handle, false);
    }
    // degree averaged over node sides to be a bit more intuitive, hence 2X in denominator:
    out_avg_degree = (double)total_degree / (2. *(double)contents.first.size());
    bool complex_degree = out_avg_degree > min_avg_degree;        
    
    return !filter_on || (complex_nodes && complex_edges && complex_bases && complex_nodes_shallow &&
                          complex_edges_shallow && complex_degree);
}

static unordered_set<edge_t> get_net_edges(const HandleGraph* graph, SnarlManager& snarl_manager,
                                           const Snarl* snarl, bool recursive) {
    unordered_set<edge_t> net_edges;

    function<void(const Snarl*)> process_snarl = [&](const Snarl* s) {
        const deque<Chain>& chains = snarl_manager.chains_of(s);

        for (const Chain& chain : chains) {
            const Snarl* first_snarl = chain.front().first;
            if (chain.front().second) {
                snarl_manager.flip(first_snarl);
            }
            handle_t snarl_start = graph->get_handle(first_snarl->start().node_id(), first_snarl->start().backward());
            graph->follow_edges(snarl_start, true, [&](handle_t previous) {
                net_edges.insert(graph->edge_handle(previous, snarl_start));
            });
            if (chain.front().second) {
                snarl_manager.flip(first_snarl);
            }

            const Snarl* last_snarl = chain.back().first;
            if (chain.back().second) {
                snarl_manager.flip(last_snarl);
            }
            handle_t snarl_end = graph->get_handle(last_snarl->end().node_id(), last_snarl->end().backward());
            graph->follow_edges(snarl_end, false, [&](handle_t next) {
                net_edges.insert(graph->edge_handle(snarl_end, next));
            });
            if (chain.back().second) {
                snarl_manager.flip(last_snarl);
            }
        }
    };

    vector<const Snarl*> queue = {snarl};
    while (!queue.empty()) {
        const Snarl* cur_snarl = queue.back();
        queue.pop_back();        
        process_snarl(cur_snarl);    
        if (recursive) {
            const vector<const Snarl*>& children = snarl_manager.children_of(cur_snarl);
            for (const Snarl* child : children) {
                queue.push_back(child);
            }
        }
    }
    
    return net_edges;
}


void clip_contained_snarls(MutablePathMutableHandleGraph* graph, PathPositionHandleGraph* pp_graph, const vector<Region>& regions, 
                           SnarlManager& snarl_manager, bool include_endpoints, int64_t min_fragment_len,
                           size_t min_nodes, size_t min_edges, size_t min_bases, size_t min_nodes_shallow, size_t min_edges_shallow,
                           double min_avg_degree, size_t min_reflen, double max_reflen_prop, size_t max_reflen, bool only_net_edges,
                           bool only_top_net_edges, bool out_bed, bool verbose) {

    // find all nodes in the snarl that are not on the reference interval (reference path name from containing interval)
    unordered_set<nid_t> nodes_to_delete;

    // and all the edges
    unordered_set<edge_t> edges_to_delete;

    // just for logging
    unordered_map<string, size_t> clip_counts;

    // for making the whitelist
    unordered_set<string> ref_prefixes;
    for (const Region& region : regions) {
        ref_prefixes.insert(region.seq);
    }
    
    visit_contained_snarls(pp_graph, regions, snarl_manager, include_endpoints, [&](const Snarl* snarl, step_handle_t start_step, step_handle_t end_step,
                                                                                    int64_t start_pos, int64_t end_pos,
                                                                                    bool steps_reversed, const Region* containing_region) {

#ifdef debug
            cerr << "Clipping snarl " << pb2json(*snarl) << " because it lies in region "
                 << containing_region->seq << ":" << containing_region->start << "-" << containing_region->end << endl;
            cerr << "Passed in steps are " << pp_graph->get_id(pp_graph->get_handle_of_step(start_step)) << ":" << pp_graph->get_is_reverse(pp_graph->get_handle_of_step(start_step)) << " - "
                 << pp_graph->get_id(pp_graph->get_handle_of_step(end_step)) << ":" << pp_graph->get_is_reverse(pp_graph->get_handle_of_step(end_step)) << endl;
#endif

            unordered_set<nid_t> whitelist;
            if (steps_reversed) {
                step_handle_t past_end_step = pp_graph->get_previous_step(end_step);            
                for (step_handle_t step = start_step ; step != past_end_step; step = graph->get_previous_step(step)) {
                    whitelist.insert(pp_graph->get_id(pp_graph->get_handle_of_step(step)));
                }
            } else {
                step_handle_t past_end_step = pp_graph->get_next_step(end_step);            
                for (step_handle_t step = start_step ; step != past_end_step; step = graph->get_next_step(step)) {
                    whitelist.insert(pp_graph->get_id(pp_graph->get_handle_of_step(step)));
                }
            }

            edge_t deletion_edge = graph->edge_handle(graph->get_handle(snarl->start().node_id(), snarl->start().backward()),
                                                      graph->get_handle(snarl->end().node_id(), snarl->end().backward()));
            bool deletion_on_whitelist = false;
            // check if the snarl-spanning deletion edge is on a reference path.  if it is, we whitelist it, otherwise it
            // goes.  this gets treated separately as it would not otherwise get deleted by erasing every node in the snarl contents
            if (graph->has_edge(deletion_edge)) {
                graph->for_each_step_on_handle(graph->get_handle(snarl->start().node_id(), snarl->start().backward()), [&](step_handle_t step_handle) {
                    string path_name = graph->get_path_name(graph->get_path_handle_of_step(step_handle));
                    for (const string& ref_prefix : ref_prefixes) {
                        if (path_name.compare(0, ref_prefix.length(), ref_prefix) == 0) {
                            step_handle_t next_step = graph->get_next_step(step_handle);
                            if (next_step != graph->path_end(graph->get_path_handle_of_step(step_handle)) &&
                                graph->edge_handle(graph->get_handle_of_step(step_handle), graph->get_handle_of_step(next_step)) == deletion_edge) {
                                deletion_on_whitelist = true;
                                return false;
                            }
                            step_handle_t prev_step = graph->get_previous_step(step_handle);
                            if (prev_step != graph->path_front_end(graph->get_path_handle_of_step(step_handle)) &&
                                graph->edge_handle(graph->get_handle_of_step(prev_step), graph->get_handle_of_step(step_handle)) == deletion_edge) {
                                deletion_on_whitelist = true;
                                return false;
                            }
                        }
                    }
                    return true;
                });
            }
            
            size_t ref_interval_length = 0;
            for (nid_t node_id : whitelist) {
                // don't count snarl ends here. todo: should this be an option?
                if (node_id != snarl->start().node_id() && node_id != snarl->end().node_id()) {
                    ref_interval_length += pp_graph->get_length(pp_graph->get_handle(node_id));
                }
            }
            path_handle_t path_handle = pp_graph->get_path_handle_of_step(start_step);
            pair<unordered_set<id_t>, unordered_set<edge_t> > contents = snarl_manager.deep_contents(snarl, *pp_graph, false);
            pair<unordered_set<id_t>, unordered_set<edge_t> > contents_shallow = snarl_manager.shallow_contents(snarl, *pp_graph, false);
            // add other reference paths to the whitelist to make sure they don't get cut
            if (!ref_prefixes.empty()) {
                for (const id_t& node_id : contents.first) {
                    if (!whitelist.count(node_id)) {
                        graph->for_each_step_on_handle(graph->get_handle(node_id), [&](step_handle_t step_handle) {
                            string path_name = graph->get_path_name(graph->get_path_handle_of_step(step_handle));
                            for (const string& ref_prefix : ref_prefixes) {
                                if (path_name.compare(0, ref_prefix.length(), ref_prefix) == 0) {
                                    whitelist.insert(node_id);
                                    return false;
                                }
                            }
                            return true;
                        });
                    }
                }
            }
            
            double avg_degree = -1;
            if (snarl_is_complex(pp_graph, snarl, contents, contents_shallow, ref_interval_length, *containing_region, path_handle, min_nodes, min_edges, min_bases,
                                 min_nodes_shallow, min_edges_shallow, min_avg_degree, min_reflen, max_reflen_prop, max_reflen, avg_degree)) {
                if (out_bed) {
                    string snarl_name = (snarl->start().backward() ? "<" : ">") + std::to_string(snarl->start().node_id()) +
                        (snarl->end().backward() ? "<" : ">") + std::to_string(snarl->end().node_id());
                    cout << containing_region->seq << "\t" << start_pos << "\t" << (end_pos + 1) << "\t" << snarl_name << "\t"
                         << contents.first.size() << "\t" << contents.second.size() << "\t"
                         << contents_shallow.first.size() << "\t" << contents_shallow.second.size() << "\t"
                         << avg_degree << "\n";
                } else if (only_net_edges) {
                    unordered_set<edge_t> net_edges = get_net_edges(pp_graph, snarl_manager, snarl, !only_top_net_edges);
                    for (const edge_t& edge : net_edges) {
                        edges_to_delete.insert(edge);
                        assert(pp_graph->has_edge(edge));
                    }
                } else {
                    for (id_t node_id : contents.first) {
                        if (!whitelist.count(node_id)) {
                            nodes_to_delete.insert(node_id);
                            ++clip_counts[containing_region->seq];
                        }
                    }
                    // since we're deleting all alt alleles, the only edge that could be left is a snarl-spanning deletion
                    if (!deletion_on_whitelist && graph->has_edge(deletion_edge)) {
                        edges_to_delete.insert(deletion_edge);
                    }
                }
            }
#ifdef debug
            cerr << "snarl was not deemed complex enough to clip" << endl;
#endif
        });

    if (verbose && !out_bed) {
        if (clip_counts.size() > 1) {
            for (const auto& kv : clip_counts) {
                cerr << "[vg-clip]: Removing " << kv.second << " nodes due to intervals on path " << kv.first << endl;
            }
        }
        cerr << "[vg-clip]: Removing total of " << nodes_to_delete.size() << " nodes and " << edges_to_delete.size() << " snarl-spanning edges from snarls in regions" << endl;
        clip_counts.clear();
    }
    
    // cut out the nodes and chop up paths
    if (!out_bed) {        
        delete_nodes_and_chop_paths(graph, nodes_to_delete, edges_to_delete, min_fragment_len, verbose ? &clip_counts : nullptr);
        if (verbose) {
            for (const auto& kv : clip_counts) {
                cerr << "[vg-clip]: Creating " << kv.second << " fragments from path " << kv.first << endl;
            }
            clip_counts.clear();
        }
    }
}

struct BBEdgeHash {
    uint64_t operator()(const edge_t& edge, uint64_t seed = 0xAAAAAAAA55555555ULL) const {
        uint64_t hsh1 = boomphf::SingleHashFunctor<int64_t>()(as_integer(edge.first), seed);
        uint64_t hsh2 = boomphf::SingleHashFunctor<int64_t>()(as_integer(edge.second), seed);
        // Boost combine for hash values
        return hsh1 ^ (hsh2 + 0x9e3779b9 + (hsh1<<6) + (hsh1>>2));
    }
};

void clip_low_depth_nodes_and_edges_generic(MutablePathMutableHandleGraph* graph,
                                            function<void(function<void(handle_t, const Region*)>)> iterate_handles,
                                            function<void(function<void(edge_t, const Region*)>)> iterate_edges,                                            
                                            int64_t min_depth, const vector<string>& ref_prefixes,
                                            int64_t min_fragment_len, bool verbose) {

    // find all nodes in the snarl that are not on the reference interval (reference path name from containing interval)
    unordered_set<nid_t> to_delete;

    // just for logging
    unordered_map<string, size_t> clip_counts;

    function<bool(const string&)> check_prefixes = [&ref_prefixes] (const string& path_name) {
        for (const string& ref_prefix : ref_prefixes) {
            if (path_name.compare(0, ref_prefix.length(), ref_prefix) == 0) {
                return true;
            }
        }
        return false;
    };

    // they add nothing to the depth of a node or an edge
    unordered_set<path_handle_t> passengers = find_passengers(graph, ref_prefixes);
    if (verbose && !passengers.empty()) {
        cerr << "[vg-clip]: Not counting " << passengers.size() << " graph reference paths toward path coverage" << endl;
    }

    function<void(handle_t, const Region*)> visit_handle = [&](handle_t handle, const Region* region) {
        bool on_ref = false;
        size_t depth = 0;
        graph->for_each_step_on_handle(handle, [&](step_handle_t step_handle) {
                if (!passengers.empty() && passengers.count(graph->get_path_handle_of_step(step_handle))) {
                    // (a path a region names is no passenger: the region names are the reference
                    // prefixes here)
                    return true;
                }
                ++depth;
                if (depth > min_depth || on_ref) {
                    return false;
                }
                if (!ref_prefixes.empty() || region) {
                    // if we have a region, do exact comparison to it.
                    // otherwise, do a prefix check against ref_prefix
                    string path_name = graph->get_path_name(graph->get_path_handle_of_step(step_handle));
                    if ((region && region->seq == path_name) || (!region && check_prefixes(path_name))) {
                        on_ref = true;
                        return false;
                    }
                }
                return true;
            });
        if (!on_ref && depth < min_depth) {
            to_delete.insert(graph->get_id(handle));
        }
    };

    iterate_handles(visit_handle);
    
    if (verbose) {
        cerr << "[vg-clip]: Removing " << to_delete.size() << " nodes with path coverage less than " << min_depth << endl;
    }

    // now do the edges
    vector<edge_t> edges;
    graph->for_each_edge([&](edge_t edge) {
            edges.push_back(edge);
        });
    size_t edge_count = edges.size();
    boomphf::mphf<edge_t, BBEdgeHash> edge_hash(edge_count, edges, get_thread_count(), 2.0, false, false);
    edges.clear();
    bdsg::PackedVector<> edge_depths;
    edge_depths.resize(edge_count + 1);
    
    graph->for_each_path_handle([&](path_handle_t path_handle) {
            if (passengers.count(path_handle)) {
                return;
            }
            bool is_ref_path = check_prefixes(graph->get_path_name(path_handle));
            handle_t prev_handle;
            bool first = true;
            graph->for_each_step_in_path(path_handle, [&](step_handle_t step_handle) {
                    handle_t handle = graph->get_handle_of_step(step_handle);
                    if (!first) {
                        edge_t edge = graph->edge_handle(prev_handle, handle);
                        size_t edge_rank = edge_hash.lookup(edge);
                        int64_t edge_depth = edge_depths.get(edge_rank);
                        if (edge_depth < min_depth) {
                            if (is_ref_path) {
                                // we never want to remove and edge on a reference path,
                                // so automatically bump such edges past the threshold
                                edge_depths.set(edge_rank, min_depth);
                            } else {
                                edge_depths.set(edge_rank, edge_depth + 1);
                            }
                        }
                    } else {
                        first = false;
                    }
                    prev_handle = handle;
                });
        });

    unordered_set<edge_t> edges_to_delete;
    function<void(edge_t, const Region*)> visit_edge = [&](edge_t edge, const Region* region) {
        size_t edge_rank = edge_hash.lookup(edge);
        if (edge_depths.get(edge_rank) < min_depth) {
            edges_to_delete.insert(edge);
        }
    };

    iterate_edges(visit_edge);

    if (verbose) {
        cerr << "[vg-clip]: Removing " << edges_to_delete.size() << " edges with path coverage less than " << min_depth << endl;
    }

    // cut out the nodes and chop up paths
    delete_nodes_and_chop_paths(graph, to_delete, edges_to_delete, min_fragment_len, verbose ? &clip_counts : nullptr);
        
    if (verbose) {
        for (const auto& kv : clip_counts) {
            cerr << "[vg-clip]: Creating " << kv.second << " fragments from path " << kv.first << endl;
        }
        clip_counts.clear();
    }

    // use the reference path prefix (if given) to clip out components that aren't anchored to it
    // (this would take care of above filter, but we leave that one as it's not dependent on path name)
    if (!ref_prefixes.empty()) {
        size_t removed_node_count = 0;
        size_t removed_component_count = 0;
        vector<unordered_set<nid_t>> components = handlealgs::weakly_connected_components(graph);
        for (auto& component : components) {
            bool ref_anchored = false;
            for (auto ni = component.begin(); !ref_anchored && ni != component.end(); ++ni) {
                vector<step_handle_t> steps = graph->steps_of_handle(graph->get_handle(*ni));
                for (size_t si = 0; !ref_anchored && si < steps.size(); ++si) {
                    string step_path_name = graph->get_path_name(graph->get_path_handle_of_step(steps[si]));
                    if (check_prefixes(step_path_name)) {
                        ref_anchored = true;
                    }
                }
            }
            if (!ref_anchored) {
                ++removed_component_count;
                for (auto node_id : component) {
                    handle_t node_handle = graph->get_handle(node_id);
                    dynamic_cast<DeletableHandleGraph*>(graph)->destroy_handle(node_handle);
                    ++removed_node_count;
                }
            }
        }
        if (verbose) {
            cerr << "[vg-clip]: Removing " << removed_node_count << " nodes in " << removed_component_count << " disconnected components" << endl;
        }
    }
}

void clip_low_depth_nodes_and_edges(MutablePathMutableHandleGraph* graph, int64_t min_depth, const vector<string>& ref_prefixes,
                          int64_t min_fragment_len, bool verbose) {
    
    function<void(function<void(handle_t, const Region*)>)> iterate_handles = [&] (function<void(handle_t, const Region*)> visit_handle) {
        graph->for_each_handle([&](handle_t handle) {
                visit_handle(handle, nullptr);
            });        
    };

    function<void(function<void(edge_t, const Region*)>)> iterate_edges = [&] (function<void(edge_t, const Region*)> visit_edge) {
        graph->for_each_edge([&](edge_t edge) {
                visit_edge(edge, nullptr);
            });        
    };

    clip_low_depth_nodes_and_edges_generic(graph, iterate_handles, iterate_edges, min_depth, ref_prefixes, min_fragment_len, verbose);
}

void clip_contained_low_depth_nodes_and_edges(MutablePathMutableHandleGraph* graph, PathPositionHandleGraph* pp_graph, const vector<Region>& regions,
                                              SnarlManager& snarl_manager, bool include_endpoints, int64_t min_depth, int64_t min_fragment_len,
                                              size_t min_nodes, size_t min_edges, size_t min_bases, size_t min_nodes_shallow, size_t min_edges_shallow,
                                              double min_avg_degree, size_t min_reflen, double max_reflen_prop, size_t max_reflen, bool only_net_edges,
                                              bool only_top_net_edges, bool out_bed, bool verbose) {

    vector<pair<Region, pair<vector<handle_t>, vector<edge_t>>>> to_visit;

    visit_contained_snarls(pp_graph, regions, snarl_manager, include_endpoints, [&](const Snarl* snarl, step_handle_t start_step, step_handle_t end_step,
                                                                                        int64_t start_pos, int64_t end_pos,
                                                                                        bool steps_reversed, const Region* containing_region) {
        unordered_set<nid_t> whitelist;
        if (steps_reversed) {
            step_handle_t past_end_step = pp_graph->get_previous_step(end_step);            
            for (step_handle_t step = start_step ; step != past_end_step; step = graph->get_previous_step(step)) {
                whitelist.insert(pp_graph->get_id(pp_graph->get_handle_of_step(step)));
            }
        } else {
            step_handle_t past_end_step = pp_graph->get_next_step(end_step);            
            for (step_handle_t step = start_step ; step != past_end_step; step = graph->get_next_step(step)) {
                whitelist.insert(pp_graph->get_id(pp_graph->get_handle_of_step(step)));
            }
        }
        size_t ref_interval_length = 0;
        for (nid_t node_id : whitelist) {
            // don't count snarl ends here. todo: should this be an option?
            if (node_id != snarl->start().node_id() && node_id != snarl->end().node_id()) {
                ref_interval_length += pp_graph->get_length(pp_graph->get_handle(node_id));
            }
        }
        path_handle_t path_handle = pp_graph->get_path_handle_of_step(start_step);
        pair<unordered_set<id_t>, unordered_set<edge_t> > contents = snarl_manager.deep_contents(snarl, *pp_graph, false);
        pair<unordered_set<id_t>, unordered_set<edge_t> > contents_shallow = snarl_manager.shallow_contents(snarl, *pp_graph, false);
        double avg_degree = -1;

        if (snarl_is_complex(pp_graph, snarl, contents, contents_shallow, ref_interval_length, *containing_region, path_handle, min_nodes, min_edges, min_bases, 
                             min_nodes_shallow, min_edges_shallow, min_avg_degree, min_reflen, max_reflen_prop, max_reflen, avg_degree)) {
            pair<Region, pair<vector<handle_t>, vector<edge_t>>> region_contents;
            if (containing_region) {
                region_contents.first = *containing_region;
            }            
            if (only_net_edges) {
                unordered_set<edge_t> net_edges = get_net_edges(pp_graph, snarl_manager, snarl, !only_top_net_edges);
                for (const edge_t& edge : net_edges) {
                    region_contents.second.second.push_back(edge);
                    assert(pp_graph->has_edge(edge));
                }
            } else {
                for (id_t node_id : contents.first) {
                    region_contents.second.first.push_back(graph->get_handle(node_id));
                }
                for (const edge_t& edge : contents.second) {
                    region_contents.second.second.push_back(edge);
                }
            }
            to_visit.push_back(region_contents);
        }
    });

    function<void(function<void(handle_t, const Region*)>)> iterate_handles = [&] (function<void(handle_t, const Region*)> visit_handle) {
        for (const auto& region_contents : to_visit) {
            for (const handle_t& handle : region_contents.second.first) {
                visit_handle(handle, &region_contents.first);
            }
        }
    };
    function<void(function<void(edge_t, const Region*)>)> iterate_edges = [&] (function<void(edge_t, const Region*)> visit_edge) {
        for (const auto& region_contents : to_visit) {
            for (const edge_t& edge : region_contents.second.second) {
                visit_edge(edge, &region_contents.first);
            }
        }
    };
    // the edge depths are computed globally, without looking at regions.  as such, they need some notion of reference paths
    // so we shimmy a set in from the regions
    set<string> ref_path_set;
    for (const Region& region : regions) {
        ref_path_set.insert(region.seq);
    }
    vector<string> ref_paths_from_regions(ref_path_set.begin(), ref_path_set.end());

    clip_low_depth_nodes_and_edges_generic(graph, iterate_handles, iterate_edges, min_depth, ref_paths_from_regions, min_fragment_len, verbose);
    
}

// order edges by node ids, so that ties don't depend on hashing, threads or graph implementation
static tuple<nid_t, bool, nid_t, bool> edge_key(const HandleGraph* graph, const edge_t& edge) {
    return make_tuple(graph->get_id(edge.first), graph->get_is_reverse(edge.first),
                      graph->get_id(edge.second), graph->get_is_reverse(edge.second));
}

// the path steps that cross an edge, not counting passengers (see find_passengers)
static int64_t edge_depth(PathHandleGraph* graph, edge_t edge, int64_t max_val,
                          const unordered_set<path_handle_t>& passengers) {
    // make absolutely sure it's canonical
    edge = graph->edge_handle(edge.first, edge.second);
    int64_t depth = 0;
    graph->for_each_step_on_handle(edge.first, [&](step_handle_t step) {
        path_handle_t path_handle = graph->get_path_handle_of_step(step);
        if (passengers.count(path_handle)) {
            return true;
        }
        step_handle_t prev = graph->get_previous_step(step);
        if (prev != graph->path_front_end(path_handle) &&
            graph->edge_handle(graph->get_handle_of_step(prev), graph->get_handle_of_step(step)) == edge) {
            ++depth;
        } else {
            step_handle_t next = graph->get_next_step(step);
            if (next != graph->path_end(path_handle) &&
                graph->edge_handle(graph->get_handle_of_step(step), graph->get_handle_of_step(next)) == edge) {
                ++depth;
            }
        }
        return depth < max_val;
    });
    return depth;
}

//--------------------------------------------------------------------------------------------------------------------
// long joins (vg clip -D)
//
// A join is two consecutive anchored steps of a non-reference path whose reference places are at least min_span
// apart, or on two reference contigs. Anchors are the steps on reference nodes, placed at their reference position,
// and (with projection) the steps on non-reference nodes that other haplotypes carry at one place: a path running
// through sequence that most haplotypes carry somewhere else then has a join into that stretch and one out of it.
// Each join gets its support (haplotypes with a join between the same two places), N evidence at the junction,
// exposure (how much of its reference interval no well-supported join spans), the edge the rule cuts, and the edge
// between its anchors that the fewest paths without a join there use. Rules choose the joins to cut. Cutting
// removes the edge and splits every path that uses it. Since that can expose more joins, it repeats until nothing
// is chosen. Edges a reference path walks are never cut. The definitions are those of the longjoin.py prototype
// (joins, select and cut).

namespace {

// a global reference coordinate: contig index * JOIN_STRIDE + position, so one int64 orders and separates contigs.
// positions stay below JOIN_STRIDE / 2, and contig indexes below MAX_JOIN_CONTIGS, so that the sum of two
// coordinates (for a midpoint) fits too
constexpr int64_t JOIN_STRIDE = int64_t(1) << 40;
constexpr int64_t MAX_JOIN_CONTIGS = int64_t(1) << 21;

// a step as one integer: node id * 2 + is_reverse
inline uint64_t pack_step(nid_t id, bool is_reverse) {
    return (uint64_t(id) << 1) | uint64_t(is_reverse);
}

// an edge between two packed steps, as the same key in both orientations
struct JoinEdge {
    uint64_t from;
    uint64_t to;
    bool operator<(const JoinEdge& other) const {
        return from != other.from ? from < other.from : to < other.to;
    }
    bool operator==(const JoinEdge& other) const {
        return from == other.from && to == other.to;
    }
};

inline JoinEdge join_edge(uint64_t from, uint64_t to) {
    JoinEdge edge{from, to};
    JoinEdge flipped{to ^ 1, from ^ 1};
    return flipped < edge ? flipped : edge;
}

enum class JoinPathKind : uint8_t {
    reference,  // selected with -P: places nodes, never cut
    other,      // has joins and says where non-reference nodes are
    minigraph,  // _MINIGRAPH_: no joins and no say in places, but it uses edges and is split like any other
    passenger   // a gref path not selected with -P: split, but it counts for nothing (see find_passengers)
};

struct JoinPath {
    path_handle_t handle;
    string name;
    string base;          // the name without its subrange
    subrange_t subrange;
    int64_t start = 0;    // contig coordinate of the path's first base
    JoinPathKind kind = JoinPathKind::other;
    int32_t hap = -1;     // index of its sample#haplotype, for other paths
    bool alive = true;
    bool protect = false; // matches --protect-prefix and is not a reference path: never split
};

struct LongJoin {
    size_t path;               // index into the path table
    int64_t step_a;            // the two anchors' step indexes
    int64_t step_b;
    int64_t path_len;
    int64_t path_off;          // contig coordinate of the end of anchor a
    int64_t ctg_a, ctg_b;
    int64_t pos_a, pos_b;
    int64_t between_bp;
    int64_t n_bases, n_run;
    int64_t cut_step;          // the step the rule's edge enters
    char cut_rule;             // 'g'ap, 's'ingle or 'e'nter_b
    bool refused = false;      // the rule's edge is on a reference path
    bool cut_protected = false;   // the rule's edge is walked by a protected path ...
    bool all_protected = false;   // ... and so is every other edge between the anchors
    bool proj_a = false, proj_b = false;
    int64_t place_haps_a = 0, place_haps_b = 0, own_haps_a = 0, own_haps_b = 0;
    vector<uint64_t> steps;    // packed steps step_a .. step_b
    // annotation
    int64_t support = 0;
    int64_t exposure = -1;     // -1: between contigs
    int64_t cut_paths = 0, cut_collateral = 0;
    int64_t alt_step = 0, alt_paths = 0, alt_collateral = 0;
};

// what select does with a join
struct JoinChoice {
    const char* reason = ".";  // gap, support or both: the rules it passes
    bool alt = false;          // cut at the alternative edge
    // chosen, or why a join that passes a rule is not: protected_path (it is on one), refused_ref_edge (its one
    // edge is on a reference path), refused_protected_edge (a protected path walks every edge it could be cut at),
    // max_collateral or max_paths (-d)
    const char* status = ".";
};

// a local visit of a non-reference node, with its flank: the reference interval from the path's previous to its
// next reference step
struct JoinVisit {
    uint32_t node;
    int32_t hap;
    int64_t lo;
    int64_t hi;
};

template<typename T>
inline void atomic_min_to(T& target, T value) {
    std::atomic_ref<T> ref(target);
    T seen = ref.load(std::memory_order_relaxed);
    while (value < seen && !ref.compare_exchange_weak(seen, value, std::memory_order_relaxed)) {}
}

template<typename T>
inline void atomic_max_to(T& target, T value) {
    std::atomic_ref<T> ref(target);
    T seen = ref.load(std::memory_order_relaxed);
    while (value > seen && !ref.compare_exchange_weak(seen, value, std::memory_order_relaxed)) {}
}

class LongJoinClipper {
public:
    LongJoinClipper(MutablePathMutableHandleGraph* graph, const LongJoinOptions& options,
                    const vector<string>& ref_prefixes, int64_t min_fragment_len, bool verbose) :
        graph(graph), opts(options), ref_prefixes(ref_prefixes), min_fragment_len(min_fragment_len),
        verbose(verbose) {
    }

    void run();

private:
    MutablePathMutableHandleGraph* graph;
    const LongJoinOptions& opts;
    const vector<string>& ref_prefixes;
    int64_t min_fragment_len;
    bool verbose;
    // the selection rules' spans, with the -D value filled in
    int64_t span = 0;
    int64_t gap_span = 0;

    // paths, with what each path's name sorts by
    vector<JoinPath> paths;
    unordered_map<int64_t, size_t> path_index;   // as_integer(handle) -> index into paths
    vector<string> hap_names;
    vector<string> contigs;
    // how many paths are protected (see JoinPath::protect); with none, nothing protection does runs
    size_t protected_paths = 0;

    // nodes, indexed by id - min_id
    nid_t min_id = 0;
    size_t node_count = 0;
    vector<uint32_t> node_len;
    vector<int64_t> ref_pos;     // global coordinate of the start of the node's first reference visit, or -1
    // nodes on two or more reference contigs (-P selecting alt contigs, two haplotypes or two samples): every
    // place of each, its first visit on each contig, as (node, global coordinate) sorted by node and contig, and
    // a flag per node. both stay empty when no node is on two contigs, and then nothing depends on them
    vector<pair<uint32_t, int64_t>> multi_places;
    vector<uint8_t> multi_ref;
    vector<int32_t> n_index;     // index into n_info, or -1 if the node has no N
    struct NInfo {
        int64_t count;
        int64_t lead;
        int64_t trail;
        int64_t longest;
    };
    vector<NInfo> n_info;

    // places of the non-reference nodes (with projection)
    vector<int64_t> place_lo;    // the place, in global coordinates (-1: none)
    vector<int64_t> place_hi;
    vector<int32_t> place_haps;  // haplotypes backing it
    vector<uint64_t> members;    // sorted node * hap count + hap, for the places with exactly min_place_haps haplotypes
    struct Cluster {
        uint32_t node;
        int32_t haps;
        int64_t lo;
        int64_t hi;
    };
    vector<Cluster> clusters;    // every place of the nodes that had to be clustered, by node and start

    // the joins of each path
    vector<vector<LongJoin>> path_joins;

    void index_nodes();
    void index_paths();
    size_t add_path(path_handle_t handle, JoinPathKind kind, int32_t hap);
    bool path_order(size_t a, size_t b) const;
    void index_reference();

    // the steps of a path as node indexes (and orientations, if rev is given)
    void read_walk(path_handle_t path, vector<uint32_t>& walk, vector<uint8_t>* rev) const;
    template<typename F>
    void for_each_local_visit(const vector<uint32_t>& walk, const vector<uint8_t>* mask, const F& visit) const;
    template<typename F>
    void for_each_traversal(const JoinEdge& edge, bool closing, const F& visit) const;
    uint64_t step_key(const step_handle_t& step) const;

    bool is_multi(uint32_t node) const {
        return !multi_ref.empty() && multi_ref[node];
    }
    bool shared_contig(uint32_t a, bool a_ref, uint32_t b, bool b_ref, int64_t& alo, int64_t& ahi, int64_t& blo,
                       int64_t& bhi) const;
    void flank(int64_t before, int64_t after, int64_t& lo, int64_t& hi) const;

    void compute_places(const vector<size_t>& scan, const vector<uint8_t>* mask);
    bool placed(uint32_t node, int32_t hap) const;
    int64_t own_haps(uint32_t node, int64_t lo, int64_t hi) const;
    bool is_reference_edge(uint64_t from, uint64_t to) const;
    void find_joins(size_t p, vector<LongJoin>& out) const;
    void compute_support(const vector<LongJoin*>& rows) const;
    void compute_exposure(const vector<LongJoin*>& rows) const;
    void compute_edge_use(const vector<LongJoin*>& rows) const;
    vector<JoinChoice> select(const vector<LongJoin*>& rows) const;
    void write_header(ostream& out) const;
    void write_rows(ostream& out, int64_t round, const vector<LongJoin*>& rows, const vector<JoinChoice>& choices) const;
    void cut(const vector<JoinEdge>& edges, vector<size_t>& dirty, vector<uint8_t>& changed, size_t& split,
             size_t& pieces);
};

void LongJoinClipper::index_nodes() {
    min_id = graph->min_node_id();
    nid_t max_id = graph->max_node_id();
    if (max_id - min_id >= (nid_t)numeric_limits<uint32_t>::max()) {
        logging::error("vg clip") << "-D needs node ids that span less than 2^32, not " << min_id << " to "
                                  << max_id << " (vg ids can compact them)" << endl;
    }
    node_count = max_id - min_id + 1;
    node_len.assign(node_count, 0);
    n_index.assign(node_count, -1);
    vector<vector<pair<uint32_t, NInfo>>> found(get_thread_count());
    graph->for_each_handle([&](const handle_t& handle) {
            size_t u = graph->get_id(handle) - min_id;
            string seq = graph->get_sequence(handle);
            node_len[u] = seq.size();
            // N bases, the leading and trailing runs and the longest one
            NInfo info{0, 0, 0, 0};
            int64_t run = 0;
            for (size_t i = 0; i < seq.size(); ++i) {
                if (seq[i] == 'N' || seq[i] == 'n') {
                    ++info.count;
                    ++run;
                    info.longest = max(info.longest, run);
                    if (run == (int64_t)i + 1) {
                        info.lead = run;
                    }
                } else {
                    run = 0;
                }
            }
            info.trail = run;
            if (info.count) {
                found[omp_get_thread_num()].emplace_back(u, info);
            }
        }, true);
    vector<pair<uint32_t, NInfo>> all;
    for (auto& f : found) {
        all.insert(all.end(), f.begin(), f.end());
    }
    sort(all.begin(), all.end(), [](const pair<uint32_t, NInfo>& a, const pair<uint32_t, NInfo>& b) {
            return a.first < b.first;
        });
    for (auto& x : all) {
        n_index[x.first] = n_info.size();
        n_info.push_back(x.second);
    }
}

bool LongJoinClipper::path_order(size_t a, size_t b) const {
    // as vg writes GFA: by name without the subrange, then by subrange
    if (paths[a].base != paths[b].base) {
        return paths[a].base < paths[b].base;
    }
    return paths[a].subrange < paths[b].subrange;
}

size_t LongJoinClipper::add_path(path_handle_t handle, JoinPathKind kind, int32_t hap) {
    JoinPath path;
    path.handle = handle;
    path.name = graph->get_path_name(handle);
    path.base = Paths::strip_subrange(path.name, &path.subrange);
    path.start = path.subrange != PathMetadata::NO_SUBRANGE ? path.subrange.first : 0;
    path.kind = kind;
    path.hap = hap;
    path_index[as_integer(handle)] = paths.size();
    paths.push_back(std::move(path));
    return paths.size() - 1;
}

void LongJoinClipper::index_paths() {
    vector<path_handle_t> handles;
    graph->for_each_path_handle([&](const path_handle_t& handle) {
            handles.push_back(handle);
        });
    for (path_handle_t handle : handles) {
        add_path(handle, JoinPathKind::other, -1);
    }
    vector<size_t> order(paths.size());
    for (size_t i = 0; i < order.size(); ++i) {
        order[i] = i;
    }
    sort(order.begin(), order.end(), [&](size_t a, size_t b) { return path_order(a, b); });
    // reference, gref passenger, minigraph or other; an other path's haplotype is its sample#haplotype
    unordered_map<string, int32_t> hap_ids;
    for (size_t p : order) {
        JoinPath& path = paths[p];
        bool is_ref = false;
        for (const string& prefix : ref_prefixes) {
            if (path.name.compare(0, prefix.length(), prefix) == 0) {
                is_ref = true;
                break;
            }
        }
        string sample = graph->get_sample_name(path.handle);
        if (!is_ref) {
            // a path that -P selects is a reference, whatever --protect-prefix says
            for (const string& prefix : opts.protect_prefixes) {
                if (path.name.compare(0, prefix.length(), prefix) == 0) {
                    path.protect = true;
                    ++protected_paths;
                    break;
                }
            }
        }
        if (is_ref) {
            path.kind = JoinPathKind::reference;
        } else if (GrefCover::is_gref_derived(path.name)) {
            path.kind = JoinPathKind::passenger;
        } else if ((sample != PathMetadata::NO_SAMPLE_NAME ? sample : path.name).find("_MINIGRAPH_") != string::npos) {
            path.kind = JoinPathKind::minigraph;
        } else {
            path.kind = JoinPathKind::other;
            string hap_name = path.base;
            if (sample != PathMetadata::NO_SAMPLE_NAME) {
                size_t haplotype = graph->get_haplotype(path.handle);
                hap_name = haplotype != PathMetadata::NO_HAPLOTYPE ? sample + "#" + to_string(haplotype) : sample;
            }
            auto it = hap_ids.find(hap_name);
            if (it == hap_ids.end()) {
                it = hap_ids.emplace(hap_name, hap_names.size()).first;
                hap_names.push_back(hap_name);
            }
            path.hap = it->second;
        }
    }
}

void LongJoinClipper::index_reference() {
    vector<size_t> refs;
    for (size_t p = 0; p < paths.size(); ++p) {
        if (paths[p].kind == JoinPathKind::reference) {
            refs.push_back(p);
        }
    }
    sort(refs.begin(), refs.end(), [&](size_t a, size_t b) { return path_order(a, b); });
    // a node on a reference path is placed at its start on its first visit, in path order. the paths of one
    // contig (its name without the subrange) come together in that order, so contig indexes only grow
    ref_pos.assign(node_count, -1);
    unordered_map<string, int64_t> contig_index;
    vector<pair<uint32_t, int64_t>> elsewhere;   // visits on a contig other than the node's first
    for (size_t p : refs) {
        if (graph->get_step_count(paths[p].handle) == 0) {
            continue;
        }
        auto it = contig_index.find(paths[p].base);
        if (it == contig_index.end()) {
            if (contigs.size() >= MAX_JOIN_CONTIGS) {
                logging::error("vg clip") << "-D handles at most " << MAX_JOIN_CONTIGS
                                          << " reference contigs, and -P selects more" << endl;
            }
            it = contig_index.emplace(paths[p].base, contigs.size()).first;
            contigs.push_back(paths[p].base);
        }
        int64_t contig = it->second;
        int64_t base = contig * JOIN_STRIDE;
        int64_t pos = paths[p].start;
        graph->for_each_step_in_path(paths[p].handle, [&](const step_handle_t& step) {
                handle_t handle = graph->get_handle_of_step(step);
                size_t u = graph->get_id(handle) - min_id;
                if (ref_pos[u] < 0) {
                    ref_pos[u] = base + pos;
                } else if (ref_pos[u] / JOIN_STRIDE != contig) {
                    elsewhere.emplace_back(u, base + pos);
                }
                pos += node_len[u];
            });
        if (pos >= JOIN_STRIDE / 2) {
            logging::error("vg clip") << "reference path " << paths[p].name << " ends at " << pos
                                      << ", and -D handles positions below 2^39" << endl;
        }
        if (verbose) {
            cerr << "[vg-clip]: reference path " << paths[p].name << ": " << graph->get_step_count(paths[p].handle)
                 << " steps, " << pos - paths[p].start << " bp" << endl;
        }
    }
    if (!elsewhere.empty()) {
        // the first visit of each node on each other contig, in path order, and its first place
        auto by_contig = [](const pair<uint32_t, int64_t>& a, const pair<uint32_t, int64_t>& b) {
            return a.first != b.first ? a.first < b.first : a.second / JOIN_STRIDE < b.second / JOIN_STRIDE;
        };
        stable_sort(elsewhere.begin(), elsewhere.end(), by_contig);
        elsewhere.erase(unique(elsewhere.begin(), elsewhere.end(), [](const pair<uint32_t, int64_t>& a,
                                                                      const pair<uint32_t, int64_t>& b) {
                    return a.first == b.first && a.second / JOIN_STRIDE == b.second / JOIN_STRIDE;
                }), elsewhere.end());
        multi_ref.assign(node_count, 0);
        multi_places = elsewhere;
        for (auto& x : elsewhere) {
            if (!multi_ref[x.first]) {
                multi_ref[x.first] = 1;
                multi_places.emplace_back(x.first, ref_pos[x.first]);
            }
        }
        sort(multi_places.begin(), multi_places.end());
        if (verbose) {
            size_t nodes = 0;
            for (uint8_t m : multi_ref) {
                nodes += m;
            }
            cerr << "[vg-clip]: " << nodes << " reference nodes are on two or more contigs (" << multi_places.size()
                 << " places)" << endl;
        }
    }
}

// whether two anchors share a reference contig, and if so, their places on the one where they are closest (the
// first in contig order on a tie). a reference node is on every contig it has a place on (multi_places); a
// projected anchor is on the contig of its one place
bool LongJoinClipper::shared_contig(uint32_t a, bool a_ref, uint32_t b, bool b_ref, int64_t& alo, int64_t& ahi,
                                    int64_t& blo, int64_t& bhi) const {
    static thread_local vector<pair<int64_t, int64_t>> a_places, b_places;
    auto fill = [&](uint32_t u, bool ref, vector<pair<int64_t, int64_t>>& out) {
        out.clear();
        if (!ref) {
            out.emplace_back(place_lo[u], place_hi[u]);
        } else if (!is_multi(u)) {
            out.emplace_back(ref_pos[u], ref_pos[u]);
        } else {
            auto it = lower_bound(multi_places.begin(), multi_places.end(), make_pair(u, (int64_t)-1));
            for (; it != multi_places.end() && it->first == u; ++it) {
                out.emplace_back(it->second, it->second);
            }
        }
    };
    fill(a, a_ref, a_places);
    fill(b, b_ref, b_places);
    bool found = false;
    int64_t best = 0;
    for (auto& x : a_places) {
        for (auto& y : b_places) {
            if (x.first / JOIN_STRIDE != y.first / JOIN_STRIDE) {
                continue;
            }
            int64_t dist = max<int64_t>(0, max(y.first - x.second, x.first - y.second));
            if (!found || dist < best) {
                found = true;
                best = dist;
                alo = x.first;
                ahi = x.second;
                blo = y.first;
                bhi = y.second;
            }
        }
    }
    return found;
}

// the flank of a visit between reference nodes before and after (node indexes, -1 if the path ends first): one
// point if there is only one of them, else the interval between them, measured on the contig where they are
// closest if they share one (else lo and hi are on two contigs, and no visit with that flank is local). lo is -1
// if there is neither
void LongJoinClipper::flank(int64_t before, int64_t after, int64_t& lo, int64_t& hi) const {
    int64_t p = before < 0 ? -1 : ref_pos[before];
    int64_t q = after < 0 ? -1 : ref_pos[after];
    if (p >= 0 && q >= 0 && (is_multi(before) || is_multi(after))) {
        int64_t plo, phi, qlo, qhi;
        if (shared_contig(before, true, after, true, plo, phi, qlo, qhi)) {
            p = plo;
            q = qlo;
        }
    }
    lo = p < 0 ? q : (q < 0 ? p : min(p, q));
    hi = max(p, q);
}

void LongJoinClipper::read_walk(path_handle_t path, vector<uint32_t>& walk, vector<uint8_t>* rev) const {
    walk.clear();
    if (rev) {
        rev->clear();
    }
    graph->for_each_step_in_path(path, [&](const step_handle_t& step) {
            handle_t handle = graph->get_handle_of_step(step);
            walk.push_back(graph->get_id(handle) - min_id);
            if (rev) {
                rev->push_back(graph->get_is_reverse(handle));
            }
        });
}

uint64_t LongJoinClipper::step_key(const step_handle_t& step) const {
    handle_t handle = graph->get_handle_of_step(step);
    return pack_step(graph->get_id(handle), graph->get_is_reverse(handle));
}

// call visit(step index, flank start, flank end) for each local visit of a walk: a step on a non-reference node
// without N (and nonzero in mask, if given) whose flank (see flank) is shorter than min_span
template<typename F>
void LongJoinClipper::for_each_local_visit(const vector<uint32_t>& walk, const vector<uint8_t>* mask,
                                           const F& visit) const {
    size_t n = walk.size();
    auto next_reference = [&](size_t from) {
        while (from < n && ref_pos[walk[from]] < 0) {
            ++from;
        }
        return from;
    };
    int64_t prev = -1;
    size_t next_ref = next_reference(0);
    for (size_t s = 0; s < n; ++s) {
        uint32_t u = walk[s];
        if (s == next_ref) {
            prev = u;
            next_ref = next_reference(s + 1);
            continue;
        }
        if (n_index[u] >= 0 || (mask && !(*mask)[u])) {
            continue;
        }
        int64_t lo, hi;
        flank(prev, next_ref < n ? (int64_t)walk[next_ref] : -1, lo, hi);
        if (lo >= 0 && hi - lo < opts.min_span) {
            visit(s, lo, hi);
        }
    }
}

// call visit(path index) for each traversal of an edge by a path (a path can come more than once). a circular
// path counts as the linear walk from its first step to its last, as read_walk and chop_path take it: its closing
// edge (last step to first) is not one of its traversals unless closing is set
template<typename F>
void LongJoinClipper::for_each_traversal(const JoinEdge& edge, bool closing, const F& visit) const {
    handle_t handle = graph->get_handle(nid_t(edge.from >> 1), edge.from & 1);
    graph->for_each_step_on_handle(handle, [&](const step_handle_t& step) {
            path_handle_t path = graph->get_path_handle_of_step(step);
            bool all = closing || !graph->get_is_circular(path);
            uint64_t here = step_key(step);
            bool uses = graph->has_next_step(step) && (all || step != graph->path_back(path)) &&
                join_edge(here, step_key(graph->get_next_step(step))) == edge;
            uses = uses || (graph->has_previous_step(step) && (all || step != graph->path_begin(path)) &&
                            join_edge(step_key(graph->get_previous_step(step)), here) == edge);
            if (uses) {
                visit(path_index.at(as_integer(path)));
            }
        });
}

// the places of the nodes in mask (every node if none) from the local visits of the paths in scan, which must
// include every path visiting a node in mask
void LongJoinClipper::compute_places(const vector<size_t>& scan, const vector<uint8_t>* mask) {
    int32_t k = opts.min_place_haps;
    uint64_t hap_count = max<size_t>(1, hap_names.size());
    if (!mask) {
        place_lo.assign(node_count, numeric_limits<int64_t>::max());
        place_hi.assign(node_count, -1);
        place_haps.assign(node_count, 0);
    } else {
        for (size_t u = 0; u < node_count; ++u) {
            if ((*mask)[u]) {
                place_lo[u] = numeric_limits<int64_t>::max();
                place_hi[u] = -1;
                place_haps[u] = 0;
            }
        }
    }
    // pass A: per node, the hull of the local flanks, the longest one and the haplotypes visiting it. a
    // haplotype's paths are taken together so that its visits of a node count once
    vector<int64_t> widest(node_count, 0);
    vector<int32_t> last(node_count, -1);
    vector<size_t> order;
    for (size_t p : scan) {
        if (paths[p].alive && paths[p].kind == JoinPathKind::other) {
            order.push_back(p);
        }
    }
    sort(order.begin(), order.end(), [&](size_t a, size_t b) {
            return paths[a].hap != paths[b].hap ? paths[a].hap < paths[b].hap : a < b;
        });
    vector<pair<size_t, size_t>> groups;
    for (size_t i = 0; i < order.size(); ++i) {
        if (i == 0 || paths[order[i]].hap != paths[order[i - 1]].hap) {
            groups.emplace_back(i, i);
        }
        groups.back().second = i + 1;
    }
#pragma omp parallel for schedule(dynamic, 1)
    for (size_t g = 0; g < groups.size(); ++g) {
        vector<uint32_t> walk;
        vector<JoinVisit> visits;
        int32_t hap = paths[order[groups[g].first]].hap;
        for (size_t i = groups[g].first; i < groups[g].second; ++i) {
            read_walk(paths[order[i]].handle, walk, nullptr);
            if (walk.size() < 2) {
                continue;
            }
            for_each_local_visit(walk, mask, [&](size_t s, int64_t lo, int64_t hi) {
                    visits.push_back({walk[s], hap, lo, hi});
                });
        }
        sort(visits.begin(), visits.end(), [](const JoinVisit& a, const JoinVisit& b) { return a.node < b.node; });
        for (size_t i = 0; i < visits.size();) {
            uint32_t u = visits[i].node;
            int64_t lo = visits[i].lo, hi = visits[i].hi, w = 0;
            for (; i < visits.size() && visits[i].node == u; ++i) {
                lo = min(lo, visits[i].lo);
                hi = max(hi, visits[i].hi);
                w = max(w, visits[i].hi - visits[i].lo);
            }
            std::atomic_ref<int32_t>(place_haps[u]).fetch_add(1, std::memory_order_relaxed);
            std::atomic_ref<int32_t>(last[u]).store(hap, std::memory_order_relaxed);
            atomic_min_to(place_lo[u], lo);
            atomic_max_to(place_hi[u], hi);
            atomic_max_to(widest[u], w);
        }
    }
    // a node whose hull is less than min_span longer than its longest flank has no gap of min_span between
    // flanks, so it has one place: the hull. the others are clustered in pass B, which also learns which
    // haplotypes back the one-place nodes with exactly min_place_haps of them (k), if k > 1 (for k = 1 it's the
    // last one seen)
    vector<uint8_t> collect(node_count, 0);   // 1: cluster, 2: learn the haplotypes
    vector<uint64_t> new_members;
    size_t visited = 0, to_cluster = 0;
    for (size_t u = 0; u < node_count; ++u) {
        if (mask && !(*mask)[u]) {
            continue;
        }
        if (place_haps[u] == 0) {
            place_lo[u] = -1;
            place_hi[u] = -1;
            continue;
        }
        ++visited;
        if (place_hi[u] - place_lo[u] - widest[u] >= opts.min_span) {
            collect[u] = 1;
            ++to_cluster;
        } else if (k == 1 && place_haps[u] == 1) {
            new_members.push_back(u * hap_count + last[u]);
        } else if (k > 1 && place_haps[u] == k) {
            collect[u] = 2;
        }
    }
    widest.clear();
    widest.shrink_to_fit();
    last.clear();
    last.shrink_to_fit();
    // pass B: every local visit of those nodes
    vector<Cluster> new_clusters;
    size_t pass_b_visits = 0, several = 0;
    if (any_of(collect.begin(), collect.end(), [](uint8_t c) { return c != 0; })) {
        vector<vector<JoinVisit>> found(get_thread_count());
#pragma omp parallel for schedule(dynamic, 1)
        for (size_t i = 0; i < order.size(); ++i) {
            vector<uint32_t> walk;
            read_walk(paths[order[i]].handle, walk, nullptr);
            if (walk.size() < 2) {
                continue;
            }
            int32_t hap = paths[order[i]].hap;
            vector<JoinVisit>& out = found[omp_get_thread_num()];
            for_each_local_visit(walk, &collect, [&](size_t s, int64_t lo, int64_t hi) {
                    out.push_back({walk[s], hap, lo, hi});
                });
        }
        vector<JoinVisit> visits;
        for (auto& f : found) {
            visits.insert(visits.end(), f.begin(), f.end());
            f.clear();
            f.shrink_to_fit();
        }
        pass_b_visits = visits.size();
        sort(visits.begin(), visits.end(), [](const JoinVisit& a, const JoinVisit& b) {
                if (a.node != b.node) {
                    return a.node < b.node;
                }
                if (a.lo != b.lo) {
                    return a.lo < b.lo;
                }
                if (a.hi != b.hi) {
                    return a.hi < b.hi;
                }
                return a.hap < b.hap;
            });
        vector<int32_t> haps;
        for (size_t i = 0; i < visits.size();) {
            uint32_t u = visits[i].node;
            size_t end = i;
            while (end < visits.size() && visits[end].node == u) {
                ++end;
            }
            if (collect[u] == 2) {
                haps.clear();
                for (size_t t = i; t < end; ++t) {
                    haps.push_back(visits[t].hap);
                }
                sort(haps.begin(), haps.end());
                haps.erase(unique(haps.begin(), haps.end()), haps.end());
                for (int32_t h : haps) {
                    new_members.push_back(u * hap_count + h);
                }
            } else {
                // the places of the node: sorted by flank start, a new one begins where a flank starts min_span
                // or more after every earlier one has ended, or on another contig
                size_t first = new_clusters.size();
                vector<pair<size_t, size_t>> ranges;
                for (size_t t = i; t < end;) {
                    int64_t contig = visits[t].lo / JOIN_STRIDE;
                    int64_t lo = visits[t].lo, hi = visits[t].hi;
                    size_t e = t + 1;
                    while (e < end && visits[e].lo / JOIN_STRIDE == contig && visits[e].lo - hi < opts.min_span) {
                        hi = max(hi, visits[e].hi);
                        ++e;
                    }
                    haps.clear();
                    for (size_t x = t; x < e; ++x) {
                        haps.push_back(visits[x].hap);
                    }
                    sort(haps.begin(), haps.end());
                    haps.erase(unique(haps.begin(), haps.end()), haps.end());
                    new_clusters.push_back({u, (int32_t)haps.size(), lo, hi});
                    ranges.emplace_back(t, e);
                    t = e;
                }
                // the node's place: the most haplotypes, then the lowest (contig, start)
                size_t best = first;
                for (size_t c = first + 1; c < new_clusters.size(); ++c) {
                    if (new_clusters[c].haps > new_clusters[best].haps) {
                        best = c;
                    }
                }
                several += new_clusters.size() - first > 1;
                place_lo[u] = new_clusters[best].lo;
                place_hi[u] = new_clusters[best].hi;
                place_haps[u] = new_clusters[best].haps;
                if (new_clusters[best].haps == k) {
                    haps.clear();
                    for (size_t x = ranges[best - first].first; x < ranges[best - first].second; ++x) {
                        haps.push_back(visits[x].hap);
                    }
                    sort(haps.begin(), haps.end());
                    haps.erase(unique(haps.begin(), haps.end()), haps.end());
                    for (int32_t h : haps) {
                        new_members.push_back(u * hap_count + h);
                    }
                }
            }
            i = end;
        }
    }
    // merge into what the other nodes have
    if (mask) {
        members.erase(remove_if(members.begin(), members.end(), [&](uint64_t key) {
                    return (*mask)[key / hap_count];
                }), members.end());
        clusters.erase(remove_if(clusters.begin(), clusters.end(), [&](const Cluster& c) {
                    return (*mask)[c.node];
                }), clusters.end());
        members.insert(members.end(), new_members.begin(), new_members.end());
        clusters.insert(clusters.end(), new_clusters.begin(), new_clusters.end());
    } else {
        members = std::move(new_members);
        clusters = std::move(new_clusters);
    }
    sort(members.begin(), members.end());
    members.erase(unique(members.begin(), members.end()), members.end());
    sort(clusters.begin(), clusters.end(), [](const Cluster& a, const Cluster& b) {
            if (a.node != b.node) {
                return a.node < b.node;
            }
            return a.lo != b.lo ? a.lo < b.lo : a.hi < b.hi;
        });
    if (verbose) {
        cerr << "[vg-clip]: places from " << order.size() << " paths of " << groups.size() << " haplotypes: "
             << visited << " nodes with a local visit, " << to_cluster << " of them clustered from "
             << pass_b_visits << " visits (" << several << " with 2 or more places)" << endl;
    }
}

// a non-reference node is an anchor on a path if its place has min_place_haps haplotypes besides the path's own
bool LongJoinClipper::placed(uint32_t node, int32_t hap) const {
    int32_t haps = place_haps[node];
    if (haps < opts.min_place_haps) {
        return false;
    }
    if (haps > opts.min_place_haps) {
        return true;
    }
    uint64_t hap_count = max<size_t>(1, hap_names.size());
    return !binary_search(members.begin(), members.end(), node * hap_count + hap);
}

// the haplotypes in the place that holds a visit of node with flank [lo, hi]: 0 if the visit is not local
int64_t LongJoinClipper::own_haps(uint32_t node, int64_t lo, int64_t hi) const {
    if (lo < 0 || hi - lo >= opts.min_span) {
        return 0;
    }
    auto it = lower_bound(clusters.begin(), clusters.end(), node, [](const Cluster& c, uint32_t u) {
            return c.node < u;
        });
    if (it == clusters.end() || it->node != node) {
        return place_haps[node];
    }
    for (; it != clusters.end() && it->node == node; ++it) {
        if (it->lo <= lo && hi <= it->hi) {
            return it->haps;
        }
    }
    return 0;
}

// whether a reference path walks an edge. a circular reference path walks its closing edge too, so that is never
// cut
bool LongJoinClipper::is_reference_edge(uint64_t from, uint64_t to) const {
    JoinEdge edge = join_edge(from, to);
    bool found = false;
    handle_t handle = graph->get_handle(nid_t(from >> 1), from & 1);
    graph->for_each_step_on_handle(handle, [&](const step_handle_t& step) {
            const JoinPath& path = paths[path_index.at(as_integer(graph->get_path_handle_of_step(step)))];
            if (path.kind != JoinPathKind::reference) {
                return true;
            }
            uint64_t here = step_key(step);
            found = (graph->has_next_step(step) && join_edge(here, step_key(graph->get_next_step(step))) == edge) ||
                (graph->has_previous_step(step) && join_edge(step_key(graph->get_previous_step(step)), here) == edge);
            return !found;
        });
    return found;
}

void LongJoinClipper::find_joins(size_t p, vector<LongJoin>& out) const {
    out.clear();
    const JoinPath& path = paths[p];
    vector<uint32_t> walk;
    vector<uint8_t> rev;
    read_walk(path.handle, walk, &rev);
    size_t n = walk.size();
    if (n < 2) {
        return;
    }
    // anchors: reference steps, and steps on nodes placed for this path's haplotype. consecutive anchors make a
    // join if their places are min_span or more apart, or on two contigs. an anchor on two or more reference
    // contigs is measured on a contig it shares with the other, if they share one (see shared_contig)
    vector<pair<size_t, size_t>> found;
    bool have = false;
    size_t prev = 0;
    int64_t prev_lo = 0, prev_hi = 0;
    for (size_t s = 0; s < n; ++s) {
        uint32_t u = walk[s];
        int64_t lo, hi;
        if (ref_pos[u] >= 0) {
            lo = hi = ref_pos[u];
        } else if (opts.project && placed(u, path.hap)) {
            lo = place_lo[u];
            hi = place_hi[u];
        } else {
            continue;
        }
        if (have) {
            if (is_multi(walk[prev]) || is_multi(u)) {
                int64_t alo, ahi, blo, bhi;
                if (!shared_contig(walk[prev], ref_pos[walk[prev]] >= 0, u, ref_pos[u] >= 0, alo, ahi, blo, bhi) ||
                    max<int64_t>(0, max(blo - ahi, alo - bhi)) >= opts.min_span) {
                    found.emplace_back(prev, s);
                }
            } else {
                int64_t dist = max<int64_t>(0, max(lo - prev_hi, prev_lo - hi));
                if (lo / JOIN_STRIDE != prev_lo / JOIN_STRIDE || dist >= opts.min_span) {
                    found.emplace_back(prev, s);
                }
            }
        }
        have = true;
        prev = s;
        prev_lo = lo;
        prev_hi = hi;
    }
    if (found.empty()) {
        return;
    }
    vector<int64_t> cum(n + 1, 0);
    for (size_t s = 0; s < n; ++s) {
        cum[s + 1] = cum[s] + node_len[walk[s]];
    }
    auto is_ref = [&](size_t s) { return ref_pos[walk[s]] >= 0; };
    auto place = [&](size_t s, int64_t& lo, int64_t& hi) {
        if (is_ref(s)) {
            lo = hi = ref_pos[walk[s]];
        } else {
            lo = place_lo[walk[s]];
            hi = place_hi[walk[s]];
        }
    };
    // N bases and the longest run of N on the steps overlapping path interval [w0, w1), whole nodes
    auto n_window = [&](int64_t w0, int64_t w1, int64_t& bases, int64_t& longest) {
        bases = longest = 0;
        if (w1 <= w0 || n_info.empty()) {
            return;
        }
        int64_t k_lo = max<int64_t>(0, (upper_bound(cum.begin(), cum.end(), w0) - cum.begin()) - 1);
        int64_t k_hi = min<int64_t>(n - 1, (upper_bound(cum.begin(), cum.end(), w1 - 1) - cum.begin()) - 1);
        int64_t cur = 0, last = -2;
        for (int64_t s = k_lo; s <= k_hi; ++s) {
            int32_t j = n_index[walk[s]];
            if (j < 0) {
                continue;
            }
            const NInfo& info = n_info[j];
            int64_t len = node_len[walk[s]];
            int64_t lead = rev[s] ? info.trail : info.lead;
            int64_t trail = rev[s] ? info.lead : info.trail;
            bases += info.count;
            int64_t incoming = s == last + 1 ? cur : 0;
            if (info.count == len) {
                // all N: the run continues through the node
                cur = incoming + len;
                longest = max(longest, cur);
            } else {
                longest = max(longest, max(incoming + lead, info.longest));
                cur = trail;
            }
            last = s;
        }
        longest = max(longest, cur);
    };
    // the place of a non-reference anchor's own visit: (haplotypes in the node's place, in the place of this visit)
    auto end_of = [&](size_t s, bool& proj, int64_t& haps, int64_t& own) {
        if (is_ref(s)) {
            proj = false;
            return;
        }
        int64_t before = -1, after = -1;
        for (size_t t = s; t-- > 0;) {
            if (is_ref(t)) {
                before = walk[t];
                break;
            }
        }
        for (size_t t = s + 1; t < n; ++t) {
            if (is_ref(t)) {
                after = walk[t];
                break;
            }
        }
        int64_t lo, hi;
        flank(before, after, lo, hi);
        proj = true;
        haps = place_haps[walk[s]];
        own = own_haps(walk[s], lo, hi);
    };
    for (auto& ab : found) {
        size_t i0 = ab.first, i1 = ab.second;
        LongJoin join;
        join.path = p;
        join.step_a = i0;
        join.step_b = i1;
        join.path_len = cum[n];
        int64_t alo, ahi, blo, bhi;
        if (!((is_multi(walk[i0]) || is_multi(walk[i1])) &&
              shared_contig(walk[i0], is_ref(i0), walk[i1], is_ref(i1), alo, ahi, blo, bhi))) {
            place(i0, alo, ahi);
            place(i1, blo, bhi);
        }
        join.ctg_a = alo / JOIN_STRIDE;
        join.ctg_b = blo / JOIN_STRIDE;
        // a point for each end: the facing ends of the two places on one contig, else their middles
        if (join.ctg_a != join.ctg_b) {
            join.pos_a = (alo + ahi) / 2;
            join.pos_b = (blo + bhi) / 2;
        } else if (blo >= ahi) {
            join.pos_a = ahi;
            join.pos_b = blo;
        } else {
            join.pos_a = alo;
            join.pos_b = bhi;
        }
        join.pos_a -= join.ctg_a * JOIN_STRIDE;
        join.pos_b -= join.ctg_b * JOIN_STRIDE;
        int64_t end_a = cum[i0 + 1], start_b = cum[i1];
        join.path_off = path.start + end_a;
        join.between_bp = start_b - end_a;
        n_window(end_a - opts.gap_flank, start_b + opts.gap_flank, join.n_bases, join.n_run);
        // the cut edge enters one of steps i0+1 .. i1, or cutting it would not break the join: the first N node
        // there, else anchor b
        join.cut_step = i1;
        join.cut_rule = i1 == i0 + 1 ? 's' : 'e';
        for (size_t s = i0 + 1; s <= i1; ++s) {
            if (n_index[walk[s]] >= 0) {
                join.cut_step = s;
                join.cut_rule = 'g';
                break;
            }
        }
        join.steps.reserve(i1 - i0 + 1);
        for (size_t s = i0; s <= i1; ++s) {
            join.steps.push_back(pack_step(walk[s] + min_id, rev[s]));
        }
        // only an edge between two reference nodes can be on a reference path
        if (i1 == i0 + 1 && is_ref(i0) && is_ref(i1)) {
            join.refused = is_reference_edge(join.steps[0], join.steps[1]);
        }
        end_of(i0, join.proj_a, join.place_haps_a, join.own_haps_a);
        end_of(i1, join.proj_b, join.place_haps_b, join.own_haps_b);
        out.push_back(std::move(join));
    }
}

// distinct haplotypes with a join on the same contig(s) whose two positions are each within support_window of
// this one's, as an unordered pair
void LongJoinClipper::compute_support(const vector<LongJoin*>& rows) const {
    struct End {
        int64_t ctg_a, ctg_b, pos_a, pos_b;
        int32_t hap;
        size_t row;
    };
    vector<End> ends(rows.size());
    for (size_t i = 0; i < rows.size(); ++i) {
        const LongJoin& j = *rows[i];
        End e{j.ctg_a, j.ctg_b, j.pos_a, j.pos_b, paths[j.path].hap, i};
        if (e.ctg_a > e.ctg_b || (e.ctg_a == e.ctg_b && e.pos_a > e.pos_b)) {
            swap(e.ctg_a, e.ctg_b);
            swap(e.pos_a, e.pos_b);
        }
        ends[i] = e;
    }
    stable_sort(ends.begin(), ends.end(), [](const End& a, const End& b) {
            if (a.ctg_a != b.ctg_a) {
                return a.ctg_a < b.ctg_a;
            }
            if (a.ctg_b != b.ctg_b) {
                return a.ctg_b < b.ctg_b;
            }
            return a.pos_a < b.pos_a;
        });
    // the group of each end: the same pair of contigs
    vector<size_t> group_end(ends.size());
    for (size_t i = ends.size(); i-- > 0;) {
        bool last = i + 1 == ends.size() || ends[i + 1].ctg_a != ends[i].ctg_a || ends[i + 1].ctg_b != ends[i].ctg_b;
        group_end[i] = last ? i + 1 : group_end[i + 1];
    }
    vector<size_t> group_start(ends.size());
    for (size_t i = 0; i < ends.size(); ++i) {
        bool first = i == 0 || ends[i - 1].ctg_a != ends[i].ctg_a || ends[i - 1].ctg_b != ends[i].ctg_b;
        group_start[i] = first ? i : group_start[i - 1];
    }
    int64_t w = opts.support_window;
    auto by_a = [](const End& e, int64_t x) { return e.pos_a < x; };
    auto a_by = [](int64_t x, const End& e) { return x < e.pos_a; };
#pragma omp parallel for schedule(dynamic, 64)
    for (size_t i = 0; i < ends.size(); ++i) {
        const End& e = ends[i];
        auto begin = ends.begin() + group_start[i], end = ends.begin() + group_end[i];
        vector<int32_t> haps;
        auto direct_end = upper_bound(begin, end, e.pos_a + w, a_by);
        for (auto it = lower_bound(begin, end, e.pos_a - w, by_a); it < direct_end; ++it) {
            if (abs(it->pos_b - e.pos_b) <= w) {
                haps.push_back(it->hap);
            }
        }
        if (e.ctg_a == e.ctg_b) {
            // and crossed
            auto crossed_end = upper_bound(begin, end, e.pos_b + w, a_by);
            for (auto it = lower_bound(begin, end, e.pos_b - w, by_a); it < crossed_end; ++it) {
                if (abs(it->pos_b - e.pos_a) <= w) {
                    haps.push_back(it->hap);
                }
            }
        }
        sort(haps.begin(), haps.end());
        rows[e.row]->support = unique(haps.begin(), haps.end()) - haps.begin();
    }
}

// for each same-contig join, the bp of its interval that the joins with support >= exposure_support don't cover
void LongJoinClipper::compute_exposure(const vector<LongJoin*>& rows) const {
    map<int64_t, vector<LongJoin*>> by_contig;
    for (LongJoin* j : rows) {
        j->exposure = -1;
        if (j->ctg_a == j->ctg_b) {
            by_contig[j->ctg_a].push_back(j);
        }
    }
    for (auto& contig : by_contig) {
        // the union of the well-supported joins' intervals
        vector<pair<int64_t, int64_t>> well;
        for (LongJoin* j : contig.second) {
            if (j->support >= opts.exposure_support) {
                well.emplace_back(min(j->pos_a, j->pos_b), max(j->pos_a, j->pos_b));
            }
        }
        stable_sort(well.begin(), well.end(), [](const pair<int64_t, int64_t>& a, const pair<int64_t, int64_t>& b) {
                return a.first < b.first;
            });
        vector<int64_t> starts, ends, covered_before;
        for (auto& iv : well) {
            if (starts.empty() || iv.first > ends.back()) {
                starts.push_back(iv.first);
                ends.push_back(iv.second);
            } else {
                ends.back() = max(ends.back(), iv.second);
            }
        }
        int64_t total = 0;
        for (size_t i = 0; i < starts.size(); ++i) {
            covered_before.push_back(total);
            total += ends[i] - starts[i];
        }
        // bp of the union in [0, x)
        auto covered = [&](int64_t x) -> int64_t {
            int64_t i = (upper_bound(starts.begin(), starts.end(), x) - starts.begin()) - 1;
            if (i < 0) {
                return 0;
            }
            return covered_before[i] + min(max<int64_t>(x - starts[i], 0), ends[i] - starts[i]);
        };
        for (LongJoin* j : contig.second) {
            int64_t lo = min(j->pos_a, j->pos_b), hi = max(j->pos_a, j->pos_b);
            j->exposure = (hi - lo) - (covered(hi) - covered(lo));
        }
    }
}

// for each edge between a join's anchors: the non-reference paths that use it (minigraph ones too, as they would be
// split, but not passengers), and how many of those have no join across it: its collateral. a join's alternative
// is the edge between its anchors with the least collateral: the rule's, if it is one of those, else the nearest
// to it, toward anchor b on a tie
void LongJoinClipper::compute_edge_use(const vector<LongJoin*>& rows) const {
    vector<JoinEdge> edges;
    for (LongJoin* j : rows) {
        for (size_t t = 0; t + 1 < j->steps.size(); ++t) {
            edges.push_back(join_edge(j->steps[t], j->steps[t + 1]));
        }
    }
    sort(edges.begin(), edges.end());
    edges.erase(unique(edges.begin(), edges.end()), edges.end());
    vector<int64_t> users(edges.size(), 0);
    // whether a protected path walks each edge, its closing edge included if it is circular (empty if no path is
    // protected)
    vector<uint8_t> prot(protected_paths > 0 ? edges.size() : 0, 0);
#pragma omp parallel for schedule(dynamic, 16)
    for (size_t e = 0; e < edges.size(); ++e) {
        vector<size_t> on;
        for_each_traversal(edges[e], false, [&](size_t p) {
                if (paths[p].kind == JoinPathKind::other || paths[p].kind == JoinPathKind::minigraph) {
                    on.push_back(p);
                }
            });
        sort(on.begin(), on.end());
        users[e] = unique(on.begin(), on.end()) - on.begin();
        if (!prot.empty()) {
            for_each_traversal(edges[e], true, [&](size_t p) {
                    if (paths[p].protect) {
                        prot[e] = 1;
                    }
                });
        }
    }
    auto open = [&](size_t e) { return prot.empty() || !prot[e]; };
    // the paths with a join across each edge
    vector<pair<size_t, size_t>> spans;
    vector<vector<size_t>> row_edges(rows.size());
    for (size_t r = 0; r < rows.size(); ++r) {
        const LongJoin& j = *rows[r];
        for (size_t t = 0; t + 1 < j.steps.size(); ++t) {
            size_t e = lower_bound(edges.begin(), edges.end(), join_edge(j.steps[t], j.steps[t + 1])) - edges.begin();
            row_edges[r].push_back(e);
            spans.emplace_back(e, j.path);
        }
    }
    sort(spans.begin(), spans.end());
    spans.erase(unique(spans.begin(), spans.end()), spans.end());
    vector<int64_t> collateral = users;
    for (auto& s : spans) {
        --collateral[s.first];
    }
    for (size_t r = 0; r < rows.size(); ++r) {
        LongJoin& j = *rows[r];
        const vector<size_t>& es = row_edges[r];
        int64_t k = j.cut_step - j.step_a - 1;
        j.cut_paths = users[es[k]];
        j.cut_collateral = collateral[es[k]];
        j.cut_protected = !open(es[k]);
        // the alternative edge: of the edges no protected path walks, one with the least collateral, the rule's
        // edge if it is one, else the nearest to it (before it on a tie). if a protected path walks them all,
        // the alternative is the rule's edge, and the join can't be cut
        bool any_open = false;
        int64_t least = j.cut_collateral;
        for (size_t e : es) {
            if (open(e)) {
                least = any_open ? min(least, collateral[e]) : collateral[e];
                any_open = true;
            }
        }
        j.all_protected = !any_open;
        if (!any_open) {
            least = j.cut_collateral;
        }
        int64_t a = k;
        if (any_open && (j.cut_protected || j.cut_collateral != least)) {
            int64_t best_dist = numeric_limits<int64_t>::max();
            for (int64_t t = 0; t < (int64_t)es.size(); ++t) {
                if (open(es[t]) && collateral[es[t]] == least) {
                    int64_t dist = abs(t - k) * 2 - (t > k);
                    if (dist < best_dist) {
                        best_dist = dist;
                        a = t;
                    }
                }
            }
        }
        j.alt_step = j.step_a + 1 + a;
        j.alt_paths = users[es[a]];
        j.alt_collateral = least;
    }
}

vector<JoinChoice> LongJoinClipper::select(const vector<LongJoin*>& rows) const {
    vector<JoinChoice> choices(rows.size());
    for (size_t r = 0; r < rows.size(); ++r) {
        const LongJoin& j = *rows[r];
        JoinChoice& c = choices[r];
        // the alternative edge, if it has less collateral, or if a protected path walks the rule's edge and not it
        c.alt = opts.use_alt && (j.cut_protected ? !j.all_protected : j.alt_collateral < j.cut_collateral);
        if (c.alt && opts.max_edge_paths > 0 && j.alt_paths >= opts.max_edge_paths &&
            j.cut_paths < opts.max_edge_paths && !j.cut_protected) {
            // -d refuses the alternative but not the rule's edge: cut there (if its collateral is allowed)
            c.alt = false;
        }
        bool cross = j.ctg_a != j.ctg_b;
        // a join between two contigs counts as infinitely long and passes the exposure tests
        int64_t length = cross ? numeric_limits<int64_t>::max() : abs(j.pos_b - j.pos_a);
        int64_t exposure = cross ? numeric_limits<int64_t>::max() : j.exposure;
        bool gap = gap_span > 0 && length >= gap_span && j.n_run >= opts.gap_min_n &&
            (opts.gap_max_support <= 0 || j.support <= opts.gap_max_support) && exposure >= opts.gap_min_exposure;
        bool support = span > 0 && length >= span && (opts.max_support <= 0 || j.support <= opts.max_support) &&
            exposure >= opts.min_exposure && (opts.max_between_bp < 0 || j.between_bp <= opts.max_between_bp);
        if (!gap && !support) {
            continue;
        }
        c.reason = gap && support ? "both" : (gap ? "gap" : "support");
        int64_t paths_on = c.alt ? j.alt_paths : j.cut_paths;
        int64_t collateral = c.alt ? j.alt_collateral : j.cut_collateral;
        if (paths[j.path].protect) {
            c.status = "protected_path";
        } else if (j.refused) {
            c.status = "refused_ref_edge";
        } else if (j.cut_protected && !c.alt) {
            // a protected path walks every edge it could be cut at (or the rule's edge, with --rule-edge)
            c.status = "refused_protected_edge";
        } else if (opts.max_collateral >= 0 && collateral > opts.max_collateral) {
            c.status = "max_collateral";
        } else if (opts.max_edge_paths > 0 && paths_on >= opts.max_edge_paths) {
            c.status = "max_paths";
        } else {
            c.status = "chosen";
        }
    }
    return choices;
}

void LongJoinClipper::write_header(ostream& out) const {
    out << "#vg clip joins\tref=";
    for (size_t i = 0; i < ref_prefixes.size(); ++i) {
        out << (i ? "," : "") << ref_prefixes[i];
    }
    out << "\tmin_span=" << opts.min_span << "\tsupport_window=" << opts.support_window
        << "\tgap_flank=" << opts.gap_flank << "\texposure_support=" << opts.exposure_support
        << "\tproject=" << (opts.project ? "on" : "off") << "\tmin_place_haps=" << opts.min_place_haps
        << "\tspan=" << span << "\tmax_support=" << opts.max_support << "\tmin_exposure=" << opts.min_exposure
        << "\tmax_between_bp=" << opts.max_between_bp << "\tgap_span=" << gap_span
        << "\tgap_min_n=" << opts.gap_min_n << "\tgap_max_support=" << opts.gap_max_support
        << "\tgap_min_exposure=" << opts.gap_min_exposure << "\tuse_alt=" << (opts.use_alt ? "on" : "off")
        << "\tmax_collateral=" << opts.max_collateral << "\tmax_paths=" << opts.max_edge_paths
        << "\tmax_rounds=" << opts.max_rounds << "\tmin_fragment_len=" << min_fragment_len;
    if (!opts.protect_prefixes.empty()) {
        out << "\tprotect=";
        for (size_t i = 0; i < opts.protect_prefixes.size(); ++i) {
            out << (i ? "," : "") << opts.protect_prefixes[i];
        }
    }
    out << "\n";
    out << "round\tpath\thap\tpath_start\tpath_len\tpath_off\tstep_a\tctg_a\tpos_a\tctg_b\tpos_b\tspan\tbetween_bp"
        << "\tbetween_steps\tnode_a\tnode_b\tsupport\tn_bases\tn_run\texposure\tcut_u\tcut_u_orient\tcut_v"
        << "\tcut_v_orient\tcut_step\tcut_rule\tcut_status\tcut_paths\tcut_collateral\talt_u\talt_u_orient\talt_v"
        << "\talt_v_orient\talt_step\talt_paths\talt_collateral\tend_a\tend_b\tplace_haps_a\tplace_haps_b"
        << "\town_haps_a\town_haps_b\treason\tedge\tstatus\n";
}

void LongJoinClipper::write_rows(ostream& out, int64_t round, const vector<LongJoin*>& rows,
                                 const vector<JoinChoice>& choices) const {
    auto edge = [&](const LongJoin& j, int64_t step) {
        uint64_t u = j.steps[step - j.step_a - 1], v = j.steps[step - j.step_a];
        out << (u >> 1) << "\t" << ((u & 1) ? '-' : '+') << "\t" << (v >> 1) << "\t" << ((v & 1) ? '-' : '+')
            << "\t" << step;
    };
    auto end = [&](bool proj, int64_t value) {
        if (proj) {
            out << value;
        } else {
            out << "NA";
        }
    };
    for (size_t r = 0; r < rows.size(); ++r) {
        const LongJoin& j = *rows[r];
        const JoinPath& path = paths[j.path];
        out << round << "\t" << path.name << "\t" << hap_names[path.hap] << "\t" << path.start << "\t" << j.path_len
            << "\t" << j.path_off << "\t" << j.step_a << "\t" << contigs[j.ctg_a] << "\t" << j.pos_a << "\t"
            << contigs[j.ctg_b] << "\t" << j.pos_b << "\t";
        if (j.ctg_a == j.ctg_b) {
            out << j.pos_b - j.pos_a;
        } else {
            out << "NA";
        }
        out << "\t" << j.between_bp << "\t" << j.step_b - j.step_a - 1 << "\t" << (j.steps.front() >> 1) << "\t"
            << (j.steps.back() >> 1) << "\t" << j.support << "\t" << j.n_bases << "\t" << j.n_run << "\t";
        if (j.exposure >= 0) {
            out << j.exposure;
        } else {
            out << "NA";
        }
        out << "\t";
        edge(j, j.cut_step);
        out << "\t" << (j.cut_rule == 'g' ? "gap" : (j.cut_rule == 's' ? "single" : "enter_b")) << "\t"
            << (j.refused ? "refused_ref_edge" : (j.cut_protected ? "refused_protected_edge" : "ok")) << "\t"
            << j.cut_paths << "\t" << j.cut_collateral << "\t";
        edge(j, j.alt_step);
        out << "\t" << j.alt_paths << "\t" << j.alt_collateral << "\t" << (j.proj_a ? "proj" : "ref") << "\t"
            << (j.proj_b ? "proj" : "ref") << "\t";
        end(j.proj_a, j.place_haps_a);
        out << "\t";
        end(j.proj_b, j.place_haps_b);
        out << "\t";
        end(j.proj_a, j.own_haps_a);
        out << "\t";
        end(j.proj_b, j.own_haps_b);
        out << "\t" << choices[r].reason << "\t" << (choices[r].alt ? "alt" : "rule") << "\t" << choices[r].status
            << "\n";
    }
}

// remove the edges and split the paths that use them, through vg's path chopping. dirty gets the pieces of
// split paths that have joins, and changed the nodes whose local visits may have changed: on a split path, the
// steps between the reference steps around a cut, and every step of a piece shorter than -m (which is dropped).
// a circular path that only closes on a cut edge is not split, but stops being circular (see chop_path)
void LongJoinClipper::cut(const vector<JoinEdge>& edges, vector<size_t>& dirty, vector<uint8_t>& changed,
                          size_t& split, size_t& pieces) {
    vector<size_t> users;
    for (const JoinEdge& edge : edges) {
        for_each_traversal(edge, true, [&](size_t p) { users.push_back(p); });
    }
    sort(users.begin(), users.end());
    users.erase(unique(users.begin(), users.end()), users.end());
    sort(users.begin(), users.end(), [&](size_t a, size_t b) { return path_order(a, b); });
    changed.assign(node_count, 0);
    unordered_set<edge_t> edge_set;
    for (const JoinEdge& edge : edges) {
        edge_set.insert(graph->edge_handle(graph->get_handle(nid_t(edge.from >> 1), edge.from & 1),
                                           graph->get_handle(nid_t(edge.to >> 1), edge.to & 1)));
    }
    vector<path_handle_t> destroyed;
    vector<uint32_t> walk;
    vector<uint8_t> rev;
    split = pieces = 0;
    for (size_t p : users) {
        if (paths[p].kind == JoinPathKind::reference || paths[p].protect) {
            // edges a reference or protected path walks are refused, so this can't happen
            logging::error("vg clip") << "bug: -D would cut an edge on " << (paths[p].protect ? "protected" : "reference")
                                      << " path " << paths[p].name << endl;
        }
        if (paths[p].kind == JoinPathKind::other) {
            read_walk(paths[p].handle, walk, &rev);
            size_t n = walk.size();
            auto is_ref = [&](size_t s) { return ref_pos[walk[s]] >= 0; };
            vector<size_t> bounds(1, 0);
            for (size_t s = 1; s < n; ++s) {
                JoinEdge e = join_edge(pack_step(walk[s - 1] + min_id, rev[s - 1]), pack_step(walk[s] + min_id, rev[s]));
                if (binary_search(edges.begin(), edges.end(), e)) {
                    bounds.push_back(s);
                    for (size_t t = s; t-- > 0 && !is_ref(t);) {
                        changed[walk[t]] = 1;
                    }
                    for (size_t t = s; t < n && !is_ref(t); ++t) {
                        changed[walk[t]] = 1;
                    }
                }
            }
            bounds.push_back(n);
            if (min_fragment_len > 0) {
                // pieces shorter than -m are dropped, and every visit on them with them
                for (size_t b = 0; b + 1 < bounds.size(); ++b) {
                    int64_t bp = 0;
                    for (size_t s = bounds[b]; s < bounds[b + 1]; ++s) {
                        bp += node_len[walk[s]];
                    }
                    if (bp < min_fragment_len) {
                        for (size_t s = bounds[b]; s < bounds[b + 1]; ++s) {
                            changed[walk[s]] = 1;
                        }
                    }
                }
            }
        }
        vector<path_handle_t> fragments;
        if (chop_path(graph, paths[p].handle, {}, edge_set, min_fragment_len, nullptr, false, &fragments)) {
            ++split;
            pieces += fragments.size();
            destroyed.push_back(paths[p].handle);
            paths[p].alive = false;
            path_index.erase(as_integer(paths[p].handle));
            path_joins[p].clear();
            for (path_handle_t fragment : fragments) {
                size_t f = add_path(fragment, paths[p].kind, paths[p].hap);
                if (paths[f].kind == JoinPathKind::other) {
                    dirty.push_back(f);
                }
            }
        }
    }
    graph->destroy_paths(destroyed);
    DeletableHandleGraph* del_graph = dynamic_cast<DeletableHandleGraph*>(graph);
    for (const JoinEdge& edge : edges) {
        // a path can walk an edge the graph doesn't have (vg validate says so): the path is split all the same
        handle_t from = graph->get_handle(nid_t(edge.from >> 1), edge.from & 1);
        handle_t to = graph->get_handle(nid_t(edge.to >> 1), edge.to & 1);
        if (graph->has_edge(from, to)) {
            del_graph->destroy_edge(from, to);
        }
    }
}

void LongJoinClipper::run() {
    if (opts.min_span <= 0 || opts.min_span >= JOIN_STRIDE / 2) {
        logging::error("vg clip") << "-D must be positive and below 2^39" << endl;
    }
    span = opts.span < 0 ? opts.min_span : opts.span;
    gap_span = opts.gap_span < 0 ? opts.min_span : opts.gap_span;
    if ((span > 0 && span < opts.min_span) || (gap_span > 0 && gap_span < opts.min_span)) {
        logging::error("vg clip") << "--span and --gap-span must be 0 or at least the -D value: no shorter join is "
                                  << "found" << endl;
    }
    if (span == 0 && gap_span == 0) {
        logging::error("vg clip") << "--span 0 turns the support rule off, and the gap rule is off without "
                                  << "--gap-span N: nothing would be cut" << endl;
    }
    if (opts.min_place_haps < 1) {
        logging::error("vg clip") << "--min-place-haps must be at least 1" << endl;
    }
    if (graph->get_node_count() == 0) {
        return;
    }
    clock_t cpu_start = clock();
    auto wall_start = chrono::steady_clock::now();
    auto elapsed = [&]() {
        return to_string((int64_t)chrono::duration<double>(chrono::steady_clock::now() - wall_start).count()) + " s";
    };
    index_nodes();
    index_paths();
    index_reference();
    if (contigs.empty()) {
        logging::warn("vg clip") << "no reference path with steps matches -P, so -D finds no joins" << endl;
        return;
    }
    if (!opts.protect_prefixes.empty() && protected_paths == 0) {
        logging::warn("vg clip") << "no path other than the -P references matches --protect-prefix, so it "
                                 << "protects nothing" << endl;
    }
    if (verbose) {
        size_t counts[4] = {0, 0, 0, 0};
        for (const JoinPath& path : paths) {
            ++counts[(int)path.kind];
        }
        cerr << "[vg-clip]: " << graph->get_node_count() << " nodes (ids " << min_id << ".." << min_id + node_count - 1
             << "), " << n_info.size() << " with N; " << contigs.size() << " reference contigs on " << counts[0]
             << " paths; " << counts[1] << " other paths of " << hap_names.size() << " haplotypes; " << counts[2]
             << " minigraph and " << counts[3] << " gref paths; " << elapsed() << endl;
        if (protected_paths > 0) {
            cerr << "[vg-clip]: " << protected_paths << " paths are protected: never split, and their joins never "
                 << "chosen" << endl;
        }
    }
    unique_ptr<ofstream> table;
    if (!opts.table_path.empty()) {
        table = make_unique<ofstream>(opts.table_path);
        if (!*table) {
            logging::error("vg clip") << "cannot write " << opts.table_path << endl;
        }
        write_header(*table);
    }
    // the paths whose joins have to be found: all of them, then the pieces of split paths and the paths that
    // visit a node whose places may have changed
    vector<size_t> dirty;
    for (size_t p = 0; p < paths.size(); ++p) {
        if (paths[p].kind == JoinPathKind::other) {
            dirty.push_back(p);
        }
    }
    vector<uint8_t> changed;
    bool first = true;
    size_t total_edges = 0, total_split = 0, total_pieces = 0;
    for (int64_t round = 1; ; ++round) {
        if (opts.project) {
            compute_places(dirty, first ? nullptr : &changed);
        }
        path_joins.resize(paths.size());
#pragma omp parallel for schedule(dynamic, 1)
        for (size_t i = 0; i < dirty.size(); ++i) {
            find_joins(dirty[i], path_joins[dirty[i]]);
        }
        vector<size_t> order;
        for (size_t p = 0; p < paths.size(); ++p) {
            if (paths[p].alive && !path_joins[p].empty()) {
                order.push_back(p);
            }
        }
        sort(order.begin(), order.end(), [&](size_t a, size_t b) { return path_order(a, b); });
        vector<LongJoin*> rows;
        for (size_t p : order) {
            for (LongJoin& j : path_joins[p]) {
                rows.push_back(&j);
            }
        }
        compute_support(rows);
        compute_exposure(rows);
        compute_edge_use(rows);
        vector<JoinChoice> choices = select(rows);
        if (table) {
            write_rows(*table, round, rows, choices);
        }
        vector<JoinEdge> edges;
        size_t chosen = 0, refused = 0, skipped = 0, alt = 0, on_protected = 0, refused_protected = 0;
        size_t reasons[3] = {0, 0, 0};
        for (size_t r = 0; r < rows.size(); ++r) {
            string status = choices[r].status;
            if (status == "chosen") {
                ++chosen;
                string reason = choices[r].reason;
                ++reasons[reason == "gap" ? 0 : (reason == "support" ? 1 : 2)];
                alt += choices[r].alt;
                const LongJoin& j = *rows[r];
                int64_t k = (choices[r].alt ? j.alt_step : j.cut_step) - j.step_a;
                edges.push_back(join_edge(j.steps[k - 1], j.steps[k]));
            } else if (status == "refused_ref_edge") {
                ++refused;
            } else if (status == "protected_path") {
                ++on_protected;
            } else if (status == "refused_protected_edge") {
                ++refused_protected;
            } else if (status != ".") {
                ++skipped;
            }
        }
        sort(edges.begin(), edges.end());
        edges.erase(unique(edges.begin(), edges.end()), edges.end());
        if (verbose) {
            size_t with_n = 0, cross = 0, projected = 0;
            for (LongJoin* j : rows) {
                with_n += j->n_run > 0;
                cross += j->ctg_a != j->ctg_b;
                projected += j->proj_a || j->proj_b;
            }
            cerr << "[vg-clip]: round " << round << ": " << rows.size() << " joins on " << order.size()
                 << " paths (found again on " << dirty.size() << "); " << with_n << " with N near the junction, "
                 << cross << " between contigs, " << projected << " with a projected end; chosen " << chosen
                 << " (gap " << reasons[0] << ", support " << reasons[1] << ", both " << reasons[2] << "; " << alt
                 << " at the alternative edge), refused (reference edge) " << refused << ", ";
            if (protected_paths > 0) {
                cerr << "on a protected path " << on_protected << ", refused (protected edge) " << refused_protected
                     << ", ";
            }
            cerr << "skipped (collateral or -d) " << skipped << "; " << edges.size() << " distinct edges; " << elapsed()
                 << endl;
        }
        if (edges.empty()) {
            break;
        }
        if (round > opts.max_rounds) {
            logging::warn("vg clip") << "stopping after " << opts.max_rounds << " rounds of cuts, with " << chosen
                 << " joins still chosen" << endl;
            break;
        }
        dirty.clear();
        size_t split = 0, pieces = 0;
        cut(edges, dirty, changed, split, pieces);
        total_edges += edges.size();
        total_split += split;
        total_pieces += pieces;
        if (opts.project) {
            // and the paths visiting a node whose local visits changed, as its place may have
            vector<size_t> changed_nodes;
            for (size_t u = 0; u < node_count; ++u) {
                if (changed[u]) {
                    changed_nodes.push_back(u);
                }
            }
            vector<vector<size_t>> found(get_thread_count());
#pragma omp parallel for schedule(dynamic, 64)
            for (size_t i = 0; i < changed_nodes.size(); ++i) {
                graph->for_each_step_on_handle(graph->get_handle(changed_nodes[i] + min_id), [&](const step_handle_t& step) {
                        size_t p = path_index.at(as_integer(graph->get_path_handle_of_step(step)));
                        if (paths[p].kind == JoinPathKind::other) {
                            found[omp_get_thread_num()].push_back(p);
                        }
                    });
            }
            for (auto& f : found) {
                dirty.insert(dirty.end(), f.begin(), f.end());
            }
            sort(dirty.begin(), dirty.end());
            dirty.erase(unique(dirty.begin(), dirty.end()), dirty.end());
            if (verbose) {
                cerr << "[vg-clip]: round " << round << ": cut " << edges.size() << " edges, splitting " << split
                     << " paths into " << pieces << " pieces; " << changed_nodes.size()
                     << " nodes whose visits changed; " << elapsed() << endl;
            }
        } else if (verbose) {
            cerr << "[vg-clip]: round " << round << ": cut " << edges.size() << " edges, splitting " << split
                 << " paths into " << pieces << " pieces; " << elapsed() << endl;
        }
        first = false;
    }
    if (verbose) {
        cerr << "[vg-clip]: cut " << total_edges << " edges in all, splitting " << total_split << " paths into "
             << total_pieces << " pieces; " << elapsed() << ", "
             << (double)(clock() - cpu_start) / CLOCKS_PER_SEC << " s CPU" << endl;
    }
}

}

void clip_long_joins(MutablePathMutableHandleGraph* graph, const LongJoinOptions& options,
                     const vector<string>& ref_prefixes, int64_t min_fragment_len, bool verbose) {
    LongJoinClipper clipper(graph, options, ref_prefixes, min_fragment_len, verbose);
    clipper.run();
}

void clip_stubs_generic(MutablePathMutableHandleGraph* graph,
                        function<void(function<void(handle_t, const Region*)>)> iterate_handles,
                        function<bool(handle_t)> handle_in_range,
                        const vector<string>& ref_prefixes,
                        int64_t min_fragment_len,
                        bool verbose) {
    
    unordered_set<nid_t> to_delete;

    // just for logging
    unordered_map<string, size_t> clip_counts;

    // frontier for recursing on stub neighbours
    unordered_map<handle_t, const Region*> stub_neighbours_1;

    // test if a node is "reference" using a name check
    function<bool(const string&)> check_prefixes = [&ref_prefixes] (const string& path_name) {
        for (const string& ref_prefix : ref_prefixes) {
            if (path_name.compare(0, ref_prefix.length(), ref_prefix) == 0) {
                return true;
            }
        }
        return false;
    };

    // test if a node is a stub.
    // we consider a node a stub if either (or both) sides have degree 0.
    function<bool(const handle_t& handle)> is_stub = [&to_delete, &graph] (const handle_t& handle) {
        size_t left_degree = 0;
        graph->follow_edges(handle, true, [&](handle_t left) {
            if (!to_delete.count(graph->get_id(left))) {
                ++left_degree;
                return false;
            }
            return true;
        });
        size_t right_degree = 1;
        if (left_degree > 0) {
            right_degree = 0;
            graph->follow_edges(handle, false, [&](handle_t right) {
                if (!to_delete.count(graph->get_id(right))) {
                    ++right_degree;
                    return false;
                }
                return true;
            });
        }
        return left_degree == 0 || right_degree == 0;
    };
    
    function<void(handle_t, const Region*)> visit_handle = [&](handle_t handle, const Region* region) {

        if (!to_delete.count(graph->get_id(handle)) && is_stub(handle)) {
            bool on_ref = false;
            graph->for_each_step_on_handle(handle, [&](step_handle_t step_handle) {
                if (!ref_prefixes.empty() || region) {
                    // if we have a region, do exact comparison to it.
                    // otherwise, do a prefix check against ref_prefix
                    string path_name = graph->get_path_name(graph->get_path_handle_of_step(step_handle));
                    if ((region && region->seq == path_name) || (!region && check_prefixes(path_name))) {
                        on_ref = true;
                        return false;
                    }
                }
                return true;
            });
            if (!on_ref) {
                to_delete.insert(graph->get_id(handle));

                // remember the neighbours -- they can be new stubs!
                graph->follow_edges(handle, true, [&](handle_t prev) {
                    if (handle_in_range(prev) && !to_delete.count(graph->get_id(prev)) && graph->get_id(handle) != graph->get_id(prev)) {
                        stub_neighbours_1[prev] = region;
                    }
                });
                graph->follow_edges(handle, false, [&](handle_t next) {
                    if (handle_in_range(next) && !to_delete.count(graph->get_id(next)) && graph->get_id(handle) != graph->get_id(next)) {
                        stub_neighbours_1[next] = region;
                    }
                });
            }
        }
    };
       
    // first pass: find all the stubs in iterate_handles
    // and populate stub_neighbours_1
    iterate_handles(visit_handle);

    // keep doing the same thing on the neighbours until none left, using
    // handle_in_range to make sure we don't step out of bounds (in the case we're doing BED regions)           
    unordered_map<handle_t, const Region*> stub_neighbours_2;
    while (!stub_neighbours_1.empty()) {
        stub_neighbours_2.clear();
        swap(stub_neighbours_1, stub_neighbours_2);
        for (const auto&  neighbour_pair : stub_neighbours_2) {
            visit_handle(neighbour_pair.first, neighbour_pair.second);
        }
        stub_neighbours_2.clear();
    }
        
    if (verbose) {
        cerr << "[vg-clip]: Removing " << to_delete.size() << " nodes from (non-reference) stubs." << endl;
    }

    // cut out the nodes and chop up paths
    delete_nodes_and_chop_paths(graph, to_delete, {}, min_fragment_len, verbose ? &clip_counts : nullptr);
        
    if (verbose) {
        for (const auto& kv : clip_counts) {
            cerr << "[vg-clip]: Creating " << kv.second << " fragments from path " << kv.first << endl;
        }
        clip_counts.clear();
    }

}

void clip_stubs(MutablePathMutableHandleGraph* graph, const vector<string>& ref_prefixes, int64_t min_fragment_len, bool verbose) {
    
    function<void(function<void(handle_t, const Region*)>)> iterate_handles = [&] (function<void(handle_t, const Region*)> visit_handle) {
        graph->for_each_handle([&](handle_t handle) {
                visit_handle(handle, nullptr);
            });        
    };

    function<bool(handle_t)> handle_in_range = [](handle_t) {
        return true;
    };

    clip_stubs_generic(graph, iterate_handles, handle_in_range, ref_prefixes, min_fragment_len, verbose);
}

void clip_contained_stubs(MutablePathMutableHandleGraph* graph, PathPositionHandleGraph* pp_graph, const vector<Region>& regions,
                          SnarlManager& snarl_manager, bool include_endpoints, int64_t min_fragment_len, bool verbose) {

    unordered_set<handle_t> all_handles;
    function<bool(handle_t)> handle_in_range = [&all_handles](handle_t handle) {
        return all_handles.count(handle);
    };
    
    function<void(function<void(handle_t, const Region*)>)> iterate_handles = [&] (function<void(handle_t, const Region*)> visit_handle) {
        
        visit_contained_snarls(pp_graph, regions, snarl_manager, include_endpoints, [&](const Snarl* snarl, step_handle_t start_step, step_handle_t end_step,
                                                                                        int64_t start_pos, int64_t end_pos,
                                                                                        bool steps_reversed, const Region* containing_region) {
                                   
            pair<unordered_set<id_t>, unordered_set<edge_t> > contents = snarl_manager.deep_contents(snarl, *pp_graph, false);
            for (id_t node_id : contents.first) {
                visit_handle(graph->get_handle(node_id), containing_region);
                all_handles.insert(graph->get_handle(node_id));
            }                                   
        });
    };

    // the edge depths are computed globally, without looking at regions.  as such, they need some notion of reference paths
    // so we shimmy a set in from the regions
    set<string> ref_path_set;
    for (const Region& region : regions) {
        ref_path_set.insert(region.seq);
    }
    vector<string> ref_paths_from_regions(ref_path_set.begin(), ref_path_set.end());

    clip_stubs_generic(graph, iterate_handles, handle_in_range, ref_paths_from_regions, min_fragment_len, verbose);
    
}

void stubbify_ref_paths(MutablePathMutableHandleGraph* graph, const vector<string>& ref_prefixes, int64_t min_fragment_len,
                        bool keep_connected, bool verbose) {
    // the selected reference paths, and the edges they walk. those are never cut, even where a path
    // comes back through one of its own ends, so a reference is never chopped
    vector<path_handle_t> ref_paths;
    graph->for_each_path_handle([&](path_handle_t path_handle) {
        string path_name = graph->get_path_name(path_handle);
        for (const string& ref_prefix : ref_prefixes) {
            if (path_name.compare(0, ref_prefix.length(), ref_prefix) == 0) {
                if (!graph->is_empty(path_handle)) {
                    ref_paths.push_back(path_handle);
                }
                break;
            }
        }
    });
    // in name order, so that ties between paths don't depend on the graph implementation
    sort(ref_paths.begin(), ref_paths.end(), [&](const path_handle_t& a, const path_handle_t& b) {
        return graph->get_path_name(a) < graph->get_path_name(b);
    });
    // with keep_connected, we weigh each end by the paths crossing its outer edges, not counting
    // passengers
    unordered_set<path_handle_t> passengers = find_passengers(graph, ref_prefixes);
    unordered_set<edge_t> ref_edges;
    for (path_handle_t path_handle : ref_paths) {
        handle_t prev_handle;
        bool has_prev = false;
        graph->for_each_step_in_path(path_handle, [&](step_handle_t step_handle) {
            handle_t handle = graph->get_handle_of_step(step_handle);
            if (has_prev) {
                ref_edges.insert(graph->edge_handle(prev_handle, handle));
            }
            prev_handle = handle;
            has_prev = true;
        });
    }

    // every other edge on the outer side of a reference path end, once, as (end, next): end is the end
    // node's handle reading out of the path (the flipped first handle, or the last handle), and next is
    // the neighbour that follows it reading outward
    vector<pair<handle_t, handle_t>> outer_edges;
    unordered_map<edge_t, size_t> outer_edge_index;
    vector<vector<size_t>> outer_edge_paths; // the indexes in ref_paths of the paths it's at the end of (just for logging)
    unordered_set<nid_t> end_ids;
    for (size_t p = 0; p < ref_paths.size(); ++p) {
        handle_t first_out = graph->flip(graph->get_handle_of_step(graph->path_begin(ref_paths[p])));
        handle_t last_out = graph->get_handle_of_step(graph->path_back(ref_paths[p]));
        for (handle_t end : {first_out, last_out}) {
            end_ids.insert(graph->get_id(end));
            graph->follow_edges(end, false, [&](handle_t next) {
                edge_t edge = graph->edge_handle(end, next);
                if (!ref_edges.count(edge)) {
                    auto it = outer_edge_index.find(edge);
                    if (it == outer_edge_index.end()) {
                        outer_edge_index[edge] = outer_edges.size();
                        outer_edges.emplace_back(end, next);
                        outer_edge_paths.push_back({p});
                    } else if (outer_edge_paths[it->second].back() != p) {
                        outer_edge_paths[it->second].push_back(p);
                    }
                }
            });
        }
    }

    unordered_set<edge_t> edges_to_delete;
    // just for logging
    vector<bool> path_clipped(ref_paths.size(), false);
    auto clip_outer_edge = [&](size_t i) {
        edges_to_delete.insert(graph->edge_handle(outer_edges[i].first, outer_edges[i].second));
        for (size_t p : outer_edge_paths[i]) {
            path_clipped[p] = true;
        }
    };
    size_t kept_piece_count = 0, kept_node_count = 0, kept_edge_count = 0, looped_end_count = 0, kept_ends_count = 0;
    int64_t kept_bp = 0;

    if (!keep_connected) {
        for (size_t i = 0; i < outer_edges.size(); ++i) {
            clip_outer_edge(i);
        }
    } else if (!outer_edges.empty()) {
        // an end can only be cut away from the reference by its own outer edges if those edges are all
        // that attach some piece of the graph. cutting the rest is enough to take the end off any cycle,
        // so find the pieces: flood from the reference paths without crossing outer edges
        auto is_outer = [&](const handle_t& from, const handle_t& to) {
            return (end_ids.count(graph->get_id(from)) || end_ids.count(graph->get_id(to))) &&
                outer_edge_index.count(graph->edge_handle(from, to));
        };
        // flood from the handles on the stack, pushing each node that visit() reports as new
        function<void(vector<handle_t>&, const function<bool(nid_t)>&)> flood = [&](vector<handle_t>& stack,
                                                                                   const function<bool(nid_t)>& visit) {
            while (!stack.empty()) {
                handle_t handle = stack.back();
                stack.pop_back();
                for (bool go_left : {false, true}) {
                    graph->follow_edges(handle, go_left, [&](handle_t next) {
                        if (!(go_left ? is_outer(next, handle) : is_outer(handle, next)) && visit(graph->get_id(next))) {
                            stack.push_back(graph->forward(next));
                        }
                    });
                }
            }
        };

        nid_t min_id = graph->min_node_id();
        vector<bool> anchored(graph->max_node_id() - min_id + 1, false);
        function<bool(nid_t)> visit_anchored = [&](nid_t node_id) {
            if (anchored[node_id - min_id]) {
                return false;
            }
            anchored[node_id - min_id] = true;
            return true;
        };
        vector<handle_t> stack;
        for (path_handle_t path_handle : ref_paths) {
            graph->for_each_step_in_path(path_handle, [&](step_handle_t step_handle) {
                handle_t handle = graph->forward(graph->get_handle_of_step(step_handle));
                if (visit_anchored(graph->get_id(handle))) {
                    stack.push_back(handle);
                }
            });
        }
        flood(stack, visit_anchored);

        // the pieces that only outer edges attach, with the outer edges (as indexes) that attach them
        unordered_map<nid_t, size_t> piece_of;
        vector<vector<nid_t>> pieces;
        vector<vector<size_t>> piece_outer_edges;
        for (size_t i = 0; i < outer_edges.size(); ++i) {
            nid_t next_id = graph->get_id(outer_edges[i].second);
            if (anchored[next_id - min_id]) {
                // still attached to the reference without this edge, so it only closes a cycle
                clip_outer_edge(i);
                continue;
            }
            if (!piece_of.count(next_id)) {
                size_t piece = pieces.size();
                pieces.emplace_back();
                piece_outer_edges.emplace_back();
                function<bool(nid_t)> visit_piece = [&](nid_t node_id) {
                    if (piece_of.count(node_id)) {
                        return false;
                    }
                    piece_of[node_id] = piece;
                    pieces[piece].push_back(node_id);
                    return true;
                };
                visit_piece(next_id);
                stack.push_back(graph->get_handle(next_id));
                flood(stack, visit_piece);
            }
            piece_outer_edges[piece_of[next_id]].push_back(i);
        }

        // the path steps that cross an edge
        unordered_map<edge_t, int64_t> coverage_memo;
        auto coverage = [&](const edge_t& edge) {
            auto it = coverage_memo.find(edge);
            if (it == coverage_memo.end()) {
                it = coverage_memo.emplace(edge, edge_depth(graph, edge, numeric_limits<int64_t>::max(), passengers)).first;
            }
            return it->second;
        };
        // the ends pieces are kept on, in the order first used, with the pieces and their kept outer edges
        vector<handle_t> kept_ends;
        vector<vector<size_t>> end_pieces;
        vector<vector<size_t>> end_kept;
        for (size_t piece = 0; piece < pieces.size(); ++piece) {
            // keep the piece on the end whose outer edges the paths cross most (the first such end on
            // ties). keeping its edges to two ends would close a cycle through both of them
            vector<pair<handle_t, int64_t>> end_coverage;
            for (size_t i : piece_outer_edges[piece]) {
                int64_t cov = coverage(graph->edge_handle(outer_edges[i].first, outer_edges[i].second));
                auto it = find_if(end_coverage.begin(), end_coverage.end(), [&](const pair<handle_t, int64_t>& end_cov) {
                    return end_cov.first == outer_edges[i].first;
                });
                if (it == end_coverage.end()) {
                    end_coverage.emplace_back(outer_edges[i].first, cov);
                } else {
                    it->second += cov;
                }
            }
            handle_t kept_end = max_element(end_coverage.begin(), end_coverage.end(),
                                            [](const pair<handle_t, int64_t>& a, const pair<handle_t, int64_t>& b) {
                                                return a.second < b.second;
                                            })->first;
            auto end_it = find(kept_ends.begin(), kept_ends.end(), kept_end);
            if (end_it == kept_ends.end()) {
                end_it = kept_ends.insert(kept_ends.end(), kept_end);
                end_pieces.emplace_back();
                end_kept.emplace_back();
            }
            size_t end_number = end_it - kept_ends.begin();
            end_pieces[end_number].push_back(piece);
            for (size_t i : piece_outer_edges[piece]) {
                if (outer_edges[i].first == kept_end) {
                    end_kept[end_number].push_back(i);
                } else {
                    clip_outer_edge(i);
                }
            }
        }
        kept_ends_count = kept_ends.size();

        for (size_t end_number = 0; end_number < kept_ends.size(); ++end_number) {
            // vg haplotypes needs the snarl tree's root chain to run from the reference end out to a tip. it can't
            // if what hangs off the end, or a dead-end branch of it, is all cycles: the chain can end in one of
            // those instead. so every dead end gets a tip. look at the node sides of all the pieces on the end:
            // each node joins its two sides, and each edge joins two sides. split that at its bridges, and the
            // parts at the leaves are the dead ends (all of it if there are no bridges). a dead end that is just
            // one side with no edges is a tip; any other has cycles, and gets a tip by cutting every edge on one
            // of its sides. to cut nothing off, that's a side whose only edge in a spanning tree is its node (the
            // tree prefers the edges paths cross most; a leaf of it in the dead end is such a side), and of those
            // the side whose edges paths cross least, then the one furthest into the dead end (cutting nearer the
            // way in can leave the rest as another dead end with cycles). a cut can still leave one, so repeat
            // until there are none. (the pieces on an end go together so that one with a tip counts for all of
            // them, as it would once a cut splits a piece into two on the same end)
            const vector<size_t>& kept = end_kept[end_number];
            vector<nid_t> end_nodes;
            for (size_t piece : end_pieces[end_number]) {
                end_nodes.insert(end_nodes.end(), pieces[piece].begin(), pieces[piece].end());
            }
            unordered_map<nid_t, size_t> piece_index;
            for (size_t k = 0; k < end_nodes.size(); ++k) {
                piece_index[end_nodes[k]] = k;
            }
            // vertex 2k is the left side of the kth node and 2k + 1 its right side, and the last vertex stands for
            // the kept end's outer side, which is all a live edge can leave the pieces to
            size_t end_vertex = 2 * end_nodes.size();
            function<size_t(const handle_t&, bool)> side_of = [&](const handle_t& handle, bool right) {
                auto it = piece_index.find(graph->get_id(handle));
                return it == piece_index.end() ? end_vertex : 2 * it->second + (right != graph->get_is_reverse(handle) ? 1 : 0);
            };
            bool made_tip = false;
            while (true) {
                // the live edges, as (coverage, edge, side, side), well covered first
                vector<tuple<int64_t, edge_t, size_t, size_t>> piece_edges;
                unordered_set<edge_t> seen;
                for (nid_t node_id : end_nodes) {
                    handle_t handle = graph->get_handle(node_id);
                    for (bool go_left : {false, true}) {
                        graph->follow_edges(handle, go_left, [&](handle_t other) {
                            edge_t edge = go_left ? graph->edge_handle(other, handle) : graph->edge_handle(handle, other);
                            if (!edges_to_delete.count(edge) && seen.insert(edge).second) {
                                if (go_left) {
                                    piece_edges.emplace_back(coverage(edge), edge, side_of(other, true), side_of(handle, false));
                                } else {
                                    piece_edges.emplace_back(coverage(edge), edge, side_of(handle, true), side_of(other, false));
                                }
                            }
                        });
                    }
                }
                sort(piece_edges.begin(), piece_edges.end(), [&](const tuple<int64_t, edge_t, size_t, size_t>& a,
                                                                 const tuple<int64_t, edge_t, size_t, size_t>& b) {
                    if (get<0>(a) != get<0>(b)) {
                        return get<0>(a) > get<0>(b);
                    }
                    return edge_key(graph, get<1>(a)) < edge_key(graph, get<1>(b));
                });
                // the joins: the edges, then the nodes, numbered after them
                size_t join_count = piece_edges.size() + end_nodes.size();
                auto join_sides = [&](size_t j) {
                    return j < piece_edges.size() ? make_pair(get<2>(piece_edges[j]), get<3>(piece_edges[j])) :
                        make_pair(2 * (j - piece_edges.size()), 2 * (j - piece_edges.size()) + 1);
                };

                // the spanning tree, which takes every node first
                structures::UnionFind tree_components(end_vertex + 1, false);
                for (size_t k = 0; k < end_nodes.size(); ++k) {
                    tree_components.union_groups(2 * k, 2 * k + 1);
                }
                vector<bool> in_tree(piece_edges.size(), false);
                for (size_t e = 0; e < piece_edges.size(); ++e) {
                    if (tree_components.find_group(get<2>(piece_edges[e])) != tree_components.find_group(get<3>(piece_edges[e]))) {
                        tree_components.union_groups(get<2>(piece_edges[e]), get<3>(piece_edges[e]));
                        in_tree[e] = true;
                    }
                }

                // find the bridges, with a depth first search from the end (self loops can't be bridges)
                vector<vector<pair<size_t, size_t>>> adjacent(end_vertex + 1);
                for (size_t j = 0; j < join_count; ++j) {
                    pair<size_t, size_t> sides = join_sides(j);
                    if (sides.first != sides.second) {
                        adjacent[sides.first].emplace_back(sides.second, j);
                        adjacent[sides.second].emplace_back(sides.first, j);
                    }
                }
                vector<bool> is_bridge(join_count, false);
                size_t bridge_count = 0;
                vector<size_t> order(end_vertex + 1, 0), low(end_vertex + 1, 0);
                size_t visited = 0;
                // (vertex, the join it was reached by, the next adjacency to look at)
                vector<tuple<size_t, size_t, size_t>> search = {make_tuple(end_vertex, numeric_limits<size_t>::max(), 0)};
                order[end_vertex] = low[end_vertex] = ++visited;
                while (!search.empty()) {
                    size_t v = get<0>(search.back());
                    if (get<2>(search.back()) < adjacent[v].size()) {
                        pair<size_t, size_t> next = adjacent[v][get<2>(search.back())++];
                        if (next.second == get<1>(search.back())) {
                            continue;
                        }
                        if (order[next.first]) {
                            low[v] = min(low[v], order[next.first]);
                        } else {
                            order[next.first] = low[next.first] = ++visited;
                            search.emplace_back(next.first, next.second, 0);
                        }
                    } else {
                        size_t j = get<1>(search.back());
                        search.pop_back();
                        if (!search.empty()) {
                            size_t u = get<0>(search.back());
                            low[u] = min(low[u], low[v]);
                            if (low[v] > order[u]) {
                                is_bridge[j] = true;
                                ++bridge_count;
                            }
                        }
                    }
                }

                // the parts the bridges join, how many bridges each has, and whether each has an edge (if
                // not, it's a lone side with no edges: a tip)
                structures::UnionFind parts(end_vertex + 1, false);
                for (size_t j = 0; j < join_count; ++j) {
                    if (!is_bridge[j]) {
                        pair<size_t, size_t> sides = join_sides(j);
                        parts.union_groups(sides.first, sides.second);
                    }
                }
                vector<size_t> part_bridges(end_vertex + 1, 0);
                vector<bool> part_has_edge(end_vertex + 1, false);
                for (size_t j = 0; j < join_count; ++j) {
                    pair<size_t, size_t> sides = join_sides(j);
                    if (is_bridge[j]) {
                        ++part_bridges[parts.find_group(sides.first)];
                        ++part_bridges[parts.find_group(sides.second)];
                    } else if (j < piece_edges.size()) {
                        part_has_edge[parts.find_group(sides.first)] = true;
                    }
                }
                size_t end_part = parts.find_group(end_vertex);
                auto is_looped = [&](size_t part) {
                    return part_has_edge[part] && (part == end_part ? bridge_count == 0 : part_bridges[part] == 1);
                };

                // how far into its dead end each side is, in joins from the side the way in comes to
                vector<size_t> depth(end_vertex + 1, numeric_limits<size_t>::max());
                vector<size_t> queue;
                if (is_looped(end_part)) {
                    depth[end_vertex] = 0;
                    queue.push_back(end_vertex);
                }
                for (size_t j = 0; j < join_count; ++j) {
                    if (is_bridge[j]) {
                        pair<size_t, size_t> sides = join_sides(j);
                        for (size_t side : {sides.first, sides.second}) {
                            if (is_looped(parts.find_group(side)) && depth[side] != 0) {
                                depth[side] = 0;
                                queue.push_back(side);
                            }
                        }
                    }
                }
                for (size_t q = 0; q < queue.size(); ++q) {
                    for (const pair<size_t, size_t>& next : adjacent[queue[q]]) {
                        if (!is_bridge[next.second] && depth[next.first] == numeric_limits<size_t>::max()) {
                            depth[next.first] = depth[queue[q]] + 1;
                            queue.push_back(next.first);
                        }
                    }
                }

                // the side to cut in each dead end with cycles
                map<size_t, tuple<int64_t, size_t, vector<edge_t>>> cuts;
                unordered_set<size_t> looped_parts;
                vector<int64_t> side_cost(end_vertex, 0);
                vector<bool> side_in_tree(end_vertex, false);
                vector<vector<edge_t>> side_edges(end_vertex);
                for (size_t e = 0; e < piece_edges.size(); ++e) {
                    for (size_t side : {get<2>(piece_edges[e]), get<3>(piece_edges[e])}) {
                        if (side != end_vertex && (side_edges[side].empty() || side_edges[side].back() != get<1>(piece_edges[e]))) {
                            side_edges[side].push_back(get<1>(piece_edges[e]));
                            side_cost[side] += get<0>(piece_edges[e]);
                            side_in_tree[side] = side_in_tree[side] || in_tree[e];
                        }
                    }
                }
                // cheapest first, then furthest in, then lowest node id
                auto side_order = [&](size_t side) {
                    return make_tuple(side_cost[side], -(int64_t)depth[side], end_nodes[side / 2]);
                };
                for (size_t side = 0; side < end_vertex; ++side) {
                    size_t part = parts.find_group(side);
                    if (!is_looped(part)) {
                        continue;
                    }
                    looped_parts.insert(part);
                    auto it = cuts.find(part);
                    if (!side_in_tree[side] && !side_edges[side].empty() &&
                        (it == cuts.end() || side_order(side) < side_order(get<1>(it->second)))) {
                        cuts[part] = make_tuple(side_cost[side], side, side_edges[side]);
                    }
                }
                assert(cuts.size() == looped_parts.size());
                if (cuts.empty()) {
                    break;
                }
                for (const auto& part_cut : cuts) {
                    for (const edge_t& edge : get<2>(part_cut.second)) {
                        edges_to_delete.insert(edge);
                    }
                }
                made_tip = true;
            }
            if (made_tip) {
                ++looped_end_count;
                for (size_t p : outer_edge_paths[kept.front()]) {
                    path_clipped[p] = true;
                }
            }

            kept_piece_count += end_pieces[end_number].size();
            for (size_t i : kept) {
                if (!edges_to_delete.count(graph->edge_handle(outer_edges[i].first, outer_edges[i].second))) {
                    ++kept_edge_count;
                }
            }
            kept_node_count += end_nodes.size();
            for (nid_t node_id : end_nodes) {
                kept_bp += graph->get_length(graph->get_handle(node_id));
            }
        }
    }

    // just for logging
    unordered_map<string, size_t> clip_counts;

    if (verbose) {
        if (keep_connected) {
            cerr << "[vg-clip]: Keeping " << kept_edge_count << " edges that attach " << kept_piece_count << " pieces ("
                 << kept_node_count << " nodes, " << kept_bp << " bp) to " << kept_ends_count
                 << " reference path ends, on " << looped_end_count
                 << " of which dead ends with no tips had a node side cut in each to make one" << endl;
        }
        cerr << "[vg-clip]: Clipping " << edges_to_delete.size() << " edges to stubbify "
             << count(path_clipped.begin(), path_clipped.end(), true) << " reference paths" << endl;
    }

    // delete the edges
    delete_nodes_and_chop_paths(graph, {}, edges_to_delete, min_fragment_len, verbose ? &clip_counts : nullptr);

    if (verbose) {
        for (const auto& kv : clip_counts) {
            cerr << "[vg-clip]: Ref path stubbification creating " << kv.second << " fragments from path " << kv.first << endl;
        }
        clip_counts.clear();
    }
}

}
