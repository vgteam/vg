#ifndef VG_DEPTH_HPP_INCLUDED
#define VG_DEPTH_HPP_INCLUDED

#include <iostream>
#include <algorithm>
#include <functional>
#include <cmath>
#include <limits>
#include <unordered_set>
#include <tuple>
#include "handle.hpp"
#include "statistics.hpp"
#include "packer.hpp"

namespace vg {
namespace algorithms {

using namespace std;

/// print path-name offset base-coverage for every base on a path (just like samtools depth)
/// ignoring things below min_coverage.  offsets are 1-based in output stream
void packed_depths(const Packer& packer, const string& path_name, size_t min_coverage, ostream& out_stream);

/// Estimate the coverage along a given reference path interval [start_step, end_plus_one_step)
/// Coverage is obtained only from positions along the path, and variation is not counted
/// Except if "include_deletions" is true, then reference path positions covered by a deletion edge
/// (which is contained in the bin) will get the deletion edge's coverage counted.
/// Other types of events (such as SNPs) can throw off coverage in similar ways but deletions tend to be bigger
/// (and easier to find), so we hope that counting them is enough.
/// If one wants to infer deletions from the coverage, obviously this should be false, but if looking for
/// a background coverage for genotyping, then setting it to true may be helpful
pair<double, double> packed_depth_of_bin(const Packer& packer, step_handle_t start_step, step_handle_t end_plus_one_step,
                                         size_t min_coverage, bool include_deletions);

/// Use all available threads to estimate the binned packed coverage of a path using above fucntion
/// Each element is a bin's 0-based open-ended interval in the path, and its coverage mean,variance. 
vector<tuple<size_t, size_t, double, double>> binned_packed_depth(const Packer& packer, const string& path_name, size_t bin_size,
                                                                  size_t min_coverage, bool include_deletions);

/// Use the above function to retrieve the binned depths of a list of paths, and store them indexed by start
/// coordinate.  If std_err is true, store <mean, stderr> instead of <mean, variance>
/// For each path, a series of indexes is computed, for bin sizes from min_bin_size, min_bin_size^(exp_growth_factor), etc.
using BinnedDepthIndex = unordered_map<string, map<size_t, map<size_t, pair<float, float>>>>;
BinnedDepthIndex binned_packed_depth_index(const Packer& packer,
                                           const vector<string>& path_names,
                                           size_t min_bin_size,
                                           size_t max_bin_size,
                                           double exp_growth_factor,
                                           size_t min_coverage,
                                           bool include_deletions,
                                           bool std_err);

/// Query index created above
pair<float, float> get_depth_from_index(const BinnedDepthIndex& depth_index, const string& path_name, size_t start_offset, size_t end_offset);

/// Return the mean and variance of node depth in a GAM or GAF file, over a random sample of the graph's nodes.
/// Sample each node with probability max_nodes / node count, or every node in a smaller graph, to keep memory down.
/// The depth of a node is the number of bases aligned to it divided by its length.
/// Leave out nodes with depth below min_coverage. If no node is left, both values are NaN.
/// The input_filename can be - for stdin
/// The stream is scanned in parallel with all threads
/// valid formats are "GAM" and "GAF"
pair<double, double> sample_mapping_depth(const HandleGraph& graph, const string& input_filename, size_t max_nodes, size_t random_seed, size_t min_coverage, size_t min_mapq, const string& format="GAM");

/// Path coverage of every node in a graph.
///
/// Without count_visits, a node's coverage is the number of paths that visit it, counting paths
/// that differ only in their subrange as one. With count_visits, it is the number of steps on it.
/// Paths of every sense count, haplotypes included.
///
/// Building it reads every step of every path, so build one and share it.
class NodePathCoverage {
public:
    NodePathCoverage(const PathHandleGraph& graph, bool count_visits);

    /// Return the coverage of the node with this ID, which must be a node of the graph.
    size_t coverage_of(nid_t node_id) const;

private:
    /// Return the index in counts of the node with this ID.
    size_t slot(nid_t node_id) const;

    /// The smallest node ID, which has slot 0 when counts are indexed by ID.
    nid_t min_id = 0;
    /// The slot of each node ID, if IDs are too sparse to index counts by ID - min_id. Empty otherwise.
    unordered_map<nid_t, size_t> sparse_slots;
    /// The coverage of each node, by slot.
    vector<uint32_t> counts;
};

/// print path-name offset base-coverage for every base on a path (just like samtools depth)
/// ignoring things below min_coverage.  offsets are 1-based in output stream
/// The coverage of a base is node_coverage's count for its node, minus one for this step.
/// node_coverage must be built from graph.
void path_depths(const PathHandleGraph& graph, const NodePathCoverage& node_coverage, const string& path_name,
                 size_t min_coverage, ostream& out_stream);

/// like packed_depth_of_bin (above), but use paths (as in path_depths) for measuring coverage
pair<double, double> path_depth_of_bin(const PathHandleGraph& graph, const NodePathCoverage& node_coverage,
                                       step_handle_t start_step, step_handle_t end_plus_one_step, size_t min_coverage);

vector<tuple<size_t, size_t, double, double>> binned_path_depth(const PathHandleGraph& graph, const NodePathCoverage& node_coverage,
                                                                const string& path_name, size_t bin_size, size_t min_coverage);

}
}

#endif
