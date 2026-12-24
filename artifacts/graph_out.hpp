#ifndef VG_GRAPH_OUT_HPP_INCLUDED
#define VG_GRAPH_OUT_HPP_INCLUDED

/** \file
 * The output graph, GAF and FASTA of `vg call` (`--graph-out`, `--gaf-out`, `--fasta-out`): the
 * input graph with the called strands as paths of a new sample, the input alignments tagged with
 * the strand of their read, and the bases of the called strands.
 */

#include <array>
#include <functional>
#include <map>
#include <memory>
#include <optional>
#include <ostream>
#include <string>
#include <string_view>
#include <unordered_map>
#include <vector>

#include <gbwt/gbwt.h>
#include <vg/vg.pb.h>

#include "../src/handle.hpp"
#include "materialized_site.hpp"
#include "mosaic_writer.hpp"
#include "reference_path_table.hpp"

namespace vg::multipass {

using namespace std;

/// Where and how to write the output graph, GAF and FASTA.
struct GraphOutParams {
    /// Where to write the graph as GFA, and the GAF, or empty for none.
    string graph_path;
    string gaf_path;
    /// Where to write the called strands as FASTA (`--fasta-out`), or empty for none.
    string fasta_path;
    /// Whether to split input nodes where a change begins or ends (`--graph-out-split`).
    bool split = false;
    /// Whether to write the graph BGZF-compressed, as by default, or as plain text
    /// (`--graph-out-uncompressed`).
    bool compress = true;
    /// The input alignments, which the GAF is written from.
    string reads_gaf;
    /// Whether to check the output graph and GAF (`--check-output`).
    bool check = false;

    bool enabled() const { return !graph_path.empty() || !gaf_path.empty() || !fasta_path.empty(); }
};

/**
 * The input graph with new nodes for what the called paths change, and the called paths as walks
 * of it.
 *
 * Every input node keeps its identifier, unless the graph is split. A step of a called path
 * whose bases are not its node's becomes new nodes with those bases, and bases a path has after a
 * step on no node become new nodes there. With `split`, an input node is cut where a change to
 * it begins and ends, so that a new node holds only the changed bases, and the pieces take new
 * identifiers. New identifiers follow the largest input one, pieces first, in the order of the
 * input nodes, then new nodes, in the order of the input node they replace or follow. Two
 * identical changes share their nodes. No node is longer than `max_node_length`.
 */
class OutputGraph {
public:
    /// The most bases a new node has.
    static constexpr size_t max_node_length = 1024;

    OutputGraph(const HandleGraph& graph, const vector<CalledPath>& paths, bool split);

    /// The walk of each called path, in the order given, as oriented nodes of the output graph.
    const vector<vector<gbwt::node_type>>& walks() const { return path_walks; }

    /// Append the oriented output nodes that spell oriented input node `visit` to `out`.
    void translate(gbwt::node_type visit, vector<gbwt::node_type>& out) const;

    /// Return whether the output graph has a node with ID `id`.
    bool has_node(nid_t id) const {
        return added.contains(id) || (graph.has_node(id) && !pieces_of.contains(id));
    }

    /// The length and the bases of an output node.
    size_t length(nid_t id) const;
    string sequence(nid_t id, bool reverse) const;

    /// The number of new nodes, pieces included, and of input nodes split.
    size_t new_nodes() const { return added.size(); }
    size_t split_nodes() const { return pieces_of.size(); }

    /**
     * Write the graph as GFA: the components of the input graph that the called paths enter,
     * with every path of `index` (the input graph's GBWT) in them as its own W- or P-line, the
     * new nodes, and each called path as a W-line of sample `sample` with haplotype strand + 1,
     * the contig, and its phase block as its start. The edges are those of the input graph,
     * those joining the pieces of a cut node, and those the called paths take besides.
     */
    void write_gfa(ostream& out, const gbwt::GBWT& index, const vector<CalledPath>& paths,
                   const string& sample) const;

    /// The bases to a line of the FASTA.
    static constexpr size_t fasta_line_length = 80;

    /**
     * Write each called path as a FASTA record, in the order given: the bases its walk spells,
     * under the name its W-line in `write_gfa` has as a path of a GBZ,
     * `<sample>#<strand + 1>#<contig>#<phase block>`. This is what `vg paths -F` writes for that
     * path of the graph `write_gfa` writes.
     */
    void write_fasta(ostream& out, const vector<CalledPath>& paths, const string& sample) const;

    /// Write each split input node and the output nodes that spell it, in order, one per line.
    void write_translation(ostream& out) const;

private:
    /// Return the cut of a changed step: the bases [p, length - s) of its node, along the node's
    /// forward strand, become the step's bases with p bases cut from the front and s from the
    /// back.
    pair<size_t, size_t> changed_part(const CalledPath::Step& step) const;

    /// Return the ids of the nodes that hold `bases`, made for `key` if new.
    const vector<nid_t>& nodes_for(const string& key) const { return made.at(key); }

    const HandleGraph& graph;
    /// Each split input node's pieces, in order along its forward strand.
    map<nid_t, vector<nid_t>> pieces_of;
    /// The bases of each new node, along its forward strand.
    unordered_map<nid_t, string> added;
    /// The new nodes made for each change, by a key naming the change.
    unordered_map<string, vector<nid_t>> made;
    vector<vector<gbwt::node_type>> path_walks;
};

/// The reads aligned to a strand's rebuilt allele at one top-level site.
struct RebuiltSiteReads {
    int strand = 0;
    /// The site's bound nodes, oriented as the strand passes them.
    gbwt::node_type start = 0;
    gbwt::node_type end = 0;
    shared_ptr<const RealignedReads> reads;
};

/**
 * Put `forward`, an alignment read forward along a sequence cut into nodes of
 * `RealignedReads::node_length` bases from ID 1, onto `walk`, whose bases from offset `shift` on
 * are that sequence.
 *
 * The read's bases that its edits match must be those of the walk.
 *
 * @return False where the alignment leaves the walk, or a matched base differs.
 */
bool place_on_walk(const Alignment& forward, int64_t shift, const vector<gbwt::node_type>& walk,
                   const function<string(nid_t, bool)>& sequence, Alignment& out);

/// Counts of the GAF writer.
struct GafCounts {
    size_t records = 0;
    size_t tagged = 0;
    size_t moved_reads = 0;
    size_t moved_records = 0;
    /// Reads at a rebuilt allele on their strand that were left as they were: the GAF has more
    /// than one record of the read, or its alignment could not be put on the path.
    size_t not_moved = 0;
    /// With `check`, the moved records that are not walks of the output graph or
    /// do not hold the bases their alignment to the allele aligned.
    size_t check_failed = 0;
};

/**
 * Write a file at `path` with `write`, BGZF-compressed if `compress`, and otherwise as it is.
 * The compressed file decompresses to the bytes the uncompressed one holds. Throw where the file
 * cannot be opened or written.
 */
void write_maybe_compressed(const string& path, bool compress,
                            const function<void(ostream&)>& write);

/**
 * Write every record of the GAF `in` to `out`, BGZF-compressed.
 *
 * A record whose read has a strand (`strand_of`, giving 0 or 1 and the PS) gets `HP:i:` (strand +
 * 1) and `PS:i:`. A read on the strand of a rebuilt allele in `rebuilt`, which was aligned to the
 * allele and has one record, is written as that alignment, put on the called path of that strand
 * in place of its record. With a split graph, each record's walk is given in the output nodes.
 *
 * With `check`, each moved record is checked against the output graph: each
 * mapping is on a node of it, within the node's bases, and the record aligns as many read bases
 * as its alignment to the allele did.
 */
GafCounts write_gaf(const string& in, const string& out, const OutputGraph& graph,
                    const vector<CalledPath>& paths, const vector<RebuiltSiteReads>& rebuilt,
                    const function<optional<pair<int, size_t>>(string_view)>& strand_of,
                    bool split, bool check);

/**
 * Return the bases a strand spells between a site's bound nodes, from the bases of each step of its
 * walk across the site, `steps`, and the bases of its two bound nodes. Bases the first step has
 * after its node's, as an insertion just after the start bound node, and bases the last step has
 * before its node's, are between them; a bound step whose bases do not keep its node's is left out
 * whole, so a change to the bound node itself, such as one of an edit site on it, is not.
 */
string bases_between_bounds(const vector<string>& steps, const string& start_node,
                            const string& end_node);

/**
 * Run the called paths of each strand of each contig to the two ends of the contig's reference
 * path: the first path of the strand takes the reference's steps before its first step, and the
 * last takes those after its last step. The strand is the reference there, before the contig's
 * first top-level site and after its last. A contig's reference path is the path of `ref_paths`
 * whose records are on the contig (`record_contig`), so `CHM13#0#chr1` for `chr1`. A path end is
 * left alone where its step is not on the reference path once, forward, or where the contig has
 * no reference path in `graph` or more than one.
 *
 * The paths of a strand of a contig must be in `paths` in reference order, as the mosaic gives
 * them.
 *
 * @return The number of path ends left alone.
 */
size_t run_to_reference_ends(const PathHandleGraph& graph, const ReferencePathTable& ref_paths,
                             vector<CalledPath>& paths);

/// What each strand spells across one top-level site, or one run of flat records, between its
/// start and end bound nodes (see `bases_between_bounds`), as the splicer spells it before the
/// records are written.
struct StrandAcross {
    gbwt::node_type start = 0;
    gbwt::node_type end = 0;
    array<optional<string>, 2> strands;
};

/**
 * Check the called paths against `across`: where a path takes a site's start bound node and then
 * its end bound node, either way round, the output graph's bases between the two must be what the
 * path's strand spells across the site. Count the sites compared in `compared`.
 *
 * @return A description of each failure.
 */
vector<string> check_graph_out(const OutputGraph& graph, const vector<CalledPath>& paths,
                               const HandleGraph& input, const vector<StrandAcross>& across,
                               size_t& compared);

}

#endif
