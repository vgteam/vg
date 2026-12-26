#ifndef VG_CONTIG_ROW_WRITER_HPP_INCLUDED
#define VG_CONTIG_ROW_WRITER_HPP_INCLUDED

/** \file contig_row_writer.hpp
 *
 * The writer of the rows of one contig of the mosaic file.
 */

#include <algorithm>
#include <cstdint>
#include <limits>
#include <ostream>
#include <span>
#include <string>
#include <unordered_set>
#include <utility>
#include <vector>

#include "mosaic_writer.hpp"
#include "called_paths.hpp"
#include "linkage_collector.hpp"
#include "panel_lookup.hpp"
#include "panel_walker.hpp"
#include "../src/handle.hpp"

namespace vg::multipass {

using namespace std;

using PhaseCall = LinkageCollector::PhaseCall;

/// What a strand holds at a site. A run is cut where the kind changes, so each row has one kind.
enum class StrandKind {
    /// The strand's allele, on a panel haplotype the linkage model named.
    Carried,
    /// Nothing. The strand is the other strand of a nested ploidy-1 site, whose parent allele
    /// bypasses the site.
    Empty,
    /// Sequence the panel cannot attribute to a haplotype.
    Unexplained
};

/// Return the panel haplotype that strand 0 or 1 copies at a site, or NO_HAPLOTYPE.
size_t strand_haplotype(const PhaseCall& call, int strand);

/// Return what strand 0 or 1 holds at a site.
StrandKind strand_kind(const PhaseCall& call, int strand);

/// What the `A` rows are written from, for one contig.
struct ExactInputs {
    /// The phase call of every genotyped site of the contig, with or without a VCF line, in
    /// reference order.
    std::span<const PhaseCall> genotyped;
    /// What each strand carries at each top-level site.
    const StrandAlleles* alleles = nullptr;
    /// The graph, for the sequences of nodes.
    const HandleGraph* graph = nullptr;
    /// Where to put the strands' phased stretches, or null for none, and the records whose
    /// genotypes are not phased.
    vector<CalledPath>* called = nullptr;
    const unordered_set<size_t>* unphased = nullptr;
};

/**
 * One strand's walk through the graph as its `H` rows spell it: the visit of each node, in walk
 * order.
 *
 * The rows of one fragment that join on a shared node are one piece of the walk. A stretch of the
 * walk lies in one piece.
 */
class RowVisits {
public:
    static constexpr uint32_t NO_VISIT = std::numeric_limits<uint32_t>::max();

    /// One crossing of a site: the visits of its two bound nodes, in walk order.
    using Crossing = pair<uint32_t, uint32_t>;

    /// Forget the walk.
    void clear() {
        node.clear();
        piece.clear();
        piece_fragment.clear();
        index.clear();
    }

    /// Add the walk of an `H` row of fragment `fragment`.
    ///
    /// The row joins the row before it where the two are in one fragment and share the node
    /// they meet at, which is then one visit.
    void append_row(size_t fragment, const vector<gbwt::node_type>& row_nodes) {
        const bool joins = !node.empty() && piece_fragment.back() == fragment
                           && node.back() == row_nodes.front();
        if (!joins) {
            piece_fragment.push_back(fragment);
        }
        node.insert(node.end(), row_nodes.begin() + (joins ? 1 : 0), row_nodes.end());
        piece.resize(node.size(), (uint32_t)(piece_fragment.size() - 1));
    }

    /// Index the visits by node. Call it once, after the last `append_row`.
    void index_visits() {
        index.reserve(node.size());
        for (uint32_t visit = 0; visit < node.size(); ++visit) {
            index.emplace_back(node[visit], visit);
        }
        std::ranges::sort(index);
    }

    /// Count the visits.
    size_t size() const { return node.size(); }

    /// Return the oriented node of visit `visit`.
    gbwt::node_type node_at(uint32_t visit) const { return node[visit]; }

    /// Return the fragment of the row that visit `visit` is from.
    size_t fragment_of(uint32_t visit) const { return piece_fragment[piece[visit]]; }

    /// List the stretches of the walk that run from oriented node `from` to the next visit of
    /// oriented node `to`, without coming back to `from`'s node on the way, in walk order. With
    /// `to` equal to `from`, they are the visits of that node.
    vector<Crossing> crossings(gbwt::node_type from, gbwt::node_type to) const {
        vector<Crossing> found;
        for (uint32_t start = next_visit(from, 0); start != NO_VISIT;
             start = next_visit(from, start + 1)) {
            const uint32_t end = from == to ? start : next_visit(to, start + 1);
            if (end == NO_VISIT || piece[end] != piece[start]) {
                continue;
            }
            if (from == to
                || std::min(next_visit(from, start + 1),
                            next_visit(gbwt::Node::reverse(from), start + 1)) > end) {
                found.emplace_back(start, end);
            }
        }
        return found;
    }

    /// Return whether the walk takes exactly `walk` over a crossing.
    bool spells(const Crossing& crossing, std::span<const gbwt::node_type> walk) const {
        return crossing.second - crossing.first + 1 == walk.size()
               && std::equal(walk.begin(), walk.end(), node.begin() + crossing.first);
    }

private:
    /// Return the first visit of oriented node `visited` at or after visit `from`, or NO_VISIT.
    uint32_t next_visit(gbwt::node_type visited, uint32_t from) const {
        const auto found = std::ranges::lower_bound(index, make_pair(visited, from));
        return found != index.end() && found->first == visited ? found->second : NO_VISIT;
    }

    /// The oriented node of each visit.
    vector<gbwt::node_type> node;
    /// The piece of the walk each visit is in.
    vector<uint32_t> piece;
    /// The fragment of each piece.
    vector<size_t> piece_fragment;
    /// The visits, as (node, visit), sorted.
    vector<pair<gbwt::node_type, uint32_t>> index;
};

/**
 * A writer of one contig's mosaic rows.
 *
 * It cuts each strand's sites into runs on one panel haplotype, and writes each run as one row
 * per GBWT fragment, since a row's one GBWT position must reach the whole row. It carries the
 * walk from one row of a strand to the next, so that consecutive rows join on the same oriented
 * node and the strand reads as one walk.
 *
 * A contig's rows depend only on its own sites, so each contig can get its own writer on its
 * own thread.
 */
class ContigRowWriter {
public:
    /// Prepare to write the rows of strand `strand` (0 or 1) of `sites`, one contig's phase calls
    /// in reference order, to `out`. `reference_hap` is the reference's index in the panel, or NO_HAPLOTYPE.
    ///
    /// The strand's `A` rows are written after its `H` rows, from `exact`.
    ContigRowWriter(std::span<const PhaseCall> sites, const PanelLookup& panel,
                    size_t reference_hap, const MosaicParams& params, MosaicCounters& counters,
                    ostream& out, const ExactInputs& exact, int strand)
        : sites(sites), walk(panel), reference_hap(reference_hap), params(params),
          counters(counters), out(out), exact(exact), strand(strand) {}

    /// Write the strand's rows, or nothing where the contig does not have the strand.
    void write();

    /// The number of rows written.
    size_t rows_written() const { return total_rows; }

    /// The number of rows written that name no haplotype.
    size_t unexplained_rows() const { return unexplained; }

private:
    /// How a row ends against the next run, and the reference fill written after it.
    struct RowEnd {
        /// The node the row's walk ends at.
        int64_t to_node = 0;
        /// The node a reference fill after the row ends at, or -1 for no fill.
        int64_t fill_to = -1;
        /// The reference positions written for the fill.
        size_t fill_from_position = 0;
        size_t fill_to_position = 0;
        /// True when nothing crosses from this row to the next, so the next row starts a new
        /// fragment.
        bool gap_open = false;
    };

    /// The walk found for a row.
    struct RowWalk {
        /// The row's GBWT position, or invalid when the row cannot be walked.
        gbwt::edge_type position = gbwt::invalid_edge();
        /// The oriented node where the walk ends.
        gbwt::node_type end = gbwt::ENDMARKER;
        /// True when the row is walked on the reference in place of its own haplotype.
        bool as_ref = false;
        bool walkable = false;
        /// True when the row is walked against the direction the previous row arrived in.
        bool direction_broken = false;
    };

    /// Return the phase call of site `pos` of the current strand's sites.
    const PhaseCall& site(size_t pos) const { return sites[strand_sites[pos]]; }

    /// Return the name of panel haplotype `hap`, or "?" for an index with no name.
    string haplotype_name(size_t hap) const {
        return hap < params.haplotype_names.size() ? params.haplotype_names[hap] : string("?");
    }

    /// Return the number of strands to write: 1 on a haploid contig, where a second would claim
    /// a copy the sample lacks, and 2 otherwise.
    int strand_count() const;

    /// Fill `strand_sites` with the sites the current strand's rows cover.
    void collect_strand_sites();

    /// Write the current strand's rows, one run of one haplotype and kind at a time.
    void write_runs();

    /// Write the run over sites [from, to] of the strand on haplotype `hap`, as one row per GBWT
    /// fragment.
    void write_span(size_t from, size_t to, size_t hap);

    /// Write a run on haplotype `hap` whose first site the haplotype does not reach. The sites
    /// up to the first one it reaches become a row with no position, and the rest is written as
    /// its own run.
    void write_clipped_span(size_t from, size_t to, size_t hap);

    /// Return the last site in [from, to) on the GBWT sequence `sequence` of haplotype `hap`,
    /// given that `from` is on it and `to` is not.
    size_t last_site_on_sequence(size_t from, size_t to, size_t hap, gbwt::size_type sequence);

    /// Write sites [a_idx, b_idx] of the strand as one row on haplotype `hap`, starting from GBWT
    /// position `position`, followed by any reference fill to the next row.
    void write_row(size_t a_idx, size_t b_idx, size_t hap, gbwt::edge_type position);

    /// Decide where the row ending at site `b_idx` ends, given the next site of the strand.
    ///
    /// A row normally ends where the next one begins, so that the stretch between their sites is
    /// covered. Where the row's haplotype cannot be followed there, the next row's start may move
    /// back instead (`pending_from_node`), or a reference fill closes the gap, or the gap is left.
    RowEnd plan_row_end(size_t b_idx, size_t hap, gbwt::edge_type position);

    /// Return whether haplotype `hap`, at GBWT position `position`, reaches the start of site
    /// `next` on the same GBWT sequence, in the direction the next row's haplotype passes it.
    bool extends_right(const PhaseCall& next, size_t hap, gbwt::edge_type position);

    /// Try to start the next row, on haplotype `next_hap`, back at the end node of site `b`,
    /// which this row's haplotype `hap` passes in the same direction. Return true on success.
    bool extend_left(const PhaseCall& b, int64_t next_start, size_t hap, size_t next_hap);

    /// Plan a reference fill from the end of site `b` to the start of site `next`, in `end`, if
    /// the reference crosses that stretch on one GBWT sequence.
    void plan_reference_fill(const PhaseCall& b, const PhaseCall& next, RowEnd& end);

    /// Find the walk of a row from `from_node` to `to_node` on haplotype `hap`.
    ///
    /// The row is walked on its haplotype in the carried direction if it can be. Failing that,
    /// with gap patching on, it is walked on the reference. As a last resort, each is tried
    /// against the carried direction, which happens at an inversion.
    RowWalk find_row_walk(size_t hap, int64_t from_node, int64_t to_node);

    /// Try to walk haplotype `h` from `from_node` to `to_node`, setting `row`'s position and end
    /// on success.
    ///
    /// Where the previous row ended at `from_node`, the walk starts in the direction it arrived
    /// in, unless `ignore_carry` is set. Otherwise both orientations of `from_node` are tried,
    /// forward first.
    bool start_and_walk(size_t h, int64_t from_node, int64_t to_node, bool ignore_carry,
                        RowWalk& row);

    /// Mark `row` as broken if it starts against the carried direction, which it can only do
    /// where `carry_applies`.
    void check_direction(RowWalk& row, bool carry_applies);

    /// Print the row from site `a` to site `b`, starting at `from_node`, which covers
    /// `site_count` sites.
    void print_row(const PhaseCall& a, const PhaseCall& b, int64_t from_node, size_t hap,
                   const RowWalk& row, size_t site_count);

    /// Write the reference fill `end` plans after the row from site `a` to site `b`, or count a
    /// gap if the reference cannot be walked from where the row ended.
    void write_reference_fill(const PhaseCall& a, const PhaseCall& b, const RowEnd& end);

    /// Add the walk of the `H` row just printed, which starts at `position` and ends at oriented
    /// node `end`, to `visits`.
    void note_row(gbwt::edge_type position, gbwt::node_type end);

    /// Write the current strand's `A` rows.
    ///
    /// A top-level snarl gets a row where the strand's walk through it, or the bases of a step
    /// of that walk, are not what `visits` has between the snarl's bounds. A node of the
    /// top-level chain gets a row where the strand's edit sites change its bases.
    void write_allele_rows();

    /// An `A` row to print, with the visit its walk starts at.
    using AlleleRow = pair<uint32_t, string>;

    /// A walk with bases put on a stretch of `visits`, from visit `first` to visit `last`, as
    /// an `A` row puts it there.
    struct Put {
        uint32_t first;
        uint32_t last;
        vector<gbwt::node_type> walk;
        vector<StrandAlleles::StepBases> changed;
    };

    /// Rebuild the current strand from `visits` with `puts` on it, as a reader of the file
    /// rebuilds it, and add its phased stretches to `exact.called`.
    void add_called_paths(vector<Put>& puts);

    /// Add an `A` row that puts `walk`, with the bases `changed` gives, on the crossings
    /// `found`, for each fragment that has a crossing the row changes.
    ///
    /// @return The number of rows added.
    size_t add_allele_rows(const vector<RowVisits::Crossing>& found,
                           std::span<const gbwt::node_type> walk,
                           std::span<const StrandAlleles::StepBases> changed,
                           vector<AlleleRow>& rows);

    /// The contig's phase calls, in reference order.
    std::span<const PhaseCall> sites;
    /// Finds and follows haplotypes in the panel's GBWT, with caches for this contig only.
    PanelWalker walk;
    /// The reference's index in the panel, or NO_HAPLOTYPE.
    size_t reference_hap;
    const MosaicParams& params;
    MosaicCounters& counters;
    /// Where the contig's rows go.
    ostream& out;
    /// What the `A` rows are written from.
    const ExactInputs& exact;
    /// The strand to write, 0 or 1. A strand's rows depend only on its own sites, so each strand
    /// has a writer of its own.
    int strand;
    /// The current strand's walk, as its `H` rows spell it.
    RowVisits visits;
    size_t total_rows = 0;
    size_t unexplained = 0;

    /// The sites the strand's rows cover, as indices into `sites`, in reference order.
    vector<size_t> strand_sites;
    /// The strand's current fragment. (contig, strand, fragment) names one contiguous walk, which
    /// a loader makes into one path.
    size_t fragment = 0;
    /// The node the next row starts at, moved back by a left extension, or -1 if not moved.
    int64_t pending_from_node = -1;
    /// The GBWT position of the next row's moved start.
    gbwt::edge_type pending_from_pos = gbwt::invalid_edge();
    /// The oriented node this strand's walk has reached, or ENDMARKER when the walk is broken. It
    /// carries the walk's direction from one row to the next.
    gbwt::node_type carry = gbwt::ENDMARKER;
};

}

#endif
