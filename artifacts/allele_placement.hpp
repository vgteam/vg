#ifndef VG_ALLELE_PLACEMENT_HPP_INCLUDED
#define VG_ALLELE_PLACEMENT_HPP_INCLUDED

/** \file
 * Placing a new allele of a site on the walk a strand is called with: the walk, with changes to
 * the bases of its steps so that it spells the allele.
 */

#include <cstddef>
#include <optional>
#include <string>
#include <vector>

#include "../src/handle.hpp"
#include "materialized_site.hpp"
#include "string_aligner.hpp"

namespace vg::multipass {

using namespace std;

/// The k-mers that can anchor an alignment of two strings: those of `kmer` bases, at most 32,
/// that occur in each string at most `most` times.
struct AnchorPass {
    size_t kmer;
    size_t most;
};

/// How an allele is aligned to the bases of a walk.
struct PlacementParams {
    /// The k-mers that anchor the alignment, and those that anchor it where the ones before find
    /// no anchor.
    vector<AnchorPass> passes{{31, 1}, {15, 1}, {15, 4}};
    /// The aligner of the bases between two anchors. The costs, and the most cells of a band,
    /// are those the flat-record writer aligns with (see `BlockRecordWriter::flat_aligner` and
    /// `BlockRecordWriter::flat_wide_cells`).
    StringAlignerParams aligner{.mismatch = 40,
                                .gap_open = 78,
                                .gap_extend = 7,
                                .long_gap_open = 162,
                                .long_gap_extend = 3,
                                .max_cells = (size_t)1 << 29};
};

/// An allele placed on a walk.
struct Placement {
    /// The changes to the steps of the walk that make it spell the allele (see
    /// `CandidateAlleles::edits`).
    vector<AlleleEdit> edits;
    /// The alignment of the bases the walk has between its bounds to the allele.
    vector<AlignmentRun> runs;
    /// The number of exact matches that anchor the alignment.
    size_t anchors = 0;
    /// The number of stretches between anchors that did not fit the aligner and are one change.
    size_t unaligned = 0;
};

/**
 * Align all of `first` to all of `second`, for strings too long for one alignment.
 *
 * The k-mers of the first anchoring pass that both strings have are matched, and the longest
 * chain of the matches in the order of both strings is kept. Matches that touch or overlap on one
 * diagonal are one anchor. The bases between two anchors, and before the first and after the
 * last, are aligned with `params.aligner`. A stretch whose alignment does not fit the aligner's
 * limits is anchored again by the k-mers within it. Two strings with no anchor are aligned with
 * the aligner, or anchored by the next pass of k-mers that occur once. Where none is left, the
 * shorter is aligned at one end of the longer, the rest of the longer being one gap; where that
 * does not fit they are anchored by the next pass, of k-mers that can occur more than once, and
 * otherwise they are a deletion of the bases of `first` and an insertion of those of `second`.
 * Gaps are then moved left (see `left_align_gaps`).
 *
 * @param counts If not null, gets the anchors and the stretches that are one change, and the
 * runs.
 * @return The runs of the alignment, from the start of both strings to their ends.
 */
/// Return the offsets in `first` and `second` of the matches of the k-mers of `pass` that both
/// have, as the longest chain of them that goes forward in both, in order.
vector<pair<uint32_t, uint32_t>> chained_matches(const string& first, const string& second,
                                                 const AnchorPass& pass);

vector<AlignmentRun> align_anchored(const string& first, const string& second,
                                    const PlacementParams& params, Placement* counts = nullptr);

/**
 * Place `allele`, the bases a new allele has between a site's two bounds, on `walk`, the walk
 * a strand is called with across the site.
 *
 * The bases of the nodes of `walk` between its first and last steps are aligned to `allele`
 * with `align_anchored`, and each difference becomes changes to the steps holding its bases, as
 * in `add_walk_allele`. The bound nodes keep their bases unless `walk` has none between them.
 *
 * @return Nothing if `walk` does not start on `start` and end on `end`, has fewer than two steps,
 * starts and ends on one node, or does not spell `allele` with the changes.
 */
optional<Placement> place_on_called_walk(const HandleGraph& graph, const Traversal& walk,
                                         const handle_t& start, const handle_t& end,
                                         const string& allele,
                                         const PlacementParams& params = PlacementParams());

}

#endif
