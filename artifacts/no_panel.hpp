#ifndef VG_NO_PANEL_HPP_INCLUDED
#define VG_NO_PANEL_HPP_INCLUDED

#include <cstddef>
#include <cstdint>
#include <string>
#include <unordered_map>
#include <vector>

#include "Variant.h"

#include "../src/handle.hpp"
#include "../src/sorted_vcf_writer.hpp"
#include "ploidy_regions.hpp"
#include "reference_path_table.hpp"

namespace vg::multipass {

using namespace std;

/// The GBWT tag that lists the stretches of the reference over which the sampled graph carries
/// only reference sequence and no panel haplotype has that sequence across the stretch. A panel
/// haplotype may be present there but left out of the sample, or differ from the reference.
constexpr const char* REFERENCE_ONLY_TAG = "reference_only";

/// The FILTER of a record in such a stretch, and of the block record of the stretch.
constexpr const char* NO_PANEL_FILTER = "nopanel";

/// One stretch the tag lists: bases [start, end) of the path `path`, 0-based.
struct ReferenceOnlyStretch {
    string path;
    size_t start = 0;
    size_t end = 0;
};

/**
 * Parse the value of the `reference_only` tag: comma-separated `<path name>:<start>-<end>`, each
 * a 0-based half-open stretch of the named path. An empty value lists nothing.
 *
 * @throws std::invalid_argument naming the entry, where an entry has no ':' and '-', its offsets
 * are not whole numbers, or its end is not past its start.
 */
vector<ReferenceOnlyStretch> parse_reference_only(const string& value);

/**
 * The stretches of the `reference_only` tag that lie on the reference paths being called,
 * placed on the VCF's contigs. Over each, the sampled graph carries only reference sequence and no
 * panel haplotype has that sequence across it, so the panel gives no support there and a call
 * rests on the reads alone.
 *
 * A stretch names a path by its name, which may carry a subrange; its offsets are along that
 * path. It is clipped to each called path of the same base path, and placed as that path's
 * records are: the subrange start and the path's offset are added. A stretch on no called path is
 * dropped.
 *
 * It does not change once built, so threads can share it.
 */
class NoPanelMarks {
public:
    /// One stretch on one called path.
    struct Block {
        /// The called path, and the offset along it of the stretch's first base.
        path_handle_t path;
        size_t along = 0;
        /// The record's contig, and the POS of its first and last base, 1-based.
        string contig;
        int64_t first = 0;
        int64_t last = 0;
    };

    NoPanelMarks() = default;

    /// Place `stretches` on the paths of `graph` that `ref_paths` lists.
    NoPanelMarks(const vector<ReferenceOnlyStretch>& stretches,
                 const PathPositionHandleGraph& graph, const ReferencePathTable& ref_paths);

    /// The blocks, sorted by contig and POS.
    const vector<Block>& blocks() const { return placed; }

    /// Return whether any of the bases `first` to `last` (1-based, inclusive) on `contig` lies in
    /// a block.
    bool covers(const string& contig, int64_t first, int64_t last) const;

    /// Add the FILTER `nopanel` to a record whose reference span, POS to POS + length of REF - 1,
    /// overlaps a block: in place of PASS or a missing FILTER, or after its other filters.
    void mark(vcflib::Variant& record) const;

    /// Add to `output` the header lines of the block records and of FILTER `nopanel`.
    static void add_header_lines(SortedVCFWriter& output);

    /// Add to `output` the block records of each stretch: one for each run of constant ploidy in it,
    /// with a missing genotype at that ploidy, except a run of ploidy 0, which gets none.
    void write_blocks(const PathPositionHandleGraph& graph, const ReferencePathTable& ref_paths,
                      const PloidyRegions& ploidy_regions, SortedVCFWriter& output) const;

private:
    vector<Block> placed;
    /// The [first, last] POS of the blocks on each contig, sorted and not overlapping.
    unordered_map<string, vector<pair<int64_t, int64_t>>> by_contig;
};

}

#endif
