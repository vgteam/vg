#ifndef VG_REGION_MARKS_HPP_INCLUDED
#define VG_REGION_MARKS_HPP_INCLUDED

/** \file
 * The table of reference stretches that the caller marks: those with no panel haplotype, the
 * rebuilt alleles that keep earlier-called bases, and the sites whose assembly is not used. It is
 * written as a regions file, and the VCF's INFO/FB is read from it.
 *
 * A `fill` row is one output haplotype whose allele at a site holds kept bases; its `length` and
 * `stretches` describe that allele, so two haplotypes that carry the same allele give two rows
 * with the same content but for `haplotype`.
 */

#include <cstddef>
#include <cstdint>
#include <optional>
#include <ostream>
#include <string>
#include <utility>
#include <vector>

#include "../src/handle.hpp"

namespace vg::multipass {

using namespace std;

/// The INFO field of a record with an assembled allele that gives, for each ALT, its bases that a
/// rebuilt allele keeps from the strand's earlier call.
constexpr const char* FILL_BASES_INFO = "FB";

/// Stretches of a sequence, each as 0-based half-open offsets in it, in order and not
/// overlapping.
using Stretches = vector<pair<size_t, size_t>>;

/**
 * Where a rebuilt allele keeps earlier-called bases: an allele assembled from the reads of a
 * strand is laid out from contigs, and where no contig is placed it keeps the bases the strand was
 * called as before ("fill").
 */
struct AlleleFill {
    /// The allele's length, between the site's bound nodes.
    size_t length = 0;
    /// The allele's stretches of fill.
    Stretches stretches;

    /// Return the number of fill bases.
    size_t bases() const;
};

/// What a mark says about its stretch.
enum class MarkKind {
    /// The graph's `reference_only` tag lists the stretch (see `NoPanelMarks`).
    nopanel,
    /// An output haplotype's allele at the site is a rebuilt allele that holds fill.
    fill,
    /// The site's reads were assembled and the result is not used.
    assembly_dropped
};

/// Return the name of `kind` as the regions file writes it.
const char* mark_kind_name(MarkKind kind);

/// One row of the table: a stretch of a VCF contig and what is marked on it.
struct RegionMark {
    /// The VCF contig, and the stretch as 0-based half-open positions on it, placed as the
    /// records are.
    string path;
    int64_t start = 0;
    int64_t end = 0;
    MarkKind kind = MarkKind::nopanel;
    /// Of a `fill` mark: the output haplotype (the field of the phased GT, written as
    /// `haplotype=`), and the fill of its allele.
    int strand = -1;
    AlleleFill fill;
    /// Of an `assembly_dropped` mark: why the assembly is not used.
    string reason;

    /**
     * Return the mark's detail column: `.` for `nopanel`;
     * `haplotype=H;length=L;fill=F;stretches=A-B,...` for `fill`, the stretches as 0-based
     * half-open offsets in the allele; `reason=R` for `assembly_dropped`.
     */
    string detail() const;
};

/// Return the number of the bases [begin, end) that lie in `stretches`.
size_t fill_bases_in(const Stretches& stretches, size_t begin, size_t end);

/**
 * Return the number of the bases of `alt`, an ALT of a site record, that lie in `fill`, where the
 * strand's allele as the record spells it before trimming is `spelled`: `before` bases of its start
 * bound, the allele of `fill.length` bases, and the end bound's bases. The alleles lost `trimmed`
 * bases from their start when they were trimmed. Return nothing where `alt` is not those bases of
 * `spelled`.
 */
optional<size_t> site_fill_bases(const string& spelled, size_t before, const AlleleFill& fill,
                                 int64_t trimmed, const string& alt);

/**
 * Return `site_fill_bases` for the strand whose walk across the site is `walk`, with the step
 * sequences `steps` (empty where the walk spells the allele): the allele as the record spells it
 * before trimming is the start bound's bases, the allele, and the end bound's. Return nothing
 * where the walk has no two bounds or its allele between them is not `fill.length` bases.
 */
optional<size_t> walk_fill_bases(const HandleGraph& graph, const vector<handle_t>& walk,
                                 const vector<string>& steps, const AlleleFill& fill,
                                 int64_t trimmed, const string& alt);

/// A site's reference allele as a stretch of a VCF contig, 0-based half-open.
struct ReferenceSpan {
    string contig;
    int64_t start = 0;
    int64_t end = 0;
};

/**
 * Return the stretch of the VCF contig that the reference allele of the site from `start` to
 * `end` covers, bound nodes included, placed on the path `path_name` as `place_record` places a
 * record, with `offset` added; or nothing where the path does not thread the site.
 */
optional<ReferenceSpan> reference_span(const PathPositionHandleGraph& graph, const handle_t& start,
                                       const handle_t& end, const string& path_name,
                                       int64_t offset);

/// Sort `marks` by path, start and kind name, then by end and detail, so that the order does
/// not depend on the order they were added in.
void sort_marks(vector<RegionMark>& marks);

/// Write `marks`, sorted, as a TSV with a `#` header line naming its columns: path, start
/// (0-based), end, kind and detail.
void write_marks(ostream& out, const vector<RegionMark>& marks);

}

#endif
