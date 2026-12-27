#ifndef VG_NESTED_RECORD_CHECK_HPP_INCLUDED
#define VG_NESTED_RECORD_CHECK_HPP_INCLUDED

/// \file nested_record_check.hpp
/// A check that the VCF lines on a contig spell each called strand when applied as written.

#include <array>
#include <cstdint>
#include <optional>
#include <string>
#include <vector>

#include "allele_splicer.hpp"
#include "edit_snarl_decomposition_overlay.hpp"
#include "staged_site.hpp"
#include "../src/handle.hpp"
#include "../src/sorted_vcf_writer.hpp"

namespace vg::multipass {

using namespace std;

/// A top-level site, or a run of flat records, at 1-based `position`: its reference bases from
/// the start bound node through the end bound node, and what each strand of its phase spells
/// there, if it crosses the site, and for a run, if the run's strands are ordered.
struct StrandRegion {
    string id;
    string contig;
    int64_t position = 0;
    string ref;
    array<optional<string>, 2> strands;
};

/// The fields of a VCF line that place and spell it: the REF allele, then each ALT, in `alleles`.
struct WrittenLine {
    string contig;
    int64_t position = 0;
    string id;
    vector<string> alleles;
    string gt;
    /// The route of each ALT through gRef fragments, from INFO/RT, or empty where the line has
    /// none.
    vector<string> routes;
};

/// Read a VCF line's contig, position, ID, alleles, INFO/RT and first sample's GT, the first
/// FORMAT key.
optional<WrittenLine> parse_written_line(const string& text);

/**
 * A check that the lines on each contig, applied exactly as written, spell each strand.
 *
 * For each strand, no two lines that give it an allele other than REF may change one base of the
 * contig. Applying the lines of a region in order to its reference bases must give the strand's
 * sequence there, and each line's REF must be the reference where it lies.
 *
 * A top-level edit site is a region of its own, which holds the lines of its ID, or of its ID
 * with an index appended. The sites spell the nodes that hold edit sites as the reference, and
 * any other line is in the site that starts last at or before it.
 *
 * A parent, a line with a route through gRef fragments (INFO/RT), is first put back, for each
 * strand with an ALT that has a route: in each piece `F:start-end@offset` of the route, the
 * bases of the ALT from `offset`, which are F's bases start to end, are changed by applying the
 * lines on contig F inside start-end that give the strand an allele, put back in turn where
 * they are parents. A line on a fragment is then part of the parent that applied it, and so
 * of the parent's region, and a line that no parent applies is in no region.
 */
struct NestedRecordCheck {
    vector<StrandRegion> regions;
    vector<StrandRegion> edit_sites;
    vector<WrittenLine> lines;

    /// Add the region of the top-level site `site`, or of the run of flat records that it is the
    /// first site of. Call it before the site is rendered, which frees its alleles. The strands of
    /// a run whose records are unphased are unordered.
    void add_site(const PathPositionHandleGraph& graph, const EditSnarlDecompositionOverlay& sites,
                  const AlleleSplicer& splicer, const StagedSite& site);

    /// Check that the lines of `output` apply to the reference bases of each region to spell each
    /// strand there, and report what was found on stderr.
    void check_output(const SortedVCFWriter& output);

    /// Return one entry per failed region: its ID, place, strand and reason. Count the regions
    /// with no phase, which are not checked, in `unphased`.
    vector<string> check(size_t& unphased) const;
};

}

#endif
