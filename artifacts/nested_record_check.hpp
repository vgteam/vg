#ifndef VG_NESTED_RECORD_CHECK_HPP_INCLUDED
#define VG_NESTED_RECORD_CHECK_HPP_INCLUDED

/// \file nested_record_check.hpp
/// A check that the VCF lines on a contig spell each called strand when applied as written.

#include <array>
#include <cstdint>
#include <optional>
#include <string>
#include <vector>

namespace vg::multipass {

using namespace std;

/// A top-level site of a contig, with the sequence each strand of its phase spells over it.
struct StrandRegion {
    /// The ID of the site, to name it in the report.
    string id;
    string contig;
    /// The 1-based position of the first base of the site's start bound node.
    int64_t position = 0;
    /// The reference bases of the site, from the start bound node through the end bound node.
    string ref;
    /// What each strand spells over the same bases, or nothing where the strand does not cross
    /// the site or the site has no phase.
    array<optional<string>, 2> strands;
};

/// The fields of a VCF line that place and spell it.
struct WrittenLine {
    string contig;
    int64_t position = 0;
    /// The REF allele, then each ALT allele.
    vector<string> alleles;
    /// The first sample's GT, or "." if the line has none.
    string gt;
};

/// Read the contig, position, alleles and first sample's GT from the text of a VCF line.
optional<WrittenLine> parse_written_line(const string& text);

/**
 * Check that the lines on each contig, applied exactly as written, spell each strand.
 *
 * For each strand, no two lines that give it an allele other than REF may change one base of the
 * contig. Applying the lines of a region in order to its reference bases must give the strand's
 * sequence there, and each line's REF must be the reference where it lies. A line is in the
 * region that starts last at or before it.
 *
 * A top-level edit site lies inside one node. Where that node is a bound node of a region, the
 * edit site's strands are spelled into the region's; elsewhere the edit site is a region itself.
 */
class NestedRecordCheck {
public:
    void add_region(StrandRegion region);
    void add_edit_site(StrandRegion edit_site);
    void add_line(WrittenLine line);

    /// What the check found.
    struct Result {
        size_t lines = 0;
        size_t regions = 0;
        /// The regions with no phase, which are not checked.
        size_t unphased = 0;
        /// One entry per failed region: its ID, place, strand and reason.
        vector<string> failures;
    };
    Result check() const;

private:
    vector<StrandRegion> regions;
    vector<StrandRegion> edit_sites;
    vector<WrittenLine> lines;
};

}

#endif
