#ifndef VG_NESTED_RECORD_CHECK_HPP_INCLUDED
#define VG_NESTED_RECORD_CHECK_HPP_INCLUDED

/// \file nested_record_check.hpp
/// A check that the VCF lines on a contig spell each called strand when applied as written.

#include <array>
#include <cstdint>
#include <map>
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
    /// Whether it is an edit site, which lies inside nodes. The site whose bound node holds it
    /// spells its edits, so it holds only the lines no other region holds, and is not spelled.
    bool edit_site = false;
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
 * For each strand, the lines that give it an allele other than REF must have disjoint REF spans
 * on the contig, each REF must be the reference there, and applying them in order to the bases
 * of a region must give the strand's sequence there. A line is in the region that starts last at or
 * before it and holds it, other than an edit site where there is one. Each region is counted once, by its first
 * failure.
 */
class NestedRecordCheck {
public:
    void add_region(StrandRegion region);
    void add_line(WrittenLine line);

    /// What the check found.
    struct Result {
        /// Regions and lines, by outcome: "regions checked", "regions FAILED", and "not
        /// checked" reasons.
        map<string, size_t> counts;
        /// One entry per failed region: its ID, place, strand and reason.
        vector<string> failures;
    };
    Result check() const;

private:
    vector<StrandRegion> regions;
    vector<WrittenLine> lines;
};

}

#endif
