#ifndef VG_NESTED_RECORD_CHECK_HPP_INCLUDED
#define VG_NESTED_RECORD_CHECK_HPP_INCLUDED

/// \file nested_record_check.hpp
/// A check that the VCF lines on a contig spell each called strand when applied as written.

#include <array>
#include <cstdint>
#include <map>
#include <optional>
#include <string>
#include <unordered_set>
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
    string id;
};

/// Read the contig, position, alleles and first sample's GT from the text of a VCF line.
optional<WrittenLine> parse_written_line(const string& text);

/**
 * Check that the lines on each contig, applied exactly as written, spell each strand.
 *
 * For each strand, the lines that give it an allele other than REF must have disjoint REF spans
 * on the contig, each REF must be the reference there, and applying them in order to the bases
 * of a region must give the strand's sequence there. A line is in the region that starts last at or
 * before it. The line of a top-level edit site, which lies inside a
 * node that the regions spell as the reference, is checked only for changing a base another line
 * changes. Each region is counted once, by its first
 * failure.
 */
class NestedRecordCheck {
public:
    void add_region(StrandRegion region);
    void add_line(WrittenLine line);
    /// Note the ID of a top-level edit site.
    void add_edit_site(string id);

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
    unordered_set<string> edit_sites;
};

}

#endif
