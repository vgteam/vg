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

/// A top-level site, with the sequence each strand of its phase spells over it.
struct StrandRegion {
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

/// The fields of a VCF line that place and spell it: the REF allele, then each ALT, in `alleles`.
struct WrittenLine {
    string contig;
    int64_t position = 0;
    string id;
    vector<string> alleles;
    string gt;
};

/// Read a VCF line's contig, position, ID, alleles and first sample's GT, the first FORMAT key.
optional<WrittenLine> parse_written_line(const string& text);

/**
 * A check that the lines on each contig, applied exactly as written, spell each strand.
 *
 * For each strand, no two lines that give it an allele other than REF may change one base of the
 * contig. Applying the lines of a region in order to its reference bases must give the strand's
 * sequence there, and each line's REF must be the reference where it lies.
 *
 * A top-level edit site is a region of its own, which holds its line. The sites spell the nodes
 * that hold edit sites as the reference, and any other line is in the site that starts last at
 * or before it.
 */
struct NestedRecordCheck {
    vector<StrandRegion> regions;
    vector<StrandRegion> edit_sites;
    vector<WrittenLine> lines;

    /// Return one entry per failed region: its ID, place, strand and reason. Count the regions
    /// with no phase, which are not checked, in `unphased`.
    vector<string> check(size_t& unphased) const;
};

}

#endif
