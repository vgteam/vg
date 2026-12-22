#ifndef VG_PLOIDY_REGIONS_HPP_INCLUDED
#define VG_PLOIDY_REGIONS_HPP_INCLUDED

#include <cstdint>
#include <istream>
#include <string>
#include <unordered_map>
#include <vector>

namespace vg {

using namespace std;

/**
 * A table of ploidies for regions of reference contigs, read from a BED of `CHROM START END PLOIDY`.
 *
 * It describes a contig whose copy number changes along it, such as the chrX of an XY sample,
 * which is haploid except in the pseudoautosomal regions. A position no interval covers keeps the
 * ploidy of its contig.
 *
 * CHROM is the contig as the output VCF names it, which is the locus of a PanSN path name: `chrX`,
 * not `CHM13#0#chrX`. Intervals are 0-based and half-open, as BED has them.
 *
 * A ploidy is 0, 1 or 2. Ploidy 0 means the sample has no copy of the region, such as chrY in an
 * XX sample, so a site there is not genotyped and gets no record.
 *
 * The BED comes from a file, or from a preset. A preset is a BED built into vg that gives the
 * ploidy of samples of one karyotype on one reference assembly.
 *
 * No two intervals overlap.
 */
class PloidyRegions {
public:
    /// Make a table with no regions, in which every lookup returns its fallback.
    PloidyRegions() = default;

    /// Read the BED at `bed_path`.
    ///
    /// An unreadable file, a malformed line, a ploidy other than 0, 1 or 2, or two overlapping
    /// intervals end the run with an error.
    explicit PloidyRegions(const string& bed_path);

    /// Read a BED from a stream.
    ///
    /// `source` names the BED in each error message. A malformed line, a ploidy other than 0, 1 or
    /// 2, or two overlapping intervals end the run with an error.
    PloidyRegions(istream& bed, const string& source);

    /// Read the preset named `name`, such as `chm13v2.XY`.
    ///
    /// A name is an assembly, a dot, and the karyotype, `XY` or `XX`. A name that is not a preset
    /// ends the run with an error that lists the presets.
    static PloidyRegions preset(const string& name);

    /// Return the names of the presets, sorted.
    static vector<string> preset_names();
    /// Count, as a limit that fired, each of `ref_path_names` whose contig no interval names but
    /// which an interval names with "chr" added or taken off: a likely naming mismatch, under
    /// which the contig silently takes the fallback ploidy.
    void count_misnamed(const vector<string>& ref_path_names) const;

    /**
     * Return how many of the contigs the intervals name match the contig of none of
     * `ref_path_names` but would match one with "chr" added or taken off: a naming mismatch, under
     * which those contigs silently take the fallback ploidy. Where any do, write one warning line
     * to `out` that names `source`, how many, and up to five of them.
     *
     * A contig absent from the graph in every form is not warned of, since a whole-genome table
     * passed to a run on a graph of one contig is expected to do nothing there.
     */
    size_t check_contigs(const vector<string>& ref_path_names, const string& source,
                         ostream& out) const;

    /// Return the ploidy at a position on a reference path, or `fallback` where no interval covers
    /// it.
    ///
    /// `position` is a 0-based offset along the contig, as in the BED.
    int region_ploidy(const string& ref_path_name, size_t position, int fallback) const;

    /// Return the first position after `position` on a reference path at which an interval starts
    /// or ends, so that `region_ploidy` is the same from `position` up to it, or SIZE_MAX where
    /// there is none.
    ///
    /// `position` is a 0-based offset along the contig, as in the BED.
    size_t next_boundary(const string& ref_path_name, size_t position) const;

    /// Return the ploidy of a site, or `fallback` where no interval covers it.
    ///
    /// `interval_start` is where the first boundary node of the site begins along `ref_path_name`,
    /// as `get_ref_interval` gives it, and `ref_offset` is added to it. That is the POS of the
    /// site's record, less 1, before its alleles are trimmed.
    int ploidy_at(const string& ref_path_name, int64_t interval_start, int64_t ref_offset,
                  int fallback) const;

private:
    /// One BED interval and its ploidy.
    struct Region {
        size_t start;   ///< 0-based, inclusive
        size_t end;     ///< 0-based, exclusive
        int ploidy;
    };
    /// For each contig, its regions, sorted by start.
    unordered_map<string, vector<Region>> by_contig;

    /// Return the regions of the contig of `ref_path_name`, or null where it has none.
    const vector<Region>* regions_of(const string& ref_path_name) const;
};

}

#endif
