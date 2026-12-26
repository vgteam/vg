#ifndef VG_READ_ASSEMBLER_HPP_INCLUDED
#define VG_READ_ASSEMBLER_HPP_INCLUDED

/** \file read_assembler.hpp
 *
 * The assembler that turns the reads of one unit into contigs, which is hifiasm, and the depth
 * and coverage that its options and the pooling of units are set from.
 */

#include <array>
#include <atomic>
#include <functional>
#include <optional>
#include <string>
#include <utility>
#include <vector>

#include "external_program.hpp"
#include "assembly_job_dispatcher.hpp"
#include "edit_snarl_decomposition_overlay.hpp"
#include "staged_site.hpp"

namespace vg::multipass {

using namespace std;

/**
 * An assembler of a unit's reads, for the assembly proposer.
 *
 * It is given a directory holding a file of reads, and assembles them there. It makes the same
 * contigs from the same reads on any number of threads, so the proposer may give a run any share
 * of the threads, and start a copy of a run on more.
 */
class ReadAssembler {
public:
    virtual ~ReadAssembler() = default;

    /// What an assembly gives: its contigs, each a name and its bases, in the order the assembler
    /// gives them, or why it failed.
    struct Contigs {
        /// Of an assembly of all of a unit's reads, the contigs of each of its two haplotypes.
        array<vector<pair<string, string>>, 2> haplotypes;
        /// Of an assembly of one strand's reads, its primary contigs.
        vector<pair<string, string>> primary;
        /// Empty where the assembler ran, and otherwise what went wrong.
        string error;
        /// Whether the assembler was ended because its stop flag became true.
        bool stopped = false;
    };

    /// Return what the assembler needs to run and cannot find, or nothing where it has all.
    virtual optional<string> missing() const = 0;

    /**
     * Assemble the reads in the file `reads` in `directory`, working there, on `threads` threads.
     * Give the contigs of the two haplotypes where `haplotypes`, and the primary contigs
     * otherwise. It is called from several threads at once, each in a directory of its own.
     * Where `genome_size` is not 0, it is the size of the genome the reads cover, which tells the
     * assembler the reads' coverage. Where `stop` points to a flag, the assembler is ended as soon
     * as the flag becomes true, and the contigs say it was stopped. Only the program the assembler
     * starts is ended, so a program on PATH that starts the real assembler must replace itself
     * with it.
     */
    virtual Contigs assemble(const string& directory, const string& reads, int threads,
                             bool haplotypes, size_t genome_size,
                             const std::atomic<bool>* stop) const = 0;

    /**
     * Return whether the assembler's run in `directory`, which may still be going, has done a
     * quarter or more of its work. Such a run is left where it is, since a copy would start too far
     * behind it. Return false where the assembler cannot tell. It is asked with the proposer's lock
     * held, so it must answer quickly.
     */
    virtual bool well_under_way(const string& directory) const { return false; }

    /// Return the assembler's datasheet, which the proposer plans its runs by.
    virtual AssemblerDatasheet datasheet() const { return {}; }
};

/// The assembler hifiasm, found on PATH, run on ONT reads. Its haplotype contigs are those of
/// `asm.bp.hap1.p_ctg.gfa` and `asm.bp.hap2.p_ctg.gfa`, and its primary contigs those of
/// `asm.bp.p_ctg.gfa`.
class HifiasmAssembler : public ReadAssembler {
public:
    static constexpr const char* program = "hifiasm";

    optional<string> missing() const override;

    Contigs assemble(const string& directory, const string& reads, int threads,
                     bool haplotypes, size_t genome_size,
                     const std::atomic<bool>* stop) const override;

    /// Return whether the run's log, `hifiasm.log`, says that the first of its three rounds of read
    /// correction has ended. In runs of an hour or more, that is a quarter to half of the way
    /// through.
    bool well_under_way(const string& directory) const override;

    /// Return its datasheet, fitted to its runs on the read sets of a whole-genome call.
    AssemblerDatasheet datasheet() const override;
};

/// Return the genome size to give the assembler for reads of `bases` bases that cover `copies`
/// copies of their region, in a sample whose reads cover the two copies of a diploid region
/// `coverage` times: the bases over the coverage of that many copies. Return 0, so that the
/// assembler finds the coverage itself, where `coverage` is not a positive number, or where the
/// reads cover one copy (a haploid region, or one strand's reads). hifiasm drops k-mers seen more
/// than 5 times the coverage it is given. At one copy's coverage, that drops the k-mers of
/// multi-copy sequence such as chrY's ampliconic arrays, whose reads then cannot find their
/// overlaps. Left to itself on such reads, hifiasm takes a higher coverage, which keeps them.
size_t assembly_genome_size(size_t bases, double coverage, int copies);

/// The read depth of a sample: the median read count of a set of its sites.
struct ReadDepth {
    /// The median of the sites' read counts, or 0 where there is no site.
    double median = 0.0;
    /// How many sites it is the median of.
    size_t sites = 0;
};

/**
 * Return the read depth of the sample at the sites of `staged` that are top-level, are not edit
 * sites of `sites`, and are called at two copies with a read-likelihood score that has reads. It
 * walks the table, so call it between passes, not while sites are being staged.
 *
 * A site's read count is the number of reads in its genotyping matrix, which the VCF writes as
 * DP. Most sites are far shorter than a read, so a site's read count is about the coverage there
 * of both its copies together. The median keeps long sites, whose reads include some that overlap
 * only part of them, from pulling it up. Edit sites are left out, because their depths are not a
 * fair sample of the genome's. An edit site is staged only where `EditCallBar` admits its change,
 * which takes enough reads carrying it, and where `EditCallBar::max_depth_ratio`, if set, caps its
 * call's depth ratio.
 */
ReadDepth two_copy_read_depth(StagedSiteTable& staged, const EditSnarlDecompositionOverlay& sites);

/// The coverage that the genome sizes of a call's assemblies are computed from.
struct AssemblyCoverage {
    /// The coverage. 0 gives no genome size.
    double coverage = 0.0;
    /// The read depth measured at the call's sites, where no coverage was given. It is set even
    /// where too few sites were measured to take the coverage from it; `coverage` is then 0.
    optional<ReadDepth> measured;
};

/// Return the coverage that the genome sizes of a call's assemblies are computed from. Return
/// `given` where it is set, even to 0, without measuring. Otherwise measure the read depth with
/// `measure`, and take its median as the coverage where it comes from `min_sites` sites or more,
/// and 0 otherwise.
AssemblyCoverage assembly_coverage(const optional<double>& given,
                                   const function<ReadDepth()>& measure, size_t min_sites);

}

#endif
