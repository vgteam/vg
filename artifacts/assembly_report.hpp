#ifndef VG_ASSEMBLY_REPORT_HPP_INCLUDED
#define VG_ASSEMBLY_REPORT_HPP_INCLUDED

/** \file assembly_report.hpp
 *
 * The counts of what allele assembly did, and the lines of its summary.
 */

#include <array>
#include <string>
#include <vector>

#include "contig_scaffold.hpp"
#include "limit_counts.hpp"
#include "region_marks.hpp"

namespace vg::multipass {

using namespace std;

/// What the assembly proposer did, for its report.
struct AssemblyCounts {
    /// Top-level sites given to the proposer, and those its reads select.
    size_t sites = 0;
    size_t selected = 0;
    /// Groups of selected sites whose read windows overlap, each assembled once.
    size_t units = 0;
    /// Assemblies run: one per unit with reads, or, where each strand's reads are assembled apart,
    /// one per strand of a unit with reads.
    size_t assemblies = 0;
    /// Haplotype contigs the assemblies gave.
    size_t contigs = 0;
    /// Units with an assembly that ran.
    size_t units_assembled = 0;
    /// Over the strands' alleles scaffolded and offered for proposal (see `count_joins`): the
    /// pieces joined whole (`abut`), and those after called bases (`fill`), with all the called
    /// bases the alleles take.
    size_t abut_joins = 0;
    size_t fill_joins = 0;
    size_t fill_bases = 0;
    /// Contigs of a unit used in none of its alleles offered for proposal, and their bases in a
    /// 31-mer in none of them (see `note_left_out`).
    size_t contigs_left_out = 0;
    /// Times a site was scaffolded again without the contigs another site of its unit was given
    /// (`AssemblyOptions::partition`). A site can be scaffolded again in more than one round.
    size_t partition_rescaffolds = 0;
    size_t left_out_bases = 0;
    /// For each unit, a line on its contigs and whether a read spans the unit.
    vector<string> unit_lines;
    /// Site strands with an allele scaffolded from their assembly and placed on the called walk,
    /// and those of them kept, at a site where a strand's allele has a large indel, and dropped.
    size_t alleles = 0;
    size_t kept = 0;
    size_t dropped = 0;
    /// Site strands with no allele: the assembler failed, no contig gives the allele a base, or
    /// the allele could not be placed.
    size_t refused = 0;
    /// Sites whose reads could not be aligned to their kept alleles, which keep none.
    size_t realign_failed = 0;
    /// Assemblies whose assembler failed, and sites or runs whose realignment did, whatever became
    /// of their sites after.
    size_t programs_failed = 0;
    /// Units of two or more selected sites; those made one site across their run, the top-level
    /// sites those runs hold, and the unselected top-level sites between the selected sites of
    /// those runs (not those a growth adds beyond them).
    size_t several = 0;
    size_t merged = 0;
    size_t run_sites = 0;
    size_t between = 0;
    /// Units of two or more selected sites left to their sites, by why (`SpanRefusal`).
    array<size_t, 8> apart{};
    /// Sites or runs whose bounds the scaffolder moved, made one site across the grown run, and
    /// the top-level sites those runs hold.
    size_t grown = 0;
    size_t grown_sites = 0;
    /// Bound moves that could not be made, by why (`SpanRefusal`): the site or run is scaffolded
    /// again with its bounds where they were.
    array<size_t, 8> growth_refused{};
    /// Sides of a site or run whose candidate bound pairs stop at the bound of another site or run
    /// the proposer assembles, and what the scaffolder counted: over the sites and runs whose
    /// scaffold is used, each once, as first scaffolded (a unit's sites only where its run is not
    /// made one site).
    size_t candidates_stopped = 0;
    ScaffoldCounters scaffolder;
    /// Edit sites between the sites of the runs made one site that have a change called and no
    /// phase. Each is removed with the run, and its change is in none of the strands' called
    /// bases across the run, so it is written only where an assembled allele carries it.
    size_t unphased_edits = 0;
    /// Read records left out of a unit's reads for having too few bases on its window.
    LimitCount short_reads;
    /// Each selected site whose unit was assembled and which is not made again with an assembled
    /// allele, as an `assembly_dropped` mark, with why: `refused` (no strand's allele placed),
    /// `dropped` (no strand's allele kept), `realign_failed` (the reads could not be aligned to
    /// those kept) or `not_made` (the site could not be made with them).
    vector<RegionMark> unused;

    /// Add `other`'s counts to these, and its unit lines after these'.
    AssemblyCounts& operator+=(const AssemblyCounts& other);
};

/// Count the junctions of `allele` that join a piece whole (`abut`) and after called bases
/// (`fill`), and its called bases, in `counts`.
void count_joins(const ScaffoldedAllele& allele, AssemblyCounts& counts);

/**
 * Add to `counts.unit_lines` a line for each of `contigs` that none of `alleles`, the alleles of
 * the unit `unit` offered for proposal, uses: its name, its length, and its bases in a 31-mer in
 * none of them, in either orientation (see `bases_not_in`). Count each in `counts`.
 */
void note_left_out(const string& unit, const vector<ScaffoldContig>& contigs,
                   const vector<ScaffoldedAllele>& alleles, AssemblyCounts& counts);

/// Return the line that sums up the joins and the contigs left out counted in `counts`.
string join_summary(const AssemblyCounts& counts);

}

#endif
