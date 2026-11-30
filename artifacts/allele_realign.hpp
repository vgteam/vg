#ifndef VG_ALLELE_REALIGN_HPP_INCLUDED
#define VG_ALLELE_REALIGN_HPP_INCLUDED

/** \file
 * Aligning the reads of a site's region to each strand's new allele with its flanks, with giraffe
 * run as another program on a graph of the allele alone.
 */

#include <cstddef>
#include <ostream>
#include <map>
#include <string>
#include <vector>

#include <vg/vg.pb.h>

namespace vg::multipass {

using namespace std;

/// How reads are aligned to new alleles.
struct RealignParams {
    /// The vg binary that builds the indexes and runs giraffe.
    string vg;
    /// The threads each program may use.
    size_t threads = 4;
};

/// The reads of a region aligned to each of several alleles.
struct Realigned {
    /// For each allele, in the order given, the alignment of each read to it, by read name.
    vector<map<string, Alignment>> by_allele;
    /// Empty where every program ran, and otherwise what went wrong.
    string error;
};

/// Write one read to `out`: as a FASTQ record, with each quality clamped at 93, where `fastq`,
/// and otherwise as a FASTA record.
void write_read(ostream& out, const string& name, const string& sequence, const string& quality,
                bool fastq);

/**
 * Align `reads`, the records of the reads of a region, to each of `alleles`, each a new allele
 * with flanks.
 *
 * For each allele, a graph of one node holding the allele, and one path along it, is written,
 * its indexes are built and giraffe aligns the reads to it with the ONT preset, each with
 * `params.vg`, in a directory of its own made under TMPDIR, which is removed afterwards. The reads
 * are written in the order of their names, each under its number in that order, in batches of
 * 1,000, which bounds giraffe's memory; the alignments are given back their names.
 *
 * A read with more than one record is not aligned. Each alignment's mapping quality is the lower
 * of the record's and giraffe's. Alleles that are the same are aligned to once.
 *
 * @return The alignments, or an error, with no alignments, where a program fails.
 */
Realigned realign_reads(const vector<string>& alleles, const vector<Alignment>& reads,
                        const RealignParams& params);

}

#endif
