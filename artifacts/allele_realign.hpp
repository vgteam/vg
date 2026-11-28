#ifndef VG_ALLELE_REALIGN_HPP_INCLUDED
#define VG_ALLELE_REALIGN_HPP_INCLUDED

/** \file
 * Aligning the reads of a site's region to each strand's new allele with its flanks, with giraffe
 * run as another program on a graph of the allele alone.
 */

#include <cstddef>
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
    /// The arguments giraffe is given besides its indexes, its reads and its output, such as a
    /// preset.
    vector<string> giraffe_arguments{"-b", "r10"};
    /// The most reads giraffe is given in one run, which bounds its memory. Each read's
    /// alignment does not depend on the others in its run.
    size_t batch_reads = default_batch_reads;
    /// The default of `batch_reads`: about 10 GB for an allele of megabases of satellite.
    static constexpr size_t default_batch_reads = 1000;
};

/// The reads of a region aligned to each of several alleles.
struct Realigned {
    /// For each allele, in the order given, the alignments of the reads to it, by read name.
    vector<map<string, vector<Alignment>>> by_allele;
    /// Empty where every program ran, and otherwise what went wrong.
    string error;
    /// The most memory a program used, in bytes, and the time the programs took, in seconds.
    size_t peak_bytes = 0;
    double seconds = 0;
};

/**
 * Align `reads`, the records of the reads of a region, to each of `alleles`, each a new allele
 * with flanks.
 *
 * For each allele, a graph of one node holding the allele, and one path along it, is written,
 * its indexes are built and giraffe aligns the reads to it, each with `params.vg`, in a directory
 * of its own made under TMPDIR, which is removed afterwards. The reads are written in the order of
 * their names and then their bases, each under its number in that order, and the alignments are
 * given back their names.
 *
 * A read is aligned to an allele where giraffe aligns each of its records there; it then has one
 * alignment for each record, in that order. Each alignment's mapping quality is the lower of the
 * record's and giraffe's. Alleles that are the same are aligned to once.
 *
 * @return The alignments, or an error, with no alignments, where a program fails.
 */
Realigned realign_reads(const vector<string>& alleles, const vector<Alignment>& reads,
                        const RealignParams& params);

}

#endif
