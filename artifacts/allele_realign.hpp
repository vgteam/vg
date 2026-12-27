#ifndef VG_ALLELE_REALIGN_HPP_INCLUDED
#define VG_ALLELE_REALIGN_HPP_INCLUDED

/** \file
 * Aligning the reads of a site's region to each strand's new allele with its flanks, with giraffe
 * run as another program on a graph of the allele alone.
 */

#include <cstddef>
#include <functional>
#include <ostream>
#include <map>
#include <string>
#include <vector>

#include <vg/vg.pb.h>

namespace vg::multipass {

using namespace std;

/// One run of giraffe that `realign_reads` hands out: it aligns `reads` reads to one allele, on
/// the threads it is given. The runs do not depend on one another.
struct RealignTask {
    size_t reads = 0;
    function<void(size_t threads)> run;
};

/// What runs the runs of giraffe that `realign_reads` hands out: `run` runs every task of a list,
/// at once or not, and returns once each has run, and up to `at_once` runs can go at once.
struct RealignRunner {
    function<void(vector<RealignTask>& tasks)> run;
    size_t at_once = 1;
};

/// How reads are aligned to new alleles.
struct RealignParams {
    /// The vg binary that builds the indexes and runs giraffe.
    string vg;
    /// The threads each program may use, where `run_tasks` does not say otherwise.
    size_t threads = 4;
    /// The fewest reads in a run of giraffe where an allele's reads are split into several runs,
    /// or 0 for all of an allele's reads in one run.
    size_t batch_reads = 0;
    /// How many runs of giraffe `run_tasks` can run at once. Each allele's reads are split into
    /// no more runs than it takes for the alleles' runs to fill these, since each run of giraffe
    /// loads its indexes again and starts on few reads at a time.
    size_t runs_at_once = 1;
    /// Run every task of the list, at once or not, and return once each has run. Without it,
    /// each runs in turn on `threads` threads.
    function<void(vector<RealignTask>& tasks)> run_tasks;
    /// giraffe's `--max-chain-predecessors`, or 0 to leave it unset.
    size_t max_chain_predecessors = 0;
};

/// The reads of a region aligned to each of several alleles.
struct Realigned {
    /// For each allele, in the order given, the alignment of each read to it, by read name.
    vector<map<string, Alignment>> by_allele;
    /// Empty where every program ran, and otherwise what went wrong and where the files of the
    /// allele it went wrong with are kept (`keep_failed_run`).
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
 * For each allele, a graph of one node holding the allele, and one path along it, is written, its
 * indexes are built and giraffe aligns the reads to it with the ONT preset, each with `params.vg`,
 * in a directory of its own made under TMPDIR, which is removed afterwards. The reads are written
 * in the order of their names, each under its number in that order, once for all the alleles, and
 * aligned in runs of giraffe, which `params.run_tasks` runs: each allele's reads in one run, or
 * split evenly into as many runs as `params.runs_at_once` shared among the alleles asks for, each
 * of at least `params.batch_reads` reads. The alignments are given back their names. giraffe aligns
 * a read the same way in any run and on any number of threads, so the alignments do not depend on
 * the runs.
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
