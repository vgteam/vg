#include "read_assembler.hpp"
#include "output_file.hpp"
#include "repeat_content.hpp"
#include "../src/utility.hpp"
#include "../src/statistics.hpp"

#include <atomic>
#include <chrono>
#include <cmath>
#include <cstdio>
#include <fstream>
#include <functional>
#include <iomanip>
#include <map>
#include <optional>
#include <sstream>
#include <string>
#include <utility>
#include <vector>

namespace vg::multipass {

using namespace std;

/// Return the contigs of the contig GFA `file`, each its name there and its bases, in the order of
/// the file: none where it cannot be read.
static vector<pair<string, string>> gfa_contigs(const string& file) {
    vector<pair<string, string>> contigs;
    ifstream in(file);
    string line;
    while (getline(in, line)) {
        if (line.size() < 2 || line[0] != 'S' || line[1] != '\t') {
            continue;
        }
        const size_t name_end = line.find('\t', 2);
        if (name_end == string::npos) {
            continue;
        }
        const size_t bases_end = line.find('\t', name_end + 1);
        contigs.emplace_back(line.substr(2, name_end - 2),
                             line.substr(name_end + 1, bases_end == string::npos
                                                           ? string::npos
                                                           : bases_end - name_end - 1));
    }
    return contigs;
}

optional<string> HifiasmAssembler::missing() const {
    if (find_program(program)) {
        return std::nullopt;
    }
    return string(program) + " on PATH";
}

bool HifiasmAssembler::well_under_way(const string& directory) const {
    // hifiasm writes "==> corrected reads for round 1" to its log as its first round of read
    // correction ends.
    ifstream log(directory + "/hifiasm.log");
    string line;
    while (getline(log, line)) {
        if (line.find("corrected reads for round 1") != string::npos) {
            return true;
        }
    }
    return false;
}

AssemblerDatasheet HifiasmAssembler::datasheet() const {
    // Fitted to the runs of hifiasm 0.25.0-r726 on the 247 read sets of a whole-genome call of HG002
    // (ONT reads at 44x) on CHM13, given no genome size. On the 199 read sets whose stretch of CHM13
    // was known, a least-squares fit gives log CPU time = c + 1.24 log(read bases) + log(11) x (the
    // repeated share of the stretch), with leave-one-out R2 0.86. It ranks the costly read sets
    // apart from the rest, but cannot tell the costliest among them: chr19's centromere took two
    // thirds of hifiasm's CPU time and was eleventh by predicted cost. 27 read sets had 1 Mb or more
    // of high-copy bases in their stretch (the least of them 1.16 Mb; of the rest, the most had
    // 0.24 Mb), and the 23 costliest read sets were among them. chr19's and chr11's centromeres and
    // the long arm of chrY were the three costliest, and each of the other 24 took 8 CPU hours or
    // less. A read set of 50 Mb of reads (100 MB of FASTQ) or less took half a minute at the median
    // on four threads, and five minutes at the most.
    static_assert(RepeatContent::kmer_length == 31 && RepeatContent::minimizer_window == 50
                      && RepeatContent::repeated_places == 10
                      && RepeatContent::high_copy_places == 100,
                  "hifiasm's numbers were fitted to repeat content measured with these settings");
    return AssemblerDatasheet{.cost_size_power = 1.24,
                              .cost_repeat_factor = 11.0,
                              .far_more_high_copy_bases = 1e6,
                              .lane_after = std::chrono::minutes(10),
                              .short_run_bases = 50e6,
                              .short_run_wait = std::chrono::minutes(5)};
}

size_t assembly_genome_size(size_t bases, double coverage, int copies) {
    if (!(coverage > 0.0) || copies < 2) {
        return 0;
    }
    const double size = (double)bases / (coverage * copies / 2.0);
    return size >= 1.0 && size < 1e15 ? (size_t)std::llround(size) : 0;
}

ReadAssembler::Contigs HifiasmAssembler::assemble(const string& directory, const string& reads,
                                                  int threads, bool haplotypes, size_t genome_size,
                                                  const std::atomic<bool>* stop) const {
    Contigs contigs;
    vector<string> arguments = {program, "--ont", "-t", std::to_string(threads), "-f0"};
    if (genome_size > 0) {
        // hifiasm reads a genome size only with a suffix such as k. Given one, it takes the k-mer
        // coverage peak nearest the reads' bases over the genome size.
        std::ostringstream size;
        size << std::fixed << std::setprecision(3) << (double)genome_size / 1000.0 << "k";
        arguments.emplace_back("--hg-size");
        arguments.push_back(size.str());
    }
    arguments.insert(arguments.end(), {"-o", "asm", reads});
    const ExternalProgramResult ran = run_program(ExternalProgram{
        .arguments = arguments,
        .directory = directory, .stdout_file = "hifiasm.out", .stderr_file = "hifiasm.log",
        .stop = stop});
    if (!ran.ok()) {
        contigs.error = ran.error;
        contigs.stopped = ran.stopped;
        return contigs;
    }
    if (haplotypes) {
        contigs.haplotypes[0] = gfa_contigs(directory + "/asm.bp.hap1.p_ctg.gfa");
        contigs.haplotypes[1] = gfa_contigs(directory + "/asm.bp.hap2.p_ctg.gfa");
    } else {
        contigs.primary = gfa_contigs(directory + "/asm.bp.p_ctg.gfa");
    }
    return contigs;
}

ReadDepth two_copy_read_depth(StagedSiteTable& staged, const EditSnarlDecompositionOverlay& sites) {
    // The number of sites with each read count.
    map<size_t, size_t> sites_with;
    staged.for_each([&sites_with, &sites](const StagedSite& site) {
        if (site.placement.level == 0 && !sites.is_edit(site.net) && site.ploidy == 2
            && !site.genotype.empty() && site.score != nullptr && site.score->n_reads > 0) {
            ++sites_with[site.score->n_reads];
        }
    });
    const SummaryStatistics statistics = summary_statistics(sites_with);
    return ReadDepth{.median = statistics.median, .sites = statistics.number_of_values};
}

AssemblyCoverage assembly_coverage(const optional<double>& given,
                                   const function<ReadDepth()>& measure, size_t min_sites) {
    if (given.has_value()) {
        return AssemblyCoverage{.coverage = *given, .measured = std::nullopt};
    }
    const ReadDepth depth = measure();
    return AssemblyCoverage{.coverage = depth.sites >= min_sites ? depth.median : 0.0,
                            .measured = depth};
}

}
