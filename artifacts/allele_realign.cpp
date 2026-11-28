#include "allele_realign.hpp"

#include <sys/resource.h>

#include <algorithm>
#include <chrono>
#include <fstream>
#include <numeric>

#include <vg/io/stream.hpp>

#include "../src/utility.hpp"
#include "external_program.hpp"

namespace vg::multipass {

using namespace std;

/// Write `reads` to a file in `directory`, the read numbered `k` in `order` under the name `k`:
/// as FASTQ where every read has qualities, and as FASTA otherwise. Return the file's name in
/// `directory`, or nothing where it could not be written.
static optional<string> write_reads(const string& directory, const vector<Alignment>& reads,
                                    const vector<size_t>& order, size_t begin, size_t end) {
    const bool qualities = std::ranges::all_of(reads, [](const Alignment& read) {
        return read.quality().size() == read.sequence().size() && !read.sequence().empty();
    });
    const string name = qualities ? "reads.fq" : "reads.fa";
    std::ofstream out(directory + "/" + name);
    for (size_t k = begin; k < end; ++k) {
        const Alignment& read = reads[order[k]];
        if (qualities) {
            string quality = read.quality();
            for (char& base : quality) {
                base = (char)(base + 33);
            }
            out << '@' << k << '\n' << read.sequence() << "\n+\n" << quality << '\n';
        } else {
            out << '>' << k << '\n' << read.sequence() << '\n';
        }
    }
    return out.good() ? optional<string>(name) : std::nullopt;
}

/// Align the reads in `reads_file`, each named by its number, to the allele whose graph and
/// indexes are in `directory`, with giraffe, and put each read's alignment in `aligned` by its
/// number, where it has one. Return false where giraffe fails, with `error` saying why.
static bool run_giraffe(const RealignParams& params, const string& directory,
                        const string& reads_file, size_t reads,
                        vector<optional<Alignment>>& aligned, string& error) {
    ExternalProgram giraffe{.arguments = {params.vg, "giraffe", "-Z", "allele.gbz", "-d",
                                          "allele.dist", "-m", "allele.min", "-z",
                                          "allele.zipcodes", "-t", to_string(params.threads),
                                          "-f", reads_file, "-o", "gam"},
                            .directory = directory,
                            .stdout_file = "aligned.gam",
                            .stderr_file = "giraffe.err"};
    giraffe.arguments.insert(giraffe.arguments.end(), params.giraffe_arguments.begin(),
                             params.giraffe_arguments.end());
    const ExternalProgramResult result = run_program(giraffe);
    if (!result.ok()) {
        error = result.error;
        return false;
    }
    std::ifstream in(directory + "/aligned.gam");
    vg::io::for_each<Alignment>(in, [&](Alignment& alignment) {
        const size_t k = std::stoul(alignment.name());
        if (k < reads && alignment.path().mapping_size() > 0 && !aligned[k]) {
            aligned[k] = std::move(alignment);
        }
    });
    return true;
}

/// Build in `directory` the graph of `allele` and the indexes giraffe needs. Return false where a
/// program fails, with `error` saying why.
static bool build_indexes(const RealignParams& params, const string& directory,
                          const string& allele, string& error) {
    {
        std::ofstream gfa(directory + "/allele.gfa");
        gfa << "H\tVN:Z:1.1\nS\t1\t" << allele << "\nW\tallele\t0\tallele\t0\t" << allele.size()
            << "\t>1\n";
        if (!gfa.good()) {
            error = "could not write the graph of an allele in " + directory;
            return false;
        }
    }
    const string threads = to_string(params.threads);
    const vector<vector<string>> steps{
        {params.vg, "gbwt", "-G", "allele.gfa", "--gbz-format", "-g", "allele.gbz"},
        {params.vg, "index", "-j", "allele.dist", "allele.gbz"},
        {params.vg, "minimizer", "-k", "31", "-w", "50", "-W", "-t", threads, "-d", "allele.dist",
         "-z", "allele.zipcodes", "-o", "allele.min", "allele.gbz"}};
    for (const vector<string>& arguments : steps) {
        const ExternalProgramResult result = run_program(ExternalProgram{
            .arguments = arguments,
            .directory = directory,
            .stdout_file = arguments[1] + ".out",
            .stderr_file = arguments[1] + ".err"});
        if (!result.ok()) {
            error = result.error;
            return false;
        }
    }
    return true;
}

Realigned realign_reads(const vector<string>& alleles, const vector<Alignment>& reads,
                        const RealignParams& params) {
    Realigned out;
    const auto start = std::chrono::steady_clock::now();
    // The reads in the order of their names and then their bases.
    vector<size_t> order(reads.size());
    std::iota(order.begin(), order.end(), 0);
    std::ranges::stable_sort(order, [&](size_t a, size_t b) {
        return std::tie(reads[a].name(), reads[a].sequence())
               < std::tie(reads[b].name(), reads[b].sequence());
    });
    out.by_allele.resize(alleles.size());
    for (size_t a = 0; a < alleles.size(); ++a) {
        // An allele equal to one before it has the same alignments.
        const auto same = std::find(alleles.begin(), alleles.begin() + a, alleles[a]);
        if (same != alleles.begin() + a) {
            out.by_allele[a] = out.by_allele[same - alleles.begin()];
            continue;
        }
        const string directory = temp_file::create_directory();
        vector<optional<Alignment>> aligned(order.size());
        bool ran = build_indexes(params, directory, alleles[a], out.error);
        // The reads go to giraffe in batches, each read under its number among all of them.
        const size_t batch = std::max<size_t>(params.batch_reads, 1);
        for (size_t begin = 0; ran && begin < order.size(); begin += batch) {
            const size_t end = std::min(order.size(), begin + batch);
            const optional<string> reads_file = write_reads(directory, reads, order, begin, end);
            if (!reads_file) {
                out.error = "could not write the reads in " + directory;
                ran = false;
                break;
            }
            ran = run_giraffe(params, directory, *reads_file, order.size(), aligned, out.error);
        }
        temp_file::remove(directory);
        if (!ran) {
            out.by_allele.clear();
            break;
        }
        // Keep a read's alignments where each of its records has one.
        map<string, vector<Alignment>>& kept = out.by_allele[a];
        for (size_t first = 0; first < order.size();) {
            const string& name = reads[order[first]].name();
            size_t end = first;
            bool whole = true;
            while (end < order.size() && reads[order[end]].name() == name) {
                whole = whole && aligned[end].has_value();
                ++end;
            }
            if (whole) {
                vector<Alignment>& records = kept[name];
                for (size_t k = first; k < end; ++k) {
                    Alignment& alignment = *aligned[k];
                    alignment.set_name(name);
                    alignment.set_mapping_quality(std::min(alignment.mapping_quality(),
                                                           reads[order[k]].mapping_quality()));
                    records.push_back(std::move(alignment));
                }
            }
            first = end;
        }
    }
    rusage usage;
    getrusage(RUSAGE_CHILDREN, &usage);
    // macOS gives the peak in bytes, and Linux in kilobytes.
#ifdef __APPLE__
    out.peak_bytes = (size_t)usage.ru_maxrss;
#else
    out.peak_bytes = (size_t)usage.ru_maxrss * 1024;
#endif
    out.seconds =
        std::chrono::duration<double>(std::chrono::steady_clock::now() - start).count();
    return out;
}

}
