#include "allele_realign.hpp"

#include <algorithm>
#include <fstream>

#include <vg/io/stream.hpp>

#include "../src/utility.hpp"
#include "external_program.hpp"

namespace vg::multipass {

using namespace std;

void write_read(ostream& out, const string& name, const string& sequence, const string& quality,
                bool fastq) {
    if (!fastq) {
        out << '>' << name << '\n' << sequence << '\n';
        return;
    }
    out << '@' << name << '\n' << sequence << "\n+\n";
    for (const char base : quality) {
        out << (char)(std::min(base, (char)93) + 33);
    }
    out << '\n';
}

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
        write_read(out, to_string(k), read.sequence(), read.quality(), qualities);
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
                                          "-f", reads_file, "-o", "gam", "-b", "r10"},
                            .directory = directory,
                            .stdout_file = "aligned.gam",
                            .stderr_file = "giraffe.err"};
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
    // The reads with one record, in the order of their names.
    map<string, size_t> records;
    for (const Alignment& read : reads) {
        ++records[read.name()];
    }
    vector<size_t> order;
    for (size_t k = 0; k < reads.size(); ++k) {
        if (records.at(reads[k].name()) == 1) {
            order.push_back(k);
        }
    }
    std::ranges::sort(order, {}, [&](size_t k) -> const string& { return reads[k].name(); });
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
        // The reads go to giraffe in one run, each read under its number among all of them.
        // Giraffe's memory follows the reads its threads hold at once, not the reads of the
        // file, and its reader hands out few reads at once at first, so that a run of few reads
        // leaves most threads idle.
        const size_t batch = std::max<size_t>(order.size(), 1);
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
        for (size_t k = 0; k < order.size(); ++k) {
            if (aligned[k]) {
                Alignment& alignment = *aligned[k];
                const Alignment& read = reads[order[k]];
                alignment.set_name(read.name());
                alignment.set_mapping_quality(std::min(alignment.mapping_quality(),
                                                       read.mapping_quality()));
                out.by_allele[a].emplace(read.name(), std::move(alignment));
            }
        }
    }
    return out;
}

}
