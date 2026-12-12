#include "allele_realign.hpp"

#include <algorithm>
#include <cstdlib>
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

/// Write the reads numbered `begin` to `end` in `order` of `reads` to a file in `directory`, the
/// read numbered `k` under the name `k`: as FASTQ where every read has qualities, and as FASTA
/// otherwise. Return the file's name in `directory`, or nothing where it could not be written.
static optional<string> write_reads(const string& directory, const vector<Alignment>& reads,
                                    const vector<size_t>& order, size_t begin, size_t end) {
    const bool qualities = std::ranges::all_of(reads, [](const Alignment& read) {
        return read.quality().size() == read.sequence().size() && !read.sequence().empty();
    });
    const string name = "reads_" + to_string(begin) + (qualities ? ".fq" : ".fa");
    std::ofstream out(directory + "/" + name);
    for (size_t k = begin; k < end; ++k) {
        const Alignment& read = reads[order[k]];
        write_read(out, to_string(k), read.sequence(), read.quality(), qualities);
    }
    return out.good() ? optional<string>(name) : std::nullopt;
}

/// Return the allocator settings giraffe runs with: transparent huge pages for its memory, before
/// any settings this process was given, which come later and so win. Giraffe gives back and takes
/// again large blocks of memory for each read. With huge pages, 16 giraffe runs at once on the
/// chr20 and chr19 centromere alleles had 63% fewer page faults, 35% less kernel time and ended
/// 10% sooner, holding 7% more memory. The allocator does not change what giraffe aligns.
static string giraffe_malloc_conf() {
    const char* own = std::getenv("MALLOC_CONF");
    return own != nullptr && *own != '\0' ? string("thp:always,") + own : string("thp:always");
}

/// Align the reads in `reads_file`, each named by its number, to the allele whose graph and
/// indexes are in `directory`, with giraffe on `threads` threads, and put each read's alignment
/// in `aligned` by its number, where it has one. Runs on other reads of the same directory can
/// run at once. Return false where giraffe fails, with `error` saying why.
static bool run_giraffe(const RealignParams& params, size_t threads, const string& directory,
                        const string& reads_file, size_t reads,
                        vector<optional<Alignment>>& aligned, string& error) {
    const string output = reads_file.substr(0, reads_file.find('.')) + ".gam";
    vector<string> arguments{params.vg, "giraffe", "-Z", "allele.gbz", "-d", "allele.dist", "-m",
                             "allele.min", "-z", "allele.zipcodes", "-t", to_string(threads),
                             "-f", reads_file, "-o", "gam", "-b", "r10"};
    if (params.max_chain_predecessors > 0) {
        arguments.insert(arguments.end(), {"--max-chain-predecessors",
                                           to_string(params.max_chain_predecessors)});
    }
    ExternalProgram giraffe{.arguments = std::move(arguments),
                            .directory = directory,
                            .stdout_file = output,
                            .stderr_file = output + ".err",
                            .environment = {{"MALLOC_CONF", giraffe_malloc_conf()}}};
    const ExternalProgramResult result = run_program(giraffe);
    if (!result.ok()) {
        error = result.error;
        return false;
    }
    std::ifstream in(directory + "/" + output);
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
    // Each allele is aligned to once: an allele equal to one before it has its alignments.
    vector<size_t> first_of(alleles.size());
    // For each allele aligned to: its directory with its graph and indexes, each read's alignment
    // by its number, and what went wrong.
    struct Target {
        size_t allele = 0;
        string directory;
        vector<optional<Alignment>> aligned;
        string error;
    };
    vector<Target> targets;
    for (size_t a = 0; a < alleles.size(); ++a) {
        first_of[a] = (size_t)(std::find(alleles.begin(), alleles.begin() + a, alleles[a])
                               - alleles.begin());
        if (first_of[a] == a) {
            Target& target = targets.emplace_back();
            target.allele = a;
            target.directory = temp_file::create_directory();
            target.aligned.resize(order.size());
            build_indexes(params, target.directory, alleles[a], target.error);
        }
    }
    // The runs of giraffe: each allele's reads in batches.
    const size_t batch = params.batch_reads > 0 ? params.batch_reads
                                                 : std::max<size_t>(order.size(), 1);
    vector<RealignTask> tasks;
    vector<string> errors;
    vector<pair<size_t, size_t>> task_of;
    for (size_t t = 0; t < targets.size(); ++t) {
        if (!targets[t].error.empty()) {
            continue;
        }
        for (size_t begin = 0; begin < order.size(); begin += batch) {
            task_of.emplace_back(t, begin);
        }
    }
    errors.resize(task_of.size());
    for (size_t i = 0; i < task_of.size(); ++i) {
        const auto [t, begin] = task_of[i];
        const size_t end = std::min(order.size(), begin + batch);
        tasks.push_back(RealignTask{end - begin, [&, i, t, begin, end](size_t threads) {
            Target& target = targets[t];
            const optional<string> reads_file =
                write_reads(target.directory, reads, order, begin, end);
            if (!reads_file) {
                errors[i] = "could not write the reads in " + target.directory;
                return;
            }
            run_giraffe(params, threads, target.directory, *reads_file, order.size(),
                        target.aligned, errors[i]);
        }});
    }
    if (params.run_tasks) {
        params.run_tasks(tasks);
    } else {
        for (RealignTask& task : tasks) {
            task.run(params.threads);
        }
    }
    for (Target& target : targets) {
        temp_file::remove(target.directory);
        if (out.error.empty()) {
            out.error = target.error;
        }
    }
    for (const string& error : errors) {
        if (out.error.empty()) {
            out.error = error;
        }
    }
    if (!out.error.empty()) {
        return out;
    }
    out.by_allele.resize(alleles.size());
    for (Target& target : targets) {
        map<string, Alignment>& aligned_to = out.by_allele[target.allele];
        for (size_t k = 0; k < order.size(); ++k) {
            if (target.aligned[k]) {
                Alignment& alignment = *target.aligned[k];
                const Alignment& read = reads[order[k]];
                alignment.set_name(read.name());
                alignment.set_mapping_quality(std::min(alignment.mapping_quality(),
                                                       read.mapping_quality()));
                aligned_to.emplace(read.name(), std::move(alignment));
            }
        }
    }
    for (size_t a = 0; a < alleles.size(); ++a) {
        if (first_of[a] != a) {
            out.by_allele[a] = out.by_allele[first_of[a]];
        }
    }
    return out;
}

}
