#include "allele_realign.hpp"

#include <algorithm>
#include <cstdlib>
#include <filesystem>
#include <fstream>
#include <memory>
#include <mutex>
#include <thread>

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

/// Write the reads numbered `begin` to `end` in `order` of `reads` to the file `path`, the read
/// numbered `k` under the name `k`: as FASTQ where `qualities`, and as FASTA otherwise. Return
/// whether it was written.
static bool write_reads(const string& path, const vector<Alignment>& reads,
                        const vector<size_t>& order, size_t begin, size_t end, bool qualities) {
    std::ofstream out(path);
    for (size_t k = begin; k < end; ++k) {
        const Alignment& read = reads[order[k]];
        write_read(out, to_string(k), read.sequence(), read.quality(), qualities);
    }
    out.close();
    return !out.fail();
}

/// How many runs of giraffe an allele's reads are split into, for each run that can go at once.
static constexpr size_t REALIGN_OVERSPLIT = 3;

/// Return the allocator settings giraffe runs with: transparent huge pages for its memory, before
/// any settings this process was given, which come later and so win. Giraffe gives back and takes
/// again large blocks of memory for each read. With huge pages, 16 giraffe runs at once on the
/// chr20 and chr19 centromere alleles had 63% fewer page faults, 35% less kernel time and ended
/// 10% sooner, holding 7% more memory. The allocator does not change what giraffe aligns.
static string giraffe_malloc_conf() {
    const char* own = std::getenv("MALLOC_CONF");
    return own != nullptr && *own != '\0' ? string("thp:always,") + own : string("thp:always");
}

/// Align the reads in the file `reads_file`, each named by its number, to the allele whose graph
/// and indexes are in `directory`, with giraffe on `threads` threads writing to `output` there,
/// and put each read's alignment in `aligned` by its number, where it has one. Runs on other reads
/// of the same directory can run at once. Return false where giraffe fails, with `error` saying
/// why.
static bool run_giraffe(const RealignParams& params, size_t threads, const string& directory,
                        const string& reads_file, const string& output, size_t reads,
                        vector<optional<Alignment>>& aligned, string& error) {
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

/// A temporary directory, removed when it goes out of scope.
struct TemporaryDirectory {
    const string path = temp_file::create_directory();

    TemporaryDirectory() = default;
    TemporaryDirectory(const TemporaryDirectory&) = delete;
    TemporaryDirectory& operator=(const TemporaryDirectory&) = delete;
    ~TemporaryDirectory() { temp_file::remove(path); }
};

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
        unique_ptr<TemporaryDirectory> directory = make_unique<TemporaryDirectory>();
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
            target.aligned.resize(order.size());
        }
    }
    // Each allele's graph and indexes are built at once, each on threads of its own: an allele of
    // megabases takes tens of seconds, much of it on one thread.
    {
        vector<std::jthread> builders;
        for (Target& target : targets) {
            builders.emplace_back([&params, &alleles, &target]() {
                build_indexes(params, target.directory->path, alleles[target.allele], target.error);
            });
        }
        for (std::jthread& builder : builders) {
            builder.join();
        }
    }
    // The runs of giraffe. Each run loads its allele's indexes again and starts on few reads at a
    // time, so an allele's reads are split only as far as it takes for the alleles' runs to fill
    // the runs that can go at once three times over, and into runs of no fewer than
    // `params.batch_reads` reads. Three times over, so that threads a run gives back as it ends
    // go to runs still waiting, and the last run to start does not run on the few threads that
    // were free when it started while the others' threads stand idle. Each read is aligned on its
    // own, under its own number, so how the reads are split does not change an alignment. Every
    // allele takes the same runs of reads, written once, in the first allele's directory, by the
    // first run to need them.
    size_t runs = 1;
    if (params.batch_reads > 0 && !targets.empty()) {
        const size_t wanted = REALIGN_OVERSPLIT
                              * ((std::max<size_t>(params.runs_at_once, 1) + targets.size() - 1)
                                 / targets.size());
        runs = std::clamp<size_t>(order.size() / params.batch_reads, 1, wanted);
    }
    const bool qualities = std::ranges::all_of(reads, [](const Alignment& read) {
        return read.quality().size() == read.sequence().size() && !read.sequence().empty();
    });
    // For each run of reads: its first read, its file, and whether the file was written.
    struct ReadsFile {
        size_t begin = 0;
        size_t end = 0;
        string name;
        std::once_flag once;
        bool written = false;
    };
    vector<ReadsFile> files(runs);
    for (size_t r = 0; r < runs; ++r) {
        files[r].begin = order.size() * r / runs;
        files[r].end = order.size() * (r + 1) / runs;
        files[r].name = "reads_" + to_string(files[r].begin) + (qualities ? ".fq" : ".fa");
    }
    vector<RealignTask> tasks;
    vector<string> errors;
    vector<pair<size_t, size_t>> task_of;
    for (size_t t = 0; t < targets.size(); ++t) {
        if (!targets[t].error.empty()) {
            continue;
        }
        for (size_t r = 0; r < runs; ++r) {
            task_of.emplace_back(t, r);
        }
    }
    errors.resize(task_of.size());
    // giraffe runs in each allele's directory, so it is given the reads by their whole path.
    const string reads_directory =
        targets.empty() ? string()
                        : std::filesystem::absolute(targets.front().directory->path).string();
    for (size_t i = 0; i < task_of.size(); ++i) {
        const auto [t, r] = task_of[i];
        tasks.push_back(RealignTask{files[r].end - files[r].begin, [&, i, t, r](size_t threads) {
            Target& target = targets[t];
            ReadsFile& file = files[r];
            const string path = reads_directory + "/" + file.name;
            std::call_once(file.once, [&]() {
                file.written = write_reads(path, reads, order, file.begin, file.end, qualities);
            });
            if (!file.written) {
                errors[i] = "could not write the reads in " + reads_directory;
                return;
            }
            run_giraffe(params, threads, target.directory->path, path,
                        "reads_" + to_string(file.begin) + ".gam", order.size(), target.aligned,
                        errors[i]);
        }});
    }
    if (params.run_tasks) {
        params.run_tasks(tasks);
    } else {
        for (RealignTask& task : tasks) {
            task.run(params.threads);
        }
    }
    // The first allele something went wrong with.
    const Target* failed = nullptr;
    for (const Target& target : targets) {
        if (failed == nullptr && !target.error.empty()) {
            out.error = target.error;
            failed = &target;
        }
    }
    for (size_t i = 0; i < errors.size(); ++i) {
        if (failed == nullptr && !errors[i].empty()) {
            out.error = errors[i];
            failed = &targets[task_of[i].first];
        }
    }
    if (failed != nullptr) {
        out.error += "\nIts files are " + keep_failed_run(failed->directory->path);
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
