/// \file allele_realign.cpp
///
/// Unit tests for aligning a region's reads to new alleles.

#include <cstdlib>
#include <filesystem>
#include <fstream>
#include <iostream>
#include <random>
#include <sstream>

#include "../../src/unittest/catch.hpp"
#include "../../src/utility.hpp"
#include "../allele_realign.hpp"
#include "../external_program.hpp"

namespace vg {
namespace unittest {

using namespace vg::multipass;

/// Return the matched bases of `alignment` and the bases of the graph it covers, as the
/// tenth and eleventh columns of vg's GAF give them.
static pair<size_t, size_t> matches_and_span(const Alignment& alignment) {
    size_t matches = 0;
    size_t span = 0;
    for (const Mapping& mapping : alignment.path().mapping()) {
        for (const Edit& edit : mapping.edit()) {
            if (edit.from_length() == edit.to_length() && edit.sequence().empty()) {
                matches += edit.from_length();
            }
            span += edit.from_length();
        }
    }
    return {matches, span};
}

TEST_CASE("A failing program is reported", "[allele_realign]") {
    Alignment read;
    read.set_name("read");
    read.set_sequence("ACGTACGTACGT");
    RealignParams params{.vg = "/nonexistent/vg"};
    // The files of the failed run are kept beside the temporary files, here in a directory that
    // the test removes.
    const string temporary = temp_file::get_dir();
    const string beside = temp_file::create_directory();
    temp_file::set_dir(beside);
    const Realigned realigned = realign_reads({"ACGTACGTACGTACGT"}, {read}, params);
    temp_file::set_dir(temporary);
    REQUIRE(!realigned.error.empty());
    REQUIRE(realigned.by_allele.empty());
    const string said = "\nIts files are kept in ";
    const size_t at = realigned.error.find(said);
    REQUIRE(at != string::npos);
    const string kept = realigned.error.substr(at + said.size());
    REQUIRE(kept.find(beside) == 0);
    REQUIRE(std::filesystem::exists(kept + "/allele.gfa"));
    temp_file::remove(beside);
}

TEST_CASE("Realignment that throws leaves no directory behind", "[allele_realign]") {
    Alignment read;
    read.set_name("read");
    read.set_sequence("ACGTACGTACGT");
    // Programs that do nothing, and a scheduler that throws once the directories are made.
    const string beside = temp_file::create_directory();
    const auto directories = [&beside]() {
        const std::filesystem::directory_iterator entries(std::filesystem::path(beside).parent_path());
        return std::distance(begin(entries), end(entries));
    };
    const auto before = directories();
    auto during = before;
    RealignParams params{.vg = find_program("true").value(), .run_tasks = [&](vector<RealignTask>&) {
        during = directories();
        throw std::runtime_error("no threads");
    }};
    REQUIRE_THROWS(realign_reads({"ACGTACGTACGTACGT", "ACGTACGTACGTACGA"}, {read}, params));
    REQUIRE(during == before + 2);
    REQUIRE(directories() == before);
    temp_file::remove(beside);
}

TEST_CASE("A read with more than one record is not aligned", "[.][allele_realign_vg]") {
    const char* vg = std::getenv("VG_REALIGN_VG");
    if (vg == nullptr) {
        SUCCEED("VG_REALIGN_VG is not set");
        return;
    }
    std::mt19937 generator(7);
    auto random_bases = [&](size_t length) {
        string bases;
        for (size_t i = 0; i < length; ++i) {
            bases += "ACGT"[generator() % 4];
        }
        return bases;
    };
    const string allele = random_bases(20000);
    auto record = [](const string& name, const string& bases, int32_t mapq) {
        Alignment read;
        read.set_name(name);
        read.set_sequence(bases);
        read.set_mapping_quality(mapq);
        return read;
    };
    // A read with two records; one read of one record with a low mapping quality.
    const vector<Alignment> reads{record("both", allele.substr(1000, 3000), 60),
                                  record("both", allele.substr(5000, 3000), 60),
                                  record("low", allele.substr(14000, 3000), 5)};
    const Realigned realigned = realign_reads({allele}, reads, RealignParams{.vg = vg});
    REQUIRE(realigned.error.empty());
    const map<string, Alignment>& aligned = realigned.by_allele.at(0);
    REQUIRE(aligned.size() == 1);
    REQUIRE(aligned.at("low").name() == "low");
    REQUIRE(aligned.at("low").mapping_quality() == 5);
}

TEST_CASE("Reads aligned in runs of a few, in any order, are aligned as in one run",
          "[.][allele_realign_vg]") {
    const char* vg = std::getenv("VG_REALIGN_VG");
    if (vg == nullptr) {
        SUCCEED("VG_REALIGN_VG is not set");
        return;
    }
    std::mt19937 generator(11);
    auto random_bases = [&](size_t length) {
        string bases;
        for (size_t i = 0; i < length; ++i) {
            bases += "ACGT"[generator() % 4];
        }
        return bases;
    };
    const string allele = random_bases(20000);
    // The second allele has an insertion, and the third is the first again.
    const string inserted = allele.substr(0, 9000) + random_bases(300) + allele.substr(9000);
    const vector<string> alleles{allele, inserted, allele};
    vector<Alignment> reads;
    for (size_t i = 0; i < 7; ++i) {
        Alignment& read = reads.emplace_back();
        read.set_name("read" + std::to_string(i));
        read.set_sequence(inserted.substr(1500 * i, 4000));
        read.set_mapping_quality(60);
    }
    const Realigned whole = realign_reads(alleles, reads, RealignParams{.vg = vg});
    REQUIRE(whole.error.empty());
    // Runs of at least two reads, as many as eight runs at once ask for, run last first, each on
    // one thread.
    size_t runs = 0;
    RealignParams params{.vg = vg, .batch_reads = 2, .runs_at_once = 8};
    params.run_tasks = [&](vector<RealignTask>& tasks) {
        runs = tasks.size();
        for (auto task = tasks.rbegin(); task != tasks.rend(); ++task) {
            task->run(1);
        }
    };
    const Realigned batched = realign_reads(alleles, reads, params);
    REQUIRE(batched.error.empty());
    // Two alleles aligned to, each in three runs: no more, so that each has two reads.
    REQUIRE(runs == 6);
    REQUIRE(batched.by_allele.size() == alleles.size());
    for (size_t a = 0; a < alleles.size(); ++a) {
        REQUIRE(batched.by_allele[a].size() == whole.by_allele[a].size());
        // The time giraffe took over a read is all that differs.
        for (const auto& [name, alignment] : whole.by_allele[a]) {
            const Alignment& other = batched.by_allele[a].at(name);
            REQUIRE(other.path().SerializeAsString() == alignment.path().SerializeAsString());
            REQUIRE(other.sequence() == alignment.sequence());
            REQUIRE(other.score() == alignment.score());
            REQUIRE(other.mapping_quality() == alignment.mapping_quality());
        }
    }
}

TEST_CASE("Reads are aligned to recorded alleles", "[.][allele_realign_cases]") {
    // A line naming the case, its reads as FASTQ, their mapping qualities (name and value, one a
    // line), and the file of each allele with flanks, as FASTA of one line.
    const char* path = std::getenv("VG_REALIGN_CASE");
    const char* vg = std::getenv("VG_REALIGN_VG");
    if (path == nullptr || vg == nullptr) {
        SUCCEED("VG_REALIGN_CASE or VG_REALIGN_VG is not set");
        return;
    }
    std::ifstream in(path);
    string line;
    REQUIRE(std::getline(in, line));
    std::istringstream fields(line);
    string name;
    string reads_path;
    string mapq_path;
    fields >> name >> reads_path >> mapq_path;
    vector<string> alleles;
    for (string allele_path; fields >> allele_path;) {
        std::ifstream fasta(allele_path);
        string header;
        string bases;
        std::getline(fasta, header);
        std::getline(fasta, bases);
        alleles.push_back(bases);
    }
    std::map<string, int32_t> mapq;
    {
        std::ifstream values(mapq_path);
        string read;
        int32_t value;
        while (values >> read >> value) {
            mapq[read] = value;
        }
    }
    vector<Alignment> reads;
    {
        std::ifstream fastq(reads_path);
        string header;
        string bases;
        string plus;
        string quality;
        while (std::getline(fastq, header) && std::getline(fastq, bases)
               && std::getline(fastq, plus) && std::getline(fastq, quality)) {
            Alignment& read = reads.emplace_back();
            read.set_name(header.substr(1, header.find_first_of(" \t") - 1));
            read.set_sequence(bases);
            for (char& base : quality) {
                base = (char)(base - 33);
            }
            read.set_quality(quality);
            read.set_mapping_quality(mapq.at(read.name()));
        }
    }
    RealignParams params{.vg = vg};
    const Realigned realigned = realign_reads(alleles, reads, params);
    REQUIRE(realigned.error.empty());
    std::cerr << name << "\treads\t" << reads.size() << std::endl;
    for (size_t a = 0; a < alleles.size(); ++a) {
        std::cerr << name << "\tallele\t" << a << "\taligned\t" << realigned.by_allele[a].size()
                  << std::endl;
        for (const auto& [read, alignment] : realigned.by_allele[a]) {
            const auto [matches, span] = matches_and_span(alignment);
            std::cout << a << "\t" << read << "\t" << alignment.mapping_quality() << "\t"
                      << matches << "\t" << span << "\t" << alignment.score() << std::endl;
        }
    }
}

}
}
