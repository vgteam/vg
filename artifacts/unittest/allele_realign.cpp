/// \file allele_realign.cpp
///
/// Unit tests for aligning a region's reads to new alleles.

#include <cstdlib>
#include <fstream>
#include <iostream>
#include <random>
#include <sstream>

#include "../../src/unittest/catch.hpp"
#include "../allele_realign.hpp"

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
    const Realigned realigned = realign_reads({"ACGTACGTACGTACGT"}, {read}, params);
    REQUIRE(!realigned.error.empty());
    REQUIRE(realigned.by_allele.empty());
}

TEST_CASE("A read is aligned whole or not at all", "[.][allele_realign_vg]") {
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
    // Two records that both align; one that aligns and one that does not; one record with a
    // low mapping quality.
    const vector<Alignment> reads{record("both", allele.substr(1000, 3000), 60),
                                  record("half", allele.substr(9000, 3000), 60),
                                  record("both", allele.substr(5000, 3000), 60),
                                  record("half", random_bases(3000), 60),
                                  record("low", allele.substr(14000, 3000), 5)};
    const Realigned realigned = realign_reads({allele}, reads, RealignParams{.vg = vg});
    REQUIRE(realigned.error.empty());
    const map<string, vector<Alignment>>& aligned = realigned.by_allele.at(0);
    REQUIRE(aligned.size() == 2);
    REQUIRE(aligned.at("both").size() == 2);
    REQUIRE(aligned.at("both")[0].name() == "both");
    REQUIRE(aligned.at("low").size() == 1);
    REQUIRE(aligned.at("low")[0].mapping_quality() == 5);
    REQUIRE(!aligned.count("half"));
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
    std::cerr << name << "\treads\t" << reads.size() << "\tseconds\t" << realigned.seconds
              << "\tpeak_bytes\t" << realigned.peak_bytes << std::endl;
    for (size_t a = 0; a < alleles.size(); ++a) {
        std::cerr << name << "\tallele\t" << a << "\taligned\t" << realigned.by_allele[a].size()
                  << std::endl;
        for (const auto& [read, records] : realigned.by_allele[a]) {
            for (const Alignment& alignment : records) {
                const auto [matches, span] = matches_and_span(alignment);
                std::cout << a << "\t" << read << "\t" << alignment.mapping_quality() << "\t"
                          << matches << "\t" << span << "\t" << alignment.score() << std::endl;
            }
        }
    }
}

}
}
