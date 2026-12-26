/// \file read_consensus_step.cpp
///
/// Unit tests for the read-consensus step of MultiPassCaller: a snarl, or a run of neighbouring
/// snarls, gains the consensus of the reads of a strand that disagree with what is called on
/// it, and is called with it.

#include <atomic>

#include "../../src/unittest/catch.hpp"
#include "../../src/alignment_scorer.hpp"
#include "../allele_likelihood.hpp"
#include "../../src/integrated_snarl_finder.hpp"
#include "../linkage_collector.hpp"
#include "../linkage_hmm.hpp"
#include "../multipass_caller.hpp"
#include "../read_likelihood_caller.hpp"
#include "../in_memory_read_source.hpp"
#include "../../src/traversal_support.hpp"
#include "../../src/sorted_vcf_writer.hpp"
#include "../../src/utility.hpp"
#include "support/decomposition_pair.hpp"

#include <bdsg/hash_graph.hpp>
#include <bdsg/overlays/path_position_overlays.hpp>
#include <gbwt/dynamic_gbwt.h>

#include <cstdlib>
#include <fstream>
#include <functional>
#include <limits>
#include <map>
#include <random>
#include <regex>
#include <sstream>

#include <sys/stat.h>

namespace vg {
namespace unittest {

using namespace vg::multipass;

namespace {

/// The bases strand 1 of the sample has between nodes 4 and 7, which no walk spells.
const string NOVEL = "TGCATGCAAGTCGATCGGATTACAGCTAGCTAGGATCCATGCAATGCCGTAAGCTTGCAT";

/// A graph of three snarls in a chain, 1-4, 4-7 and 7-10, each a choice of two single bases.
void make_chain(bdsg::HashGraph& graph) {
    std::mt19937 random(11);
    auto bases = [&](size_t length) {
        string seq;
        for (size_t i = 0; i < length; ++i) {
            seq += "ACGT"[random() % 4];
        }
        return seq;
    };
    const vector<string> sequences{bases(40), "A", "T", bases(30), "C", "G", bases(30), "A",
                                   "C", bases(40)};
    for (size_t i = 0; i < sequences.size(); ++i) {
        graph.create_handle(sequences[i], (nid_t)i + 1);
    }
    for (const auto& [from, to] : vector<pair<nid_t, nid_t>>{
             {1, 2}, {1, 3}, {2, 4}, {3, 4}, {4, 5}, {4, 6}, {5, 7}, {6, 7}, {7, 8}, {7, 9},
             {8, 10}, {9, 10}}) {
        graph.create_edge(graph.get_handle(from), graph.get_handle(to));
    }
}

/// The walks of the panel's four haplotypes.
const vector<vector<nid_t>> PANEL{{1, 2, 4, 5, 7, 8, 10},
                                  {1, 3, 4, 6, 7, 9, 10},
                                  {1, 2, 4, 5, 7, 8, 10},
                                  {1, 3, 4, 5, 7, 9, 10}};

/// A read of the whole of `walk`, matching every node, named `name`. With `inserted` not empty,
/// the read has those bases after node 4 and visits neither node 5 nor node 6.
Alignment read_of(const HandleGraph& graph, const string& name, const vector<nid_t>& walk,
                  const string& inserted = "") {
    Alignment aln;
    aln.set_name(name);
    string seq;
    for (nid_t n : walk) {
        if (!inserted.empty() && (n == 5 || n == 6)) {
            continue;
        }
        const string node_seq = graph.get_sequence(graph.get_handle(n, false));
        Mapping* m = aln.mutable_path()->add_mapping();
        m->mutable_position()->set_node_id(n);
        Edit* e = m->add_edit();
        e->set_from_length((int32_t)node_seq.size());
        e->set_to_length((int32_t)node_seq.size());
        seq += node_seq;
        if (!inserted.empty() && n == 4) {
            Edit* insertion = m->add_edit();
            insertion->set_to_length((int32_t)inserted.size());
            insertion->set_sequence(inserted);
            seq += inserted;
        }
    }
    aln.set_sequence(seq);
    aln.set_mapping_quality(60);
    return aln;
}

/// What a call of the chain gave.
struct Called {
    /// The records of the VCF, and its header.
    vector<string> records;
    string header;
    ReadConsensusCounts counts;
    CommitCounts committed;
    /// What the caller reported.
    string report;
};

/// Where not 0, the most bases between the bounds that the scorer aligns, in place of its own.
size_t scoring_max_bases = 0;
/// Where not 0, the most read-allele alignments the scorer makes at a site, in place of its own.
size_t scoring_max_alignments = 0;

/// Call the chain that `make` builds, whose panel is `panel`, from `reads` with the linkage
/// model, read phasing and the read-consensus step, which has the settings `options`.
/// `set_assembly`, where given, is applied to the assembly settings after `assemble`,
/// `per_strand` and `assembler`, so it can change any of them.
Called call_graph(const function<void(bdsg::HashGraph&)>& make,
                  const vector<vector<nid_t>>& panel, const vector<Alignment>& reads,
                  const ReadConsensusOptions& options, bool flatten = false,
                  bool assemble = false, bool per_strand = false,
                  shared_ptr<const ReadAssembler> assembler = nullptr,
                  const function<void(AssemblyOptions&)>& set_assembly = nullptr) {
    const vector<vector<nid_t>>& PANEL = panel;
    const bool consensus = options.enabled;
    bdsg::HashGraph graph;
    make(graph);
    for (size_t h = 0; h < PANEL.size(); ++h) {
        path_handle_t handle = graph.create_path_handle(h == 0 ? "ref" : "h" + std::to_string(h));
        for (nid_t n : PANEL[h]) {
            graph.append_step(handle, graph.get_handle(n));
        }
    }
    bdsg::PositionOverlay positioned(&graph);
    IntegratedSnarlFinder finder(graph);
    DecompositionPair pair(graph, finder);

    // Each haplotype is stored in both orientations, so GBWT sequences 2h and 2h + 1 are
    // haplotype h.
    gbwt::vector_type text;
    vector<size_t> haplotype_of_sequence;
    for (size_t h = 0; h < PANEL.size(); ++h) {
        for (nid_t id : PANEL[h]) {
            text.push_back(gbwt::Node::encode(id, false));
        }
        text.push_back(gbwt::ENDMARKER);
        for (auto it = PANEL[h].rbegin(); it != PANEL[h].rend(); ++it) {
            text.push_back(gbwt::Node::encode(*it, true));
        }
        text.push_back(gbwt::ENDMARKER);
        haplotype_of_sequence.push_back(h);
        haplotype_of_sequence.push_back(h);
    }
    gbwt::DynamicGBWT dynamic_gbwt;
    dynamic_gbwt.insert(text, true);
    const gbwt::GBWT index(dynamic_gbwt);

    InMemorySiteReadSource source;
    for (const Alignment& aln : reads) {
        source.add(aln);
    }
    QualAdjAlignmentScorer qual_scorer;
    MatrixAlignmentScorer plain_scorer;
    AlleleLikelihoodParams scoring;
    scoring.collect_read_phasing = true;
    if (scoring_max_bases > 0) {
        scoring.sequence_allele_max_bases = scoring_max_bases;
    }
    if (scoring_max_alignments > 0) {
        scoring.sequence_allele_max_alignments = scoring_max_alignments;
    }
    if (consensus) {
        const double clamp = -std::log(scoring.min_mismap_prob);
        scoring.span_rank = options.reads_needed(clamp);
        scoring.run_span_rank = options.run_reads_needed(clamp);
        scoring.span_loss_cap = -std::log(scoring.min_mismap_prob);
        scoring.span_gap_reach = options.run_max_junction;
    }
    GraphAlignedAlleleLikelihoodCalculator calculator(positioned, source, qual_scorer,
                                                      plain_scorer, scoring);
    ReadLikelihoodSnarlCaller genotyper(calculator);
    PathTraversalFinder traversal_finder(positioned);
    SortedVCFWriter output("sample");
    MultiPassCaller caller(positioned, genotyper, pair.distance_index, output, "sample",
                           traversal_finder, ReferencePathTable({"ref"}, {0}, {2}), false,
                           make_pair((size_t)0, numeric_limits<size_t>::max()));
    LinkageCollector collector(LinkageModel::Params(), PANEL.size());
    MultiPassCaller::Settings settings;
    settings.linkage = &collector;
    settings.gbwt = &index;
    settings.sequence_to_haplotype = &haplotype_of_sequence;
    settings.emit_phasing = true;
    settings.nested_calling = true;
    settings.flatten_records = flatten;
    settings.read_phasing = true;
    // The chain has too few reads to fit a temper, so it is given.
    settings.regenotype = true;
    settings.regenotype_params.temper = 1.0;
    settings.regenotype_passes = 2;
    settings.read_consensus = options;
    settings.assembly.enabled = assemble;
    settings.assembly.per_strand = per_strand;
    if (assembler != nullptr) {
        settings.assembly.assembler = assembler;
    }
    if (set_assembly) {
        set_assembly(settings.assembly);
    }
    settings.read_source = &source;
    caller.configure(settings);
    caller.add_header_lines();
    genotyper.add_header_lines(output);
    // The caller reports to stderr.
    stringstream reports;
    std::streambuf* errors = cerr.rdbuf(reports.rdbuf());
    caller.call(GraphCaller::RecurseOnFail, []() {});
    cerr.rdbuf(errors);
    stringstream vcf;
    output.set_contigs({{"ref", positioned.get_path_length(positioned.get_path_handle("ref"))}});
    output.write_variants(vcf);

    Called called;
    called.counts = caller.read_consensus_counts();
    called.committed = caller.read_consensus_commit_counts();
    called.report = reports.str();
    for (string line; getline(vcf, line);) {
        if (!line.empty() && line[0] != '#') {
            called.records.push_back(line);
        } else {
            called.header += line + "\n";
        }
    }
    return called;
}

/// Call the chain of `make_chain` from `reads`, with the read-consensus step on where
/// `consensus` is.
Called call_chain(const vector<Alignment>& reads, bool consensus, bool flatten = false) {
    ReadConsensusOptions options;
    options.enabled = consensus;
    return call_graph(make_chain, PANEL, reads, options, flatten);
}

/// The reads of a sample whose strand 0 is haplotype 0 and whose strand 1 is haplotype 1, with
/// `inserted` in place of the base between nodes 4 and 7 on strand 1 if it is not empty.
vector<Alignment> sample_reads(const string& inserted) {
    bdsg::HashGraph graph;
    make_chain(graph);
    vector<Alignment> reads;
    for (size_t i = 0; i < 12; ++i) {
        reads.push_back(read_of(graph, "x" + std::to_string(i), PANEL[0]));
        reads.push_back(read_of(graph, "y" + std::to_string(i), PANEL[1], inserted));
    }
    return reads;
}

/// Return field `column` (from 0) of the tab-separated `record`.
string field(const string& record, size_t column) {
    stringstream fields(record);
    string value;
    for (size_t i = 0; i <= column; ++i) {
        getline(fields, value, '\t');
    }
    return value;
}

/// Return the record of `records` whose ID is `id` or starts with `id` and `_`, or "".
string record_of(const vector<string>& records, const string& id) {
    for (const string& record : records) {
        if (field(record, 2) == id || field(record, 2).rfind(id + "_", 0) == 0) {
            return record;
        }
    }
    return "";
}

}

TEST_CASE("A snarl whose reads on one strand carry 60 bases no walk spells gains them as an allele",
          "[read_consensus_step]") {
    const vector<Alignment> reads = sample_reads(NOVEL);

    SECTION("with the step on, the snarl is called with the consensus and marked") {
        const Called called = call_chain(reads, true);
        REQUIRE(called.committed.sites_changed == 1);
        REQUIRE(called.committed.sites_called == 1);
        REQUIRE(called.counts.candidate_strands == 1);
        REQUIRE(called.committed.runs_treated == 0);
        // Only the snarl with the 60 bases has its reads fetched again.
        REQUIRE(called.counts.tested == 1);
        REQUIRE(called.header.find("##INFO=<ID=CR,") != string::npos);
        const string record = record_of(called.records, ">4>7");
        REQUIRE(!record.empty());
        // The 60 bases replace the one base between the bounds on one strand.
        REQUIRE(field(record, 3) == "C");
        REQUIRE(field(record, 4) == NOVEL);
        const string genotype = field(record, 9).substr(0, 3);
        REQUIRE((genotype == "0|1" || genotype == "1|0"));
        REQUIRE((";" + field(record, 7) + ";").find(";CR;") != string::npos);
        // The strand with the 60 bases is the one that takes T at the first snarl.
        const string first = field(record_of(called.records, ">1>4"), 9).substr(0, 3);
        REQUIRE(first == genotype);
        // The other records are not marked.
        REQUIRE((";" + field(record_of(called.records, ">1>4"), 7) + ";").find(";CR;") == string::npos);
        REQUIRE((";" + field(record_of(called.records, ">7>10"), 7) + ";").find(";CR;") == string::npos);
    }

    SECTION("with the step off, the snarl has no such allele and no record is marked") {
        const Called called = call_chain(reads, false);
        REQUIRE(called.counts.sites == 0);
        REQUIRE(called.header.find("ID=CR") == string::npos);
        for (const string& record : called.records) {
            REQUIRE(record.find(NOVEL) == string::npos);
            REQUIRE((";" + field(record, 7) + ";").find(";CR;") == string::npos);
        }
    }

    SECTION("flat records spell the consensus and are marked") {
        const Called called = call_chain(reads, true, true);
        REQUIRE(called.committed.sites_called == 1);
        // The three snarls of the chain are one run of flat records, each named by the snarl
        // that holds its difference.
        string record;
        for (const string& line : called.records) {
            REQUIRE(field(line, 2).find("_") != string::npos);
            if (field(line, 4) == NOVEL) {
                record = line;
            }
        }
        REQUIRE(!record.empty());
        REQUIRE(field(record, 2).rfind(">4>7_", 0) == 0);
        REQUIRE((";" + field(record, 7) + ";").find(";CR;") != string::npos);
        REQUIRE((";" + field(record, 7) + ";").find(";FL;") != string::npos);
    }
}

TEST_CASE("Reads with more bases between the bounds than the scorer aligns are counted as left "
          "out of a consensus",
          "[read_consensus_step][limits]") {
    const vector<Alignment> reads = sample_reads(NOVEL);
    clear_limit_counts();
    scoring_max_bases = 30;
    const Called called = call_chain(reads, true);
    scoring_max_bases = 0;
    // The twelve reads of the strand with the 60 bases have more than 30 between the bounds.
    const LimitCount left_out = limit_count(Limit::consensus_read_bases);
    REQUIRE(left_out.times == 12);
    REQUIRE(left_out.largest == NOVEL.size());
    REQUIRE(left_out.limit == 30);
    REQUIRE(called.counts.long_reads.times == 12);
    REQUIRE(called.committed.sites_changed == 0);
}

TEST_CASE("The alignment budget of a consensus is checked against the alleles the site will have",
          "[read_consensus_step][limits]") {
    // At the snarl 4-7, strand 0 is called as the reference, so the site the consensus makes has
    // at most three alleles: the reference, what strand 1 is called as, and the consensus. Its
    // 24 spanning reads need at most 72 alignments, within 80, though four alleles would need 96.
    const vector<Alignment> reads = sample_reads(NOVEL);
    clear_limit_counts();
    scoring_max_alignments = 80;
    const Called called = call_chain(reads, true);
    scoring_max_alignments = 0;
    REQUIRE(called.counts.over_cap == 0);
    REQUIRE(limit_count(Limit::consensus_cap).times == 0);
    REQUIRE(called.committed.sites_changed == 1);
    REQUIRE(record_of(called.records, ">4>7").find(NOVEL) != string::npos);
}

TEST_CASE("A site whose reads and alleles need more alignments than the scorer makes is counted "
          "as left alone",
          "[read_consensus_step][limits]") {
    // The 24 spanning reads of the snarl 4-7 need at least 48 alignments against two alleles.
    const vector<Alignment> reads = sample_reads(NOVEL);
    clear_limit_counts();
    scoring_max_alignments = 40;
    const Called called = call_chain(reads, true);
    scoring_max_alignments = 0;
    REQUIRE(called.counts.over_cap > 0);
    // The sites left alone are reported as the step's own report counts them.
    REQUIRE(limit_count(Limit::consensus_cap).times == called.counts.over_cap);
    REQUIRE(called.committed.sites_changed == 0);
}

TEST_CASE("A snarl whose reads agree with what is called gains no allele",
          "[read_consensus_step]") {
    const vector<Alignment> reads = sample_reads("");
    const Called with_step = call_chain(reads, true);
    REQUIRE(with_step.counts.sites == 3);
    REQUIRE(with_step.counts.candidate_strands == 0);
    REQUIRE(with_step.committed.sites_changed == 0);
    REQUIRE(with_step.committed.sites_called == 0);
    // No read has 15 bases between the bounds of a snarl, and no called allele has, so no
    // snarl's reads are fetched again.
    REQUIRE(with_step.counts.tested == 0);
    // The records are those of a call without the step.
    REQUIRE(with_step.records == call_chain(reads, false).records);
}

namespace {

/// One unit of a tandem repeat. Its fourth base is the one that varies.
const string UNIT = "CTGATCAGGCTTAGCCATGA";
/// The bases of a unit after the one that varies, and those of the next unit before it.
const string REST = UNIT.substr(4) + UNIT.substr(0, 3);

/// Return `length` bases drawn with `random`.
string drawn(std::mt19937& random, size_t length) {
    string seq;
    for (size_t i = 0; i < length; ++i) {
        seq += "ACGT"[random() % 4];
    }
    return seq;
}

/// Build a chain of three snarls, 1-4, 4-7 and 7-10, each a choice of A or G, from the ten
/// node sequences that `flank`, `between` and the two bases give.
void make_three(bdsg::HashGraph& graph, const vector<string>& sequences) {
    for (size_t i = 0; i < sequences.size(); ++i) {
        graph.create_handle(sequences[i], (nid_t)i + 1);
    }
    for (const auto& [from, to] : vector<pair<nid_t, nid_t>>{
             {1, 2}, {1, 3}, {2, 4}, {3, 4}, {4, 5}, {4, 6}, {5, 7}, {6, 7}, {7, 8}, {7, 9},
             {8, 10}, {9, 10}}) {
        graph.create_edge(graph.get_handle(from), graph.get_handle(to));
    }
}

/// A graph of three units of a tandem repeat between two flanks. The base that varies in each
/// unit is a snarl, so the two nodes between the snarls are `REST`, 19 bases of the repeat.
void make_repeat(bdsg::HashGraph& graph) {
    std::mt19937 random(5);
    const string left = drawn(random, 40);
    const string right = drawn(random, 40);
    make_three(graph, {left + UNIT.substr(0, 3), "A", "G", REST, "A", "G", REST, "A", "G",
                       UNIT.substr(4) + right});
}

/// A graph of three snarls with bases of no repeat between them.
void make_unique(bdsg::HashGraph& graph) {
    std::mt19937 random(7);
    vector<string> sequences{drawn(random, 40), "A", "G", drawn(random, 19), "A", "G",
                             drawn(random, 19), "A", "G", drawn(random, 40)};
    make_three(graph, sequences);
}

/// The walks of the panel's four haplotypes: the first takes G at each snarl, the second A.
const vector<vector<nid_t>> THREE_PANEL{{1, 3, 4, 6, 7, 9, 10},
                                        {1, 2, 4, 5, 7, 8, 10},
                                        {1, 3, 4, 6, 7, 9, 10},
                                        {1, 2, 4, 5, 7, 9, 10}};

/// A read of the whole of `walk`, named `name`, with the bases `inserted` gives after the last
/// base of a node, a base that is not the node's at each of the offsets `changed` gives, and
/// the bases `inside` gives before the base at an offset of a node.
Alignment read_with(const HandleGraph& graph, const string& name, const vector<nid_t>& walk,
                    const map<nid_t, string>& inserted,
                    const map<nid_t, vector<size_t>>& changed = {},
                    const map<nid_t, pair<size_t, string>>& inside = {}) {
    Alignment aln;
    aln.set_name(name);
    string seq;
    for (nid_t n : walk) {
        const string node_seq = graph.get_sequence(graph.get_handle(n, false));
        Mapping* m = aln.mutable_path()->add_mapping();
        m->mutable_position()->set_node_id(n);
        const vector<size_t> offsets = changed.contains(n) ? changed.at(n) : vector<size_t>();
        size_t from = 0;
        auto match_to = [&](size_t to) {
            if (to > from) {
                Edit* e = m->add_edit();
                e->set_from_length((int32_t)(to - from));
                e->set_to_length((int32_t)(to - from));
                seq += node_seq.substr(from, to - from);
            }
            from = to;
        };
        if (inside.contains(n)) {
            match_to(inside.at(n).first);
            Edit* insertion = m->add_edit();
            insertion->set_to_length((int32_t)inside.at(n).second.size());
            insertion->set_sequence(inside.at(n).second);
            seq += inside.at(n).second;
        }
        for (size_t offset : offsets) {
            match_to(offset);
            Edit* e = m->add_edit();
            e->set_from_length(1);
            e->set_to_length(1);
            e->set_sequence(node_seq[offset] == 'A' ? "C" : "A");
            seq += e->sequence();
            from = offset + 1;
        }
        match_to(node_seq.size());
        if (inserted.contains(n)) {
            Edit* insertion = m->add_edit();
            insertion->set_to_length((int32_t)inserted.at(n).size());
            insertion->set_sequence(inserted.at(n));
            seq += inserted.at(n);
        }
    }
    aln.set_sequence(seq);
    aln.set_mapping_quality(60);
    return aln;
}

}

/// Return the sequence strand `strand` of the sample has, as the flat records of `records`
/// spell it: `reference`, with each record's allele for the strand in place of its REF.
string spelled_flat(const string& reference, const vector<string>& records, size_t strand) {
    string spelled;
    size_t copied = 0;
    for (const string& record : records) {
        vector<string> alleles{field(record, 3)};
        stringstream alts(field(record, 4));
        for (string alt; getline(alts, alt, ',');) {
            alleles.push_back(alt);
        }
        const string genotype = field(record, 9).substr(0, 3);
        REQUIRE(genotype[1] == '|');
        const size_t at = std::stoul(field(record, 1)) - 1;
        const string& allele = alleles.at((size_t)(genotype[2 * strand] - '0'));
        if (&allele == &alleles[0]) {
            continue;
        }
        REQUIRE(at >= copied);
        spelled += reference.substr(copied, at - copied) + allele;
        copied = at + alleles[0].size();
    }
    return spelled + reference.substr(copied);
}

TEST_CASE("A run of snarls in a tandem repeat gains an expansion its reads place in different "
          "snarls", "[read_consensus_step]") {
    bdsg::HashGraph graph;
    make_repeat(graph);
    // Strand 0 takes G at each snarl. Strand 1 takes A, and has three more units of the
    // repeat, which the mapper puts after node 1, node 4 or node 7: the read is the same.
    string expansion;
    for (size_t i = 0; i < 3; ++i) {
        expansion += "A" + REST;
    }
    vector<Alignment> reads;
    for (size_t i = 0; i < 12; ++i) {
        reads.push_back(read_with(graph, "x" + std::to_string(i), THREE_PANEL[0], {}));
        reads.push_back(read_with(graph, "y" + std::to_string(i), THREE_PANEL[1],
                                  {{(nid_t)(1 + 3 * (i % 3)), expansion}}));
    }
    REQUIRE(reads[1].sequence() == reads[3].sequence());
    REQUIRE(reads[1].sequence() == reads[5].sequence());
    ReadConsensusOptions options;
    options.enabled = true;

    SECTION("no snarl gains an allele on its own, and the run does") {
        const Called called = call_graph(make_repeat, THREE_PANEL, reads, options);
        // Each snarl has four reads of the strand with the expansion, and eight without, so
        // the consensus of its reads is what is called.
        REQUIRE(called.counts.candidate_strands == 0);
        // The run of the first two snarls is treated, and the third snarl then gives it the
        // reads whose expansion the mapper put there. The three become one site.
        REQUIRE(called.committed.runs_treated == 1);
        REQUIRE(called.committed.runs_merged == 1);
        REQUIRE(called.committed.sites_changed == 1);
        REQUIRE(called.committed.sites_called == 1);
        // The reference path takes the first haplotype's walk, as the first read does.
        REQUIRE(!record_of(called.records, ">1>10").empty());
        const string first = spelled_flat(reads[0].sequence(), called.records, 0);
        const string second = spelled_flat(reads[0].sequence(), called.records, 1);
        REQUIRE((first == reads[1].sequence() || second == reads[1].sequence()));
        REQUIRE((first == reads[0].sequence() || second == reads[0].sequence()));
    }
    SECTION("a run that needs more alignments than the scorer makes is not treated, and counted") {
        scoring_max_alignments = 24;
        const Called called = call_graph(make_repeat, THREE_PANEL, reads, options);
        scoring_max_alignments = 0;
        REQUIRE(called.committed.runs_treated == 0);
        REQUIRE(called.counts.runs_over_cap == 1);
        REQUIRE(called.counts.over_cap == 0);
    }
}

/// Require that `called` made one site of the first two snarls of the three-snarl chain, and
/// that its records spell the sequences of the reads `plain`, which takes the reference path,
/// and `changed`, one on each strand. With `flatten`, the call was made with flat records.
void require_first_two_merged(const Called& called, const Alignment& plain,
                              const Alignment& changed, bool flatten = false) {
    REQUIRE(called.committed.runs_treated == 1);
    REQUIRE(called.committed.runs_merged == 1);
    // The second snarl is removed, and the one site takes the place of the first.
    REQUIRE(called.committed.sites_changed == 1);
    REQUIRE(called.committed.sites_called == 1);
    REQUIRE(record_of(called.records, ">1>4").empty());
    REQUIRE(record_of(called.records, ">4>7").empty());
    // With flat records, the one site and the third snarl are one run, whose records are named
    // by the site that holds each difference.
    const string merged = record_of(called.records, ">1>7");
    REQUIRE(!merged.empty());
    REQUIRE((";" + field(merged, 7) + ";").find(";CR;") != string::npos);
    REQUIRE(((";" + field(merged, 7) + ";").find(";FL;") != string::npos) == flatten);
    REQUIRE(!record_of(called.records, ">7>10").empty());
    const string first = spelled_flat(plain.sequence(), called.records, 0);
    const string second = spelled_flat(plain.sequence(), called.records, 1);
    REQUIRE((first == changed.sequence() || second == changed.sequence()));
    REQUIRE((first == plain.sequence() || second == plain.sequence()));
}

TEST_CASE("A run whose consensus changes the node between two snarls becomes one site",
          "[read_consensus_step]") {
    bdsg::HashGraph graph;
    make_unique(graph);
    // Strand 1 has ten more bases in each of the first two snarls, and two bases of node 4,
    // which is between them, changed.
    vector<Alignment> reads;
    for (size_t i = 0; i < 12; ++i) {
        reads.push_back(read_with(graph, "x" + std::to_string(i), THREE_PANEL[0], {}));
        reads.push_back(read_with(graph, "y" + std::to_string(i), THREE_PANEL[1],
                                  {{1, "TTGACCATGC"}, {4, "GGATCTTACA"}}, {{4, {6, 12}}}));
    }
    ReadConsensusOptions options;
    options.enabled = true;
    // The reference path takes the first haplotype's walk.
    for (const bool flatten : {false, true}) {
        const Called called = call_graph(make_unique, THREE_PANEL, reads, options, flatten);
        // Each of the two snarls has reads that no allele explains, and the run of the two is
        // treated before either, so neither is tested on its own.
        REQUIRE(called.counts.tested == 0);
        require_first_two_merged(called, reads[0], reads[1], flatten);
    }
}

TEST_CASE("A run whose reads have bases inside the node between two snarls becomes one site",
          "[read_consensus_step]") {
    const string novel = "TTGACCATGCGGATCTTACATTGACC";
    ReadConsensusOptions options;
    options.enabled = true;

    SECTION("across a node of few bases") {
        bdsg::HashGraph graph;
        make_unique(graph);
        vector<Alignment> reads;
        for (size_t i = 0; i < 12; ++i) {
            reads.push_back(read_with(graph, "x" + std::to_string(i), THREE_PANEL[0], {}));
            reads.push_back(read_with(graph, "y" + std::to_string(i), THREE_PANEL[1], {}, {},
                                      {{4, {9, novel}}}));
        }
        const Called called = call_graph(make_unique, THREE_PANEL, reads, options);
        // No read has a base more between the bounds of any snarl.
        REQUIRE(called.counts.tested == 0);
        require_first_two_merged(called, reads[0], reads[1]);
    }

    SECTION("across a node of 80 bases") {
        // The node between the first two snarls has 80 bases.
        auto make_long = [](bdsg::HashGraph& graph) {
            std::mt19937 random(11);
            vector<string> sequences{drawn(random, 40), "A", "G", drawn(random, 80), "A", "G",
                                     drawn(random, 19), "A", "G", drawn(random, 40)};
            make_three(graph, sequences);
        };
        bdsg::HashGraph graph;
        make_long(graph);
        vector<Alignment> reads;
        for (size_t i = 0; i < 12; ++i) {
            reads.push_back(read_with(graph, "x" + std::to_string(i), THREE_PANEL[0], {}));
            reads.push_back(read_with(graph, "y" + std::to_string(i), THREE_PANEL[1], {}, {},
                                      {{4, {37, novel}}}));
        }
        const Called called = call_graph(make_long, THREE_PANEL, reads, options);
        require_first_two_merged(called, reads[0], reads[1]);
    }
}

TEST_CASE("A snarl is tested where its reads' losses, each at most one read's say, reach the "
          "least gain", "[read_consensus_step]") {
    bdsg::HashGraph graph;
    make_chain(graph);
    // Strand 1 reads a base at node 6 that no allele has. That costs each such read a
    // mismatch, less than the least gain, but more than one read's say.
    auto reads_with = [&](size_t changed) {
        vector<Alignment> reads;
        for (size_t i = 0; i < 12; ++i) {
            reads.push_back(read_with(graph, "x" + std::to_string(i), PANEL[0], {}));
            reads.push_back(read_with(graph, "y" + std::to_string(i), PANEL[1], {},
                                      i < changed ? map<nid_t, vector<size_t>>{{6, {0}}}
                                                  : map<nid_t, vector<size_t>>{}));
        }
        return reads;
    };
    ReadConsensusOptions options;
    options.enabled = true;

    SECTION("twelve such reads reach the least gain, so the snarl is tested") {
        const Called called = call_graph(make_chain, PANEL, reads_with(12), options);
        REQUIRE(called.counts.tested == 1);
        REQUIRE(called.counts.candidate_strands == 1);
    }

    SECTION("two such reads do not reach it, so no snarl is tested") {
        const Called called = call_graph(make_chain, PANEL, reads_with(2), options);
        REQUIRE(called.counts.tested == 0);
    }
}

TEST_CASE("Run seeding uses two-pass run_min_gain then min_gain", "[read_consensus_step]") {
    bdsg::HashGraph graph;
    make_unique(graph);

    SECTION("effective_run_min_gain is floored at min_gain") {
        ReadConsensusOptions options;
        options.min_gain = 12.0;
        options.run_min_gain = 9.0;
        REQUIRE(options.effective_run_min_gain() == 12.0);
    }

    SECTION("primary run at run_min_gain is protected from a weaker flanking snarl") {
        // Twelve strand-1 reads have 10-bp insertions in snarls 1 and 2 (~47 nats each). Only two
        // of them also have a 6-bp insertion in snarl 3 (~7.8 nats, between 5.0 and 9.0).
        vector<Alignment> reads;
        for (size_t i = 0; i < 12; ++i) {
            reads.push_back(read_with(graph, "x" + std::to_string(i), THREE_PANEL[0], {}));
            map<nid_t, string> ins{{1, "TTGACCATGC"}, {4, "GGATCTTACA"}};
            if (i < 2) {
                ins[7] = "ACGTAC";
            }
            reads.push_back(read_with(graph, "y" + std::to_string(i), THREE_PANEL[1], ins));
        }

        ReadConsensusOptions protected_opts;
        protected_opts.enabled = true;
        protected_opts.min_gain = 5.0;
        protected_opts.run_min_gain = 9.0;
        const Called protected_call = call_graph(make_unique, THREE_PANEL, reads, protected_opts);
        REQUIRE(protected_call.committed.runs_merged == 1);
        REQUIRE(!record_of(protected_call.records, ">1>7").empty());
        REQUIRE(record_of(protected_call.records, ">1>10").empty());
        REQUIRE(protected_call.counts.tested == 1);

        ReadConsensusOptions single_pass;
        single_pass.enabled = true;
        single_pass.min_gain = 5.0;
        single_pass.run_min_gain = 5.0;
        const Called merged_all = call_graph(make_unique, THREE_PANEL, reads, single_pass);
        REQUIRE(!record_of(merged_all.records, ">1>10").empty());
        REQUIRE(merged_all.counts.tested == 0);
    }

    SECTION("pass 2 recovers runs among unclaimed snarls at min_gain") {
        vector<Alignment> reads;
        for (size_t i = 0; i < 12; ++i) {
            reads.push_back(read_with(graph, "x" + std::to_string(i), THREE_PANEL[0], {}));
            reads.push_back(read_with(graph, "y" + std::to_string(i), THREE_PANEL[1],
                                      {{1, "TTGACCATGC"}, {4, "GGATCTTACA"}}));
        }
        ReadConsensusOptions options;
        options.enabled = true;
        options.min_gain = 5.0;
        options.run_min_gain = 100.0;
        const Called called = call_graph(make_unique, THREE_PANEL, reads, options);
        REQUIRE(called.counts.tested == 0);
        require_first_two_merged(called, reads[0], reads[1]);
    }

    SECTION("pass 2 uses span_rank gaps when run_span_rank is higher") {
        // Two strand-1 reads carry a boundary gap inside node 4 (between snarls 1 and 2).
        // With min_mismap_prob = 0.02 (clamp ~= 3.91 nats), span_rank = ceil(5/3.91) = 2 sees the
        // gap while run_span_rank = ceil(9/3.91) = 3 does not; Pass 2 still merges snarls 1 and 2.
        const string novel = "TTGACCATGCGGATCTTACATTGACC";
        vector<Alignment> reads;
        for (size_t i = 0; i < 3; ++i) {
            reads.push_back(read_with(graph, "x" + std::to_string(i), THREE_PANEL[0], {}));
        }
        for (size_t i = 0; i < 2; ++i) {
            reads.push_back(read_with(graph, "y" + std::to_string(i), THREE_PANEL[1], {}, {},
                                      {{4, {9, novel}}}));
        }
        ReadConsensusOptions options;
        options.enabled = true;
        options.min_gain = 5.0;
        options.run_min_gain = 9.0;
        options.consensus.min_reads = 2;
        const Called called = call_graph(make_unique, THREE_PANEL, reads, options);
        REQUIRE(called.counts.tested == 0);
        REQUIRE(called.committed.runs_treated == 1);
        REQUIRE(called.committed.runs_merged == 1);
        REQUIRE(called.committed.sites_changed == 1);
        REQUIRE(record_of(called.records, ">1>4").empty());
        REQUIRE(record_of(called.records, ">4>7").empty());
        REQUIRE(!record_of(called.records, ">1>7").empty());
    }
}


namespace {

/// The bases a strand of the sample has after node 2's A, which no walk spells.
string inserted_bases() {
    std::mt19937 random(5);
    string bases;
    for (size_t i = 0; i < 200; ++i) {
        bases += "ACGT"[random() % 4];
    }
    return bases;
}

/// A stand-in hifiasm on PATH, a script that writes `contig` as a haplotype contig and as a
/// primary one. It is taken off PATH when the guard goes, however the test ends.
struct HifiasmOnPath {
    string directory = temp_file::create_directory();
    string path = getenv("PATH") != nullptr ? getenv("PATH") : "";

    explicit HifiasmOnPath(const string& contig) {
        {
            ofstream script(directory + "/hifiasm");
            script << "#!/bin/sh\nprintf 'S\\tctg1\\t%s\\n' '" << contig
                   << "' > asm.bp.hap1.p_ctg.gfa\ncp asm.bp.hap1.p_ctg.gfa asm.bp.p_ctg.gfa\n";
        }
        chmod((directory + "/hifiasm").c_str(), 0755);
        setenv("PATH", (directory + ":" + path).c_str(), 1);
    }
    HifiasmOnPath(const HifiasmOnPath&) = delete;
    HifiasmOnPath& operator=(const HifiasmOnPath&) = delete;
    ~HifiasmOnPath() {
        setenv("PATH", path.c_str(), 1);
        temp_file::remove(directory);
    }
};

/// Two flanks of 1,500 bases around a snarl 1-4 whose middle is node 2's A or node 3's T.
void make_long(bdsg::HashGraph& graph) {
    std::mt19937 random(23);
    string flanks[2];
    for (string& flank : flanks) {
        for (size_t i = 0; i < 1500; ++i) {
            flank += "ACGT"[random() % 4];
        }
    }
    graph.create_handle(flanks[0], 1);
    graph.create_handle("A", 2);
    graph.create_handle("T", 3);
    graph.create_handle(flanks[1], 4);
    for (const auto& [from, to] : vector<pair<nid_t, nid_t>>{{1, 2}, {1, 3}, {2, 4}, {3, 4}}) {
        graph.create_edge(graph.get_handle(from), graph.get_handle(to));
    }
}

/// Reads of `make_long`'s chain that each end in `inserted`, which follows node 2's A: half come
/// from the left flank, `flank0`, and half go on to the right one, `flank1`. None spans the snarl,
/// so read consensus cannot take it.
vector<Alignment> reads_ending_in(const string& flank0, const string& flank1,
                                  const string& inserted) {
    vector<Alignment> reads;
    for (size_t i = 0; i < 6; ++i) {
        for (const bool left : {true, false}) {
            Alignment aln;
            aln.set_name((left ? "l" : "r") + std::to_string(i));
            const size_t bases = 1300 + 20 * i;
            auto add_mapping = [&](nid_t id, size_t offset) {
                Mapping* mapping = aln.mutable_path()->add_mapping();
                mapping->mutable_position()->set_node_id(id);
                mapping->mutable_position()->set_offset((int64_t)offset);
                return mapping;
            };
            auto insert = [&](Mapping* mapping) {
                Edit* edit = mapping->add_edit();
                edit->set_to_length((int32_t)inserted.size());
                edit->set_sequence(inserted);
            };
            auto match = [&](Mapping* mapping, size_t length) {
                Edit* edit = mapping->add_edit();
                edit->set_from_length((int32_t)length);
                edit->set_to_length((int32_t)length);
            };
            if (left) {
                match(add_mapping(1, flank0.size() - bases), bases);
                Mapping* middle = add_mapping(2, 0);
                match(middle, 1);
                insert(middle);
                aln.set_sequence(flank0.substr(flank0.size() - bases) + "A" + inserted);
            } else {
                Mapping* middle = add_mapping(4, 0);
                insert(middle);
                match(middle, bases);
                aln.set_sequence(inserted + flank1.substr(0, bases));
            }
            aln.set_quality(string(aln.sequence().size(), (char)30));
            aln.set_mapping_quality(60);
            reads.push_back(aln);
        }
    }
    return reads;
}

/// An assembler, given in the options in place of hifiasm, that makes one contig: as the one
/// haplotype contig, or as the primary one of a strand's reads. It keeps the genome size its
/// latest run was given.
struct OneContigAssembler : ReadAssembler {
    string contig;
    mutable std::atomic<size_t> runs{0};
    mutable std::atomic<size_t> genome_size{0};
    optional<string> missing() const override {
        return std::nullopt;
    }
    Contigs assemble(const string&, const string&, int, bool haplotypes, size_t size,
                     const std::atomic<bool>*) const override {
        ++runs;
        genome_size = size;
        Contigs made;
        (haplotypes ? made.haplotypes[0] : made.primary).emplace_back("ctg1", contig);
        return made;
    }
};

}

TEST_CASE("A snarl the reads of a strand assemble to an insertion is filed with that allele",
          "[read_consensus_step][assembly_proposer]") {
    // hifiasm is a script on PATH that writes one contig, the flanks with the insertion, as a
    // haplotype contig and as a primary one. The strands' bases are alike, so the scaffolder
    // gives it to one of them.
    bdsg::HashGraph graph;
    make_long(graph);
    const string flank0 = graph.get_sequence(graph.get_handle(1));
    const string flank1 = graph.get_sequence(graph.get_handle(4));
    const string inserted = inserted_bases();
    const HifiasmOnPath hifiasm(flank0 + "A" + inserted + flank1);
    // Every read ends in the insertion, so none spans the snarl and read consensus cannot take
    // it.
    const vector<Alignment> reads = reads_ending_in(flank0, flank1, inserted);
    // The same assembly made by an assembler given in the options, in place of hifiasm.
    auto given = make_shared<OneContigAssembler>();
    given->contig = flank0 + "A" + inserted + flank1;
    ReadConsensusOptions options;
    for (const bool use_given : {false, true})
    for (const bool per_strand : {false, true}) {
        const Called called = call_graph(make_long, {{1, 2, 4}, {1, 3, 4}, {1, 2, 4}, {1, 3, 4}},
                                         reads, options, false, true, per_strand,
                                         use_given ? given : nullptr);
        CAPTURE(use_given, per_strand, called.report);
        REQUIRE(called.committed.assembled_filed == 1);
        const string record = record_of(called.records, ">1>4");
        REQUIRE(!record.empty());
        // The ALT is the insertion, written at its leftmost place.
        REQUIRE(field(record, 4).size() == field(record, 3).size() + inserted.size());
        REQUIRE((";" + field(record, 7) + ";").find(";AS;") != string::npos);
        // The site is in no phase set, so its strands' reads cannot be told apart, and per-strand
        // assembly falls back to assembling them together.
        REQUIRE((called.report.find("strands not separable, assembled together") != string::npos)
                == per_strand);
    }
    REQUIRE(given->runs > 0);
}

TEST_CASE("An assembly of both copies' reads is given a genome size from the sample's coverage",
          "[read_consensus_step][assembly_proposer]") {
    bdsg::HashGraph graph;
    make_long(graph);
    const string flank0 = graph.get_sequence(graph.get_handle(1));
    const string flank1 = graph.get_sequence(graph.get_handle(4));
    const string inserted = inserted_bases();
    const vector<Alignment> reads = reads_ending_in(flank0, flank1, inserted);
    // Every read is in the one assembly.
    size_t bases = 0;
    for (const Alignment& read : reads) {
        bases += read.sequence().size();
    }
    auto assembler = make_shared<OneContigAssembler>();
    assembler->contig = flank0 + "A" + inserted + flank1;
    // Call with a coverage of `coverage`, where a read depth is taken as the coverage from
    // `min_sites` sites or more, and return the genome size the assembler is given and the
    // proposer's report.
    auto call = [&](optional<double> coverage, size_t min_sites) {
        const size_t runs_before = assembler->runs;
        assembler->genome_size = std::numeric_limits<size_t>::max();
        const Called called = call_graph(
            make_long, {{1, 2, 4}, {1, 3, 4}, {1, 2, 4}, {1, 3, 4}}, reads, ReadConsensusOptions(),
            false, true, false, assembler, [coverage, min_sites](AssemblyOptions& assembly) {
                assembly.coverage = coverage;
                assembly.min_depth_sites = min_sites;
                assembly.report = true;
            });
        REQUIRE(assembler->runs > runs_before);
        return make_pair(assembler->genome_size.load(), called.report);
    };
    const size_t min_sites = AssemblyOptions().min_depth_sites;

    SECTION("a coverage of 0 gives none") {
        // From 1 site or more the call's read depth would give one, so none comes from the 0.
        REQUIRE(call(0.0, 1).first == 0);
    }
    SECTION("a given coverage gives the read bases over it") {
        REQUIRE(call(2.0, min_sites).first == assembly_genome_size(bases, 2.0, 2));
    }
    SECTION("with no coverage given, the read depth of the call's sites gives one where it is "
            "measured at enough sites and none where too few") {
        const auto [size, report] = call(std::nullopt, 1);
        CAPTURE(report);
        std::smatch median;
        REQUIRE(std::regex_search(report, median,
                                  std::regex("median read depth \\(DP\\) of \\d+ top-level sites? "
                                             "called at two copies is ([0-9.]+)x, taken as the "
                                             "base coverage")));
        REQUIRE(size == assembly_genome_size(bases, std::stod(median[1]), 2));
        // The chain has far fewer sites than the proposer's own floor.
        const auto [none, too_few] = call(std::nullopt, min_sites);
        CAPTURE(too_few);
        REQUIRE(none == 0);
        REQUIRE(too_few.find("it is taken as the base coverage only from "
                             + std::to_string(min_sites) + " sites or more")
                != string::npos);
    }
}

TEST_CASE("Two snarls the reads assemble to insertions are a unit proposed across its run",
          "[read_consensus_step][assembly_proposer]") {
    // Three snarls in a chain, 1-4, 4-7 and 7-10, each a choice of two single bases, with long
    // nodes between them. The sample has 200 bases after node 2's A and 200 after node 8's A.
    auto make_three = [](bdsg::HashGraph& graph) {
        std::mt19937 random(29);
        auto bases = [&](size_t length) {
            string seq;
            for (size_t i = 0; i < length; ++i) {
                seq += "ACGT"[random() % 4];
            }
            return seq;
        };
        const vector<string> sequences{bases(1500), "A", "T", bases(800), "C", "G", bases(800),
                                       "A", "T", bases(1500)};
        for (size_t i = 0; i < sequences.size(); ++i) {
            graph.create_handle(sequences[i], (nid_t)i + 1);
        }
        for (const auto& [from, to] : vector<pair<nid_t, nid_t>>{
                 {1, 2}, {1, 3}, {2, 4}, {3, 4}, {4, 5}, {4, 6}, {5, 7}, {6, 7}, {7, 8}, {7, 9},
                 {8, 10}, {9, 10}}) {
            graph.create_edge(graph.get_handle(from), graph.get_handle(to));
        }
    };
    bdsg::HashGraph graph;
    make_three(graph);
    auto node = [&](nid_t id) { return graph.get_sequence(graph.get_handle(id)); };
    const string first = inserted_bases();
    string second;
    {
        std::mt19937 random(7);
        for (size_t i = 0; i < 200; ++i) {
            second += "ACGT"[random() % 4];
        }
    }
    // Every read ends in an insertion, so none spans either outer snarl: some come from the left
    // flank, some go from the first insertion to the second, across the middle snarl, and some
    // go on from the second to the right flank.
    vector<Alignment> reads;
    for (size_t i = 0; i < 6; ++i) {
        const size_t bases = 1300 + 20 * i;
        Alignment left;
        Alignment middle;
        Alignment right;
        auto add_mapping = [](Alignment& aln, nid_t id, size_t offset) {
            Mapping* mapping = aln.mutable_path()->add_mapping();
            mapping->mutable_position()->set_node_id(id);
            mapping->mutable_position()->set_offset((int64_t)offset);
            return mapping;
        };
        auto insert = [](Mapping* mapping, const string& inserted) {
            Edit* edit = mapping->add_edit();
            edit->set_to_length((int32_t)inserted.size());
            edit->set_sequence(inserted);
        };
        auto match = [](Mapping* mapping, size_t length) {
            Edit* edit = mapping->add_edit();
            edit->set_from_length((int32_t)length);
            edit->set_to_length((int32_t)length);
        };
        left.set_name("l" + std::to_string(i));
        match(add_mapping(left, 1, node(1).size() - bases), bases);
        Mapping* into = add_mapping(left, 2, 0);
        match(into, 1);
        insert(into, first);
        left.set_sequence(node(1).substr(node(1).size() - bases) + "A" + first);
        middle.set_name("m" + std::to_string(i));
        Mapping* from = add_mapping(middle, 4, 0);
        insert(from, first);
        match(from, node(4).size());
        match(add_mapping(middle, 5, 0), 1);
        match(add_mapping(middle, 7, 0), node(7).size());
        Mapping* to = add_mapping(middle, 8, 0);
        match(to, 1);
        insert(to, second);
        middle.set_sequence(first + node(4) + "C" + node(7) + "A" + second);
        right.set_name("r" + std::to_string(i));
        Mapping* out = add_mapping(right, 10, 0);
        insert(out, second);
        match(out, bases);
        right.set_sequence(second + node(10).substr(0, bases));
        for (Alignment* aln : {&left, &middle, &right}) {
            aln->set_quality(string(aln->sequence().size(), (char)30));
            aln->set_mapping_quality(60);
            reads.push_back(*aln);
        }
    }
    ReadConsensusOptions options;
    auto call = [&](shared_ptr<const ReadAssembler> assembler = nullptr,
                    const function<void(AssemblyOptions&)>& set_assembly = nullptr) {
        return call_graph(make_three, {{1, 2, 4, 5, 7, 8, 10}, {1, 3, 4, 6, 7, 9, 10},
                                       {1, 2, 4, 5, 7, 8, 10}, {1, 3, 4, 6, 7, 9, 10}},
                          reads, options, false, true, false, assembler, set_assembly);
    };
    SECTION("The sample's read depth is measured at all its top-level snarls, not only those "
            "selected for assembly") {
        // The proposer selects the two snarls with an insertion, not the middle one. A read depth
        // taken from 3 sites or more gives a genome size only where the middle snarl counts too.
        auto assembler = make_shared<OneContigAssembler>();
        assembler->contig = node(1) + "A" + first + node(4) + "C" + node(7) + "A" + second
                            + node(10);
        for (const size_t min_sites : {3, 4}) {
            assembler->genome_size = std::numeric_limits<size_t>::max();
            const Called called = call(assembler, [min_sites](AssemblyOptions& assembly) {
                assembly.min_depth_sites = min_sites;
                assembly.report = true;
            });
            CAPTURE(min_sites, called.report);
            REQUIRE(called.report.find("median read depth (DP) of 3 top-level sites")
                    != string::npos);
            REQUIRE((assembler->genome_size > 0) == (min_sites == 3));
        }
    }
    SECTION("A contig across both insertions makes them one site with the snarl between them") {
        const HifiasmOnPath hifiasm(node(1) + "A" + first + node(4) + "C" + node(7) + "A" + second
                                    + node(10));
        const Called called = call();
        CAPTURE(called.report);
        REQUIRE(called.committed.assembled_filed == 1);
        REQUIRE(called.report.find("1 units of several snarls, 1 made one site across their run, "
                                   "holding 3 top-level snarls, 1 of them unselected snarls between selected ones")
                != string::npos);
        // The one site runs from the first snarl's start bound to the last one's end bound, and an
        // ALT has both insertions.
        const string record = record_of(called.records, ">1>10");
        REQUIRE(!record.empty());
        stringstream alts(field(record, 4));
        bool both = false;
        for (string alt; getline(alts, alt, ',');) {
            both = both || alt.size() == field(record, 3).size() + first.size() + second.size();
        }
        REQUIRE(both);
        REQUIRE((";" + field(record, 7) + ";").find(";AS;") != string::npos);
        for (const string id : {">1>4", ">4>7", ">7>10"}) {
            REQUIRE(record_of(called.records, id).empty());
        }
    }
    SECTION("A run that keeps no allele is proposed snarl by snarl, its strands counted once") {
        // The one contig spells the strands' called bases, so neither the run nor a snarl keeps
        // an allele.
        const HifiasmOnPath hifiasm(node(1) + "A" + node(4) + "C" + node(7) + "A" + node(10));
        const Called called = call();
        CAPTURE(called.report);
        REQUIRE(called.report.find("1 units of several snarls, 0 made one site across their run")
                != string::npos);
        REQUIRE(called.report.find("1 no allele kept, 0 not made") != string::npos);
        // Each strand of the two selected snarls is placed or refused once, and the run's strands
        // are not counted as well.
        std::smatch counts;
        REQUIRE(std::regex_search(
            called.report, counts,
            std::regex("(\\d+) selected, .* (\\d+) site strands placed, (\\d+) kept, \\d+ "
                       "dropped [^,]*, [^,]*, (\\d+) refused")));
        REQUIRE(counts[1] == "2");
        REQUIRE(std::stoul(counts[2]) + std::stoul(counts[4]) == 4);
        REQUIRE(counts[3] == "0");
        REQUIRE(called.committed.assembled_filed == 0);
        REQUIRE(record_of(called.records, ">1>10").empty());
    }
}

}
}
