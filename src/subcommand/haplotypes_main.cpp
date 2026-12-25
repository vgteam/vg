/** \file haplotypes_main.cpp
 *
 * Defines the "vg haplotypes" subcommand, which samples haplotypes by kmer counts in the reads.
 *
 * TODO: Tests for --linear-structure, --extra-fragments, and fragmented haplotypes.
 */

#include "subcommand.hpp"

#include "../hash_map.hpp"
#include "../recombinator.hpp"
#include "../utility.hpp"
#include "../algorithms/extract_subchain.hpp"

#include <cmath>
#include <fstream>
#include <functional>
#include <iostream>
#include <thread>
#include <unordered_map>
#include <unordered_set>
#include <vector>

#include <getopt.h>
#include <omp.h>

#include <gbwtgraph/index.h>

using namespace vg;

//----------------------------------------------------------------------------

// Default values for command line parameters.

namespace haplotypes_defaults {

constexpr size_t DEFAULT_MAX_THREADS = 16;

size_t threads() {
    size_t threads = omp_get_max_threads();
    threads = std::max(threads, size_t(1));
    return std::min(threads, DEFAULT_MAX_THREADS);
}

constexpr size_t k() {
    return Haplotypes::Header::DEFAULT_K;
}

constexpr size_t w() {
    return gbwtgraph::Key64::WINDOW_LENGTH;
}

constexpr size_t subchain_length() {
    return Haplotypes::SUBCHAIN_LENGTH;
}

constexpr size_t n() {
    return Recombinator::NUM_HAPLOTYPES;
}

constexpr size_t candidates() {
    return Recombinator::NUM_CANDIDATES;
}

constexpr size_t coverage() {
    return Recombinator::COVERAGE;
}

constexpr double discount() {
    return Recombinator::PRESENT_DISCOUNT;
}

constexpr double adjustment() {
    return Recombinator::HET_ADJUSTMENT;
}

constexpr double absent() {
    return Recombinator::ABSENT_SCORE;
}

constexpr double badness() {
    return Recombinator::BADNESS_THRESHOLD;
}

constexpr size_t min_gref_len() {
    return Recombinator::MIN_GREF_LENGTH;
}

}; // namespace haplotypes_defaults

//----------------------------------------------------------------------------

struct HaplotypesConfig {
    enum OperatingMode {
        mode_invalid,
        mode_sample_graph,
        mode_preprocess,
        mode_sample_haplotypes,
        mode_statistics,
        mode_density,
    };

    // Logger to use when reporting errors/progress
    Logger logger = Logger("vg haplotypes");

    OperatingMode mode = mode_invalid;
    Haplotypes::Verbosity verbosity = Haplotypes::verbosity_silent;

    // File names.
    std::string graph_name;
    std::string gbz_output, haplotype_output;
    std::string distance_name, r_index_name;
    std::string haplotype_input, kmer_input;
    std::string tree_pieces_input;
    std::string tree_pieces_output;

    // Computational parameters.
    size_t k = haplotypes_defaults::k(), w = haplotypes_defaults::w();
    HaplotypePartitioner::Parameters partitioner_parameters;
    Recombinator::Parameters recombinator_parameters;
    gbwtgraph::sample_name_set reference_samples; // Overrides those specified in the graph.
    std::vector<std::string> high_coverage_contigs; // Contig/path names to sample as high-coverage.
    std::vector<std::string> half_coverage_contigs; // Contig/path names to sample as half-coverage.
    std::vector<std::string> excluded_contigs; // Contig/path names to exclude from personalization.
    std::vector<std::string> wrap_contigs; // Contig/path names whose origin fragment to double (circular wrap).

    // For subchain statistics.
    std::string ref_sample;

    // Other parameters.
    size_t threads = haplotypes_defaults::threads();
    bool validate = false;
    bool model_preset = false; // The model preset needs an index with subchain kmers.

    HaplotypesConfig(int argc, char** argv, size_t max_threads);
};

void preprocess_graph(const gbwtgraph::GBZ& gbz, Haplotypes& haplotypes, HaplotypesConfig& config);

void set_reference_samples(gbwtgraph::GBZ& gbz, const HaplotypesConfig& config);

void sample_haplotypes(const gbwtgraph::GBZ& gbz, const Haplotypes& haplotypes, const HaplotypesConfig& config);

void subchain_statistics(const gbwtgraph::GBZ& gbz, const Haplotypes& haplotypes, const HaplotypesConfig& config);

void density_statistics(const gbwtgraph::GBZ& gbz, const Haplotypes& haplotypes, const HaplotypesConfig& config);

//----------------------------------------------------------------------------

int main_haplotypes(int argc, char** argv) {
    double start = gbwt::readTimer();
    gbwt::Verbosity::set(gbwt::Verbosity::SILENT);
    size_t max_threads = omp_get_max_threads();
    omp_set_num_threads(haplotypes_defaults::threads());

    // Parse the arguments.
    HaplotypesConfig config(argc, argv, max_threads);

    // Load the graph. Haplotype information from a file loads on another thread at
    // the same time.
    gbwtgraph::GBZ gbz;
    Haplotypes haplotypes;
    bool preprocess = (config.mode == HaplotypesConfig::mode_sample_graph || config.mode == HaplotypesConfig::mode_preprocess);
    std::thread haplotype_loader;
    std::string haplotype_error;
    if (!preprocess) {
        if (config.verbosity >= Haplotypes::verbosity_basic) {
            config.logger.info() << "Loading haplotype information from "
                                 << config.haplotype_input << std::endl;
        }
        haplotype_loader = std::thread([&haplotypes, &haplotype_error, &config]() {
            try {
                sdsl::simple_sds::load_from(haplotypes, config.haplotype_input);
            } catch (const std::runtime_error& e) {
                haplotype_error = e.what();
            }
        });
    }
    load_gbz(gbz, config.graph_name, config.verbosity >= Haplotypes::verbosity_basic);

    // Generate haplotype information, or wait for it to load.
    if (preprocess) {
        preprocess_graph(gbz, haplotypes, config);
    } else {
        haplotype_loader.join();
        if (!haplotype_error.empty()) {
            config.logger.error() << "cannot load haplotype information from " << config.haplotype_input
                                  << ": " << haplotype_error << std::endl;
        }
        require_compatible_graphs(gbz, "GBZ", haplotypes, "Haplotype Information");
    }
    bool sampling = (config.mode == HaplotypesConfig::mode_sample_graph || config.mode == HaplotypesConfig::mode_sample_haplotypes);
    if (sampling && config.model_preset && !haplotypes.has_copies()) {
        config.logger.error() << "the model preset needs haplotype information built with --subchain-kmers" << std::endl;
    }

    // Save haplotype information if necessary.
    if (!config.haplotype_output.empty()) {
        if (config.verbosity >= Haplotypes::verbosity_basic) {
            config.logger.info() << "Writing haplotype information to " << config.haplotype_output << std::endl;
        }
        haplotypes.serialize_to(config.haplotype_output);
    }

    // Sample the haplotypes.
    if (sampling) {
        // Update reference samples if necessary.
        if (!config.reference_samples.empty()) {
            set_reference_samples(gbz, config);
        }
        sample_haplotypes(gbz, haplotypes, config);
    }

    // Output statistics on subchain lengths and kmer counts.
    if (config.mode == HaplotypesConfig::mode_statistics) {
        subchain_statistics(gbz, haplotypes, config);
    }

    // Output statistics on kmer presence matrix density.
    if (config.mode == HaplotypesConfig::mode_density) {
        density_statistics(gbz, haplotypes, config);
    }

    if (config.verbosity >= Haplotypes::verbosity_basic) {
        double seconds = gbwt::readTimer() - start;
        double gib = gbwt::inGigabytes(gbwt::memoryUsage());
        config.logger.info() << "Used " << seconds << " seconds, " << gib << " GiB" << std::endl;
    }
    return 0;
}

static vg::subcommand::Subcommand vg_haplotypes("haplotypes", "haplotype sampling based on kmer counts", vg::subcommand::TOOLKIT, main_haplotypes);

//----------------------------------------------------------------------------

void help_haplotypes(char** argv, bool developer_options) {
    std::string usage = "    " + std::string(argv[0]) + " " + std::string(argv[1]) + " [options] ";
    std::cerr << "usage:" << std::endl;
    std::cerr << usage << "-k kmers.kff -g output.gbz graph.gbz" << std::endl;
    std::cerr << usage << "-H output.hapl graph.gbz" << std::endl;
    std::cerr << usage << "-i graph.hapl -k kmers.kff -g output.gbz graph.gbz" << std::endl;
    if (developer_options) {
        std::cerr << usage << "-i graph.hapl --statistics ref_sample graph.gbz > output.tsv" << std::endl;
        std::cerr << usage << "-i graph.hapl --density graph.gbz > output.txt" << std::endl;
    }
    std::cerr << std::endl;

    std::cerr << "Haplotype sampling based on kmer counts." << std::endl;
    std::cerr << std::endl;
    std::cerr << "Output files:" << std::endl;
    std::cerr << "  -g, --gbz-output FILE        write the output GBZ to file (requires -k);" << std::endl;
    std::cerr << "                               GBWT tag reference_only lists path:start-end" << std::endl;
    std::cerr << "                               intervals of included reference paths where" << std::endl;
    std::cerr << "                               the sampled graph carries only reference" << std::endl;
    std::cerr << "                               sequence and no unbanned panel haplotype has" << std::endl;
    std::cerr << "                               that sequence across the interval" << std::endl;
    std::cerr << "  -H, --haplotype-output FILE  write haplotype information to file" << std::endl;
    std::cerr << std::endl;
    std::cerr << "Input files:" << std::endl;
    std::cerr << "  -d, --distance-index FILE    use this distance index [<basename>.dist]" << std::endl;
    std::cerr << "  -r, --r-index FILE           use this r-index [<basename>.ri]" << std::endl;
    std::cerr << "  -i, --haplotype-input FILE   use this .hapl file (default: generate)" << std::endl;
    std::cerr << "  -k, --kmer-input FILE        use kmer counts from this KFF file" << std::endl;
    std::cerr << std::endl;
    std::cerr << "Options for generating haplotype information:" << std::endl;
    std::cerr << "      --kmer-length N          kmer length for building minimizer index"
                                             << "[" << haplotypes_defaults::k() << "]" << std::endl;
    std::cerr << "      --window-length N        window length for building minimizer index "
                                             << "[" << haplotypes_defaults::w() << "]" << std::endl;
    std::cerr << "      --subchain-length N      target length (in bp) for subchains "
                                             << "[" << haplotypes_defaults::subchain_length() << "]" << std::endl;
    std::cerr << "      --linear-structure       extend subchains to avoid haplotypes" << std::endl;
    std::cerr << "                               visiting them multiple times" << std::endl;
    std::cerr << "      --subchain-kmers         use minimizers that occur only in the subchain," << std::endl;
    std::cerr << "                               and store their copies in each haplotype" << std::endl;
    std::cerr << std::endl;
    std::cerr << "Options for giant snarls (experimental):" << std::endl;
    std::cerr << "      --tree-output FILE       when generating haplotype information, also" << std::endl;
    std::cerr << "                               cut the chains in each giant snarl into tree" << std::endl;
    std::cerr << "                               pieces of about --subchain-length bp and write" << std::endl;
    std::cerr << "                               them to FILE" << std::endl;
    std::cerr << "      --giant-snarl-length N   a top-level snarl is giant if its minimum" << std::endl;
    std::cerr << "                               distance or haplotype span is at least N bp" << std::endl;
    std::cerr << "                               [" << HaplotypePartitioner::GIANT_SNARL_LENGTH << "]" << std::endl;
    std::cerr << "      --tree-pieces FILE       sample giant snarls with the tree pieces in" << std::endl;
    std::cerr << "                               FILE (from --tree-output with the same .hapl):" << std::endl;
    std::cerr << "                               choose scaffold haplotypes for each giant snarl," << std::endl;
    std::cerr << "                               then resample every piece a scaffold crosses" << std::endl;
    std::cerr << "                               (not with --diploid-sampling)" << std::endl;
    std::cerr << "      --sv-penalty F           in every subchain, replace the new-bp limit" << std::endl;
    std::cerr << "                               and its escape with a penalty of F per bp of" << std::endl;
    std::cerr << "                               new structural sequence, scaled by the share" << std::endl;
    std::cerr << "                               of the haplotype's new kmers the reads lack" << std::endl;
    std::cerr << "                               (0: off) [" << Recombinator::TREE_SV_PENALTY << " with --tree-pieces, else 0]" << std::endl;
    std::cerr << std::endl;
    std::cerr << "Options for sampling haplotypes:" << std::endl;
    std::cerr << "      --preset STR             preset X (use as the first sampling option)" << std::endl;
    std::cerr << "                               " << Recombinator::Parameters::preset_list(", ") << std::endl;
    std::cerr << "      --coverage N             kmer coverage in KFF file (default: estimate)" << std::endl;
    std::cerr << "      --num-haplotypes N       generate N haplotypes [" << haplotypes_defaults::n() << "]" << std::endl;
    std::cerr << "                               with --diploid-sampling, use N candidates "
                                             << "[" << haplotypes_defaults::candidates() << "]" << std::endl;
    std::cerr << "      --present-discount F     discount scores for present kmers by factor F" << std::endl;
    std::cerr << "                               [" << haplotypes_defaults::discount() << "]" << std::endl;
    std::cerr << "      --het-adjustment F       adjust scores for heterozygous kmers by F "
                                             << "[" << haplotypes_defaults::adjustment() << "]" << std::endl;
    std::cerr << "      --absent-score F         score absent kmers -F/+F "
                                             << "[" << haplotypes_defaults::absent()  << "]" << std::endl;
    std::cerr << "      --ignore-homopolymers N  ignore homopolymers of length N or more " << std::endl;
    std::cerr << "      --continuity-bonus F     add F to the score of a panel haplotype that a" << std::endl;
    std::cerr << "                               generated haplotype took in the previous" << std::endl;
    std::cerr << "                               subchain [0]" << std::endl;
    std::cerr << "      --max-new-bp N           after the first haplotype in a subchain, take a" << std::endl;
    std::cerr << "                               haplotype only if its nodes not visited by the" << std::endl;
    std::cerr << "                               haplotypes already taken have at most N bp" << std::endl;
    std::cerr << "                               [no limit]" << std::endl;
    std::cerr << "      --bp-escape F            also take a haplotype over --max-new-bp if it" << std::endl;
    std::cerr << "                               adds a kmer from the reads per F bp of new nodes" << std::endl;
    std::cerr << "                               (0: never) [0]" << std::endl;
    std::cerr << "      --max-n-bp N             take a haplotype only if its nodes in the" << std::endl;
    std::cerr << "                               subchain have at most N unknown (N) bases" << std::endl;
    std::cerr << "                               [no limit]" << std::endl;
    std::cerr << "      --similar-threading      when a generated haplotype cannot continue with" << std::endl;
    std::cerr << "                               its panel haplotype, give it the unused" << std::endl;
    std::cerr << "                               selection with the most similar kmers" << std::endl;
    std::cerr << "      --model-pair             take the first two haplotypes in each subchain" << std::endl;
    std::cerr << "                               from a kmer count model and a hidden Markov" << std::endl;
    std::cerr << "                               model over pairs of haplotypes" << std::endl;
    std::cerr << "      --haploid-scoring        use a scoring model without heterozygous kmers" << std::endl;
    std::cerr << "      --diploid-sampling       choose the best pair from the sampled haplotypes" << std::endl;
    std::cerr << "      --extra-fragments        select all candidates in bad subchains" << std::endl;
    std::cerr << "                               in --diploid-sampling" << std::endl;
    std::cerr << "      --badness F              threshold for badness of a subchain "
                                             << "[" << haplotypes_defaults::badness() << "]" << std::endl;
    std::cerr << "      --include-reference      include named and reference paths in the output" << std::endl;
    std::cerr << "      --set-reference NAME     use sample X as a reference sample (may repeat)" << std::endl;
    std::cerr << "      --min-gref-len N         minimum length of a clipped gref fragment "
                                             << "[" << haplotypes_defaults::min_gref_len() << "]" << std::endl;
    std::cerr << "      --ban-sample NAME        don't use NAME haplotypes, no matter the score" << std::endl;
    std::cerr << "      --high-cov-contig NAME   sample contig/path NAME with the high-coverage" << std::endl;
    std::cerr << "                               model: frequent kmers are the signal, no diploid" << std::endl;
    std::cerr << "                               sampling (may repeat)" << std::endl;
    std::cerr << "      --high-cov-num-haps N    number of haplotypes for high-coverage contigs "
                                             << "[" << haplotypes_defaults::n() << "]" << std::endl;
    std::cerr << "      --half-cov-contig NAME   sample contig/path NAME with the half-coverage" << std::endl;
    std::cerr << "                               model: for heterogametic allosomes, no diploid" << std::endl;
    std::cerr << "                               sampling (may repeat)" << std::endl;
    std::cerr << "      --half-cov-num-haps N    number of haplotypes for half-coverage contigs" << std::endl;
    std::cerr << "                               [2]" << std::endl;
    std::cerr << "      --exclude-contig NAME    copy the chain for contig/path NAME through" << std::endl;
    std::cerr << "                               verbatim instead of personalizing it (may repeat)" << std::endl;
    std::cerr << "      --wrap NAME              double the origin fragment of each haplotype on" << std::endl;
    std::cerr << "                               contig/path NAME so its end wraps onto its start" << std::endl;
    std::cerr << "                               (for circular contigs such as chrM; may repeat)" << std::endl;
    std::cerr << std::endl;
    std::cerr << "Other options:" << std::endl;
    std::cerr << "  -v, --verbosity N            verbosity level [0]" << std::endl;
    std::cerr << "                               {0 = silent, 1 = basic, 2 = detailed, 3 = debug}" << std::endl;
    std::cerr << "  -t, --threads N              approximate number of threads "
                                             << "[" << haplotypes_defaults::threads() << " on this system]" << std::endl;
    std::cerr << "  -h, --help                   print this help message to stderr and exit" << std::endl;
    std::cerr << std::endl;
    if (developer_options) {
        std::cerr << "Developer options:" << std::endl;
        std::cerr << "      --validate               validate the generated information (may be slow)" << std::endl;
        std::cerr << "      --statistics NAME        output subchain statistics over reference sample" << std::endl;
        std::cerr << "      --density                output statistics on kmer presence matrix density" << std::endl;
        std::cerr << std::endl;
    }
}

//----------------------------------------------------------------------------

HaplotypesConfig::HaplotypesConfig(int argc, char** argv, size_t max_threads) {
    constexpr int OPT_KMER_LENGTH = 1200;
    constexpr int OPT_WINDOW_LENGTH = 1201;
    constexpr int OPT_SUBCHAIN_LENGTH = 1202;
    constexpr int OPT_LINEAR_STRUCTURE = 1203;
    constexpr int OPT_SUBCHAIN_KMERS = 1204;
    constexpr int OPT_TREE_OUTPUT = 1205;
    constexpr int OPT_GIANT_SNARL_LENGTH = 1206;
    constexpr int OPT_PRESET = 1300;
    constexpr int OPT_COVERAGE = 1301;
    constexpr int OPT_NUM_HAPLOTYPES = 1302;
    constexpr int OPT_PRESENT_DISCOUNT = 1303;
    constexpr int OPT_HET_ADJUSTMENT = 1304;
    constexpr int OPT_ABSENT_SCORE = 1305;
    constexpr int OPT_IGNORE_HOMOPOLYMERS = 1306;
    constexpr int OPT_HAPLOID_SCORING = 1307;
    constexpr int OPT_DIPLOID_SAMPLING = 1308;
    constexpr int OPT_EXTRA_FRAGMENTS = 1309;
    constexpr int OPT_BADNESS = 1310;
    constexpr int OPT_INCLUDE_REFERENCE = 1311;
    constexpr int OPT_SET_REFERENCE = 1312;
    constexpr int OPT_BAN_SAMPLE = 1313;
    constexpr int OPT_HIGH_COVERAGE_CONTIG = 1314;
    constexpr int OPT_HIGH_COVERAGE_NUM_HAPLOTYPES = 1315;
    constexpr int OPT_HALF_COVERAGE_CONTIG = 1316;
    constexpr int OPT_HALF_COVERAGE_NUM_HAPLOTYPES = 1317;
    constexpr int OPT_EXCLUDE_CONTIG = 1318;
    constexpr int OPT_WRAP = 1319;
    constexpr int OPT_MIN_GREF_LEN = 1320;
    constexpr int OPT_CONTINUITY_BONUS = 1321;
    constexpr int OPT_MAX_NEW_BP = 1322;
    constexpr int OPT_BP_ESCAPE = 1323;
    constexpr int OPT_MAX_N_BP = 1324;
    constexpr int OPT_SIMILAR_THREADING = 1325;
    constexpr int OPT_MODEL_PAIR = 1326;
    constexpr int OPT_TREE_PIECES = 1327;
    constexpr int OPT_SV_PENALTY = 1328;
    constexpr int OPT_VALIDATE = 1400;
    constexpr int OPT_STATISTICS = 1500;
    constexpr int OPT_DENSITY = 1600;

    static struct option long_options[] =
    {
        { "gbz-output", required_argument, 0, 'g' },
        { "haplotype-output", required_argument, 0, 'H' },
        { "distance-index", required_argument, 0, 'd' },
        { "r-index", required_argument, 0, 'r' },
        { "haplotype-input", required_argument, 0, 'i' },
        { "kmer-input", required_argument, 0, 'k' },
        { "kmer-length", required_argument, 0, OPT_KMER_LENGTH },
        { "window-length", required_argument, 0, OPT_WINDOW_LENGTH },
        { "subchain-length", required_argument, 0, OPT_SUBCHAIN_LENGTH },
        { "linear-structure", no_argument, 0, OPT_LINEAR_STRUCTURE },
        { "subchain-kmers", no_argument, 0, OPT_SUBCHAIN_KMERS },
        { "tree-output", required_argument, 0, OPT_TREE_OUTPUT },
        { "giant-snarl-length", required_argument, 0, OPT_GIANT_SNARL_LENGTH },
        { "preset", required_argument, 0, OPT_PRESET },
        { "coverage", required_argument, 0, OPT_COVERAGE },
        { "num-haplotypes", required_argument, 0, OPT_NUM_HAPLOTYPES },
        { "present-discount", required_argument, 0, OPT_PRESENT_DISCOUNT },
        { "het-adjustment", required_argument, 0, OPT_HET_ADJUSTMENT },
        { "absent-score", required_argument, 0, OPT_ABSENT_SCORE },
        { "ignore-homopolymers", required_argument, 0, OPT_IGNORE_HOMOPOLYMERS },
        { "continuity-bonus", required_argument, 0, OPT_CONTINUITY_BONUS },
        { "max-new-bp", required_argument, 0, OPT_MAX_NEW_BP },
        { "bp-escape", required_argument, 0, OPT_BP_ESCAPE },
        { "max-n-bp", required_argument, 0, OPT_MAX_N_BP },
        { "similar-threading", no_argument, 0, OPT_SIMILAR_THREADING },
        { "model-pair", no_argument, 0, OPT_MODEL_PAIR },
        { "tree-pieces", required_argument, 0, OPT_TREE_PIECES },
        { "sv-penalty", required_argument, 0, OPT_SV_PENALTY },
        { "haploid-scoring", no_argument, 0, OPT_HAPLOID_SCORING },
        { "diploid-sampling", no_argument, 0, OPT_DIPLOID_SAMPLING },
        { "extra-fragments", no_argument, 0, OPT_EXTRA_FRAGMENTS },
        { "badness", required_argument, 0, OPT_BADNESS },
        { "include-reference", no_argument, 0, OPT_INCLUDE_REFERENCE },
        { "set-reference", required_argument, 0, OPT_SET_REFERENCE },
        { "min-gref-len", required_argument, 0, OPT_MIN_GREF_LEN },
        { "ban-sample", required_argument, 0, OPT_BAN_SAMPLE },
        { "high-cov-contig", required_argument, 0, OPT_HIGH_COVERAGE_CONTIG },
        { "high-cov-num-haps", required_argument, 0, OPT_HIGH_COVERAGE_NUM_HAPLOTYPES },
        { "half-cov-contig", required_argument, 0, OPT_HALF_COVERAGE_CONTIG },
        { "half-cov-num-haps", required_argument, 0, OPT_HALF_COVERAGE_NUM_HAPLOTYPES },
        { "exclude-contig", required_argument, 0, OPT_EXCLUDE_CONTIG },
        { "wrap", required_argument, 0, OPT_WRAP },
        { "verbosity", required_argument, 0, 'v' },
        { "threads", required_argument, 0, 't' },
        { "validate", no_argument, 0,  OPT_VALIDATE },
        { "statistics", required_argument, 0, OPT_STATISTICS },
        { "density", no_argument, 0, OPT_DENSITY },
        { "help", no_argument, 0, 'h' },
        { 0, 0, 0, 0 }
    };

    // Process the arguments.
    int c;
    optind = 2; // force optind past command positional argument
    bool num_haplotypes_set = false;
    bool sv_penalty_set = false;
    while (true) {
        int option_index = 0;
        c = getopt_long(argc, argv, "g:H:d:r:i:k:v:t:h?", long_options, &option_index);
        if (c == -1) { break; } // End of options.

        switch (c)
        {
        case 'g':
            this->gbz_output = ensure_writable(logger, optarg);
            break;
        case 'H':
            this->haplotype_output = ensure_writable(logger, optarg);
            break;

        case 'd':
            this->distance_name = require_exists(logger, optarg);
            break;
        case 'r':
            this->r_index_name = require_exists(logger, optarg);
            break;
        case 'i':
            this->haplotype_input = require_exists(logger, optarg);
            break;
        case 'k':
            this->kmer_input = require_exists(logger, optarg);
            break;

        case OPT_KMER_LENGTH:
            this->k = parse<size_t>(optarg);
            if (this->k == 0 || this->k > gbwtgraph::Key64::KMER_MAX_LENGTH) {
                this->logger.error() << "kmer length must be between 1 and " 
                                     << gbwtgraph::Key64::KMER_MAX_LENGTH << std::endl;
            }
            break;
        case OPT_WINDOW_LENGTH:
            this->w = parse<size_t>(optarg);
            if (this->w == 0) {
                this->logger.error() << "window length cannot be 0" << std::endl;
            }
            break;
        case OPT_SUBCHAIN_LENGTH:
            this->partitioner_parameters.subchain_length = parse<size_t>(optarg);
            if (this->partitioner_parameters.subchain_length == 0) {
                this->logger.error() << "subchain length cannot be 0" << std::endl;
            }
            break;
        case OPT_LINEAR_STRUCTURE:
            this->partitioner_parameters.linear_structure = true;
            break;
        case OPT_SUBCHAIN_KMERS:
            this->partitioner_parameters.subchain_kmers = true;
            break;
        case OPT_TREE_OUTPUT:
            this->tree_pieces_output = ensure_writable(logger, optarg);
            break;
        case OPT_GIANT_SNARL_LENGTH:
            this->partitioner_parameters.giant_snarl_length = parse<size_t>(optarg);
            if (this->partitioner_parameters.giant_snarl_length == 0) {
                this->logger.error() << "giant snarl length cannot be 0" << std::endl;
            }
            break;

        case OPT_PRESET:
            {
                auto preset = Recombinator::Parameters::parse_preset(optarg);
                if (preset) {
                    this->recombinator_parameters = Recombinator::Parameters(*preset);
                    this->model_preset = (*preset == Recombinator::Parameters::preset_model);
                    num_haplotypes_set = true;
                } else {
                    this->logger.error() << "unknown preset: " << optarg << std::endl;
                }
            }
            break;
        case OPT_COVERAGE:
            this->recombinator_parameters.coverage = parse<size_t>(optarg);
            break;
        case OPT_NUM_HAPLOTYPES:
            this->recombinator_parameters.num_haplotypes = parse<size_t>(optarg);
            num_haplotypes_set = true;
            if (this->recombinator_parameters.num_haplotypes == 0) {
                this->logger.error() << "number of haplotypes cannot be 0" << std::endl;
            }
            break;
        case OPT_PRESENT_DISCOUNT:
            this->recombinator_parameters.present_discount = parse<double>(optarg);
            if (this->recombinator_parameters.present_discount < 0.0 || this->recombinator_parameters.present_discount > 1.0) {
                this->logger.error() << "present discount must be between 0.0 and 1.0" << std::endl;
            }
            break;
        case OPT_HET_ADJUSTMENT:
            this->recombinator_parameters.het_adjustment = parse<double>(optarg);
            if (this->recombinator_parameters.het_adjustment < 0.0) {
                this->logger.error() << "het adjustment must be non-negative" << std::endl;
            }
            break;
        case OPT_ABSENT_SCORE:
            this->recombinator_parameters.absent_score = parse<double>(optarg);
            if (this->recombinator_parameters.absent_score < 0.0) {
                this->logger.error() << "absent score must be non-negative" << std::endl;
            }
            break;
        case OPT_IGNORE_HOMOPOLYMERS:
            this->recombinator_parameters.ignore_homopolymers = parse<size_t>(optarg);
            if (this->recombinator_parameters.ignore_homopolymers <= 1) {
                this->logger.error() << "ignore homopolymers must be greater than 1" << std::endl;
            }
            break;
        case OPT_CONTINUITY_BONUS:
            this->recombinator_parameters.continuity_bonus = parse<double>(optarg);
            if (this->recombinator_parameters.continuity_bonus < 0.0) {
                this->logger.error() << "continuity bonus must be non-negative" << std::endl;
            }
            break;
        case OPT_MAX_NEW_BP:
            this->recombinator_parameters.max_new_bp = parse<size_t>(optarg);
            break;
        case OPT_BP_ESCAPE:
            this->recombinator_parameters.bp_escape = parse<double>(optarg);
            if (this->recombinator_parameters.bp_escape < 0.0) {
                this->logger.error() << "bp escape must be non-negative" << std::endl;
            }
            break;
        case OPT_MAX_N_BP:
            this->recombinator_parameters.max_n_bp = parse<size_t>(optarg);
            break;
        case OPT_SIMILAR_THREADING:
            this->recombinator_parameters.similar_threading = true;
            break;
        case OPT_MODEL_PAIR:
            this->recombinator_parameters.model_pair = true;
            break;
        case OPT_TREE_PIECES:
            this->tree_pieces_input = require_exists(logger, optarg);
            break;
        case OPT_SV_PENALTY:
            this->recombinator_parameters.sv_penalty = parse<double>(optarg);
            if (!(this->recombinator_parameters.sv_penalty >= 0.0)) {
                this->logger.error() << "structural penalty must be non-negative" << std::endl;
            }
            sv_penalty_set = true;
            break;
        case OPT_HAPLOID_SCORING:
            this->recombinator_parameters.haploid_scoring = true;
            break;
        case OPT_DIPLOID_SAMPLING:
            this->recombinator_parameters.diploid_sampling = true;
            break;
        case OPT_EXTRA_FRAGMENTS:
            this->recombinator_parameters.extra_fragments = true;
            break;
        case OPT_BADNESS:
            this->recombinator_parameters.badness_threshold = parse<double>(optarg);
            if (this->recombinator_parameters.badness_threshold <= 0.0) {
                this->logger.error() << "badness threshold must be positive" << std::endl;
            }
            break;
        case OPT_INCLUDE_REFERENCE:
            this->recombinator_parameters.include_reference = true;
            break;
        case OPT_SET_REFERENCE:
            this->reference_samples.insert(optarg);
            break;
        case OPT_MIN_GREF_LEN:
            this->recombinator_parameters.min_gref_length = parse<size_t>(optarg);
            break;
        case OPT_BAN_SAMPLE:
            this->recombinator_parameters.banned_samples.insert(optarg);
            break;
        case OPT_HIGH_COVERAGE_CONTIG:
            this->high_coverage_contigs.push_back(optarg);
            break;
        case OPT_HIGH_COVERAGE_NUM_HAPLOTYPES:
            this->recombinator_parameters.high_coverage_num_haplotypes = parse<size_t>(optarg);
            if (this->recombinator_parameters.high_coverage_num_haplotypes == 0) {
                this->logger.error() << "number of high-coverage haplotypes cannot be 0" << std::endl;
            }
            break;
        case OPT_HALF_COVERAGE_CONTIG:
            this->half_coverage_contigs.push_back(optarg);
            break;
        case OPT_HALF_COVERAGE_NUM_HAPLOTYPES:
            this->recombinator_parameters.half_coverage_num_haplotypes = parse<size_t>(optarg);
            if (this->recombinator_parameters.half_coverage_num_haplotypes == 0) {
                this->logger.error() << "number of half-coverage haplotypes cannot be 0" << std::endl;
            }
            break;
        case OPT_EXCLUDE_CONTIG:
            this->excluded_contigs.push_back(optarg);
            break;
        case OPT_WRAP:
            this->wrap_contigs.push_back(optarg);
            break;

        case 'v':
            {
                size_t level = parse<size_t>(optarg);
                if (level > Haplotypes::verbosity_debug) {
                    this->logger.error() << "invalid verbosity level: " << level << std::endl;
                }
                this->verbosity = static_cast<HaplotypePartitioner::Verbosity>(level);
            }
            break;
        case 't':
            this->threads = set_thread_count(logger, optarg, static_cast<int>(max_threads));
            break;

        case OPT_VALIDATE:
            this->validate = true;
            break;
        case OPT_STATISTICS:
            this->mode = mode_statistics;
            this->ref_sample = optarg;
            break;
        case OPT_DENSITY:
            this->mode = mode_density;
            break;

        case 'h':
        case '?':
            help_haplotypes(argv, true);
            std::exit(EXIT_FAILURE);
        default:
            std::abort();
        }
    }

    // Determine input graph.
    if (optind + 1 != argc) {
        help_haplotypes(argv, false);
        std::exit(EXIT_FAILURE);
    }
    this->graph_name = argv[optind];

    // Validate the parameters according to the operating mode.
    if (this->mode == mode_invalid) {
        if (this->haplotype_input.empty() && !this->kmer_input.empty() && !this->gbz_output.empty()) {
            this->mode = mode_sample_graph;
        } else if (this->haplotype_input.empty() && !this->haplotype_output.empty()) {
            this->mode = mode_preprocess;
        } else if (!this->haplotype_input.empty() && !this->kmer_input.empty() && !this->gbz_output.empty()) {
            this->mode = mode_sample_haplotypes;
        } else {
            help_haplotypes(argv, false);
            std::exit(EXIT_FAILURE);
        }
    } else if (this->mode == mode_statistics || this->mode == mode_density) {
        if (this->haplotype_input.empty()) {
            help_haplotypes(argv, true);
            std::exit(EXIT_FAILURE);
        }
    }

    // Tree pieces are written while generating haplotype information and used while
    // sampling.
    bool generating = (this->mode == mode_sample_graph || this->mode == mode_preprocess);
    bool sampling = (this->mode == mode_sample_graph || this->mode == mode_sample_haplotypes);
    if (!this->tree_pieces_output.empty() && !generating) {
        this->logger.error() << "--tree-output needs haplotype information to be generated (no -i)" << std::endl;
    }
    if (!this->tree_pieces_input.empty() && !sampling) {
        this->logger.error() << "--tree-pieces needs sampling (-k and -g)" << std::endl;
    }
    if (!this->tree_pieces_input.empty() && this->recombinator_parameters.diploid_sampling) {
        this->logger.error() << "--tree-pieces cannot be used with --diploid-sampling" << std::endl;
    }
    this->partitioner_parameters.tree_pieces_output = this->tree_pieces_output;

    // Use conditional defaults if the user did not override them.
    if (this->recombinator_parameters.diploid_sampling && !num_haplotypes_set) {
        this->recombinator_parameters.num_haplotypes = haplotypes_defaults::candidates();
    }
    if (!this->tree_pieces_input.empty() && !sv_penalty_set) {
        this->recombinator_parameters.sv_penalty = Recombinator::TREE_SV_PENALTY;
    }
}

//----------------------------------------------------------------------------

void validate_haplotypes(const Logger& logger,
                         const Haplotypes& haplotypes,
                         const gbwtgraph::GBWTGraph& graph,
                         const gbwt::FastLocate& r_index,
                         const HaplotypePartitioner::minimizer_index_type& minimizer_index,
                         size_t expected_chains,
                         HaplotypePartitioner::Verbosity verbosity);

std::string get_name(const std::string& graph_name, const std::string& extension) {
    size_t length = graph_name.length();
    if (ends_with(graph_name, gbwtgraph::GBZ::EXTENSION)) {
        length -= gbwtgraph::GBZ::EXTENSION.length();
    }
    return graph_name.substr(0, length) + extension;
}

void preprocess_graph(const gbwtgraph::GBZ& gbz, Haplotypes& haplotypes, HaplotypesConfig& config) {
    double start = gbwt::readTimer();
    if (config.verbosity >= Haplotypes::verbosity_basic) {
        config.logger.info() << "Generating haplotype information" << std::endl;
    }

    // Distance index.
    if (config.distance_name.empty()) {
        config.distance_name = get_name(config.graph_name, ".dist");
        if (config.verbosity >= Haplotypes::verbosity_basic) {
            config.logger.info() << "Guessing that distance index is " << config.distance_name << std::endl;
        }
    }
    SnarlDistanceIndex distance_index;
    if (config.verbosity >= Haplotypes::verbosity_basic) {
        config.logger.info() << "Loading distance index from " << config.distance_name << std::endl;
    }
    distance_index.deserialize(config.distance_name);
    size_t expected_chains = 0;
    distance_index.for_each_child(distance_index.get_root(), [&](const handlegraph::net_handle_t&) {
        expected_chains++;
    });

    // Minimizer index without payload.
    double minimizer = gbwt::readTimer();
    if (config.verbosity >= Haplotypes::verbosity_basic) {
        config.logger.info() << "Building minimizer index" << std::endl;
    }
    HaplotypePartitioner::minimizer_index_type minimizer_index(gbz, config.k, config.w);
    if (config.verbosity >= Haplotypes::verbosity_basic) {
        double seconds = gbwt::readTimer() - minimizer;
        config.logger.info() << "Built the minimizer index in " << seconds << " seconds" << std::endl;
    }
    if (config.verbosity >= Haplotypes::verbosity_detailed) {
        config.logger.info() << "Minimizer index: " << minimizer_index.size() << " keys ("
                             << minimizer_index.unique_keys() << " unique), "
                             << minimizer_index.number_of_values() << " occurrences" << std::endl;
    }

    // R-index.
    if (config.r_index_name.empty()) {
        config.r_index_name = get_name(config.graph_name, gbwt::FastLocate::EXTENSION);
        if (config.verbosity >= Haplotypes::verbosity_basic) {
            config.logger.info() << "Guessing that r-index is " << config.r_index_name << std::endl;
        }
    }
    gbwt::FastLocate r_index;
    load_r_index(r_index, config.r_index_name, config.verbosity >= Haplotypes::verbosity_basic);
    r_index.setGBWT(gbz.index);

    // Partition the haplotypes.
    HaplotypePartitioner partitioner(gbz, r_index, distance_index, minimizer_index, config.verbosity);
    try {
        haplotypes = partitioner.partition_haplotypes(config.partitioner_parameters);
    }
    catch (const std::runtime_error& e) {
        config.logger.error() << e.what() << std::endl;
    }
    if (config.verbosity >= Haplotypes::verbosity_basic) {
        double seconds = gbwt::readTimer() - start;
        config.logger.info() << "Generated haplotype information in "
                             << seconds << " seconds" << std::endl;
    }

    // Validate the haplotypes.
    if (config.validate) {
        validate_haplotypes(config.logger, haplotypes, gbz.graph, r_index,
                            minimizer_index, expected_chains, config.verbosity);
    }
}

//----------------------------------------------------------------------------

void set_reference_samples(gbwtgraph::GBZ& gbz, const HaplotypesConfig& config) {
    omp_set_num_threads(config.threads);
    if (config.verbosity >= Haplotypes::verbosity_basic) {
        config.logger.info() << "Updating reference samples" << std::endl;
    }
    if (config.verbosity >= Haplotypes::verbosity_debug) {
        auto info_msg = config.logger.info();
        info_msg << "Reference samples:";
        for (const std::string& sample : config.reference_samples) {
            info_msg << " " << sample;
        }
        info_msg << std::endl;
    }

    double start = gbwt::readTimer();
    size_t present = gbz.set_reference_samples(config.reference_samples);
    if (present < config.reference_samples.size()) {
        config.logger.warn() << "only " << present << " out of "
                             << config.reference_samples.size() 
                             << " reference samples are present" << std::endl;
    }

    if (config.verbosity >= Haplotypes::verbosity_basic) {
        double seconds = gbwt::readTimer() - start;
        config.logger.info() << "Updated reference samples in " << seconds << " seconds" << std::endl;
    }
}

//----------------------------------------------------------------------------

size_t threads_to_jobs(size_t threads) {
    size_t jobs = std::round(0.85 * threads);
    return std::max(jobs, size_t(1));
}

void validate_subgraph(const Logger& logger, const gbwtgraph::GBWTGraph& graph, 
                       const gbwtgraph::GBWTGraph& subgraph, HaplotypePartitioner::Verbosity verbosity);

// Resolves each contig/path name to the offset of the top-level chain it belongs to.
// Accepts a plain contig name (matched against chain contig names) or a PanSN-style
// path name (validated against the graph metadata). Exits with an error if a name
// cannot be resolved to exactly one chain.
std::unordered_set<size_t> resolve_chains_by_name(
    const gbwtgraph::GBZ& gbz, const Haplotypes& haplotypes,
    const std::vector<std::string>& names, const Logger& logger
);

void sample_haplotypes(const gbwtgraph::GBZ& gbz, const Haplotypes& haplotypes, const HaplotypesConfig& config) {
    omp_set_num_threads(threads_to_jobs(config.threads));
    Recombinator recombinator(gbz, haplotypes, config.verbosity);

    // Resolve any high-coverage / half-coverage / excluded contigs/paths to chain offsets.
    Recombinator::Parameters parameters = config.recombinator_parameters;
    if (!config.high_coverage_contigs.empty()) {
        parameters.high_coverage_chains = resolve_chains_by_name(gbz, haplotypes, config.high_coverage_contigs, config.logger);
    }
    if (!config.half_coverage_contigs.empty()) {
        parameters.half_coverage_chains = resolve_chains_by_name(gbz, haplotypes, config.half_coverage_contigs, config.logger);
    }
    if (!config.excluded_contigs.empty()) {
        parameters.excluded_chains = resolve_chains_by_name(gbz, haplotypes, config.excluded_contigs, config.logger);
    }
    if (!config.wrap_contigs.empty()) {
        // Resolve wrap names to chains for validation and PanSN handling, then
        // record the chain contig names, which is what the recombinator matches.
        std::unordered_set<size_t> wrap_chains = resolve_chains_by_name(gbz, haplotypes, config.wrap_contigs, config.logger);
        for (size_t chain_id : wrap_chains) {
            if (parameters.excluded_chains.find(chain_id) != parameters.excluded_chains.end()) {
                config.logger.error() << "contig " << haplotypes.chains[chain_id].contig_name
                                      << " cannot be both wrapped and excluded" << std::endl;
            }
            parameters.wrap_contigs.insert(haplotypes.chains[chain_id].contig_name);
        }
    }

    // Tree pieces for the giant snarls.
    Haplotypes tree_pieces;
    if (!config.tree_pieces_input.empty()) {
        try {
            sdsl::simple_sds::load_from(tree_pieces, config.tree_pieces_input);
        } catch (const std::runtime_error& e) {
            config.logger.error() << "cannot load tree pieces from " << config.tree_pieces_input << ": " << e.what() << std::endl;
        }
        require_compatible_graphs(gbz, "GBZ", tree_pieces, "Tree pieces");
        try {
            check_tree_pieces(gbz, haplotypes, tree_pieces);
        } catch (const std::runtime_error& e) {
            config.logger.error() << "tree pieces in " << config.tree_pieces_input << " do not match the haplotype information: "
                                  << e.what() << std::endl;
        }
        parameters.tree = &tree_pieces;
        if (config.verbosity >= Haplotypes::verbosity_basic) {
            config.logger.info() << "Loaded " << tree_pieces.header.total_subchains << " tree pieces from "
                                 << config.tree_pieces_input << std::endl;
        }
    }

    gbwt::GBWT merged;
    try {
        merged = recombinator.generate_haplotypes(config.kmer_input, parameters);
    } catch (const std::runtime_error& e) {
        config.logger.error() << e.what() << std::endl;
    }
    omp_set_num_threads(config.threads); // Restore the number of threads.
    tree_pieces = Haplotypes(); // No longer needed.

    // Build and serialize GBWTGraph.
    if (config.verbosity >= Haplotypes::verbosity_basic) {
        config.logger.info() << "Building GBWTGraph" << std::endl;
    }
    double checkpoint = gbwt::readTimer();
    gbwtgraph::GBZ output_graph(std::move(merged), gbz);
    if (config.verbosity >= Haplotypes::verbosity_basic) {
        double seconds = gbwt::readTimer() - checkpoint;
        config.logger.info() << "Built the GBWTGraph in " << seconds << " seconds" << std::endl;
    }
    save_gbz(output_graph, config.gbz_output, config.verbosity >= Haplotypes::verbosity_basic);

    // Validate the graph.
    if (config.validate) {
        // TODO: How could we validate the haplotypes?
        validate_subgraph(config.logger, gbz.graph, output_graph.graph, config.verbosity);
    }
}

//----------------------------------------------------------------------------

// Returns the GBWT sequence id for the given path in the orientation it appears in this top-level chain.
// Returns `gbwt::invalid_sequence()` if the path is not found.
gbwt::size_type seq_for_chain(const gbwtgraph::GBZ& gbz, const Haplotypes& haplotypes, gbwt::size_type path_id, size_t chain_id) {
    gbwt::size_type sequence_id = gbwt::Path::encode(path_id, false);
    gbwt::size_type reverse_id = gbwt::Path::encode(path_id, true);
    for (const Haplotypes::Subchain& subchain : haplotypes.chains[chain_id].subchains) {
        for (const std::pair<gbwt::size_type, size_t>& sequence : subchain.sequences) {
            if (sequence.first == sequence_id) {
                return sequence.first;
            }
            if (sequence.first == reverse_id) {
                return sequence.first;
            }
        }
    }
    return gbwt::invalid_sequence();
}

struct ReferenceInterval {
    enum order { before, overlap, after };

    Haplotypes::Subchain::subchain_t type;

    size_t id;

    // Semiopen range of reference positions for the internal parts of the subchain.
    size_t start, end;

    // Where is this interval relative to the specified interval?
    order compare(std::pair<size_t, size_t> interval) {
        if (this->end <= interval.first) {
            return before;
        } else if (this->start >= interval.second) {
            return after;
        } else {
            return overlap;
        }
    }

    size_t length() const {
        return this->end - this->start;
    }

    char type_as_char() const {
        switch (this->type) {
            case Haplotypes::Subchain::normal:
                return 'N';
            case Haplotypes::Subchain::prefix:
                return 'P';
            case Haplotypes::Subchain::suffix:
                return 'S';
            case Haplotypes::Subchain::full_haplotype:
                return 'F';
        }
        return '?';
    }

    std::string to_string() const {
        std::string result;
        result.push_back(this->type_as_char());
        result += std::to_string(this->id) + "(" + std::to_string(this->start) + ".." + std::to_string(this->end) + ")";
        return result;
    }
};

// Also returns the total length of the path / GBWT sequence in bp.
std::pair<std::vector<ReferenceInterval>, size_t> subchain_intervals(const gbwtgraph::GBZ& gbz, const Haplotypes& haplotypes, gbwt::size_type sequence_id, size_t chain_id) {
    bool reverse = gbwt::Path::is_reverse(sequence_id);
    gbwt::size_type actual_sequence_id = gbwt::Path::encode(gbwt::Path::id(sequence_id), false);
    gbwt::vector_type path = gbz.index.extract(actual_sequence_id);
    size_t total_length = 0;
    for (auto gbwt_node : path) {
        total_length += gbz.graph.get_length(gbwtgraph::GBWTGraph::node_to_handle(gbwt_node));
    }

    const Haplotypes::TopLevelChain& chain = haplotypes.chains[chain_id];
    std::vector<ReferenceInterval> result;
    size_t seq_offset = 0, node_offset = 0;
    for (size_t subchain_id = 0; subchain_id < chain.subchains.size(); subchain_id++) {
        size_t actual_subchain_id;
        Haplotypes::Subchain subchain;
        if (reverse) {
            actual_subchain_id = chain.subchains.size() - 1 - subchain_id;
            switch (chain.subchains[actual_subchain_id].type) {
                case Haplotypes::Subchain::prefix:
                    subchain.type = Haplotypes::Subchain::suffix;
                    break;
                case Haplotypes::Subchain::suffix:
                    subchain.type = Haplotypes::Subchain::prefix;
                    break;
                default:
                    subchain.type = chain.subchains[actual_subchain_id].type;
                    break;
            }
            subchain.start = gbwt::Node::reverse(chain.subchains[actual_subchain_id].end);
            subchain.end = gbwt::Node::reverse(chain.subchains[actual_subchain_id].start);
        } else {
            actual_subchain_id = subchain_id;
            subchain.type = chain.subchains[actual_subchain_id].type;
            subchain.start = chain.subchains[actual_subchain_id].start;
            subchain.end = chain.subchains[actual_subchain_id].end;
        }
        ReferenceInterval interval { subchain.type, actual_subchain_id, 0, total_length };
        if (subchain.has_start()) {
            while (node_offset < path.size() && path[node_offset] != subchain.start) {
                seq_offset += gbz.graph.get_length(gbwtgraph::GBWTGraph::node_to_handle(path[node_offset]));
                node_offset++;
            }
            if (node_offset < path.size()) {
                seq_offset += gbz.graph.get_length(gbwtgraph::GBWTGraph::node_to_handle(path[node_offset]));
                node_offset++;
            }
            interval.start = seq_offset;
        } else if (subchain.type == Haplotypes::Subchain::prefix) {
            // If a prefix follows a suffix, they cover the same interval.
            interval.start = (result.empty() ? 0 : result.back().start);
        }
        if (subchain.has_end()) {
            while (node_offset < path.size() && path[node_offset] != subchain.end) {
                seq_offset += gbz.graph.get_length(gbwtgraph::GBWTGraph::node_to_handle(path[node_offset]));
                node_offset++;
            }
            interval.end = seq_offset;
            // If a prefix follows a suffix, they cover the same interval.
            if (subchain.type == Haplotypes::Subchain::prefix && !result.empty()) {
                result.back().end = interval.end;
            }
        }
        result.push_back(interval);
    }

    return { result, total_length };
}

gbwt::size_type path_for_sample_contig(
    const Logger& logger, const gbwtgraph::GBZ& gbz,
    const std::string& sample_name, const std::string& contig_name
) {
    gbwt::size_type sample_id = gbz.index.metadata.sample(sample_name);
    if (sample_id >= gbz.index.metadata.samples()) {
        logger.error() << "sample " << sample_name << " not found" << std::endl;
    }
    gbwt::size_type contig_id = gbz.index.metadata.contig(contig_name);
    if (contig_id >= gbz.index.metadata.contigs()) {
        logger.error() << "contig " << contig_name << " not found" << std::endl;
    }

    auto paths = gbz.index.metadata.findPaths(sample_id, contig_id);
    if (paths.size() != 1) {
        logger.error() << "found " << paths.size() << " paths for sample " 
                       << sample_name << ", contig " << contig_name << std::endl;
    }
    return paths.front();
}

// Returns the offset of the unique top-level chain that the given path crosses,
// or haplotypes.components() if the path is not in exactly one chain.
size_t chain_for_path(const gbwtgraph::GBZ& gbz, const Haplotypes& haplotypes, gbwt::size_type path_id) {
    size_t result = haplotypes.components();
    for (size_t chain_id = 0; chain_id < haplotypes.components(); chain_id++) {
        if (seq_for_chain(gbz, haplotypes, path_id, chain_id) != gbwt::invalid_sequence()) {
            if (result != haplotypes.components()) {
                return haplotypes.components(); // Path is in more than one chain.
            }
            result = chain_id;
        }
    }
    return result;
}

std::unordered_set<size_t> resolve_chains_by_name(
    const gbwtgraph::GBZ& gbz, const Haplotypes& haplotypes,
    const std::vector<std::string>& names, const Logger& logger
) {
    // Map each canonical contig name stored in the top-level chains to the
    // chains carrying it, so that plain contig names resolve in one lookup.
    std::unordered_map<std::string, std::vector<size_t>> chains_by_contig;
    for (size_t chain_id = 0; chain_id < haplotypes.components(); chain_id++) {
        chains_by_contig[haplotypes.chains[chain_id].contig_name].push_back(chain_id);
    }

    std::unordered_set<size_t> result;
    for (const std::string& name : names) {
        PathSense sense;
        std::string sample_name, locus_name;
        size_t haplotype, phase_block;
        handlegraph::subrange_t subrange;
        PathMetadata::parse_path_name(name, sense, sample_name, locus_name, haplotype, phase_block, subrange);

        if (sample_name == PathMetadata::NO_SAMPLE_NAME) {
            // Plain contig name: match against chain contig names.
            auto iter = chains_by_contig.find(locus_name);
            size_t matches = (iter == chains_by_contig.end() ? 0 : iter->second.size());
            if (matches != 1) {
                logger.error() << "found " << matches << " chains for contig " << name << std::endl;
            }
            result.insert(iter->second.front());
        } else {
            // PanSN-style name: validate the full path and its chain.
            gbwt::size_type sample_id = gbz.index.metadata.sample(sample_name);
            if (sample_id >= gbz.index.metadata.samples()) {
                logger.error() << "sample " << sample_name << " not found (from " << name << ")" << std::endl;
            }
            gbwt::size_type contig_id = gbz.index.metadata.contig(locus_name);
            if (contig_id >= gbz.index.metadata.contigs()) {
                logger.error() << "contig " << locus_name << " not found (from " << name << ")" << std::endl;
            }
            std::vector<gbwt::size_type> matching;
            for (gbwt::size_type path_id : gbz.index.metadata.findPaths(sample_id, contig_id)) {
                if (haplotype == PathMetadata::NO_HAPLOTYPE || gbz.index.metadata.path(path_id).phase == haplotype) {
                    matching.push_back(path_id);
                }
            }
            if (matching.size() != 1) {
                logger.error() << "found " << matching.size() << " paths for " << name << std::endl;
            }
            gbwt::size_type path_id = matching.front();
            size_t chain_id = chain_for_path(gbz, haplotypes, path_id);
            if (chain_id >= haplotypes.components()) {
                logger.error() << "could not map " << name << " to a single top-level chain" << std::endl;
            }
            if (haplotypes.chains[chain_id].contig_name != locus_name) {
                logger.error() << "contig " << locus_name << " does not match chain contig name "
                               << haplotypes.chains[chain_id].contig_name << " (from " << name << ")" << std::endl;
            }
            result.insert(chain_id);
        }
    }
    return result;
}

//----------------------------------------------------------------------------

void subchain_statistics(const gbwtgraph::GBZ& gbz, const Haplotypes& haplotypes, const HaplotypesConfig& config) {
    gbwt::size_type sample_id = gbz.index.metadata.sample(config.ref_sample);
    if (sample_id >= gbz.index.metadata.samples()) {
        config.logger.error() << "sample " << config.ref_sample << " not found in the graph" << std::endl;
    }

    // Header line: graph name, sample name.
    std::cout << "H\t" << config.graph_name << "\t" << config.ref_sample << std::endl;

    for (size_t chain_id = 0; chain_id < haplotypes.components(); chain_id++) {
        gbwt::size_type path_id = path_for_sample_contig(config.logger, gbz, config.ref_sample, 
                                                         haplotypes.chains[chain_id].contig_name);
        gbwt::size_type seq_id = seq_for_chain(gbz, haplotypes, path_id, chain_id);
        if (seq_id == gbwt::invalid_sequence()) {
            config.logger.error() << "could not determine reference orientation in chain " << chain_id << std::endl;
        }
        std::vector<ReferenceInterval> ref_intervals;
        size_t total_length;
        std::tie(ref_intervals, total_length) = subchain_intervals(gbz, haplotypes, seq_id, chain_id);

        // Contig line: chain id, contig name, total length.
        std::cout
            << "C\t"
            << chain_id << "\t"
            << haplotypes.chains[chain_id].contig_name << "\t"
            << total_length << std::endl;
        // For each subchain: type, id, start, end, length, number of kmers, number of sequences.
        for (size_t i = 0; i < ref_intervals.size(); i++) {
            size_t kmers = haplotypes.chains[chain_id].subchains[ref_intervals[i].id].num_kmers();
            size_t sequences = haplotypes.chains[chain_id].subchains[ref_intervals[i].id].num_sequences();
            std::cout
                << ref_intervals[i].type_as_char() << "\t"
                << ref_intervals[i].id << "\t"
                << ref_intervals[i].start << "\t"
                << ref_intervals[i].end << "\t"
                << ref_intervals[i].length() << "\t"
                << kmers << "\t"
                << sequences << std::endl;
        }
    }
}

//----------------------------------------------------------------------------

std::string format_kmer_presence(size_t present, size_t total) {
    std::ostringstream oss;
    oss << present << " / " << total << " kmers present (density " << std::fixed << std::setprecision(3)
        << (total > 0 ? static_cast<double>(present) / total : 0.0) << ")";
    return oss.str();
}

void density_statistics(const gbwtgraph::GBZ& gbz, const Haplotypes& haplotypes, const HaplotypesConfig& config) {
    if (config.verbosity == Haplotypes::verbosity_silent) {
        return;
    }

    for (size_t chain_id = 0; chain_id < haplotypes.chains.size(); chain_id++) {
        const Haplotypes::TopLevelChain& chain = haplotypes.chains[chain_id];

        // First pass: Statistics for the top-level chain.
        size_t total_kmers = 0, total_present = 0;
        for (size_t subchain_id = 0; subchain_id < chain.subchains.size(); subchain_id++) {
            const Haplotypes::Subchain& subchain = chain.subchains[subchain_id];
            total_kmers += subchain.total_kmers();
            total_present += subchain.total_present();
        }
        std::cout << "Chain " << chain_id << " (" << chain.contig_name << "): "
            << format_kmer_presence(total_present, total_kmers) << std::endl;

        // Second pass: Statistics for each subchain and possibly for each sequence in each subchain.
        if (config.verbosity >= Haplotypes::verbosity_detailed) {
            for (size_t subchain_id = 0; subchain_id < chain.subchains.size(); subchain_id++) {
                const Haplotypes::Subchain& subchain = chain.subchains[subchain_id];
                size_t subchain_kmers = subchain.total_kmers();
                size_t subchain_present = subchain.total_present();
                std::cout << "    Subchain " << subchain_id << ": "
                    << format_kmer_presence(subchain_present, subchain_kmers) << std::endl;

                if (config.verbosity >= Haplotypes::verbosity_debug) {
                    std::vector<std::pair<size_t, std::string>> sequence_stats; // (present kmers, path name)
                    for (size_t i = 0; i < subchain.num_sequences(); i++) {
                        gbwt::size_type sequence_id = subchain.sequences[i].first;
                        gbwt::size_type path_id = gbwt::Path::id(sequence_id);
                        path_handle_t path_handle = gbz.graph.path_to_handle(path_id);
                        std::string path_name = gbz.graph.get_path_name(path_handle);
                        size_t present = subchain.num_present(i);
                        sequence_stats.emplace_back(present, path_name);
                    }
                    std::sort(sequence_stats.begin(), sequence_stats.end());
                    for (const auto& [present, path_name] : sequence_stats) {
                        std::cout << "        " << path_name << ": "
                            << format_kmer_presence(present, subchain.num_kmers()) << std::endl;
                    }
                }
            }
        }

        std::cout << std::endl;
    }
}

//----------------------------------------------------------------------------

template<typename T>
std::string expected_got(T expected, T got) {
    return "expected " + std::to_string(expected) + ", got " + std::to_string(got);
}

template<typename T>
std::string pair_to_string(std::pair<T, T> value) {
    return "(" + std::to_string(value.first) + ", " + std::to_string(value.second) + ")";
}

void validate_error_chain(const Logger& logger, size_t chain_id, const std::string& message) {
    logger.error() << "[chain " << chain_id << "] " << message << std::endl;
}

void validate_error_subchain(const Logger& logger, size_t chain_id, size_t subchain_id, const std::string& message) {
    logger.error() << "[chain " << chain_id << ", subchain " 
                   << subchain_id << "] " << message << std::endl;
}

void validate_error_sequence(const Logger& logger, size_t chain_id, size_t subchain_id, 
                             size_t sequence_id, const std::string& message) {
    logger.error() << "[chain " << chain_id << ", subchain " << subchain_id
                   << ", sequence " << sequence_id << "] " << message << std::endl;
}

std::string validate_unary_path(const HandleGraph& graph, handle_t from, handle_t to) {
    vg::hash_set<handle_t> visited;
    handle_t curr = from;
    while (curr != to) {
        if (visited.find(curr) != visited.end()) {
            return "incoming path contains a cycle";
        }
        visited.insert(curr);
        handle_t successor = empty_gbwtgraph_handle();
        size_t successors = 0;
        graph.follow_edges(curr, false, [&](const handle_t& next) {
            successor = next;
            successors++;
        });
        if (successors != 1) {
            return "incoming path is not unary";
        }
        curr = successor;
    }
    return "";
}

// Returns true if the path from (start, offset) reaches the end without revisiting start or leaving the subchain.
// The path may continue in subsequent fragments.
bool trace_path(
    const gbwt::GBWT& index, const gbwt::FragmentMap& fragment_map, const vg::hash_set<nid_t>& subchain_nodes,
    gbwt::size_type sequence_id, gbwt::node_type start, gbwt::size_type offset, gbwt::node_type end
) {
    gbwt::edge_type pos(start, offset);
    while (pos.first != end) {
        pos = index.LF(pos);
        while (pos.first == gbwt::ENDMARKER) {
            sequence_id = fragment_map.oriented_next(sequence_id);
            if (sequence_id == gbwt::invalid_sequence()) {
                // No more fragments in the chain.
                return false;
            }
            pos = index.start(sequence_id);
        }
        if (pos.first == start) {
            // This was not a minimal end-to-end visit.
            return false;
        }
        if (subchain_nodes.find(gbwt::Node::id(pos.first)) == subchain_nodes.end()) {
            // We are outside the subchain.
            return false;
        }
    }
    return true;
}

// Returns the given (possibly fragmented) haplotype over the given subchain.
std::vector<std::string> get_haplotype(
    const gbwtgraph::GBWTGraph& graph, const gbwt::FragmentMap& fragment_map,
    Haplotypes::sequence_type sequence, gbwt::node_type from, gbwt::node_type to, size_t k
) {
    std::vector<std::string> haplotype;
    gbwt::edge_type pos;
    bool multiple_fragments = (from != gbwt::ENDMARKER && to != gbwt::ENDMARKER);
    haplotype.emplace_back();

    // Initial node with three cases (from start, suffix of a long `from`, short `from`).
    if (from == gbwt::ENDMARKER) {
        pos = graph.index->start(sequence.first);
        std::string_view view = graph.get_sequence_view(gbwtgraph::GBWTGraph::node_to_handle(pos.first));
        haplotype.back().append(view.data(), view.size());
    } else {
        pos = gbwt::edge_type(from, sequence.second);
        std::string_view view = graph.get_sequence_view(gbwtgraph::GBWTGraph::node_to_handle(pos.first));
        if (view.size() >= k) {
            haplotype.back().append(view.data() + view.size() - (k - 1), k - 1);
        } else {
            haplotype.back().append(view.data(), view.size());
        }
    }

    while (true) {
        pos = graph.index->LF(pos);
        if (pos.first == gbwt::ENDMARKER) {
            if (!multiple_fragments) {
                break;
            }
            do {
                sequence.first = fragment_map.oriented_next(sequence.first);
                if (sequence.first == gbwt::invalid_sequence()) {
                    break;
                }
                pos = graph.index->start(sequence.first);
            }
            while (pos.first == gbwt::ENDMARKER);
            haplotype.emplace_back();
        }
        std::string_view view = graph.get_sequence_view(gbwtgraph::GBWTGraph::node_to_handle(pos.first));
        if (pos.first == to) {
            haplotype.back().append(view.data(), std::min(view.size(), k - 1));
            break;
        } else {
            haplotype.back().append(view.data(), view.size());
        }
    }

    return haplotype;
}

// Return the copies of each kmer of the subchain that the subchain stores for the sequence.
std::vector<size_t> stored_copies(const Haplotypes::Subchain& subchain, size_t seq_offset) {
    std::vector<size_t> copies(subchain.num_kmers(), 0);
    subchain.for_each_kmer(seq_offset, [&copies](size_t j, bool is_present) {
        copies[j] = (is_present ? 1 : 0);
    });
    for (auto [j, value] : subchain.get_copies(seq_offset)) {
        copies[j] = value;
    }
    return copies;
}

// Validate the kmers of a subchain in an index built with subchain kmers. A kmer is
// present in a sequence if it occurs in the sequence in either orientation, and the
// stored copies are the number of occurrences, up to the maximum. Some sequences must
// have different copies of each kmer.
void validate_subchain_kmers(const Logger& logger,
                             const Haplotypes::Subchain& subchain,
                             const gbwtgraph::GBWTGraph& graph,
                             const gbwt::FragmentMap& fragment_map,
                             size_t k, size_t chain_id, size_t subchain_id) {
    vg::OrientedKmerTable positions(subchain.kmers, k);
    std::vector<size_t> sequences_with_kmer(subchain.num_kmers(), 0);
    std::vector<size_t> first_copies;
    std::vector<bool> informative(subchain.num_kmers(), false);
    vg::OrientedKmerCounts occurrences(subchain.num_kmers());
    for (size_t i = 0; i < subchain.num_sequences(); i++) {
        std::vector<std::string> haplotype = get_haplotype(
            graph, fragment_map, subchain.sequences[i], subchain.start, subchain.end, k
        );
        occurrences.count(haplotype, positions, k);
        std::vector<size_t> copies = stored_copies(subchain, i);
        for (size_t j = 0; j < subchain.num_kmers(); j++) {
            if (size_t expected = std::min(size_t(occurrences[j]), Haplotypes::Subchain::MAX_COPIES); copies[j] != expected) {
                std::string message = "kmer " + std::to_string(j) + ": " + expected_got(expected, copies[j]) + " copies";
                validate_error_sequence(logger, chain_id, subchain_id, i, message);
            }
            if (occurrences[j] > 0) {
                sequences_with_kmer[j]++;
            }
            if (i > 0 && copies[j] != first_copies[j]) {
                informative[j] = true;
            }
        }
        if (i == 0) {
            first_copies = copies;
        }
    }
    for (size_t j = 0; j < subchain.num_kmers(); j++) {
        if (sequences_with_kmer[j] != subchain.kmer_counts[j]) {
            std::string message = "kmer " + std::to_string(j) + ": " + expected_got(sequences_with_kmer[j], size_t(subchain.kmer_counts[j])) + " sequences";
            validate_error_subchain(logger, chain_id, subchain_id, message);
        }
        if (!informative[j]) {
            validate_error_subchain(logger, chain_id, subchain_id, "kmer " + std::to_string(j) + ": every sequence has the same copies");
        }
    }
}

// Validate the bases of the walks that an index built with subchain kmers stores: the
// N bases of each walk and the median bases over the walks must be those of new walks.
void validate_walk_bases(const Logger& logger,
                         const Haplotypes::Subchain& subchain,
                         const gbwtgraph::GBWTGraph& graph,
                         const gbwt::FragmentMap& fragment_map,
                         size_t chain_id, size_t subchain_id) {
    gbwt::CachedGBWT cache(*(graph.index));
    std::vector<size_t> walk_bases;
    for (size_t i = 0; i < subchain.num_sequences(); i++) {
        size_t bases = 0;
        size_t n_bases = 0;
        for (nid_t node : vg::SubchainWalk(cache, fragment_map, subchain.start, subchain.end, subchain.get_sequence(i)).node_ids()) {
            std::string_view view = graph.get_sequence_view(graph.get_handle(node));
            bases += view.size();
            n_bases += static_cast<size_t>(std::ranges::count(view, 'N') + std::ranges::count(view, 'n'));
        }
        if (n_bases != subchain.walk_n_bases[i]) {
            validate_error_sequence(logger, chain_id, subchain_id, i, "walk: " + expected_got(n_bases, size_t(subchain.walk_n_bases[i])) + " N bases");
        }
        walk_bases.push_back(bases);
    }
    std::ranges::sort(walk_bases);
    size_t n = walk_bases.size();
    double median = 0.0;
    if (n > 0) {
        median = (n % 2 == 1 ? double(walk_bases[n / 2]) : 0.5 * (double(walk_bases[n / 2 - 1]) + double(walk_bases[n / 2])));
    }
    if (median != subchain.median_walk_bases) {
        validate_error_subchain(logger, chain_id, subchain_id, "walks: " + expected_got(median, subchain.median_walk_bases) + " median bases");
    }
}

void validate_chain(const Logger& logger,
                    const Haplotypes::TopLevelChain& chain,
                    const gbwtgraph::GBWTGraph& graph,
                    const gbwt::FragmentMap& fragment_map,
                    const gbwt::FastLocate& r_index,
                    const HaplotypePartitioner::minimizer_index_type& minimizer_index,
                    size_t chain_id,
                    HaplotypePartitioner::Verbosity verbosity) {
    if (chain.offset != chain_id) {
        validate_error_chain(logger, chain_id, "stored id is " + std::to_string(chain.offset));
    }
    if (chain.subchains.empty()) {
        validate_error_chain(logger, chain_id, "the chain is empty");
    }

    const Haplotypes::Subchain* prev = nullptr;
    for (size_t subchain_id = 0; subchain_id < chain.subchains.size(); subchain_id++) {
        const Haplotypes::Subchain& subchain = chain.subchains[subchain_id];

        // Check that the subchain is of an appropriate type.
        switch (subchain.type) {
        case Haplotypes::Subchain::normal:
            break;
        case Haplotypes::Subchain::prefix:
            if (subchain_id > 0 && prev->type != Haplotypes::Subchain::suffix) {
                validate_error_subchain(logger, chain_id, subchain_id, "a prefix inside a fragment");
            }
            break;
        case Haplotypes::Subchain::suffix:
            break;
        case Haplotypes::Subchain::full_haplotype:
            if (chain.subchains.size() != 1) {
                validate_error_subchain(logger, chain_id, subchain_id, "full haplotypes in a nontrivial chain");
            }
            break;
        }

        // Check that the boundary nodes have been defined.
        if (subchain.has_start() && subchain.start == gbwt::ENDMARKER) {
            validate_error_subchain(logger, chain_id, subchain_id, "missing start node");
        }
        if (subchain.has_end() && subchain.end == gbwt::ENDMARKER) {
            validate_error_subchain(logger, chain_id, subchain_id, "missing end node");
        }

        // Check that the kmer presence bitvector is of appropriate length.
        size_t total_kmers = subchain.num_sequences() * subchain.num_kmers();
        if (subchain.total_kmers() != total_kmers) {
            std::string message = expected_got<size_t>(total_kmers, subchain.total_kmers()) + " kmer occurrences";
            validate_error_subchain(logger, chain_id, subchain_id, message);
        }

        // Check that there is a unary path from the previous subchain if the
        // appropriate boundary nodes are present.
        if (subchain_id > 0 && prev->has_end() && subchain.has_start()) {
            std::string message = validate_unary_path(graph, gbwtgraph::GBWTGraph::node_to_handle(prev->end), gbwtgraph::GBWTGraph::node_to_handle(subchain.start));
            if (!message.empty()) {
                validate_error_subchain(logger, chain_id, subchain_id, message);
            }
        }

        // Sequences: normal subchains.
        if (subchain.type == Haplotypes::Subchain::normal) {
            std::vector<gbwt::size_type> da = r_index.decompressDA(subchain.start);
            vg::hash_set<nid_t> nodes = extract_subchain(graph, gbwtgraph::GBWTGraph::node_to_handle(subchain.start), gbwtgraph::GBWTGraph::node_to_handle(subchain.end));
            vg::hash_set<Haplotypes::sequence_type> selected;
            for (size_t i = 0; i < da.size(); i++) {
                if (trace_path(*(graph.index), fragment_map, nodes, da[i], subchain.start, i, subchain.end)) {
                    selected.insert(Haplotypes::sequence_type(da[i], i));
                }
            }
            if (subchain.num_sequences() != selected.size()) {
                std::string message = expected_got(selected.size(), subchain.num_sequences()) + " sequences (normal)";
                validate_error_subchain(logger, chain_id, subchain_id, message);
            }
            for (size_t i = 0; i < subchain.num_sequences(); i++) {
                if (selected.find(subchain.sequences[i]) == selected.end()) {
                    std::string message = "invalid value " + pair_to_string(subchain.sequences[i]);
                    validate_error_sequence(logger, chain_id, subchain_id, i, message);
                }
            }
        }

        // Sequences: prefixes and suffixes.
        if (subchain.type == Haplotypes::Subchain::prefix || subchain.type == Haplotypes::Subchain::suffix) {
            gbwt::node_type node = (subchain.has_start() ? subchain.start : subchain.end);
            std::vector<gbwt::size_type> da = r_index.decompressDA(node);
            if (subchain.num_sequences() != da.size()) {
                std::string message = expected_got(da.size(), subchain.num_sequences()) + " sequences (prefix / suffix)";
                validate_error_subchain(logger, chain_id, subchain_id, message);
            }
            vg::hash_set<Haplotypes::sequence_type> truth;
            for (size_t i = 0; i < da.size(); i++) {
                truth.insert({ da[i], i });
            }
            for (size_t i = 0; i < subchain.num_sequences(); i++) {
                if (truth.find(subchain.sequences[i]) == truth.end()) {
                    std::string message = "invalid value " + pair_to_string(subchain.sequences[i]);
                    validate_error_sequence(logger, chain_id, subchain_id, i, message);
                }
            }
        }

        // Sequences: full haplotypes.
        if (subchain.type == Haplotypes::Subchain::full_haplotype) {
            if (subchain.sequences.empty()) {
                validate_error_subchain(logger, chain_id, subchain_id, "full haplotypes without sequences");
            }
        }

        // Kmers.
        if (subchain.has_copies()) {
            validate_subchain_kmers(logger, subchain, graph, fragment_map, minimizer_index.k(), chain_id, subchain_id);
            validate_walk_bases(logger, subchain, graph, fragment_map, chain_id, subchain_id);
        } else if (subchain.type != Haplotypes::Subchain::full_haplotype) {
            vg::hash_set<Haplotypes::Subchain::kmer_type> all_kmers;
            for (size_t i = 0; i < subchain.num_kmers(); i++) {
                all_kmers.insert(subchain.kmers[i]);
            }
            if (all_kmers.size() != subchain.num_kmers()) {
                std::string message = expected_got(subchain.num_kmers(), all_kmers.size()) + " kmers";
                validate_error_subchain(logger, chain_id, subchain_id, message);
            }
            vg::hash_map<Haplotypes::Subchain::kmer_type, size_t> used_kmers; // (kmer used in haplotypes, number of sequences that contain it)
            vg::hash_map<Haplotypes::Subchain::kmer_type, size_t> missing_kmers; // (kmer not used in haplotypes, number of sequences that contain it)
            for (size_t i = 0; i < subchain.num_sequences(); i++) {
                std::vector<std::string> haplotype = get_haplotype(
                    graph, fragment_map,
                    subchain.sequences[i], subchain.start, subchain.end, minimizer_index.k()
                );
                vg::hash_map<Haplotypes::Subchain::kmer_type, bool> unique_minimizers; // (kmer, used in the sequence)
                for (const std::string& sequence : haplotype) {
                    auto minimizers = minimizer_index.minimizers(sequence);
                    for (auto& minimizer : minimizers) {
                        if (minimizer_index.count(minimizer.key.get_key()) == 1) {
                            unique_minimizers[minimizer.key.get_key()] = false;
                        }
                    }
                }
                subchain.for_each_kmer(i, [&](size_t j, bool is_present) {
                    auto iter = unique_minimizers.find(subchain.kmers[j]);
                    if (is_present) {
                        if (iter == unique_minimizers.end()) {
                            std::string message = "kmer " + std::to_string(j) + " not present in the haplotype";
                            validate_error_sequence(logger, chain_id, subchain_id, i, message);
                        } else {
                            iter->second = true;
                        }
                        used_kmers[subchain.kmers[j]]++;
                    } else {
                        if (iter != unique_minimizers.end()) {
                            std::string message = "kmer " + std::to_string(j) + " is present in the haplotype";
                            validate_error_sequence(logger, chain_id, subchain_id, i, message);
                        }
                    }
                });
                for (auto iter = unique_minimizers.begin(); iter != unique_minimizers.end(); ++iter) {
                    if (!iter->second) {
                        missing_kmers[iter->first]++;
                    }
                }
            }
            size_t invalid_count = 0;
            for (size_t kmer_id = 0; kmer_id < subchain.num_kmers(); kmer_id++) {
                size_t count = 0;
                auto iter = used_kmers.find(subchain.kmers[kmer_id]);
                if (iter == used_kmers.end() || iter->second != subchain.kmer_counts[kmer_id]) {
                    invalid_count++;
                }
            }
            if (invalid_count > 0) {
                std::string message = "invalid occurrence count for " + std::to_string(invalid_count) + " kmers";
                validate_error_subchain(logger, chain_id, subchain_id, message);
            }
            size_t missing_informative_kmers = 0;
            for (auto iter = missing_kmers.begin(); iter != missing_kmers.end(); ++iter) {
                if (iter->second < subchain.num_sequences()) {
                    missing_informative_kmers++;
                }
            }
            if (missing_informative_kmers > 0) {
                std::string message = "missing " + std::to_string(missing_informative_kmers) + " informative kmers";
                validate_error_subchain(logger, chain_id, subchain_id, message);
            }
        }

        prev = &subchain;
    }
}

std::string subchain_to_string(size_t chain_id, size_t subchain_id, const Haplotypes::Subchain& subchain) {
    return "chain " + std::to_string(chain_id) + ", subchain " + std::to_string(subchain_id) + " (" + subchain.to_string() + ")";
}

void validate_haplotypes(const Logger& logger,
                         const Haplotypes& haplotypes,
                         const gbwtgraph::GBWTGraph& graph,
                         const gbwt::FastLocate& r_index,
                         const HaplotypePartitioner::minimizer_index_type& minimizer_index,
                         size_t expected_chains,
                         HaplotypePartitioner::Verbosity verbosity) {
    if (verbosity >= Haplotypes::verbosity_basic) {
        logger.info() << "Validating the haplotype information" << std::endl;
    }
    double start = gbwt::readTimer();

    // Header information.
    if (haplotypes.k() != minimizer_index.k()) {
        logger.error() << "k-mer length " << expected_got(minimizer_index.k(), haplotypes.k()) << std::endl;
    }
    if (haplotypes.components() != expected_chains) {
        logger.error() << "graph components " 
                       << expected_got(expected_chains, haplotypes.components()) << std::endl;
    }
    if (haplotypes.components() != haplotypes.chains.size()) {
        logger.error() << "top-level chains " 
                       << expected_got(haplotypes.components(), haplotypes.chains.size()) << std::endl;
    }
    std::vector<size_t> chains_per_job(haplotypes.jobs(), 0);
    for (size_t chain = 0; chain < haplotypes.components(); chain++) {
        size_t job_id = haplotypes.chains[chain].job_id;
        if (job_id >= haplotypes.jobs()) {
            validate_error_chain(logger, chain, "job id " + std::to_string(job_id) 
                                                + " >= " + std::to_string(haplotypes.jobs()));
        }
        chains_per_job[job_id]++;
    }
    for (size_t job_id = 0; job_id < chains_per_job.size(); job_id++) {
        if (chains_per_job[job_id] == 0) {
            logger.error() << "job " << job_id << " is empty" << std::endl;
        }
    }

    // Cached paths.
    size_t expected_paths = graph.index->metadata.paths();
    if (haplotypes.jobs_for_paths.size() != expected_paths) {
       logger.error() << "cached paths "
                      << expected_got(expected_paths, haplotypes.jobs_for_paths.size())
                      << std::endl;
    }

    // Haplotype information is valid
    if (verbosity >= HaplotypePartitioner::Verbosity::verbosity_detailed) {
        logger.info() << "Validating subchains, sequences, and kmers" << std::endl;
    }
    gbwt::FragmentMap fragment_map(graph.index->metadata, false);
    #pragma omp parallel for schedule(dynamic, 1)
    for (size_t chain = 0; chain < haplotypes.components(); chain++) {
        validate_chain(logger, haplotypes.chains[chain], graph, fragment_map, 
                       r_index, minimizer_index, chain, verbosity);
    }

    // Kmers should be globally unique. But if there are fragmented haplotypes with 3 or more fragments
    // in a subchain, the middle fragment(s) may actually overlap other subchains. Additionally,
    // because the kmers we use are minimizers, they could occur elsewhere as non-minimizers.
    if (verbosity >= HaplotypePartitioner::Verbosity::verbosity_detailed) {
        logger.info() << "Validating kmer specificity" << std::endl;
    }
    vg::hash_map<Haplotypes::Subchain::kmer_type, std::pair<size_t, size_t>> kmers;
    size_t collisions = 0, total_kmers = 0;
    for (size_t chain_id = 0; chain_id < haplotypes.components(); chain_id++) {
        const Haplotypes::TopLevelChain& chain = haplotypes.chains[chain_id];
        for (size_t subchain_id = 0; subchain_id < chain.subchains.size(); subchain_id++) {
            const Haplotypes::Subchain& subchain = chain.subchains[subchain_id];
            for (size_t i = 0; i < subchain.num_kmers(); i++) {
                auto iter = kmers.find(subchain.kmers[i]);
                if (iter != kmers.end()) {
                    const Haplotypes::Subchain& prev = haplotypes.chains[iter->second.first].subchains[iter->second.second];
                    if (chain_id == iter->second.first && subchain_id == iter->second.second + 1 && subchain.type == Haplotypes::Subchain::prefix && prev.type == Haplotypes::Subchain::suffix) {
                        // A prefix subchain may overlap the preceding suffix subchain and
                        // contain the same kmers.
                    } else {
                        collisions++;
                    }
                }
                kmers[subchain.kmers[i]] = { chain_id, subchain_id };
            }
            total_kmers += subchain.num_kmers();
        }
    }
    kmers.clear();
    if (collisions > 0) {
        logger.warn() << "found " << collisions << " kmer collisions out of " << total_kmers << std::endl;
    }

    if (verbosity >= Haplotypes::verbosity_basic) {
        double seconds = gbwt::readTimer() - start;
        logger.info() << "Validated the haplotype information in "
                      << seconds << " seconds" << std::endl;
    }
}

//----------------------------------------------------------------------------

void validate_nodes(const Logger& logger, const gbwtgraph::GBWTGraph& graph, 
                    const gbwtgraph::GBWTGraph& subgraph) {
    nid_t last_node = 0;
    bool nodes_ok = subgraph.for_each_handle([&](const handle_t& handle) -> bool {
        last_node = subgraph.get_id(handle);
        return graph.has_node(last_node);
    });
    if (!nodes_ok) {
        logger.error() << "invalid node " << last_node << std::endl;
    }
}

void validate_edges(const Logger& logger, const gbwtgraph::GBWTGraph& graph,
                    const gbwtgraph::GBWTGraph& subgraph) {
    edge_t last_edge(gbwtgraph::GBWTGraph::node_to_handle(0), gbwtgraph::GBWTGraph::node_to_handle(0));
    bool edges_ok = subgraph.for_each_edge([&](const edge_t& edge) -> bool {
        last_edge = edge;
        return graph.has_edge(edge.first, edge.second);
    });
    if (!edges_ok) {
        logger.error() << "invalid edge " << to_string_gbwtgraph(last_edge.first) 
                       << " to " << to_string_gbwtgraph(last_edge.second) << std::endl;
    }
}

void validate_subgraph(const Logger& logger, const gbwtgraph::GBWTGraph& graph,
                       const gbwtgraph::GBWTGraph& subgraph, HaplotypePartitioner::Verbosity verbosity) {
    if (verbosity >= Haplotypes::verbosity_basic) {
        logger.info() << "Validating the output subgraph" << std::endl;
    }
    double start = gbwt::readTimer();

    std::thread nodes(validate_nodes, std::cref(logger), std::cref(graph), std::cref(subgraph));
    std::thread edges(validate_edges, std::cref(logger), std::cref(graph), std::cref(subgraph));
    nodes.join();
    edges.join();

    if (verbosity >= Haplotypes::verbosity_basic) {
        double seconds = gbwt::readTimer() - start;
        logger.info() << "Validated the subgraph in " << seconds << " seconds" << std::endl;
    }
}

//----------------------------------------------------------------------------

