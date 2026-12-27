/** \file call_main.cpp
 *
 * Defines the "vg call" subcommand, which calls variation from an augmented graph
 */

#include <omp.h>
#include <unistd.h>
#include <getopt.h>
#include <regex>
#include <algorithm>
#include <atomic>
#include <cmath>
#include <fstream>
#include <sstream>

#include "subcommand.hpp"
#include "call_options.hpp"
#include "call_read_likelihood.hpp"
#include "../config/allocator_config.hpp"
#include "../path.hpp"
#include "../graph_caller.hpp"
#include "../flow_caller.hpp"
#include "../legacy_caller.hpp"
#include "../../artifacts/limit_counts.hpp"
#include "../snarl_distance_index.hpp"
#include "../snarl_manager_decomposition.hpp"
#include "../nested_flow_caller.hpp"
#include "../vcf_genotyper.hpp"
#include "../sorted_vcf_writer.hpp"
#include "../integrated_snarl_finder.hpp"
#include "../xg.hpp"
#include "../gbzgraph.hpp"
#include "../gbwtgraph_helper.hpp"
#include "../gref.hpp"
#include "../traversal_clusters.hpp"
#include "../../artifacts/panel_lookup.hpp"
#include <vg/io/stream.hpp>
#include <vg/io/vpkg.hpp>
#include <bdsg/overlays/overlay_helper.hpp>

using namespace std;
using namespace vg;
using namespace vg::subcommand;

/// Sites longer than this many bases, and nodes with more than this much support, are scored by
/// their average support rather than their least.
const size_t avg_trav_threshold = 50;
const size_t avg_node_threshold = 50;
/// The bounds on the bins of the read-depth index of the Poisson caller, and its scale factor.
const size_t min_depth_bin_width = 50;
const size_t max_depth_bin_width = 50000000;
const double depth_scale_fac = 1.5;
// used to merge up snarls from chains when generating traversals
const size_t max_chain_edges = 1000;
const size_t max_chain_trivial_travs = 5;

void help_call(char** argv) {
    cerr << "usage: " << argv[0] << " call [options] <graph> > output.vcf" << endl
         << "Call variants or genotype known variants" << endl
         << endl
         << "The path follows the inputs: reads (--gam, --gaf-reads or --gaf-base) take the" << endl
         << "read-likelihood path, and a pack (-k) alone the pack-based path." << endl
         << endl;
    print_read_likelihood_help(cerr);
    cerr << "pack-based calling options (the path a pack alone chooses):" << endl
         << "  -k, --pack FILE           supports created from vg pack for given input graph" << endl
         << "  -m, --min-support M,N     min allele (M) and site (N) support to call [2,4]" << endl
         << "  -e, --baseline-error X,Y  baseline error rates for Poisson model for small (X)" << endl
         << "                            and large (Y) variants [0.005,0.01]" << endl
         << "  -B, --bias-mode           use old ratio-based genotyping algorithm" << endl
         << "                            as opposed to probablistic model" << endl
         << "  -b, --het-bias M,N        homozygous alt/ref allele must have >= M/N times" << endl
         << "                            more support than the next best allele [6,6]" << endl
         << "GAF options:" << endl
         << "  -G, --gaf                 output GAF genotypes instead of VCF" << endl
         << "  -T, --traversals          output all candidate traversals in GAF" << endl
         << "                            without doing any genotyping" << endl
         << "  -M, --trav-padding N      extend each flank of traversals (from -T) with" << endl
         << "                            reference path by N bases if possible" << endl
         << "general options:" << endl
         << "  -v, --vcf FILE            VCF file to genotype (must have been used" << endl
         << "                            to construct input graph with -a)" << endl
         << "  -a, --genotype-snarls     genotype every snarl, including reference calls" << endl
         << "                            (use to compare multiple samples)" << endl
         << "  -A, --all-snarls          genotype every snarl, nested ones included, each" << endl
         << "                            independently of the snarl it is nested in" << endl
         << "      --max-snarl-edges N   call a snarl's children instead of the snarl when" << endl
         << "                            it has more than N edges; 0 for no limit" << endl
         << "                            [0 with --read-likelihood and -z/-g, else 10000]" << endl
         << "  -c, --min-length N        genotype only snarls with" << endl
         << "                            at least one traversal of length >= N" << endl
         << "  -C, --max-length N        genotype only snarls where" << endl
         << "                            all traversals have length <= N" << endl
         << "  -f, --ref-fasta FILE      reference FASTA" << endl
         << "                            (required if VCF has symbolic deletions/inversions)" << endl
         << "  -i, --ins-fasta FILE      insertions (required if VCF has symbolic insertions)" << endl
         << "  -s, --sample NAME         sample name [" << DEFAULT_SAMPLE_NAME << "]" << endl
         << "  -r, --snarls FILE         snarls (from vg snarls) to avoid recomputing." << endl
         << "  -g, --gbwt FILE           only call genotypes present in given GBWT index" << endl
         << "  -z, --gbz                 only call genotypes present in GBZ index" << endl
         << "                            (applies only if input graph is GBZ; on by" << endl
         << "                            default on the read-likelihood path)" << endl
         << "  -N, --translation FILE    node ID translation (from vg gbwt --translation)" << endl
         << "                            to apply to snarl names in output" << endl
         << "  -O, --gbz-translation     use the ID translation from the input GBZ to" << endl
         << "                            apply snarl names to snarl names/AT fields in output" << endl
         << "  -p, --ref-path NAME       reference path to call on (may repeat; default all)" << endl
         << "  -P, --path-prefix NAME    call on all paths with this prefix (may repeat)" << endl
         << "  -S, --ref-sample NAME     call on all paths with this sample" << endl
         << "                            (cannot use with -p or -P)" << endl
         << "  -o, --ref-offset N        offset in reference path (may repeat; 1 per path)" << endl
         << "  -l, --ref-length N        override reference length for output VCF contig" << endl
         << "  -d, --ploidy N            ploidy wherever --ploidy-bed, --ploidy-preset and" << endl
         << "                            -R give none {1, 2} [2]" << endl
         << "      --ploidy-bed FILE     the sample's ploidy by region, overriding -d and" << endl
         << "                            -R, as a BED of CHROM START END PLOIDY with the" << endl
         << "                            VCF contig name as CHROM, intervals that do not" << endl
         << "                            overlap, and ploidy 0 for no calls" << endl
         << "      --ploidy-preset NAME  the sample's ploidy by region from a BED built" << endl
         << "                            into vg for one assembly and karyotype:" << endl
         << "                            chm13v2.XY, chm13v2.XX, grch38.XY, grch38.XX," << endl
         << "                            grch37.ucsc.XY, grch37.ucsc.XX, grch37.b37.XY or" << endl
         << "                            grch37.b37.XX (cannot use with --ploidy-bed)" << endl
         << "  -R, --ploidy-regex RULES  comma-separated REGEX:PLOIDY rules, each giving" << endl
         << "                            the ploidy of every reference path whose whole" << endl
         << "                            name REGEX matches. The first matching rule wins," << endl
         << "                            and unmatched paths get the ploidy from -d." << endl
         << "      --top-down            support-based caller only: genotype nested" << endl
         << "                            snarls after their parents, each child's" << endl
         << "                            candidate alleles taken from its parent's genotype" << endl
         << "      --bottom-up           genotype nested snarls before their parents" << endl
         << "  -I, --chains              call chains instead of snarls (experimental)" << endl
         << "  -L, --cluster F           merge called alt alleles whose length-weighted" << endl
         << "                            similarity is >= F, so 1/2 of two effectively" << endl
         << "                            identical alleles becomes 1/1 [1.0; experimental]" << endl
         << "      --cluster-min-len N   apply -L only at sites whose longest allele, less" << endl
         << "                            the prefix and suffix all alleles share, is at" << endl
         << "                            least N bp; 0 for every site [50]" << endl
         << "  -Y, --star-allele         support-based caller only: use * alleles for" << endl
         << "                            spanning haplotypes (requires --top-down)" << endl
         << "      --progress            show progress" << endl
         << "  -t, --threads N           number of threads to use" << endl
         << "  -h, --help                print this help message to stderr and exit" << endl;
}

/// The option number, getopt_long's `val`, of each long option without a short form.
constexpr int OPT_PROGRESS = 1000;
constexpr int OPT_CLUSTER_MIN_LEN = 1002;
constexpr int OPT_CLUSTER_POST = 1003;
constexpr int OPT_LEGACY = 1004;
constexpr int OPT_BOTTOM_UP = 1005;
constexpr int OPT_TOP_DOWN = 1006;
constexpr int OPT_MAX_SNARL_EDGES = 1109;
constexpr int OPT_PLOIDY_BED = 1043;
constexpr int OPT_PLOIDY_PRESET = 1120;

// Set the option with option number `c`, with its argument `optarg`, or null for a switch. The
// argument has the name of getopt's, so that the cases read as in other subcommands.
static void apply_call_option(CallOptions& opts, int c, const char* optarg,
                              const Logger& logger, char** argv) {
    switch (c)
    {
    case 'k':
        opts.pack_filename = require_exists(logger, optarg);
        break;
    case 'B':
        opts.ratio_caller = true;
        break;
    case 'b':
        opts.bias_string = optarg;
        break;
    case 'm':
        opts.min_support_string = optarg;
        break;
    case 'e':
        opts.baseline_error_string = optarg;
        break;            
    case 'v':
        opts.vcf_filename = require_exists(logger, optarg);
        break;
    case 'a':
        opts.genotype_snarls = true;
        break;
    case 'A':
        opts.all_snarls = true;
        break;
    case 'c':
        opts.min_allele_len = parse<size_t>(optarg);
        break;
    case 'C':
        opts.max_allele_len = parse<size_t>(optarg);
        break;
    case 'f':
        opts.ref_fasta_filename = require_exists(logger, optarg);
        break;
    case 'i':
        opts.ins_fasta_filename = require_exists(logger, optarg);
        break;
    case 's':
        opts.sample_name = optarg;
        break;
    case 'r':
        opts.snarl_filename = require_exists(logger, optarg);
        break;
    case 'g':
        opts.gbwt_filename = require_exists(logger, optarg);
        break;
    case 'z':
        opts.gbz_paths = true;
        break;
    case 'N':
        opts.translation_file_name = require_exists(logger, optarg);
        break;
    case 'O':
        opts.gbz_translation = true;
        break;            
    case 'p':
        opts.ref_paths.push_back(optarg);
        break;
    case 'P':
        opts.ref_path_prefixes.push_back(optarg);
        break;
    case 'S':
        opts.ref_sample = optarg;
        break;            
    case 'o':
        opts.ref_path_offsets.push_back(parse<int>(optarg));
        break;
    case 'l':
        opts.ref_path_lengths.push_back(parse<int>(optarg));
        break;
    case 'd':
        opts.ploidy = parse<int>(optarg);
        break;
    case 'R':
        for (const auto& rule : split_delims(optarg, ",")) {
            // For each comma-separated rule
            auto parts = split_delims(rule, ":");
            if (parts.size() != 2) {
                logger.error() << "ploidy rules must be REGEX:PLOIDY" << endl;
            }
            try {
                // Parse the regex
                std::regex match(parts[0]);
                size_t weight = parse<size_t>(parts[1]);
                // Save the rule.  The {1,2} restriction the callers impose is checked where the
                // rule is applied, not here: a rule that matches none of the called contigs
                // never reaches a caller, and rejecting it would break command lines that work.
                opts.ploidy_rules.emplace_back(match, weight);
            } catch (const std::regex_error& e) {
                // This is not a good regex
                logger.error() << "unacceptable regular expression \""
                               << parts[0] << "\": " << e.what() << endl;
            }
        }
        break;            
    case 'G':
        opts.gaf_output = true;
        break;
    case 'T':
        opts.traversals_only = true;
        opts.gaf_output = true;
        break;
    case 'M':
        opts.trav_padding = parse<size_t>(optarg);
        break;
    case 'L':
        opts.cluster_threshold = parse<double>(optarg);
        break;
    case OPT_TOP_DOWN:
        opts.top_down = true;
        break;
    case OPT_BOTTOM_UP:
        opts.bottom_up = true;
        break;
    case OPT_MAX_SNARL_EDGES:
        opts.max_snarl_edges_opt = parse<size_t>(optarg);
        break;
    case OPT_PLOIDY_BED:
        opts.ploidy_bed_filename = require_exists(logger, optarg);
        break;
    case OPT_PLOIDY_PRESET:
        opts.ploidy_preset = optarg;
        break;
    case 'I':
        opts.call_chains = true;
        break;
    case OPT_CLUSTER_POST:
        logger.warn() << "--cluster-post is deprecated and ignored: -L/--cluster now always "
                      << "merges after genotyping" << endl;
        break;
    case OPT_CLUSTER_MIN_LEN:
        opts.cluster_min_allele_len = parse<int64_t>(optarg);
        opts.cluster_min_len_set = true;
        if (opts.cluster_min_allele_len < 0) {
            logger.error() << "--cluster-min-len must be >= 0" << endl;
        }
        break;
    case 'Y':
        opts.star_allele = true;
        break;
    case OPT_LEGACY:
        opts.legacy = true;
        break;
    case OPT_PROGRESS:
        opts.show_progress = true;
        break;
    case 't':
        set_thread_count(logger, optarg);
        break;
    case 'h':
    case '?':
        /* getopt_long already printed an error message. */
        help_call(argv);
        exit(1);
        break;
    default:
        abort ();
    }
}

/**
 * Parse the command line of vg call, and apply the --preset to the options it does not give.
 *
 * A malformed option is a user error, which exits.
 */
static CallOptions parse_call_options(int argc, char** argv, const Logger& logger) {
    CallOptions opts;
    optind = 2; // force optind past command positional argument

    // The options but for those of the read-likelihood path, which call_options.cpp has.
    static const struct option long_options[] = {
        {"pack", required_argument, nullptr, 'k'},
        {"bias-mode", no_argument, nullptr, 'B'},
        {"baseline-error", required_argument, nullptr, 'e'},
        {"het-bias", required_argument, nullptr, 'b'},
        {"min-support", required_argument, nullptr, 'm'},
        {"vcf", required_argument, nullptr, 'v'},
        {"genotype-snarls", no_argument, nullptr, 'a'},
        {"all-snarls", no_argument, nullptr, 'A'},
        {"min-length", required_argument, nullptr, 'c'},
        {"max-length", required_argument, nullptr, 'C'},
        {"ref-fasta", required_argument, nullptr, 'f'},
        {"ins-fasta", required_argument, nullptr, 'i'},
        {"sample", required_argument, nullptr, 's'},
        {"snarls", required_argument, nullptr, 'r'},
        {"gbwt", required_argument, nullptr, 'g'},
        {"gbz", no_argument, nullptr, 'z'},
        {"translation", required_argument, nullptr, 'N'},
        {"gbz-translation", no_argument, nullptr, 'O'},
        {"ref-path", required_argument, nullptr, 'p'},
        {"path-prefix", required_argument, nullptr, 'P'},
        {"ref-sample", required_argument, nullptr, 'S'},
        {"ref-offset", required_argument, nullptr, 'o'},
        {"ref-length", required_argument, nullptr, 'l'},
        {"ploidy", required_argument, nullptr, 'd'},
        {"ploidy-regex", required_argument, nullptr, 'R'},
        {"ploidy-bed", required_argument, nullptr, OPT_PLOIDY_BED},
        {"ploidy-preset", required_argument, nullptr, OPT_PLOIDY_PRESET},
        {"gaf", no_argument, nullptr, 'G'},
        {"traversals", no_argument, nullptr, 'T'},
        {"trav-padding", required_argument, nullptr, 'M'},
        {"legacy", no_argument, nullptr, OPT_LEGACY},
        {"top-down", no_argument, nullptr, OPT_TOP_DOWN},
        {"bottom-up", no_argument, nullptr, OPT_BOTTOM_UP},
        {"max-snarl-edges", required_argument, nullptr, OPT_MAX_SNARL_EDGES},
        {"chains", no_argument, nullptr, 'I'},
        {"cluster", required_argument, nullptr, 'L'},
        {"cluster-min-len", required_argument, nullptr, OPT_CLUSTER_MIN_LEN},
        // Accepted and ignored, and left out of the help, so that command lines that still
        // pass it keep working.
        {"cluster-post", no_argument, nullptr, OPT_CLUSTER_POST},
        {"star-allele", no_argument, nullptr, 'Y'},
        {"threads", required_argument, nullptr, 't'},
        {"progress", no_argument, nullptr, OPT_PROGRESS},
        {"help", no_argument, nullptr, 'h'},
    };
    // getopt_long takes a single array ending in an all-zero entry.
    vector<struct option> all_options(std::begin(long_options), std::end(long_options));
    add_read_likelihood_options(all_options);
    all_options.push_back({nullptr, 0, nullptr, 0});

    const char* short_options = "k:Be:b:m:v:aAc:C:f:i:s:r:g:zN:Op:P:S:o:l:d:R:GTM:IL:Yt:h?";

    while (true) {
        int option_index = 0;
        int c = getopt_long(argc, argv, short_options, all_options.data(), &option_index);
        if (c == -1) {
            break;
        }
        if (apply_read_likelihood_option(opts, c, optarg, logger)) {
            continue;
        }
        auto option = std::ranges::find(long_options, c, &option::val);
        if (option != std::end(long_options)) {
            opts.given.insert(option->name);
        }
        apply_call_option(opts, c, optarg, logger, argv);
    }
    settle_read_likelihood_options(opts, logger);
    return opts;
}

/// The thresholds of the support-based callers, from -m, -b and -e. A threshold of -1 leaves the
/// caller's own default.
struct SupportThresholds {
    /// The least support of a called allele, and of a called site (-m).
    double min_allele_support = -1;
    double min_site_support = -1;
    /// The bias toward homozygous calls of the ratio caller, against an alternate and against
    /// the reference allele (-b).
    double het_bias = -1;
    double ref_het_bias = -1;
    /// The baseline error rates of the Poisson caller, for large and for small variants (-e).
    double baseline_error_large = -1;
    double baseline_error_small = -1;
};

/// Parse the comma-separated thresholds of -m, -b and -e. A malformed list is a user error, which
/// exits.
static SupportThresholds parse_support_thresholds(const CallOptions& opts, const Logger& logger) {
    // parse the supports (stick together to keep number of options down)
    vector<string> support_toks = split_delims(opts.min_support_string, ",");
    double min_allele_support = -1;
    double min_site_support = -1;
    if (support_toks.size() >= 1) {
        min_allele_support = parse<double>(support_toks[0]);
        min_site_support = min_allele_support;
    }
    if (support_toks.size() == 2) {
        min_site_support = parse<double>(support_toks[1]);
    } else if (support_toks.size() > 2) {
        logger.error() << "-m option expects at most two comma separated numbers M,N" << endl;
    }
    // parse the biases
    vector<string> bias_toks = split_delims(opts.bias_string, ",");
    double het_bias = -1;
    double ref_het_bias = -1;
    if (bias_toks.size() >= 1) {
        het_bias = parse<double>(bias_toks[0]);
        ref_het_bias = het_bias;
    }
    if (bias_toks.size() == 2) {
        ref_het_bias = parse<double>(bias_toks[1]);
    } else if (bias_toks.size() > 2) {
        logger.error() << "-b option expects at most two comma separated numbers M,N" << endl;
    }
    // parse the baseline errors (defaults are in snarl_caller.hpp)
    vector<string> error_toks = split_delims(opts.baseline_error_string, ",");
    double baseline_error_large = -1;
    double baseline_error_small = -1;
    if (error_toks.size() == 2) {
        baseline_error_small = parse<double>(error_toks[0]);
        baseline_error_large = parse<double>(error_toks[1]);
        if (baseline_error_small > baseline_error_large) {
            logger.warn() << "with baseline error -e X,Y option, "
                          << "small variant error (X) normally less than large (Y)" << endl;
        }
    } else if (error_toks.size() != 0) {
        logger.error() << "-e option expects exactly two comma-separated numbers X,Y" << endl;
    }
    return SupportThresholds{
        .min_allele_support = min_allele_support,
        .min_site_support = min_site_support,
        .het_bias = het_bias,
        .ref_het_bias = ref_het_bias,
        .baseline_error_large = baseline_error_large,
        .baseline_error_small = baseline_error_small,
    };
}

/// Check -L/--cluster and --cluster-min-len against the other options. A conflict is a user
/// error, which exits.
static void check_cluster_options(const CallOptions& opts, const Logger& logger) {
    // Check -L/--cluster before loading the graph, so that a mistake fails quickly. We reject a
    // threshold outside [0, 1] rather than clamping it, since "-L 5" is probably a typo for
    // "-L 0.5".
    if (opts.cluster_threshold < 0.0 || opts.cluster_threshold > 1.0 || std::isnan(opts.cluster_threshold)) {
        logger.error() << "-L/--cluster threshold must be in range [0.0, 1.0]" << endl;
    }
    // Warn only when --cluster-min-len was given: its default is nonzero, so otherwise every run
    // without -L would warn.
    if (opts.cluster_min_len_set && opts.cluster_min_allele_len > 0 && opts.cluster_threshold >= 1.0) {
        logger.warn() << "--cluster-min-len has no effect without -L (cluster threshold < 1.0)" << endl;
    }
    // -L merges alleles as a SiteEmitter builds each record, and neither the VCF genotyper (-v) nor
    // GAF output builds records with one.
    if (opts.cluster_threshold < 1.0 && !opts.vcf_filename.empty()) {
        logger.error() << "-L/--cluster cannot be used when genotyping a VCF (-v)" << endl;
    }
    if (opts.cluster_threshold < 1.0 && (opts.gaf_output || opts.traversals_only)) {
        logger.error() << "-L/--cluster cannot be used with GAF output (-G/-T)" << endl;
    }
    // The ratio caller's QUAL and lowxadl filter describe a heterozygous genotype that the merge
    // would remove.
    if (opts.cluster_threshold < 1.0 && opts.ratio_caller) {
        logger.error() << "-L/--cluster cannot be used with the ratio caller (-B)" << endl;
    }
    // --bottom-up's NestedFlowCaller writes a child snarl into its parent's allele as a Visit to the
    // snarl rather than to a node. The merge cannot compare such alleles, so it would do nothing at
    // nested sites.
    if (opts.cluster_threshold < 1.0 && opts.bottom_up) {
        logger.error() << "-L/--cluster cannot be used with --bottom-up mode" << endl;
    }
    // -Y writes "*" in a child record when a deletion in the parent's allele spans the child. If the
    // merge removes that parent allele, the "*" refers to an allele that is not in the file. Without
    // -Y, a merged parent record may disagree with its children's records, which we allow: the
    // parent gives an approximate view of a large variant and the children the exact one, and
    // INFO/MAT records the merge.
    if (opts.cluster_threshold < 1.0 && opts.star_allele) {
        logger.error() << "-L/--cluster cannot be used with -Y/--star-allele" << endl;
    }
    // -L is not supported by LegacyCaller, which has its own traversal finder and support model.
    if (opts.cluster_threshold < 1.0 && opts.legacy) {
        logger.error() << "-L/--cluster cannot be used with the legacy caller (--legacy)" << endl;
    }
    // A merge needs two different called ALT alleles, which a haploid genotype cannot have. We warn
    // only for -d 1, since we cannot tell here which contigs -R/--ploidy-regex makes haploid.
    if (opts.cluster_threshold < 1.0 && opts.ploidy == 1) {
        logger.warn() << "-L/--cluster has no effect at ploidy 1 (-d 1)" << endl;
    }
    // The GAF writers (-G/-T) cannot write NestedFlowCaller's Visits to snarls either.
    if (opts.bottom_up && (opts.gaf_output || opts.traversals_only)) {
        logger.error() << "--bottom-up cannot be used with GAF output (-G/-T)" << endl;
    }
}

/// The graph vg call works on, and what is loaded with it. It owns the overlays that `graph` is
/// seen through, so it cannot be copied or moved.
struct CallGraph {
    /// The file the graph was read from.
    string graph_filename;
    /// The graph as read, when it is not a GBZ.
    unique_ptr<PathHandleGraph> path_handle_graph;
    /// The graph as read, when it is a GBZ.
    unique_ptr<GBZGraph> gbz_graph;
    /// The haplotypes that candidate alleles are taken from, or null. They are the GBZ's own
    /// (`use_gbz_haplotypes`) or `owned_gbwt` (`load_gbwt`).
    gbwt::GBWT* gbwt_index = nullptr;
    /// The haplotypes read from a GBWT file (-g), or null.
    unique_ptr<gbwt::GBWT> owned_gbwt;
    /// The graph as the callers see it, through whichever overlay gives it what they need.
    PathHandleGraph* graph = nullptr;
    /// The original name and offset of each node, by node ID, from -N or -O, or null.
    unique_ptr<unordered_map<nid_t, pair<string, size_t>>> translation;
    bdsg::ReferencePathOverlayHelper pp_overlay_helper;
    bdsg::ReferencePathVectorizableOverlayHelper ppv_overlay_helper;
    bdsg::PathVectorizableOverlayHelper pv_overlay_helper;
    /// The overlay that makes the selected HAPLOTYPE paths reference paths.
    bdsg::ReferencePathOverlayHelper ref_overlay_helper;

    CallGraph() = default;
    CallGraph(const CallGraph&) = delete;
    CallGraph& operator=(const CallGraph&) = delete;

    /// Take the candidate alleles from the haplotypes of the GBZ.
    void use_gbz_haplotypes() { gbwt_index = &gbz_graph->gbz.index; }

    /// Read the haplotypes that candidate alleles are taken from from a GBWT file. A file that
    /// cannot be read is a user error, which exits.
    void load_gbwt(const string& filename, const Logger& logger) {
        owned_gbwt = vg::io::VPKG::load_one<gbwt::GBWT>(filename);
        gbwt_index = owned_gbwt.get();
        if (gbwt_index == nullptr) {
            logger.error() << "unable to load GBWT index from file: " << filename << endl;
        }
    }

    /// See the paths named in `paths`, which may be HAPLOTYPE paths, as REFERENCE paths.
    void apply_reference_overlay(const unordered_set<string>& paths) {
        graph = ref_overlay_helper.apply(graph, paths);
    }
};

/**
 * Read the graph named on the command line into `loaded`, with its translation, and apply the
 * overlay that gives the graph path positions or vectorization where the options need them.
 *
 * A graph that cannot be read, or one the options cannot use, is a user error, which exits.
 */
static void load_call_graph(CallGraph& loaded, const CallOptions& opts, int argc, char** argv,
                            const Logger& logger) {
    loaded.graph_filename = get_input_file_name(optind, argc, argv);
    if (opts.show_progress) logger.info() << "Loading graph " << loaded.graph_filename << endl;
    auto input = vg::io::VPKG::try_load_first<GBZGraph, PathHandleGraph>(loaded.graph_filename);
    if (opts.show_progress) logger.info() << "Loaded graph" << endl;
    if (get<0>(input)) {        
        loaded.gbz_graph = std::move(get<0>(input));
        loaded.graph = loaded.gbz_graph.get();
        if (opts.show_progress) logger.info() << "GBZ input detected" << endl;
        if (opts.gbz_paths) {
            if (opts.show_progress) logger.info() << "Restricting search to GBZ haplotypes" << endl;
            loaded.use_gbz_haplotypes();
        } else if (!opts.read_likelihood) {
            // Under --read-likelihood, main_call chooses haplotype enumeration itself once the
            // graph is loaded.
            logger.info() << "You can restrict the search to GBZ haplotypes, "
                          << "often to the benefict of speed and accuracy, with the -z option" << endl;
        }
    } else if (get<1>(input)) {
        loaded.path_handle_graph = std::move(get<1>(input));
        loaded.graph = loaded.path_handle_graph.get();
    } else {
        logger.error() << "Input graph is not a GBZ or path handle graph" << endl;
    }
    if (opts.gbz_paths && !loaded.gbz_graph) {
        logger.error() << "-z can only be used when input graph is in GBZ format" << endl;
    }
    if (opts.gbz_translation && !loaded.gbz_graph) {
        logger.error() << "-O can only be used when input graph is in GBZ format" << endl;
    }
    
    // Read the translation
    if (loaded.gbz_graph.get() != nullptr && opts.gbz_translation) {
        // try to get the translation from the graph
        loaded.translation = make_unique<unordered_map<nid_t, pair<string, size_t>>>();
        *loaded.translation = load_translation_back_map(loaded.gbz_graph->gbz.graph);
        if (loaded.translation->empty()) {
            // not worth keeping an empty translation
            loaded.translation = nullptr;
        }
    }
    if (!opts.translation_file_name.empty()) {
        if (loaded.translation) {
            logger.warn() << "Using translation from -N overrides that in input GBZ "
                          << "(you probably don't want to use -N)" << endl;
        }        
        ifstream translation_file(opts.translation_file_name.c_str());
        loaded.translation = make_unique<unordered_map<nid_t, pair<string, size_t>>>();
        *loaded.translation = load_translation_back_map(*loaded.graph, translation_file);
    }    
    
    // Apply overlays as necessary
    bool need_path_positions = opts.vcf_filename.empty();
    bool need_vectorizable = !opts.pack_filename.empty();
    // When not using GBWT/GBZ, embedded HAPLOTYPE paths are the sample alleles
    bool embedded_haplotype_paths = opts.gbwt_filename.empty() && !loaded.gbz_graph;
    if (opts.show_progress) {
        logger.info() << "Applying overlays if necessary (i.e. input not in XG format)" << endl;
    }
    if (need_path_positions && need_vectorizable) {
        loaded.graph = dynamic_cast<PathHandleGraph*>(loaded.ppv_overlay_helper.apply(loaded.graph, embedded_haplotype_paths));
    } else if (need_path_positions && !need_vectorizable) {
        loaded.graph = dynamic_cast<PathHandleGraph*>(loaded.pp_overlay_helper.apply(loaded.graph, embedded_haplotype_paths));
    } else if (!need_path_positions && need_vectorizable) {
        loaded.graph = dynamic_cast<PathHandleGraph*>(loaded.pv_overlay_helper.apply(loaded.graph));
    }
    if (opts.show_progress) logger.info() << "Applied overlays" << endl;
}

/// The reference paths that vg call reports variants against, and what is known about them.
struct ReferenceSelection {
    /// The length of each base path that a selected path is, or is a subpath of, by base path
    /// name, for the ##contig lines. The selected paths may be subpaths, whose coordinates are
    /// converted to those of their base paths as the VCF is written. A length is the largest end
    /// coordinate of the base path's subpaths, unless -l gives it.
    unordered_map<string, size_t> basepath_length_map;
    // The gRef nesting level of each selected gRef contig, for INFO/CH, by the contig name the VCF
    // uses.
    map<string, int> gref_levels;
    /// The ploidy of each reference path, in the order of the selected paths.
    vector<int> ref_path_ploidies;
};

/**
 * Select the reference paths, from -p, -P or -S or else from the graph's reference paths, and
 * replace `opts.ref_paths` with the paths of the graph that they name. Turn on off-reference
 * nesting where a gRef fragment is selected or --anchors-out is given, and apply an overlay to
 * `loaded` that makes the selected HAPLOTYPE paths reference paths.
 *
 * A selection that names no usable path is a user error, which exits.
 */
static ReferenceSelection select_reference_paths(CallOptions& opts, CallGraph& loaded,
                                                 const Logger& logger) {
    // The graph the paths are selected in, before the overlay at the end.
    PathHandleGraph* graph = loaded.graph;
    ReferenceSelection refs;


    // call doesn't always require path positions .. .don't change that now
    function<size_t(path_handle_t)> compute_path_length = [&] (path_handle_t path_handle) {
        PathPositionHandleGraph* pp_graph = dynamic_cast<PathPositionHandleGraph*>(graph);
        if (pp_graph) {
            return pp_graph->get_path_length(path_handle);
        } else {
            size_t len = 0;
            graph->for_each_step_in_path(path_handle, [&] (step_handle_t step) {
                    len += graph->get_length(graph->get_handle_of_step(step));
                });
            return len;
        }
    };

    // Add each base path name that -P or -S selects to ref_paths, once. The paths of the graph are
    // matched to ref_paths by base name below, so the name of a subpath, such as NAME[offset] for a
    // gref fragment that vg haplotypes clipped, would never match.
    unordered_set<string> selected_base_paths(opts.ref_paths.begin(), opts.ref_paths.end());
    auto select_base_path = [&](const string& path_name) {
        string base_name = Paths::strip_subrange(path_name);
        if (selected_base_paths.insert(base_name).second) {
            opts.ref_paths.push_back(base_name);
        }
    };

    // Prefix given: find all paths matching it
    if (!opts.ref_path_prefixes.empty()) {
        graph->for_each_path_of_sense({PathSense::REFERENCE, PathSense::GENERIC, PathSense::HAPLOTYPE}, [&](const path_handle_t& path_handle) {
            string path_name = graph->get_path_name(path_handle);
            // Never include alt paths in reference paths
            if (Paths::is_alt(path_name)) {
                return;
            }
            for (const auto& prefix : opts.ref_path_prefixes) {
                if (path_name.compare(0, prefix.size(), prefix) == 0) {
                    select_base_path(path_name);
                    break;
                }
            }
        });
        if (opts.ref_paths.empty()) {
            logger.error() << "No non-alt paths found matching prefix(es) (see vg paths --list)" << endl;
        }
    }

    // Sample given: find all non-alt paths matching it
    if (!opts.ref_sample.empty()) {
        graph->for_each_path_of_sample({opts.ref_sample}, [&](path_handle_t path_handle) {
            const string& name = graph->get_path_name(path_handle);
            if (!Paths::is_alt(name)) {
                select_base_path(name);
            }
        });
        if (opts.ref_paths.empty()) {
            logger.error() << "No REFERENCE or HAPLOTYPE paths for sample \"" << opts.ref_sample << "\" found.\n"
                           << "Use vg paths -M to check which paths exist in this graph\n" 
                           << "Also see: https://github.com/vgteam/vg/wiki/Changing-References" << endl;
        }
    }

    // No paths specified: use all reference/generic
    if (opts.ref_paths.empty()) {
        unordered_set<string> ref_sample_names;
        graph->for_each_path_of_sense({PathSense::REFERENCE, PathSense::GENERIC}, [&](path_handle_t path_handle) {
                const string& name = graph->get_path_name(path_handle);
                if (!Paths::is_alt(name)) {
                    string sample_name = graph->get_sample_name(path_handle);                   
                    opts.ref_paths.push_back(name);
                    // keep track of length best we can using maximum coordinate in event of subpaths
                    
                    // TODO: We can get the subrange from the graph but not
                    // the base path name yet, so we do this from the path
                    // name.
                    subrange_t subrange;
                    string base_name = Paths::strip_subrange(name, &subrange);
                    size_t offset = subrange == PathMetadata::NO_SUBRANGE ? 0 : subrange.first;
                    size_t& cur_len = refs.basepath_length_map[base_name];
                    cur_len = max(cur_len, compute_path_length(path_handle) + offset);
                    if (sample_name != PathMetadata::NO_SAMPLE_NAME) {
                        ref_sample_names.insert(sample_name);
                    }
                }
            });
        if (ref_sample_names.size() > 1) {
            auto err_msg = logger.error();
            err_msg << "Multiple reference samples detected: [";
            size_t count = 0;
            for (const string& n : ref_sample_names) {                
                err_msg << n;
                if (++count >= std::min(ref_sample_names.size(), (size_t)5)) {
                    if (ref_sample_names.size() > 5) {
                        err_msg << ", ...";
                    }
                    break;
                } else {
                    err_msg << ", ";
                }
            }
            err_msg << "]. Please use -S to specify a single reference sample "
                    << "or use -p to specify reference paths" << endl;
        }                
    } else {
        // if paths are given, we convert them to subpaths so that ref paths list corresponds
        // to path names in graph.  subpath handling will only be handled when writing the vcf
        // (this way, we add subpath support without changing anything in between)
        vector<string> ref_subpaths;
        unordered_map<string, bool> ref_path_set;
        for (const string& ref_path : opts.ref_paths) {
            ref_path_set[ref_path] = false;
        }
        graph->for_each_path_of_sense({PathSense::REFERENCE, PathSense::GENERIC, PathSense::HAPLOTYPE}, [&](path_handle_t path_handle) {
                const string& name = graph->get_path_name(path_handle);
                subrange_t subrange;
                string base_name = Paths::strip_subrange(name, &subrange);
                size_t offset = subrange == PathMetadata::NO_SUBRANGE ? 0 : subrange.first;
                if (ref_path_set.count(base_name)) {
                    ref_subpaths.push_back(name);
                    // keep track of length best we can
                    if (opts.ref_path_lengths.empty()) {
                        size_t& cur_len = refs.basepath_length_map[base_name];
                        cur_len = max(cur_len, compute_path_length(path_handle) + offset);
                    }
                    ref_path_set[base_name] = true;
                }
            });

        // if we have reference lengths, great!
        // this will be the only way to get a correct header in the presence of supbpaths
        if (!opts.ref_path_lengths.empty()) {
            assert(opts.ref_path_lengths.size() == opts.ref_paths.size());
            for (size_t i = 0; i < opts.ref_paths.size(); ++i) {
                refs.basepath_length_map[opts.ref_paths[i]] = opts.ref_path_lengths[i];
            }
        }

        // Check our paths
        for (const auto& ref_path_used : ref_path_set) {
            if (!ref_path_used.second) {
                logger.error() << "Path \"" << ref_path_used.first 
                               << "\" not found in graph as a non-alt sense (see vg paths -M)\n"
                               << "Also see: https://github.com/vgteam/vg/wiki/Changing-References" << endl;
            }
        }
        
        swap(opts.ref_paths, ref_subpaths);
    }

    // make sure we have some ref paths
    if (opts.ref_paths.empty()) {
        logger.error() << "No reference paths found. "
                       << "Paths must be REFERENCE or GENERIC sense (see vg paths -M)\n"
                       << "Alternatively, use --ref-path, --path-prefix, or --ref-sample to force a HAPLOTYPE path to be treated as a reference\n"
                       << "Also see: https://github.com/vgteam/vg/wiki/Changing-References" << endl;
    }

    for (const string& ref_path : opts.ref_paths) {
        // Only a fragment counts. The gref copy of a base contig is the reference under another
        // name, and gives no chain a contig of its own. A clipped fragment is a subpath, so its
        // name ends in [offset].
        if (GrefCover::is_gref_name(Paths::strip_subrange(ref_path))) {
            opts.off_ref_nesting = true;
            if (opts.show_progress) {
                logger.info() << "gref reference selected: descending into chains the reference "
                              << "does not cross, and reporting them against their gref contig"
                              << endl;
            }
            break;
        }
    }

    // Off-reference chains have anchors even without VCF records, so --anchors-out turns their
    // genotyping on unless --no-off-ref-nesting is given.
    if (!opts.anchors_out.empty() && !opts.is_explicit("off-ref-nesting")) {
        opts.off_ref_nesting = true;
        if (opts.show_progress) {
            logger.info() << "anchors requested: descending into chains the reference does not "
                          << "cross, which have no VCF record but do have anchors" << endl;
        }
    }

    if (opts.off_ref_nesting && graph != nullptr) {
        refs.gref_levels = gref_contig_levels(*graph, opts.ref_paths);
        if (opts.show_progress && !refs.gref_levels.empty()) {
            map<int, size_t> hist;
            for (const auto& [contig, level] : refs.gref_levels) {
                ++hist[level];
            }
            auto& l = logger.info() << "gref nesting levels:";
            for (const auto& [level, count] : hist) {
                l << " " << level << ":" << count;
            }
            l << endl;
        }
    }

    // build table of ploidys
    // Paths which aren't REFERENCE/GENERIC sense that we want to call against
    unordered_set<string> pretend_ref_paths;
    for (const string& ref_path : opts.ref_paths) {
        int path_ploidy = opts.ploidy;
        for (const auto& rule : opts.ploidy_rules) {
            if (std::regex_match(ref_path, rule.first)) {
                path_ploidy = rule.second;
                break;
            }
        }
        // The callers only implement ploidy 1 and 2. main_call checks -d for this once the graph
        // is loaded, and this checks each -R rule, since an unsupported ploidy would abort in the
        // caller.
        if (path_ploidy != 1 && path_ploidy != 2) {
            logger.error() << "ploidy " << path_ploidy << " assigned to path \"" << ref_path
                           << "\" by -R/--ploidy-regex must be 1 or 2" << endl;
        }
        refs.ref_path_ploidies.push_back(path_ploidy);

        if (graph->get_sense(graph->get_path_handle(ref_path)) == PathSense::HAPLOTYPE) {
            pretend_ref_paths.emplace(ref_path);
        }
    }

    // Use an overlay so that all ref paths are treated as refs
    if (!pretend_ref_paths.empty()) {
        if (opts.show_progress) logger.info() << "Applying overlay to treat HAPLOTYPE paths as REFERENCE" << endl;
        loaded.apply_reference_overlay(pretend_ref_paths);
    }
    return refs;
}

/// Get the first and the last node of each reference path other than a gRef fragment, each with
/// the name of its path: the nodes the snarl search weights to be snarl boundaries.
static vector<pair<string, nid_t>> reference_end_nodes(const CallOptions& opts,
                                                       const PathHandleGraph* graph) {
    vector<pair<string, nid_t>> ends;
    for (const string& refpath_name : opts.ref_paths) {
        // Skip gref fragments, clipped or not (they shouldn't influence snarl decomposition)
        if (GrefCover::is_gref_name(Paths::strip_subrange(refpath_name))) {
            continue;
        }
        path_handle_t refpath_handle = graph->get_path_handle(refpath_name);
        ends.emplace_back(refpath_name, graph->get_id(graph->get_handle_of_step(graph->path_begin(refpath_handle))));
        ends.emplace_back(refpath_name, graph->get_id(graph->get_handle_of_step(graph->path_back(refpath_handle))));
    }
    return ends;
}

/// Load the snarls from -r, or else find them in `graph`, with the ends of the reference paths
/// other than gRef fragments weighted to be snarl boundaries.
static unique_ptr<SnarlManager> find_call_snarls(const CallOptions& opts, PathHandleGraph* graph,
                                                const Logger& logger) {
    unique_ptr<SnarlManager> snarl_manager;
    if (!opts.snarl_filename.empty()) {
        ifstream snarl_file(opts.snarl_filename.c_str());
        if (opts.show_progress) logger.info() << "Loading snarls from " << opts.snarl_filename << endl;
        snarl_manager = vg::io::VPKG::load_one<SnarlManager>(snarl_file);
        if (opts.show_progress) logger.info() << "Loaded snarls" << endl;
    } else {
        if (opts.show_progress) logger.info() << "Computing snarls" << endl;
        std::unordered_map<nid_t, size_t> extra_node_weight;
        constexpr size_t EXTRA_WEIGHT = 10000000000;
        for (const auto& [refpath_name, node] : reference_end_nodes(opts, graph)) {
            extra_node_weight[node] += EXTRA_WEIGHT;
        }
        IntegratedSnarlFinder finder(*graph, extra_node_weight);
        // The decomposition happens in find_snarls_parallel(), so we report after it.
        snarl_manager = unique_ptr<SnarlManager>(new SnarlManager(std::move(finder.find_snarls_parallel())));
        if (opts.show_progress) logger.info() << "Computed snarls" << endl;
    }
    return snarl_manager;
}

/**
 * Load the distance index of --dist-name, whose snarls the read-likelihood caller reads in place
 * of those `find_call_snarls` finds. They are the same snarls where the index was made from the
 * same graph with the same nodes weighted (`reference_end_nodes`), as vg index -j weights the
 * ends of the paths that -P names, or the nodes -w names.
 *
 * An index whose nodes are not those of `graph` was made from another graph, which is a user
 * error and exits. One that has an end of a reference path inside a snarl is warned of: its
 * snarls are those vg call finds only if the index was made with that end weighted.
 */
static unique_ptr<SnarlDistanceIndex> load_call_snarl_index(const CallOptions& opts,
                                                            const PathHandleGraph* graph,
                                                            const Logger& logger) {
    if (opts.show_progress) logger.info() << "Loading snarls from distance index " << opts.dist_filename << endl;
    unique_ptr<SnarlDistanceIndex> snarl_index = vg::io::VPKG::load_one<SnarlDistanceIndex>(opts.dist_filename);
    // The index has the graph's nodes if each of its nodes is in the graph and it has as many.
    // Asking the index for each node of the graph would not do: has_node() reads past the index's
    // own nodes for an ID above their range, and finds something there.
    vector<net_handle_t> top_level;
    snarl_index->for_each_child(snarl_index->get_root(), [&](const net_handle_t& child) {
        top_level.push_back(child);
        return true;
    });
    std::atomic<size_t> index_nodes(0);
    std::atomic<size_t> foreign_nodes(0);
#pragma omp parallel for schedule(dynamic, 1)
    for (size_t i = 0; i < top_level.size(); i++) {
        size_t nodes = 0;
        size_t foreign = 0;
        snarl_index->traverse_decomposition_helper(top_level[i],
            [](const net_handle_t&) { return true; },
            [](const net_handle_t&) { return true; },
            [&](const net_handle_t& node) {
                ++nodes;
                if (!graph->has_node(snarl_index->node_id(node))) {
                    ++foreign;
                }
                return true;
            });
        index_nodes += nodes;
        foreign_nodes += foreign;
    }
    if (foreign_nodes > 0 || index_nodes != graph->get_node_count()) {
        logger.error() << "the distance index " << opts.dist_filename << " was made from another "
                       << "graph: of its " << index_nodes << " nodes, " << foreign_nodes
                       << (foreign_nodes == 1 ? " is" : " are") << " not in the graph, which has "
                       << graph->get_node_count() << " nodes" << endl;
    }
    for (const auto& [refpath_name, node] : reference_end_nodes(opts, graph)) {
        // A node's parent is its chain, and a top-level chain's parent is the root.
        const net_handle_t chain =
            snarl_index->get_parent(snarl_index->get_net(graph->get_handle(node), graph));
        if (!snarl_index->is_root(snarl_index->get_parent(chain))) {
            logger.warn() << "node " << node << ", an end of reference path " << refpath_name
                          << ", is inside a snarl of the distance index " << opts.dist_filename
                          << ": unless the index was made with the ends of the reference paths "
                          << "weighted (vg index -j with -P or -w), its sites are not those vg "
                          << "call finds itself" << endl;
        }
    }
    if (opts.show_progress) logger.info() << "Loaded snarls" << endl;
    return snarl_index;
}

/// The read support from a pack file (-k), which the support-based genotypers read and which
/// candidate alleles can be found from by flow.
struct PackSupport {
    unique_ptr<Packer> packer;
    unique_ptr<TraversalSupportFinder> support_finder;
    /// The read depth along the reference paths, which the Poisson caller reads.
    vg::algorithms::BinnedDepthIndex depth_index;
};

/// Load the pack file (-k) into `support`, and make the finder of each traversal's support from it.
static void load_pack_support(PackSupport& support, const CallOptions& opts, PathHandleGraph* graph,
                              SnarlManager& snarl_manager, const Logger& logger) {
    // Load our packed supports (they must have come from vg pack on graph)
    support.packer = unique_ptr<Packer>(new Packer(graph));
    if (opts.show_progress) logger.info() << "Loading pack file " << opts.pack_filename << endl;
    support.packer->load_from_file(opts.pack_filename);
    if (opts.show_progress) logger.info() << "Loaded pack file" << endl;
    if (opts.bottom_up) {
        // Make a nested packed traversal support finder (required by NestedFlowCaller)
        support.support_finder.reset(new NestedCachedPackedTraversalSupportFinder(*support.packer, snarl_manager));
    } else {
        // Make a packed traversal support finder (using cached version important for
        // poisson caller)
        support.support_finder.reset(new CachedPackedTraversalSupportFinder(*support.packer, snarl_manager));
    }

    // need to use average support when genotyping as small differences in between sample and graph
    // will lead to spots with 0-support, espeically in and around SVs. 
    support.support_finder->set_support_switch_threshold(avg_trav_threshold, avg_node_threshold);

    // upweight breakpoint edges even when taking average support otherwise
    support.support_finder->set_min_bp_edge_override(opts.expect_bp_edges);
}

/// Make the support-based genotyper: the Poisson caller, or with -B the ratio caller, which read
/// the support in `support`.
static unique_ptr<SupportBasedSnarlCaller> make_support_caller(PackSupport& support,
                                                               const CallOptions& opts,
                                                               PathHandleGraph* graph,
                                                               SnarlManager& snarl_manager,
                                                               const SupportThresholds& thresholds,
                                                               const Logger& logger) {
    // todo: toggle between min / average (or thresholds) via command line
    SupportBasedSnarlCaller* packed_caller = nullptr;
    if (opts.ratio_caller == false) {
        // Make a depth index
        if (opts.show_progress) logger.info() << "Computing coverage statistics" << endl;
        support.depth_index = vg::algorithms::binned_packed_depth_index(*support.packer, opts.ref_paths, min_depth_bin_width, max_depth_bin_width,
                                                                        depth_scale_fac, 0, true, true);
        if (opts.show_progress) logger.info() << "Computed coverage statistics" << endl;
        // Make a new-stype probablistic caller
        auto poisson_caller = new PoissonSupportSnarlCaller(*graph, snarl_manager, *support.support_finder, support.depth_index,
                                                            //todo: qualities need to be used better in conjunction with
                                                            //expected depth.
                                                            //packer->has_qualities());
                                                            false);

        // Pass the errors through
        poisson_caller->set_baseline_error(thresholds.baseline_error_small, thresholds.baseline_error_large);

        packed_caller = poisson_caller;
    } else {
        // Make an old-style ratio support caller
        auto ratio_caller = new RatioSupportSnarlCaller(*graph, snarl_manager, *support.support_finder);
        if (thresholds.het_bias >= 0) {
            ratio_caller->set_het_bias(thresholds.het_bias, thresholds.ref_het_bias);
        }
        packed_caller = ratio_caller;
    }
    if (thresholds.min_allele_support >= 0) {
        packed_caller->set_min_supports(thresholds.min_allele_support, thresholds.min_allele_support, thresholds.min_site_support);
    }
    return unique_ptr<SupportBasedSnarlCaller>(packed_caller);
}

/// Make the writer of GAF output (-G, -T) to standard output, with the header lines that name the
/// graph when it is a GBZ.
static unique_ptr<AlignmentEmitter> make_gaf_emitter(const CallGraph& loaded) {
    unique_ptr<AlignmentEmitter> alignment_emitter =
        vg::io::get_non_hts_alignment_emitter("-", "GAF", {}, vg::get_thread_count(), loaded.graph);
    // TODO: There should be a general function for emitting headers. See giraffe_main.cpp.
    io::GafAlignmentEmitter* gaf_emitter = dynamic_cast<io::GafAlignmentEmitter*>(alignment_emitter.get());
    if (loaded.gbz_graph.get() != nullptr && gaf_emitter != nullptr) {
        gbwtgraph::GraphName graph_name = loaded.gbz_graph->gbz.graph_name();
        std::vector<std::string> header_lines = graph_name.gaf_header_lines();
        gaf_emitter->emit_header_lines(header_lines);
    }
    return alignment_emitter;
}

/// The VCF that -v genotypes, and the FASTA files its symbolic alleles are read from. The VCF
/// genotyper reads them while it calls.
struct GenotypedVcf {
    vcflib::VariantCallFile variant_file;
    unique_ptr<FastaReference> ref_fasta;
    unique_ptr<FastaReference> ins_fasta;
};

/// Open the VCF of -v and its FASTA files into `genotyped`, and make the caller that genotypes its
/// variants with `snarl_caller`. A VCF that cannot be opened is a user error, which exits.
static unique_ptr<GraphCaller> make_vcf_genotyper(GenotypedVcf& genotyped, const CallOptions& opts,
                                                  PathHandleGraph* graph,
                                                  SupportBasedSnarlCaller& snarl_caller,
                                                  SnarlManager& snarl_manager,
                                                  const vector<int>& ref_path_ploidies,
                                                  AlignmentEmitter* alignment_emitter,
                                                  const Logger& logger) {
    // Genotype the VCF
    genotyped.variant_file.parseSamples = false;
    genotyped.variant_file.open(opts.vcf_filename);
    if (!genotyped.variant_file.is_open()) {
        logger.error() << "could not open " << opts.vcf_filename << endl;
    }

    // load up the fasta
    if (!opts.ref_fasta_filename.empty()) {
        genotyped.ref_fasta = unique_ptr<FastaReference>(new FastaReference);
        genotyped.ref_fasta->open(opts.ref_fasta_filename);
    }
    if (!opts.ins_fasta_filename.empty()) {
        genotyped.ins_fasta = unique_ptr<FastaReference>(new FastaReference);
        genotyped.ins_fasta->open(opts.ins_fasta_filename);
    }

    return unique_ptr<GraphCaller>(new VCFGenotyper(*graph, snarl_caller,
                                                    snarl_manager, genotyped.variant_file,
                                                    opts.sample_name, opts.ref_paths, ref_path_ploidies,
                                                    genotyped.ref_fasta.get(),
                                                    genotyped.ins_fasta.get(),
                                                    alignment_emitter,
                                                    opts.traversals_only,
                                                    opts.gaf_output,
                                                    opts.trav_padding));
}

/**
 * Make the finder of each site's candidate alleles: from the haplotypes of the GBZ (-z) or of a
 * GBWT (-g) that `loaded` holds, or else by flow through the read support of `support_finder`,
 * looking at up to `max_yens_traversals` traversals.
 *
 * Flow without read support is a user error, which exits.
 */
static unique_ptr<TraversalFinder> make_traversal_finder(const CallGraph& loaded, const CallOptions& opts,
                                                         TraversalSupportFinder* support_finder,
                                                         size_t max_yens_traversals,
                                                         const Logger& logger) {
    // flow caller can take any kind of traversal finder.  two are supported for now:
    if (!opts.gbwt_filename.empty() || opts.gbz_paths) {
        // GBWT traversals
        return unique_ptr<TraversalFinder>(new GBWTTraversalFinder(*loaded.graph, *loaded.gbwt_index));
    }
    // Flow traversals (Yen's algorithm)
    if (!support_finder) {
        logger.error() << "finding candidate alleles by flow needs read support from a pack "
                       << "file (-k)" << endl;
    }

    // todo: do we ever want to toggle in min-support?
    PathHandleGraph* graph = loaded.graph;
    function<double(handle_t)> node_support = [support_finder, graph] (handle_t h) {
        return support_finder->support_val(support_finder->get_avg_node_support(graph->get_id(h)));
    };

    function<double(edge_t)> edge_support = [support_finder] (edge_t e) {
        return support_finder->support_val(support_finder->get_edge_support(e));
    };

    // create the flow traversal finder
    // A site longer than the average support threshold is searched by average flow too.
    return make_unique<FlowTraversalFinder>(*graph, max_yens_traversals, node_support, edge_support,
                                            opts.max_allele_len, avg_trav_threshold);
}

/**
 * Make the support-based caller that finds candidate alleles with `traversal_finder` and genotypes
 * them with `snarl_caller`: a FlowCaller, which with --top-down genotypes nested snarls after their
 * parents, or with --bottom-up a NestedFlowCaller.
 */
static unique_ptr<GraphCaller> make_flow_caller(const CallOptions& opts, PathHandleGraph* graph,
                                               SupportBasedSnarlCaller& snarl_caller,
                                               SnarlManager& snarl_manager,
                                               TraversalFinder& traversal_finder,
                                               const vector<int>& ref_path_ploidies,
                                               AlignmentEmitter* alignment_emitter) {
    if (opts.top_down) {
        // Use FlowCaller with nested mode enabled (top-down genotype propagation)
        return unique_ptr<GraphCaller>(new FlowCaller(*dynamic_cast<PathPositionHandleGraph*>(graph),
                                                      snarl_caller,
                                                      snarl_manager,
                                                      opts.sample_name, traversal_finder, opts.ref_paths, opts.ref_path_offsets,
                                                      ref_path_ploidies,
                                                      alignment_emitter,
                                                      opts.traversals_only,
                                                      opts.gaf_output,
                                                      opts.trav_padding,
                                                      opts.genotype_snarls,
                                                      make_pair(opts.min_allele_len, opts.max_allele_len),
                                                      true,  // nested mode enabled
                                                      opts.star_allele));
    }
    if (opts.bottom_up) {
        // Use NestedFlowCaller (bottom-up snarl merging, original nested algorithm)
        return unique_ptr<GraphCaller>(new NestedFlowCaller(*dynamic_cast<PathPositionHandleGraph*>(graph),
                                                            snarl_caller,
                                                            snarl_manager,
                                                            opts.sample_name, traversal_finder, opts.ref_paths, opts.ref_path_offsets,
                                                            ref_path_ploidies,
                                                            alignment_emitter,
                                                            opts.traversals_only,
                                                            opts.gaf_output,
                                                            opts.trav_padding,
                                                            opts.genotype_snarls));
    }
    return unique_ptr<GraphCaller>(new FlowCaller(*dynamic_cast<PathPositionHandleGraph*>(graph),
                                                  snarl_caller,
                                                  snarl_manager,
                                                  opts.sample_name, traversal_finder, opts.ref_paths, opts.ref_path_offsets,
                                                  ref_path_ploidies,
                                                  alignment_emitter,
                                                  opts.traversals_only,
                                                  opts.gaf_output,
                                                  opts.trav_padding,
                                                  opts.genotype_snarls,
                                                  make_pair(opts.min_allele_len, opts.max_allele_len)));
}

/// Declare the contigs of `vcf_out`: the base paths of `basepath_length_map`, by the names the
/// records have in their CHROM column, with their lengths, or with the lengths the VCF being
/// genotyped gives where `vcf_genotyper` is not null.
static void set_vcf_contigs(SortedVCFWriter& vcf_out,
                            const unordered_map<string, size_t>& basepath_length_map,
                            const VCFGenotyper* vcf_genotyper) {
    vector<string> contig_names;
    vector<size_t> contig_lengths;
    for (const auto& [path_name, length] : basepath_length_map) {
        // Use the locus name (eg "chrI") to match what SiteEmitter::emit()
        // writes to the CHROM column in data lines
        string contig_name = PathMetadata::parse_locus_name(path_name);
        contig_names.push_back(contig_name != PathMetadata::NO_LOCUS_NAME ? contig_name
                                                                         : path_name);
        contig_lengths.push_back(length);
    }
    if (vcf_genotyper != nullptr) {
        // The VCF being genotyped gives the lengths of its contigs.
        contig_lengths = vcf_genotyper->contig_lengths(contig_names);
    }
    vector<SortedVCFWriter::ReferenceContig> contigs;
    for (size_t i = 0; i < contig_names.size(); ++i) {
        contigs.push_back({contig_names[i], contig_lengths[i]});
    }
    vcf_out.set_contigs(std::move(contigs), true);
}

int main_call(int argc, char** argv) {
    Logger logger("vg call");

    CallOptions opts = parse_call_options(argc, argv, logger);

    if (argc <= 2) {
        help_call(argv);
        return 1;
    }

    SupportThresholds thresholds = parse_support_thresholds(opts, logger);
    check_call_options(opts, logger);

    // With -T the candidate traversals are themselves the output, and none of them has to be
    // genotyped, so we can afford to look for more of them.
    const size_t max_yens_traversals = opts.traversals_only ? 100 : 50;

    // The sample's ploidy by region, if --ploidy-preset or --ploidy-bed gives it. We read it before
    // loading the graph, so that a misspelled preset name or a malformed BED fails quickly.
    optional<PloidyRegions> ploidy_regions;
    if (opts.ploidy_preset.has_value()) {
        ploidy_regions = PloidyRegions::preset(*opts.ploidy_preset);
    } else if (!opts.ploidy_bed_filename.empty()) {
        ploidy_regions = PloidyRegions(opts.ploidy_bed_filename);
    }

    check_cluster_options(opts, logger);

    // A call frees large structures as it goes (the snarl finder's, the reads of each pass), and later steps do not
    // always reuse that memory. Hand it back to the system in the background, so it stops counting against the run
    // instead of adding to the next step's peak. This is turned on here, and not as an allocator default for all of
    // vg, so that it applies to vg call only: the other vg commands keep the allocator's behaviour they have now.
    AllocatorConfig::set_background_purging(true);

    // Read the graph.
    CallGraph loaded;
    load_call_graph(loaded, opts, argc, argv, logger);
    
    // Check our offsets
    if (opts.ref_path_offsets.size() != 0 && opts.ref_path_offsets.size() != opts.ref_paths.size()) {
        logger.error() << "when using -o, the same number of paths must be given with -p" << endl;
    }
    if (!opts.ref_path_offsets.empty() && !opts.vcf_filename.empty()) {
        logger.error() << "-o cannot be used with -v" << endl;
    }
    // Check our ref lengths
    if (opts.ref_path_lengths.size() != 0 && opts.ref_path_lengths.size() != opts.ref_paths.size()) {
        logger.error() << "when using -l, the same number of paths must be given with -p" << endl;
    }
    // Check bias option
    if (!opts.bias_string.empty() && !opts.ratio_caller) {
        logger.error() << "-b can only be used with -B" << endl;
    }
    // Check ploidy option
    if (opts.ploidy < 1 || opts.ploidy > 2) {
        logger.error() << "ploidy (-d) must be either 1 or 2" << endl;
    }
    if (opts.ratio_caller == true && opts.ploidy != 2) {
        logger.error() << "ploidy (-d) must be 2 when using ratio caller (-B)" << endl;
    }
    if (opts.legacy == true && opts.ploidy != 2) {
        logger.error() << "ploidy (-d) must be 2 when using legacy caller (--legacy)" << endl;
    }
    if (!opts.vcf_filename.empty() && !opts.gbwt_filename.empty()) {
        logger.error() << "GBWT (-g) cannot be used when genotyping VCF (-v)" << endl;
    }
    if (opts.legacy == true && !opts.gbwt_filename.empty()) {
        logger.error() << "GBWT (-g) cannot be used with legacy caller (--legacy)" << endl;
    }
    if (opts.gbz_paths && !opts.gbwt_filename.empty()) {
        logger.error() << "GBWT (-g) cannot be used with GBZ graph (-z): choose one or the other" << endl;
    }

    check_read_likelihood_options(opts, logger);

    // Under --read-likelihood on a GBZ, take candidate alleles from the GBZ's haplotypes by default,
    // as -z does, rather than from read support. This needs no pack file, but it can only offer
    // alleles that some haplotype carries. --enumerate-support turns it off.
    if (opts.read_likelihood && !opts.gbz_paths && !opts.enumerate_support && loaded.gbz_graph &&
        opts.gbwt_filename.empty()) {
        // A GBZ may carry only reference paths, which would offer nothing but the reference
        // allele, so we only choose this automatically with at least two haplotypes. An
        // explicit -z uses the haplotypes regardless.
        size_t panel = count_panel_haplotypes(*loaded.gbz_graph);
        if (panel >= 2) {
            opts.gbz_paths = true;
            loaded.use_gbz_haplotypes();
            if (opts.show_progress) {
                logger.info() << "Enumerating alleles from the " << panel
                              << " GBZ panel haplotypes (default under --read-likelihood; "
                              << "--enumerate-support to enumerate from read support instead)"
                              << endl;
            }
            if (!opts.pack_filename.empty()) {
                // Only support-based enumeration uses the pack file.
                logger.warn() << "-k/--pack is unused when alleles come from the haplotype "
                              << "panel; pass --enumerate-support to enumerate from read "
                              << "support and use it" << endl;
            }
        } else {
            logger.warn() << "GBZ carries " << panel << " panel haplotype(s), too few to "
                             << "enumerate alleles from; falling back to support-based "
                             << "enumeration, which needs -k/--pack" << endl;
        }
    }
    if (opts.enumerate_support && opts.is_explicit("gbz")) {
        logger.error() << "--enumerate-support and -z/--gbz select different allele "
                       << "enumeration strategies: choose one or the other" << endl;
    }
    if (opts.enumerate_support && !opts.gbwt_filename.empty()) {
        logger.error() << "--enumerate-support and -g/--gbwt select different allele "
                       << "enumeration strategies: choose one or the other" << endl;
    }

    // The linkage model needs --read-likelihood, haplotypes to enumerate alleles from (-z or -g)
    // and a positive --linkage-weight. We check this before the likelihood calculator is built,
    // so that the calculator does not collect read-phasing evidence that nothing will use. A GBWT
    // with too few haplotypes is found only once it is loaded, before the callers are built.
    if (const bool haplotypes_given = loaded.gbwt_index != nullptr || !opts.gbwt_filename.empty();
        !(opts.read_likelihood && haplotypes_given && opts.linkage.weight > 0.0)) {
        refuse_phase_dependents(opts, "and the linkage model needs reads (--gam, --gaf-reads or "
                                "--gaf-base), haplotype enumeration (-z or -g) and a "
                                "--linkage-weight above 0", logger);
    }

    check_read_scores(opts, logger);

    // Validation: -A, --top-down, and --bottom-up are mutually exclusive
    if (int nested_mode_count = (opts.all_snarls ? 1 : 0) + (opts.top_down ? 1 : 0) + (opts.bottom_up ? 1 : 0);
        nested_mode_count > 1) {
        logger.error() << "-A, --top-down, and --bottom-up are mutually exclusive" << endl;
    }

    // Validation for nested calling options
    if (opts.star_allele && !opts.top_down) {
        logger.error() << "-Y/--star-allele requires --top-down mode" << endl;
    }

    ReferenceSelection refs = select_reference_paths(opts, loaded, logger);

    // The output graph is the input GBZ with a new sample, which it must not have already.
    if (!opts.graph_out.graph_path.empty() || !opts.graph_out.gaf_path.empty()) {
        if (!loaded.gbz_graph || loaded.gbwt_index != &loaded.gbz_graph->gbz.index) {
            logger.error() << "--graph-out and --gaf-out need a GBZ whose haplotypes are the panel" << endl;
        }
        const gbwt::Metadata& metadata = loaded.gbz_graph->gbz.index.metadata;
        if (metadata.hasSampleNames()
            && metadata.sample(opts.sample_name + ".vgcall") < metadata.samples()) {
            logger.error() << "the graph already has sample " << opts.sample_name << ".vgcall" << endl;
        }
    }

    // Load or compute the snarls. With --dist-name they are a distance index's, which only the
    // read-likelihood caller can read, and no SnarlManager is made.
    unique_ptr<SnarlManager> snarl_manager;
    unique_ptr<SnarlDistanceIndex> snarl_index;
    if (!opts.dist_filename.empty()) {
        snarl_index = load_call_snarl_index(opts, loaded.graph, logger);
    } else {
        snarl_manager = find_call_snarls(opts, loaded.graph, logger);
    }

    // The read-likelihood caller, and what it reads from. Every setting is decided before the callers
    // are built, so that each is built as it will run.
    ReadLikelihoodCaller rl;
    // The read-likelihood genotyper can run without a pack file if allele enumeration needs no
    // support either. GBWTTraversalFinder enumerates from haplotypes, while FlowTraversalFinder
    // needs node and edge support.
    bool gbwt_enumeration = !opts.gbwt_filename.empty() || opts.gbz_paths;
    // Read the haplotypes of -g now, since the linkage model is decided from them before the
    // callers are built.
    if (!opts.gbwt_filename.empty()) {
        loaded.load_gbwt(opts.gbwt_filename, logger);
    }
    // By default, snarls have no size cap when the read-likelihood genotyper takes alleles from
    // haplotypes. Everywhere else they are capped at 10000 edges, which keeps Yen's traversal
    // search off very large snarls.
    if (!opts.is_explicit("max-snarl-edges")) {
        opts.max_snarl_edges_opt = (opts.read_likelihood && gbwt_enumeration) ? 0 : 10000;
    }
    rl.settings.max_snarl_edges = opts.max_snarl_edges_opt;
    resolve_read_likelihood_settings(rl, opts, loaded.gbwt_index, loaded.graph_filename, logger);

    // The support-based genotyper, without --read-likelihood.
    unique_ptr<SupportBasedSnarlCaller> snarl_caller;
    PackSupport support;
    bool support_free = opts.read_likelihood && opts.pack_filename.empty();

    if (!opts.pack_filename.empty()) {
        load_pack_support(support, opts, loaded.graph, *snarl_manager, logger);
    }
    if (opts.read_likelihood) {
        build_read_likelihood_genotyper(rl, opts, loaded.graph, logger);
    } else if (!opts.pack_filename.empty()) {
        snarl_caller = make_support_caller(support, opts, loaded.graph, *snarl_manager, thresholds,
                                           logger);
    }

    // Running without a pack file is only sound where nothing consults support.
    if (support_free && !gbwt_enumeration) {
        logger.error() << read_path(opts) << " without -k/--pack requires haplotype-based allele "
                       << "enumeration (-g/--gbwt or -z/--gbz); support-based enumeration needs "
                       << "a pack file" << endl;
    }

    unique_ptr<AlignmentEmitter> alignment_emitter;
    if (opts.gaf_output) {
        alignment_emitter = make_gaf_emitter(loaded);
    }

    // Every run without --read-likelihood calls through a GraphCaller, and every run with it
    // through the MultiPassCaller of `rl`.
    unique_ptr<GraphCaller> graph_caller;
    unique_ptr<TraversalFinder> traversal_finder;
    GenotypedVcf genotyped_vcf;

    if (!opts.vcf_filename.empty()) {
        graph_caller = make_vcf_genotyper(genotyped_vcf, opts, loaded.graph, *snarl_caller,
                                          *snarl_manager, refs.ref_path_ploidies,
                                          alignment_emitter.get(), logger);
    } else if (opts.legacy) {
        // de-novo caller (port of the old vg call code, which requires a support based caller)
        graph_caller.reset(new LegacyCaller(*dynamic_cast<PathPositionHandleGraph*>(loaded.graph),
                                            *snarl_caller, *snarl_manager, opts.sample_name,
                                            opts.ref_paths, opts.ref_path_offsets,
                                            refs.ref_path_ploidies));
    } else {
        traversal_finder = make_traversal_finder(loaded, opts, support.support_finder.get(),
                                                 max_yens_traversals, logger);
        if (opts.read_likelihood) {
            make_multipass_caller(rl, opts, loaded.graph, snarl_manager.get(), snarl_index.get(),
                                  *traversal_finder, refs.ref_path_ploidies, logger);
        } else {
            graph_caller = make_flow_caller(opts, loaded.graph, *snarl_caller, *snarl_manager,
                                            *traversal_finder, refs.ref_path_ploidies,
                                            alignment_emitter.get());
        }
    }

    // The constructors do not take the cap, so we set it on whichever caller was built.
    if (auto* flow_caller = dynamic_cast<FlowCaller*>(graph_caller.get())) {
        flow_caller->set_max_snarl_edges(opts.max_snarl_edges_opt);
    }

    // Where the records go: the writer of whichever caller was built.
    SortedVCFWriter* vcf_out = nullptr;
    if (rl.caller != nullptr) {
        vcf_out = rl.output.get();
    } else if (auto* flow_caller = dynamic_cast<FlowCaller*>(graph_caller.get())) {
        vcf_out = &flow_caller->vcf_writer;
    } else if (auto* nested_caller = dynamic_cast<NestedFlowCaller*>(graph_caller.get())) {
        vcf_out = &nested_caller->vcf_writer;
    } else if (auto* legacy_caller = dynamic_cast<LegacyCaller*>(graph_caller.get())) {
        vcf_out = &legacy_caller->vcf_writer;
    } else if (auto* vcf_genotyper = dynamic_cast<VCFGenotyper*>(graph_caller.get())) {
        vcf_out = &vcf_genotyper->vcf_writer;
    }

    // Give the per-region ploidy, if any, to the caller.
    if (ploidy_regions.has_value()) {
        ploidy_regions->count_misnamed(opts.ref_paths);
        // Match against every reference path of the graph, not only those called, so that a
        // whole-genome table serves a run on one contig.
        vector<string> graph_ref_paths = opts.ref_paths;
        loaded.graph->for_each_path_of_sense({PathSense::REFERENCE, PathSense::GENERIC},
                                             [&](const path_handle_t& path) {
            graph_ref_paths.push_back(loaded.graph->get_path_name(path));
        });
        const string source = opts.ploidy_preset.has_value()
                                  ? "--ploidy-preset " + *opts.ploidy_preset
                                  : "--ploidy-bed " + opts.ploidy_bed_filename;
        ploidy_regions->check_contigs(graph_ref_paths, source, cerr);
        if (rl.caller != nullptr) {
            rl.settings.ploidy_regions = std::move(*ploidy_regions);
        } else {
            graph_caller->set_ploidy_regions(std::move(*ploidy_regions));
        }
    }

    // Write the nesting INFO tags (such as LV and PS) with -A, --top-down or --bottom-up, and
    // when off-reference chains are genotyped. A record on a gref fragment contig lies inside a
    // non-reference allele, and only these tags say so.
    bool nesting_tags = opts.all_snarls || opts.top_down || opts.bottom_up || opts.off_ref_nesting;
    // The snarl tree the nesting tags are read from, for a caller other than the read-likelihood
    // one, which has its own. It is made now so that a unary snarl is refused before calling.
    unique_ptr<SnarlManagerDecomposition> nesting_sites;
    if (nesting_tags && !opts.gaf_output && rl.caller == nullptr) {
        try {
            nesting_sites.reset(new SnarlManagerDecomposition(*snarl_manager, *loaded.graph));
        } catch (const std::invalid_argument&) {
            // The view throws only on a unary snarl, which only the cactus snarl finder makes.
            logger.error() << "the snarls include a unary snarl, which the nesting INFO tags "
                           << "cannot place; find the snarls with vg snarls -A integrated, which "
                           << "makes none" << endl;
        }
    }

    if (!opts.gaf_output) {
        // Init The VCF
        assert(vcf_out != nullptr);
        vcf_out->set_nested(nesting_tags);
        vcf_out->set_gref_levels(std::move(refs.gref_levels));
        vcf_out->set_translation(loaded.translation.get());

        // Merge similar called ALT alleles (-L/--cluster) in the records of each caller that
        // builds its records with a SiteEmitter.
        SiteEmitter* site_emitter = nullptr;
        if (rl.caller != nullptr) {
            site_emitter = &rl.caller->emitter();
        } else if (auto* flow_caller = dynamic_cast<FlowCaller*>(graph_caller.get())) {
            site_emitter = &flow_caller->site_emitter;
        } else if (auto* nested_caller = dynamic_cast<NestedFlowCaller*>(graph_caller.get())) {
            site_emitter = &nested_caller->site_emitter;
        } else if (auto* legacy_caller = dynamic_cast<LegacyCaller*>(graph_caller.get())) {
            site_emitter = &legacy_caller->site_emitter;
        }
        if (site_emitter != nullptr) {
            site_emitter->allele_merge_threshold = opts.cluster_threshold;
            site_emitter->allele_merge_min_len = opts.cluster_min_allele_len;
        }
        // The fields of the read-likelihood caller come before MAT, the field that records merged
        // alleles, and the genotyper's fields come after it.
        if (rl.caller != nullptr) {
            configure_multipass_caller(rl, opts, loaded.graph, loaded.graph_filename,
                                       loaded.gbz_graph.get(), refs.ref_path_ploidies, logger);
        }
        if (opts.cluster_threshold < 1.0) {
            vcf_out->add_info_line(
                "##INFO=<ID=MAT,Number=.,Type=String,Description=\"Merged Allele Traversal: "
                "ALT alleles merged after genotyping by -L/--cluster, as OLD>NEW:SIMILARITY using "
                "pre-merge allele numbers. AD and GL are folded onto the surviving allele and MAD "
                "is recomputed; DP, QUAL, GQ, GP and FILTER are as computed over the pre-merge allele "
                "set. In a nested run this record gives the collapsed view of the site and its "
                "child records the precise one, so they disagree by design.\">");
        }
        if (rl.caller != nullptr) {
            rl.genotyper->add_header_lines(*vcf_out);
        } else {
            snarl_caller->add_header_lines(*vcf_out);
        }
        // The header declares the base paths that select_reference_paths found, by the names the
        // records have in their CHROM column, rather than any path of the graph.
        set_vcf_contigs(*vcf_out, refs.basepath_length_map,
                        dynamic_cast<VCFGenotyper*>(graph_caller.get()));
    }

    if (rl.caller == nullptr) {
        graph_caller->set_show_progress(opts.show_progress);
    }
    
    // Call the graph
    // Determine recursion strategy based on mode:
    // - top_down: the caller handles recursion internally, so RecurseNever
    // - all_snarls (-A): visit every snarl independently, so RecurseAlways
    // - default: only recurse into children of failed snarls, so RecurseOnFail
    GraphCaller::RecurseType recurse_type;
    if (opts.top_down) {
        recurse_type = GraphCaller::RecurseNever;
    } else if (opts.all_snarls) {
        recurse_type = GraphCaller::RecurseAlways;
    } else {
        recurse_type = GraphCaller::RecurseOnFail;
    }

    if (rl.caller != nullptr) {
        call_read_likelihood(rl, opts, recurse_type, logger);
    } else if (!opts.call_chains) {
        // Call each snarl
        if (opts.show_progress) logger.info() << "Calling top-level snarls" << endl;
        graph_caller->call_top_level_snarls(*loaded.graph, recurse_type);
    } else {
        // Attempt to call chains instead of snarls so that the output traversals are longer
        // Todo: this could probably help in some cases when making VCFs too
        if (opts.show_progress) logger.info() << "Calling top-level chains" << endl;
        graph_caller->call_top_level_chains(*loaded.graph, max_chain_edges, max_chain_trivial_travs, recurse_type);
    }

    if (opts.show_progress) logger.info() << "Calling complete" << endl;

    if (!opts.gaf_output) {
        // Output VCF
        assert(vcf_out != nullptr);
        if (opts.show_progress) logger.info() << "Writing VCF Variants" << endl;
        if (rl.caller != nullptr) {
            // The read-likelihood caller places each record among the sites it called, which
            // include its edit sites.
            vcf_out->write_variants(
                cout, &rl.caller->site_decomposition(), loaded.graph,
                [&](const net_handle_t& site) {
                    return rl.caller->record_id_of_site(site);
                });
        } else {
            vcf_out->write_variants(cout, nesting_sites.get(), loaded.graph);
        }
        if (opts.show_progress) logger.info() << "VCF complete" << endl;        
    }

    // Everything is written. Close what is still open and exit without freeing what calling built,
    // which would take minutes on a whole genome.
    // The GAF emitter (-G) holds its last batch of records until it is destroyed.
    alignment_emitter.reset();
    cout.flush();
    // The hard-coded limits that fired, if any did.
    report_limits(cerr);
    if (rl.caller != nullptr && rl.caller->assembly_counts().programs_failed > 0) {
        // The calls are complete but for the alleles these runs would have given.
        logger.error() << "a program run for --assemble-alleles failed "
                       << rl.caller->assembly_counts().programs_failed
                       << " times, as reported above; the sites it was run for are called without"
                       << " its alleles" << endl;
    }
    cerr.flush();
    exit(EXIT_SUCCESS);
}

// Register subcommand
static Subcommand vg_call("call", "call or genotype VCF variants", PIPELINE, 10, main_call);

