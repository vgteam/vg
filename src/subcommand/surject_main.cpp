// surject_main.cpp: define the "vg surject" subcommand, which forces alignments into linear space

#include <omp.h>
#include <unistd.h>
#include <getopt.h>
#include <ctime>

#include <atomic>
#include <optional>
#include <string>
#include <vector>
#include <set>

#include "subcommand.hpp"

#include <bdsg/hash_graph.hpp>
#include <bdsg/overlays/path_position_overlays.hpp>
#include <bdsg/overlays/overlay_helper.hpp>

#include "../vg.hpp"
#include "../xg.hpp"
#include <vg/io/stream.hpp>
#include <vg/io/alignment_io.hpp>
#include <vg/io/vpkg.hpp>
#include "../utility.hpp"
#include "../surjector.hpp"
#include "../mapper.hpp"
#include "../hts_alignment_emitter.hpp"
#include "../multipath_alignment_emitter.hpp"
#include "../crash.hpp"
#include "../watchdog.hpp"


using namespace std;
using namespace vg;
using namespace vg::subcommand; 

void help_surject(char** argv) {
    cerr << "usage: " << argv[0] << " surject -x graph.gbz --read-length [short|long] [options] <aln.gam> >out.gam" << endl
         << "Transforms alignments to be relative to particular paths." << endl
         << endl
         << "options:" << endl
         << "  -x, --xg-name FILE            use this graph or XG index (required)" << endl
         << "  -t, --threads N               number of threads to use" << endl
         << "  -D, --read-length TYPE        read length preset: {short, long}" << endl
         << "  -p, --into-path NAME          surject into this path or its subpaths (may" << endl
         << "                                  repeat)" << endl
         << "                                  default: reference, then non-alt generic" << endl
         << "  -F, --into-paths FILE         surject into path names listed in" << endl
         << "                                  HTSlib sequence dictionary or path list" << endl
         << "                                  FILE" << endl
         << "  -n, --into-ref NAME           surject into this reference assembly" << endl
         << "  -d, --diploid-map NAME        jointly surject placements into a diploid" << endl
         << "                                  assembly NAME" << endl
         << "                                  use -i for consecutive interleaved" << endl
         << "                                  placement pairs" << endl
         << "      --fragment-mean X         paired diploid fragment mean (requires" << endl
         << "                                  --fragment-stdev)" << endl
         << "      --fragment-stdev X        paired diploid fragment standard deviation" << endl
         << "                                  default: learn from confident pairs;" << endl
         << "                                  otherwise score-only" << endl
         << "      --fragment-sample-size N  confident pairs for learning [1000]" << endl
         << "      --fragment-buffer-size N  max read pairs to hold while learning" << endl
         << "                                  fragment lengths [10000]" << endl
         << "  -M, --multimap                include secondary alignments to all" << endl
         << "                                  overlapping paths instead of just primary" << endl
         << "  -G, --gaf-input               input file is GAF instead of GAM" << endl
         << "  -m, --gamp-input              input file is GAMP instead of GAM" << endl
         << "  -c, --cram-output             write CRAM instead of GAM to stdout" << endl
         << "  -b, --bam-output              write BAM instead of GAM to stdout" << endl
         << "  -s, --sam-output              write SAM instead of GAM to stdout" << endl
         << "  -i, --interleaved             input is interleaved paired-ended, so pair" << endl
         << "                                  reads" << endl
         << "                                  when outputting HTS formats (SAM/BAM/CRAM)" << endl
         << "  -U, --force-unpaired          surject reads as unpaired even if they" << endl
         << "                                  appear paired" << endl
         << "  -f, --max-frag-len N          reads with fragment lengths greater than N" << endl
         << "                                  won't be" << endl
         << "                                  marked properly paired in HTS formats." << endl
         << "                                  0 for unlimited. Paired diploid mode" << endl
         << "                                  defaults to" << endl
         << "                                  mean + 6 standard deviations when a" << endl
         << "                                  fragment-length" << endl
         << "                                  model is available; otherwise unlimited." << endl
         << "  -u, --supplementary           divide into supplementary alignments as" << endl
         << "                                  necessary" << endl
         << "  -B, --left-align              attempt to left-align indels" << endl
         << "  -l, --subpath-local           let the multipath mapping surjection produce" << endl
         << "                                  local" << endl
         << "                                  (rather than global) alignments" << endl
         << "  -T, --max-tail-len N          only align up to N bases of read tails" << endl
         << "                                  [10000]" << endl
         << "  -g, --max-graph-scale X       make reads unmapped if alignment target" << endl
         << "                                  subgraph" << endl
         << "                                  size exceeds read length by a factor of X " << endl
         << "                                  (default: " << Surjector::DEFAULT_SUBGRAPH_LIMIT
                                         << " or " << Surjector::SPLICED_DEFAULT_SUBGRAPH_LIMIT << " with -S)" << endl
         << "  -P, --prune-low-cplx          prune short/low complexity anchors in" << endl
         << "                                  realignment" << endl
         << "                                  (on by default for long reads)" << endl
         << "      --no-prune-low-cplx       disable anchor pruning" << endl
         << "  -j, --prune-tail-region       prune anchors lying fully inside" << endl
         << "                                  mapper-declared" << endl
         << "                                  tail regions" << endl
         << "  -I, --max-slide N             look for offset duplicates of anchors up to" << endl
         << "                                  N bp" << endl
         << "                                  away when pruning "
                                     << "(default: " << Surjector::DEFAULT_MAX_SLIDE << ")" << endl
         << "  -a, --max-anchors N           use <= N anchors per target path [unlimited]" << endl
         << "  -S, --spliced                 interpret long deletions against paths" << endl
         << "                                  as spliced alignments" << endl
         << "  -A, --qual-adj                adjust scoring for base qualities, if" << endl
         << "                                  available" << endl
         << "  -E, --extra-gap-cost N        for dynamic programming, add N to the gap" << endl
         << "                                  open cost" << endl
         << "                                  of the 10x-scaled scoring parameters" << endl
         << "  -N, --sample NAME             set this sample name for all reads" << endl
         << "  -R, --read-group NAME         set this read group for all reads" << endl
         << "  -L, --list-all-paths          annotate SAM records with a list of all" << endl
         << "                                  attempted" << endl
         << "                                  re-alignments to paths in SS tag" << endl
         << "  -H, --graph-aln               annotate SAM records with cs-style" << endl
         << "                                  difference string" << endl
         << "                                  of the pre-surjected graph alignment in GR" << endl
         << "                                  tag" << endl
         << "      --off-ref-position        annotate SAM records that become unmapped" << endl
         << "                                  during" << endl
         << "                                  surject with the nearest ref. position in" << endl
         << "                                  the NR tag" << endl
         << "      --tag-secondary-with-unmapped-primary" << endl
         << "                                in HTSlib output, tag the best surjectable" << endl
         << "                                  secondary alignment with YF:i:1 when the" << endl
         << "                                  primary alignment is unmapped" << endl
         << "                                  (input must be GAM collated by read name)" << endl
         << "      --promote-secondary-with-unmapped-primary" << endl
         << "                                like above, and also clear the secondary flag" << endl
         << "                                  of the tagged alignment (exclusive with the" << endl
         << "                                  above)" << endl
         << "  -C, --compression N           level for compression [0-9]" << endl
         << "  -V, --no-validate             skip checking whether alignments plausibly" << endl
         << "                                  are" << endl
         << "                                  against the provided graph" << endl
         << "  -w, --watchdog-timeout N      warn when reads take more than N seconds to" << endl
         << "                                  surject" << endl
         << "  -r, --progress                show progress" << endl
         << "  -h, --help                    print this help message to stderr and exit" << endl;
}

/// If the given alignment doesn't make sense against the given graph (i.e.
/// doesn't agree with the nodes in the graph), print a message and stop the
/// program. Is thread-safe.
static void ensure_alignment_is_for_graph(const Logger& logger, const Alignment& aln, const HandleGraph& graph) {
    AlignmentValidity validity = alignment_is_valid(aln, &graph);
    if (!validity) {
        #pragma omp critical (cerr)
        {
        logger.error() << "Alignment " << aln.name() << " cannot be interpreted against this graph:\n" 
                       << validity.message
                       << "\nMake sure that you are using the same graph that the reads were mapped to!" << endl;
        }
    }
}

/// If the given multipath alignment doesn't make sense against the given graph (i.e.
/// doesn't agree with the nodes in the graph), print a message and stop the
/// program. Is thread-safe.
static void ensure_alignment_is_for_graph(const Logger& logger, const MultipathAlignment& aln, 
                                          const HandleGraph& graph) {
    // For multipath alignments we just check node existence.
    for (auto& subpath : aln.subpath()) {
        for (auto& mapping : subpath.path().mapping()) {
            nid_t node_id = mapping.position().node_id();
            if (!graph.has_node(node_id)) {
                // Something is wrong with this alignment.
                #pragma omp critical (cerr)
                {
                logger.error() << "MultipathAlignment " << aln.name() 
                               << " cannot be interpreted against this graph: node "
                               << node_id << " does not exist!"
                               << "\nMake sure that you are using"
                               << "the same graph that the reads were mapped to!" << endl;
                }
            }
            // TODO: Check edge existence. It's possible to have an alignment
            // have all the nodes but still not really belong to the graph,
            // possibly leading to failures later.
        }
    }
}

/// Returns true if the given alignment seems like it was aligned paired-end,
/// and false otherwise. Should not detect paired-end reads that were aligned
/// single-ended.
static bool smells_paired(const Alignment& aln) {
    // The vg way to find this out is the fragment_prev/fragment_next fields.
    // vg GAF has tags for them
    return aln.has_fragment_prev() ||
           aln.has_fragment_next() ||
           // If an alignment just came in from BAM somehow, this would be set.
           aln.read_paired() ||
           // vg GAF will record a tag that carries this.
           // Maybe some other GAF writer supports this but not next/prev?
           has_annotation(aln, "proper_pair") ||
           // Supplementary alignments might have this instead.
           has_annotation(aln, "mate_info");
}

/// Returns true if the given multipath alignment seems like it was aligned
/// paired-end, and false otherwise. Should not detect paired-end reads that
/// were aligned single-ended.
static bool smells_paired(const MultipathAlignment& mpaln) {
    return has_annotation(mpaln, "fragment_length_distribution") ||
           has_annotation(mpaln, "proper_pair") ||
           has_annotation(mpaln, "mate_info");
}

/// Helper for producing an error message about a read that smells paired when
/// running in single-ended mode.
static void smells_paired_error(const Logger& logger, const string& name) {
    #pragma omp critical (cerr)
    logger.error() << "Read " << name << " seems to have been aligned as a "
                   << "paired-end read. Provide either the -i/--interleaved "
                   << "option (and, ideally, a value for -f/--max-frag-len) "
                   << "to surject as paired-end, or -U/--force-unpaired "
                   << "to surject as single-ended anyway." << endl;
}

/// This is a helper for the cases where we find two alignments
/// that are adjacent in the input but not paired.
static void adjacent_but_not_paired_error(const Logger& logger, const string& name1, const string& name2) {

    #pragma omp critical (cerr)
    logger.error() << "alignments " << name1 << " and " 
                   << name2 << " are adjacent but not paired" << endl;
}

int main_surject(int argc, char** argv) {
    Logger logger("vg surject");

    constexpr int OPT_NO_PRUNE_LOW_CPLX = 1000;
    constexpr int OPT_OFF_REF_POS = 1001;
    constexpr int OPT_FRAGMENT_MEAN = 1002;
    constexpr int OPT_FRAGMENT_STDEV = 1003;
    constexpr int OPT_FRAGMENT_SAMPLES = 1004;
    constexpr int OPT_FRAGMENT_BUFFER = 1005;
    constexpr int OPT_TAG_SECONDARY_WITH_UNMAPPED_PRIMARY = 1006;
    constexpr int OPT_PROMOTE_SECONDARY_WITH_UNMAPPED_PRIMARY = 1007;

    if (argc == 2) {
        help_surject(argv);
        return 1;
    }
    
    string xg_name;
    vector<string> path_names;
    std::unordered_set<std::string> reference_assembly_names;
    string path_file;
    string output_format = "GAM";
    string input_format = "GAM";
    bool diploid_map = false;
    bool spliced = false;
    bool interleaved = false;
    bool force_unpaired = false;
    std::optional<int32_t> max_frag_len;
    optional<double> fragment_mean, fragment_stdev;
    size_t fragment_sample_size = 1000;
    size_t fragment_buffer_size = 10000;
    bool fragment_learning_options = false;
    string sample_name;
    string read_group;
    int compress_level = 9;
    int64_t min_splice_length = 20;
    size_t watchdog_timeout = 10;
    bool subpath_global = true; // force full length alignments in mpmap resolution
    size_t max_tail_len = 10000;
    // This needs to be nullable so that we can use the default for spliced if doing spliced mode.
    std::unique_ptr<double> max_graph_scale;
    bool qual_adj = false;
    int8_t extra_gap_cost = 0;
    std::optional<bool> prune_anchors;
    string read_length;
    int64_t max_slide = Surjector::DEFAULT_MAX_SLIDE;
    size_t max_anchors = std::numeric_limits<size_t>::max(); // As close to unlimited as makes no difference
    bool report_supplementary = false;
    bool annotate_with_all_path_scores = false;
    bool annotate_with_graph_alignment = false;
    bool annotate_off_reference_pos = false;
    bool multimap = false;
    bool validate = true;
    bool show_progress = false;
    bool left_align = false;
    bool prune_tail_region = false;
    bool tag_secondary_with_unmapped_primary = false;
    bool promote_secondary_with_unmapped_primary = false;

    int c;
    optind = 2; // force optind past command positional argument
    while (true) {
        static struct option long_options[] =
        {
            {"help", no_argument, 0, 'h'},
            {"xg-name", required_argument, 0, 'x'},
            {"threads", required_argument, 0, 't'},
            {"into-path", required_argument, 0, 'p'},
            {"into-paths", required_argument, 0, 'F'},
            {"ref-paths", required_argument, 0, 'F'}, // Now an alias for --into-paths
            {"diploid-map", required_argument, 0, 'd'},
            {"into-ref", required_argument, 0, 'n'},
            {"ref-sample", required_argument, 0, 'n'}, // Provide an alias to match Giraffe
            {"subpath-local", no_argument, 0, 'l'},
            {"max-tail-len", required_argument, 0, 'T'},
            {"max-graph-scale", required_argument, 0, 'g'},
            {"multimap", no_argument, 0, 'M'},
            {"gaf-input", no_argument, 0, 'G'},
            {"gamp-input", no_argument, 0, 'm'},
            {"cram-output", no_argument, 0, 'c'},
            {"bam-output", no_argument, 0, 'b'},
            {"sam-output", no_argument, 0, 's'},
            {"interleaved", no_argument, 0, 'i'},
            {"force-unpaired", no_argument, 0, 'U'},
            {"fragment-mean", required_argument, 0, OPT_FRAGMENT_MEAN},
            {"fragment-stdev", required_argument, 0, OPT_FRAGMENT_STDEV},
            {"fragment-sample-size", required_argument, 0, OPT_FRAGMENT_SAMPLES},
            {"fragment-buffer-size", required_argument, 0, OPT_FRAGMENT_BUFFER},
            {"max-frag-len", required_argument, 0, 'f'},
            {"supplementary", no_argument, 0, 'u'},
            {"off-ref-position", no_argument, 0, OPT_OFF_REF_POS},
            {"tag-secondary-with-unmapped-primary", no_argument, 0, OPT_TAG_SECONDARY_WITH_UNMAPPED_PRIMARY},
            {"promote-secondary-with-unmapped-primary", no_argument, 0, OPT_PROMOTE_SECONDARY_WITH_UNMAPPED_PRIMARY},
            {"left-align", no_argument, 0, 'B'},
            {"read-length", required_argument, 0, 'D'},
            {"spliced", no_argument, 0, 'S'},
            {"prune-low-cplx", no_argument, 0, 'P'},
            {"no-prune-low-cplx", no_argument, 0, OPT_NO_PRUNE_LOW_CPLX},
            {"prune-tail-region", no_argument, 0, 'j'},
            {"max-slide", required_argument, 0, 'I'},
            {"max-anchors", required_argument, 0, 'a'},
            {"qual-adj", no_argument, 0, 'A'},
            {"extra-gap-cost", required_argument, 0, 'E'},
            {"sample", required_argument, 0, 'N'},
            {"read-group", required_argument, 0, 'R'},
            {"list-all-paths", no_argument, 0, 'L'},
            {"graph-aln", no_argument, 0, 'H'},
            {"compression", required_argument, 0, 'C'},
            {"no-validate", no_argument, 0, 'V'},
            {"watchdog-timeout", required_argument, 0, 'w'},
            {"progress", no_argument, 0, 'r'},
            {0, 0, 0, 0}
        };

        int option_index = 0;
        c = getopt_long (argc, argv, "h?x:p:F:n:d:lT:g:GmcbsiUf:uBN:R:C:t:D:SPjI:a:AE:LHMVw:r",
                         long_options, &option_index);

        // Detect the end of the options.
        if (c == -1)
            break;

        switch (c)
        {

        case 'x':
            xg_name = require_exists(logger, optarg);
            break;

        case 'p':
            path_names.push_back(optarg);
            break;

        case 'F':
            path_file = require_exists(logger, optarg);
            break;

        case 'd':
            diploid_map = true;
            reference_assembly_names.insert(optarg);
            break;

        case 'n':
            reference_assembly_names.insert(optarg);
            break;
        
        case 'l':
            subpath_global = false;
            break;

        case 'T':
            max_tail_len = parse<size_t>(optarg);
            break;

        case 'g':
            max_graph_scale.reset(new double(parse<double>(optarg)));
            break;

        case 'M':
            multimap = true;
            break;

        case 'G':
            input_format = "GAF";
            break;
                
        case 'm':
            input_format = "GAMP";
            break;
            
        case 'c':
            output_format = "CRAM";
            break;

        case 'b':
            output_format = "BAM";
            break;

        case 's':
            compress_level = -1;
            output_format = "SAM";
            break;

        case 'i':
            interleaved = true;
            break;

        case 'U':
            force_unpaired = true;
            break;

        case OPT_FRAGMENT_MEAN:
            fragment_mean = parse<double>(optarg);
            break;
        case OPT_FRAGMENT_STDEV:
            fragment_stdev = parse<double>(optarg);
            break;
        case OPT_FRAGMENT_SAMPLES:
            fragment_sample_size = parse<size_t>(optarg);
            fragment_learning_options = true;
            break;
        case OPT_FRAGMENT_BUFFER:
            fragment_buffer_size = parse<size_t>(optarg);
            fragment_learning_options = true;
            break;
        case 'f':
            max_frag_len = parse<int32_t>(optarg);
            break;

        case 'u':
            report_supplementary = true;
            break;

        case 'B':
            left_align = true;
            break;
                
        case 'D':
            read_length = optarg;
            break;

        case 'S':
            spliced = true;
            break;

        case 'P':
            prune_anchors = true;
            break;

        case OPT_NO_PRUNE_LOW_CPLX: // --no-prune-low-cplx
            prune_anchors = false;
            break;

        case 'j':
            prune_tail_region = true;
            break;

        case 'I':
            max_slide = parse<int64_t>(optarg);
            break;
            
        case 'a':
            max_anchors = parse<size_t>(optarg);
            break;
            
        case 'A':
            qual_adj = true;
            break;

        case 'E':
            extra_gap_cost = parse<int8_t>(optarg);
            break;

        case 'N':
            sample_name = optarg;
            break;
            
        case 'R':
            read_group = optarg;
            break;
            
        case 'C':
            compress_level = parse<int>(optarg);
            break;
            
        case 'V':
            validate = false;
            break;
            
        case 'w':
            watchdog_timeout = parse<size_t>(optarg);
            break;

        case 'r':
            show_progress = true;
            break;
            
        case 't':
            set_thread_count(logger, optarg);
            break;
                
        case 'L':
            annotate_with_all_path_scores = true;
            break;
            
        case 'H':
            annotate_with_graph_alignment = true;
            break;
            
        case OPT_OFF_REF_POS:
            annotate_off_reference_pos = true;
            break;

        case OPT_TAG_SECONDARY_WITH_UNMAPPED_PRIMARY:
            tag_secondary_with_unmapped_primary = true;
            break;

        case OPT_PROMOTE_SECONDARY_WITH_UNMAPPED_PRIMARY:
            promote_secondary_with_unmapped_primary = true;
            break;

        case 'h':
        case '?':
            help_surject(argv);
            exit(1);
            break;

        default:
            abort ();
        }
    }

    // normalize and apply read length preset
    read_length = to_lower(read_length);
    std::unordered_set<std::string> read_lengths{"long", "short"};
    if (!read_length.empty() && !read_lengths.count(read_length)) {
        logger.error() << "Unrecognized read length preset (--read-length/-D): " << read_length << endl;
    }
    if (!prune_anchors.has_value()) {
        prune_anchors = (read_length == "long");
    }

    // Validate configuration
    if (diploid_map && (input_format == "GAMP" || force_unpaired)) {
        logger.error() << "--diploid-map requires name-grouped GAM/GAF input; "
                       << "GAMP and --force-unpaired are not supported." << endl;
    }
    if ((fragment_mean || fragment_stdev || fragment_learning_options) && !(diploid_map && interleaved)) {
        logger.error() << "Fragment model options require --diploid-map and --interleaved." << endl;
    }
    if (fragment_mean.has_value() && !fragment_stdev.has_value()) {
        logger.error() << "--fragment-mean requires --fragment-stdev." << endl;
    }
    if (fragment_stdev.has_value() && !fragment_mean.has_value()) {
        logger.error() << "--fragment-stdev requires --fragment-mean." << endl;
    }
    if (fragment_mean && (!isfinite(*fragment_mean) || *fragment_mean < 0)) {
        logger.error() << "--fragment-mean must be finite and nonnegative; got "
                       << *fragment_mean << "." << endl;
    }
    if (fragment_stdev && (!isfinite(*fragment_stdev) || *fragment_stdev <= 0)) {
        logger.error() << "--fragment-stdev must be finite and greater than zero; got "
                       << *fragment_stdev << "." << endl;
    }
    if (fragment_sample_size < 2) {
        logger.error() << "--fragment-sample-size must be at least 2; got "
                       << fragment_sample_size << "." << endl;
    }
    if (fragment_buffer_size == 0) {
        logger.error() << "--fragment-buffer-size must be greater than zero." << endl;
    }
    if (max_frag_len && *max_frag_len < 0) {
        logger.error() << "--max-frag-len must be nonnegative." << endl;
    }
    if (!interleaved && max_frag_len.has_value()) {
        logger.error() << "-f/--max-frag-len can only be used with paired-end reads, "
                       << "but -i/--interleaved was not provided." << endl;
    }
    if (interleaved && !diploid_map && !max_frag_len.has_value()) {
        // TODO: Once we get fragment distribution learning, this will be less of a problem. 
        logger.warn() << "Running in paired-end mode without -f/--max-frag-len. "
                      << "Reads will be assumed to be properly paired at any distance!" << endl
                      << "Direct surjection with Giraffe uses a max fragment length of (mean + 6 * stdv)." << endl;
    } 
    if (interleaved && force_unpaired) {
        logger.error() << "Cannot use -U/--force-unpaired and -i/--interleaved at the same time. "
                       << "To surject interleaved reads as unpaired, use just -U/--force-unpaired." << endl;
    }
    if (tag_secondary_with_unmapped_primary && promote_secondary_with_unmapped_primary) {
        logger.error() << "--tag-secondary-with-unmapped-primary and "
                       << "--promote-secondary-with-unmapped-primary are mutually exclusive." << endl;
    }
    if ((tag_secondary_with_unmapped_primary || promote_secondary_with_unmapped_primary) && diploid_map) {
        logger.error() << "Tagging or promoting secondary alignments cannot be combined with --diploid-map, "
                       << "which chooses the primary alignment itself." << endl;
    }
    if ((tag_secondary_with_unmapped_primary || promote_secondary_with_unmapped_primary) && output_format == "GAM") {
        logger.warn() << "Tagging or promoting secondary alignments only has an effect "
                      << "when the output is SAM, BAM, or CRAM; ignoring." << endl;
        tag_secondary_with_unmapped_primary = false;
        promote_secondary_with_unmapped_primary = false;
    }
    if ((tag_secondary_with_unmapped_primary || promote_secondary_with_unmapped_primary) && input_format != "GAM") {
        logger.warn() << "Tagging or promoting secondary alignments is only supported for GAM input, "
                      << "since other formats do not distinguish primary and secondary alignments; ignoring." << endl;
        tag_secondary_with_unmapped_primary = false;
        promote_secondary_with_unmapped_primary = false;
    }

    string file_name = get_input_file_name(optind, argc, argv);

    if (have_input_file(optind, argc, argv)) {
        // We only take one input file.
        logger.error() << "Extra argument provided: "
                       << get_input_file_name(optind, argc, argv, false) << endl;
    }

    // Create a preprocessor to apply read group and sample name overrides in place
    auto set_metadata = [&](Alignment& update) {
        if (!sample_name.empty()) {
            update.set_sample_name(sample_name);
        }
        if (!read_group.empty()) {
            update.set_read_group(read_group);
        }
    };

    PathPositionHandleGraph* xgidx = nullptr;
    unique_ptr<PathHandleGraph> path_handle_graph;
    // If we add an overlay for path position queries, use one optimized for
    // use with reference paths.
    bdsg::ReferencePathOverlayHelper overlay_helper;
    if (!xg_name.empty()) {
        if (show_progress) {
            logger.info() << "Loading graph..." << endl;
        }
        path_handle_graph = vg::io::VPKG::load_one<PathHandleGraph>(xg_name);
        if (show_progress) {
            logger.info() << "Applying overlay..." << endl;
        }
        // Forward any already-selected target path names along as a set when
        // making the overlay, so we will be able to access their steps through
        // the overlay.
        //
        // TODO: bdsg::ReferencePathOverlay needs to become transparent somehow
        // for non-indexed paths.
        xgidx = overlay_helper.apply(path_handle_graph.get(), std::unordered_set<std::string>(path_names.begin(), path_names.end()));
    } else {
        // We need an XG index for the rest of the algorithm
        logger.error() << "XG index (-x) is required for surjection" << endl;
    }
    
    if (show_progress) {
        logger.info() << "Finding paths..." << endl;
    }

    // Get the paths to surject into and their length information, either from
    // the given file, or from the provided list, or from sniffing the graph.
    SequenceDictionary sequence_dictionary = get_sequence_dictionary(path_file, path_names, reference_assembly_names, *xgidx);
    // Clear out path_names so we don't accidentally use it
    path_names.clear();

    // Convert to a set for membership testing 
    unordered_set<path_handle_t> paths;
    paths.reserve(sequence_dictionary.size());
    for (auto& entry : sequence_dictionary) {
        paths.insert(entry.path_handle);
    }

    if (show_progress) {
        logger.info() << "Building Surjector for " << paths.size() << " paths..." << endl;
    }

    // Make a single thread-safe Surjector.
    Surjector surjector(xgidx);
    surjector.adjust_alignments_for_base_quality = qual_adj;
    if (extra_gap_cost != surjector.dp_gap_open_extra_cost) {
        surjector.dp_gap_open_extra_cost = extra_gap_cost;
        // Rebuild the scoring machinery for the parameter change
        surjector.set_alignment_scores(default_score_matrix,
                                       default_gap_open, default_gap_extension,
                                       default_full_length_bonus); 
    }
    surjector.prune_suspicious_anchors = *prune_anchors;
    surjector.prune_tail_region_anchors = prune_tail_region;
    surjector.max_slide = max_slide;
    surjector.max_anchors = max_anchors;
    if (spliced) {
        surjector.min_splice_length = min_splice_length;
        // we have to bump this up to be sure to align most splice junctions
        surjector.max_subgraph_bases_per_read_base = Surjector::SPLICED_DEFAULT_SUBGRAPH_LIMIT;
    }
    else {
        surjector.min_splice_length = numeric_limits<int64_t>::max();
    }
    surjector.max_tail_length = max_tail_len;
    surjector.annotate_with_all_path_scores = annotate_with_all_path_scores;
    surjector.annotate_with_graph_alignment = annotate_with_graph_alignment;
    surjector.annotate_off_reference_pos = annotate_off_reference_pos;
    if (max_graph_scale) {
        // We have an override
        surjector.max_subgraph_bases_per_read_base = *max_graph_scale;
    }
    surjector.choose_band_padding = vg::algorithms::pad_band_min_random_walk(1.0, 2000, 16);
    surjector.report_supplementary = report_supplementary;
    surjector.left_align = left_align;
    surjector.multimap_to_all_paths = multimap;
    surjector.tag_secondary_with_unmapped_primary = tag_secondary_with_unmapped_primary;
    surjector.promote_secondary_with_unmapped_primary = promote_secondary_with_unmapped_primary;
    // Secondaries are only found if the input has each read's alignments together.
    surjector.warn_about_input_collation = true;
    const bool rescue_secondary = tag_secondary_with_unmapped_primary || promote_secondary_with_unmapped_primary;

    // Count our threads
    int thread_count = vg::get_thread_count();
    
    // Prepare the watchdog
    unique_ptr<Watchdog> watchdog(new Watchdog(thread_count, chrono::seconds(watchdog_timeout)));

    std::atomic<size_t> total_reads_surjected(0);

    if (show_progress) {
        logger.info() << "Surjecting on " << thread_count << " threads..." << endl;
    }

    clock_t cpu_time_before = clock();
    
    if (input_format == "GAM" || input_format == "GAF") {
        
        // Give helpful warning if someone tries to surject an un-surjectable GAF
        auto check_gaf_aln = [&](const Alignment& src) {
            if (src.has_path() && src.sequence().empty()) {
                #pragma omp critical (cerr)
                {
                logger.error() << "Read " << src.name() <<" is aligned but "
                               << "does not have a sequence and therefore cannot be surjected. "
                               << "Was it derived from a GAF without a base-level alignment? "
                               << "Or a GAF with a CIGAR string in the 'cg' tag (which does not "
                               << "provide enough information to reconstruct the sequence)?" << endl;
                }
            }
        };
        
        // Set up output to an emitter that will handle serialization.
        // It should process output raw, without any surjection, and it should
        // respect our parameter for whether to think with splicing.
        unique_ptr<AlignmentEmitter> alignment_emitter = get_alignment_emitter("-", 
            output_format, sequence_dictionary, thread_count, xgidx,
            ALIGNMENT_EMITTER_FLAG_HTS_RAW | (spliced * ALIGNMENT_EMITTER_FLAG_HTS_SPLICED));

        if (diploid_map && interleaved) {
            Surjector::DiploidPairingParameters pairing;
            pairing.maximum_fragment_length = max_frag_len.value_or(0);
            // Update the estimate after every observed fragment.
            FragmentLengthDistribution distribution(fragment_sample_size, 1,
                FragmentLengthDistribution::DEFAULT_ROBUST_ESTIMATION_FRACTION);
            bool model_ready = false;
            size_t buffered_bytes = 0;
            vector<vector<pair<Alignment, Alignment>>> buffered;
            auto set_model = [&](double mean, double stdev) {
                pairing.fragment_model = Surjector::DiploidFragmentModel{mean, stdev};
                if (!max_frag_len) {
                    pairing.maximum_fragment_length = static_cast<int64_t>(min<double>(
                        numeric_limits<int32_t>::max(),
                        ceil(mean + FragmentLengthDistribution::DEFAULT_FRAGMENT_LENGTH_STD_DEVS * stdev)));
                }
            };
            if (fragment_mean) {
                distribution.force_parameters(*fragment_mean, *fragment_stdev);
                set_model(distribution.mean(), distribution.std_dev());
                model_ready = true;
            }
            auto emit_candidates = [&](vector<Surjector::DiploidPairResult>&& candidates) {
                vector<pair<vector<Alignment>, vector<Alignment>>> alternatives;
                alternatives.reserve(candidates.size());
                for (auto& candidate : candidates) {
                    alternatives.emplace_back(std::move(candidate.first), std::move(candidate.second));
                }
                emit_paired_group(*alignment_emitter, std::move(alternatives), pairing.maximum_fragment_length);
                total_reads_surjected += 2;
            };
            auto finish_learning = [&]() {
                if (distribution.curr_sample_size() >= 2 && isfinite(distribution.mean())
                    && isfinite(distribution.std_dev())) {
                    // Use a minimum standard deviation of 1 bp so fragment scoring remains defined.
                    set_model(distribution.mean(), max(1.0, distribution.std_dev()));
                    logger.info() << "Learned diploid fragment mean " << pairing.fragment_model->mean
                                  << ", stdev " << pairing.fragment_model->stddev << " from "
                                  << distribution.curr_sample_size() << " pairs." << endl;
                } else {
                    logger.warn() << "Insufficient confident pairs to learn fragment lengths; "
                                  << "using alignment scores only. Supply --fragment-mean and --fragment-stdev "
                                  << "to use a fixed model." << endl;
                }
                // Fragment length model is final; groups can now run in parallel.
                model_ready = true;
                for (auto& group : buffered) {
                    emit_candidates(surjector.surject_diploid_paired(group, paths, pairing, subpath_global, spliced));
                }
                buffered.clear();
                buffered_bytes = 0;
            };
            function<void(vector<pair<Alignment, Alignment>>&)> process_fragment = [&](vector<pair<Alignment, Alignment>>& group) {
                try {
                    const string name = group.front().first.name();
                    set_crash_context(name);
                    const size_t thread = omp_get_thread_num();
                    watchdog->check_in(thread, name);
                    for (auto& pair : group) {
                        for (auto* aln : {&pair.first, &pair.second}) {
                            if (input_format == "GAF") check_gaf_aln(*aln);
                            if (validate) ensure_alignment_is_for_graph(logger, *aln, *xgidx);
                            set_metadata(*aln);
                        }
                    }
                    auto candidates = surjector.surject_diploid_paired(group, paths, pairing, subpath_global, spliced);
                    if (model_ready) {
                        emit_candidates(std::move(candidates));
                    } else {
                        // Train without a fragment score, avoiding circular selection by that score.
                        auto length = surjector.diploid_fragment_length(candidates);
                        if (length) distribution.register_fragment_length(*length);
                        for (const auto& pair : group) buffered_bytes += pair.first.ByteSizeLong() + pair.second.ByteSizeLong();
                        buffered.emplace_back(std::move(group));
                        if (distribution.is_finalized() || buffered.size() >= fragment_buffer_size
                            || buffered_bytes >= 64 * 1024 * 1024) finish_learning();
                    }
                    watchdog->check_out(thread);
                    clear_crash_context();
                } catch (const exception& ex) {
                    report_exception(ex);
                }
            };
            auto ready = [&]() { return model_ready; };
            if (input_format == "GAM") {
                get_input_file(file_name, [&](istream& in) {
                    vg::io::gam_paired_grouped_for_each_parallel(in, process_fragment, ready);
                });
            } else {
                vg::io::gaf_paired_grouped_for_each_parallel(*xgidx, file_name, process_fragment, ready);
            }
            if (!model_ready && !buffered.empty()) finish_learning();
        } else if (diploid_map) {
            function<void(vector<Alignment>&)> process_read_placements = [&](vector<Alignment>& placements) {
                try {
                    const string& name = placements.front().name();
                    set_crash_context(name);
                    size_t thread_num = omp_get_thread_num();
                    watchdog->check_in(thread_num, name);
                    for (auto& placement : placements) {
                        if (input_format == "GAF") check_gaf_aln(placement);
                        if (validate) ensure_alignment_is_for_graph(logger, placement, *xgidx);
                        if (smells_paired(placement)) smells_paired_error(logger, placement.name());
                        set_metadata(placement);
                    }
                    // Emit all output alignments for this read in one batch to keep them together.
                    alignment_emitter->emit_singles(surjector.surject_diploid(placements, paths, subpath_global, spliced));
                    ++total_reads_surjected;
                    watchdog->check_out(thread_num);
                    clear_crash_context();
                } catch (const std::exception& ex) {
                    report_exception(ex);
                }
            };
            if (input_format == "GAM") {
                get_input_file(file_name, [&](istream& in) {
                    vg::io::gam_grouped_for_each_parallel(in, process_read_placements);
                });
            } else {
                vg::io::gaf_grouped_for_each_parallel(*xgidx, file_name, process_read_placements);
            }
        } else if (interleaved) {
            // GAM input is paired, and for HTS output reads need to know their pair partners' mapping locations.
            // Each group holds the alignment pairs of one read pair: the primary pair, and, if secondary
            // rescue is on, the secondary pairs that follow it in the input.
            using AlnPair = pair<Alignment, Alignment>;
            function<void(vector<AlnPair>&)> process_collated_pairs = [&](vector<AlnPair>& group) {
                try {
                    const string group_name = group.front().first.name() + ", " + group.front().second.name();
                    set_crash_context(group_name);
                    size_t thread_num = omp_get_thread_num();
                    if (watchdog) {
                        watchdog->check_in(thread_num, group_name);
                    }
                    
                    // Surject all the pairs together, as parallel vectors of mates.
                    std::vector<Alignment> surjected1, surjected2;
                    for (auto& pair : group) {
                        Alignment& src1 = pair.first;
                        Alignment& src2 = pair.second;
                        // Make sure that the alignments are actually paired with each other
                        // (proper fragment_prev/fragment_next). We want to catch people giving us
                        // un-interleaved GAMs as interleaved.
                        if (src1.has_fragment_next()) {
                            // Alignment 1 comes first in fragment
                            if (src1.fragment_next().name() != src2.name() ||
                                !src2.has_fragment_prev() ||
                                src2.fragment_prev().name() != src1.name()) {
                                
                                adjacent_but_not_paired_error(logger, src1.name(), src2.name());
                                
                            }
                        } else if (src2.has_fragment_next()) {
                            // Alignment 2 comes first in fragment
                            if (src2.fragment_next().name() != src1.name() ||
                                !src1.has_fragment_prev() ||
                                src1.fragment_prev().name() != src2.name()) {
                                
                               adjacent_but_not_paired_error(logger, src1.name(), src2.name());
                                
                            }
                        } else {
                            // Alignments aren't paired up at all
                            adjacent_but_not_paired_error(logger, src1.name(), src2.name());
                        }
                        
                        if (validate) {
                            ensure_alignment_is_for_graph(logger, src1, *xgidx);
                            ensure_alignment_is_for_graph(logger, src2, *xgidx);
                        }
                        
                        // Preprocess read to set metadata before surjection
                        set_metadata(src1);
                        set_metadata(src2);
                        
                        surjected1.emplace_back(std::move(src1));
                        surjected2.emplace_back(std::move(src2));
                    }
                    
                    std::vector<Alignment> supplementary_surjections;
                    surjector.surject_paired_in_place(surjected1, surjected2, supplementary_surjections, supplementary_surjections, paths, subpath_global, spliced);
                        
                    crash_unless(surjected1.size() == surjected2.size());
                    
                    // No-op unless secondary rescue is on.
                    surjector.rescue_secondary_pair_if_primary_unmapped(surjected1, surjected2);
                    
                    for (size_t i = 0; i < surjected1.size(); i++) {
                        // TODO: Use the batched emit here?
#ifdef debug
                        #pragma omp critical (cerr)
                        std::cerr << "Emitting pair of " << surjected1[i].name() << " and " << surjected2[i].name() << std::endl;
#endif
                        alignment_emitter->emit_pair(std::move(surjected1[i]), std::move(surjected2[i]), max_frag_len.value_or(0));
                    }
                    for (size_t i = 0; i < supplementary_surjections.size(); i++) {
#ifdef debug
                        #pragma omp critical (cerr)
                        std::cerr << "Emitting single read " << supplementary_surjections[i].name() << std::endl;
#endif
                        alignment_emitter->emit_single(std::move(supplementary_surjections[i]));
                    }
                    
                    total_reads_surjected += 2 * group.size();
                    if (watchdog) {
                        watchdog->check_out(thread_num);
                    }
                    clear_crash_context();
                } catch (const std::exception& ex) {
                    report_exception(ex);
                }
            };
            // Without secondary rescue, each pair is surjected on its own and need not be collated.
            auto process_pair = [&](Alignment& src1, Alignment& src2) {
                vector<AlnPair> group;
                group.emplace_back(std::move(src1), std::move(src2));
                process_collated_pairs(group);
            };
            if (input_format == "GAM") {
                get_input_file(file_name, [&](istream& in) {
                    if (rescue_secondary) {
                        // Pairs of the same read are processed together, so the input must be collated by read name.
                        vg::io::gam_paired_grouped_for_each_parallel(in, process_collated_pairs);
                    } else {
                        vg::io::for_each_interleaved_pair_parallel<Alignment>(in, process_pair);
                    }
                });
            } else {
                auto gaf_checking_lambda = [&](Alignment& src1, Alignment& src2) {
                    check_gaf_aln(src1);
                    check_gaf_aln(src2);
                    return process_pair(src1, src2);
                };
                vg::io::gaf_paired_interleaved_for_each_parallel(*xgidx, file_name, gaf_checking_lambda);
            }
        } else {
            // Each group holds the alignments of one read: just one alignment, unless secondary rescue is
            // on, in which case it also holds the read's secondary alignments that follow it in the input.
            function<void(vector<Alignment>&)> process_collated_alignments = [&](vector<Alignment>& group) {
                try {
                    set_crash_context(group.front().name());
                    size_t thread_num = omp_get_thread_num();
                    if (watchdog) {
                        watchdog->check_in(thread_num, group.front().name());
                    }
                    for (auto& src : group) {
                        if (validate) {
                            ensure_alignment_is_for_graph(logger, src, *xgidx);
                        }
                        
                        if (!force_unpaired && smells_paired(src)) {
                            smells_paired_error(logger, src.name());
                        }

                        // Preprocess read to set metadata before surjection
                        set_metadata(src);
                    }
                    
                    // Surject all the alignments of the read, and emit them together.
                    // TODO: We don't preserve order relationships (like primary/secondary) beyond the input order.
                    const size_t alignment_count = group.size();
                    surjector.surject_in_place(group, paths, subpath_global, spliced);
                    // No-op unless secondary rescue is on.
                    surjector.rescue_secondary_if_primary_unmapped(group);
                    alignment_emitter->emit_singles(std::move(group));
                    total_reads_surjected += alignment_count;
                    if (watchdog) {
                        watchdog->check_out(thread_num);
                    }
                    clear_crash_context();
                } catch (const std::exception& ex) {
                    report_exception(ex);
                }
            };
            // Without secondary rescue, each alignment is surjected on its own and need not be collated.
            auto process_alignment = [&](Alignment& src) {
                vector<Alignment> group;
                group.emplace_back(std::move(src));
                process_collated_alignments(group);
            };
            if (input_format == "GAM") {
                get_input_file(file_name, [&](istream& in) {
                    if (rescue_secondary) {
                        // Alignments of the same read are processed together, so the input must be collated by read name.
                        vg::io::gam_grouped_for_each_parallel(in, process_collated_alignments);
                    } else {
                        vg::io::for_each_parallel<Alignment>(in, process_alignment);
                    }
                });
            } else {
                auto gaf_checking_lambda = [&](Alignment& src) {
                    check_gaf_aln(src);
                    return process_alignment(src);
                };
                vg::io::gaf_unpaired_for_each_parallel(*xgidx, file_name, gaf_checking_lambda);
            }
        }
    } else if (input_format == "GAMP") {
        
        // Working on multipath alignments. We need to set the emitter up ourselves.
        MultipathAlignmentEmitter mp_alignment_emitter("-", thread_count, output_format, xgidx, &sequence_dictionary);
        mp_alignment_emitter.set_read_group(read_group);
        mp_alignment_emitter.set_sample_name(sample_name);
        mp_alignment_emitter.set_min_splice_length(spliced ? min_splice_length : numeric_limits<int64_t>::max());
        
        // TODO: largely repetitive with GAM
        get_input_file(file_name, [&](istream& in) {
            if (interleaved) {
                
                // GAMP input is paired, and for HTS output reads need to know their pair partners' mapping locations.
                // TODO: We don't preserve order relationships (like primary/secondary) beyond the interleaving.
                vg::io::for_each_interleaved_pair_parallel<MultipathAlignment>(in, 
                    [&](MultipathAlignment& src1, MultipathAlignment& src2) {
                    try {
                        set_crash_context(src1.name() + ", " + src2.name());
                        size_t thread_num = omp_get_thread_num();
                        if (watchdog) {
                            watchdog->check_in(thread_num, src1.name() + ", " + src2.name());
                        }
                    
                        // Make sure that the alignments are actually paired with each other
                        // (proper fragment_prev/fragment_next). We want to catch people giving us
                        // un-interleaved GAMs as interleaved.
                        // TODO: Integrate into for_each_interleaved_pair_parallel when running on Alignments.
                        if (src1.paired_read_name() != src2.name() || src2.paired_read_name() != src1.name()) {
                            
                            adjacent_but_not_paired_error(logger, src1.name(), src2.name());
                            
                        }
                        else if (src1.paired_read_name().empty() || src2.paired_read_name().empty()) {
                            // Alignments aren't paired up at all
                            adjacent_but_not_paired_error(logger, src1.name(), src2.name());
                        }

                        if (validate) {
                            ensure_alignment_is_for_graph(logger, src1, *xgidx);
                            ensure_alignment_is_for_graph(logger, src2, *xgidx);
                        }
                        
                        // convert out of protobuf
                        multipath_alignment_t mp_src1, mp_src2;
                        from_proto_multipath_alignment(src1, mp_src1);
                        from_proto_multipath_alignment(src2, mp_src2);

                        // TODO: It's weird to batch up here. Have batch and non-batch versions?
                        // But this will definitely change when we swap over to surjecting a whole collection of alignments of the same read at once.
                        std::vector<multipath_alignment_t> surjected1 {std::move(mp_src1)};
                        std::vector<multipath_alignment_t> surjected2 {std::move(mp_src2)};
                        std::vector<multipath_alignment_t> supplementary_surjections1, supplementary_surjections2;
                        vector<tuple<string, int64_t, bool>> positions1, positions2, supplementary_positions1, supplementary_positions2;
                        surjector.surject_paired_in_place(surjected1, surjected2,
                                                          positions1, positions2,
                                                          supplementary_surjections1, supplementary_surjections2,
                                                          supplementary_positions1, supplementary_positions2,
                                                          paths,
                                                          subpath_global,
                                                          spliced);
#ifdef debug
                        std::cerr << "Surjected read pair to " << surjected1.size() << "/" << surjected2.size() << " paired mappings and "
                                  << supplementary_surjections1.size()  << "/" << supplementary_surjections2.size() << " supplementary mappings" << std::endl;
#endif
                            
                        crash_unless(surjected1.size() == surjected2.size());
                        crash_unless(positions1.size() == surjected1.size());
                        crash_unless(positions2.size() == surjected2.size());
                        crash_unless(supplementary_surjections1.size() == supplementary_positions1.size());
                        crash_unless(supplementary_surjections2.size() == supplementary_positions2.size());
                        
                        // We need to reswizzle the positions because the
                        // alignment emitter wants the tuples in a different
                        // order.
                        //
                        // TODO: harmonize!
                        //
                        // Be careful because the compiler will let us
                        // construct from a tuple of the wrong width numbers,
                        // and bool is a number.
                        auto reswizzle = [](tuple<string, int64_t, bool>&& in) -> tuple<string, bool, int64_t> {
                            return std::make_tuple(std::move(get<0>(in)), std::move(get<2>(in)), std::move(get<1>(in)));
                        };
                        
                        vector<pair<multipath_alignment_t, multipath_alignment_t>> surjected;
                        vector<pair<tuple<string, bool, int64_t>, tuple<string, bool, int64_t>>> positions;
                        for (size_t i = 0; i < surjected1.size(); i++) {
                            // Put the paired items in paired-up vectors
#ifdef debug
                            std::cerr << "Paired mapping at " << get<0>(positions1[i]) << " " << get<1>(positions1[i]) << " " << get<2>(positions1[i])
                                      << " and " << get<0>(positions2[i]) << " " << get<1>(positions2[i]) << " " << get<2>(positions2[i]) << std::endl;
#endif
                            surjected.emplace_back(std::move(surjected1[i]), std::move(surjected2[i]));
                            positions.emplace_back(reswizzle(std::move(positions1[i])), reswizzle(std::move(positions2[i])));
                        }

                        vector<tuple<string, bool, int64_t>> positions_unpaired1, positions_unpaired2;
                        positions_unpaired1.reserve(supplementary_positions1.size());
                        for (auto& p : supplementary_positions1) {
                            positions_unpaired1.emplace_back(reswizzle(std::move(p)));
                        }
                        positions_unpaired2.reserve(supplementary_positions2.size());
                        for (auto& p : supplementary_positions2) {
                            positions_unpaired2.emplace_back(reswizzle(std::move(p)));
                        }

                        // write to output
                        vector<int64_t> tlen_limits(surjected.size(), max_frag_len.value_or(0));
                        mp_alignment_emitter.emit_pairs(src1.name(), src2.name(), std::move(surjected), &positions, &tlen_limits);
                        mp_alignment_emitter.emit_paired_independent(src1.name(), src2.name(),
                                                                     std::move(supplementary_surjections1), std::move(supplementary_surjections2),
                                                                     &positions_unpaired1, &positions_unpaired2);
                        
                        total_reads_surjected += 2;

                        if (watchdog) {
                            watchdog->check_out(thread_num);
                        }
                        clear_crash_context();
                    } catch (const std::exception& ex) {
                        report_exception(ex);
                    }
                });
            } else {
                // TODO: We don't preserve order relationships (like primary/secondary).
                vg::io::for_each_parallel<MultipathAlignment>(in, [&](MultipathAlignment& src) {
                    try {
                        set_crash_context(src.name());
                        size_t thread_num = omp_get_thread_num();
                        if (watchdog) {
                            watchdog->check_in(thread_num, src.name());
                        }

                        if (validate) {
                            ensure_alignment_is_for_graph(logger, src, *xgidx);
                        }

                        if (!force_unpaired && smells_paired(src)) {
                            smells_paired_error(logger, src.name());
                        }

                        multipath_alignment_t mp_src;
                        from_proto_multipath_alignment(src, mp_src);
                        
                        // surject and record path positions
                        vector<tuple<string, bool, int64_t>> positions;
                        
                        vector<tuple<string, int64_t, bool>> surject_positions;
                        auto surjected = surjector.surject(mp_src, paths, surject_positions, subpath_global, spliced);

                        // positions are in different orders in these two interfaces
                        for (auto& position : surject_positions) {
                            positions.emplace_back(std::move(get<0>(position)), get<2>(position), get<1>(position));
                        }
                        
                        // write to output
                        mp_alignment_emitter.emit_singles(src.name(), std::move(surjected), &positions);
                    
                        total_reads_surjected++;

                        if (watchdog) {
                            watchdog->check_out(thread_num);
                        }
                        clear_crash_context();
                    } catch (const std::exception& ex) {
                        report_exception(ex);
                    }
                });
            }
        });
    } else {
        logger.error() << "Unimplemented input format " << input_format << endl;
    }
    
    cout.flush();

    clock_t cpu_time_after = clock();

    // Compute CPU time elapsed
    double cpu_seconds = (cpu_time_after - cpu_time_before) / (double)CLOCKS_PER_SEC;

    if (show_progress) {
        // Log to standard error
        logger.info() << "Surjected " << total_reads_surjected << " reads in "
                      << cpu_seconds << " CPU-seconds" << endl;
        if (cpu_seconds > 0) {
            logger.info() << "Surjected at " << total_reads_surjected / cpu_seconds
                          << " RPS per thread" << endl;
        }
    }
    
    return 0;
}

// Register subcommand
static Subcommand vg_surject("surject", "map alignments onto specific paths", main_surject);
