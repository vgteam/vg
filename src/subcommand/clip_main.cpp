#include "subcommand.hpp"
#include "../vg.hpp"
#include "../utility.hpp"
#include "../integrated_snarl_finder.hpp"
#include "../io/save_handle_graph.hpp"
#include <vg/io/stream.hpp>
#include <vg/io/vpkg.hpp>
#include <vg/io/alignment_emitter.hpp>
#include "../clip.hpp"
#include <set>
#include <bdsg/overlays/overlay_helper.hpp>

#include <unistd.h>
#include <getopt.h>

using namespace vg;
using namespace vg::subcommand;
using namespace vg::io;

void help_clip(char** argv) {
    cerr << "usage: " << argv[0] << " [options] <graph>" << endl
         << "Chop out variation within path intervals of a vg graph" << endl
         << endl
         << "input options: " << endl
         << "  -b, --bed FILE             BED regions for path intervals of graph to target" << endl
         << "  -r, --snarls FILE          snarls from vg snarls (recomputed if unspecified" << endl
         << "                             and -n, -e, -N, -E, -a, -l, -L, or -D used)" << endl
         << "depth clipping options: " << endl
         << "  -d, --depth N              clip out nodes and edges with path depth below N" << endl
         << "                             use snarl selection/BED options to target regions" << endl
         << "                             with -D instead: don't cut an edge N or more paths" << endl
         << "                             use (if that rules out the alternative edge but" << endl
         << "                             not the rule's, cut at the rule's)" << endl
         << "stub clipping options:" << endl
         << "  -s, --stubs                clip out all stubs, i.e. nodes with degree-0 sides" << endl
         << "                             that aren't on reference" << endl
         << "  -S, --stubbify-paths       clip out the edges on the outer sides of selected" << endl
         << "                             reference paths' end nodes, so the paths end in" << endl
         << "                             stubs (edges a reference path walks are kept)" << endl
         << "  -k, --keep-connected       with -S, only clip edges from an end back into" << endl
         << "                             the graph, and edges tying a piece to more than one" << endl
         << "                             end: a piece hanging off one end stays attached, so" << endl
         << "                             no node is cut off the reference (a dead end of a" << endl
         << "                             piece that only loops gets a tip, by cutting the" << endl
         << "                             edges on one side of one node). run it after any" << endl
         << "                             -s or -d, which can leave an end on a cycle again" << endl
         << "snarl selection and clipping options:" << endl
         << "  -n, --min-nodes N          clip out snarls with >N nodes" << endl
         << "  -e, --min-edges N          clip out snarls with >N edges" << endl
         << "  -i, --min-bases N          clip out snarls with >N bases" << endl     
         << "  -N, --min-nodes-shallow N  clip out snarls with >N nodes," << endl
         << "                             ignoring nested snarls" << endl
         << "  -E, --min-edges-shallow N  clip out snarls with >N edges," << endl
         << "                             ignoring nested snarls" << endl
         << "  -a, --min-avg-degree N     clip out snarls with average degree > N" << endl
         << "  -A, --min-reflen N         ignore snarls with reference traversal span < N bp" << endl     
         << "  -l, --max-reflen-prop F    ignore snarls with reference traversal span > F" << endl
         << "                             (0<=F<=1) of the whole reference path" << endl
         << "  -L, --max-reflen N         ignore snarls with reference traversal span > N bp" << endl
         << "  -g, --net-edges            only clip net-edges inside snarls" << endl
         << "  -G, --top-net-edges        only clip net-edges inside top-level snarls" << endl
         << "long join clipping options:" << endl
         << "  -D, --max-deletion-edge N  find joins: consecutive anchored steps of a path" << endl
         << "                             N bp or more apart on the -P reference, or on two" << endl
         << "                             of its contigs (measured on a contig both are on," << endl
         << "                             if any). anchors are reference nodes, and nodes" << endl
         << "                             other haplotypes carry at one reference place." << endl
         << "                             cut the joins the support rule (and the gap rule," << endl
         << "                             if --gap-span is given) chooses, one edge each," << endl
         << "                             splitting the paths that use it, and repeat on" << endl
         << "                             the cut graph until none is chosen. edges a" << endl
         << "                             reference path walks are never cut" << endl
         << "      --support-window N     a join's support: haplotypes with a join whose" << endl
         << "                             ends are both within N bp of its ends [100000]" << endl
         << "      --exposure-support N   a join's exposure: bp of its interval that no" << endl
         << "                             join with support N or more spans [3]" << endl
         << "      --min-place-haps N     a non-reference node anchors a path where N or" << endl
         << "                             more other haplotypes carry it [1]" << endl
         << "      --no-projection        only reference nodes are anchors" << endl
         << "      --span N               support rule: cut joins of N bp or more" << endl
         << "                             [-D value] (0: rule off) ..." << endl
         << "      --max-support N        ... with support N or less [1] (0: any) ..." << endl
         << "      --min-exposure N       ... exposure N bp or more [500000] (exposure is" << endl
         << "                             at most a join's length, so with a --span below" << endl
         << "                             N, only joins of N bp or more, or between" << endl
         << "                             contigs, pass) ..." << endl
         << "      --max-between-bp N     ... and N bp or less between the anchors [any]" << endl
         << "      --gap-span N           gap rule, off unless given: cut joins of N bp or" << endl
         << "                             more (at least the -D value) ..." << endl
         << "      --gap-min-n N          ... with a run of N or more Ns at the join [10]" << endl
         << "      --gap-max-support N    ... support N or less [2] (0: any) ..." << endl
         << "      --gap-min-exposure N   ... and exposure N bp or more [0]" << endl
         << "      --gap-flank N          look for Ns from N bp before to N bp after the" << endl
         << "                             sequence between the anchors [5000]" << endl
         << "      --span-only            cut every join, whatever its support, exposure" << endl
         << "                             or collateral (--max-support 0 --min-exposure 0" << endl
         << "                             and --max-collateral -1, unless those are given)" << endl
         << "      --rule-edge            cut at the rule's edge (into the first N between" << endl
         << "                             the anchors, else into anchor b), not at the" << endl
         << "                             edge between the anchors fewest other paths use" << endl
         << "      --max-collateral N     don't cut an edge that more than N paths with no" << endl
         << "                             join across it use [5] (-1: any)" << endl
         << "      --max-rounds N         cut at most N rounds [5]" << endl
         << "      --protect-prefix STR   never split a path whose name begins with STR" << endl
         << "                             (may repeat): cut no edge it walks, and none of" << endl
         << "                             its own joins. it is a haplotype otherwise, and a" << endl
         << "                             path -P selects stays a reference" << endl
         << "      --join-table FILE      write every round's joins and choices to FILE" << endl
         << "  -c, --context N            ignored (accepted for the -D before joins)" << endl
         << "general options: " << endl
         << "  -P, --path-prefix STR      do not clip out alleles on paths beginning with STR" << endl
         << "                             (specify such references with -P or -b; may repeat)" << endl
         << "  -m, --min-fragment-len N   don't write novel path fragment if < N bp long" << endl
         << "                             (which can leave nodes no path covers)" << endl
         << "  -B, --output-bed           write BED-style file of intervals," << endl
         << "                             instead of clipped grap. columns 4-9 are:" << endl
         << "                             snarl node-count edge-count shallow-node-count" << endl
         << "                             shallow-edge-count avg-degree" << endl
         << "  -t, --threads N            number of threads to use [all available]" << endl
         << "  -v, --verbose              print some logging messages" << endl
         << "  -h, --help                 print this help message to stderr and exit" << endl
         << endl
         << "Graph reference paths (gref_, from vg paths -u) not selected with -P are" << endl
         << "carried along: they count toward no depth and are cut wherever a node or" << endl
         << "edge they use is removed (keeping pieces shorter than -m), so the graph comes" << endl
         << "out as it would without them." << endl;
}

int main_clip(int argc, char** argv) {
    Logger logger("vg clip");

    string bed_path;
    string snarls_path;
    vector<string> ref_prefixes;
    int64_t min_depth = -1;
    int64_t min_fragment_len = 0;
    bool verbose = false;
    bool depth_clipping = false;
    bool stub_clipping = false;
    bool stubbify_reference = false;
    bool keep_connected = false;

    size_t min_nodes = 0;
    size_t min_edges = 0;
    size_t min_bases = 0;
    size_t min_nodes_shallow = 0;
    size_t min_edges_shallow = 0;
    double min_avg_degree = 0.;
    size_t min_reflen = 0;
    double max_reflen_prop = 1.;    
    size_t max_reflen = numeric_limits<size_t>::max();
    bool only_net_edges = false;
    bool only_top_net_edges = false;
    bool out_bed = false;
    bool snarl_option = false;
    
    int64_t max_deletion = -1;
    int64_t context_steps = -1;
    LongJoinOptions join_options;

    constexpr int OPT_SUPPORT_WINDOW = 1000;
    constexpr int OPT_EXPOSURE_SUPPORT = 1001;
    constexpr int OPT_MIN_PLACE_HAPS = 1002;
    constexpr int OPT_NO_PROJECTION = 1003;
    constexpr int OPT_SPAN = 1004;
    constexpr int OPT_MAX_SUPPORT = 1005;
    constexpr int OPT_MIN_EXPOSURE = 1006;
    constexpr int OPT_MAX_BETWEEN_BP = 1007;
    constexpr int OPT_GAP_SPAN = 1008;
    constexpr int OPT_GAP_MIN_N = 1009;
    constexpr int OPT_GAP_MAX_SUPPORT = 1010;
    constexpr int OPT_GAP_MIN_EXPOSURE = 1011;
    constexpr int OPT_GAP_FLANK = 1012;
    constexpr int OPT_SPAN_ONLY = 1013;
    constexpr int OPT_RULE_EDGE = 1014;
    constexpr int OPT_MAX_COLLATERAL = 1015;
    constexpr int OPT_MAX_ROUNDS = 1016;
    constexpr int OPT_JOIN_TABLE = 1017;
    constexpr int OPT_PROTECT_PREFIX = 1018;
    // whether a long join option was given, as they need -D, and which ones, as they win over --span-only
    bool join_option = false;
    bool span_only = false;
    set<int> join_given;

    if (argc == 2) {
        help_clip(argv);
        return 1;
    }

    // a length or count, also as 1e6
    auto parse_bp = [&](const char* arg, const string& option) -> int64_t {
        double value = parse<double>(arg);
        if (value != floor(value) || value < 0 || value > 9e18) {
            logger.error() << option << " needs a whole number 0 or more, not " << arg << endl;
        }
        return (int64_t)value;
    };

    int c;
    optind = 2; // force optind past command positional argument
    while (true) {
        static struct option long_options[] =
        {
            {"help", no_argument, 0, 'h'},
            {"bed", required_argument, 0, 'b'},
            {"depth", required_argument, 0, 'd'},
            {"stubs", no_argument, 0, 's'},
            {"stubbify-paths", no_argument, 0, 'S'},
            {"keep-connected", no_argument, 0, 'k'},
            {"min-nodes", required_argument, 0, 'n'},
            {"min-edges", required_argument, 0, 'e'},
            {"min-bases", required_argument, 0, 'i'},
            {"min-nodes-shallow", required_argument, 0, 'N'},
            {"min-edges-shallow", required_argument, 0, 'E'},
            {"min-avg-degree", required_argument, 0, 'a'},
            {"max-reflen-prop", required_argument, 0, 'l'},
            {"max-reflen", required_argument, 0, 'L'},
            {"min-reflen", required_argument, 0, 'A'},
            {"net-edges", no_argument, 0, 'g'},
            {"top-net-edges", no_argument, 0, 'G'},            
            {"max-deletion-edge", required_argument, 0, 'D'},
            {"support-window", required_argument, 0, OPT_SUPPORT_WINDOW},
            {"exposure-support", required_argument, 0, OPT_EXPOSURE_SUPPORT},
            {"min-place-haps", required_argument, 0, OPT_MIN_PLACE_HAPS},
            {"no-projection", no_argument, 0, OPT_NO_PROJECTION},
            {"span", required_argument, 0, OPT_SPAN},
            {"max-support", required_argument, 0, OPT_MAX_SUPPORT},
            {"min-exposure", required_argument, 0, OPT_MIN_EXPOSURE},
            {"max-between-bp", required_argument, 0, OPT_MAX_BETWEEN_BP},
            {"gap-span", required_argument, 0, OPT_GAP_SPAN},
            {"gap-min-n", required_argument, 0, OPT_GAP_MIN_N},
            {"gap-max-support", required_argument, 0, OPT_GAP_MAX_SUPPORT},
            {"gap-min-exposure", required_argument, 0, OPT_GAP_MIN_EXPOSURE},
            {"gap-flank", required_argument, 0, OPT_GAP_FLANK},
            {"span-only", no_argument, 0, OPT_SPAN_ONLY},
            {"rule-edge", no_argument, 0, OPT_RULE_EDGE},
            {"max-collateral", required_argument, 0, OPT_MAX_COLLATERAL},
            {"max-rounds", required_argument, 0, OPT_MAX_ROUNDS},
            {"join-table", required_argument, 0, OPT_JOIN_TABLE},
            {"protect-prefix", required_argument, 0, OPT_PROTECT_PREFIX},
            {"context", required_argument, 0, 'c'},
            {"path-prefix", required_argument, 0, 'P'},
            {"snarls", required_argument, 0, 'r'},
            {"min-fragment-len", required_argument, 0, 'm'},
            {"output-bed", no_argument, 0, 'B'},
            {"threads", required_argument, 0, 't'},
            {"verbose", no_argument, 0, 'v'},
            {0, 0, 0, 0}

        };
        int option_index = 0;
        c = getopt_long (argc, argv, "h?b:d:sSkn:e:i:N:E:a:l:L:A:gGD:c:P:r:m:Bt:v",
                         long_options, &option_index);

        // Detect the end of the options.
        if (c == -1)
            break;

        join_given.insert(c);
        switch (c)
        {

        case '?':
        case 'h':
            help_clip(argv);
            return 1;
        case 'b':
            bed_path = require_exists(logger, optarg);
            break;
        case 'd':
            min_depth = parse<size_t>(optarg);
            break;
        case 's':
            stub_clipping = true;
            break;
        case 'S':
            stubbify_reference = true;
            break;
        case 'k':
            keep_connected = true;
            break;
        case 'n':
            min_nodes = parse<size_t>(optarg);
            snarl_option = true;
            break;
        case 'e':
            min_edges = parse<size_t>(optarg);
            snarl_option = true;
            break;
        case 'i':
            min_bases = parse<size_t>(optarg);
            snarl_option = true;
            break;            
        case 'N':
            min_nodes_shallow = parse<size_t>(optarg);
            snarl_option = true;
            break;
        case 'E':
            min_edges_shallow = parse<size_t>(optarg);
            snarl_option = true;
            break;            
        case 'a':
            min_avg_degree = parse<double>(optarg);
            snarl_option = true;
            break;
        case 'l':
            max_reflen_prop = parse<double>(optarg);
            snarl_option = true;
            break;
        case 'L':
            max_reflen = parse<size_t>(optarg);
            snarl_option = true;
            break;
        case 'A':
            min_reflen = parse<size_t>(optarg);
            snarl_option = true;
            break;            
        case 'g':
            only_net_edges = true;
            break;
        case 'G':
            only_top_net_edges = true;
            break;                        
        case 'D':
            max_deletion = parse_bp(optarg, "-D");
            break;
        case OPT_SUPPORT_WINDOW:
            join_options.support_window = parse_bp(optarg, "--support-window");
            join_option = true;
            break;
        case OPT_EXPOSURE_SUPPORT:
            join_options.exposure_support = parse<int64_t>(optarg);
            join_option = true;
            break;
        case OPT_MIN_PLACE_HAPS:
            join_options.min_place_haps = parse<int64_t>(optarg);
            join_option = true;
            break;
        case OPT_NO_PROJECTION:
            join_options.project = false;
            join_option = true;
            break;
        case OPT_SPAN:
            join_options.span = parse_bp(optarg, "--span");
            join_option = true;
            break;
        case OPT_MAX_SUPPORT:
            join_options.max_support = parse<int64_t>(optarg);
            join_option = true;
            break;
        case OPT_MIN_EXPOSURE:
            join_options.min_exposure = parse_bp(optarg, "--min-exposure");
            join_option = true;
            break;
        case OPT_MAX_BETWEEN_BP:
            join_options.max_between_bp = parse_bp(optarg, "--max-between-bp");
            join_option = true;
            break;
        case OPT_GAP_SPAN:
            join_options.gap_span = parse_bp(optarg, "--gap-span");
            join_option = true;
            break;
        case OPT_GAP_MIN_N:
            join_options.gap_min_n = parse_bp(optarg, "--gap-min-n");
            join_option = true;
            break;
        case OPT_GAP_MAX_SUPPORT:
            join_options.gap_max_support = parse<int64_t>(optarg);
            join_option = true;
            break;
        case OPT_GAP_MIN_EXPOSURE:
            join_options.gap_min_exposure = parse_bp(optarg, "--gap-min-exposure");
            join_option = true;
            break;
        case OPT_GAP_FLANK:
            join_options.gap_flank = parse_bp(optarg, "--gap-flank");
            join_option = true;
            break;
        case OPT_SPAN_ONLY:
            span_only = true;
            join_option = true;
            break;
        case OPT_RULE_EDGE:
            join_options.use_alt = false;
            join_option = true;
            break;
        case OPT_MAX_COLLATERAL:
            join_options.max_collateral = parse<int64_t>(optarg);
            join_option = true;
            break;
        case OPT_MAX_ROUNDS:
            join_options.max_rounds = parse<int64_t>(optarg);
            join_option = true;
            break;
        case OPT_JOIN_TABLE:
            join_options.table_path = optarg;
            join_option = true;
            break;
        case OPT_PROTECT_PREFIX:
            join_options.protect_prefixes.push_back(optarg);
            join_option = true;
            break;
        case 'c':
            context_steps = parse<size_t>(optarg);
            break;
        case 'P':
            ref_prefixes.push_back(optarg);
            break;
        case 'r':
            snarls_path = require_exists(logger, optarg);
            break;
        case 'm':
            min_fragment_len = parse<int>(optarg);
            break;
        case 'B':
            out_bed = true;
            break;
        case 'v':
            verbose = true;
            break;
        case 't':
            set_thread_count(logger, optarg);
            break;       
        default:
            abort();
        }
    }

    if (bed_path.empty() == ref_prefixes.empty()) {
        logger.error() << "Reference intervals must be specified with one of -b or -P" << endl;
    }

    if ((max_deletion >= 0 || stub_clipping || stubbify_reference) && (snarl_option || out_bed)) {
        logger.error() << "BED output (-B) and snarl complexity options (-n, -e, -N, -E, -a, -l, -L, -A) "
                       << "cannot be used with -D, -s or -S" << endl;
    }

    // ditto about combining
    if ((stub_clipping || stubbify_reference) && (min_depth >= 0 || max_deletion >= 0)) {
        logger.error() << "-s and -S cannot (yet?) be used with -d or -D" << endl;
    }
    
    if (context_steps >= 0 && max_deletion < 0) {
        logger.error() << "-c can only be used with -D" << endl;
    }

    if (join_option && max_deletion < 0) {
        logger.error() << "the long join options can only be used with -D" << endl;
    }

    if (span_only) {
        // what --span-only implies, for the options not given
        if (!join_given.count(OPT_MAX_SUPPORT)) {
            join_options.max_support = 0;
        }
        if (!join_given.count(OPT_MIN_EXPOSURE)) {
            join_options.min_exposure = 0;
        }
        if (!join_given.count(OPT_MAX_COLLATERAL)) {
            join_options.max_collateral = -1;
        }
    }

    if (max_deletion >= 0) {
        if (max_deletion == 0) {
            logger.error() << "-D needs a positive length" << endl;
        }
        if (max_deletion >= (int64_t(1) << 39)) {
            logger.error() << "-D needs a length below 2^39, not " << max_deletion << endl;
        }
        if (ref_prefixes.empty()) {
            logger.error() << "-D needs the reference paths given with -P" << endl;
        }
        if (context_steps >= 0) {
            logger.warn() << "-c is ignored: -D finds joins along the paths, with no search of the graph" << endl;
        }
        join_options.min_span = max_deletion;
        if ((join_options.span > 0 && join_options.span < max_deletion) ||
            (join_options.gap_span > 0 && join_options.gap_span < max_deletion)) {
            logger.error() << "--span and --gap-span must be 0 or at least the -D value: no shorter join is found"
                           << endl;
        }
        if (join_options.span == 0 && join_options.gap_span == 0) {
            logger.error() << "--span 0 turns the support rule off, and the gap rule is off without --gap-span N: "
                           << "nothing would be cut" << endl;
        }
        if (join_options.min_place_haps < 1) {
            logger.error() << "--min-place-haps must be at least 1" << endl;
        }
        int64_t rule_span = join_options.span < 0 ? max_deletion : join_options.span;
        if (rule_span > 0 && join_options.min_exposure > rule_span) {
            logger.warn() << "--min-exposure (" << join_options.min_exposure << ") is above the support rule's span ("
                          << rule_span << "): as a join's exposure is at most its length, that rule only cuts joins "
                          << "of " << join_options.min_exposure << " bp or more, or between contigs" << endl;
        }
        if (min_depth >= 0) {
            join_options.max_edge_paths = min_depth;
        }
    }

    if (stubbify_reference && ref_prefixes.empty()) {
        logger.error() << "-S can only be used with -P" << endl;
    }

    if (keep_connected && !stubbify_reference) {
        logger.error() << "-k can only be used with -S" << endl;
    }

    // -s would strip the dead ends that -k keeps, but not any cycles among them, which it would leave
    // hanging off the reference ends with no tip
    if (keep_connected && stub_clipping) {
        logger.error() << "-k cannot be used with -s" << endl;
    }

    if (only_net_edges && only_top_net_edges) {
        logger.error() << "-g and -G cannot be used together: choose one" << endl;
    }

    // load the graph
    string graph_path = get_input_file_name(optind, argc, argv);
    unique_ptr<MutablePathMutableHandleGraph> graph = vg::io::VPKG::load_one<MutablePathMutableHandleGraph>(graph_path);

    // optional overlay only needed with bed regions input
    bdsg::PathPositionOverlayHelper overlay_helper;
    PathPositionHandleGraph* pp_graph = nullptr;

    unique_ptr<SnarlManager> snarl_manager;
    vector<Region> bed_regions;

    // need the path positions unless we're doing depth, deletion or stub clipping without regions
    bool need_pp = !(bed_path.empty() && (min_depth >= 0 || max_deletion >= 0 || stub_clipping || stubbify_reference));

    // need snarls if input regions are provided, or doing snarl based clipping
    bool need_snarls = snarl_option || !bed_path.empty();

    // TODO: FIX!!  shouldn't need pp without BED coordinates
    need_pp = need_pp || need_snarls;

    if (!bed_path.empty()) {
        // load the BED file
        parse_bed_regions(bed_path, bed_regions);
        if (verbose) {
            logger.info() << "Loaded " << bed_regions.size() << " BED regions" << endl;
        }
    }
    
    // It's going to be a little expensive to find the paths with basenames
    // matching the prefixes (algorithmically, if not in practice), so we fill
    // them in once and then re-use them.
    std::vector<std::string> graph_paths_matched;
    if (need_pp) {
        // Figure out the paths we're going to need regions on.
        std::unordered_set<std::string> position_path_names;
        
        for (const Region& region : bed_regions) {
            // For each region already defined (from the BED), we need its sequence indexed
            position_path_names.insert(region.seq);
        }
        
        if (!ref_prefixes.empty()) {
            // If we want all paths matching some prefixes
            graph->for_each_path_handle([&](path_handle_t path_handle) {
                // Look at all ther paths
                std::string path_name = graph->get_path_name(path_handle);
                subrange_t subrange;
                // And get their base path names
                path_name = Paths::strip_subrange(path_name, &subrange);
                for (const string& ref_prefix : ref_prefixes) {
                    if (path_name.compare(0, ref_prefix.length(), ref_prefix) == 0) {
                        // And make sure they're indexed if they match the prefix.
                        position_path_names.insert(path_name);
                        // And remember them to then index all of
                        graph_paths_matched.emplace_back(std::move(path_name));
                        break;
                    }
                }
            });
        }

        // Get the overlay, indexing all the paths we will need to care about 
        pp_graph = overlay_helper.apply(graph.get(), position_path_names);
        if (verbose) {
            logger.info() << "Computed path position overlay of input graph" << endl;
        }
    }

    if (need_snarls) {        
        if (!bed_path.empty()) {
            // contig names left in this set are *not* in the graph
            unordered_set<string> contig_set;
            for (const Region& region : bed_regions) {
                contig_set.insert(region.seq);
            }
            graph->for_each_path_handle([&] (path_handle_t path_handle) {
                    string base_name = Paths::strip_subrange(graph->get_path_name(path_handle));
                    if (contig_set.count(base_name)) {
                        // todo: should take into account coordinate comp
                        contig_set.erase(base_name);
                    }
                });
            vector<Region> bed_regions_in_graph;
            for (const Region& region : bed_regions) {
                if (!contig_set.count(region.seq)) {
                    bed_regions_in_graph.push_back(region);
                }
            }
            if (bed_regions_in_graph.size() != bed_regions.size()) {
                if (verbose) {
                    logger.info() << "Dropped " << (bed_regions.size() - bed_regions_in_graph.size()) 
                                  << " BED regions whose sequence names "
                                  << "do not correspond to paths in the graph" << endl;
                }
                if (bed_regions_in_graph.empty()) {
                    logger.warn() << "No BED region found that lies on path in graph "
                                  << "(use vg paths -Lv to list paths that are in the graph)" << endl;
                }
            }
            swap(bed_regions, bed_regions_in_graph);
        } else {
            assert(need_pp);
            assert(!ref_prefixes.empty());
            
            for (auto& path_name : graph_paths_matched) {
                path_handle_t path_handle = pp_graph->get_path_handle(path_name);
                // Fill in the BED regions from the paths matching the
                // prefixes, now that we can get the lengths.
                std::string base_name = get_path_base_name(*pp_graph, path_handle);
                int64_t offset = get_path_base_offset(*pp_graph, path_handle);
                Region region = {base_name, offset, offset + (int64_t)pp_graph->get_path_length(path_handle) - 1};
                bed_regions.push_back(region);
            }

            if (verbose) {
                logger.info() << "Inferred " << bed_regions.size() 
                              << " BED regions from paths in the graph" << endl;
            }
        }
        // Load or compute the snarls which are required for targetting BED regions
        if (!snarls_path.empty()) {
            ifstream snarl_file(snarls_path.c_str());
            snarl_manager = vg::io::VPKG::load_one<SnarlManager>(snarl_file);
            if (verbose) {
                logger.info() << "Loaded " << snarl_manager->num_snarls() << " snarls" << endl;
            }
        } else {
            std::unordered_map<nid_t, size_t> extra_node_weight;
            constexpr size_t EXTRA_WEIGHT = 10000000000;
            for (const Region& region : bed_regions) {
                path_handle_t path_handle = graph->get_path_handle(region.seq);
                extra_node_weight[graph->get_id(graph->get_handle_of_step(graph->path_begin(path_handle)))] += EXTRA_WEIGHT;
                extra_node_weight[graph->get_id(graph->get_handle_of_step(graph->path_back(path_handle)))] += EXTRA_WEIGHT;
            }
            IntegratedSnarlFinder finder(*graph, extra_node_weight);
            snarl_manager = unique_ptr<SnarlManager>(new SnarlManager(std::move(finder.find_snarls_parallel())));
            if (verbose) {
                logger.info() << "Computed " << snarl_manager->num_snarls() << " snarls" << endl;
            }
        }
    }        
    
    if (min_depth >= 0 && max_deletion < 0) {
        // run the depth clipping       
        if (bed_regions.empty()) {            
            // do the whole graph
            clip_low_depth_nodes_and_edges(graph.get(), min_depth, ref_prefixes, min_fragment_len, verbose);
        } else {
            // do the contained snarls
            clip_contained_low_depth_nodes_and_edges(graph.get(), pp_graph, bed_regions, *snarl_manager, false, 
                                                     min_depth, min_fragment_len, min_nodes, min_edges, min_bases,
                                                     min_nodes_shallow, min_edges_shallow, min_avg_degree, min_reflen,
                                                     max_reflen_prop, max_reflen, only_net_edges || only_top_net_edges,
                                                     only_top_net_edges, out_bed, verbose);
        }
        
    } else if (max_deletion >= 0) {
        // find and cut the long joins on the whole graph
        clip_long_joins(graph.get(), join_options, ref_prefixes, min_fragment_len, verbose);
    } else if (stub_clipping || stubbify_reference) {
        // run the stub clipping
        if (bed_path.empty()) {            
            // do the whole graph
            if (stubbify_reference) {
                // important that this is done first, as it can actually create non-reference stubs that'd need removal below
                stubbify_ref_paths(graph.get(), ref_prefixes, min_fragment_len, keep_connected, verbose);
            }
            if (stub_clipping) {
                clip_stubs(graph.get(), ref_prefixes, min_fragment_len, verbose);
            }
        } else {
            assert(stub_clipping && !stubbify_reference);
            // do the contained snarls
            clip_contained_stubs(graph.get(), pp_graph, bed_regions, *snarl_manager, false, min_fragment_len, verbose);
        }        
    }else {
        // run the alt-allele clipping
        clip_contained_snarls(graph.get(), pp_graph, bed_regions, *snarl_manager, false, min_fragment_len,
                              min_nodes, min_edges, min_bases, min_nodes_shallow, min_edges_shallow,
                              min_avg_degree, min_reflen, max_reflen_prop, max_reflen,
                              only_net_edges || only_top_net_edges, only_top_net_edges, out_bed, verbose);
    }

    // write the graph
    if (!out_bed) {
        vg::io::save_handle_graph(graph.get(), std::cout);
    }
    
    return 0;
}


// Register subcommand
static Subcommand vg_clip("clip", "remove BED regions (other other nodes from their snarls) from a graph", main_clip);
