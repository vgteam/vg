/** \file depth_main.cpp
 *
 * Estimate sequencing depth from a (packed) alignment, or count the haplotypes
 * that read each base of a path.
 */


#include <omp.h>
#include <unistd.h>
#include <getopt.h>

#include <algorithm>
#include <fstream>
#include <iostream>
#include <memory>
#include <sstream>
#include <string_view>

#include "subcommand.hpp"

#include <vg/io/vpkg.hpp>
#include <vg/io/stream.hpp>
#include "../handle.hpp"
#include <bdsg/overlays/overlay_helper.hpp>
#include "../gbwtgraph_helper.hpp"
#include "../gbzgraph.hpp"
#include "../gref.hpp"
#include "../haplotype_depth.hpp"
#include "../utility.hpp"
#include "../packer.hpp"
#include "algorithms/coverage_depth.hpp"

using namespace std;
using namespace vg;
using namespace vg::subcommand;

const size_t DEFAULT_MAX_NODES = 1000000;
const size_t DEFAULT_MIN_MAPQ = 0;
const size_t DEFAULT_BIN_SIZE = 1;
const size_t DEFAULT_MIN_COVERAGE = 1;

constexpr int OPT_HAPLOTYPES = 1000;
constexpr int OPT_REGIONS = 1001;
constexpr int OPT_REFERENCES = 1002;

void help_depth(char** argv) {
    cerr << "usage: " << argv[0] << " depth [options] <graph>" << endl
         << "options:" << endl
         << "packed coverage depth (print 1-based positional depths along path):" << endl
         << "  -k, --pack FILE        supports created from vg pack for given input graph" << endl
         << "  -d, --count-dels       count deletion edges within each bin as covering" << endl
         << "                         reference positions (needs -b N>1)" << endl
         << "GAM/GAF coverage depth (print <mean> <stddev> for depth):" << endl
         << "  -g, --gam FILE         read alignments from this GAM file ('-' for stdin)" << endl
         << "  -a, --gaf FILE         read alignments from this GAF file ('-' for stdin)" << endl
         << "  -n, --max-nodes N      maximum nodes to consider [" << DEFAULT_MAX_NODES << "]" << endl
         << "  -s, --random-seed N    random seed for sampling nodes to consider" << endl
         << "  -Q, --min-mapq N       ignore alignments with mapping quality < N " 
                                  << "[" << DEFAULT_MIN_MAPQ << "]" << endl
         << "path coverage depth (print 1-based positional depths along path):" << endl
         << "   activate by giving none of -k, -g, -a or --haplotypes" << endl
         << "  -c, --count-cycles     count each time a path steps on a position" << endl
         << "                         (by default paths are only counted once)" << endl
         << "haplotype depth (print bedGraph of how many haplotypes read each base):" << endl
         << "      --haplotypes       count the haplotypes (sample and haplotype number) of a" << endl
         << "                         GBZ along the paths chosen with -p and -P, or along the" << endl
         << "                         gref paths by default; with -c, count their visits." << endl
         << "                         A path is named without its phase block or subrange," << endl
         << "                         and rows are 0-based on the full path of that name." << endl
         << "                         -b and -m do not apply" << endl
         << "      --regions FILE     count only the bases of each counted path inside its" << endl
         << "                         regions in this BED, with paths named and placed as in" << endl
         << "                         the rows; a counted path without regions counts nothing" << endl
         << "      --references       count reference paths as haplotypes too" << endl
         << "common options:" << endl
         << "  -p, --ref-path NAME    reference path to call on (may repeat; defaults all)" << endl
         << "  -P, --paths-by STR     select the paths with the given name prefix" << endl        
         << "  -b, --bin-size N       bin size (in bases) [" << DEFAULT_BIN_SIZE << "]" << endl
         << "                         2 extra columns printed when N>1: bin-end-pos & stddev" << endl
         << "                         (bin start and end are 1-based and inclusive)" << endl
         << "  -m, --min-coverage N   ignore nodes with less than N coverage depth "
                                  << "[" << DEFAULT_MIN_COVERAGE << "]" << endl
         << "  -t, --threads N        number of threads to use [all available]" << endl
         << "  -h, --help             print this help message to stderr and exit" << endl;
}

//------------------------------------------------------------------------------

/**
 * Report an error for an option that means nothing in the mode chosen.
 *
 * Haplotype depth reads no alignments, and writes every run of bases whatever
 * its depth, so the options for alignments, bins and minimum coverage mean
 * nothing to it. Its own options mean nothing without it.
 *
 * @param given The options given, by short option character or long option code.
 */
static void check_haplotype_options(bool haplotype_mode, const unordered_set<int>& given, const Logger& logger) {
    if (haplotype_mode) {
        for (char option : string_view("kgabmdnsQ")) {
            if (given.contains(option)) {
                logger.error() << "--haplotypes cannot be used with -" << option << endl;
            }
        }
    } else if (given.contains(OPT_REGIONS) || given.contains(OPT_REFERENCES)) {
        logger.error() << "--regions and --references need --haplotypes" << endl;
    }
}

/// Return the regions in a BED file, or null if the file name is empty.
static unique_ptr<PathRegions> read_regions(const string& regions_file, const Logger& logger) {
    unique_ptr<PathRegions> regions;
    if (regions_file.empty()) {
        return regions;
    }
    get_input_file(regions_file, [&](istream& in) {
        try {
            regions = make_unique<PathRegions>(in);
        } catch (const runtime_error& e) {
            logger.error() << e.what() << endl;
        }
    });
    return regions;
}

namespace {

/// A path to write haplotype depth along.
struct OutputPath {
    /// The name of the path without any subrange or phase block.
    string name;
    /// The offset of the path's first base on the full path of that name.
    uint64_t start;
    /// The GBWT path ID.
    gbwt::size_type id;
};

}

/// Return true if the name starts with one of the prefixes.
static bool starts_with_any(string_view name, const vector<string>& prefixes) {
    return std::any_of(prefixes.begin(), prefixes.end(), [&](const string& prefix) {
        return name.starts_with(prefix);
    });
}

/**
 * Return the paths to write haplotype depth along, sorted by name and then
 * along each full path.
 *
 * They are the paths with one of the names and those whose names start with
 * one of the prefixes. Without names or prefixes, they are the gref paths.
 * Report an error for a name that no path has.
 */
static vector<OutputPath> output_paths(const gbwtgraph::GBZ& gbz, const unordered_set<string>& names,
                                       const vector<string>& prefixes, const Logger& logger) {
    vector<OutputPath> outputs;
    unordered_set<string> found;
    bool gref_paths = names.empty() && prefixes.empty();
    for_each_path_start(gbz.index, [&](gbwt::size_type path_id, const string& name, uint64_t start) {
        bool named = names.contains(name);
        if (named) {
            found.insert(name);
        }
        if (gref_paths ? GrefCover::is_gref_derived(name) : named || starts_with_any(name, prefixes)) {
            outputs.emplace_back(name, start, path_id);
        }
    });
    for (const string& name : names) {
        if (!found.contains(name)) {
            logger.error() << "Path \"" << name << "\" not found in graph" << endl;
        }
    }
    // Paths can share a name and a start, so the path ID settles their order.
    std::sort(outputs.begin(), outputs.end(), [](const OutputPath& a, const OutputPath& b) {
        return std::tie(a.name, a.start, a.id) < std::tie(b.name, b.start, b.id);
    });
    return outputs;
}

/**
 * Warn about regions on paths that do not count, and say how many haplotypes
 * have no regions and so add nothing.
 */
static void report_regions(const HaplotypeDepth& depth, const string& regions_file, const string& graph_file,
                           const Logger& logger) {
    if (const vector<string>& unmatched = depth.uncounted_region_paths(); !unmatched.empty()) {
        logger.warn() << unmatched.size() << " paths in " << regions_file << ", such as " << unmatched.front()
                      << ", are not counted paths in " << graph_file << ", so their regions are ignored" << endl;
    }
    if (size_t without = depth.haplotypes_without_regions(); without > 0) {
        logger.info() << without << " of the " << depth.haplotype_count() << " counted haplotypes have no regions in "
                      << regions_file << ", so they add nothing to the depth" << endl;
    }
}

/**
 * Write the depth along each output path to standard output as bedGraph rows.
 *
 * @returns For each node of the graph, by node ID minus the smallest node ID,
 * whether an output path visits it.
 */
static vector<bool> write_depth_rows(const gbwtgraph::GBWTGraph& graph, const HaplotypeDepth& depth,
                                     const vector<OutputPath>& outputs) {
    nid_t min_id = graph.get_node_count() > 0 ? graph.min_node_id() : 0;
    vector<bool> on_output(graph.get_node_count() > 0 ? graph.max_node_id() - min_id + 1 : 0, false);
    for (const OutputPath& path : outputs) {
        PathSteps steps(graph, path.id);
        for (const PathSteps::Step& step : steps.steps()) {
            on_output[graph.get_id(step.handle) - min_id] = true;
        }
        depth.for_each_run(steps, path.start, [&](uint64_t start, uint64_t end, uint32_t value) {
            cout << path.name << '\t' << start << '\t' << end << '\t' << value << '\n';
        });
    }
    cout.flush();
    return on_output;
}

/**
 * Say how many of the bases that the haplotypes read are on nodes that no
 * output path visits, since the rows leave them out.
 *
 * Such bases are, for example, haplotype sequence in gref fragments too short
 * to keep.
 *
 * @param on_output For each node, by node ID minus the smallest node ID,
 * whether an output path visits it.
 */
static void report_left_out(const gbwtgraph::GBWTGraph& graph, const HaplotypeDepth& depth,
                            const vector<bool>& on_output, bool count_visits, const Logger& logger) {
    nid_t min_id = graph.get_node_count() > 0 ? graph.min_node_id() : 0;
    uint64_t read = 0;
    uint64_t left_out = 0;
    graph.for_each_handle([&](const handle_t& handle) {
        nid_t id = graph.get_id(handle);
        uint64_t bases = depth.bases_read(id, static_cast<uint32_t>(graph.get_length(handle)));
        read += bases;
        if (!on_output[id - min_id]) {
            left_out += bases;
        }
    });
    if (left_out > 0) {
        logger.info() << left_out << " of the " << read << " " << (count_visits ? "visited" : "haplotype")
                      << " bases counted are on nodes that no output path visits, so the rows leave them out"
                      << endl;
    }
}

/**
 * Write the depth of haplotypes along paths to standard output as bedGraph.
 *
 * The paths are those with the given names or name prefixes, or the gref
 * paths if none are given, in name order and then in order along each full
 * path.
 *
 * @param regions_file A BED of the regions to count in, or empty to count
 * every base.
 */
static void write_haplotype_depth(const string& graph_file, const string& regions_file,
                                  HaplotypeDepth::Options options, const unordered_set<string>& path_names,
                                  const vector<string>& path_prefixes, const Logger& logger) {
    unique_ptr<PathRegions> regions = read_regions(regions_file, logger);
    // The GBWT metadata of a GBZ says which sample and haplotype each path
    // belongs to.
    unique_ptr<PathHandleGraph> graph = vg::io::VPKG::load_one<PathHandleGraph>(graph_file);
    const GBZGraph* gbz_graph = dynamic_cast<const GBZGraph*>(graph.get());
    if (gbz_graph == nullptr) {
        logger.error() << "--haplotypes needs a GBZ, for the sample and haplotype of each path, and "
                       << graph_file << " is not one" << endl;
    }
    const gbwtgraph::GBZ& gbz = gbz_graph->gbz;
    vector<OutputPath> outputs = output_paths(gbz, path_names, path_prefixes, logger);
    if (outputs.empty()) {
        logger.warn() << "no " << (path_names.empty() && path_prefixes.empty() ? "gref paths" : "paths chosen with -P")
                      << " in " << graph_file << ", so no depth is written" << endl;
    }

    options.regions = regions.get();
    HaplotypeDepth depth(gbz, options);
    if (regions) {
        report_regions(depth, regions_file, graph_file, logger);
    }
    vector<bool> on_output = write_depth_rows(gbz.graph, depth, outputs);
    report_left_out(gbz.graph, depth, on_output, options.count_visits, logger);
}

//------------------------------------------------------------------------------

int main_depth(int argc, char** argv) {
    Logger logger("vg depth");

    if (argc == 2) {
        help_depth(argv);
        return 1;
    }

    string pack_filename;
    unordered_set<string> ref_paths_input_set;
    vector<string> path_prefixes;
    size_t bin_size = DEFAULT_BIN_SIZE;
    bool count_dels = false;
    
    string gam_filename;
    string gaf_filename;
    size_t max_nodes = DEFAULT_MAX_NODES;
    size_t random_seed = time(NULL);
    const size_t initial_random_seed = random_seed;
    size_t min_mapq = 0;
    bool count_cycles = false;

    size_t min_coverage = DEFAULT_MIN_COVERAGE;

    bool haplotype_mode = false;
    string regions_file;
    bool count_references = false;

    // The options given, by short option character or long option code.
    unordered_set<int> given;

    int c;
    optind = 2; // force optind past command positional argument
    while (true) {

        static const struct option long_options[] = {
            {"pack", required_argument, 0, 'k'},            
            {"ref-path", required_argument, 0, 'p'},
            {"paths-by", required_argument, 0, 'P'}, 
            {"bin-size", required_argument, 0, 'b'},
            {"count-dels", no_argument, 0, 'd'},
            {"gam", required_argument, 0, 'g'},
            {"gaf", required_argument, 0, 'a'},
            {"max-nodes", required_argument, 0, 'n'},
            {"random-seed", required_argument, 0, 's'},
            {"min-mapq", required_argument, 0, 'Q'},
            {"min-coverage", required_argument, 0, 'm'},
            {"count-cycles", no_argument, 0, 'c'},
            {"threads", required_argument, 0, 't'},
            {"haplotypes", no_argument, 0, OPT_HAPLOTYPES},
            {"regions", required_argument, 0, OPT_REGIONS},
            {"references", no_argument, 0, OPT_REFERENCES},
            {"help", no_argument, 0, 'h'},
            {0, 0, 0, 0}
        };

        int option_index = 0;
        c = getopt_long (argc, argv, "h?k:p:P:b:dg:a:n:s:Q:m:ct:",
                         long_options, &option_index);

        // Detect the end of the options.
        if (c == -1)
            break;

        given.insert(c);
        switch (c)
        {
        case 'k':
            pack_filename = require_exists(logger, optarg);
            break;
        case 'p':
            ref_paths_input_set.insert(optarg);
            break;
        case 'P':
            path_prefixes.push_back(optarg);
            break;
        case 'b':
            bin_size = parse<size_t>(optarg);
            break;
        case 'd':
            count_dels = true;
            break;            
        case 'g':
            gam_filename = require_exists(logger, optarg);
            break;
        case 'a':
            gaf_filename = require_exists(logger, optarg);
            break;
        case 'n':
            max_nodes = parse<size_t>(optarg);
            break;
        case 's':
            random_seed = parse<size_t>(optarg);
            break;
        case 'Q':
            min_mapq = parse<size_t>(optarg);
            break;
        case 'm':
            min_coverage = parse<size_t>(optarg);
            break;
        case 'c':
            count_cycles = true;
            break;
        case 't':
            set_thread_count(logger, optarg);
            break;
        case OPT_HAPLOTYPES:
            haplotype_mode = true;
            break;
        case OPT_REGIONS:
            regions_file = require_exists(logger, optarg);
            break;
        case OPT_REFERENCES:
            count_references = true;
            break;
        case 'h':
        case '?':
            /* getopt_long already printed an error message. */
            help_depth(argv);
            exit(1);
            break;
        default:
            abort ();
        }
    }

    if (argc <= 2) {
        help_depth(argv);
        return 1;
    }

    check_haplotype_options(haplotype_mode, given, logger);

    size_t input_count = 0;
    if (!pack_filename.empty()) ++input_count;
    if (!gam_filename.empty()) ++input_count;
    if (!gaf_filename.empty()) ++input_count;
    if (input_count > 1) {
        logger.error() << "At most one of a pack file (-k), a GAM file (-g), "
                             << "or a GAF file (-a) must be given" << endl;   
    }
    if (pack_filename.empty() && count_dels) {
        logger.error() << "--count-dels requires a pack file" << endl;
    }
    if (count_dels && bin_size <= 1) {
        // Deletion edges are only counted when depth is averaged over bins.
        logger.error() << "--count-dels requires a --bin-size greater than 1" << endl;
    }
    if (gam_filename.empty() && gaf_filename.empty()) {
        if (max_nodes != DEFAULT_MAX_NODES || random_seed != initial_random_seed
            || min_mapq != DEFAULT_MIN_MAPQ) {
            logger.error() << "The --max-nodes, --random-seed, and --min-mapq options "
                           << "require a GAM or GAF file" << endl;
        }
    } else {
        if (!ref_paths_input_set.empty() || !path_prefixes.empty() || bin_size != DEFAULT_BIN_SIZE) {
            logger.error() << "Cannot specify paths (-p/-P) or --bin-size for a GAM or GAF" << endl;
        }
    }
    if (count_cycles && input_count > 0) {
        logger.error() << "--count-cycles is only supported for path coverage and haplotype depth" << endl;
    }

    string path_handle_graph_filename = get_input_file_name(optind, argc, argv);
    if (optind < argc) {
        logger.error() << "expected one graph file, but also got " << argv[optind] << endl;
    }

    if (haplotype_mode) {
        HaplotypeDepth::Options options;
        options.count_visits = count_cycles;
        options.count_references = count_references;
        write_haplotype_depth(path_handle_graph_filename, regions_file, options, ref_paths_input_set, path_prefixes,
                              logger);
        return 0;
    }

    // Read the graph
    unique_ptr<PathHandleGraph> path_handle_graph;
    path_handle_graph = vg::io::VPKG::load_one<PathHandleGraph>(path_handle_graph_filename);
    PathHandleGraph* graph = path_handle_graph.get();
    
    // Apply the overlay if necessary
    bdsg::PathVectorizableOverlayHelper overlay_helper;
    if (!pack_filename.empty()) {
        graph = dynamic_cast<PathHandleGraph*>(overlay_helper.apply(path_handle_graph.get()));
        assert(graph != nullptr);
    }

    // Process the pack (or paths)
    unique_ptr<Packer> packer;
    if (!pack_filename.empty() || input_count == 0) {
        if (!pack_filename.empty()) {
            // Load our packed supports (they must have come from vg pack on graph)
            packer = unique_ptr<Packer>(new Packer(graph));
            packer->load_from_file(pack_filename);
        }

        // The selected paths, as (base name, subrange start or 0 for a full path, full name).
        // The set sorts the output by base name, then by start. The full name tells apart
        // paths with the same base name and start, such as x and x[0-8], so each is reported.
        set<tuple<string, size_t, string>> ref_paths;
        unordered_set<string> base_path_set;
        
        auto select_path = [&](const path_handle_t& path_handle) {
                string path_name = graph->get_path_name(path_handle);
                subrange_t subrange;
                string base_name = Paths::strip_subrange(path_name, &subrange);
                base_path_set.insert(base_name);
                // just take anything if no selection
                bool use_it = !Paths::is_alt(path_name) && path_prefixes.empty() && ref_paths_input_set.empty();

                // then look in the input paths -p
                if (!use_it && ref_paths_input_set.count(base_name)) {
                    use_it = true;
                }

                // then look in the prefixes
                for (size_t i = 0; i < path_prefixes.size() && !use_it; ++i) {
                    if (path_name.substr(0, path_prefixes[i].length()) == path_prefixes[i]) {
                        use_it = true;
                    }
                }
                if (use_it) {
                    ref_paths.emplace(base_name, subrange == PathMetadata::NO_SUBRANGE ? 0 : subrange.first, path_name);
                }
        };

        if (pack_filename.empty()) {
            // Path coverage: include HAPLOTYPE sense so haplotype paths stored
            // in GBZ/GBWT contribute.  On non-GBZ graphs this is equivalent to
            // the default for_each_path_handle iteration.
            static const std::unordered_set<PathSense> path_senses{
                PathSense::REFERENCE, PathSense::GENERIC, PathSense::HAPLOTYPE
            };
            graph->for_each_path_of_sense(path_senses, select_path);
        } else {
            // Pack coverage (-k): preserve prior behavior and skip haplotype
            // paths, which the packed supports don't index by default.
            graph->for_each_path_handle(select_path);
        }
        
        for (const auto& ref_name : ref_paths_input_set) {
            if (!base_path_set.count(ref_name)) {
                logger.error() << "Path \"" << ref_name << "\" not found in graph" << endl;
            }
        }

        // Flatten ref_paths into a vector so OpenMP can loop over indices.
        // Keep the set's order, so the output is sorted by base name and start.
        vector<tuple<string, string, size_t>> ordered_paths;
        ordered_paths.reserve(ref_paths.size());
        for (const auto& [base_name, subpath_offset, path_name] : ref_paths) {
            ordered_paths.emplace_back(base_name, path_name, subpath_offset);
        }

        // Outer parallelism is across paths.  The binned depth helpers have
        // their own inner `#pragma omp parallel for`; when we're running the
        // outer region cap active levels so those don't nest and over-subscribe
        // the CPU.  With a single path we skip the outer region entirely so the
        // inner parallelism still runs -- binning remains useful.
        int saved_max_levels = omp_get_max_active_levels();
        const bool parallel_outer = ordered_paths.size() > 1;
        if (parallel_outer) {
            omp_set_max_active_levels(1);
        }

        // Count path coverage of every node once, and share it across the selected paths
        unique_ptr<vg::algorithms::NodePathCoverage> node_coverage;
        if (pack_filename.empty() && !ordered_paths.empty()) {
            node_coverage = make_unique<vg::algorithms::NodePathCoverage>(*graph, count_cycles);
        }

        // Collect each path's output into its own slot so threads never block
        // on emission.  Avoids the `#pragma omp ordered` pitfall where a thread
        // that finishes a short iteration has to wait for earlier (potentially
        // much longer) iterations to emit before it can pick up new work.
        // Emitting serially after the parallel region preserves path order.
        vector<string> path_output(ordered_paths.size());

#pragma omp parallel for schedule(dynamic, 1) if(parallel_outer)
        for (size_t i = 0; i < ordered_paths.size(); ++i) {
            const string& base_path = get<0>(ordered_paths[i]);
            const string& ref_path = get<1>(ordered_paths[i]);
            const size_t subpath_offset = get<2>(ordered_paths[i]);

            ostringstream buf;

            if (bin_size > 1) {
                vector<tuple<size_t, size_t, double, double>> binned_depth;
                if (!pack_filename.empty()) {
                    binned_depth = vg::algorithms::binned_packed_depth(*packer, ref_path, bin_size, min_coverage, count_dels);
                } else {
                    binned_depth = vg::algorithms::binned_path_depth(*graph, *node_coverage, ref_path, bin_size, min_coverage);
                }
                for (auto& bin_cov : binned_depth) {
                    // bins can be nan if min_coverage filters everything out.  just skip
                    if (!isnan(get<3>(bin_cov))) {
                        // A bin covers 0-based offsets [start, end) on ref_path. Print them as 1-based
                        // positions start + 1 to end, inclusive, on the base path, which ref_path
                        // starts subpath_offset bases into.
                        buf << base_path << "\t" << (get<0>(bin_cov) + 1 + subpath_offset)<< "\t" << (get<1>(bin_cov) + subpath_offset) << "\t" << get<2>(bin_cov)
                            << "\t" << sqrt(get<3>(bin_cov)) << "\n";
                    }
                }
            } else {
                if (!pack_filename.empty()) {
                    vg::algorithms::packed_depths(*packer, ref_path, min_coverage, buf);
                } else {
                    vg::algorithms::path_depths(*graph, *node_coverage, ref_path, min_coverage, buf);
                }
            }

            path_output[i] = buf.str();
        }

        if (parallel_outer) {
            omp_set_max_active_levels(saved_max_levels);
        }

        for (const string& s : path_output) {
            cout << s;
        }
    }

    // Process the GAM
    if (!gam_filename.empty() || !gaf_filename.empty()) {
        const string& mapping_filename = !gam_filename.empty() ? gam_filename : gaf_filename;
        pair<double, double> mapping_cov;
        mapping_cov = vg::algorithms::sample_mapping_depth(*graph, mapping_filename, max_nodes, random_seed,
                                                       min_coverage, min_mapq, !gam_filename.empty() ? "GAM" : "GAF");
        cout << mapping_cov.first << "\t" << sqrt(mapping_cov.second) << endl;
    }
        
    return 0;

}

// Register subcommand
static Subcommand vg_depth("depth", "estimate sequencing depth, or count haplotypes along paths", main_depth);

