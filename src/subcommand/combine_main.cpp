/** \file combine_main.cpp
 *
 * Defines the "vg combine" subcommand
 */


#include <unistd.h>
#include <getopt.h>

#include <fstream>
#include <iostream>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>

#include <vg/io/vpkg.hpp>

#include "subcommand.hpp"

#include "../combine.hpp"
#include "../handle.hpp"
#include "../io/save_handle_graph.hpp"

using namespace std;
using namespace vg;
using namespace vg::subcommand;

void help_combine(char** argv) {
    cerr << "usage: " << argv[0] << " combine [options] <graph1.vg> [graph2.vg ...] >merged.vg" << endl
         << "Combines one or more graphs into a single file." << endl
         << "Input graphs must not share any path name." << endl
         << "Pieces of one path in different inputs must all run in the same direction." << endl
         << endl
         << "Options:" << endl
         << "  -s, --seam POLICY     how to resolve overlap between adjacent chunks:" << endl
         << "                          renumber  assume no overlap [default]" << endl
         << "                          shared    overlap by shared nodes" << endl
         << "                          trim      overlap in each path's own coordinates." << endl
         << "                                    Every path must run in the same direction" << endl
         << "                                    as the reference path." << endl
         << "  -u, --fuse            requires --seam trim. Fuse the two nodes at each" << endl
         << "                        seam into one node instead of adding edges," << endl
         << "                        where every path crosses the seam between" << endl
         << "                        the same two nodes of the reference path." << endl
         << "  -l, --lenient         requires --seam trim. Trim each path by its own overlap." << endl
         << "                        Without it, every path must cross each seam at one" << endl
         << "                        point: the same overlap, ending on the reference path's" << endl
         << "                        last node on the left, which no path goes on past, and," << endl
         << "                        when the overlap is above 0, the same first node, which" << endl
         << "                        no other path visits, and the same position where the" << endl
         << "                        overlap ends." << endl
         << "  -b, --bedfile FILE    requires --seam trim. FILE has two tab-separated columns:" << endl
         << "                        sample.haplotype and a BED file of that haplotype's" << endl
         << "                        anchors, in its own coordinates. Before trimming, each" << endl
         << "                        chunk's paths lose their start anchor and everything" << endl
         << "                        before it, and everything after their end anchor." << endl
         << "                        Reference and haplotype paths must all be listed." << endl
         << "  -P, --phase-block-is-offset" << endl
         << "                        treat a path's phase block as a start coordinate, so" << endl
         << "                        path pieces differing only by phase block are merged." << endl
         << "  -h, --help            print this help message to stderr and exit" << endl;
}

/// Map a --seam argument to its policy, or exit naming the legal values.
static SeamPolicy parse_seam_policy(const string& value, const Logger& logger) {
    if (value == "renumber") {
        return SeamPolicy::RENUMBER;
    }
    if (value == "shared") {
        return SeamPolicy::SHARED_IDS;
    }
    if (value == "trim") {
        return SeamPolicy::COORD_TRIM;
    }
    logger.error() << "unrecognized --seam policy \"" << value
                   << "\"; expected one of: renumber, shared, trim." << endl;
    throw std::logic_error("unreachable"); // logger.error() stream exits after logging
}

/// Read the anchors in one BED file, in file order, or exit if it cannot be read.
static vector<GraphCombiner::Anchor> read_anchor_bed(const string& filename, const Logger& logger) {
    ifstream in(filename);
    if (!in) {
        logger.error() << "cannot open anchor BED file \"" << filename << "\"." << endl;
    }
    vector<GraphCombiner::Anchor> anchors;
    string line;
    while (getline(in, line)) {
        if (line.empty() || line[0] == '#' || line.rfind("track", 0) == 0 || line.rfind("browser", 0) == 0) {
            continue;
        }
        istringstream fields(line);
        GraphCombiner::Anchor anchor;
        if (!(fields >> anchor.contig >> anchor.start >> anchor.end) || anchor.end <= anchor.start) {
            logger.error() << "bad anchor line in \"" << filename << "\": " << line << endl;
        }
        anchors.push_back(anchor);
    }
    return anchors;
}

/// Read the list of haplotypes and their anchor BED files, and each of those files.
static GraphCombiner::AnchorTable read_anchor_table(const string& filename, const Logger& logger) {
    ifstream in(filename);
    if (!in) {
        logger.error() << "cannot open --bedfile \"" << filename << "\"." << endl;
    }
    GraphCombiner::AnchorTable table;
    string line;
    while (getline(in, line)) {
        if (line.empty() || line[0] == '#') {
            continue;
        }
        istringstream fields(line);
        string haplotype;
        string bed;
        if (!(fields >> haplotype >> bed)) {
            logger.error() << "bad line in --bedfile \"" << filename << "\": " << line << endl;
        }
        if (!table.emplace(haplotype, read_anchor_bed(bed, logger)).second) {
            logger.error() << "haplotype \"" << haplotype << "\" is listed twice in --bedfile." << endl;
        }
    }
    return table;
}

int main_combine(int argc, char** argv) {
    Logger logger("vg combine");

    if (argc == 2) {
        help_combine(argv);
        return 1;
    }

    SeamPolicy seam_policy = SeamPolicy::RENUMBER;
    bool fuse = false;
    bool phase_block_is_offset = false;
    string anchor_list;
    bool lenient = false;

    int c;
    optind = 2; // force optind past command positional argument

    // Parse command line options.
    while (true) {
        static struct option long_options[] =
        {
            {"help", no_argument, 0, 'h'},
            {"seam", required_argument, 0, 's'},
            {"fuse", no_argument, 0, 'u'},
            {"phase-block-is-offset", no_argument, 0, 'P'},
            {"bedfile", required_argument, 0, 'b'},
            {"lenient", no_argument, 0, 'l'},
            {0, 0, 0, 0}
        };

        int option_index = 0;
        c = getopt_long (argc, argv, "h?s:uPb:l",
                         long_options, &option_index);

        // Detect the end of the options.
        if (c == -1)
            break;

        switch (c)
        {
        case 's':
            seam_policy = parse_seam_policy(optarg, logger);
            break;
        case 'u':
            fuse = true;
            break;
        case 'P':
            phase_block_is_offset = true;
            break;
        case 'b':
            anchor_list = optarg;
            break;
        case 'l':
            lenient = true;
            break;
        case 'h':
        case '?':
            help_combine(argv);
            exit(1);
            break;

        default:
            abort ();
        }
    }

    // --fuse requires --seam trim.
    if (fuse && seam_policy != SeamPolicy::COORD_TRIM) {
        logger.error() << "--fuse/-u requires --seam trim." << endl;
    }
    if (lenient && seam_policy != SeamPolicy::COORD_TRIM) {
        logger.error() << "--lenient/-l requires --seam trim." << endl;
    }
    if (!anchor_list.empty() && seam_policy != SeamPolicy::COORD_TRIM) {
        logger.error() << "--bedfile/-b requires --seam trim." << endl;
    }

    // The combiner takes any number of graphs; refuse counts that are probably mistakes.
    int input_count = argc - optind;
    if (input_count == 0) {
        logger.error() << "At least one input graph is required." << endl;
    }
    if (seam_policy == SeamPolicy::COORD_TRIM && input_count < 2) {
        logger.error() << "--seam trim needs at least two input graphs." << endl;
    }

    vector<GraphCombiner::Input> inputs;
    while (optind < argc) {
        GraphCombiner::Input in;
        in.name = get_input_file_name(optind, argc, argv);
        in.graph = vg::io::VPKG::load_one<MutablePathDeletableHandleGraph>(in.name);
        inputs.push_back(std::move(in));
    }

    GraphCombiner combiner(seam_policy, fuse, phase_block_is_offset, "vg combine");
    combiner.set_lenient(lenient);
    if (!anchor_list.empty()) {
        combiner.set_anchors(read_anchor_table(anchor_list, logger));
    }
    unique_ptr<MutablePathDeletableHandleGraph> combined;
    try {
        combined = combiner.combine(std::move(inputs));
    } catch (const CombineError& e) {
        logger.error() << e.what() << endl;
    }
    vg::io::save_handle_graph(combined.get(), cout);
    return 0;
}

// Register subcommand
static Subcommand vg_combine("combine", "merge multiple graph files together", main_combine);
