// supplementary_main.cpp: split up GAM records with supplementaries

#include <omp.h>
#include <unistd.h>
#include <getopt.h>

#include <string>
#include <vector>
#include <iomanip>

#include "subcommand.hpp"

#include "../alignment.hpp"
#include "../annotation.hpp"
#include <vg/io/stream.hpp>

using namespace std;
using namespace vg;
using namespace vg::subcommand;

void help_supplementary(char** argv) {
    cerr << "usage: " << argv[0] << " supplementary combined.gam > split.gam" << endl
         << endl
         << "options:" << endl
         << "  -o, --output-gam FILE      output GAM to FILE instead of standard output" << endl
         << "  -t, --threads N            number of threads to use" << endl
         << "  -h, --help                 print this help message to stderr and exit" << endl;
}

int main_supplementary(int argc, char** argv) {
    Logger logger("vg supplementary");

    if (argc == 2) {
        help_supplementary(argv);
        exit(1);
    }

    string output_gam;

    int c;
    optind = 2;
    while (true) {
        static struct option long_options[] =
        {
            {"help", no_argument, 0, 'h'},
            {"output-gam", required_argument, 0, 'o'},
            {"threads", required_argument, 0, 't'},
            {0, 0, 0, 0}
        };

        int option_index = 0;
        c = getopt_long (argc, argv, "h?o:t:", long_options, &option_index);

        // Detect the end of the options.
        if (c == -1) break;

        switch (c)
        {

        case 'o':
            output_gam = ensure_writable(logger, optarg);
            break;

        case 't':
            set_thread_count(logger, optarg);
            break;

        case 'h':
        case '?':
            help_supplementary(argv);
            exit(1);
            break;

        default:
            abort ();
        }
    }

    string input_file_name = get_input_file_name(optind, argc, argv);

    // We have a buffered emitter for annotated alignments, if we're not outputting text.
    // Start out with this empty so we output nowhere.
    std::unique_ptr<vg::io::ProtobufEmitter<Alignment>> emitter;
    std::ofstream output_gam_stream;
    if (!output_gam.empty()) {
        // Output to specified location
        output_gam_stream.open(output_gam, std::ios_base::out | std::ios_base::trunc | std::ios_base::binary);
        emitter = std::unique_ptr<vg::io::ProtobufEmitter<Alignment>>(new vg::io::ProtobufEmitter<Alignment>(output_gam_stream));
    } else {
        // Output to standard output.
        emitter = std::unique_ptr<vg::io::ProtobufEmitter<Alignment>>(new vg::io::ProtobufEmitter<Alignment>(cout));
    }

    // This function splits every alignment into primary & supplementaries, and batch-outputs them.
    function<void(Alignment&)> split_aln = [&](Alignment& aln) {
        // Track how much of the total score is due to supplementaries
        int supp_score = 0;

        // Output each supplementary by itself
        for (size_t i = 0; i < aln.supplementary_size(); i++) {
            Alignment cur_supp = aln.supplementary(i);
            cur_supp.set_name(aln.name() + "_supplementary_" + std::to_string(i + 1));
            supp_score += cur_supp.score();
#pragma omp critical
            emitter->write(std::move(cur_supp));
        }

        // Output a plain primary alignment too
        aln.clear_supplementary();
        aln.set_name(aln.name() + "_primary");
        aln.set_score(aln.score() - supp_score);
#pragma omp critical
        emitter->write(std::move(aln));
    };

    get_input_file(input_file_name, [&](istream& in) {
        vg::io::for_each_parallel(in, split_aln);
    });

    if (emitter) {
        // Make sure to get rid of the emitter before the file it might write to
        emitter.reset();
    }
    if (output_gam_stream.is_open()) {
        output_gam_stream.close();
    }
    
    return 0;
}

// Register subcommand
static Subcommand vg_supplementary("supplementary", "split or combine supplementary alignment records", main_supplementary);
