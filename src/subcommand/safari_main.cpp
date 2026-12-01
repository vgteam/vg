/** \file safari_main.cpp
 *
 * Defines the "vg safari" subcommand, which maps ancient DNA reads with SAFARI. It has the options
 * of vg giraffe and its own, and it also finds seeds for k-mers changed by DNA damage, with an
 * RYmer index and deamination profiles. It shares vg giraffe's driver, run_giraffe().
 *
 * See: Rubin J, van Waaij J, Kraft L, Sirén J, Sackett PW, Renaud G. SAFARI: pangenome alignment
 * of ancient DNA using purine/pyrimidine encodings. NAR Genomics and Bioinformatics 7(4), lqaf170
 * (2025). https://doi.org/10.1093/nargab/lqaf170
 */

#include "subcommand.hpp"
#include "giraffe_options.hpp"

using namespace vg;
using namespace vg::subcommand;

int main_safari(int argc, char** argv) {
    return run_giraffe(argc, argv, GiraffeCommand::SAFARI);
}

// Register subcommand
static Subcommand vg_safari("safari", "map ancient DNA reads with damage-aware seed finding (SAFARI)",
                            PIPELINE, 7, main_safari);
