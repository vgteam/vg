#ifndef VG_SUBCOMMAND_SAFARI_CITATION_HPP_INCLUDED
#define VG_SUBCOMMAND_SAFARI_CITATION_HPP_INCLUDED

/**
 * \file safari_citation.hpp
 * The citation that vg safari and vg rymer ask their users to give.
 */

#include <ostream>

namespace vg {
namespace subcommand {

/// The one-line form of the SAFARI citation, for log messages.
constexpr const char* SAFARI_SHORT_CITATION =
    "Rubin et al. 2025, NAR Genomics and Bioinformatics 7(4):lqaf170, https://doi.org/10.1093/nargab/lqaf170";

/// Print the request to cite the SAFARI paper, with the citation and its
/// BibTeX entry.
inline void print_safari_citation(std::ostream& out) {
    out << "If you use SAFARI (vg safari or vg rymer) in published work, please cite:" << std::endl
        << std::endl
        << "  Joshua Rubin, Jan van Waaij, Louis Kraft, Jouni Sirén, Peter Wad Sackett, Gabriel Renaud." << std::endl
        << "  SAFARI: pangenome alignment of ancient DNA using purine/pyrimidine encodings." << std::endl
        << "  NAR Genomics and Bioinformatics, Volume 7, Issue 4, December 2025, lqaf170." << std::endl
        << "  https://doi.org/10.1093/nargab/lqaf170" << std::endl
        << std::endl
        << "BibTeX:" << std::endl
        << std::endl
        << "  @article{rubin2025safari," << std::endl
        << "    title   = {{SAFARI}: pangenome alignment of ancient {DNA} using purine/pyrimidine encodings}," << std::endl
        << "    author  = {Rubin, Joshua and van Waaij, Jan and Kraft, Louis and Sir{\\'e}n, Jouni and" << std::endl
        << "               Sackett, Peter Wad and Renaud, Gabriel}," << std::endl
        << "    journal = {NAR Genomics and Bioinformatics}," << std::endl
        << "    volume  = {7}," << std::endl
        << "    number  = {4}," << std::endl
        << "    pages   = {lqaf170}," << std::endl
        << "    year    = {2025}," << std::endl
        << "    month   = dec," << std::endl
        << "    doi     = {10.1093/nargab/lqaf170}," << std::endl
        << "    url     = {https://academic.oup.com/nargab/article/7/4/lqaf170/8376687}" << std::endl
        << "  }" << std::endl;
}

}
}

#endif
