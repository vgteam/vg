#ifndef VG_RYMER_SEED_RESCUE_HPP_INCLUDED
#define VG_RYMER_SEED_RESCUE_HPP_INCLUDED

/** \file
 * SAFARI's way of finding seeds that DNA damage hides from an ordinary
 * minimizer index.
 *
 * For each minimizer of the read under the RYmer index's k and w, the RYmer
 * index gives the graph k-mers with the same RYmer. A graph k-mer is accepted
 * if damage_posterior() says the read k-mer is likely enough to be a damaged
 * copy of it. For each read minimizer, the first graph k-mer accepted, in index
 * order, becomes a stand-in k-mer at the read k-mer's position. The mapper looks
 * stand-in k-mers up in its ordinary minimizer index as if the read had them,
 * so a seed exists even where damage changed the read's own k-mer.
 *
 * See: Rubin J, van Waaij J, Kraft L, Sirén J, Sackett PW, Renaud G. SAFARI:
 * pangenome alignment of ancient DNA using purine/pyrimidine encodings. NAR
 * Genomics and Bioinformatics 7(4), lqaf170 (2025).
 * https://doi.org/10.1093/nargab/lqaf170
 */

#include <string>
#include <vector>

#include <gbwtgraph/minimizer.h>

#include "deamination_profile.hpp"
#include "minimizer_mapper.hpp"

namespace vg {

using namespace std;

/**
 * The part of the mapper that proposes graph k-mers for the damaged k-mers of
 * a read.
 *
 * It holds references to an RYmer index and a deamination profile, which must
 * outlive it.
 */
class RymerSeedRescue {
public:
    /**
     * Make a seed rescue from an RYmer index and a deamination profile.
     *
     * @param posterior_threshold A graph k-mer is accepted if its posterior is
     * greater than this, or greater than 1e-10 where this is 0.
     *
     * @throws std::invalid_argument if the index is not an RYmer index, or a
     * setting is outside 0 to 1.
     */
    RymerSeedRescue(const gbwtgraph::DefaultMinimizerIndex& rymer_index,
                    const DeaminationProfile& profile,
                    double posterior_threshold,
                    const DamageModelParameters& model);

    /// Return the stand-in k-mers for a read with this sequence, in read
    /// order. Safe to call from several threads at once.
    vector<MinimizerMapper::StandInKmer> stand_in_kmers(const string& read) const;

    /// Return the k-mer length of the RYmer index, which is the length of the
    /// stand-in k-mers.
    size_t k() const;

private:
    double posterior_threshold;
    DamageModelParameters model;
    const gbwtgraph::DefaultMinimizerIndex& rymer_index;
    const DeaminationProfile& profile;
};

}

#endif
