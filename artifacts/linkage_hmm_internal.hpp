#ifndef VG_LINKAGE_HMM_INTERNAL_HPP_INCLUDED
#define VG_LINKAGE_HMM_INTERNAL_HPP_INCLUDED

/** \file linkage_hmm_internal.hpp
 *
 * The helpers that the .cpp files of the linkage model share and that no other module needs:
 * gaps between sites, genotype indices, and the emission of one strand.
 */

#include <algorithm>
#include <limits>
#include <vector>

#include "linkage_hmm.hpp"

namespace vg {

using namespace std;

/// Return the distance in bp from a site at `prev` to the next site of its chain, at `next`, or
/// the largest `size_t` where no distance is known.
///
/// Two positions measured the same way can be differenced. They are both reference positions, or
/// both offsets along the same parent allele for unpositioned sites. A positioned parent and the
/// unpositioned first child of its group can be differenced too, since the child's position is
/// its parent's start plus its offset along the parent's allele.
///
/// An unknown distance makes rho 1, so the transition is uniform. A known distance is at least 1,
/// since `switch_probability` reads a gap of 0 as 1 and a negative one would wrap.
static inline size_t position_gap(size_t prev, bool prev_unpositioned, bool prev_is_parent,
                                  size_t next, bool next_unpositioned) {
    if (prev_unpositioned != next_unpositioned && !(prev_is_parent && next_unpositioned)) {
        return numeric_limits<size_t>::max();
    }
    return next > prev ? next - prev : 1;
}

/// Return the `position_gap` from site `prev` to the next site of its chain.
static inline size_t site_gap(const LinkageModel::Site& prev, const LinkageModel::Site& next) {
    return position_gap(prev.position, prev.unpositioned, prev.group_parent,
                        next.position, next.unpositioned);
}

/// Return the allele panel haplotype `h` carries at a site, or -1 if it carries none there or
/// names an allele out of range.
static inline int allele_at(const LinkageModel::Site& site, size_t h, size_t n_hap) {
    if (h >= n_hap || h >= site.haplotype_allele.size()) {
        return -1;
    }
    int allele = site.haplotype_allele[h];
    return (allele >= 0 && (size_t)allele < site.num_alleles) ? allele : -1;
}

/// One strand's distribution over a site's `n` alleles, as a uniform part plus a point mass.
///
/// P(allele i) = base + keep * [i == allele]. Under mutation (`Params::mutation`), a strand that
/// copies a haplotype carrying `allele` keeps it with probability 1 - mutation, and takes each
/// other allele with probability mutation / (n - 1). So `base` is mutation / (n - 1), and `keep`
/// the rest. A strand whose haplotype does not pass through the site has no allele, and takes each
/// allele with probability escape / n.
///
/// Writing the distribution as a uniform part plus a point mass makes a pair's emission a sum of
/// four terms, each a likelihood summed over a row or over the whole table, so it costs O(1) per
/// pair once the row sums are known (see `MutationTerms`).
struct StrandEmission {
    /// The probability of each allele from the uniform part.
    double base = 0.0;
    /// The extra probability of `allele`.
    double keep = 0.0;
    /// The allele of the haplotype the strand copies, or -1 for none.
    int allele = -1;

    /// Return the probability that the strand carries allele `i`.
    double p(size_t i) const {
        return base + (allele >= 0 && (size_t)allele == i ? keep : 0.0);
    }
};

/// Return the distribution of a strand whose haplotype carries `allele`, or -1 for none, at a site
/// with `n` alleles.
StrandEmission strand_emission(int allele, size_t n, double mutation, double escape);

/// Split a diploid genotype index into its alleles, with `i` <= `j`, inverting
/// `LinkageModel::genotype_index`.
void genotype_alleles(size_t genotype, size_t& i, size_t& j);

/// Return the genotype index of an allele pair at a ploidy: the allele itself at ploidy 1, and
/// `LinkageModel::genotype_index` at ploidy 2.
size_t genotype_of(size_t ploidy, size_t i, size_t j);

/// Rescale a vector of non-negative messages to sum to 1, leaving an all-zero one as it is.
void rescale(vector<double>& v);

const double NEG_INF = -numeric_limits<double>::infinity();

/// Return the most haplotypes any of sites [from, to) has an allele entry for, which is the number
/// of states per strand that a window over them decodes with.
size_t panel_width(const vector<LinkageModel::Site>& sites, size_t from, size_t to);

/// Count how many of the first `n_hap` panel haplotypes carry each allele of a site.
vector<size_t> allele_carriers(const LinkageModel::Site& site, size_t n_hap);

/// Make every state of a site's emission impossible except `state`.
///
/// Where `state` is out of range, or is itself impossible, the emission is left alone, since
/// pinning it would leave the site with no state to be in.
void pin_to_state(vector<double>& emission, size_t state);

}

#endif
