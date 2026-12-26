#ifndef VG_SITE_ANCHORS_HPP_INCLUDED
#define VG_SITE_ANCHORS_HPP_INCLUDED

/** \file site_anchors.hpp
 *
 * The anchors of one site: which reads go in the slot of each strand, and how sure each is.
 */

#include <string_view>
#include <utility>
#include <vector>

#include "anchor_pins.hpp"
#include "anchor_writer.hpp"

namespace vg {

using namespace std;

/**
 * A record of the phased call at a site and of the confidence that weights its anchors.
 */
struct AnchorCall {
    /// The called alleles, in phase order.
    vector<int> genotype;
    /// The strand, 0 or 1, that a one-allele `genotype` sits on, from the phasing.
    ///
    /// It is ignored for other genotypes.
    int haploid_slot = 0;
    /// The value for the gqn column, or NaN where the site had no gap to normalise.
    double gqn = 0.0;
    /// The share of the site's reads the genotype explains, for the explained column.
    double explained = 1.0;
};

/**
 * Turn one site's evidence and its chosen genotype into anchors.
 *
 * Each read goes to the slot of the called allele with the larger
 *
 *     x_i = (1 - e_r) * v_i * rel(r, a_i)
 *
 * where v_i are the allele-length weights. Its confidence is
 * -10 log10(1 - max_i x_i / (sum_i x_i + e_r)). The e_r in the denominator bounds the
 * confidence. For two alleles of equal length the bound is the heterozygous score ceiling,
 * which the floor on e_r sets.
 *
 * `read_strand`, indexed like `evidence.reads`, holds each read's tempered strand log-odds with
 * this site left out. A positive value favours slot 0, 0 means the read has none, and NaN means
 * its strand is from another phase set, or from more than one (see `read_strand_usable`). It
 * changes the slot choice in two cases:
 *
 * - At a heterozygous site under `params.phase_hets` (the default), the disfavoured slot's v_i
 *   is multiplied by exp(-|log-odds|), as `phase_aware_correction` weights it.
 * - Under `params.hom_split`, a diploid homozygous site with enough confidently placed reads on
 *   each strand gets two slots, and the sign divides its reads between them. A read with no
 *   log-odds goes by a hash of its name, and a read whose log-odds are NaN is dropped.
 *
 * A read's confidence is computed without the strand log-odds in every case.
 *
 * @pre `params.counters` is not null.
 *
 * @param out Where the anchors are appended.
 */
void build_site_anchors(const AnchorSiteEvidence& evidence, const AnchorCall& call,
                        string_view snarl_id, const AnchorParams& params,
                        vector<AnchorWriter::Anchor>& out,
                        const vector<double>* read_strand = nullptr);

/**
 * Return `evidence` with each read's share of some candidate alleles moved to the alleles they
 * are written as.
 *
 * A VCF record writes two traversals that spell one sequence as one allele, and a traversal that
 * is symbolically the reference as allele 0, which the reference traversal spells. Each pair in
 * `written_as` is a traversal and the traversal its allele is spelled from. Every read's share of
 * the first is added to its share of the second, and the first keeps none, so each row still sums
 * to 1. A pair naming a traversal outside the evidence is skipped.
 */
AnchorSiteEvidence pool_written_alleles(const AnchorSiteEvidence& evidence,
                                        const vector<pair<int, int>>& written_as);

}

#endif
