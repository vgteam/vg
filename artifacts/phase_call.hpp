#ifndef VG_PHASE_CALL_HPP_INCLUDED
#define VG_PHASE_CALL_HPP_INCLUDED

#include <cstddef>
#include <cstdint>
#include <string>

/** \file
 * The phase of one site, which the linkage model gives and read phasing can change.
 */

namespace vg {

using namespace std;

/// The haplotype of a strand for which no panel haplotype is named, such as the second strand
/// of a ploidy-1 site, or a nested strand that could not be placed.
constexpr size_t NO_HAPLOTYPE = (size_t)-1;

/// One site's phasing, which says which strand carries which allele, and which panel
/// haplotype each strand copies there.
///
/// The pair is ordered, and the order is the phase. The `_first` allele is on the same strand
/// as every other `_first` allele in the same phase set.
struct PhaseCall {
    size_t record_key = 0;
    string contig;
    size_t position = 0;
    /// The candidate traversal on strand 0.
    ///
    /// A record's GT is phased from the traversals. A child chain's strand is found from them
    /// too, since the parent's crossing set is indexed by candidate traversal.
    int trav_first = -1;
    /// The candidate traversal on strand 1.
    int trav_second = -1;
    /// The panel haplotype strand 0 copies here, or `NO_HAPLOTYPE` where none
    /// is named. The mosaic writes it, whether or not it carries the strand's allele.
    size_t hap_first = NO_HAPLOTYPE;
    /// The panel haplotype strand 1 copies here, or `NO_HAPLOTYPE` where none
    /// is named. The mosaic writes it, whether or not it carries the strand's allele.
    size_t hap_second = NO_HAPLOTYPE;
    /// The ploidy, 1 or 2. At 1 there is one strand, and only the `_first` fields mean
    /// anything.
    size_t ploidy = 2;
    /// The site's start boundary node. The mosaic locates sites by their boundary nodes,
    /// since a reference position depends on the reference path.
    int64_t start_node = 0;
    /// The site's end boundary node.
    int64_t end_node = 0;
    /// The phase set. Phase is comparable only within one.
    size_t phase_set = 0;
    /// For a nested site at ploidy 1, which of the parent's two strands carries it, 0 or 1.
    ///
    /// It is -1 otherwise, including for a nested site whose parent could not be found or
    /// whose strand is not determined. The VCF writes it as `a|.` or `.|a`.
    int8_t nested_strand = -1;
    /// Whether nothing ordered the pair, so that the written phase is arbitrary.
    ///
    /// This happens at a heterozygous site where no panel haplotype on either strand carries
    /// either called allele, and the pair is then in sorted order.
    bool order_arbitrary = false;

    /// The site's level (see `LinkageCollector::SiteContext::level`). The mosaic writer uses it to
    /// find where a strand enters or leaves a nested chain, and to leave nested sites out when
    /// `MosaicParams::keep_nested` is off.
    uint8_t level = 0;
};

}

#endif
