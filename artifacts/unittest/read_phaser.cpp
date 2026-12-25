/// \file read_phaser.cpp
///
/// Unit tests for ReadPhaser, which orders the pairs of the staged heterozygous sites by the reads.

#include "../../src/unittest/catch.hpp"
#include "../read_phaser.hpp"
#include "support/phased_het_sites.hpp"

namespace vg {
namespace unittest {

using namespace vg::multipass;

/// Return whether the phase of `sites` puts allele 0 of site `key` on strand 0.
static bool zero_first(const PhasedHetSites& sites, size_t key) {
    return sites.phases.calls()[sites.phases.index().at(key)].trav_first == 0;
}

TEST_CASE("Read phasing swaps the strands of a site whose reads contradict the panel's order",
          "[read_phaser]") {
    PhasedHetSites sites;
    sites.add(1, 1000, 0);
    sites.add(2, 1100, 1);
    sites.add(3, 1200, 0);
    // A chain on strand 0 of site 2, at ploidy 1.
    StagedSite nested;
    nested.record_key = 4;
    nested.placement.parent_record_key = 2;
    nested.placement.level = 1;
    nested.genotype = {0};
    nested.ploidy = 1;
    sites.staged.add_nested(std::move(nested));
    sites.staged.gather_nested();
    LinkageCollector::PhaseCall& chain = sites.call(4, 1101);
    chain.ploidy = 1;
    chain.trav_second = -1;
    chain.nested_strand = 0;
    chain.level = 1;

    ReadStrandTable strands;
    ReadPhaser phaser;
    phaser.configure(true, ReadPhasingParams());
    phaser.phase(sites.staged, sites.phases, strands, PhasedHetSites::phase_set_id);

    // If these failed, the written phase would contradict the reads that span the sites.
    REQUIRE(strands.sites().size() == 3);
    REQUIRE(zero_first(sites, 1) == zero_first(sites, 3));
    REQUIRE(zero_first(sites, 1) != zero_first(sites, 2));
    REQUIRE(strands.flips().contains(2) != strands.flips().contains(1));
    // If this failed, a nested chain would stay on the strand its parent's allele left.
    const int strand = sites.phases.calls()[sites.phases.index().at(4)].nested_strand;
    REQUIRE((strand == 0) == zero_first(sites, 2));
}

TEST_CASE("Read phasing keeps the panel's order where no read says otherwise", "[read_phaser]") {
    ReadStrandTable strands;
    ReadPhaser phaser;

    SECTION("Where no read spans two sites") {
        PhasedHetSites sites;
        sites.add(1, 1000, 0);
        sites.add(2, 1100, 1, 0.0F, 1000);
        phaser.configure(true, ReadPhasingParams());
        phaser.phase(sites.staged, sites.phases, strands, PhasedHetSites::phase_set_id);
        // If this failed, sites that no read links would be swapped at random.
        REQUIRE(strands.sites().size() == 2);
        REQUIRE(strands.flips().empty());
        REQUIRE(zero_first(sites, 1));
        REQUIRE(zero_first(sites, 2));
    }

    SECTION("Where a site has no reads, or is homozygous") {
        PhasedHetSites sites;
        sites.add(1, 1000, 0);
        sites.add(2, 1100, 1);
        sites.add(3, 1200, 1);
        sites.site(2).score->phase_evidence.reset();
        sites.phases.calls()[2].trav_second = 0;
        phaser.configure(true, ReadPhasingParams());
        phaser.phase(sites.staged, sites.phases, strands, PhasedHetSites::phase_set_id);
        // If this failed, a site with nothing to order would be read as evidence.
        REQUIRE(strands.sites().size() == 1);
        REQUIRE(strands.sites()[0].record_key == 1);
        REQUIRE(zero_first(sites, 2));
    }

    SECTION("Where read phasing is off") {
        PhasedHetSites sites;
        sites.add(1, 1000, 0);
        sites.add(2, 1100, 1);
        phaser.configure(false, ReadPhasingParams());
        phaser.phase(sites.staged, sites.phases, strands, PhasedHetSites::phase_set_id);
        // If this failed, the option that turns read phasing off would not.
        REQUIRE(strands.sites().empty());
        REQUIRE(zero_first(sites, 2));
    }
}

}
}
