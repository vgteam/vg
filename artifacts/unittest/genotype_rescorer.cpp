/// \file genotype_rescorer.cpp
///
/// Unit tests for GenotypeRescorer, which corrects genotype likelihoods with the reads' strands.

#include "../../src/unittest/catch.hpp"
#include "../../src/alignment_scorer.hpp"
#include "../allele_likelihood.hpp"
#include "../genotype_rescorer.hpp"
#include "../read_phaser.hpp"
#include "../in_memory_read_source.hpp"
#include "support/nested_graph.hpp"
#include "support/phased_het_sites.hpp"

namespace vg {
namespace unittest {

using namespace vg::multipass;

namespace {

/// Two clear heterozygous sites and, between them, one whose reads tell its alleles apart poorly,
/// so that its own likelihoods favour a homozygote. All of its reads span the other two.
struct WeakSiteBetweenClearOnes {
    using Likelihoods = map<vector<int>, double>;

    PhasedHetSites sites;
    ReadStrandTable strands;
    TemperFit fit;
    GenotypeRescorer rescorer;
    NestedGraph nested;
    InMemorySiteReadSource source;
    QualAdjAlignmentScorer qual_scorer;
    MatrixAlignmentScorer plain_scorer;
    GraphAlignedAlleleLikelihoodCalculator calculator{nested.graph, source, qual_scorer,
                                                      plain_scorer};
    ReadLikelihoodSnarlCaller genotyper{calculator};
    const Likelihoods weak_lls{{{0, 0}, 0.0}, {{0, 1}, -1.0}, {{1, 1}, -20.0}};

    WeakSiteBetweenClearOnes() {
        sites.add(1, 1000, 0);
        sites.add(2, 1100, 0, 0.5F);
        sites.add(3, 1200, 0);
        weak().genotype_lls = weak_lls;
        rescorer.set_site_reader(SiteReader{nullptr, nullptr, &genotyper});
    }

    SiteScore& weak() { return *sites.site(2).score; }

    /// Phase the sites by their reads and correct their likelihoods, as one round of
    /// re-genotyping with at most `passes` linkage passes does.
    bool rescore(size_t passes, bool enable = true) {
        ReadPhaser phaser;
        phaser.configure(true, ReadPhasingParams());
        phaser.phase(sites.staged, sites.phases, strands, PhasedHetSites::phase_set_id);
        RegenotypeParams params;
        params.temper = 1.0;
        rescorer.configure(enable, params, passes);
        return rescorer.rescore(sites.staged, sites.phases, strands, fit,
                                PhasedHetSites::phase_set_id, false);
    }
};

}

TEST_CASE("Reads whose strands their other sites give move a weak site to the heterozygote",
          "[genotype_rescorer]") {
    WeakSiteBetweenClearOnes fixture;
    REQUIRE(fixture.rescore(2));
    // If these failed, re-genotyping would not use the phase of the reads, or would change a
    // homozygote, which the phase says nothing about.
    const auto& lls = fixture.weak().genotype_lls;
    REQUIRE(lls.at({0, 1}) > lls.at({0, 0}));
    REQUIRE(lls.at({0, 0}) == 0.0);
    REQUIRE(lls.at({1, 1}) == -20.0);
    REQUIRE(fixture.rescorer.last_counters().moved_hom_to_het == 1);
    // If this failed, GQ would be that of the genotype the site no longer has.
    REQUIRE(fixture.weak().gq > 0.0);

    // If these failed, each round would add its correction to the last round's.
    const double once = lls.at({0, 1});
    REQUIRE(*fixture.weak().uncorrected_lls == fixture.weak_lls);
    fixture.rescore(2);
    REQUIRE(fixture.weak().genotype_lls.at({0, 1}) == Approx(once));
}

TEST_CASE("Re-genotyping leaves likelihoods alone where it has nothing to say or may not say it",
          "[genotype_rescorer]") {
    WeakSiteBetweenClearOnes fixture;

    SECTION("With one linkage pass the correction is counted and thrown away") {
        // If this failed, GL and QUAL would change while the genotypes stood still.
        REQUIRE(fixture.rescore(1));
        REQUIRE(fixture.rescorer.last_counters().sites_would_move == 1);
        REQUIRE(fixture.weak().genotype_lls == fixture.weak_lls);
        REQUIRE(fixture.weak().uncorrected_lls == nullptr);
    }

    SECTION("When it is off") {
        // If this failed, the option that turns re-genotyping off would not.
        REQUIRE(!fixture.rescore(2, false));
        REQUIRE(fixture.weak().genotype_lls == fixture.weak_lls);
    }

    SECTION("At a site none of whose reads spans another site") {
        for (uint64_t& key : fixture.weak().phase_evidence->read_key) {
            key += 1000;
        }
        // If this failed, a site would confirm its own genotype with its own reads.
        REQUIRE(!fixture.rescore(2));
        REQUIRE(fixture.weak().genotype_lls == fixture.weak_lls);
    }

    SECTION("At a site with no reads") {
        fixture.weak().phase_evidence.reset();
        // If this failed, a site with no evidence would be corrected or would crash the pass.
        REQUIRE(!fixture.rescore(2));
        REQUIRE(fixture.weak().genotype_lls == fixture.weak_lls);
    }
}

}
}
