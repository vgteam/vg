/// \file genotype_linker.cpp
///
/// Unit tests for GenotypeLinker, which makes nested chains follow their parents' chosen genotypes.

#include "../../src/unittest/catch.hpp"
#include "../../src/alignment_scorer.hpp"
#include "../allele_likelihood.hpp"
#include "../genotype_linker.hpp"
#include "../phase_table.hpp"
#include "../read_likelihood_caller.hpp"
#include "../staged_site.hpp"
#include "../in_memory_read_source.hpp"
#include "support/positioned_nested_graph.hpp"

#include <map>
#include <memory>
#include <vector>

namespace vg {
namespace unittest {

using namespace vg::multipass;

namespace {

constexpr size_t TOP = 1;
constexpr size_t MIDDLE = 2;
constexpr size_t INNER = 3;

/// The sites 1 to 8, 2 to 7 and 3 to 5 staged under one another, each with its reference walk as
/// allele 0 and the walk that leaves the next site out as allele 1, so that allele 0 alone crosses
/// the site below. The nested sites are called at ploidy 2 and scored at ploidy 1 as well.
struct NestedChains {
    PositionedNestedGraph fixture;
    StagedSiteTable staged;
    PhaseTable phases;
    GenotypeLinker linker;

    InMemorySiteReadSource source;
    QualAdjAlignmentScorer qual_scorer;
    MatrixAlignmentScorer plain_scorer;
    GraphAlignedAlleleLikelihoodCalculator calculator{fixture.graph, source, qual_scorer,
                                                      plain_scorer};
    ReadLikelihoodSnarlCaller genotyper{calculator};

    NestedChains() {
        staged.start(1);
        StagedSite top = site(TOP, 1, 8, {{1, 2, 3, 4, 5, 7, 8}, {1, 8}});
        top.genotype = {0, 0};
        staged.add_top_level(std::move(top));
        staged.add_nested(chain(MIDDLE, 1, TOP, 2, 7, {{2, 3, 4, 5, 7}, {2, 6, 7}}));
        staged.add_nested(chain(INNER, 2, MIDDLE, 3, 5, {{3, 4, 5}, {3, 5}}));
        staged.gather_nested();
        linker.set_site_reader(SiteReader{&fixture.graph, &fixture.sites, &genotyper});
    }

    /// Get the staged site `key`.
    StagedSite& at(size_t key) { return *staged.by_key().at(key); }

    /// Phase the site `key` with the alleles `first` and `second`, or `first` alone if `second` is
    /// negative.
    void choose(size_t key, int first, int second) {
        PhaseTable::PhaseCall call;
        call.record_key = key;
        call.contig = "ref";
        call.trav_first = first;
        call.trav_second = second;
        call.ploidy = second < 0 ? 1 : 2;
        phases.calls().push_back(call);
    }

private:
    StagedSite site(size_t key, nid_t start, nid_t end, const vector<vector<nid_t>>& walks) {
        StagedSite made;
        made.id = "site" + std::to_string(key);
        made.record_key = key;
        made.net = fixture.site(start, end);
        for (const vector<nid_t>& nodes : walks) {
            made.alleles.walks.push_back(fixture.walk(nodes));
        }
        made.alleles.ref_allele = 0;
        made.reference.path_name = "ref";
        // Four panel haplotypes, two with each allele.
        made.panel_cache = vector<int>{0, 1, 0, 1};
        made.score = make_unique<SiteScore>();
        made.score->genotype_lls = {{{0, 0}, -30.0}, {{0, 1}, 0.0}, {{1, 1}, -30.0}};
        return made;
    }

    StagedSite chain(size_t key, size_t level, size_t parent, nid_t start, nid_t end,
                     const vector<vector<nid_t>>& walks) {
        StagedSite made = site(key, start, end, walks);
        made.placement.parent_record_key = parent;
        made.placement.level = level;
        made.placement.parent_crossing.insert(0);
        made.placement.chain_key = (size_t)start;
        made.genotype = {0, 1};
        made.ploidy = 2;
        made.score->alt_ploidy_best = {0};
        made.score->alt_ploidy_info = make_unique<SiteScore>();
        made.score->alt_ploidy_info->ploidy = 1;
        made.score->alt_ploidy_info->genotype_lls = {{{0}, 0.0}, {{1}, -5.0}};
        return made;
    }
};

}

TEST_CASE("A nested chain follows the genotype the linkage model moves its parent to",
          "[genotype_linker]") {
    NestedChains chains;
    LinkageCollector model(LinkageModel::Params{}, 4);
    const PanelLookup panel;
    chains.linker.configure(&model, &panel);
    // The direct call of the top site is 0/0, which its likelihoods do not favour.
    for (const size_t key : {TOP, MIDDLE, INNER}) {
        REQUIRE(chains.linker.file(chains.at(key)));
    }
    chains.linker.link(chains.staged, chains.phases, true);
    // If these failed, a chain would be written with two copies under a parent carrying one.
    REQUIRE(chains.linker.chosen_genotype(chains.at(TOP)) == vector<int>{0, 1});
    REQUIRE(chains.at(MIDDLE).ploidy == 1);
    REQUIRE(chains.at(MIDDLE).genotype == vector<int>{0});
    REQUIRE(chains.at(MIDDLE).score->genotype_lls.size() == 2);
    // If this failed, the chain's own children would not follow it: its one allele crosses the
    // inner chain.
    REQUIRE(chains.at(INNER).ploidy == 1);
    REQUIRE(!chains.at(INNER).dropped);
    // If this failed, the phase would name two strands at a chain with one.
    const PhaseTable::PhaseCall& middle =
        chains.phases.calls()[chains.phases.index().at(MIDDLE)];
    REQUIRE(middle.ploidy == 1);
    REQUIRE(middle.nested_strand >= 0);
    // If this failed, a later pass could not bring the chain back to two copies.
    REQUIRE(chains.at(MIDDLE).score->alt_ploidy_info->ploidy == 2);
    REQUIRE(chains.at(MIDDLE).score->alt_ploidy_best == vector<int>{0, 1});
}

TEST_CASE("The linkage model is given only read-likelihood calls of one or two known alleles",
          "[genotype_linker]") {
    NestedChains chains;
    StagedSite& top = chains.at(TOP);
    // If this failed, a run without the linkage model would crash.
    REQUIRE(!chains.linker.file(top));

    LinkageCollector model(LinkageModel::Params{}, 4);
    const PanelLookup panel;
    chains.linker.configure(&model, &panel);
    // If these failed, the model would link sites through alleles they do not have.
    for (const vector<int>& genotype : vector<vector<int>>{{}, {0, -1}, {0, 0, 1}}) {
        top.genotype = genotype;
        REQUIRE(!chains.linker.file(top));
    }
    REQUIRE(!model.has_entry(TOP));
    // A haploid call is filed.
    top.genotype = {0};
    top.score->genotype_lls = {{{0}, 0.0}, {{1}, -5.0}};
    REQUIRE(chains.linker.file(top));
    REQUIRE(model.has_entry(TOP));
}

TEST_CASE("A site filed again takes the place of its old entry in the linkage model",
          "[genotype_linker]") {
    NestedChains chains;
    StagedSite& top = chains.at(TOP);
    // Without a linkage model there is nothing to take out.
    REQUIRE(!chains.linker.remove(TOP));

    LinkageCollector model(LinkageModel::Params{}, 4);
    const PanelLookup panel;
    chains.linker.configure(&model, &panel);
    REQUIRE(chains.linker.file(top));
    // If this failed, the model would link one site twice.
    chains.linker.refile(TOP, top);
    REQUIRE(model.has_entry(TOP));
    REQUIRE(model.num_duplicate_live_keys() == 0);
    REQUIRE(chains.linker.remove(TOP));
    REQUIRE(!model.has_entry(TOP));
    REQUIRE(!chains.linker.remove(TOP));
}

TEST_CASE("A nested chain is given the copies its parent's chosen pair carries",
          "[genotype_linker]") {
    NestedChains chains;

    SECTION("A pair that does not cross the chain drops it and everything under it") {
        chains.choose(TOP, 1, 1);
        chains.choose(MIDDLE, 0, 0);
        chains.linker.link(chains.staged, chains.phases, true);
        // If these failed, records would be written inside a deletion of both strands.
        REQUIRE(chains.at(MIDDLE).dropped);
        REQUIRE(chains.at(INNER).dropped);

        // If this failed, a chain dropped in one pass could not come back in the next, which
        // decides it again.
        chains.linker.link(chains.staged, chains.phases, true);
        REQUIRE(!chains.at(MIDDLE).dropped);
        REQUIRE(!chains.at(INNER).dropped);
    }

    SECTION("A haploid parent that crosses the chain gives it one copy") {
        chains.choose(TOP, 0, -1);
        chains.linker.link(chains.staged, chains.phases, true);
        // If this failed, a chain on a haploid contig would be called diploid.
        REQUIRE(chains.at(MIDDLE).ploidy == 1);
        REQUIRE(chains.at(MIDDLE).genotype == vector<int>{0});
    }

    SECTION("A chain with no answer at the ploidy it should have keeps the one it was called at") {
        chains.choose(TOP, 0, 1);
        chains.at(MIDDLE).score->alt_ploidy_best.clear();
        chains.at(MIDDLE).score->alt_ploidy_info.reset();
        const GenotypeLinker::PassCounts counts =
            chains.linker.link(chains.staged, chains.phases, true);
        // If these failed, the record would have a ploidy its likelihoods were not scored at.
        REQUIRE(counts.ploidy_unscored == 1);
        REQUIRE(chains.at(MIDDLE).ploidy == 2);
        REQUIRE(chains.at(MIDDLE).genotype == vector<int>{0, 1});
    }
}

}
}
