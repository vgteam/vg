/// \file tree_genotyper.cpp
///
/// Unit tests for TreeGenotyper, which genotypes and stages a top-level site and those below it.

#include "../../src/unittest/catch.hpp"
#include "../../src/alignment_scorer.hpp"
#include "../../src/path.hpp"
#include "../../src/traversal_support.hpp"
#include "../allele_likelihood.hpp"
#include "../candidate_finder.hpp"
#include "../genotype_linker.hpp"
#include "../ploidy_regions.hpp"
#include "../read_likelihood_caller.hpp"
#include "../tree_genotyper.hpp"
#include "../vcf_record.hpp"
#include "../in_memory_read_source.hpp"
#include "support/positioned_nested_graph.hpp"

#include <limits>
#include <sstream>
#include <vector>

namespace vg {
namespace unittest {

using namespace vg::multipass;

namespace {

/// The nested fixture graph with a path "alt" along the edge from 1 to 8 and a path "other" through
/// node 6, reads, and a genotyper of its sites.
struct GenotypedTree {
    PositionedNestedGraph fixture{{{"alt", {1, 8}}, {"other", {1, 2, 6, 7, 8}}}};
    InMemorySiteReadSource source;
    QualAdjAlignmentScorer qual_scorer;
    MatrixAlignmentScorer plain_scorer;
    GraphAlignedAlleleLikelihoodCalculator calculator{fixture.graph, source, qual_scorer,
                                                      plain_scorer};
    ReadLikelihoodSnarlCaller genotyper{calculator};
    PathTraversalFinder walk_finder{fixture.graph};
    const ReferencePathTable ref_paths{{"ref"}, {0}, {2}};
    CandidateFinder candidates{fixture.graph, walk_finder, ref_paths,
                               make_pair((size_t)0, std::numeric_limits<size_t>::max())};
    GenotypeLinker linker;
    StagedSiteTable staged;
    DescentPolicy policy;
    DescentCounters counters;
    PloidyRegions ploidies;
    TreeGenotyper tree;

    /// Add `depth` reads along the whole of the path that visits `nodes`.
    void read(const vector<nid_t>& nodes, size_t depth) {
        for (size_t i = 0; i < depth; ++i) {
            Alignment aln;
            aln.set_name("read" + std::to_string(nodes.size()) + "_" + std::to_string(i));
            string sequence;
            for (nid_t id : nodes) {
                const string bases = fixture.graph.get_sequence(fixture.nested.handle(id));
                Mapping* mapping = aln.mutable_path()->add_mapping();
                mapping->mutable_position()->set_node_id(id);
                Edit* edit = mapping->add_edit();
                edit->set_from_length((int32_t)bases.size());
                edit->set_to_length((int32_t)bases.size());
                sequence += bases;
            }
            aln.set_quality(string(sequence.size(), (char)30));
            aln.set_sequence(sequence);
            aln.set_mapping_quality(60);
            source.add(aln);
        }
    }

    /// Genotype the site from node `start` to node `end` as a top-level site, and gather what was
    /// staged.
    bool genotype(nid_t start, nid_t end, bool nested_calling = true) {
        policy.configure(&fixture.graph, &fixture.sites, &counters);
        staged.start(1);
        tree.configure(
            TreeGenotyper::Parts{
                .graph = &fixture.graph,
                .candidates = &candidates,
                .genotyper = &genotyper,
                .linker = &linker,
                .staged_sites = &staged,
                .descent_policy = &policy,
                .descent_counters = &counters,
                .ploidy_regions = &ploidies,
                .ref_paths = &ref_paths,
                .site_id = [this](const handle_t& first, const handle_t& last) {
                    return ">" + std::to_string(fixture.graph.get_id(first)) + ">"
                           + std::to_string(fixture.graph.get_id(last));
                },
                .sites = &fixture.sites,
            },
            TreeGenotyper::Options{.nested_calling = nested_calling});
        const bool genotyped = tree.genotype(fixture.site(start, end));
        staged.gather_nested();
        return genotyped;
    }

    /// Get the staged site `id`, or null if it was not staged.
    const StagedSite* staged_site(const string& id) {
        const unordered_map<size_t, StagedSite*> by_key = staged.by_key();
        const auto found = by_key.find(record_key_of(id));
        return found == by_key.end() ? nullptr : found->second;
    }
};

}

TEST_CASE("The sites below a top-level site are genotyped at the copies its call gives them",
          "[tree_genotyper]") {
    GenotypedTree tree;
    tree.read(tree.fixture.ref_nodes, 12);
    tree.read({1, 8}, 12);
    REQUIRE(tree.genotype(1, 8));

    // One strand deletes everything between nodes 1 and 8.
    const StagedSite* top = tree.staged_site(">1>8");
    REQUIRE(top != nullptr);
    REQUIRE(top->genotype.size() == 2);
    REQUIRE(top->genotype[0] != top->genotype[1]);
    REQUIRE(tree.staged.queued_count() == 1);

    // If these failed, a site beside a deletion would be genotyped with a strand it does not have.
    const StagedSite* middle = tree.staged_site(">2>7");
    const StagedSite* inner = tree.staged_site(">3>5");
    REQUIRE(middle != nullptr);
    REQUIRE(inner != nullptr);
    REQUIRE(middle->ploidy == 1);
    REQUIRE(middle->genotype.size() == 1);
    REQUIRE(middle->region_ploidy == 2);
    REQUIRE(middle->score->alt_ploidy_info != nullptr);
    REQUIRE(inner->ploidy == 1);
    // If these failed, the later passes could not find a site's parent.
    REQUIRE(middle->placement.level == 1);
    REQUIRE(middle->placement.parent_record_key == top->record_key);
    REQUIRE(inner->placement.level == 2);
    REQUIRE(inner->placement.parent_record_key == middle->record_key);
}

TEST_CASE("A top-level site that is not genotyped has nothing staged below it",
          "[tree_genotyper]") {
    GenotypedTree tree;
    tree.read(tree.fixture.ref_nodes, 12);

    SECTION("Without nested calling the site alone is staged") {
        REQUIRE(tree.genotype(1, 8, false));
        // If this failed, nested sites would be written without the option that asks for them.
        REQUIRE(tree.staged_site(">1>8") != nullptr);
        REQUIRE(tree.staged.nested().empty());
    }

    SECTION("In a region of ploidy 0 the site is done, with no record") {
        std::istringstream ploidy_bed("ref\t0\t1000\t0\n");
        tree.ploidies = PloidyRegions(ploidy_bed, "ploidy 0");
        // If these failed, a region the sample lacks would get records, or its nested sites would
        // be called in the site's place.
        REQUIRE(tree.genotype(1, 8));
        REQUIRE(tree.staged.queued_count() == 0);
        REQUIRE(tree.staged.nested().empty());
    }

    SECTION("A site longer than the longest allowed fails, so that its children are tried") {
        CandidateFinder too_small(tree.fixture.graph, tree.walk_finder, tree.ref_paths,
                                  make_pair((size_t)0, (size_t)1));
        tree.read({1, 8}, 12);
        // The top site's walks are longer than the one base allowed.
        tree.policy.configure(&tree.fixture.graph, &tree.fixture.sites, &tree.counters);
        tree.staged.start(1);
        tree.tree.configure(
            TreeGenotyper::Parts{.graph = &tree.fixture.graph,
                                 .candidates = &too_small,
                                 .genotyper = &tree.genotyper,
                                 .linker = &tree.linker,
                                 .staged_sites = &tree.staged,
                                 .descent_policy = &tree.policy,
                                 .descent_counters = &tree.counters,
                                 .ploidy_regions = &tree.ploidies,
                                 .ref_paths = &tree.ref_paths,
                                 .sites = &tree.fixture.sites},
            TreeGenotyper::Options{.nested_calling = true});
        // If this failed, a site too long to genotype would hide the sites inside it.
        REQUIRE(!tree.tree.genotype(tree.fixture.site(1, 8)));
        REQUIRE(tree.staged.queued_count() == 0);
    }
}

}
}
