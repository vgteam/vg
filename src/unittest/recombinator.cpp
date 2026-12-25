/** \file
 *
 * Unit tests for recombinator.cpp: clipping gref fragments to a sampled graph,
 * selecting haplotypes in a subchain and in a tree piece, the structural penalty,
 * checking tree pieces, threading the generated haplotypes, and estimating kmer coverage.
 */

#include "../recombinator.hpp"

#include "catch.hpp"

#include <algorithm>
#include <cmath>
#include <iostream>
#include <map>
#include <sstream>
#include <string>
#include <vector>

namespace vg {

namespace unittest {

//------------------------------------------------------------------------------

namespace {

// gbwt::vector_type may store nodes in a narrower type than gbwt::node_type.
typedef gbwt::vector_type::value_type node_t;
node_t fwd(nid_t id) { return gbwt::Node::encode(id, false); }
node_t rev(nid_t id) { return gbwt::Node::encode(id, true); }

// Node length is the node id, so offsets are easy to predict.
size_t id_as_length(gbwt::node_type node) { return gbwt::Node::id(node); }

void check_piece(const PathPiece& piece, size_t start, size_t nodes, size_t bp_offset, size_t bp_length) {
    REQUIRE(piece.start == start);
    REQUIRE(piece.nodes == nodes);
    REQUIRE(piece.bp_offset == bp_offset);
    REQUIRE(piece.bp_length == bp_length);
}

} // anonymous namespace

//------------------------------------------------------------------------------

TEST_CASE("Paths are clipped to the nodes and edges of a GBWT index", "[gref][recombinator]") {
    gbwt::Verbosity::set(gbwt::Verbosity::SILENT);
    // Paths 1-2-3, 3-4, 5-6 and 8. Node 7 is inside the alphabet range but unused,
    // and nodes 4 and 5 are both present with no edge between them.
    gbwt::GBWTBuilder builder(gbwt::bit_length(rev(8)), 1024);
    std::vector<gbwt::vector_type> paths {
        { fwd(1), fwd(2), fwd(3) }, { fwd(3), fwd(4) }, { fwd(5), fwd(6) }, { fwd(8) }
    };
    for (const gbwt::vector_type& path : paths) {
        builder.insert(path, true);
    }
    builder.finish();
    const gbwt::DynamicGBWT& index = builder.index;
    REQUIRE(index.contains(fwd(7)));

    SECTION("a path that is entirely in the index is one piece") {
        gbwt::vector_type path { fwd(1), fwd(2), fwd(3) };
        auto pieces = clip_path_to_index(path, index, id_as_length);
        REQUIRE(pieces.size() == 1);
        check_piece(pieces[0], 0, 3, 0, 6);
    }

    SECTION("the reverse orientation is in the index too") {
        gbwt::vector_type path { rev(3), rev(2), rev(1) };
        auto pieces = clip_path_to_index(path, index, id_as_length);
        REQUIRE(pieces.size() == 1);
        check_piece(pieces[0], 0, 3, 0, 6);
    }

    SECTION("a missing node splits the path and still counts toward the offset") {
        gbwt::vector_type path { fwd(1), fwd(2), fwd(7), fwd(3), fwd(4) };
        auto pieces = clip_path_to_index(path, index, id_as_length);
        REQUIRE(pieces.size() == 2);
        check_piece(pieces[0], 0, 2, 0, 3);
        check_piece(pieces[1], 3, 2, 10, 7);
    }

    SECTION("present nodes without an edge between them are split") {
        gbwt::vector_type path { fwd(3), fwd(4), fwd(5), fwd(6) };
        auto pieces = clip_path_to_index(path, index, id_as_length);
        REQUIRE(pieces.size() == 2);
        check_piece(pieces[0], 0, 2, 0, 7);
        check_piece(pieces[1], 2, 2, 7, 11);
    }

    SECTION("a node outside the alphabet range is missing") {
        gbwt::vector_type path { fwd(2), fwd(100) };
        auto pieces = clip_path_to_index(path, index, id_as_length);
        REQUIRE(pieces.size() == 1);
        check_piece(pieces[0], 0, 1, 0, 2);
    }

    SECTION("nothing survives in an empty index") {
        gbwt::DynamicGBWT empty;
        gbwt::vector_type path { fwd(1), fwd(2) };
        REQUIRE(clip_path_to_index(path, empty, id_as_length).empty());
    }
}

//------------------------------------------------------------------------------

namespace {

// Sets the kmers of the subchain. Kmer `j` is the key `j + 1`, and it is in sequence `i`
// if `rows[i][j]` is `1`. Every kmer gets a placeholder count of 2 sequences. The
// sequences are not changed.
void set_kmer_rows(Haplotypes::Subchain& subchain, const std::vector<std::string>& rows) {
    size_t num_kmers = rows.front().size();
    sdsl::bit_vector matrix(rows.size() * num_kmers, 0);
    for (size_t i = 0; i < rows.size(); i++) {
        for (size_t j = 0; j < num_kmers; j++) {
            matrix[i * num_kmers + j] = (rows[i][j] == '1');
        }
    }
    subchain.kmers.clear();
    for (size_t j = 0; j < num_kmers; j++) {
        subchain.kmers.push_back(j + 1);
    }
    subchain.kmer_counts = sdsl::int_vector<0>(num_kmers, 2, 64);
    subchain.kmers_present = KmerPresenceMatrix(rows.size(), num_kmers, std::move(matrix));
}

// A GBZ graph with one subchain from node 1 to node 6 and four haplotypes:
// sequence 0: 1 2 4 6
// sequence 1: 1 3 4 6 (node 3 is 2000 bp)
// sequence 2: 1 2 5 6 (node 5 has 6 N bases)
// sequence 3: 1 2 4 6
struct SelectionFixture {
    gbwtgraph::GBZ gbz;
    gbwt::FragmentMap fragment_map;
    Haplotypes::Subchain subchain;
    hash_map<Haplotypes::Subchain::kmer_type, size_t> kmer_counts;
    double coverage = 30.0;

    SelectionFixture() {
        std::vector<gbwt::vector_type> paths {
            { fwd(1), fwd(2), fwd(4), fwd(6) }, { fwd(1), fwd(3), fwd(4), fwd(6) },
            { fwd(1), fwd(2), fwd(5), fwd(6) }, { fwd(1), fwd(2), fwd(4), fwd(6) }
        };
        gbwt::GBWT index = get_gbwt(paths);
        index.addMetadata();
        index.metadata.setSamples({ "s0", "s1", "s2", "s3" });
        index.metadata.setHaplotypes(paths.size());
        index.metadata.setContigs({ "chr" });
        for (size_t i = 0; i < paths.size(); i++) {
            index.metadata.addPath(i, 0, 0, 0);
        }

        gbwtgraph::NaiveGraph source;
        source.create_node(1, "GATTACAGATTACA");
        source.create_node(2, "ACGTA");
        std::string long_node;
        for (size_t i = 0; i < 500; i++) {
            long_node += "ACGT";
        }
        source.create_node(3, long_node);
        source.create_node(4, "CCCGG");
        source.create_node(5, "ACNNNNNNGT");
        source.create_node(6, "TTGACCA");
        this->gbz = gbwtgraph::GBZ(index, source);
        this->fragment_map = gbwt::FragmentMap(this->gbz.index.metadata, false);

        // Kmers 0 to 3 are in sequences 0 and 3, kmers 4 and 5 in sequence 1, and
        // kmer 6 in sequence 2. All of them are present in the sample, so without
        // limits the selection order is 0, 3, 1, 2.
        this->subchain.type = Haplotypes::Subchain::normal;
        this->subchain.start = fwd(1);
        this->subchain.end = fwd(6);
        this->subchain.placeholder = 0;
        for (size_t i = 0; i < paths.size(); i++) {
            // Sequence `i` starts at offset `i` of node 1.
            this->subchain.sequences.push_back({ gbwt::Path::encode(i, false), i });
        }
        set_kmer_rows(this->subchain, { "1111000", "0000110", "0000001", "1111000" });
        for (size_t j = 0; j < this->subchain.num_kmers(); j++) {
            this->kmer_counts[j + 1] = 30;
        }
    }

    // Returns the sequence offsets of the selected haplotypes.
    std::vector<size_t> select(const Recombinator::Parameters& parameters, const Recombinator::SelectionContext& context) const {
        Recombinator::Statistics statistics;
        auto selected = select_haplotypes(
            this->gbz, this->subchain, this->kmer_counts, this->coverage, 29, &statistics, nullptr, parameters, context
        );
        std::vector<size_t> result;
        for (const auto& [seq_offset, score] : selected) {
            result.push_back(seq_offset);
        }
        return result;
    }
};

} // anonymous namespace

TEST_CASE("Haplotype selection in a subchain", "[haplotypes][recombinator]") {
    SelectionFixture fixture;
    Recombinator::Parameters parameters;
    parameters.num_haplotypes = 4;
    Recombinator::SelectionContext context { .fragment_map = fixture.fragment_map };

    SECTION("the fixture is what the test expects") {
        for (size_t i = 0; i < 4; i++) {
            gbwt::edge_type pos(fixture.subchain.start, fixture.subchain.sequences[i].second);
            auto [node, offset] = fixture.gbz.index.LF(pos);
            REQUIRE(gbwt::Node::id(node) == (i == 1 ? 3 : 2));
        }
    }

    SECTION("without limits") {
        REQUIRE(fixture.select(parameters, context) == std::vector<size_t>({ 0, 3, 1, 2 }));
    }

    SECTION("new-bp limit") {
        parameters.max_new_bp = 1000;
        REQUIRE(fixture.select(parameters, context) == std::vector<size_t>({ 0, 3, 2, 0 }));
    }

    SECTION("new-bp limit with an escape") {
        parameters.max_new_bp = 1000;
        parameters.bp_escape = 1000.0; // 2 new sample kmers for 2000 bp.
        REQUIRE(fixture.select(parameters, context) == std::vector<size_t>({ 0, 3, 1, 2 }));
        parameters.bp_escape = 999.0;
        REQUIRE(fixture.select(parameters, context) == std::vector<size_t>({ 0, 3, 2, 0 }));
    }

    SECTION("the escape counts only sample kmers") {
        // Kmer 4 is absent from the sample, so sequence 1 now scores below sequence 2.
        fixture.kmer_counts[5] = 0;
        parameters.max_new_bp = 1000;
        parameters.bp_escape = 1000.0;
        REQUIRE(fixture.select(parameters, context) == std::vector<size_t>({ 0, 3, 2, 0 }));
        parameters.bp_escape = 2000.0;
        REQUIRE(fixture.select(parameters, context) == std::vector<size_t>({ 0, 3, 2, 1 }));
    }

    SECTION("the escape counts only kmers that the selected haplotypes lack") {
        // Sequence 3 also has kmer 4, and it becomes the first haplotype.
        set_kmer_rows(fixture.subchain, { "1111000", "0000110", "0000001", "1111100" });
        parameters.max_new_bp = 1000;
        parameters.bp_escape = 1000.0;
        REQUIRE(fixture.select(parameters, context) == std::vector<size_t>({ 3, 0, 2, 3 }));
        parameters.bp_escape = 2000.0;
        REQUIRE(fixture.select(parameters, context) == std::vector<size_t>({ 3, 0, 1, 2 }));
    }

    SECTION("the first haplotype is exempt from the new-bp limit") {
        // The bonus makes sequence 1 the best, and its 2000 bp node does not count
        // against it as the first haplotype.
        std::vector<gbwt::size_type> sources { fixture.subchain.sequences[1].first };
        context.sources = &sources;
        parameters.continuity_bonus = 10.0;
        parameters.max_new_bp = 1000;
        REQUIRE(fixture.select(parameters, context) == std::vector<size_t>({ 1, 0, 3, 2 }));
    }

    SECTION("with no candidate within the N-base limit, the best one is the first haplotype") {
        parameters.banned_samples = { "s0", "s1", "s3" };
        parameters.max_n_bp = 0;
        REQUIRE(fixture.select(parameters, context) == std::vector<size_t>({ 2, 2, 2, 2 }));
    }

    SECTION("N-base limit") {
        parameters.max_n_bp = 0;
        REQUIRE(fixture.select(parameters, context) == std::vector<size_t>({ 0, 3, 1, 0 }));
        parameters.max_n_bp = 6;
        REQUIRE(fixture.select(parameters, context) == std::vector<size_t>({ 0, 3, 1, 2 }));
    }

    SECTION("the N-base limit uses the N bases stored for the walks") {
        // The stored counts give sequence 3 the 6 N bases that the walk of sequence 2
        // has, so the selection shows that the stored counts are used.
        fixture.subchain.set_copies(std::vector<Haplotypes::Subchain::kmer_copies_type>(fixture.subchain.num_sequences()));
        fixture.subchain.set_walk_bases(33.5, { 0, 0, 0, 6 });
        parameters.max_n_bp = 0;
        REQUIRE(fixture.select(parameters, context) == std::vector<size_t>({ 0, 1, 2, 0 }));
    }

    SECTION("continuity bonus") {
        std::vector<gbwt::size_type> sources { fixture.subchain.sequences[2].first, gbwt::invalid_sequence() };
        context.sources = &sources;
        parameters.continuity_bonus = 10.0;
        REQUIRE(fixture.select(parameters, context).front() == 2);
    }

    SECTION("the model pair comes first and is exempt from the limits") {
        parameters.max_new_bp = 1000;
        parameters.max_n_bp = 0;
        std::pair<size_t, size_t> pair(2, 1);
        context.pair = &pair;
        REQUIRE(fixture.select(parameters, context) == std::vector<size_t>({ 2, 1, 0, 3 }));
    }

    SECTION("a haplotype may pair with itself") {
        std::pair<size_t, size_t> pair(0, 0);
        context.pair = &pair;
        REQUIRE(fixture.select(parameters, context) == std::vector<size_t>({ 0, 0, 3, 1 }));
    }

    SECTION("the model pair must be selectable") {
        parameters.banned_samples.emplace("s1");
        std::pair<size_t, size_t> pair(0, 1);
        context.pair = &pair;
        REQUIRE_THROWS_AS(fixture.select(parameters, context), std::runtime_error);
    }
}

TEST_CASE("Threading by similarity", "[haplotypes][recombinator]") {
    // Sequence `i` is GBWT sequence `2 * i`.
    std::vector<std::string> rows { "1100", "1110", "0011", "0001" };
    Haplotypes::Subchain subchain;
    subchain.type = Haplotypes::Subchain::normal;
    for (size_t i = 0; i < rows.size(); i++) {
        subchain.sequences.push_back({ 2 * i, 0 });
    }
    set_kmer_rows(subchain, rows);
    std::vector<std::pair<size_t, double>> selected { { 1, 0.0 }, { 3, 0.0 } };

    SECTION("an unmatched haplotype takes the closest unused selection") {
        // Sources: sequence 2 (closest to 3) and sequence 0 (closest to 1).
        std::vector<gbwt::size_type> sources { 4, 0 };
        std::vector<size_t> haplotype_to_selected(2, 2);
        sdsl::bit_vector selected_in_use(2, 0);
        thread_by_similarity(subchain, selected, sources, haplotype_to_selected, selected_in_use);
        REQUIRE(haplotype_to_selected == std::vector<size_t>({ 1, 0 }));
        REQUIRE(selected_in_use[0] == 1);
        REQUIRE(selected_in_use[1] == 1);
    }

    SECTION("matched haplotypes and used selections are kept") {
        std::vector<gbwt::size_type> sources { 0, 4 };
        std::vector<size_t> haplotype_to_selected { 2, 0 };
        sdsl::bit_vector selected_in_use(2, 0);
        selected_in_use[0] = true;
        thread_by_similarity(subchain, selected, sources, haplotype_to_selected, selected_in_use);
        REQUIRE(haplotype_to_selected == std::vector<size_t>({ 1, 0 }));
    }

    SECTION("repeated selections are used from the lowest index") {
        std::vector<std::pair<size_t, double>> repeated { { 1, 0.0 }, { 1, 0.0 }, { 3, 0.0 } };
        std::vector<gbwt::size_type> sources { 0, 0, gbwt::invalid_sequence() };
        std::vector<size_t> haplotype_to_selected(3, 3);
        sdsl::bit_vector selected_in_use(3, 0);
        thread_by_similarity(subchain, repeated, sources, haplotype_to_selected, selected_in_use);
        REQUIRE(haplotype_to_selected == std::vector<size_t>({ 0, 1, 3 }));
    }

    SECTION("a haplotype without a source in the subchain stays unmatched") {
        std::vector<gbwt::size_type> sources { 100, gbwt::invalid_sequence() };
        std::vector<size_t> haplotype_to_selected(2, 2);
        sdsl::bit_vector selected_in_use(2, 0);
        thread_by_similarity(subchain, selected, sources, haplotype_to_selected, selected_in_use);
        REQUIRE(haplotype_to_selected == std::vector<size_t>({ 2, 2 }));
        REQUIRE(selected_in_use[0] == 0);
    }
}

TEST_CASE("Model pair candidates in a subchain", "[haplotypes][recombinator]") {
    SelectionFixture fixture;
    Recombinator::Parameters parameters;
    pair_model::CountModel model { .mu = 15.0, .eps = 0.5, .r1 = 20.0, .r0 = 0.5 };
    pair_model::CountTable table = pair_model::count_table(model, std::vector<double>(pair_model::CountModel::MAX_COUNT + 1, 1.0));
    auto candidates = [&]() {
        return model_candidates(fixture.gbz, fixture.subchain, fixture.kmer_counts, table, fixture.fragment_map, 29, parameters);
    };
    // Returns the group that contains the sequence, or the number of groups.
    auto group_of = [](const pair_model::Candidates& result, size_t sequence) {
        for (size_t g = 0; g < result.size(); g++) {
            if (std::ranges::find(result.members[g], sequence) != result.members[g].end()) {
                return g;
            }
        }
        return result.size();
    };

    SECTION("groups, haplotypes, and the length of the subchain") {
        pair_model::Candidates result = candidates();
        REQUIRE(result.size() == 3);
        size_t g = group_of(result, 0);
        REQUIRE(result.members[g] == std::vector<size_t>({ 0, 3 }));
        // The haplotype of a sequence is (sample << 32) | phase.
        REQUIRE(result.haplotypes[g] == std::vector<std::uint64_t>({ 0, std::uint64_t(3) << 32 }));
        REQUIRE(group_of(result, 2) < result.size());
        REQUIRE(result.scores.size() == result.size() * result.size());
        // Sequence lengths are 31, 2026, 36, and 31 bp.
        REQUIRE(result.length == Approx(33.5));
    }

    SECTION("the subchain may store the bases of the walks") {
        // The stored length and N bases differ from those of the walks, where sequence 2
        // has the 6 N bases, so the result shows that the stored values are used.
        fixture.subchain.set_copies(std::vector<Haplotypes::Subchain::kmer_copies_type>(fixture.subchain.num_sequences()));
        fixture.subchain.set_walk_bases(100.0, { 0, 0, 0, 6 });
        REQUIRE(candidates().length == Approx(100.0));
        parameters.max_n_bp = 5;
        pair_model::Candidates result = candidates();
        REQUIRE(group_of(result, 3) == result.size());
        REQUIRE(group_of(result, 2) < result.size());
    }

    SECTION("a sequence over the N-base limit is not a candidate") {
        parameters.max_n_bp = 5;
        pair_model::Candidates result = candidates();
        REQUIRE(result.size() == 2);
        REQUIRE(group_of(result, 2) == result.size());
        parameters.max_n_bp = 6;
        REQUIRE(group_of(candidates(), 2) < candidates().size());
    }

    SECTION("unless every sequence that can be selected is over the limit") {
        parameters.max_n_bp = 0;
        parameters.banned_samples = { "s0", "s1", "s3" };
        pair_model::Candidates result = candidates();
        REQUIRE(result.size() == 1);
        REQUIRE(result.members[0] == std::vector<size_t>({ 2 }));
    }

    SECTION("if no sequence can be selected, every sequence is usable") {
        parameters.banned_samples = { "s0", "s1", "s2", "s3" };
        pair_model::Candidates result = candidates();
        REQUIRE(result.size() == 3);
        for (size_t i = 0; i < fixture.subchain.num_sequences(); i++) {
            REQUIRE(group_of(result, i) < result.size());
        }
    }
}

TEST_CASE("Structural penalty in haplotype selection", "[haplotypes][recombinator]") {
    SelectionFixture fixture;
    Recombinator::Parameters parameters;
    parameters.num_haplotypes = 4;
    Recombinator::SelectionContext context { .fragment_map = fixture.fragment_map };

    SECTION("no penalty without a weight") {
        parameters.sv_penalty = 0.0;
        REQUIRE(fixture.select(parameters, context) == std::vector<size_t>({ 0, 3, 1, 2 }));
    }

    SECTION("a structural run supported by the sample is not charged") {
        // Sequence 1 has 2000 bp of node 3 that no selected haplotype visits, but the
        // sample has both of its private kmers.
        parameters.sv_penalty = 1.0;
        REQUIRE(fixture.select(parameters, context) == std::vector<size_t>({ 0, 3, 1, 2 }));
    }

    SECTION("an unsupported structural run is charged") {
        // Without the sample kmers 4 and 5, all of the 2000 bp of node 3 are charged.
        fixture.kmer_counts[5] = 0;
        fixture.kmer_counts[6] = 0;
        std::vector<size_t> plain = fixture.select(parameters, context);
        parameters.sv_penalty = 1.0;
        std::vector<size_t> penalized = fixture.select(parameters, context);
        REQUIRE(std::ranges::find(plain, 1) != plain.end());
        REQUIRE(std::ranges::find(penalized, 1) == penalized.end());
    }

    SECTION("runs shorter than the run length are not charged") {
        fixture.kmer_counts[5] = 0;
        fixture.kmer_counts[6] = 0;
        std::vector<size_t> plain = fixture.select(parameters, context);
        parameters.sv_penalty = 1.0;
        parameters.sv_run_length = 2001; // Node 3 is 2000 bp.
        REQUIRE(fixture.select(parameters, context) == plain);
    }
}

TEST_CASE("Selection in a tree piece", "[haplotypes][recombinator]") {
    // Sequences 0 and 3 have the same walk through the piece and the same kmers.
    SelectionFixture fixture;
    Recombinator::Parameters parameters;
    parameters.sv_penalty = 0.0;
    const Haplotypes::Subchain& piece = fixture.subchain;
    size_t n = piece.num_sequences();
    auto select = [&](const std::vector<size_t>& source, const std::pair<size_t, size_t>* pair = nullptr) {
        return select_slots(fixture.gbz, fixture.fragment_map, piece, fixture.kmer_counts, fixture.coverage, 29, parameters, source, pair);
    };

    SECTION("with a large bonus, slots keep their sources") {
        parameters.tree_bonus = 10.0;
        REQUIRE(select({ 1, 2 }) == std::vector<size_t>({ 1, 2 }));
        REQUIRE(select({ 2, 2, 1 }) == std::vector<size_t>({ 2, 2, 1 }));
        REQUIRE(select({ 2, n }) == std::vector<size_t>({ 2, 0 }));
    }

    SECTION("with the default bonus, kmer scores can override the sources") {
        // The picks are 0 and 3. The source of slot 1 differs from them in 5 kmers and
        // the source of slot 0 in 6, so slot 1 chooses first.
        REQUIRE(select({ 1, 2 }) == std::vector<size_t>({ 3, 0 }));
        REQUIRE(select({ 2, n }) == std::vector<size_t>({ 0, 3 }));
    }

    SECTION("a slot without a source gets the best sequence") {
        REQUIRE(select({ n }) == std::vector<size_t>({ 0 }));
    }

    SECTION("a slot whose source cannot compete gets the closest pick") {
        // Without the source bonus, the pick is sequence 0, and the tie to the source
        // puts the slot back on sequence 3, which has the same walk.
        parameters.tree_bonus = 0.0;
        REQUIRE(select({ 3 }) == std::vector<size_t>({ 3 }));
        // Sequence 2 loses to sequence 0, which has a different walk.
        fixture.kmer_counts[7] = 0;
        REQUIRE(select({ 2 }) == std::vector<size_t>({ 0 }));
    }

    SECTION("the pair comes first") {
        parameters.tree_bonus = 0.0;
        std::pair<size_t, size_t> pair(2, 1);
        REQUIRE(select({ n, n }, &pair) == std::vector<size_t>({ 2, 1 }));
        // Slots on the pair members keep them.
        REQUIRE(select({ 1, 2 }, &pair) == std::vector<size_t>({ 1, 2 }));
    }

    SECTION("with no sequence that can be selected, slots stay on their sources") {
        parameters.banned_samples = { "s0", "s1", "s2", "s3" };
        REQUIRE(select({ 1, n }) == std::vector<size_t>({ 1, 1 }));
        REQUIRE(select({ n }) == std::vector<size_t>({ n }));
    }
}

TEST_CASE("Checking tree pieces against the haplotype information", "[haplotypes][recombinator]") {
    SelectionFixture fixture;
    Haplotypes haplotypes;
    haplotypes.header.k = 29;
    haplotypes.header.top_level_chains = 1;
    haplotypes.chains.resize(1);
    haplotypes.chains[0].offset = 0;
    haplotypes.chains[0].contig_name = "chr";
    // Subchain 1 is the giant snarl.
    Haplotypes::Subchain prefix;
    prefix.type = Haplotypes::Subchain::prefix;
    prefix.end = fwd(1);
    haplotypes.chains[0].subchains = { prefix, fixture.subchain };
    Haplotypes tree = haplotypes;
    Haplotypes::Subchain piece = fixture.subchain;
    piece.start = fwd(2);
    piece.end = fwd(4);
    piece.placeholder = 2;
    tree.chains[0].subchains = { piece };
    REQUIRE_NOTHROW(check_tree_pieces(fixture.gbz, haplotypes, tree));

    SECTION("same kmer length and chains") {
        Haplotypes other_k = tree;
        other_k.header.k = 31;
        REQUIRE_THROWS_AS(check_tree_pieces(fixture.gbz, haplotypes, other_k), std::runtime_error);
        Haplotypes other_contig = tree;
        other_contig.chains[0].contig_name = "other";
        REQUIRE_THROWS_AS(check_tree_pieces(fixture.gbz, haplotypes, other_contig), std::runtime_error);
    }

    SECTION("a piece must name a normal subchain") {
        for (size_t placeholder : { 0, 1, 3 }) {
            tree.chains[0].subchains[0].placeholder = placeholder;
            REQUIRE_THROWS_AS(check_tree_pieces(fixture.gbz, haplotypes, tree), std::runtime_error);
        }
    }

    SECTION("a piece must be in the graph") {
        tree.chains[0].subchains[0].end = fwd(7);
        REQUIRE_THROWS_AS(check_tree_pieces(fixture.gbz, haplotypes, tree), std::runtime_error);
        tree.chains[0].subchains[0].end = fwd(4);
        tree.chains[0].subchains[0].sequences[0].first = static_cast<Haplotypes::compact_sequence_type::first_type>(gbwt::Path::encode(4, false));
        REQUIRE_THROWS_AS(check_tree_pieces(fixture.gbz, haplotypes, tree), std::runtime_error);
    }

    SECTION("the listed giant snarls must match the subchains") {
        tree.tags.set(HaplotypePartitioner::GIANT_SNARLS_TAG, giant_snarls_tag(haplotypes, { { 0, 1 } }));
        REQUIRE(tree.tags.get(HaplotypePartitioner::GIANT_SNARLS_TAG) ==
            "0:1:" + std::to_string(fwd(1)) + ":" + std::to_string(fwd(6)));
        REQUIRE_NOTHROW(check_tree_pieces(fixture.gbz, haplotypes, tree));
        Haplotypes moved = haplotypes;
        moved.chains[0].subchains[1].end = fwd(4);
        REQUIRE_THROWS_AS(check_tree_pieces(fixture.gbz, moved, tree), std::runtime_error);
        tree.tags.set(HaplotypePartitioner::GIANT_SNARLS_TAG, "0:0:0:" + std::to_string(fwd(1)));
        REQUIRE_THROWS_AS(check_tree_pieces(fixture.gbz, haplotypes, tree), std::runtime_error);
        tree.tags.set(HaplotypePartitioner::GIANT_SNARLS_TAG, "0:1");
        REQUIRE_THROWS_AS(check_tree_pieces(fixture.gbz, haplotypes, tree), std::runtime_error);
    }

    SECTION("a piece must name a listed giant snarl") {
        Haplotypes two = haplotypes;
        two.chains[0].subchains.push_back(fixture.subchain);
        tree.tags.set(HaplotypePartitioner::GIANT_SNARLS_TAG, giant_snarls_tag(two, { { 0, 2 } }));
        REQUIRE_THROWS_AS(check_tree_pieces(fixture.gbz, two, tree), std::runtime_error);
    }
}

TEST_CASE("Validating the sampling parameters", "[haplotypes][recombinator]") {
    Recombinator::Parameters parameters;
    REQUIRE_NOTHROW(validate_recombinator_parameters(parameters));

    SECTION("the bp escape needs a new-bp limit") {
        parameters.bp_escape = 300.0;
        REQUIRE_THROWS_AS(validate_recombinator_parameters(parameters), std::runtime_error);
        parameters.max_new_bp = 1000;
        REQUIRE_NOTHROW(validate_recombinator_parameters(parameters));
    }

    SECTION("negative values") {
        Recombinator::Parameters bonus = parameters;
        bonus.continuity_bonus = -1.0;
        REQUIRE_THROWS_AS(validate_recombinator_parameters(bonus), std::runtime_error);
        Recombinator::Parameters escape = parameters;
        escape.max_new_bp = 1000;
        escape.bp_escape = -1.0;
        REQUIRE_THROWS_AS(validate_recombinator_parameters(escape), std::runtime_error);
    }

    SECTION("the model pair") {
        parameters.model_pair = true;
        parameters.num_haplotypes = 32;
        REQUIRE_NOTHROW(validate_recombinator_parameters(parameters));
        Recombinator::Parameters one = parameters;
        one.num_haplotypes = 1;
        REQUIRE_THROWS_AS(validate_recombinator_parameters(one), std::runtime_error);
        Recombinator::Parameters diploid = parameters;
        diploid.diploid_sampling = true;
        REQUIRE_THROWS_AS(validate_recombinator_parameters(diploid), std::runtime_error);
        Recombinator::Parameters haploid = parameters;
        haploid.haploid_scoring = true;
        REQUIRE_THROWS_AS(validate_recombinator_parameters(haploid), std::runtime_error);
    }

    SECTION("tree pieces") {
        Haplotypes tree;
        parameters.tree = &tree;
        REQUIRE_NOTHROW(validate_recombinator_parameters(parameters));
        Recombinator::Parameters diploid = parameters;
        diploid.diploid_sampling = true;
        REQUIRE_THROWS_AS(validate_recombinator_parameters(diploid), std::runtime_error);
        Recombinator::Parameters negative = parameters;
        negative.sv_penalty = -0.01;
        REQUIRE_THROWS_AS(validate_recombinator_parameters(negative), std::runtime_error);
        Recombinator::Parameters no_runs = parameters;
        no_runs.sv_run_length = 0;
        REQUIRE_THROWS_AS(validate_recombinator_parameters(no_runs), std::runtime_error);
    }

    SECTION("the model preset") {
        auto preset = Recombinator::Parameters::parse_preset("model");
        REQUIRE(preset);
        REQUIRE(*preset == Recombinator::Parameters::preset_model);
        Recombinator::Parameters model(*preset);
        REQUIRE(model.num_haplotypes == Recombinator::MODEL_NUM_HAPLOTYPES);
        REQUIRE(model.include_reference);
        REQUIRE(model.continuity_bonus == Recombinator::MODEL_CONTINUITY_BONUS);
        REQUIRE(model.max_new_bp == Recombinator::MODEL_MAX_NEW_BP);
        REQUIRE(model.bp_escape == Recombinator::MODEL_BP_ESCAPE);
        REQUIRE(model.max_n_bp == Recombinator::MODEL_MAX_N_BP);
        REQUIRE(model.similar_threading);
        REQUIRE(model.model_pair);
        REQUIRE_FALSE(model.diploid_sampling);
        REQUIRE_FALSE(model.haploid_scoring);
        REQUIRE_NOTHROW(validate_recombinator_parameters(model));
    }
}

//------------------------------------------------------------------------------

namespace {

typedef std::map<size_t, size_t> histogram_t;

// Adds a bell-shaped peak with the given height to the histogram.
void add_peak(histogram_t& histogram, double center, double stdev, double height) {
    for (size_t count = 2; count <= center + 5 * stdev; count++) {
        double z = (count - center) / stdev;
        size_t frequency = height * std::exp(-0.5 * z * z);
        if (frequency > 0) {
            histogram[count] += frequency;
        }
    }
}

// Estimates the coverage and checks whether there was a warning about it.
double estimate_coverage(const histogram_t& histogram, bool expect_warning, const Recombinator::Parameters& parameters = Recombinator::Parameters()) {
    std::ostringstream captured;
    std::streambuf* original = std::cerr.rdbuf(captured.rdbuf());
    double result = 0.0;
    try {
        result = get_or_estimate_coverage(histogram, parameters, Haplotypes::verbosity_silent);
    } catch (...) {
        std::cerr.rdbuf(original);
        throw;
    }
    std::cerr.rdbuf(original);
    REQUIRE((captured.str().find("unreliable") != std::string::npos) == expect_warning);
    return result;
}

} // anonymous namespace

TEST_CASE("Estimating kmer coverage", "[haplotypes][recombinator]") {
    histogram_t histogram;

    SECTION("a single peak") {
        add_peak(histogram, 30, 5, 10000);
        REQUIRE(estimate_coverage(histogram, false) == 30);
    }

    SECTION("a higher homozygous peak") {
        add_peak(histogram, 20, 4, 5000);
        add_peak(histogram, 40, 6, 10000);
        REQUIRE(estimate_coverage(histogram, false) == 40);
    }

    SECTION("a higher heterozygous peak") {
        add_peak(histogram, 20, 3, 10000);
        add_peak(histogram, 40, 6, 9000);
        REQUIRE(estimate_coverage(histogram, false) == 40);

        // Without diploid scoring, we do not look for the homozygous peak.
        Recombinator::Parameters haploid;
        haploid.haploid_scoring = true;
        double median = estimate_coverage(histogram, true, haploid);
        REQUIRE(median > 20);
        REQUIRE(median < 40);
    }

    SECTION("a saturated count that is not the mode does not matter") {
        // The kmers with the largest count move the median above the mode.
        histogram = { { 21, 40 }, { 22, 50 }, { 23, 45 }, { 24, 30 }, { 255, 49 } };
        REQUIRE(estimate_coverage(histogram, true) == 23);
    }

    SECTION("a saturated count as the mode") {
        add_peak(histogram, 39, 7, 10000);
        for (size_t count = 60; count < 255; count++) {
            histogram[count] += 20;
        }
        for (size_t cap : { 255, 1000 }) {
            histogram_t saturated = histogram;
            saturated[cap] = 30000;
            REQUIRE(estimate_coverage(saturated, false) == 39);
        }
    }

    SECTION("a saturated count as the mode with many other repeats") {
        // The repeats move the median just above the peak, and we fall back to the median.
        add_peak(histogram, 39, 7, 10000);
        for (size_t count = 60; count < 255; count++) {
            histogram[count] += 100;
        }
        histogram[255] = 30000;
        REQUIRE(estimate_coverage(histogram, true) == 40);
    }

    SECTION("a saturated count and a higher heterozygous peak") {
        add_peak(histogram, 20, 3, 10000);
        add_peak(histogram, 40, 6, 9000);
        histogram[255] = 30000;
        REQUIRE(estimate_coverage(histogram, false) == 40);
    }

    SECTION("a repeat peak far above the median") {
        add_peak(histogram, 39, 7, 10000);
        histogram[200] = 20000;
        histogram[210] = 1;
        double coverage = estimate_coverage(histogram, true);
        REQUIRE(coverage >= 39);
        REQUIRE(coverage <= 42);
    }

    SECTION("most kmers are saturated") {
        histogram[255] = 1000;
        REQUIRE(estimate_coverage(histogram, true) == 255);
        histogram[100] = 10;
        REQUIRE(estimate_coverage(histogram, true) == 255);
    }

    SECTION("no kmers") {
        REQUIRE(estimate_coverage(histogram, false) == 0);
    }

    SECTION("the coverage parameter overrides the estimate") {
        histogram[255] = 1000;
        Recombinator::Parameters parameters;
        parameters.coverage = 39;
        REQUIRE(estimate_coverage(histogram, false, parameters) == 39);
    }
}

//------------------------------------------------------------------------------

} // namespace unittest

} // namespace vg
