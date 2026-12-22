/// \file gbwtgraph_helper.cpp
///
/// Unit tests for the frequent kmers that weighted minimizers downweight.

#include "../gbwtgraph_helper.hpp"
#include "../gbwt_helper.hpp"
#include "../vg.hpp"

#include <gbwtgraph/index.h>
#include <omp.h>

#include "catch.hpp"

namespace vg {
namespace unittest {

namespace {

/// A chain of 90 nodes with one haplotype through all of them. Every third node holds the
/// same 24 bases, so the kmers inside it have 30 hits each. The other nodes hold bases from a
/// fixed pseudo-random sequence, whose kmers have about one hit each.
gbwtgraph::GBZ make_repeat_gbz() {
    VG graph;
    gbwt::vector_type path;
    uint64_t state = 0x2545F4914F6CDD1DULL;
    Node* previous = nullptr;
    for (size_t i = 0; i < 90; i++) {
        std::string bases;
        if (i % 3 == 0) {
            bases = "GATTACAGGCTTAACCGTATGCAT";
        } else {
            for (size_t j = 0; j < 30; j++) {
                state = state * 6364136223846793005ULL + 1442695040888963407ULL;
                bases.push_back("ACGT"[state >> 62]);
            }
        }
        Node* node = graph.create_node(bases);
        if (previous != nullptr) {
            graph.create_edge(previous, node);
        }
        previous = node;
        path.push_back(gbwt::Node::encode(node->id(), false));
    }
    return gbwtgraph::GBZ(get_gbwt({path}), graph, nullptr);
}

}

TEST_CASE("The space-efficient kmer counting finds the frequent kmers the library finds",
          "[minimizer][gbwtgraph_helper]") {
    const gbwtgraph::GBZ gbz = make_repeat_gbz();
    const size_t k = 11;
    const int threads_before = omp_get_max_threads();
    omp_set_num_threads(4);

    // The hash table starts as one shard at its smallest size, and as 1024 shards at width 20.
    for (size_t hash_table_width : { size_t(0), size_t(20) }) {
        // No kmer has more than 30 hits, the repeated node's kmers have more than 10, and with
        // a threshold of 0 every kmer counts as frequent.
        std::vector<size_t> found;
        for (size_t threshold : { size_t(0), size_t(10), size_t(29), size_t(30) }) {
            MinimizerIndexParameters params;
            params.minimizers(k, 5).weighted(true, threshold).kmer_counting(true, hash_table_width);
            const auto frequent = find_frequent_kmers(gbz, params);
            found.push_back(frequent.size());
            // The library's own count, by both of its algorithms.
            REQUIRE(frequent == gbwtgraph::frequent_kmers<gbwtgraph::Key64>(gbz.graph, k, threshold, true));
            REQUIRE(frequent == gbwtgraph::frequent_kmers<gbwtgraph::Key64>(gbz.graph, k, threshold, false));
            // And vg's fast counting gives the same list.
            params.kmer_counting(false, hash_table_width);
            REQUIRE(frequent == find_frequent_kmers(gbz, params));
        }
        REQUIRE(found[0] > found[1]);
        REQUIRE(found[1] >= 14);
        REQUIRE(found[2] >= 14);
        REQUIRE(found[3] == 0);
    }

    omp_set_num_threads(threads_before);
}

TEST_CASE("Frequent kmers are found only for weighted minimizers", "[minimizer][gbwtgraph_helper]") {
    const gbwtgraph::GBZ gbz = make_repeat_gbz();
    MinimizerIndexParameters params;
    params.minimizers(11, 5).weighted(false, 10).kmer_counting(true);
    REQUIRE(find_frequent_kmers(gbz, params).empty());
}

}
}
