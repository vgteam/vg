/// \file unittest/sharded_frequent_kmers.cpp
///
/// Unit tests for sharded_frequent_kmers().

#include <algorithm>
#include <string>
#include <utility>
#include <vector>

#include <gbwtgraph/gbz.h>
#include <gbwtgraph/index.h>
#include <omp.h>

#include "../../src/gbwt_helper.hpp"
#include "../../src/unittest/catch.hpp"
#include "../../src/utility.hpp"
#include "../../src/vg.hpp"
#include "../sharded_frequent_kmers.hpp"

namespace vg {
namespace unittest {

namespace {

/// The length of the kmers that the tests count.
const size_t K = 15;

/// The sequence of the repeated node of the test graph. It holds 24 - 15 + 1 = 10 kmers.
const std::string REPEAT = "GATTACAGGCTTAACCGTATGCAT";

/// The number of kmers in REPEAT.
const size_t REPEAT_KMERS = 10;

/// The number of copies of the repeated node in the test graph. Each kmer inside REPEAT has this
/// many hits.
const size_t COPIES = 2000;

/// Make a graph that is a chain of 6000 nodes, with one haplotype through all of them. Every third
/// node holds REPEAT. Each other node holds 30 random bases. A kmer that takes one base from such a
/// node has about COPIES / 4 hits, because that base is random. A kmer that takes more bases from
/// it has fewer. gbwtgraph hands the nodes to threads 1024 at a time, so several threads count the
/// kmers of this graph.
gbwtgraph::GBZ make_repeat_gbz() {
    VG graph;
    gbwt::vector_type path;
    Node* previous = nullptr;
    for (size_t i = 0; i < 3 * COPIES; i++) {
        Node* node = graph.create_node(i % 3 == 0 ? REPEAT : pseudo_random_sequence(30, i));
        if (previous != nullptr) {
            graph.create_edge(previous, node);
        }
        previous = node;
        path.push_back(static_cast<gbwt::vector_type::value_type>(gbwt::Node::encode(node->id(), false)));
    }
    return gbwtgraph::GBZ(get_gbwt({path}), graph, nullptr);
}

/// The numbers of hash table cells that the tests count in. A table of 2^10 cells is one shard, and
/// a table of 2^20 cells has all 2^10 shards.
const std::vector TABLE_SIZES { size_t(1) << 10, size_t(1) << 20 };

/// Return the frequent kmers that the space-efficient algorithm of gbwtgraph finds.
std::vector<gbwtgraph::Key64> library_frequent_kmers(const gbwtgraph::GBZ& gbz, size_t threshold) {
    return gbwtgraph::frequent_kmers<gbwtgraph::Key64>(gbz.graph, K, threshold, true);
}

}

TEST_CASE("sharded_frequent_kmers() returns the kmers with more hits than the threshold",
          "[sharded_frequent_kmers]") {
    const gbwtgraph::GBZ gbz = make_repeat_gbz();
    const int threads_before = omp_get_max_threads();
    omp_set_num_threads(4);

    // Each threshold with the number of kmers that have more hits. A kmer inside REPEAT has COPIES
    // hits, and every other kmer has fewer than half as many.
    const std::vector<std::pair<size_t, size_t>> expected_kmers_by_threshold {
        { COPIES / 2, REPEAT_KMERS },
        { COPIES - 1, REPEAT_KMERS },
        { COPIES, 0 }
    };
    for (size_t cells : TABLE_SIZES) {
        for (const auto& [threshold, expected_kmers] : expected_kmers_by_threshold) {
            const std::vector<gbwtgraph::Key64> frequent = sharded_frequent_kmers(gbz.graph, K, threshold, cells);
            REQUIRE(frequent.size() == expected_kmers);
            REQUIRE(frequent == library_frequent_kmers(gbz, threshold));
            // Comparing keys ignores the mark that the hash table puts on the key of a kmer with two
            // or more hits. A returned key must be without it.
            REQUIRE(std::ranges::none_of(frequent, &gbwtgraph::Key64::is_pointer));
        }
    }

    omp_set_num_threads(threads_before);
}

TEST_CASE("sharded_frequent_kmers() returns every kmer for a threshold of 0",
          "[sharded_frequent_kmers]") {
    const gbwtgraph::GBZ gbz = make_repeat_gbz();
    const int threads_before = omp_get_max_threads();
    omp_set_num_threads(4);

    const std::vector<gbwtgraph::Key64> every_kmer = library_frequent_kmers(gbz, 0);
    // The graph has more kmers than the ones of REPEAT.
    REQUIRE(every_kmer.size() > REPEAT_KMERS);
    for (size_t cells : TABLE_SIZES) {
        REQUIRE(sharded_frequent_kmers(gbz.graph, K, 0, cells) == every_kmer);
    }

    omp_set_num_threads(threads_before);
}

}
}
