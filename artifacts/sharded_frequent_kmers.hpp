#ifndef VG_SHARDED_FREQUENT_KMERS_HPP_INCLUDED
#define VG_SHARDED_FREQUENT_KMERS_HPP_INCLUDED

/** \file sharded_frequent_kmers.hpp
 * Finds the kmers with many hits in a GBWTGraph, using all threads to count.
 */

#include <cstddef>
#include <vector>

#include <gbwtgraph/gbwtgraph.h>
#include <gbwtgraph/minimizer.h>

namespace vg {

/**
 * Return the kmers in the haplotypes that have more than `threshold` hits in the graph.
 *
 * A hit is a graph position where the kmer starts. A kmer and its reverse complement are the same
 * kmer, and the smaller of the two keys stands for both. The kmers are returned in sorted order.
 * `gbwtgraph::frequent_kmers()` returns the same kmers.
 *
 * We make four passes over the haplotypes, one for each base that a kmer can have in the middle, so
 * that only the kmers of one pass are in memory at a time. All OpenMP threads count in every pass.
 * The hash table of a pass is split into shards with a lock each, so the threads rarely wait for
 * each other.
 *
 * @param graph The graph whose haplotypes we take the kmers from.
 * @param k The length of a kmer, from 1 to 31 (`gbwtgraph::Key64::KMER_MAX_LENGTH`). For a longer
 * one, gbwtgraph prints errors and no kmer is returned.
 * @param threshold A kmer is returned if it has more hits than this. With 0, every kmer is returned.
 * @param hash_table_size The number of hash table cells that each pass starts with. Give a power
 * of 2 that is at least 1024. For any other number, gbwtgraph prints a warning and the pass starts
 * with 1024 cells. A pass that finds more kmers than fit uses more cells.
 * @param progress Whether to report the kmers found by each pass, and its time, on standard error.
 */
std::vector<gbwtgraph::Key64> sharded_frequent_kmers(const gbwtgraph::GBWTGraph& graph, size_t k,
                                                     size_t threshold, size_t hash_table_size,
                                                     bool progress = false);

}

#endif
