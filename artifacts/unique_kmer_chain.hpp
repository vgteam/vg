#ifndef VG_UNIQUE_KMER_CHAIN_HPP_INCLUDED
#define VG_UNIQUE_KMER_CHAIN_HPP_INCLUDED

/** \file unique_kmer_chain.hpp
 *
 * Chains of the k-mers that occur once in each of two sequences, and the segments of the
 * sequences that lie on a chain: how the scaffolder finds where a contig lies along another
 * sequence.
 */

#include <cstdint>
#include <string>
#include <utility>
#include <vector>

#include "contig_scaffold.hpp"

namespace vg::multipass {

using namespace std;

/// A shared anchor: where it is on the first string compared and on the second.
struct Anchor {
    uint32_t first;
    uint32_t second;
};

/// The anchors of one string: the codes of the 31-mers that occur once in it, in order, and
/// where each begins.
struct Unique {
    vector<uint64_t> codes;
    vector<uint32_t> positions;
};

/// The 2-bit code of each base, and 4 for anything else.
constexpr uint8_t base_code(char base) {
    switch (base) {
    case 'A': case 'a': return 0;
    case 'C': case 'c': return 1;
    case 'G': case 'g': return 2;
    case 'T': case 't': return 3;
    default: return 4;
    }
}

/// Return `bases` reverse complemented; bases other than ACGTN, either case, are kept as they are.
string reverse_complemented(const string& bases);

/// Visit the code and start of each 31-mer of `bases` with no base other than ACGT, in order.
template<typename Visit>
void for_each_kmer(const string& bases, const Visit& visit) {
    const uint64_t mask = (uint64_t(1) << (2 * SCAFFOLD_KMER)) - 1;
    uint64_t code = 0;
    size_t valid = 0;
    for (size_t at = 0; at < bases.size(); ++at) {
        const uint8_t base = base_code(bases[at]);
        if (base == 4) {
            valid = 0;
            code = 0;
            continue;
        }
        code = ((code << 2) | base) & mask;
        if (++valid >= SCAFFOLD_KMER) {
            visit(code, uint32_t(at + 1 - SCAFFOLD_KMER));
        }
    }
}

/// Return the 31-mers that occur once in `bases`.
Unique unique_kmers(const string& bases);

/// Return the distinct 31-mers of `bases`, in order.
vector<uint64_t> distinct_kmers(const string& bases);

/// Return the distinct 31-mers of `bases` that are not in `other`, in order.
vector<uint64_t> kmers_not_in(const string& bases, const string* other);

/// Return how many of `codes` are in `kmers`, both in order.
size_t hits_of(const vector<uint64_t>& codes, const vector<uint64_t>& kmers);

/// Return the longest chain of the anchors `a` and `b` share that goes forward in both, in order.
vector<Anchor> chain(const Unique& a, const Unique& b);

/// Return whether a stretch spanning `a` bases on one side and `b` on the other is collapsed.
bool collapsed(int64_t a, int64_t b);

/// Return the kept segments of `anchors`, a chain, as ranges of it. Count, in `count` where it is
/// given, the jumps that cut the chain and the pieces with too few anchors to keep.
vector<pair<size_t, size_t>> segments(const vector<Anchor>& anchors,
                                      ScaffoldCounters* count = nullptr);

/// Return the anchors of the run of consecutive kept segments of `anchors` with the most anchors
/// that is not collapsed as a whole, counting what `segments` counts in `count`.
vector<Anchor> best_run(const vector<Anchor>& anchors, ScaffoldCounters* count = nullptr);

}

#endif
