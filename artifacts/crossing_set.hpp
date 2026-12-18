#ifndef VG_CROSSING_SET_HPP_INCLUDED
#define VG_CROSSING_SET_HPP_INCLUDED

/** \file
 * The set of a parent site's candidate walks that cross one of its child chains.
 */

#include <cstddef>
#include <cstdint>
#include <vector>

namespace vg {

/**
 * The candidate walks of a parent site that cross one child chain, by walk index.
 *
 * It is indexed by candidate walk, since it is tested against a parent's chosen walks, never
 * against compact or VCF allele indices. It holds any number of walks.
 *
 * Word `w` holds walks `64w` to `64w + 63`, lowest walk in the lowest bit. There is no trailing
 * zero word, so the empty set has no words, and two sets are equal exactly when their words are.
 */
class CrossingSet {
public:
    CrossingSet() = default;

    /// Make the set held in `count` words, as `words()` gives them.
    CrossingSet(const uint64_t* begin, size_t count) : bits(begin, begin + count) {
        trim();
    }

    /// Add walk `walk` to the set.
    void insert(size_t walk) {
        const size_t word = walk / 64;
        if (word >= bits.size()) {
            bits.resize(word + 1, 0);
        }
        bits[word] |= (uint64_t)1 << (walk % 64);
    }

    /// Return whether walk `walk` is in the set. A negative walk, which names no walk, is not.
    bool contains(int walk) const {
        if (walk < 0) {
            return false;
        }
        const size_t word = (size_t)walk / 64;
        return word < bits.size() && ((bits[word] >> ((size_t)walk % 64)) & 1) != 0;
    }

    /// Return whether no walk is in the set.
    bool empty() const { return bits.empty(); }

    /// Return the words of the set, lowest walks first, with no trailing zero word.
    const std::vector<uint64_t>& words() const { return bits; }

    bool operator==(const CrossingSet& other) const = default;

private:
    /// Drop trailing zero words, so that `empty` and `==` need not look inside them.
    void trim() {
        while (!bits.empty() && bits.back() == 0) {
            bits.pop_back();
        }
    }

    std::vector<uint64_t> bits;
};

}

#endif
