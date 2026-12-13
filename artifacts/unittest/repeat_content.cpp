/// \file repeat_content.cpp
///
/// Unit tests for the repeat content of a stretch of bases.

#include <random>
#include <string>
#include <string_view>

#include "../../src/unittest/catch.hpp"
#include "../../src/utility.hpp"
#include "../repeat_content.hpp"

namespace vg {
namespace unittest {

using multipass::RepeatContent;

/// Return `length` bases drawn evenly from A, C, G and T by `generator`.
static string drawn_bases(size_t length, std::mt19937& generator) {
    string bases(length, 'A');
    for (char& base : bases) {
        base = "ACGT"[generator() % 4];
    }
    return bases;
}

/// Return `copies` copies of `unit` end to end.
static string array_of(std::string_view unit, size_t copies) {
    string bases;
    bases.reserve(unit.size() * copies);
    for (size_t i = 0; i < copies; ++i) {
        bases += unit;
    }
    return bases;
}

TEST_CASE("A stretch's repeat content is the bases whose minimizers recur in it", "[repeat_content]") {
    std::mt19937 generator(20261211);
    const string before = drawn_bases(20000, generator);
    const string after = drawn_bases(20000, generator);
    // Near each end of an array, a minimizer window holds k-mers of the array and of its flank,
    // and its minimizer may be either's, so the bases within about a window of each end may count
    // or not. We allow two windows' worth at each end.
    const size_t slack = 4 * (RepeatContent::kmer_length + RepeatContent::minimizer_window);

    SECTION("a satellite array of hundreds of copies is high-copy, and its flanks are neither") {
        // 300 copies of a 171-base unit, as an alpha-satellite array has: 51,300 bases.
        const string array = array_of(drawn_bases(171, generator), 300);
        const RepeatContent content = RepeatContent::of(before + array + after);
        REQUIRE(content.high_copy >= array.size() - slack);
        REQUIRE(content.high_copy <= array.size() + slack);
        REQUIRE(content.repeated == content.high_copy);
    }
    SECTION("an array of a unit shorter than a minimizer window is high-copy") {
        // 2,000 copies of 5 bases, as a human satellite 3 array has. A window holds several places
        // of each of the array's k-mers, which tie for the least hash, and each such place is a
        // minimizer.
        const string array = array_of("ATTCC", 2000);
        const RepeatContent content = RepeatContent::of(before + array + after);
        REQUIRE(content.high_copy >= array.size() - slack);
        REQUIRE(content.high_copy <= array.size() + slack);
    }
    SECTION("an array of between 10 and 100 copies is repeated, and not high-copy") {
        // 20 copies of a 1,000-base unit: more than the 10 places that make bases repeated, and
        // fewer than the 100 that make them high-copy.
        const string array = array_of(drawn_bases(1000, generator), 20);
        const RepeatContent content = RepeatContent::of(before + array + after);
        REQUIRE(content.repeated >= array.size() - slack);
        REQUIRE(content.repeated <= array.size() + slack);
        REQUIRE(content.high_copy == 0);
    }
    SECTION("the few copies of a duplication are neither") {
        // Five copies of a 5,000-base segment, apart from each other.
        const string segment = drawn_bases(5000, generator);
        string bases = before;
        for (size_t i = 0; i < 5; ++i) {
            bases += segment + drawn_bases(3000, generator);
        }
        const RepeatContent content = RepeatContent::of(bases);
        REQUIRE(content.repeated == 0);
        REQUIRE(content.high_copy == 0);
    }
    SECTION("copies on the other strand are places of the same k-mers") {
        // 60 copies of a unit, unrelated bases, then 60 copies of the unit's reverse complement.
        // Either array alone is short of the 100 places of high-copy bases; together they make
        // 120.
        const string unit = drawn_bases(500, generator);
        const string forward = array_of(unit, 60);
        const string reverse = array_of(reverse_complement(unit), 60);
        const RepeatContent content = RepeatContent::of(before + forward + after + reverse);
        REQUIRE(content.high_copy >= forward.size() + reverse.size() - 2 * slack);
        REQUIRE(content.high_copy <= forward.size() + reverse.size() + 2 * slack);
    }
    SECTION("a run of N after an array is not counted with the array") {
        // The array's last minimizer stands for at most a window of bases, not for the 5,000 N
        // up to the next minimizer.
        const string array = array_of(drawn_bases(171, generator), 300);
        const RepeatContent content = RepeatContent::of(before + array + string(5000, 'N') + after);
        REQUIRE(content.high_copy >= array.size() - slack);
        REQUIRE(content.high_copy <= array.size() + slack);
    }
}

}
}
