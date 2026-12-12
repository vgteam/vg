#ifndef VG_ARTIFACTS_REPEAT_CONTENT_HPP_INCLUDED
#define VG_ARTIFACTS_REPEAT_CONTENT_HPP_INCLUDED

/**
 * \file repeat_content.hpp
 * How much of a stretch of bases has many copies within the stretch, measured by its minimizers.
 */

#include <cstddef>
#include <string>

namespace vg::multipass {

/**
 * How much of a stretch of bases has many copies within the stretch, measured by its minimizers.
 * Of each `minimizer_window` k-mers in a row, of `kmer_length` bases each, the one whose hash is
 * least is a minimizer, and a k-mer read on either strand is the same k-mer. A minimizer stands for
 * the bases from where its k-mer starts to where the next minimizer's starts, at most
 * `minimizer_window` of them, so a run of N after it does not count. Those bases are repeated where
 * the minimizer's k-mer is a minimizer at `repeated_places` places or more in the stretch, and
 * high-copy where it is one at `high_copy_places` places or more. The places may be anywhere in the
 * stretch. A satellite array, thousands of copies of one unit end to end, is high-copy; the few
 * copies of a segmental duplication are neither.
 */
struct RepeatContent {
    /// The length of a minimizer's k-mer. It and `minimizer_window` are those of giraffe's index
    /// for long reads, but fixed here: the assemblers' datasheets are fitted to these values.
    static constexpr size_t kmer_length = 31;
    /// How many k-mers in a row a minimizer is the least of.
    static constexpr size_t minimizer_window = 50;
    /// The fewest places in the stretch at which a k-mer is a minimizer, for the bases it stands
    /// for to be repeated.
    static constexpr size_t repeated_places = 10;
    /// The fewest places in the stretch at which a k-mer is a minimizer, for the bases it stands
    /// for to be high-copy.
    static constexpr size_t high_copy_places = 100;
    static_assert(high_copy_places >= repeated_places, "high-copy bases are among the repeated ones");

    /// The bases of the stretch that are repeated.
    size_t repeated = 0;
    /// Those of them that are high-copy.
    size_t high_copy = 0;

    /// Return the repeat content of the stretch `bases`.
    static RepeatContent of(const std::string& bases);
};

}

#endif
