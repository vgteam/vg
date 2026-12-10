#ifndef VG_LIMIT_COUNTS_HPP_INCLUDED
#define VG_LIMIT_COUNTS_HPP_INCLUDED

#include <array>
#include <cstddef>
#include <limits>
#include <ostream>
#include <string>

namespace vg {

/**
 * The hard-coded limits of vg call whose firing is counted and reported at the end of the run,
 * in the order they are reported. Each counts the times it fired, often with a second amount,
 * and the largest (or, where `LimitSpec` says so, the smallest) value it compared against its
 * limit.
 */
enum class Limit : size_t {
    seq_alignments,
    seq_span_bases,
    pairing_band,
    consensus_cap,
    consensus_read_bases,
    offpanel_mapq,
    offpanel_base_quality,
    offpanel_no_base_quality,
    offpanel_fragments,
    offpanel_share,
    offpanel_indel_length,
    linkage_alleles,
    linkage_vcf_allele,
    asm_read_window,
    scaffold_no_anchor,
    scaffold_min_anchors,
    scaffold_jump,
    scaffold_flank_edge,
    scaffold_band,
    phase_fit_pairs,
    phase_fit_edge,
    temper_checks,
    temper_cap,
    flat_run_bases,
    edit_free_steps,
    ploidy_name,
    vcf_line,
    unexamined_reference,
    count
};

/// What one limit has counted. Counts add; the largest and smallest values are kept.
struct LimitCount {
    /// Times the limit fired: sites, reads or contigs, as the limit says.
    size_t times = 0;
    /// A second amount, such as the reads or bases those held, where the limit has one.
    size_t amount = 0;
    /// The largest and smallest values compared against the limit when it fired.
    size_t largest = 0;
    size_t smallest = std::numeric_limits<size_t>::max();
    /// The limit those values were compared against.
    size_t limit = 0;

    /// Count one firing that touched `amount`, at `value` against `limit`.
    void note(size_t amount, size_t value, size_t limit);
    LimitCount& operator+=(const LimitCount& other);
};

/// Count one firing of `limit` that touched `amount`, at `value` against `bound`. Safe to call
/// from any thread: the counts are sums and extremes, so they do not depend on the order.
void count_limit(Limit limit, size_t amount, size_t value, size_t bound);

/// Add `counted`, kept apart per unit of work and summed in a fixed order, to the run's count of
/// `limit`.
void add_limit_count(Limit limit, const LimitCount& counted);

/**
 * While it lives, the counts made on the thread that made it are held out of the run's counts,
 * so that work whose result may be thrown away, such as a summary another thread may make and
 * keep first, counts only where it is kept. Holds nest, and must end in the reverse of the order
 * they were made.
 */
class HeldLimitCounts {
public:
    HeldLimitCounts();
    /// Drop what is held, unless `keep` was called.
    ~HeldLimitCounts();
    HeldLimitCounts(const HeldLimitCounts&) = delete;
    HeldLimitCounts& operator=(const HeldLimitCounts&) = delete;

    /// Stop holding, and add what was held to the counts it would have gone to.
    void keep();

private:
    /// Stop holding, so that counts go where they went before this hold.
    void release();

    std::array<LimitCount, (size_t)Limit::count> held;
    HeldLimitCounts* outer;
    bool holding = true;

    friend void add_limit_count(Limit limit, const LimitCount& counted);
};

/// Return the run's count of `limit`.
LimitCount limit_count(Limit limit);

/// The deepest snarl nesting vg call holds, since it keeps a site's level, and the depth of a site
/// among those around a fill point, in a byte. A deeper level would merge levels that must be
/// resolved one after another, and a deeper site would go unrecorded around its fill point.
constexpr size_t MAX_NESTING = 255;

/// Return the message that stops the run where `what` lies `depth` nested snarls deep, past
/// `MAX_NESTING`, or an empty string where it does not.
std::string nesting_error(const std::string& what, size_t depth);

/// Forget every count, as a unit test does before it forces a limit to fire.
void clear_limit_counts();

/**
 * Write one line for each limit that fired, in the order of `Limit`, and nothing if none did:
 * `[vg call] limits: <name>: <counts>; largest <value> against <limit>`. The read filters that
 * fire on every run by design follow, as `[vg call] filters: ` lines.
 */
void report_limits(std::ostream& out);

}

#endif
