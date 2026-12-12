#include <algorithm>
#include <array>
#include <atomic>
#include <cassert>

#include "limit_counts.hpp"

namespace vg {

namespace {

/// How a limit's line reads.
struct LimitSpec {
    /// The name, short and stable, since it is searched for.
    const char* name;
    /// What `LimitCount::times` and `LimitCount::amount` count; no amount where null.
    const char* times;
    const char* amount;
    /// Whether the smallest value fired at is reported rather than the largest; and whether no
    /// value is, where the limit has none to compare.
    bool smallest = false;
    bool no_value = false;
    /// What the value and the limit are in, where it is not plain.
    const char* unit = "";
    /// Whether this is a read filter that fires on every run by design, reported apart.
    bool filter = false;
};

constexpr std::array<LimitSpec, (size_t)Limit::count> specs{{
    {"seq-alignments", "site scorings", "spanning reads"},
    {"seq-span-bases", "read scorings", nullptr},
    {"pairing-band", "banded grids", "with the best cell at the band's edge"},
    {"consensus-cap", "sites left alone", nullptr, false, true},
    {"consensus-read-bases", "reads left out of a consensus", nullptr},
    {"offpanel-mapq", "reads left out of off-panel counts", nullptr, false, false, "", true},
    {"offpanel-base-q", "reads", "bases below the quality floor", false, true, "", true},
    {"offpanel-no-base-q", "reads with no base qualities to test against the quality floor",
     nullptr, false, true, "", true},
    {"offpanel-fragments", "candidates", nullptr, false, false, "", true},
    {"offpanel-share", "candidates", nullptr, false, false, " per mille", true},
    {"offpanel-indel-length", "read indels", nullptr},
    {"linkage-alleles", "sites left out of the linkage model", nullptr},
    {"linkage-vcf-allele", "allele entries stored as none", nullptr},
    {"asm-read-window", "read records left out of a unit's reads", nullptr},
    {"scaffold-no-anchor", "contigs", "bases", false, true},
    {"scaffold-min-anchors", "pieces set aside", "contig bases"},
    {"scaffold-jump", "chains cut", "jumps", true},
    {"scaffold-flank-edge", "placements, chains or spans at a cut flank", nullptr},
    {"scaffold-band", "cuts aligned", "alignments"},
    {"phase-fit-pairs", "panel error fits skipped for too few site pairs", nullptr},
    {"phase-fit-edge", "panel error fits at the edge of their grid", nullptr, false, true},
    {"temper-checks", "temper fits skipped for too few strand checks", nullptr},
    {"temper-cap", "temper fits at the top of their grid", nullptr, false, false, " hundredths"},
    {"flat-run-bases", "flat runs split", nullptr},
    {"edit-free-steps", "free-node searches stopped", nullptr, false, true},
    {"ploidy-name", "reference paths the ploidy regions name only with or without chr", nullptr,
     false, true},
    {"vcf-line", "records too long to write", nullptr},
    {"unexamined-reference", "reference stretches whose reads were never examined", "bases",
     false, true},
}};

/// The run's counts, kept in atomics so that a limit firing on many threads at once waits for
/// no lock.
struct Tally {
    std::atomic<size_t> times{0};
    std::atomic<size_t> amount{0};
    std::atomic<size_t> largest{0};
    std::atomic<size_t> smallest{std::numeric_limits<size_t>::max()};
    std::atomic<size_t> limit{0};
};
std::array<Tally, (size_t)Limit::count> tallies;

/// The innermost hold of this thread's counts, if any.
thread_local HeldLimitCounts* holding_counts = nullptr;

/// Raise `to` to `value` where `value` is larger, or lower it where `lower` and it is smaller.
void extreme(std::atomic<size_t>& to, size_t value, bool lower) {
    size_t seen = to.load(std::memory_order_relaxed);
    while ((lower ? value < seen : value > seen)
           && !to.compare_exchange_weak(seen, value, std::memory_order_relaxed)) {
        // `seen` now holds the current value; try again.
    }
}

}

void LimitCount::note(size_t more, size_t value, size_t bound) {
    ++times;
    amount += more;
    largest = std::max(largest, value);
    smallest = std::min(smallest, value);
    limit = bound;
}

LimitCount& LimitCount::operator+=(const LimitCount& other) {
    times += other.times;
    amount += other.amount;
    largest = std::max(largest, other.largest);
    smallest = std::min(smallest, other.smallest);
    limit = std::max(limit, other.limit);
    return *this;
}

void count_limit(Limit limit, size_t amount, size_t value, size_t bound) {
    LimitCount one;
    one.note(amount, value, bound);
    add_limit_count(limit, one);
}

void add_limit_count(Limit limit, const LimitCount& counted) {
    if (counted.times == 0) {
        return;
    }
    if (holding_counts != nullptr) {
        holding_counts->held[(size_t)limit] += counted;
        return;
    }
    Tally& tally = tallies[(size_t)limit];
    tally.times.fetch_add(counted.times, std::memory_order_relaxed);
    tally.amount.fetch_add(counted.amount, std::memory_order_relaxed);
    extreme(tally.largest, counted.largest, false);
    extreme(tally.smallest, counted.smallest, true);
    extreme(tally.limit, counted.limit, false);
}

HeldLimitCounts::HeldLimitCounts() : outer(holding_counts) {
    holding_counts = this;
}

HeldLimitCounts::~HeldLimitCounts() {
    release();
}

void HeldLimitCounts::release() {
    if (holding) {
        assert(holding_counts == this);
        holding_counts = outer;
        holding = false;
    }
}

void HeldLimitCounts::keep() {
    release();
    for (size_t i = 0; i < held.size(); ++i) {
        add_limit_count((Limit)i, held[i]);
    }
}

LimitCount limit_count(Limit limit) {
    const Tally& tally = tallies[(size_t)limit];
    LimitCount out;
    out.times = tally.times.load();
    out.amount = tally.amount.load();
    out.largest = tally.largest.load();
    out.smallest = tally.smallest.load();
    out.limit = tally.limit.load();
    return out;
}

std::string nesting_error(const std::string& what, size_t depth) {
    if (depth <= MAX_NESTING) {
        return "";
    }
    return what + " lies " + std::to_string(depth) + " nested snarls deep, past vg call's limit of "
           + std::to_string(MAX_NESTING);
}

void clear_limit_counts() {
    for (Tally& tally : tallies) {
        tally.times = 0;
        tally.amount = 0;
        tally.largest = 0;
        tally.smallest = std::numeric_limits<size_t>::max();
        tally.limit = 0;
    }
}

void report_limits(std::ostream& out) {
    // The limits first, then the read filters.
    for (size_t k = 0; k < 2 * specs.size(); ++k) {
        const size_t i = k % specs.size();
        const LimitCount c = limit_count((Limit)i);
        const LimitSpec& spec = specs[i];
        if (c.times == 0 || spec.filter != (k >= specs.size())) {
            continue;
        }
        out << (spec.filter ? "[vg call] filters: " : "[vg call] limits: ") << spec.name << ": " << c.times << " " << spec.times;
        if (spec.amount != nullptr) {
            out << ", " << c.amount << " " << spec.amount;
        }
        if (!spec.no_value) {
            out << "; " << (spec.smallest ? "smallest " : "largest ")
                << (spec.smallest ? c.smallest : c.largest) << " against " << c.limit << spec.unit;
        }
        out << std::endl;
    }
}

}
