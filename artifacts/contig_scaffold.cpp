#include "contig_scaffold.hpp"

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <cstdlib>
#include <iterator>
#include <limits>
#include <map>
#include <memory>
#include <numeric>
#include <set>
#include <tuple>
#include <utility>

namespace vg::multipass {

using namespace std;

namespace {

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
string reverse_complemented(const string& bases) {
    string out(bases.rbegin(), bases.rend());
    for (char& base : out) {
        switch (base) {
        case 'A': base = 'T'; break;
        case 'C': base = 'G'; break;
        case 'G': base = 'C'; break;
        case 'T': base = 'A'; break;
        case 'a': base = 't'; break;
        case 'c': base = 'g'; break;
        case 'g': base = 'c'; break;
        case 't': base = 'a'; break;
        default: break;
        }
    }
    return out;
}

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
Unique unique_kmers(const string& bases) {
    vector<pair<uint64_t, uint32_t>> all;
    all.reserve(bases.size());
    for_each_kmer(bases, [&](uint64_t code, uint32_t at) { all.emplace_back(code, at); });
    std::sort(all.begin(), all.end());
    Unique out;
    for (size_t i = 0; i < all.size();) {
        size_t j = i + 1;
        while (j < all.size() && all[j].first == all[i].first) {
            ++j;
        }
        if (j == i + 1) {
            out.codes.push_back(all[i].first);
            out.positions.push_back(all[i].second);
        }
        i = j;
    }
    return out;
}

/// Return the distinct 31-mers of `bases`, in order.
vector<uint64_t> distinct_kmers(const string& bases) {
    vector<uint64_t> codes;
    codes.reserve(bases.size());
    for_each_kmer(bases, [&](uint64_t code, uint32_t) { codes.push_back(code); });
    std::sort(codes.begin(), codes.end());
    codes.erase(std::unique(codes.begin(), codes.end()), codes.end());
    return codes;
}

/// Return the distinct 31-mers of `bases` that are not in `other`, in order.
vector<uint64_t> kmers_not_in(const string& bases, const string* other) {
    vector<uint64_t> own = distinct_kmers(bases);
    if (other == nullptr) {
        return own;
    }
    const vector<uint64_t> theirs = distinct_kmers(*other);
    vector<uint64_t> out;
    std::set_difference(own.begin(), own.end(), theirs.begin(), theirs.end(),
                        std::back_inserter(out));
    return out;
}

/// Return how many of `codes` are in `kmers`, both in order.
size_t hits_of(const vector<uint64_t>& codes, const vector<uint64_t>& kmers) {
    size_t found = 0;
    for (const uint64_t code : codes) {
        found += std::binary_search(kmers.begin(), kmers.end(), code) ? 1 : 0;
    }
    return found;
}

/// Return the longest chain of the anchors `a` and `b` share that goes forward in both, in order.
vector<Anchor> chain(const Unique& a, const Unique& b) {
    vector<Anchor> shared;
    if (a.codes.size() > 8 * b.codes.size()) {
        for (size_t j = 0; j < b.codes.size(); ++j) {
            const auto found = std::lower_bound(a.codes.begin(), a.codes.end(), b.codes[j]);
            if (found != a.codes.end() && *found == b.codes[j]) {
                shared.push_back({a.positions[found - a.codes.begin()], b.positions[j]});
            }
        }
    } else {
        for (size_t i = 0, j = 0; i < a.codes.size() && j < b.codes.size();) {
            if (a.codes[i] < b.codes[j]) {
                ++i;
            } else if (b.codes[j] < a.codes[i]) {
                ++j;
            } else {
                shared.push_back({a.positions[i], b.positions[j]});
                ++i;
                ++j;
            }
        }
    }
    std::sort(shared.begin(), shared.end(),
              [](const Anchor& x, const Anchor& y) { return x.first < y.first; });
    // The longest strictly increasing run of second positions: the least last position of a
    // chain of each length, and each anchor's predecessor.
    vector<uint32_t> tails;
    vector<size_t> tail_of;
    vector<int64_t> previous(shared.size(), -1);
    for (size_t m = 0; m < shared.size(); ++m) {
        const size_t p = std::lower_bound(tails.begin(), tails.end(), shared[m].second) - tails.begin();
        previous[m] = p == 0 ? -1 : int64_t(tail_of[p - 1]);
        if (p == tails.size()) {
            tails.push_back(shared[m].second);
            tail_of.push_back(m);
        } else {
            tails[p] = shared[m].second;
            tail_of[p] = m;
        }
    }
    vector<Anchor> out;
    for (int64_t m = tail_of.empty() ? -1 : int64_t(tail_of.back()); m != -1; m = previous[m]) {
        out.push_back(shared[m]);
    }
    std::reverse(out.begin(), out.end());
    return out;
}

/// Return whether a stretch spanning `a` bases on one side and `b` on the other is collapsed.
bool collapsed(int64_t a, int64_t b) {
    const int64_t most = std::max(a, b);
    return most > int64_t(SCAFFOLD_JUMP) && most > 2 * std::max<int64_t>(1, std::min(a, b));
}

/// Return the kept segments of `anchors`, a chain, as ranges of it. Count, in `count` where it is
/// given, the jumps that cut the chain and the pieces with too few anchors to keep.
vector<pair<size_t, size_t>> segments(const vector<Anchor>& anchors,
                                      ScaffoldCounters* count = nullptr) {
    vector<pair<size_t, size_t>> kept;
    const int64_t jump = SCAFFOLD_JUMP;
    size_t breaks = 0;
    int64_t smallest_jump = 0;
    for (size_t from = 0; from < anchors.size();) {
        size_t to = from + 1;
        while (to < anchors.size()) {
            const int64_t a = int64_t(anchors[to].first) - anchors[to - 1].first;
            const int64_t b = int64_t(anchors[to].second) - anchors[to - 1].second;
            if (a > 3 * b + jump || b > 3 * a + jump) {
                // How far the jump goes past three times the shorter gap.
                const int64_t over = std::max(a - 3 * b, b - 3 * a);
                smallest_jump = breaks == 0 ? over : std::min(smallest_jump, over);
                ++breaks;
                break;
            }
            ++to;
        }
        if (count != nullptr && to - from < SCAFFOLD_MIN_ANCHORS) {
            count->min_anchors.note(anchors[to - 1].second - anchors[from].second + SCAFFOLD_KMER,
                                    to - from, SCAFFOLD_MIN_ANCHORS);
        }
        if (to - from >= SCAFFOLD_MIN_ANCHORS
            && !collapsed(int64_t(anchors[to - 1].first) - anchors[from].first,
                          int64_t(anchors[to - 1].second) - anchors[from].second)) {
            kept.emplace_back(from, to);
        }
        from = to;
    }
    if (count != nullptr && breaks > 0) {
        count->jump.note(breaks, (size_t)smallest_jump, SCAFFOLD_JUMP);
    }
    return kept;
}

/// Return the anchors of the run of consecutive kept segments of `anchors` with the most anchors
/// that is not collapsed as a whole, counting what `segments` counts in `count`.
vector<Anchor> best_run(const vector<Anchor>& anchors, ScaffoldCounters* count = nullptr) {
    const vector<pair<size_t, size_t>> kept = segments(anchors, count);
    size_t best = 0, best_from = 0, best_to = 0;
    for (size_t i = 0; i < kept.size(); ++i) {
        size_t count = 0;
        for (size_t j = i; j < kept.size(); ++j) {
            count += kept[j].second - kept[j].first;
            const Anchor& first = anchors[kept[i].first];
            const Anchor& last = anchors[kept[j].second - 1];
            if (!collapsed(int64_t(last.first) - first.first, int64_t(last.second) - first.second)
                && count > best) {
                best = count;
                best_from = i;
                best_to = j + 1;
            }
        }
    }
    vector<Anchor> out;
    out.reserve(best);
    for (size_t k = best_from; k < best_to; ++k) {
        out.insert(out.end(), anchors.begin() + kept[k].first, anchors.begin() + kept[k].second);
    }
    return out;
}

}  // namespace

optional<pair<int64_t, int64_t>> prefix_edits(const string& x, const string& y, int64_t most) {
    const int64_t n = x.size();
    // A prefix longer than this has more than `most` edits.
    const int64_t m = std::min<int64_t>(y.size(), n + most);
    if (n - m > most) {
        return nullopt;
    }
    // Myers' bit-parallel edit distance, one column of the table (a base of `y`) at a time, each
    // column's vertical differences (+1 in `plus`, -1 in `minus`) in 64-row words. The top row
    // grows by one each column, as every alignment starts at both strings' starts. Rows past `n`
    // in the last word match nothing and do not reach row `n`.
    constexpr int64_t width = 64;
    const size_t words = size_t((n + width - 1) / width);
    // For each byte, the rows of `x` that hold it.
    array<vector<uint64_t>, 256> match;
    for (int64_t i = 0; i < n; ++i) {
        vector<uint64_t>& rows = match[(unsigned char)x[i]];
        if (rows.empty()) {
            rows.assign(words, 0);
        }
        rows[size_t(i / width)] |= uint64_t(1) << (i % width);
    }
    vector<uint64_t> plus(words, ~uint64_t(0));
    vector<uint64_t> minus(words, 0);
    const vector<uint64_t> none(words, 0);
    const uint64_t high = uint64_t(1) << (width - 1);
    const uint64_t last = n > 0 ? uint64_t(1) << ((n - 1) % width) : 0;
    // The edits of all of `x` against each prefix of `y`, as the last row is filled.
    int64_t score = n;
    int64_t edits = score;
    int64_t length = 0;
    for (int64_t j = 1; j <= m; ++j) {
        const vector<uint64_t>& eq_rows = match[(unsigned char)y[j - 1]].empty() ? none : match[(unsigned char)y[j - 1]];
        // The horizontal difference entering the word from the row above it.
        int carry = 1;
        for (size_t w = 0; w < words; ++w) {
            const uint64_t pv = plus[w];
            const uint64_t mv = minus[w];
            uint64_t eq = eq_rows[w];
            const uint64_t xv = eq | mv;
            const uint64_t in_minus = carry < 0 ? 1 : 0;
            const uint64_t in_plus = carry > 0 ? 1 : 0;
            eq |= in_minus;
            const uint64_t xh = (((eq & pv) + pv) ^ pv) | eq;
            uint64_t ph = mv | ~(xh | pv);
            uint64_t mh = pv & xh;
            if (w + 1 == words) {
                score += (ph & last) ? 1 : ((mh & last) ? -1 : 0);
            }
            carry = (ph & high) ? 1 : ((mh & high) ? -1 : 0);
            ph = (ph << 1) | in_plus;
            mh = (mh << 1) | in_minus;
            plus[w] = mh | ~(xv | ph);
            minus[w] = ph & xv;
        }
        if (n == 0) {
            score = j;
        }
        // The prefix nearest `x`'s length among the fewest edits, the shorter on a tie.
        if (score < edits || (score == edits && std::abs(j - n) < std::abs(length - n))) {
            edits = score;
            length = j;
        }
    }
    if (edits > most) {
        return nullopt;
    }
    return make_pair(edits, length);
}

namespace {

/// Return the kept segments of `anchors`, a chain, each as its anchors, counting what `segments`
/// counts in `count`.
vector<vector<Anchor>> segment_anchors(const vector<Anchor>& anchors,
                                       ScaffoldCounters* count = nullptr) {
    vector<vector<Anchor>> out;
    for (const auto& [from, to] : segments(anchors, count)) {
        out.emplace_back(anchors.begin() + from, anchors.begin() + to);
    }
    return out;
}

/// Return whether going from anchor (`ap`, `aq`) to anchor (`bp`, `bq`) is a jump or goes back.
bool jumps(int64_t ap, int64_t aq, int64_t bp, int64_t bq) {
    const int64_t a = bp - ap, b = bq - aq, jump = SCAFFOLD_JUMP;
    return a < 0 || b < 0 || a > 3 * b + jump || b > 3 * a + jump;
}

bool jumps(const Anchor& a, const Anchor& b) {
    return jumps(a.first, a.second, b.first, b.second);
}

/// Where a contig is placed on a strand's guide: its orientation and its anchors, guide position
/// first.
struct Placed {
    bool reverse = false;
    vector<Anchor> anchors;
};

/// Where a stretch of a contig lands on a strand's guide.
struct Landing {
    /// 'L' in the start flank, 'R' in the end flank, 'S' in the site.
    char kind;
    /// Whether it was found with the contig reverse complemented.
    bool reverse;
    /// Its anchors, guide position first, in guide order; once the contig's orientation is
    /// chosen, contig positions are in that orientation.
    vector<Anchor> anchors;
    /// Where each anchor starts on the contig as given.
    vector<int64_t> at;
    /// Whether it is in the orientation the contig is not taken in.
    bool reversed = false;
};

/// A contig as the walk of a strand takes it.
struct Item {
    size_t contig = 0;
    /// Whether the contig is taken reverse complemented.
    bool reverse = false;
    vector<Anchor> anchors;
    /// Its span on the guide, and where it projects to start and end.
    int64_t span_start = 0;
    int64_t span_end = 0;
    int64_t projected_start = 0;
    int64_t projected_end = 0;
    /// The anchors of its start and end flank landings.
    vector<Anchor> start_flank;
    vector<Anchor> end_flank;
    vector<Landing> landings;
    bool in_line = true;
    bool flank = false;
    /// The contig taken by its placement, where it has one.
    unique_ptr<Item> plain;
};

/// One pass of the walk of a strand.
struct Walk {
    ScaffoldedAllele allele;
    /// The first contig used and, in a first pass, whether it is out of line at the start of the
    /// site: 's' by structure, 'x' with no exact cut, 0 in line.
    const Item* first = nullptr;
    char first_out = 0;
    /// The last contig used and, where it was cut at the end of the site, likewise.
    const Item* last = nullptr;
    char last_out = 0;
};

/// A move of a bound a strand asks for: the side (0 start, 1 end), the strand, and where the
/// bound goes on it and on the other strand.
struct Request {
    int side;
    int strand;
    int64_t at;
    int64_t other;
};

/// Return the index of the first anchor of the first run of `anchors` (consecutive positions on
/// one diagonal) at least as long as its distance from `from` and at least K + MINN - 1 bases.
optional<size_t> agree_from(const vector<pair<int64_t, int64_t>>& anchors, int64_t from) {
    const int64_t kmer = SCAFFOLD_KMER;
    size_t start = 0;
    for (size_t i = 1; i <= anchors.size(); ++i) {
        if (i < anchors.size() && anchors[i].first == anchors[i - 1].first + 1
            && anchors[i].second == anchors[i - 1].second + 1) {
            continue;
        }
        const int64_t length = anchors[i - 1].first - anchors[start].first + kmer;
        if (length >= std::max<int64_t>(kmer + SCAFFOLD_MIN_ANCHORS - 1, std::abs(anchors[start].first - from))) {
            return start;
        }
        start = i;
    }
    return nullopt;
}

/// Return the distinct 31-mers of `bases` in either orientation, in order.
vector<uint64_t> both_orientations(const string& bases) {
    vector<uint64_t> codes = distinct_kmers(bases);
    const vector<uint64_t> backward = distinct_kmers(reverse_complemented(bases));
    vector<uint64_t> out;
    std::set_union(codes.begin(), codes.end(), backward.begin(), backward.end(), std::back_inserter(out));
    return out;
}

/// Return the share of `codes` in `kmers`, both in order, and not a number for no codes.
double share_in(const vector<uint64_t>& codes, const vector<uint64_t>& kmers) {
    if (codes.empty()) {
        return std::nan("");
    }
    size_t found = 0;
    for (const uint64_t code : codes) {
        found += std::binary_search(kmers.begin(), kmers.end(), code) ? 1 : 0;
    }
    return double(found) / double(codes.size());
}

/**
 * What the scaffolder makes of a site's guides and contigs' bases alone, made once for all the
 * scaffolds of one call of `scaffold_alleles`: they have the same guides and the same contigs in
 * the same order, and differ only in the strands the contigs are fixed to.
 */
struct ScaffoldMemo {
    /// Whether the guides' entries are made.
    bool guides_made = false;
    /// Each strand's guide, its anchors, and those of its flanks alone.
    array<string, 2> joined;
    array<Unique, 2> guide_kmers;
    array<Unique, 2> before_kmers;
    array<Unique, 2> after_kmers;
    /// Each strand's guide near the site, where it starts on the guide, its anchors, and the
    /// distinct 31-mers of it that the other strand's lacks.
    array<string, 2> near;
    array<int64_t, 2> near_offset{0, 0};
    array<Unique, 2> near_kmers;
    array<vector<uint64_t>, 2> specific;
    bool specific_made = false;
    /// Each contig's bases and anchors as given and reverse complemented, and its distinct 31-mers
    /// in either orientation, made when first needed.
    vector<array<optional<string>, 2>> oriented_bases;
    vector<array<optional<Unique>, 2>> oriented_unique;
    vector<optional<vector<uint64_t>>> either_orientation;
    /// The anchors of each window of a guide a flank is cut in, by strand and window.
    map<tuple<int, int64_t, int64_t>, Unique> windows;
    /// Each flank cut made (`Scaffolder::flank_cut`), by contig, orientation, strand, place and
    /// side, and the aligning it counted.
    map<tuple<size_t, bool, int, int64_t, bool>, pair<optional<pair<int64_t, ScaffoldJunction>>, LimitCount>> flank_cuts;
};

/// The scaffolder at one site.
class Scaffolder {
public:
    Scaffolder(const array<optional<ScaffoldGuide>, 2>& guides, const vector<ScaffoldContig>& contigs,
               const vector<ScaffoldBoundPair>& candidates, const ScaffoldOptions& options, ScaffoldMemo& memo);
    ScaffoldResult run();

private:
    const array<optional<ScaffoldGuide>, 2>& guides;
    const vector<ScaffoldContig>& contigs;
    const vector<ScaffoldBoundPair>& candidates;
    const ScaffoldOptions options;
    ScaffoldMemo& memo;
    /// Each strand's guide, its anchors, and those of its flanks alone (`ScaffoldMemo`).
    const array<string, 2>& joined;
    const array<Unique, 2>& guide_kmers;
    const array<Unique, 2>& before_kmers;
    const array<Unique, 2>& after_kmers;
    /// The site's bounds on each strand's guide, as given.
    array<int64_t, 2> site_start{0, 0};
    array<int64_t, 2> site_end{0, 0};
    vector<array<optional<Placed>, 2>> placed;
    map<tuple<size_t, bool, int, int64_t, bool>, vector<Anchor>> cut_chains;
    ScaffoldCounters counted;
    vector<string> flankless;

    const string& oriented(size_t contig, bool reverse);
    const Unique& oriented_kmers(size_t contig, bool reverse);
    optional<pair<bool, vector<Landing>>> landings(size_t contig, int strand);
    optional<Item> make_item(size_t contig, int strand);
    const vector<Anchor>& cut_chain(const Item& item, int strand, int64_t at, bool left);
    optional<int64_t> exact_cut(const vector<Anchor>& anchors, const string& bases, int strand, int64_t at,
                                bool left) const;
    /// Return `flank_cut` of the item's cut chain at `at`, made once for all the site's scaffolds.
    optional<pair<int64_t, ScaffoldJunction>> item_flank_cut(const Item& item, int strand, int64_t at, bool left,
                                                             ScaffoldCounters& counts);
    optional<pair<int64_t, ScaffoldJunction>> flank_cut(const vector<Anchor>& anchors, const string& bases,
                                                        int strand, int64_t at, bool left,
                                                        ScaffoldCounters& count) const;
    char out_of_line(const Item& item, bool left, int64_t at, int strand);
    bool flank_anchored(const Item& item, int strand) const;
    Walk walk(int strand, int64_t start, int64_t end, const vector<const Item*>& items, bool first_pass);
    optional<pair<int64_t, int64_t>> pick_pair(int strand, const Item& item, bool left,
                                               const vector<int64_t>& bounds, optional<size_t> agreeing);
    vector<Request> requests(int strand, const Walk& first_pass);
};

Scaffolder::Scaffolder(const array<optional<ScaffoldGuide>, 2>& guides, const vector<ScaffoldContig>& contigs,
                       const vector<ScaffoldBoundPair>& candidates, const ScaffoldOptions& options,
                       ScaffoldMemo& memo)
    : guides(guides), contigs(contigs), candidates(candidates), options(options), memo(memo), joined(memo.joined),
      guide_kmers(memo.guide_kmers), before_kmers(memo.before_kmers), after_kmers(memo.after_kmers),
      placed(contigs.size()) {
    if (!memo.guides_made) {
        memo.guides_made = true;
        for (int strand = 0; strand < 2; ++strand) {
            if (guides[strand]) {
                const ScaffoldGuide& guide = *guides[strand];
                memo.joined[strand] = guide.before + guide.called + guide.after;
                memo.guide_kmers[strand] = unique_kmers(memo.joined[strand]);
                memo.before_kmers[strand] = unique_kmers(guide.before);
                memo.after_kmers[strand] = unique_kmers(guide.after);
                const size_t before = std::min(guide.before.size(), SCAFFOLD_NEAR_FLANK);
                memo.near_offset[strand] = guide.before.size() - before;
                memo.near[strand] = guide.before.substr(memo.near_offset[strand]) + guide.called
                                    + guide.after.substr(0, SCAFFOLD_NEAR_FLANK);
                memo.near_kmers[strand] = unique_kmers(memo.near[strand]);
            }
        }
        memo.oriented_bases.resize(contigs.size());
        memo.oriented_unique.resize(contigs.size());
        memo.either_orientation.resize(contigs.size());
    }
    for (int strand = 0; strand < 2; ++strand) {
        if (guides[strand]) {
            site_start[strand] = guides[strand]->before.size();
            site_end[strand] = guides[strand]->before.size() + guides[strand]->called.size();
        }
    }
}

const string& Scaffolder::oriented(size_t contig, bool reverse) {
    optional<string>& bases = memo.oriented_bases[contig][reverse];
    if (!bases) {
        bases = reverse ? reverse_complemented(contigs[contig].bases) : contigs[contig].bases;
    }
    return *bases;
}

const Unique& Scaffolder::oriented_kmers(size_t contig, bool reverse) {
    optional<Unique>& kmers = memo.oriented_unique[contig][reverse];
    if (!kmers) {
        kmers = unique_kmers(oriented(contig, reverse));
    }
    return *kmers;
}

optional<pair<bool, vector<Landing>>> Scaffolder::landings(size_t contig, int strand) {
    const int64_t n = contigs[contig].bases.size();
    const int64_t kmer = SCAFFOLD_KMER;
    const int64_t start = site_start[strand], end = site_end[strand];
    // Where an anchor's 31-mer starts on the contig as given.
    auto given = [&](bool reverse, int64_t q) { return reverse ? n - q - kmer : q; };
    vector<Landing> candidates_found;
    for (const bool reverse : {false, true}) {
        const Unique& contig_kmers = oriented_kmers(contig, reverse);
        const vector<Anchor> left = best_run(chain(before_kmers[strand], contig_kmers), &counted);
        vector<Anchor> right = best_run(chain(after_kmers[strand], contig_kmers), &counted);
        for (Anchor& anchor : right) {
            anchor.first += end;
        }
        // `best_run` counted the jumps and pieces of these chains, and the run it kept holds the
        // same jumps again, so splitting it counts nothing.
        for (vector<Anchor>& segment : segment_anchors(left)) {
            candidates_found.push_back(Landing{'L', reverse, std::move(segment), {}});
        }
        for (vector<Anchor>& segment : segment_anchors(right)) {
            candidates_found.push_back(Landing{'R', reverse, std::move(segment), {}});
        }
        for (const vector<Anchor>& segment :
             segment_anchors(chain(guide_kmers[strand], contig_kmers), &counted)) {
            vector<Anchor> inside;
            for (const Anchor& anchor : segment) {
                if (int64_t(anchor.first) >= start && int64_t(anchor.first) < end) {
                    inside.push_back(anchor);
                }
            }
            if (inside.size() >= SCAFFOLD_MIN_ANCHORS) {
                candidates_found.push_back(Landing{'S', reverse, std::move(inside), {}});
            }
        }
    }
    // The orientation: that of the largest flank candidate, but that of the placement where the
    // largest of the two orientations share contig bases, or there is none.
    array<optional<size_t>, 2> largest;
    for (size_t i = 0; i < candidates_found.size(); ++i) {
        const Landing& found = candidates_found[i];
        if (found.kind != 'S'
            && (!largest[found.reverse] || found.anchors.size() > candidates_found[*largest[found.reverse]].anchors.size())) {
            largest[found.reverse] = i;
        }
    }
    auto bases_of = [&](const Landing& found) {
        const int64_t a = given(found.reverse, found.anchors.front().second);
        const int64_t b = given(found.reverse, found.anchors.back().second) + kmer;
        return make_pair(std::min(a, b), std::max(a, b));
    };
    const optional<Placed>& where = placed[contig][strand];
    bool reverse = false;
    if (largest[0] && largest[1] && where
        && std::max(bases_of(candidates_found[*largest[0]]).first, bases_of(candidates_found[*largest[1]]).first)
               < std::min(bases_of(candidates_found[*largest[0]]).second, bases_of(candidates_found[*largest[1]]).second)) {
        reverse = where->reverse;
        ++counted.fold_backs;
    } else if (largest[0] || largest[1]) {
        reverse = !(largest[0] && (!largest[1] || candidates_found[*largest[0]].anchors.size()
                                                      >= candidates_found[*largest[1]].anchors.size()));
    } else {
        reverse = where ? where->reverse : false;
    }
    vector<Landing> ordered;
    for (Landing& found : candidates_found) {
        if (found.kind != 'S' && found.reverse != reverse) {
            ++counted.other_orientation_flank_landings;
        } else {
            for (const Anchor& anchor : found.anchors) {
                found.at.push_back(given(found.reverse, anchor.second));
            }
            ordered.push_back(std::move(found));
        }
    }
    std::stable_sort(ordered.begin(), ordered.end(), [](const Landing& a, const Landing& b) {
        return a.anchors.size() > b.anchors.size();
    });
    // Each contig base lands once: a candidate overlapping a landing taken on the contig loses its
    // anchors on the shared bases, or takes them, by the anchors each has there.
    auto range_of = [](const Landing& landing) {
        const auto [low, high] = std::minmax_element(landing.at.begin(), landing.at.end());
        return make_pair(*low, *high);
    };
    auto pieces = [&](const Landing& landing, int64_t low, int64_t high) {
        const size_t m = landing.anchors.size();
        vector<Landing> out;
        size_t from = 0;
        for (size_t e = 0; e <= m; ++e) {
            const bool dropped = e < m && landing.at[e] >= low && landing.at[e] <= high;
            const bool split = e > 0 && e < m && std::min(landing.at[e - 1], landing.at[e]) < low
                               && std::max(landing.at[e - 1], landing.at[e]) > high;
            if (e < m && !dropped && !split) {
                continue;
            }
            if (e > from && e < from + SCAFFOLD_MIN_ANCHORS) {
                counted.min_anchors.note(std::max(landing.at[from], landing.at[e - 1])
                                             - std::min(landing.at[from], landing.at[e - 1])
                                             + SCAFFOLD_KMER,
                                         e - from, SCAFFOLD_MIN_ANCHORS);
            }
            if (e >= from + SCAFFOLD_MIN_ANCHORS) {
                out.push_back(Landing{landing.kind, landing.reverse,
                                      vector<Anchor>(landing.anchors.begin() + from, landing.anchors.begin() + e),
                                      vector<int64_t>(landing.at.begin() + from, landing.at.begin() + e)});
            }
            from = dropped ? e + 1 : e;
        }
        return out;
    };
    vector<Landing> taken;
    for (Landing& found : ordered) {
        vector<Landing> pending;
        pending.push_back(std::move(found));
        while (true) {
            optional<pair<size_t, size_t>> hit;
            for (size_t i = 0; i < pending.size() && !hit; ++i) {
                const auto mine = range_of(pending[i]);
                for (size_t j = 0; j < taken.size(); ++j) {
                    const auto theirs = range_of(taken[j]);
                    if (std::max(mine.first, theirs.first) <= std::min(mine.second, theirs.second)) {
                        hit = make_pair(i, j);
                        break;
                    }
                }
            }
            if (!hit) {
                break;
            }
            const auto [i, j] = *hit;
            const auto mine = range_of(pending[i]);
            const auto theirs = range_of(taken[j]);
            const int64_t low = std::max(mine.first, theirs.first), high = std::min(mine.second, theirs.second);
            auto on = [&](const Landing& landing) {
                return std::count_if(landing.at.begin(), landing.at.end(),
                                     [&](int64_t x) { return x >= low && x <= high; });
            };
            if (on(pending[i]) > on(taken[j])) {
                vector<Landing> split = pieces(taken[j], low, high);
                taken.erase(taken.begin() + j);
                taken.insert(taken.begin() + j, std::make_move_iterator(split.begin()),
                             std::make_move_iterator(split.end()));
            } else {
                vector<Landing> split = pieces(pending[i], low, high);
                pending.erase(pending.begin() + i);
                pending.insert(pending.begin() + i, std::make_move_iterator(split.begin()),
                               std::make_move_iterator(split.end()));
            }
        }
        for (Landing& landing : pending) {
            taken.push_back(std::move(landing));
        }
    }
    if (taken.empty()) {
        return nullopt;
    }
    for (Landing& landing : taken) {
        landing.reversed = landing.reverse != reverse;
        if (landing.reversed) {
            std::reverse(landing.anchors.begin(), landing.anchors.end());
            for (Anchor& anchor : landing.anchors) {
                anchor.second = uint32_t(n - int64_t(anchor.second) - kmer);
            }
            if (landing.kind != 'S') {
                landing.kind = 'S';
            }
        }
    }
    std::stable_sort(taken.begin(), taken.end(), [](const Landing& a, const Landing& b) {
        return a.anchors.front().second < b.anchors.front().second;
    });
    // Kept: the flank landings, the largest site landing, and site landings continuing a kept
    // neighbour.
    vector<bool> keep(taken.size(), false);
    optional<size_t> largest_site;
    for (size_t i = 0; i < taken.size(); ++i) {
        if (taken[i].kind != 'S') {
            keep[i] = true;
        } else if (!largest_site || taken[i].anchors.size() > taken[*largest_site].anchors.size()) {
            largest_site = i;
        }
    }
    if (largest_site) {
        keep[*largest_site] = true;
    }
    auto continues = [](const Landing& x, const Landing& y) {
        if (x.reversed != y.reversed) {
            return false;
        }
        const Anchor& a = x.anchors.back();
        const Anchor& b = y.anchors.front();
        return !(x.reversed ? jumps(-int64_t(a.first), a.second, -int64_t(b.first), b.second) : jumps(a, b));
    };
    for (bool grew = true; grew;) {
        grew = false;
        for (size_t i = 0; i + 1 < taken.size(); ++i) {
            if (continues(taken[i], taken[i + 1]) && keep[i] != keep[i + 1]) {
                const size_t j = keep[i] ? i + 1 : i;
                if (taken[j].kind == 'S') {
                    keep[j] = true;
                    grew = true;
                }
            }
        }
    }
    vector<Landing> kept;
    for (size_t i = 0; i < taken.size(); ++i) {
        if (keep[i]) {
            kept.push_back(std::move(taken[i]));
        } else {
            ++counted.stray_landings;
        }
    }
    // Flank landings at the contig's ends: of what follows the first end flank landing, and what
    // comes before the last start flank landing, the side with more anchors stays.
    const size_t before_ends = kept.size();
    auto ends_only = [&](char kind, bool after) {
        optional<size_t> at;
        for (size_t i = 0; i < kept.size(); ++i) {
            if (kept[i].kind == kind && (!at || !after)) {
                at = i;
            }
        }
        if (!at) {
            return;
        }
        size_t flank_anchors = 0, other_anchors = 0;
        bool others = false;
        for (size_t i = after ? *at : 0; i < (after ? kept.size() : *at + 1); ++i) {
            (kept[i].kind == kind ? flank_anchors : other_anchors) += kept[i].anchors.size();
            others |= kept[i].kind != kind;
        }
        if (!others) {
            return;
        }
        const bool drop_others = flank_anchors > other_anchors;
        vector<Landing> out;
        for (size_t i = 0; i < kept.size(); ++i) {
            const bool in_part = after ? i >= *at : i <= *at;
            if (in_part && (kept[i].kind == kind) != drop_others) {
                continue;
            }
            out.push_back(std::move(kept[i]));
        }
        kept = std::move(out);
    };
    ends_only('R', true);
    ends_only('L', false);
    counted.misplaced_flank_landings += before_ends - kept.size();
    if (kept.empty()) {
        return nullopt;
    }
    return make_pair(reverse, std::move(kept));
}

bool Scaffolder::flank_anchored(const Item& item, int strand) const {
    // Landings hold at least `SCAFFOLD_MIN_ANCHORS` anchors (`segment_anchors`); only those in
    // the orientation the contig is taken in count.
    bool start_flank = false;
    bool end_flank = false;
    for (const Landing& landing : item.landings) {
        if (!landing.reversed) {
            start_flank = start_flank || landing.kind == 'L';
            end_flank = end_flank || landing.kind == 'R';
        }
    }
    if (!start_flank && !end_flank) {
        return false;
    }
    // A contig landing in one flank only must end inside the site, or past the other bound by
    // fewer bases than a landing needs, or past a bound whose flank is too short to land in: at
    // the end of a chromosome, where a contig can hold more of the telomere than the guide.
    const int64_t start = site_start[strand];
    const int64_t end = site_end[strand];
    const int64_t landing = SCAFFOLD_KMER + SCAFFOLD_MIN_ANCHORS - 1;
    const bool short_before = guides[strand]->before.size() < SCAFFOLD_SHORT_FLANK;
    const bool short_after = guides[strand]->after.size() < SCAFFOLD_SHORT_FLANK;
    const bool reaches_start = start_flank || (short_before && item.projected_start < start);
    const bool reaches_end = end_flank || (short_after && item.projected_end > end);
    return (reaches_start && reaches_end)
           || (start_flank && item.projected_end > start && item.projected_end < end + landing)
           || (end_flank && item.projected_start < end && item.projected_start > start - landing);
}

optional<Item> Scaffolder::make_item(size_t contig, int strand) {
    auto found = landings(contig, strand);
    if (!found) {
        return nullopt;
    }
    const int64_t kmer = SCAFFOLD_KMER;
    Item item;
    item.contig = contig;
    item.reverse = found->first;
    item.landings = std::move(found->second);
    const vector<Landing>& landed = item.landings;
    const int64_t n = contigs[contig].bases.size();
    for (const Landing& landing : landed) {
        if (landing.kind == 'L') {
            item.start_flank.insert(item.start_flank.end(), landing.anchors.begin(), landing.anchors.end());
        } else if (landing.kind == 'R') {
            item.end_flank.insert(item.end_flank.end(), landing.anchors.begin(), landing.anchors.end());
        }
    }
    item.in_line = true;
    for (size_t i = 0; i < landed.size(); ++i) {
        if (landed[i].reversed) {
            item.in_line = false;
        }
        if (i + 1 < landed.size() && !(landed[i].kind == landed[i + 1].kind && landed[i].kind != 'S')
            && jumps(landed[i].anchors.back(), landed[i + 1].anchors.front())) {
            item.in_line = false;
        }
    }
    const optional<Placed>& where = placed[contig][strand];
    if (item.in_line && where && where->reverse == item.reverse) {
        item.anchors = where->anchors;
        item.span_start = item.anchors.front().first;
        item.span_end = item.anchors.back().first;
        item.projected_start = int64_t(item.anchors.front().first) - item.anchors.front().second;
        item.projected_end = int64_t(item.anchors.back().first) + n - item.anchors.back().second;
    } else {
        // A bridge: span and projections from its end landings.
        for (const Landing& landing : landed) {
            if (!landing.reversed) {
                item.anchors.insert(item.anchors.end(), landing.anchors.begin(), landing.anchors.end());
            }
        }
        std::sort(item.anchors.begin(), item.anchors.end(), [](const Anchor& a, const Anchor& b) {
            return a.first != b.first ? a.first < b.first : a.second < b.second;
        });
        const int64_t start = site_start[strand], end = site_end[strand];
        optional<int64_t> first, first_near, last;
        for (const Landing& landing : landed) {
            for (const Anchor& anchor : landing.anchors) {
                const int64_t p = anchor.first;
                if (landing.kind != 'S' || (start <= p && p < end)) {
                    first = first ? std::min(*first, p) : p;
                    last = last ? std::max(*last, p) : p;
                    if (p >= start - int64_t(SCAFFOLD_NEAR_FLANK)) {
                        first_near = first_near ? std::min(*first_near, p) : p;
                    }
                }
            }
        }
        if (!first) {
            return nullopt;
        }
        if (first_near != first) {
            // Anchors more than the near flank before the site are left out of the span.
            counted.flank_edge.note(0, size_t(start - *first), SCAFFOLD_NEAR_FLANK);
        }
        item.span_start = first_near ? *first_near : *first;
        item.span_end = *last;
        const Landing& head = landed.front();
        const Landing& tail = landed.back();
        item.projected_start = head.kind == 'L' || (!head.reversed && int64_t(head.anchors.front().first) == item.span_start)
                                   ? int64_t(head.anchors.front().first) - head.anchors.front().second
                                   : item.span_start;
        item.projected_end = tail.kind == 'R' || (!tail.reversed && int64_t(tail.anchors.back().first) == item.span_end)
                                 ? int64_t(tail.anchors.back().first) + n - tail.anchors.back().second
                                 : item.span_end;
        if (!item.in_line) {
            ++counted.bridges;
        }
    }
    item.flank = !item.start_flank.empty() || !item.end_flank.empty();
    if (where) {
        auto plain = std::make_unique<Item>();
        plain->contig = contig;
        plain->reverse = where->reverse;
        plain->anchors = where->anchors;
        plain->span_start = where->anchors.front().first;
        plain->span_end = where->anchors.back().first;
        plain->projected_start = int64_t(where->anchors.front().first) - where->anchors.front().second;
        plain->projected_end = int64_t(where->anchors.back().first) + n - where->anchors.back().second;
        item.plain = std::move(plain);
    }
    return item;
}

const vector<Anchor>& Scaffolder::cut_chain(const Item& item, int strand, int64_t at, bool left) {
    const auto key = make_tuple(item.contig, item.reverse, strand, at, left);
    auto found = cut_chains.find(key);
    if (found == cut_chains.end()) {
        const string& guide = joined[strand];
        const int64_t from = left ? std::max<int64_t>(0, at - int64_t(SCAFFOLD_NEAR_FLANK)) : at;
        const int64_t to = left ? at : std::min<int64_t>(guide.size(), at + int64_t(SCAFFOLD_NEAR_FLANK));
        auto window = memo.windows.find({strand, from, to});
        if (window == memo.windows.end()) {
            window = memo.windows.emplace(make_tuple(strand, from, to), unique_kmers(guide.substr(from, to - from))).first;
        }
        vector<Anchor> anchors = best_run(chain(window->second, oriented_kmers(item.contig, item.reverse)), &counted);
        // A chain that reaches the end of a guide window cut at the near flank.
        const int64_t kmer = SCAFFOLD_KMER;
        if (!anchors.empty()
            && (left ? from > 0 && int64_t(anchors.front().first) < kmer
                     : to < int64_t(guide.size())
                           && int64_t(anchors.back().first) + 2 * kmer > to - from)) {
            counted.flank_edge.note(0, SCAFFOLD_NEAR_FLANK, SCAFFOLD_NEAR_FLANK);
        }
        for (Anchor& anchor : anchors) {
            anchor.first += from;
        }
        found = cut_chains.emplace(key, std::move(anchors)).first;
    }
    return found->second;
}

optional<int64_t> Scaffolder::exact_cut(const vector<Anchor>& anchors, const string& bases, int strand, int64_t at,
                                        bool left) const {
    const string& guide = joined[strand];
    const int64_t kmer = SCAFFOLD_KMER;
    std::set<int64_t> failed;
    // Anchors on one diagonal fail together from the nearest one out, so each diagonal is
    // compared once.
    for (size_t i = 0; i < anchors.size(); ++i) {
        const Anchor& anchor = anchors[left ? anchors.size() - 1 - i : i];
        const int64_t p = anchor.first, q = anchor.second;
        if ((left ? p + kmer > at : p < at) || failed.count(q - p)) {
            continue;
        }
        if (left) {
            const int64_t length = at - p;
            if (q + length <= int64_t(bases.size()) && guide.compare(p, length, bases, q, length) == 0) {
                return q + length;
            }
        } else {
            const int64_t length = p + kmer - at;
            const int64_t from = q + at - p;
            if (from >= 0 && guide.compare(at, length, bases, from, length) == 0) {
                return from;
            }
        }
        failed.insert(q - p);
    }
    return nullopt;
}

optional<pair<int64_t, ScaffoldJunction>> Scaffolder::item_flank_cut(const Item& item, int strand, int64_t at,
                                                                     bool left, ScaffoldCounters& counts) {
    // The chain counts what it finds once per scaffold, as before; the cut depends only on it.
    const vector<Anchor>& anchors = cut_chain(item, strand, at, left);
    const auto key = make_tuple(item.contig, item.reverse, strand, at, left);
    auto found = memo.flank_cuts.find(key);
    if (found == memo.flank_cuts.end()) {
        ScaffoldCounters aligned;
        auto cut = flank_cut(anchors, oriented(item.contig, item.reverse), strand, at, left, aligned);
        found = memo.flank_cuts.emplace(key, make_pair(cut, aligned.band)).first;
    }
    counts.band += found->second.second;
    return found->second.first;
}

optional<pair<int64_t, ScaffoldJunction>> Scaffolder::flank_cut(const vector<Anchor>& anchors, const string& bases,
                                                                int strand, int64_t at, bool left,
                                                                ScaffoldCounters& counts) const {
    if (anchors.empty()) {
        return nullopt;
    }
    if (const auto exact = exact_cut(anchors, bases, strand, at, left)) {
        return make_pair(*exact, ScaffoldJunction::bound);
    }
    const string& guide = joined[strand];
    const int64_t kmer = SCAFFOLD_KMER;
    map<int64_t, size_t> count;
    for (const Anchor& anchor : anchors) {
        ++count[int64_t(anchor.second) - anchor.first];
    }
    int64_t main = 0;
    size_t most = 0;
    for (const Anchor& anchor : anchors) {
        const size_t here = count[int64_t(anchor.second) - anchor.first];
        if (here > most) {
            most = here;
            main = int64_t(anchor.second) - anchor.first;
        }
    }
    std::set<int64_t> seen;
    // The best edits, guide bases and cut so far.
    optional<array<int64_t, 3>> best;
    // The alignments made for the cut, and the widest band.
    LimitCount aligned_cuts;
    for (size_t i = 0; i < anchors.size(); ++i) {
        const Anchor& anchor = anchors[left ? anchors.size() - 1 - i : i];
        const int64_t p = anchor.first, q = anchor.second;
        const int64_t diagonal = q - p;
        if (!seen.insert(diagonal).second) {
            continue;
        }
        string flank, contig;
        if (left) {
            flank = guide.substr(p, at - p);
            contig = bases.substr(std::min<int64_t>(q, bases.size()), 2 * (at - p));
        } else {
            flank.assign(guide.rbegin() + (guide.size() - (p + kmer)), guide.rbegin() + (guide.size() - at));
            const int64_t from = std::max<int64_t>(0, q + kmer - 2 * (p + kmer - at));
            contig.assign(bases.rbegin() + (bases.size() - (q + kmer)), bases.rbegin() + (bases.size() - from));
        }
        const int64_t n = flank.size();
        const int64_t band = best ? ((*best)[0] * n + (*best)[1] - 1) / (*best)[1] - 1 : n;
        if (band >= 0) {
            aligned_cuts.note(1, (size_t)band, SCAFFOLD_NEAR_FLANK);
        }
        const auto aligned = band >= 0 ? prefix_edits(flank, contig, band) : nullopt;
        if (aligned && (!best || aligned->first * (*best)[1] < (*best)[0] * n)) {
            best = array<int64_t, 3>{aligned->first, n, left ? q + aligned->second : q + kmer - aligned->second};
        }
        if (diagonal == main) {
            break;
        }
    }
    if (aligned_cuts.times > 0) {
        counts.band.note(aligned_cuts.times, aligned_cuts.largest, SCAFFOLD_NEAR_FLANK);
    }
    if (!best) {
        return nullopt;
    }
    return make_pair((*best)[2], ScaffoldJunction::flank);
}

char Scaffolder::out_of_line(const Item& item, bool left, int64_t at, int strand) {
    const vector<Landing>& landed = item.landings;
    optional<size_t> nearest;
    for (size_t i = 0; i < landed.size(); ++i) {
        if (landed[i].kind == (left ? 'L' : 'R') && (left || !nearest)) {
            nearest = i;
        }
    }
    if (!nearest) {
        return 0;
    }
    const size_t i = *nearest;
    const int64_t kmer = SCAFFOLD_KMER;
    vector<Anchor> anchors;
    if (left) {
        if (i + 1 < landed.size()
            && (landed[i + 1].reversed || jumps(landed[i].anchors.back(), landed[i + 1].anchors.front()))) {
            return 's';
        }
        std::copy_if(landed[i].anchors.begin(), landed[i].anchors.end(), std::back_inserter(anchors),
                     [&](const Anchor& a) { return int64_t(a.first) + kmer <= at; });
    } else {
        if (i > 0 && (landed[i - 1].reversed || jumps(landed[i - 1].anchors.back(), landed[i].anchors.front()))) {
            return 's';
        }
        std::copy_if(landed[i].anchors.begin(), landed[i].anchors.end(), std::back_inserter(anchors),
                     [&](const Anchor& a) { return int64_t(a.first) >= at; });
    }
    return anchors.empty() || !exact_cut(anchors, oriented(item.contig, item.reverse), strand, at, left) ? 'x' : 0;
}

Walk Scaffolder::walk(int strand, int64_t start, int64_t end, const vector<const Item*>& items, bool first_pass) {
    // A first pass counts nothing.
    ScaffoldCounters ignored;
    ScaffoldCounters& count = first_pass ? ignored : counted;
    const string& guide = joined[strand];
    const int64_t given_start = site_start[strand];
    const int64_t kmer = SCAFFOLD_KMER;
    vector<const Item*> use;
    for (const Item* item : items) {
        if (!(item->projected_end <= start || item->projected_start >= end)) {
            use.push_back(item);
        }
    }
    // One contig, one vote: a bridge with more than one contig anchored in no flank inside its
    // span is outvoted. Every bridge is judged against the contigs as they are before any is
    // outvoted.
    vector<const Item*> bridges;
    for (const Item* bridge : use) {
        if (!bridge->flank || bridge->in_line) {
            continue;
        }
        size_t inside = 0;
        for (const Item* other : use) {
            inside += other != bridge && !other->flank && bridge->span_start <= other->span_start
                      && other->span_end <= bridge->span_end ? 1 : 0;
        }
        if (inside > 1) {
            bridges.push_back(bridge);
        }
    }
    for (const Item* bridge : bridges) {
        ++count.outvoted_bridges;
        const auto at = std::find(use.begin(), use.end(), bridge);
        const Item* plain = bridge->plain.get();
        if (plain && !(plain->projected_end <= start || plain->projected_start >= end)) {
            *at = plain;
        } else {
            use.erase(at);
        }
    }
    std::stable_sort(use.begin(), use.end(),
                     [](const Item* a, const Item* b) { return a->span_start < b->span_start; });
    vector<const Item*> kept;
    int64_t furthest = 0;
    for (const Item* item : use) {
        if (!kept.empty() && item->span_end <= furthest) {
            ++count.contained;
            continue;
        }
        furthest = kept.empty() ? item->span_end : std::max(furthest, item->span_end);
        kept.push_back(item);
    }
    // The stretches of the site a bridge covers, each landing's, flank landings included.
    auto stretches_of = [&](const Item& item) {
        vector<pair<int64_t, int64_t>> out;
        for (const Landing& landing : item.landings) {
            const int64_t first = landing.reversed ? landing.anchors.back().first : landing.anchors.front().first;
            const int64_t last = landing.reversed ? landing.anchors.front().first : landing.anchors.back().first;
            const int64_t low = std::max(start, first), high = std::min(end, last + kmer);
            if (low < high) {
                out.emplace_back(low, high);
            }
        }
        std::sort(out.begin(), out.end());
        return out;
    };
    // A kept bridge the walk takes no bases from covers nothing: it is left out and the walk is
    // made again, until every kept bridge gives bases.
    while (true) {
        vector<pair<int64_t, int64_t>> covered;
        for (const Item* item : kept) {
            if (!item->in_line) {
                const vector<pair<int64_t, int64_t>> own = stretches_of(*item);
                covered.insert(covered.end(), own.begin(), own.end());
            }
        }
        std::sort(covered.begin(), covered.end());
        // The kept contigs the walk takes bases from.
        std::set<const Item*> gave;
        // Whether a kept contig from each on has an end flank landing.
        vector<bool> end_flank_from(kept.size() + 1, false);
        for (size_t k = kept.size(); k-- > 0;) {
            end_flank_from[k] = end_flank_from[k + 1] || !kept[k]->end_flank.empty();
        }
        Walk out;
        ScaffoldedAllele& allele = out.allele;
        auto add = [&](const string& bases, int64_t from, int64_t to, bool from_contig, const string& source,
                       int64_t source_from, int64_t source_to) {
            const int64_t clipped_from = std::min<int64_t>(std::max<int64_t>(from, 0), bases.size());
            const int64_t clipped_to = std::min<int64_t>(std::max<int64_t>(to, clipped_from), bases.size());
            if (clipped_to <= clipped_from) {
                return;
            }
            const size_t at = allele.bases.size();
            allele.bases.append(bases, clipped_from, clipped_to - clipped_from);
            allele.provenance.push_back({at, allele.bases.size(), from_contig, source, source_from, source_to});
            (from_contig ? allele.contig_bases : allele.fill_bases) += clipped_to - clipped_from;
        };
        // The guide's bases from `from` to `to` that no kept bridge covers.
        auto fill = [&](int64_t from, int64_t to) {
            for (const auto& [low, high] : covered) {
                if (high <= from || low >= to) {
                    continue;
                }
                if (low > from) {
                    add(guide, from, low, false, "called", from - given_start, low - given_start);
                }
                from = std::max(from, high);
                if (from >= to) {
                    return;
                }
            }
            if (from < to) {
                add(guide, from, to, false, "called", from - given_start, to - given_start);
            }
        };
        // The end of the covered stretch a bridge enters at `at`.
        auto covered_to = [&](int64_t at) {
            for (const auto& [low, high] : covered) {
                if ((low <= at && at < high) || low == at) {
                    at = std::max(at, high);
                }
            }
            return at;
        };
        int64_t reached = start;
        bool ended_inside = false;
        ScaffoldJunction end_junction = ScaffoldJunction::bound;
        char end_out = 0;
        // The previous contig used, and where it ends.
        const Item* previous = nullptr;
        int64_t previous_end = 0;
        for (size_t k = 0; k < kept.size(); ++k) {
            const Item& item = *kept[k];
            const string& bases = oriented(item.contig, item.reverse);
            const string name = contigs[item.contig].name + (item.reverse ? "-" : "+");
            vector<Anchor> inside;
            std::copy_if(item.anchors.begin(), item.anchors.end(), std::back_inserter(inside), [&](const Anchor& a) {
                return int64_t(a.first) >= start && int64_t(a.first) + kmer <= end;
            });
            const bool first = allele.contigs.empty();
            int64_t fill_to = reached;
            int64_t from = 0;
            ScaffoldJunction junction = ScaffoldJunction::fill;
            char out_at_start = 0;
            if (first && first_pass && !item.start_flank.empty() && (out_at_start = out_of_line(item, true, start, strand))) {
                from = 0;
            } else if (first) {
                if (const auto cut = item_flank_cut(item, strand, start, true, count)) {
                    from = cut->first;
                    junction = cut->second;
                } else if (!inside.empty()) {
                    fill_to = inside.front().first;
                    from = inside.front().second;
                    junction = ScaffoldJunction::fill;
                } else {
                    continue;
                }
            } else if (item.projected_start >= reached) {
                fill_to = std::min(item.projected_start, end);
                junction = ScaffoldJunction::fill;
            } else {
                const vector<Anchor> overlap = chain(oriented_kmers(previous->contig, previous->reverse),
                                                     oriented_kmers(item.contig, item.reverse));
                optional<Anchor> through;
                for (const auto& [seg_from, seg_to] : segments(overlap, &count)) {
                    const int64_t span = int64_t(overlap[seg_to - 1].first) - overlap[seg_from].first;
                    if (int64_t(overlap[seg_from].second) > span || previous_end - int64_t(overlap[seg_to - 1].first) > span) {
                        continue;
                    }
                    for (size_t a = seg_from; a < seg_to; ++a) {
                        if (int64_t(overlap[a].first) < previous_end) {
                            through = overlap[a];
                        }
                    }
                }
                if (through) {
                    from = int64_t(through->second) + (previous_end - int64_t(through->first));
                    junction = ScaffoldJunction::dovetail;
                } else {
                    junction = ScaffoldJunction::abut;
                }
            }
            // The walk ends at a contig landing in the end flank where one is kept.
            const bool own_end_flank = std::ranges::any_of(item.landings, [](const Landing& landing) {
                return landing.kind == 'R' && !landing.reversed;
            });
            bool passes = item.projected_end > end && (!item.end_flank.empty() || !end_flank_from[0]);
            if (options.flank_partition && !passes && own_end_flank) {
                // A contig landing in the end flank ends the walk at its own cut there: an overlap
                // join to a later contig, which a duplication can make, does not override it.
                passes = true;
                ++count.end_flank_stops;
            }
            bool cut_inside = false;
            int64_t to = 0;
            int64_t next = 0;
            char out_at_end = 0;
            if (passes && first_pass && !item.end_flank.empty() && (out_at_end = out_of_line(item, false, end, strand))) {
                to = bases.size();
                next = end;
                end_out = out_at_end;
            } else if (passes) {
                if (const auto cut = item_flank_cut(item, strand, end, false, count)) {
                    to = cut->first;
                    next = end;
                    end_junction = cut->second;
                    end_out = 0;
                } else if (!inside.empty()) {
                    to = int64_t(inside.back().second) + kmer;
                    next = int64_t(inside.back().first) + kmer;
                    cut_inside = true;
                } else {
                    continue;
                }
            } else {
                to = bases.size();
                next = item.in_line ? item.projected_end
                                    : covered_to(std::max({reached, fill_to, first ? start : item.span_start}));
            }
            if (to <= from) {
                continue;
            }
            fill(reached, fill_to);
            if (first) {
                out.first = &item;
                out.first_out = out_at_start;
            }
            allele.junctions.push_back(junction);
            const size_t had = allele.bases.size();
            add(bases, from, to, true, name, from, to);
            if (allele.bases.size() > had) {
                gave.insert(&item);
            }
            allele.contigs.push_back(name);
            reached = std::max(reached, next);
            previous = &item;
            previous_end = to;
            ended_inside = cut_inside;
            out.last = &item;
            out.last_out = passes && !cut_inside ? end_out : 0;
            if (passes || (reached >= end && !end_flank_from[k + 1])) {
                break;
            }
        }
        if (reached < end || ended_inside) {
            fill(reached, end);
            allele.junctions.push_back(ScaffoldJunction::fill);
        } else if (!allele.contigs.empty() && !kept.empty()) {
            allele.junctions.push_back(end_junction);
        }
        allele.start = start;
        allele.end = end;
        vector<const Item*> skipped;
        for (const Item* item : kept) {
            if (!item->in_line && !gave.contains(item)) {
                skipped.push_back(item);
            }
        }
        if (skipped.empty()) {
            return out;
        }
        for (const Item* item : skipped) {
            ++count.skipped_bridges;
            // The site bases it covered, each once.
            int64_t reached_to = start;
            for (const auto& [low, high] : stretches_of(*item)) {
                if (high > reached_to) {
                    count.skipped_bridge_bases += high - std::max(low, reached_to);
                    reached_to = high;
                }
            }
            kept.erase(std::find(kept.begin(), kept.end(), item));
        }
    }
}

optional<pair<int64_t, int64_t>> Scaffolder::pick_pair(int strand, const Item& item, bool left,
                                                       const vector<int64_t>& bounds, optional<size_t> agreeing) {
    const int other = 1 - strand;
    const int64_t low = std::min(bounds.front(), bounds.back()), high = std::max(bounds.front(), bounds.back());
    const int64_t from = agreeing ? bounds[*agreeing] : bounds.back();
    // From an agreeing run the search goes outwards; from the farthest anchor, inwards.
    const bool descending = agreeing.has_value() == left;
    vector<pair<int64_t, int64_t>> found;
    for (const ScaffoldBoundPair& candidate : candidates) {
        const int64_t at = candidate[strand], there = candidate[other];
        if (at < low || at > high || (descending ? at > from : at < from)) {
            continue;
        }
        if (guides[other] && (left ? there > site_start[other] : there < site_end[other])) {
            continue;
        }
        found.emplace_back(at, there);
    }
    std::sort(found.begin(), found.end());
    found.erase(std::unique(found.begin(), found.end()), found.end());
    if (descending) {
        std::reverse(found.begin(), found.end());
    }
    for (const auto& [at, there] : found) {
        if (!cut_chain(item, strand, at, left).empty()) {
            return make_pair(at, there);
        }
    }
    return nullopt;
}

vector<Request> Scaffolder::requests(int strand, const Walk& first_pass) {
    vector<Request> out;
    const int64_t kmer = SCAFFOLD_KMER;
    const int64_t start = site_start[strand], end = site_end[strand];
    if (first_pass.first && first_pass.first_out) {
        const Item& item = *first_pass.first;
        const Landing* flank = nullptr;
        for (const Landing& landing : item.landings) {
            if (landing.kind == 'L') {
                flank = &landing;
            }
        }
        // Mirrored, so that positions grow away from the bound.
        vector<pair<int64_t, int64_t>> anchors;
        for (auto at = flank->anchors.rbegin(); at != flank->anchors.rend(); ++at) {
            if (int64_t(at->first) + kmer <= start) {
                anchors.emplace_back(-int64_t(at->first), -int64_t(at->second));
            }
        }
        const optional<size_t> agreeing = agree_from(anchors, -(start - kmer));
        if (!agreeing) {
            ++counted.far_moves;
        }
        if (!anchors.empty()) {
            vector<int64_t> bounds;
            for (const auto& anchor : anchors) {
                bounds.push_back(-anchor.first + kmer);
            }
            if (const auto picked = pick_pair(strand, item, true, bounds, agreeing)) {
                out.push_back(Request{0, strand, picked->first, picked->second});
            } else {
                ++counted.refused_moves;
            }
        }
    }
    if (first_pass.last && first_pass.last_out) {
        const Item& item = *first_pass.last;
        const Landing* flank = nullptr;
        for (const Landing& landing : item.landings) {
            if (landing.kind == 'R' && !flank) {
                flank = &landing;
            }
        }
        vector<pair<int64_t, int64_t>> anchors;
        for (const Anchor& anchor : flank->anchors) {
            if (int64_t(anchor.first) >= end) {
                anchors.emplace_back(anchor.first, anchor.second);
            }
        }
        const optional<size_t> agreeing = agree_from(anchors, end);
        if (!agreeing) {
            ++counted.far_moves;
        }
        if (!anchors.empty()) {
            vector<int64_t> bounds;
            for (const auto& anchor : anchors) {
                bounds.push_back(anchor.first);
            }
            if (const auto picked = pick_pair(strand, item, false, bounds, agreeing)) {
                out.push_back(Request{1, strand, picked->first, picked->second});
            } else {
                ++counted.refused_moves;
            }
        }
    }
    return out;
}

ScaffoldResult Scaffolder::run() {
    ScaffoldResult result;
    // The contigs in the order of their names.
    vector<size_t> order(contigs.size());
    std::iota(order.begin(), order.end(), 0);
    std::stable_sort(order.begin(), order.end(),
                     [&](size_t a, size_t b) { return contigs[a].name < contigs[b].name; });
    // 1. Each contig's placement on each strand it may serve, on the near guide.
    const array<string, 2>& near = memo.near;
    const array<int64_t, 2>& near_offset = memo.near_offset;
    {
        const array<Unique, 2>& near_kmers = memo.near_kmers;
        for (const size_t c : order) {
            // Whether the contig shares an anchor with a guide it may serve.
            bool anchored = false;
            for (int strand = 0; strand < 2; ++strand) {
                if (!guides[strand] || (contigs[c].strand && *contigs[c].strand != strand)) {
                    continue;
                }
                for (const bool reverse : {false, true}) {
                    const vector<Anchor> chained = chain(near_kmers[strand], oriented_kmers(c, reverse));
                    anchored = anchored || !chained.empty();
                    vector<Anchor> anchors = best_run(chained, &counted);
                    const int64_t kmer = SCAFFOLD_KMER;
                    if (!anchors.empty()
                        && ((near_offset[strand] > 0 && int64_t(anchors.front().first) < kmer)
                            || (guides[strand]->after.size() > SCAFFOLD_NEAR_FLANK
                                && int64_t(anchors.back().first) + 2 * kmer
                                       > int64_t(near[strand].size())))) {
                        // The placement reaches the end of a flank cut at the near flank.
                        counted.flank_edge.note(0, SCAFFOLD_NEAR_FLANK, SCAFFOLD_NEAR_FLANK);
                    }
                    for (Anchor& anchor : anchors) {
                        anchor.first += near_offset[strand];
                    }
                    if (!anchors.empty() && (!placed[c][strand] || anchors.size() > placed[c][strand]->anchors.size())) {
                        placed[c][strand] = Placed{reverse, std::move(anchors)};
                    }
                }
            }
            if (!anchored) {
                counted.no_anchor.note(contigs[c].bases.size(), 0, 1);
            }
        }
    }
    // Each contig's item on each strand it is placed on, made once.
    vector<array<optional<Item>, 2>> made(contigs.size());
    vector<array<bool, 2>> tried(contigs.size(), {false, false});
    auto item_of = [&](size_t c, int strand) -> optional<Item>& {
        if (!tried[c][strand]) {
            tried[c][strand] = true;
            made[c][strand] = make_item(c, strand);
        }
        return made[c][strand];
    };
    vector<size_t> on_guide;
    for (const size_t c : order) {
        if (!placed[c][0] && !placed[c][1]) {
            continue;
        }
        if (options.flank_partition) {
            // A contig serves a strand only where it lands in the site's flanks there; one that
            // does on neither is a paralog or of another site, and is left out.
            for (int strand = 0; strand < 2; ++strand) {
                if (placed[c][strand]) {
                    const optional<Item>& item = item_of(c, strand);
                    if (!item || !flank_anchored(*item, strand)) {
                        placed[c][strand].reset();
                    }
                }
            }
            if (!placed[c][0] && !placed[c][1]) {
                ++counted.flankless_contigs;
                counted.flankless_bases += contigs[c].bases.size();
                flankless.push_back(contigs[c].name);
                continue;
            }
        }
        on_guide.push_back(c);
    }
    // 2. Each placed contig's strand.
    vector<int> strand_of(contigs.size(), 0);
    const bool free_contigs = std::ranges::any_of(on_guide, [&](size_t c) { return !contigs[c].strand; });
    if (free_contigs) {
        if (!memo.specific_made) {
            memo.specific_made = true;
            for (int strand = 0; strand < 2; ++strand) {
                if (guides[strand]) {
                    memo.specific[strand] = kmers_not_in(near[strand], guides[1 - strand] ? &near[1 - strand] : nullptr);
                }
            }
        }
        const array<vector<uint64_t>, 2>& specific = memo.specific;
        vector<array<int64_t, 2>> evidence(contigs.size(), {0, 0});
        for (const size_t c : on_guide) {
            // The contig's distinct 31-mers in either orientation, found in each strand's.
            optional<vector<uint64_t>>& codes = memo.either_orientation[c];
            if (!codes) {
                codes = both_orientations(contigs[c].bases);
            }
            for (int strand = 0; strand < 2; ++strand) {
                evidence[c][strand] = int64_t(hits_of(*codes, specific[strand]));
            }
        }
        // The guide positions each pair of contigs both anchor at.
        map<pair<size_t, size_t>, int64_t> shared;
        for (int strand = 0; strand < 2; ++strand) {
            vector<pair<uint32_t, size_t>> at;
            for (const size_t c : on_guide) {
                if (placed[c][strand]) {
                    for (const Anchor& anchor : placed[c][strand]->anchors) {
                        at.emplace_back(anchor.first, c);
                    }
                }
            }
            std::sort(at.begin(), at.end());
            for (size_t i = 0; i < at.size();) {
                size_t j = i + 1;
                while (j < at.size() && at[j].first == at[i].first) {
                    ++j;
                }
                for (size_t a = i; a < j; ++a) {
                    for (size_t b = a + 1; b < j; ++b) {
                        ++shared[{std::min(at[a].second, at[b].second), std::max(at[a].second, at[b].second)}];
                    }
                }
                i = j;
            }
        }
        vector<vector<pair<size_t, int64_t>>> neighbours(contigs.size());
        for (const auto& [pair_of, weight] : shared) {
            neighbours[pair_of.first].emplace_back(pair_of.second, weight);
            neighbours[pair_of.second].emplace_back(pair_of.first, weight);
        }
        for (const size_t c : on_guide) {
            strand_of[c] = contigs[c].strand ? *contigs[c].strand : evidence[c][0] >= evidence[c][1] ? 0 : 1;
        }
        while (true) {
            optional<size_t> best;
            int64_t best_gain = 0;
            for (const size_t c : on_guide) {
                // A contig moves only to a strand it is placed on, which has a guide.
                if (contigs[c].strand || !placed[c][1 - strand_of[c]]) {
                    continue;
                }
                int64_t gain = evidence[c][1 - strand_of[c]] - evidence[c][strand_of[c]];
                for (const auto& [d, weight] : neighbours[c]) {
                    gain += strand_of[d] == strand_of[c] ? weight : -weight;
                }
                if (!best || gain > best_gain) {
                    best = c;
                    best_gain = gain;
                }
            }
            if (!best || best_gain <= 0) {
                break;
            }
            strand_of[*best] ^= 1;
        }
    } else {
        for (const size_t c : on_guide) {
            strand_of[c] = *contigs[c].strand;
        }
    }
    // 3 and 4. Each strand's contigs, as its walk takes them.
    array<vector<Item>, 2> items;
    array<vector<const Item*>, 2> taken;
    for (int strand = 0; strand < 2; ++strand) {
        if (!guides[strand]) {
            continue;
        }
        for (const size_t c : on_guide) {
            if (strand_of[c] == strand && placed[c][strand]) {
                if (optional<Item>& item = item_of(c, strand)) {
                    items[strand].push_back(std::move(*item));
                    item.reset();
                }
            }
        }
        for (const Item& item : items[strand]) {
            taken[strand].push_back(&item);
        }
    }
    // 6. A first pass of each strand's walk, and the bound moves it asks for.
    array<array<int64_t, 2>, 2> bounds{{{site_start[0], site_end[0]}, {site_start[1], site_end[1]}}};
    vector<Request> asked;
    for (int strand = 0; strand < 2; ++strand) {
        if (guides[strand]) {
            const Walk first_pass = walk(strand, site_start[strand], site_end[strand], taken[strand], true);
            for (const Request& request : requests(strand, first_pass)) {
                asked.push_back(request);
            }
        }
    }
    for (int side = 0; side < 2; ++side) {
        const Request* pick = nullptr;
        int64_t farthest = 0;
        for (const Request& request : asked) {
            const int64_t moved = (request.at - bounds[request.strand][side]) * (side == 1 ? 1 : -1);
            if (request.side == side && (!pick || moved > farthest)) {
                pick = &request;
                farthest = moved;
            }
        }
        if (!pick) {
            continue;
        }
        const int other = 1 - pick->strand;
        bounds[pick->strand][side] = pick->at;
        if (guides[other]) {
            bounds[other][side] = pick->other;
        }
        ScaffoldBoundPair pair{0, 0};
        pair[pick->strand] = pick->at;
        pair[other] = pick->other;
        result.moves[side] = ScaffoldBoundMove{pair, pick->strand};
        ++counted.bound_moves;
    }
    // 5. Each strand's allele.
    for (int strand = 0; strand < 2; ++strand) {
        if (!guides[strand]) {
            continue;
        }
        ScaffoldedAllele allele = walk(strand, bounds[strand][0], bounds[strand][1], taken[strand], false).allele;
        const string span = joined[strand].substr(allele.start, allele.end - allele.start);
        if (span.size() < SCAFFOLD_KMER || allele.bases.size() < SCAFFOLD_KMER) {
            allele.span_in_allele = allele.allele_in_span = std::nan("");
        } else {
            allele.span_in_allele = share_in(unique_kmers(span).codes, both_orientations(allele.bases));
            allele.allele_in_span = share_in(unique_kmers(allele.bases).codes, both_orientations(span));
        }
        result.alleles[strand] = std::move(allele);
    }
    result.counters = counted;
    result.flankless = std::move(flankless);
    return result;
}

}

const char* junction_name(ScaffoldJunction junction) {
    switch (junction) {
    case ScaffoldJunction::fill: return "fill";
    case ScaffoldJunction::bound: return "bound";
    case ScaffoldJunction::flank: return "flank";
    case ScaffoldJunction::dovetail: return "dovetail";
    case ScaffoldJunction::abut: return "abut";
    }
    return "";
}

size_t bases_not_in(const string& bases, const vector<string>& alleles) {
    vector<uint64_t> known;
    for (const string& allele : alleles) {
        const vector<uint64_t> codes = both_orientations(allele);
        vector<uint64_t> merged;
        std::set_union(known.begin(), known.end(), codes.begin(), codes.end(),
                       std::back_inserter(merged));
        known = std::move(merged);
    }
    // The 31-mers come in order of their starts, so each adds the bases past those counted.
    size_t counted = 0;
    size_t covered_to = 0;
    for_each_kmer(bases, [&](uint64_t code, uint32_t at) {
        if (!std::binary_search(known.begin(), known.end(), code)) {
            counted += at + SCAFFOLD_KMER - std::max<size_t>(at, covered_to);
            covered_to = at + SCAFFOLD_KMER;
        }
    });
    return counted;
}

namespace {

/// Return whether `allele` uses the contig named `name`, in either orientation.
bool uses_contig(const optional<ScaffoldedAllele>& allele, std::string_view name) {
    if (!allele) {
        return false;
    }
    return std::ranges::any_of(allele->contigs, [&](std::string_view used) {
        return used.size() == name.size() + 1 && used.compare(0, name.size(), name) == 0;
    });
}

/// Return the bases of `contigs` in a 31-mer in neither of `result`'s alleles.
size_t bases_left_out(const vector<ScaffoldContig>& contigs, const ScaffoldResult& result) {
    vector<string> alleles;
    for (const optional<ScaffoldedAllele>& allele : result.alleles) {
        if (allele) {
            alleles.push_back(allele->bases);
        }
    }
    size_t total = 0;
    for (const ScaffoldContig& contig : contigs) {
        total += bases_not_in(contig.bases, alleles);
    }
    return total;
}

/// Return `contigs` without those named in `names`.
vector<ScaffoldContig> without_named(const vector<ScaffoldContig>& contigs,
                                     const vector<string>& names) {
    vector<ScaffoldContig> kept;
    std::ranges::copy_if(contigs, std::back_inserter(kept), [&](const ScaffoldContig& contig) {
        return std::ranges::find(names, contig.name) == names.end();
    });
    return kept;
}

/// The best scaffold of a site found so far: the contigs, each with the strand it is fixed to if
/// any, what the scaffolder made of them, and how many bases of the contigs it leaves out of
/// both alleles, those left out for landing in no flank not counted.
struct ScaffoldTry {
    vector<ScaffoldContig> placed;
    ScaffoldResult result;
    size_t left_out = 0;
};

/**
 * Try the contig `best.placed[i]` fixed to strand 0 and then to strand 1, scaffolding again each
 * time, and keep the first try that is better than `best`.
 *
 * A try is better where its allele of that strand uses the contig, and it leaves fewer bases of
 * the contigs not in `flankless` out of both alleles. Return whether one was, after making it
 * `best`. The scaffolds share `memo`.
 */
bool retry_on_each_strand(const array<optional<ScaffoldGuide>, 2>& guides,
                          const vector<ScaffoldBoundPair>& candidates,
                          const ScaffoldOptions& options, const vector<string>& flankless,
                          size_t i, ScaffoldTry& best, ScaffoldMemo& memo) {
    const string name = best.placed[i].name;
    for (int strand = 0; strand < 2; ++strand) {
        vector<ScaffoldContig> tried = best.placed;
        tried[i].strand = strand;
        ScaffoldResult retry = Scaffolder(guides, tried, candidates, options, memo).run();
        if (!uses_contig(retry.alleles[strand], name)) {
            continue;
        }
        const size_t retry_left_out = bases_left_out(without_named(tried, flankless), retry);
        if (retry_left_out < best.left_out) {
            best = ScaffoldTry{std::move(tried), std::move(retry), retry_left_out};
            return true;
        }
    }
    return false;
}

}

ScaffoldResult scaffold_alleles(const array<optional<ScaffoldGuide>, 2>& guides,
                                const vector<ScaffoldContig>& contigs,
                                const vector<ScaffoldBoundPair>& candidates,
                                const ScaffoldOptions& options) {
    // The tries below change only which strands contigs are fixed to.
    ScaffoldMemo memo;
    ScaffoldResult result = Scaffolder(guides, contigs, candidates, options, memo).run();
    if (!guides[0] || !guides[1]) {
        return result;
    }
    // A contig left out for landing in no flank is not the site's, on either strand: it is not
    // tried, and its bases do not count as left out.
    const vector<string> flankless = result.flankless;
    // A contig that neither allele uses, and that holds bases neither allele has, was given the
    // strand where another contig covers it, by guide evidence that a structural difference
    // between the sample and the panel can make meaningless. Try it on each strand in turn, and
    // keep the try that uses it and leaves fewer of the contigs' bases out of the alleles.
    ScaffoldTry best{contigs, std::move(result), 0};
    best.left_out = bases_left_out(without_named(contigs, flankless), best.result);
    for (size_t i = 0; i < contigs.size(); ++i) {
        const ScaffoldContig& contig = contigs[i];
        if (contig.strand.has_value() || std::ranges::find(flankless, contig.name) != flankless.end()
            || uses_contig(best.result.alleles[0], contig.name)
            || uses_contig(best.result.alleles[1], contig.name)) {
            continue;
        }
        vector<string> alleles;
        for (const optional<ScaffoldedAllele>& allele : best.result.alleles) {
            alleles.push_back(allele ? allele->bases : string());
        }
        if (bases_not_in(contig.bases, alleles) >= SCAFFOLD_RETRY_MIN_BASES) {
            retry_on_each_strand(guides, candidates, options, flankless, i, best, memo);
        }
    }
    return best.result;
}

}
