#include "contig_scaffold.hpp"

#include <algorithm>
#include <cstdint>
#include <cstdlib>
#include <map>
#include <numeric>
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

/// Return how many distinct 31-mers of `bases`, in either orientation, are in `kmers`.
size_t hits(const string& bases, const vector<uint64_t>& kmers) {
    if (kmers.empty() || bases.size() < SCAFFOLD_KMER) {
        return 0;
    }
    vector<uint64_t> codes = distinct_kmers(bases);
    const vector<uint64_t> backward = distinct_kmers(reverse_complemented(bases));
    codes.insert(codes.end(), backward.begin(), backward.end());
    std::sort(codes.begin(), codes.end());
    codes.erase(std::unique(codes.begin(), codes.end()), codes.end());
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

/// Return the kept segments of `anchors`, a chain, as ranges of it.
vector<pair<size_t, size_t>> segments(const vector<Anchor>& anchors) {
    vector<pair<size_t, size_t>> kept;
    const int64_t jump = SCAFFOLD_JUMP;
    for (size_t from = 0; from < anchors.size();) {
        size_t to = from + 1;
        while (to < anchors.size()) {
            const int64_t a = int64_t(anchors[to].first) - anchors[to - 1].first;
            const int64_t b = int64_t(anchors[to].second) - anchors[to - 1].second;
            if (a > 3 * b + jump || b > 3 * a + jump) {
                break;
            }
            ++to;
        }
        if (to - from >= SCAFFOLD_MIN_ANCHORS
            && !collapsed(int64_t(anchors[to - 1].first) - anchors[from].first,
                          int64_t(anchors[to - 1].second) - anchors[from].second)) {
            kept.emplace_back(from, to);
        }
        from = to;
    }
    return kept;
}

/// Return the anchors of the run of consecutive kept segments of `anchors` with the most anchors
/// that is not collapsed as a whole.
vector<Anchor> best_run(const vector<Anchor>& anchors) {
    const vector<pair<size_t, size_t>> kept = segments(anchors);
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

/// Return the fewest unit-cost edits that align all of `x` to a prefix of `y`, if at most `most`,
/// and the length of that prefix: of the prefixes with those edits, the one nearest `x`'s length,
/// the shorter on a tie. The alignment is banded to `most` off the diagonal, which holds every
/// alignment with at most `most` edits.
optional<pair<int64_t, int64_t>> prefix_edits(const string& x, const string& y, int64_t most) {
    constexpr int64_t never = int64_t(1) << 40;
    const int64_t n = x.size();
    const int64_t m = std::min<int64_t>(y.size(), n + most);
    // Two rows, each holding its band and `never` elsewhere.
    vector<int64_t> previous(m + 1, never), current(m + 1, never);
    int64_t previous_lo = 0, previous_hi = std::min(m, most);
    for (int64_t j = previous_lo; j <= previous_hi; ++j) {
        previous[j] = j;
    }
    int64_t current_lo = 0, current_hi = -1;
    for (int64_t i = 1; i <= n; ++i) {
        const int64_t lo = std::max<int64_t>(0, i - most);
        const int64_t hi = std::min(m, i + most);
        if (lo > hi) {
            return nullopt;
        }
        for (int64_t j = current_lo; j <= current_hi; ++j) {
            current[j] = never;
        }
        int64_t left = never;
        for (int64_t j = lo; j <= hi; ++j) {
            int64_t best = std::min(previous[j] + 1, left + 1);
            if (j > 0) {
                best = std::min(best, previous[j - 1] + (y[j - 1] != x[i - 1] ? 1 : 0));
            }
            current[j] = std::min(best, never);
            left = current[j];
        }
        current_lo = previous_lo;
        current_hi = previous_hi;
        previous_lo = lo;
        previous_hi = hi;
        std::swap(previous, current);
    }
    int64_t edits = never, length = 0;
    for (int64_t j = previous_lo; j <= previous_hi; ++j) {
        if (previous[j] < edits || (previous[j] == edits && std::abs(j - n) < std::abs(length - n))) {
            edits = previous[j];
            length = j;
        }
    }
    if (edits > most) {
        return nullopt;
    }
    return make_pair(edits, length);
}

/// Where a contig is placed on a strand's guide: its orientation and its anchors, guide position
/// first.
struct Placed {
    bool reverse = false;
    vector<Anchor> anchors;
};

/// A contig placed on a strand, as the allele walk takes it.
struct Item {
    size_t contig;
    const Placed* placed;
    int64_t anchored_start;
    int64_t anchored_end;
    int64_t projected_start;
    int64_t projected_end;
};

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

array<optional<ScaffoldedAllele>, 2> scaffold_alleles(const array<optional<ScaffoldGuide>, 2>& guides,
                                                      const vector<ScaffoldContig>& contigs) {
    array<optional<ScaffoldedAllele>, 2> alleles;
    // The contigs in the order of their names.
    vector<size_t> order(contigs.size());
    std::iota(order.begin(), order.end(), 0);
    std::stable_sort(order.begin(), order.end(),
                     [&](size_t a, size_t b) { return contigs[a].name < contigs[b].name; });
    array<string, 2> joined;
    for (int strand = 0; strand < 2; ++strand) {
        if (guides[strand]) {
            joined[strand] = guides[strand]->before + guides[strand]->called + guides[strand]->after;
        }
    }
    // 1. Each contig's placement on each strand it may serve.
    vector<array<optional<Placed>, 2>> placed(contigs.size());
    {
        array<Unique, 2> guide_kmers;
        for (int strand = 0; strand < 2; ++strand) {
            if (guides[strand]) {
                guide_kmers[strand] = unique_kmers(joined[strand]);
            }
        }
        for (const size_t c : order) {
            const ScaffoldContig& contig = contigs[c];
            array<Unique, 2> oriented{unique_kmers(contig.bases),
                                      unique_kmers(reverse_complemented(contig.bases))};
            for (int strand = 0; strand < 2; ++strand) {
                if (!guides[strand] || (contig.strand && *contig.strand != strand)) {
                    continue;
                }
                for (const bool reverse : {false, true}) {
                    vector<Anchor> anchors = best_run(chain(guide_kmers[strand], oriented[reverse]));
                    if (!anchors.empty()
                        && (!placed[c][strand] || anchors.size() > placed[c][strand]->anchors.size())) {
                        placed[c][strand] = Placed{reverse, std::move(anchors)};
                    }
                }
            }
        }
    }
    vector<size_t> on_guide;
    for (const size_t c : order) {
        if (placed[c][0] || placed[c][1]) {
            on_guide.push_back(c);
        }
    }
    // 2 and 3. Each placed contig's strand.
    vector<int> strand_of(contigs.size(), 0);
    const bool free_contigs = std::ranges::any_of(on_guide, [&](size_t c) { return !contigs[c].strand; });
    if (free_contigs) {
        array<vector<uint64_t>, 2> specific;
        for (int strand = 0; strand < 2; ++strand) {
            if (guides[strand]) {
                specific[strand] = kmers_not_in(joined[strand], guides[1 - strand] ? &joined[1 - strand] : nullptr);
            }
        }
        vector<array<int64_t, 2>> evidence(contigs.size(), {0, 0});
        for (const size_t c : on_guide) {
            for (int strand = 0; strand < 2; ++strand) {
                evidence[c][strand] = hits(contigs[c].bases, specific[strand]);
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
                if (contigs[c].strand) {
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
    // 4. Each strand's allele.
    for (int strand = 0; strand < 2; ++strand) {
        if (!guides[strand]) {
            continue;
        }
        const ScaffoldGuide& guide = *guides[strand];
        const int64_t start = guide.before.size();
        const int64_t end = start + guide.called.size();
        vector<Item> items;
        for (const size_t c : on_guide) {
            if (strand_of[c] != strand || !placed[c][strand]) {
                continue;
            }
            const Placed& where = *placed[c][strand];
            const int64_t length = contigs[c].bases.size();
            Item item{c, &where, where.anchors.front().first, where.anchors.back().first,
                      int64_t(where.anchors.front().first) - where.anchors.front().second,
                      int64_t(where.anchors.back().first) + (length - int64_t(where.anchors.back().second))};
            if (item.projected_end <= start || item.projected_start >= end) {
                continue;
            }
            items.push_back(item);
        }
        std::stable_sort(items.begin(), items.end(),
                         [](const Item& a, const Item& b) { return a.anchored_start < b.anchored_start; });
        vector<Item> kept;
        int64_t furthest = 0;
        for (const Item& item : items) {
            if (!kept.empty() && item.anchored_end <= furthest) {
                continue;
            }
            furthest = kept.empty() ? item.anchored_end : std::max(furthest, item.anchored_end);
            kept.push_back(item);
        }
        ScaffoldedAllele allele;
        auto add = [&](const string& bases, int64_t from, int64_t to, bool from_contig,
                       const string& source) {
            const int64_t clipped_from = std::min<int64_t>(std::max<int64_t>(from, 0), bases.size());
            const int64_t clipped_to = std::min<int64_t>(std::max<int64_t>(to, clipped_from), bases.size());
            if (clipped_to <= clipped_from) {
                return;
            }
            const size_t at = allele.bases.size();
            allele.bases.append(bases, clipped_from, clipped_to - clipped_from);
            allele.provenance.push_back({at, allele.bases.size(), from_contig, source, size_t(from), size_t(to)});
            (from_contig ? allele.contig_bases : allele.fill_bases) += clipped_to - clipped_from;
        };
        const string& on_guide_bases = joined[strand];
        const int64_t kmer = SCAFFOLD_KMER;
        // The contig base at the start of the site, through the nearest anchor that lies wholly
        // before it and from which the contig equals the guide up to it. Anchors on one diagonal
        // fail together from the nearest one out, so each diagonal is compared once.
        auto exact_start = [&](const vector<Anchor>& anchors, const string& bases) -> optional<int64_t> {
            vector<int64_t> failed;
            auto at = std::lower_bound(anchors.begin(), anchors.end(), start, [&](const Anchor& a, int64_t x) {
                return int64_t(a.first) + kmer <= x;
            });
            while (at != anchors.begin()) {
                --at;
                const int64_t diagonal = int64_t(at->second) - at->first;
                if (std::find(failed.begin(), failed.end(), diagonal) != failed.end()) {
                    continue;
                }
                const int64_t length = start - at->first;
                if (int64_t(at->second) + length <= int64_t(bases.size())
                    && on_guide_bases.compare(at->first, length, bases, at->second, length) == 0) {
                    return int64_t(at->second) + length;
                }
                failed.push_back(diagonal);
            }
            return nullopt;
        };
        // The contig base at the end of the site, through the nearest anchor that lies wholly
        // after it and up to which the contig equals the guide from it.
        auto exact_end = [&](const vector<Anchor>& anchors, const string& bases) -> optional<int64_t> {
            vector<int64_t> failed;
            for (const Anchor& anchor : anchors) {
                const int64_t diagonal = int64_t(anchor.second) - anchor.first;
                if (int64_t(anchor.first) < end
                    || std::find(failed.begin(), failed.end(), diagonal) != failed.end()) {
                    continue;
                }
                const int64_t length = int64_t(anchor.first) + kmer - end;
                const int64_t from = int64_t(anchor.second) + kmer - length;
                if (from >= 0 && on_guide_bases.compare(end, length, bases, from, length) == 0) {
                    return from;
                }
                failed.push_back(diagonal);
            }
            return nullopt;
        };
        // The contig base at the start (`left`) or end of the site through `anchors`, a flank
        // chain: the exact cut if there is one (`bound`); otherwise, of the anchors nearest the
        // bound on each diagonal, back to the chain's most common diagonal, the one from which
        // the guide up to the bound aligns to the contig with the fewest edits per guide base,
        // the nearest on a tie, cuts where its alignment ends (`flank`).
        auto flank_cut = [&](const vector<Anchor>& anchors, const string& bases,
                             bool left) -> optional<pair<int64_t, ScaffoldJunction>> {
            if (anchors.empty()) {
                return nullopt;
            }
            if (const auto exact = left ? exact_start(anchors, bases) : exact_end(anchors, bases)) {
                return make_pair(*exact, ScaffoldJunction::bound);
            }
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
            vector<int64_t> seen;
            // The best edits, guide bases and cut so far.
            optional<array<int64_t, 3>> best;
            for (size_t i = 0; i < anchors.size(); ++i) {
                const Anchor& anchor = anchors[left ? anchors.size() - 1 - i : i];
                const int64_t p = anchor.first, q = anchor.second;
                const int64_t diagonal = q - p;
                if (std::find(seen.begin(), seen.end(), diagonal) != seen.end()) {
                    continue;
                }
                seen.push_back(diagonal);
                string flank, contig;
                if (left) {
                    flank = on_guide_bases.substr(p, start - p);
                    contig = bases.substr(std::min<int64_t>(q, bases.size()), 2 * (start - p));
                } else {
                    flank.assign(on_guide_bases.rbegin() + (on_guide_bases.size() - (p + kmer)),
                                 on_guide_bases.rbegin() + (on_guide_bases.size() - end));
                    const int64_t from = std::max<int64_t>(0, q + kmer - 2 * (p + kmer - end));
                    contig.assign(bases.rbegin() + (bases.size() - (q + kmer)), bases.rbegin() + (bases.size() - from));
                }
                const int64_t n = flank.size();
                const int64_t band = best ? ((*best)[0] * n + (*best)[1] - 1) / (*best)[1] - 1 : n;
                const auto aligned = band >= 0 ? prefix_edits(flank, contig, band) : nullopt;
                if (aligned && (!best || aligned->first * (*best)[1] < (*best)[0] * n)) {
                    best = array<int64_t, 3>{aligned->first, n, left ? q + aligned->second : q + kmer - aligned->second};
                }
                if (diagonal == main) {
                    break;
                }
            }
            if (!best) {
                return nullopt;
            }
            return make_pair((*best)[2], ScaffoldJunction::flank);
        };
        // The flank chain of the contig `bases` on one side: the chain of that flank alone
        // against it, cut and filtered as in placement, in guide positions.
        auto flank_chain = [&](const string& flank, const Unique& contig_kmers, int64_t offset) {
            vector<Anchor> anchors = best_run(chain(unique_kmers(flank), contig_kmers));
            for (Anchor& anchor : anchors) {
                anchor.first += offset;
            }
            return anchors;
        };
        // Whether `anchor` lies wholly inside the site.
        auto inside = [&](const Anchor& anchor) {
            return int64_t(anchor.first) >= start && int64_t(anchor.first) + kmer <= end;
        };
        int64_t reached = start;
        // Whether the walk ended at a contig cut short of the end of the site.
        bool ended_inside = false;
        // How the last contig cut at the end of the site joins it.
        ScaffoldJunction end_junction = ScaffoldJunction::bound;
        // The previous contig used, as placed, and where it ends.
        optional<pair<string, int64_t>> previous;
        string oriented;
        for (const Item& item : kept) {
            const ScaffoldContig& contig = contigs[item.contig];
            oriented = item.placed->reverse ? reverse_complemented(contig.bases) : contig.bases;
            const vector<Anchor>& anchors = item.placed->anchors;
            const string name = contig.name + (item.placed->reverse ? "-" : "+");
            optional<Unique> oriented_kmers;
            auto kmers_of_oriented = [&]() -> const Unique& {
                if (!oriented_kmers) {
                    oriented_kmers = unique_kmers(oriented);
                }
                return *oriented_kmers;
            };
            // Called bases fill from the position reached to `fill_to`, then the contig is used
            // from `from`.
            int64_t fill_to = reached;
            int64_t from = 0;
            ScaffoldJunction junction;
            if (allele.contigs.empty()) {
                if (const auto cut = flank_cut(flank_chain(guide.before, kmers_of_oriented(), 0), oriented, true)) {
                    from = cut->first;
                    junction = cut->second;
                } else {
                    const auto first_inside = std::find_if(anchors.begin(), anchors.end(), inside);
                    if (first_inside == anchors.end()) {
                        continue;
                    }
                    fill_to = first_inside->first;
                    from = first_inside->second;
                    junction = ScaffoldJunction::fill;
                }
            } else if (item.projected_start >= reached) {
                fill_to = std::min(item.projected_start, end);
                junction = ScaffoldJunction::fill;
            } else {
                const string& before_bases = previous->first;
                const int64_t previous_end = previous->second;
                const vector<Anchor> overlap = chain(unique_kmers(before_bases), unique_kmers(oriented));
                optional<Anchor> through;
                for (const auto& [seg_from, seg_to] : segments(overlap)) {
                    const int64_t span = int64_t(overlap[seg_to - 1].first) - overlap[seg_from].first;
                    if (int64_t(overlap[seg_from].second) > span
                        || previous_end - int64_t(overlap[seg_to - 1].first) > span) {
                        continue;
                    }
                    for (size_t k = seg_from; k < seg_to; ++k) {
                        if (int64_t(overlap[k].first) < previous_end) {
                            through = overlap[k];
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
            const bool passes = item.projected_end > end;
            bool cut_inside = false;
            int64_t to;
            int64_t next;
            if (passes) {
                if (const auto cut = flank_cut(flank_chain(guide.after, kmers_of_oriented(), end), oriented, false)) {
                    to = cut->first;
                    next = end;
                    end_junction = cut->second;
                } else {
                    const auto last_inside = std::find_if(anchors.rbegin(), anchors.rend(), inside);
                    if (last_inside == anchors.rend()) {
                        continue;
                    }
                    to = int64_t(last_inside->second) + kmer;
                    next = int64_t(last_inside->first) + kmer;
                    cut_inside = true;
                }
            } else {
                to = oriented.size();
                next = item.projected_end;
            }
            if (to <= from) {
                continue;
            }
            add(guide.called, reached - start, fill_to - start, false, "called");
            allele.junctions.push_back(junction);
            add(oriented, from, to, true, name);
            allele.contigs.push_back(name);
            reached = std::max(reached, next);
            ended_inside = cut_inside;
            previous.emplace(std::move(oriented), to);
            oriented.clear();
            if (passes || reached >= end) {
                break;
            }
        }
        if (reached < end || ended_inside) {
            add(guide.called, reached - start, end - start, false, "called");
            allele.junctions.push_back(ScaffoldJunction::fill);
        } else if (!allele.contigs.empty()) {
            allele.junctions.push_back(end_junction);
        }
        alleles[strand] = std::move(allele);
    }
    // 5. Flank agreement.
    for (int strand = 0; strand < 2; ++strand) {
        if (!alleles[strand] || alleles[strand]->contigs.empty()) {
            continue;
        }
        const ScaffoldGuide* other = guides[1 - strand] ? &*guides[1 - strand] : nullptr;
        const vector<uint64_t> own_left = kmers_not_in(guides[strand]->before, other ? &other->before : nullptr);
        const vector<uint64_t> own_right = kmers_not_in(guides[strand]->after, other ? &other->after : nullptr);
        vector<uint64_t> other_left, other_right;
        if (other) {
            other_left = kmers_not_in(other->before, &guides[strand]->before);
            other_right = kmers_not_in(other->after, &guides[strand]->after);
        }
        auto bases_of = [&](const string& used) -> const string& {
            const string name = used.substr(0, used.size() - 1);
            for (const ScaffoldContig& contig : contigs) {
                if (contig.name == name) {
                    return contig.bases;
                }
            }
            return used;
        };
        const string& left = bases_of(alleles[strand]->contigs.front());
        const string& right = bases_of(alleles[strand]->contigs.back());
        alleles[strand]->left_agreement = {hits(left, own_left), hits(left, other_left)};
        alleles[strand]->right_agreement = {hits(right, own_right), hits(right, other_right)};
    }
    return alleles;
}

}
