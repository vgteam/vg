#include "unique_kmer_chain.hpp"

#include <algorithm>
#include <cstdint>
#include <iterator>
#include <string>
#include <utility>
#include <vector>

namespace vg::multipass {

using namespace std;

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

vector<uint64_t> distinct_kmers(const string& bases) {
    vector<uint64_t> codes;
    codes.reserve(bases.size());
    for_each_kmer(bases, [&](uint64_t code, uint32_t) { codes.push_back(code); });
    std::sort(codes.begin(), codes.end());
    codes.erase(std::unique(codes.begin(), codes.end()), codes.end());
    return codes;
}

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

size_t hits_of(const vector<uint64_t>& codes, const vector<uint64_t>& kmers) {
    size_t found = 0;
    for (const uint64_t code : codes) {
        found += std::binary_search(kmers.begin(), kmers.end(), code) ? 1 : 0;
    }
    return found;
}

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

bool collapsed(int64_t a, int64_t b) {
    const int64_t most = std::max(a, b);
    return most > int64_t(SCAFFOLD_JUMP) && most > 2 * std::max<int64_t>(1, std::min(a, b));
}

vector<pair<size_t, size_t>> segments(const vector<Anchor>& anchors,
                                      ScaffoldCounters* count) {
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

vector<Anchor> best_run(const vector<Anchor>& anchors, ScaffoldCounters* count) {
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

}
