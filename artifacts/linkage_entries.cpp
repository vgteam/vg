#include "linkage_entries.hpp"
#include "linkage_hmm_internal.hpp"
#include "../src/log.hpp"

#include <algorithm>
#include <cstdint>
#include <limits>
#include <ostream>
#include <string>
#include <utility>
#include <vector>

namespace vg {

using namespace std;

size_t EntryTable::Entry::called_genotype() const {
    return genotype_of(ploidy, called_i, called_j);
}

size_t EntryTable::Entry::chosen_genotype() const {
    return genotype_of(ploidy, final_i, final_j);
}

uint32_t EntryTable::contig_id(const string& contig) {
    const auto [contig_at, new_contig] =
        contig_index.try_emplace(contig, (uint32_t)contig_names.size());
    if (new_contig) {
        contig_names.push_back(contig);
    }
    return contig_at->second;
}

void EntryTable::add(Entry e, const CompactSite& cs, const vector<int>& haplotype_traversal,
                     const CrossingSet& crossing) {
    append_site_data(e, cs, haplotype_traversal);
    check_narrow(e, crossing_arena.size(), -1);
    e.crossing_offset = (uint32_t)crossing_arena.size();
    e.crossing_words = (uint32_t)crossing.words().size();
    crossing_arena.insert(crossing_arena.end(), crossing.words().begin(), crossing.words().end());

    const auto at = (uint32_t)entries.size();
    const size_t record_key = e.record_key;
    if (auto last = last_by_key.find(record_key); last == last_by_key.end()) {
        first_by_key[record_key] = at;
    } else {
        // Count a duplicate before the append, while the key's chain still describes the existing
        // entries. See `num_duplicate_live_keys`.
        if (live_index(record_key) != NO_ENTRY) {
            ++duplicate_live_keys;
        }
        entries[last->second].next_same_key = at;
    }
    last_by_key[record_key] = at;
    if (e.level >= by_level.size()) {
        by_level.resize((size_t)e.level + 1);
    }
    by_level[e.level].push_back(at);
    entries.push_back(e);
}

string narrow_field_error(const string& site, size_t offset, int trav, int allele) {
    if (offset > numeric_limits<uint32_t>::max()) {
        return "the linkage model's arena offset " + std::to_string(offset) + " at site " + site
               + " passes its 32-bit limit of " + std::to_string(numeric_limits<uint32_t>::max());
    }
    if (trav > numeric_limits<uint16_t>::max()) {
        return "traversal " + std::to_string(trav) + " at site " + site
               + " passes the linkage model's 16-bit limit of "
               + std::to_string(numeric_limits<uint16_t>::max());
    }
    if (allele > numeric_limits<int16_t>::max()) {
        return "allele " + std::to_string(allele) + " at site " + site
               + " passes the linkage model's 16-bit limit of "
               + std::to_string(numeric_limits<int16_t>::max());
    }
    return "";
}

/// Stop the run at an offset past what an entry's 32-bit field holds, a traversal past what a
/// 16-bit arena holds, or an allele past what a signed 16-bit arena holds.
void EntryTable::check_narrow(const Entry& e, size_t offset, int trav, int allele) const {
    if (offset > numeric_limits<uint32_t>::max() || trav > numeric_limits<uint16_t>::max()
        || allele > numeric_limits<int16_t>::max()) {
        const string site = (e.contig < contig_names.size() ? contig_names[e.contig] : "?") + ":"
                            + std::to_string(e.position);
        logging::error("vg call") << narrow_field_error(site, offset, trav, allele) << endl;
    }
}

void EntryTable::append_site_data(Entry& e, const CompactSite& cs,
                                  const vector<int>& haplotype_traversal) {
    // The offsets stored are the slices' starts.
    check_narrow(e, std::max({gl_arena.size(), hap_arena.size(), trav_arena.size()}),
                 -1, cs.space.empty() ? -1 : (int)cs.space.size() - 1);
    e.gl_offset = (uint32_t)gl_arena.size();
    for (float v : cs.gls) {
        gl_arena.push_back(v);
    }
    e.hap_offset = (uint32_t)hap_arena.size();
    for (size_t h = 0; h < n_haplotypes; ++h) {
        const int trav = h < haplotype_traversal.size() ? haplotype_traversal[h] : -1;
        const int a = trav >= 0 ? cs.compact_of(trav) : -1;
        hap_arena.push_back(a >= 0 ? (int16_t)a : (int16_t)-1);
    }
    e.trav_offset = (uint32_t)trav_arena.size();
    for (int trav : cs.space) {
        check_narrow(e, 0, trav);
        trav_arena.push_back((uint16_t)trav);
    }
    e.num_alleles = (uint16_t)cs.space.size();
}

bool EntryTable::replace_site_data(Entry& e, const CompactSite& cs,
                                   const vector<int>& haplotype_traversal) {
    bool same_space = cs.space.size() == e.num_alleles;
    for (size_t i = 0; same_space && i < cs.space.size(); ++i) {
        same_space = trav_arena[e.trav_offset + i] == (uint16_t)cs.space[i];
    }
    if (same_space) {
        // Overwrite the likelihoods in place. `gl_arena` stores no length, since a reader
        // recomputes it from `num_alleles`, so this needs the shape to be unchanged.
        if (const size_t expect = e.ploidy == 1
                                      ? (size_t)e.num_alleles
                                      : (size_t)e.num_alleles * ((size_t)e.num_alleles + 1) / 2;
            cs.gls.size() != expect) {
            return false;
        }
        std::ranges::copy(cs.gls, gl_arena.begin() + e.gl_offset);
    } else {
        // A slice of another width does not fit in place, so append new slices and leave the old
        // ones unused. Every other entry's offsets stay valid.
        append_site_data(e, cs, haplotype_traversal);
    }
    return true;
}

bool EntryTable::retract(size_t record_key) {
    const uint32_t found = live_index(record_key);
    if (found == NO_ENTRY) {
        return false;
    }
    entries[found].retracted = true;
    return true;
}

uint32_t EntryTable::live_index(size_t record_key) const {
    auto it = first_by_key.find(record_key);
    for (uint32_t i = it == first_by_key.end() ? NO_ENTRY : it->second;
         i != NO_ENTRY; i = entries[i].next_same_key) {
        if (!entries[i].retracted) {
            return i;
        }
    }
    return NO_ENTRY;
}

const vector<uint32_t>& EntryTable::at_level(size_t level) const {
    static const vector<uint32_t> no_entries;
    return level < by_level.size() ? by_level[level] : no_entries;
}

int EntryTable::traversal_at(const Entry& e, size_t compact) const {
    if (compact >= e.num_alleles) {
        return -1;
    }
    const size_t at = e.trav_offset + compact;
    return at < trav_arena.size() ? (int)trav_arena[at] : -1;
}

size_t EntryTable::bytes() const {
    // Every arena, and the key index, which costs two hash nodes per site.
    return entries.size() * sizeof(Entry)
           + gl_arena.size() * sizeof(float)
           + hap_arena.size() * sizeof(int16_t)
           + trav_arena.size() * sizeof(uint16_t)
           + crossing_arena.size() * sizeof(uint64_t)
           + (first_by_key.size() + last_by_key.size())
                 * (sizeof(std::pair<const size_t, uint32_t>) + sizeof(void*));
}

}
