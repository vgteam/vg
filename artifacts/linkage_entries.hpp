#ifndef VG_LINKAGE_ENTRIES_HPP_INCLUDED
#define VG_LINKAGE_ENTRIES_HPP_INCLUDED

/** \file linkage_entries.hpp
 *
 * The packed store of the sites of the linkage model: one entry for each site, whose arrays lie
 * in arenas the sites share.
 */

#include <algorithm>
#include <cstdint>
#include <string>
#include <unordered_map>
#include <vector>

#include "crossing_set.hpp"
#include "linkage_hmm.hpp"

namespace vg {

using namespace std;

/**
 * A site translated into its compact allele space, with its genotype likelihoods.
 *
 * The compact allele space is the called pair plus every candidate traversal some panel haplotype
 * carries. `LinkageCollector::compact_site` builds one for each site it records or re-scores.
 */
struct CompactSite {
    /// Compact allele -> candidate traversal, sorted by candidate index, so the numbering is a
    /// property of the site rather than of the order the genotypes arrived in.
    vector<int> space;
    /// Genotype likelihoods over the compact space, in `LinkageModel::genotype_index` layout.
    vector<float> gls;
    /// The called pair, compacted. Both are >= 0 whenever `ok`.
    int ci = -1;
    int cj = -1;
    size_t site_ploidy = 0;
    bool ok = false;

    /// Candidate traversal -> compact allele, or -1, by binary search in `space`.
    int compact_of(int trav) const {
        auto it = std::ranges::lower_bound(space, trav);
        return (it == space.end() || *it != trav) ? -1 : (int)(it - space.begin());
    }
};

/**
 * Return the message that stops the run when a site's data does not fit an entry's narrow fields,
 * or an empty string when it fits. An arena offset past 32 bits would point into another site's
 * slices, a traversal past 16 bits would be stored as, and compared equal to, another traversal,
 * and an allele past the signed 16-bit arenas would be stored as another allele, so any of them
 * would give wrong output.
 *
 * @param site The site, as CONTIG:POSITION.
 * @param offset The largest arena offset the site needs.
 * @param trav A traversal of the site, or -1 for none.
 * @param allele A compact allele of the site, or -1 for none.
 */
string narrow_field_error(const string& site, size_t offset, int trav, int allele = -1);

/**
 * The packed store of the linkage collector's site entries, found by record key or by level.
 *
 * Each site is one fixed-size `Entry`. Its variable-length data, which is its likelihoods, the
 * compact allele of each panel haplotype, and the traversal of each compact allele,
 * lives in shared arrays (the arenas), where the entry holds offsets to its slices. Separate
 * vectors per entry would cost more than the entry itself, and the whole genome's entries are held
 * at once.
 *
 * Entries are only appended. A retracted entry stays in place and is skipped by lookups, since
 * other entries hold offsets into the arenas. A slice is never moved or shrunk, so an entry's
 * offsets stay valid. A record key can have several entries. Its *live* entry is the first one,
 * in insertion order, that is not retracted.
 *
 * The table has no lock. Its owner serialises every write against every other access.
 */
class EntryTable {
public:

    /// No entry. Chain terminator for `Entry::next_same_key` and the miss value of `live_index`.
    static constexpr uint32_t NO_ENTRY = (uint32_t)-1;

    /// The compact record of one genotyped site.
    ///
    /// Fields are ordered to pack the record without padding, since the whole genome's entries are
    /// held at once.
    struct Entry {
        uint32_t position = 0;
        /// The site's frequency exponent from its `SiteContext`, or negative for the model's
        /// `freq_prior`. Placed in the padding before `chain_key`, so it does not enlarge the
        /// entry.
        float freq_prior = -1.0f;
        /// The ID of the start node of the site's chain, from its `SiteContext`. It keeps sites of
        /// different chains, which have no transitions between them, apart.
        size_t chain_key = 0;
        /// The contig, as numbered by `contig_id`.
        uint32_t contig = 0;
        uint32_t gl_offset = 0;
        uint32_t hap_offset = 0;
        /// Offset into `trav_arena`, which maps each compact allele to its candidate traversal.
        ///
        /// The model works in the compact allele space rather than in VCF alleles, because
        /// symbolic collapsing can write two traversals as one VCF allele. A parent whose alleles
        /// differ only inside a child chain is homozygous in the VCF but heterozygous here, and
        /// only the second can phase the child.
        uint32_t trav_offset = 0;
        uint16_t num_alleles = 0;
        /// The called pair, in compact alleles.
        uint16_t called_i = 0;
        uint16_t called_j = 0;
        uint8_t ploidy = 2;
        /// The level at which the linkage pass chooses this site's genotype. Where nothing
        /// nests, every entry is 0 and one resolve chooses them all.
        uint8_t level = 0;
        /// Set by `retract`. The entry stays in place and is skipped.
        bool retracted = false;
        /// The chosen pair, in compact alleles, written when the site's level resolves, so that
        /// later levels can clamp it.
        uint16_t final_i = 0;
        uint16_t final_j = 0;
        /// Whether this site wrote a VCF line.
        bool emitted = true;
        /// Whether the site has no reference position, so that `position` is a stand-in. The
        /// difference between a stand-in and another position is a distance only within one
        /// chain, or to the parent of the chain.
        bool unpositioned = false;
        /// For a nested site, the record key of its parent site.
        size_t parent_record_key = 0;
        /// The crossing set (`SiteContext::parent_crossing`), as `crossing_words` words of
        /// `crossing_arena` from `crossing_offset`. An empty set has no words.
        uint32_t crossing_offset = 0;
        uint32_t crossing_words = 0;
        /// The `LinkageCollector::DirectQuality` the site was recorded with, as floats.
        float explained_share = 1.0f;
        float gq_factor = 1.0f;
        float achievable_gap = 0.0f;
        /// The next entry with the same record key, in insertion order, or NO_ENTRY. With
        /// `first_by_key`, it lets a lookup by key follow a short list rather than scan every
        /// entry. It fits in the padding before `record_key`.
        uint32_t next_same_key = NO_ENTRY;
        size_t record_key = 0;
        /// The site's boundary nodes, for the mosaic output.
        int64_t start_node = 0;
        int64_t end_node = 0;

        /// Return the genotype index of the called pair.
        size_t called_genotype() const;
        /// Return the genotype index of the chosen pair.
        size_t chosen_genotype() const;
    };

    /// Make an empty table whose entries each name an allele for `num_haplotypes` panel
    /// haplotypes.
    explicit EntryTable(size_t num_haplotypes) : n_haplotypes(num_haplotypes) {}

    /// Return how many panel haplotypes each entry names an allele for.
    size_t panel_size() const { return n_haplotypes; }

    /// Return the number of a contig, numbering it if it is new.
    uint32_t contig_id(const string& contig);

    /// Return the name of a contig numbered by `contig_id`.
    const string& contig_name(uint32_t contig) const { return contig_names[contig]; }

    /// Return how many contigs have been numbered. They are numbered from 0.
    size_t num_contigs() const { return contig_names.size(); }

    /// Append an entry for a site, with the site's data put in the arenas.
    ///
    /// Fill every field of `e` but the offsets and `num_alleles`, which this sets from `cs` and
    /// `crossing`. `haplotype_traversal` gives the candidate traversal each panel haplotype
    /// carries, or -1. `crossing` is the site's crossing set.
    void add(Entry e, const CompactSite& cs, const vector<int>& haplotype_traversal,
             const CrossingSet& crossing = {});

    /// Replace the likelihoods and panel alleles of an entry with those of `cs`.
    ///
    /// Where the compact space is unchanged, so are the panel alleles, and only the likelihoods are
    /// overwritten, in place. Otherwise append new slices and point the entry at them, since a
    /// slice of another width does not fit. Leave the called pair alone.
    ///
    /// @return False, changing nothing, where the space is unchanged but `cs` has the wrong number
    /// of likelihoods for the entry's ploidy.
    bool replace_site_data(Entry& e, const CompactSite& cs, const vector<int>& haplotype_traversal);

    /// Return the index of the live entry for a key, or NO_ENTRY.
    uint32_t live_index(size_t record_key) const;

    /// Mark the live entry for a key retracted.
    ///
    /// The key's next entry, if there is one, becomes live. Return false for a key with no live
    /// entry.
    bool retract(size_t record_key);

    /// Return how many entries were added, including retracted ones.
    size_t size() const { return entries.size(); }
    bool empty() const { return entries.empty(); }

    Entry& operator[](size_t i) { return entries[i]; }
    const Entry& operator[](size_t i) const { return entries[i]; }

    /// Iterate over every entry, retracted ones included, in the order they were added.
    vector<Entry>::const_iterator begin() const { return entries.begin(); }
    vector<Entry>::const_iterator end() const { return entries.end(); }

    /// Return the indices of the entries of one level, retracted ones included, in the order they
    /// were added.
    const vector<uint32_t>& at_level(size_t level) const;

    /// Return the candidate traversal that compact allele `compact` of an entry stands for, or -1.
    int traversal_at(const Entry& e, size_t compact) const;

    /// Return the crossing set an entry was added with.
    CrossingSet crossing_of(const Entry& e) const {
        return {crossing_arena.data() + e.crossing_offset, e.crossing_words};
    }

    /// Return the log-likelihood of genotype `g` of an entry, in `LinkageModel::genotype_index`
    /// layout.
    float likelihood_at(const Entry& e, size_t g) const { return gl_arena[e.gl_offset + g]; }

    /// Return the compact allele panel haplotype `h` carries at an entry, or -1 for none.
    int16_t haplotype_allele(const Entry& e, size_t h) const { return hap_arena[e.hap_offset + h]; }

    /// Return how many times `add` appended an entry under a key that already had a live entry.
    ///
    /// The second entry is not live, so it cannot be looked up or retracted, but it is still
    /// walked.
    size_t num_duplicate_live_keys() const { return duplicate_live_keys; }

    /// Return the bytes held by the entries, the arenas and the key index, for reporting.
    size_t bytes() const;

private:

    /// Append a site's likelihoods, panel alleles and traversals to the arenas, and point
    /// the entry's offsets and allele count at them.
    void append_site_data(Entry& e, const CompactSite& cs, const vector<int>& haplotype_traversal);
    /// Stop the run where `offset`, `trav` or `allele` does not fit an entry's narrow fields (see
    /// `narrow_field_error`).
    void check_narrow(const Entry& e, size_t offset, int trav, int allele = -1) const;

    size_t n_haplotypes;

    vector<Entry> entries;
    /// Entry indices by level, in the order the entries were appended, so that one level's
    /// entries can be visited without a scan.
    vector<vector<uint32_t>> by_level;
    /// Per entry, its genotype log-likelihoods over its compact allele space, in
    /// `LinkageModel::genotype_index` layout at its ploidy.
    vector<float> gl_arena;
    /// Per entry, the compact allele each panel haplotype carries, or -1 for none.
    vector<int16_t> hap_arena;
    /// Per compact allele, the candidate traversal index it stands for.
    vector<uint16_t> trav_arena;
    /// Per entry, the words of its crossing set (`Entry::crossing_offset`).
    vector<uint64_t> crossing_arena;
    /// Contig names, by contig number.
    vector<string> contig_names;
    /// Reverse of `contig_names`, so that numbering a contig does not scan it. A gRef cover can
    /// give a run thousands of contigs.
    unordered_map<string, uint32_t> contig_index;
    /// Record key -> the first entry carrying it, so a lookup is a hash probe and a walk of that
    /// key's chain.
    std::unordered_map<size_t, uint32_t> first_by_key;
    /// Record key -> the last entry carrying it, which makes appending O(1) rather than a walk.
    std::unordered_map<size_t, uint32_t> last_by_key;
    /// How many times `add` appended an entry under a key that already had a live entry.
    size_t duplicate_live_keys = 0;
};

}

#endif
