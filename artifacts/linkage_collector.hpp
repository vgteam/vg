#ifndef VG_LINKAGE_COLLECTOR_HPP_INCLUDED
#define VG_LINKAGE_COLLECTOR_HPP_INCLUDED

/** \file linkage_collector.hpp
 *
 * LinkageCollector, which holds an entry for each genotyped site, runs the linkage model over
 * the chains of one level of the nesting tree at a time, and keeps the genotype and phase
 * chosen for each site.
 */

#include <array>
#include <cstdint>
#include <map>
#include <mutex>
#include <string>
#include <unordered_map>
#include <unordered_set>
#include <vector>

#include "linkage_entries.hpp"
#include "linkage_hmm.hpp"
#include "crossing_set.hpp"

namespace vg {

using namespace std;

/**
 * A site's place on the reference, as a contig and an offset along it.
 *
 * The linkage model orders the sites of a contig by position, measures the gaps between them as
 * differences of positions, and names each phase set (FORMAT/PS) by the position of its first
 * site.
 */
struct SiteLocus {
    /// The contig as the VCF names it.
    ///
    /// This is the locus of a PanSN path name, such as `chr20` for `CHM13#0#chr20`, or else the
    /// whole path name.
    string contig;
    /// A 0-based offset along the contig.
    ///
    /// For a site the reference path visits, it is where the first boundary node of the site
    /// starts on that path. It is not the POS of a record, which trimming the alleles can move.
    /// For a site that no reference path visits, it is a stand-in. The stand-in is the reference
    /// start of the parent plus the offset of the site's chain along the parent's allele. The
    /// difference between a stand-in and another position is a distance only within one chain, or
    /// to the parent of the chain.
    size_t position = 0;
};

/**
 * A ledger of compact entries for the genotyped sites, which runs the linkage model over them.
 *
 * An entry holds only what the model needs, so that the whole genome's entries stay small. That
 * is the genotype likelihoods over the site's *compact allele space*, and the allele each panel
 * haplotype carries. The compact allele space is the called pair plus every candidate traversal
 * some panel haplotype carries. Sites are recorded from several threads in no fixed order.
 *
 * Sites are resolved one level at a time. Level 0's sites form the top-level linkage chains, each
 * a run of one ploidy on one contig, sorted by position, since the transitions depend on distance.
 * Each later site belongs to a *group*: the sites of one child chain at one ploidy under one
 * parent, decoded from the parent's chosen state. Resolving chooses each site's genotype and
 * phases it, as a `PhaseCall`.
 */
class LinkageCollector {
public:

    /// Make an empty collector for a panel of `num_haplotypes` haplotypes, whose model decodes
    /// with `params`.
    LinkageCollector(const LinkageModel::Params& params, size_t num_haplotypes)
        : params(params), model(params), entries(num_haplotypes) {}

    /// Return how many panel haplotypes this collector was built for.
    ///
    /// This is the width of every per-haplotype row it hands out or takes in.
    size_t panel_size() const { return entries.panel_size(); }

    /// The quality inputs of the call a site was recorded with.
    ///
    /// `SortedVCFWriter::write_variants` needs them to rewrite the quality fields of a record
    /// whose genotype the model changed.
    struct DirectQuality {
        /// The fraction of the site's reads whose best allele is in the direct call.
        double explained_share = 1.0;
        /// The factor the direct call's GQ multiplied its likelihood gap by
        /// (`ReadLikelihoodSnarlCaller::gq_factor`).
        double gq_factor = 1.0;
        /// The divisor of the direct call's GQN, in nats; 0 where there was none.
        double achievable_gap = 0.0;
    };

    /// The per-site genotyper's verdict: the called pair, its ploidy, and the quality inputs it
    /// was written with.
    ///
    /// Alleles are candidate traversal indices.
    struct DirectCall {
        /// The first called allele.
        int called_i = -1;
        /// The second called allele, or `called_i` again at ploidy 1.
        int called_j = -1;
        /// The number of alleles in the call, 1 or 2.
        size_t ploidy = 2;
        /// The quality inputs of the call.
        DirectQuality quality;
    };

    /// The quality of a site whose genotype the model changed.
    struct MovedQuality {
        /// The posterior of the chosen genotype.
        double posterior = 0.0;
        /// The quality inputs of the call the site was recorded with.
        DirectQuality direct;
    };

    /// Where a site sits in the graph and in the snarl tree.
    ///
    /// Callers fill it with designated initialisers, so each field is named at the call site.
    struct SiteContext {
        /// The ID of the start boundary node of the site (see `PhaseCall::start_node`).
        int64_t start_node = 0;
        /// The ID of the end boundary node of the site.
        int64_t end_node = 0;
        /// The record key of the site's parent, or 0 for none.
        size_t parent_record_key = 0;
        /// The crossing set: the parent's candidate traversals that cross this chain.
        CrossingSet parent_crossing;
        /// The level at which the linkage pass chooses the site's genotype.
        ///
        /// It is the parent's level plus 1 for a chain reached by descent, and 0 for a site the
        /// direct pass calls directly, which includes the children of a snarl it could not
        /// genotype.
        size_t level = 0;
        /// Whether a VCF line exists for this site.
        ///
        /// `vg call` records every site before its line is written, so it passes false and
        /// supplies the answer through `mark_emitted`.
        bool emitted = true;
        /// Whether the site has no reference position, so that the `SiteLocus::position` it is
        /// recorded with is a stand-in. The stand-in is the reference start of the parent plus
        /// the offset of the site's chain along the parent's allele.
        bool unpositioned = false;
        /// The ID of the start node of the chain the site is in, which identifies the chain and
        /// groups its sites.
        size_t chain_key = 0;
        /// The site's frequency exponent, such as `Params::hp_prior` at a run-length site, or
        /// negative for the model's `freq_prior`.
        double freq_prior = -1.0;
    };

    /**
     * Record one genotyped site. Safe to call from several threads.
     *
     * A site that gets no line is still recorded, because its allele pair phases its children.
     * A site with no likelihoods or no first called allele is not recorded, and neither is one
     * whose compact allele space cannot be described.
     *
     * @param genotype_ln_likelihood The likelihood of each genotype of candidate traversals.
     * @param haplotype_traversal One entry per panel haplotype, holding the candidate traversal
     * it carries, or -1 where it does not visit the site.
     */
    void record(const SiteLocus& locus,
                const map<vector<int>, double>& genotype_ln_likelihood,
                const vector<int>& haplotype_traversal, const DirectCall& call,
                size_t record_key, const SiteContext& ctx);

    /// Return the compact allele space `record` builds for one site.
    ///
    /// It holds the called pair plus every traversal some panel haplotype carries, without
    /// duplicates and sorted. Public for the unit tests.
    static vector<int> compact_allele_space(const vector<int>& haplotype_traversal,
                                            int called_trav_i, int called_trav_j);

    /// One site's phasing, which says which strand carries which allele, and which panel
    /// haplotype each strand copies there.
    ///
    /// The pair is ordered, and the order is the phase. The `_first` allele is on the same strand
    /// as every other `_first` allele in the same phase set.
    struct PhaseCall {
        size_t record_key = 0;
        string contig;
        size_t position = 0;
        /// The candidate traversal on strand 0.
        ///
        /// A record's GT is phased from the traversals. A child chain's strand is found from them
        /// too, since the parent's crossing set is indexed by candidate traversal.
        int trav_first = -1;
        /// The candidate traversal on strand 1.
        int trav_second = -1;
        /// The panel haplotype strand 0 copies here, or `LinkageModel::NO_HAPLOTYPE` where none
        /// is named. The mosaic writes it, whether or not it carries the strand's allele.
        size_t hap_first = LinkageModel::NO_HAPLOTYPE;
        /// The panel haplotype strand 1 copies here, or `LinkageModel::NO_HAPLOTYPE` where none
        /// is named. The mosaic writes it, whether or not it carries the strand's allele.
        size_t hap_second = LinkageModel::NO_HAPLOTYPE;
        /// The ploidy, 1 or 2. At 1 there is one strand, and only the `_first` fields mean
        /// anything.
        size_t ploidy = 2;
        /// The site's start boundary node. The mosaic locates sites by their boundary nodes,
        /// since a reference position depends on the reference path.
        int64_t start_node = 0;
        /// The site's end boundary node.
        int64_t end_node = 0;
        /// The phase set. Phase is comparable only within one.
        size_t phase_set = 0;
        /// For a nested site at ploidy 1, which of the parent's two strands carries it, 0 or 1.
        ///
        /// It is -1 otherwise, including for a nested site whose parent could not be found or
        /// whose strand is not determined. The VCF writes it as `a|.` or `.|a`.
        int8_t nested_strand = -1;
        /// Whether nothing ordered the pair, so that the written phase is arbitrary.
        ///
        /// This happens at a heterozygous site where no panel haplotype on either strand carries
        /// either called allele, and the pair is then in sorted order.
        bool order_arbitrary = false;

        /// The site's level (see `SiteContext::level`). The mosaic writer uses it to find where a
        /// strand enters or leaves a nested chain, and to leave nested sites out when
        /// `MosaicParams::keep_nested` is off.
        uint8_t level = 0;
    };

    /// Get the quality of each live site whose genotype the model changed when its level was last
    /// resolved, by record key.
    ///
    /// `SortedVCFWriter::write_variants` rewrites GQ, GQN and FILTER on each such record's
    /// rendered line from these, since the posterior exists only here. `RecordRenderer::anchor_gqn`
    /// uses them for the anchors' gqn column.
    ///
    /// Resolving a site's level adds or removes its key, and retracting the site removes it. So
    /// after the linkage pass runs again, the map describes that run alone.
    const std::unordered_map<size_t, MovedQuality>& moved_quality() const {
        return moved_quality_by_record;
    }

    /// Resolve one level of sites, holding every earlier level fixed.
    ///
    /// A group holds its parent, of the level before, as its one earlier site, but only when
    /// their ploidies match. The parent is clamped. Its emission becomes a point mass at its
    /// chosen genotype and its phase is pinned, so it starts the group from its chosen state and
    /// cannot change. Later levels are left out, since their ploidies are not known until this
    /// level is chosen.
    ///
    /// Each site of this level gets one `PhaseCall`, appended to `phasing_out`. Pass the same
    /// `phasing_out` to every call of one linkage pass, since a nested site's strand is read from
    /// its parent's `PhaseCall`. `last` marks the pass's final level, whose call sorts
    /// `phasing_out` into reference order.
    ///
    /// @return How many sites the model moved off their called genotype.
    size_t resolve_level(size_t level, bool last, vector<PhaseCall>* phasing_out = nullptr);

    /// Mark a site's live entry retracted, so that the model no longer sees it.
    ///
    /// The linkage pass retracts a chain before its level resolves when the parent's chosen
    /// genotype does not cross it, so the sample has no copy of it. It also retracts a chain's
    /// entry just before recording the chain again at a revised ploidy. A chain retracted on an
    /// earlier linkage pass that a later pass finds carried is recorded again. Lookups reach the
    /// first live entry for a key, so after retract and then `record` the new entry is the live
    /// one.
    ///
    /// The entry is marked rather than erased, since other entries hold offsets into the shared
    /// arrays, and everything that walks the entries skips it. Returns false for an unknown key.
    bool retract(size_t record_key);

    /// Replace a live entry's genotype likelihoods and called pair, as re-genotyping does.
    ///
    /// The compact allele space can change, since a new call on an allele no panel haplotype
    /// carries adds one allele. The new likelihoods and alleles are then appended to the arrays
    /// and the entry's offsets moved to them, since each entry's slice has a fixed width.
    ///
    /// Returns false only for a key with no live entry, or a space that cannot be compacted.
    bool rescore(size_t record_key, const map<vector<int>, double>& genotype_ln_likelihood,
                 const vector<int>& haplotype_traversal, int called_trav_i, int called_trav_j);


    /// Get the pair of candidate traversals the linkage model chose for this site, and its ploidy.
    ///
    /// A site the model did not change gives its called pair. Returns false for an unknown or
    /// retracted key.
    bool chosen_traversals(size_t record_key, int* first, int* second, size_t* ploidy) const;

    /// Run `chosen_traversals` for every key in `record_keys` at once, on several threads.
    ///
    /// `out[i]` gets the i-th key's {first, second, ploidy}, and `found[i]` is 1 where
    /// `chosen_traversals` would return true.
    void chosen_traversals_for(const vector<size_t>& record_keys, vector<std::array<int, 3>>& out,
                               vector<char>& found) const;

    /// Mark the live entry for a key, if there is one, as having a VCF line.
    ///
    /// Sites are recorded when they are genotyped, before their lines are written.
    void mark_emitted(size_t record_key);

    /// Return the keys of every record that ended up with a VCF line, from `mark_emitted`.
    std::unordered_set<size_t> emitted_records() const;


    /// What a parent's chosen pair implies about one of its child chains.
    ///
    /// It is computed where it is needed, by `relate_to_parent`, rather than stored.
    struct Relation {
        /// How many copies of the chain the sample carries.
        uint8_t copies = 0;
        /// The parent's chosen traversal that carries the chain when `copies` is 1, -2 when both
        /// carry it, and -1 otherwise.
        int carrying_trav = -1;
        /// Whether the parent's chosen pair could be read.
        bool known = false;
    };

    /// Compute a Relation from the parent's crossing set and chosen traversals.
    ///
    /// The linkage pass uses the copy count to set a child chain's ploidy, and `resolve_level`
    /// uses the carrying traversal to put a ploidy-1 group on one of its parent's strands
    /// (`PhaseCall::nested_strand`). Both call this, so they cannot disagree. `trav_b` is -1 for a
    /// haploid parent.
    static Relation relate_to_parent(const CrossingSet& crossing, int trav_a, int trav_b);


    /// Return whether a live entry exists for this key.
    bool has_entry(size_t record_key) const;

    /// Move the live entry for this key to another position on its contig.
    ///
    /// This is for a site with no reference position, whose place changes with its parent's
    /// chosen genotype. Returns false when the key has no live entry.
    bool set_position(size_t record_key, size_t position);

    /// Return how many live sites belong to one level, for reporting a per-level pass.
    size_t num_sites_at(size_t level) const;

    /// Return the highest level any recorded site belongs to.
    size_t max_level() const;

    /// Return the bytes held by the collector's entries, for reporting.
    size_t bytes() const { return entries.bytes(); }

    /// Return how many entries were recorded, including retracted ones.
    size_t num_sites() const { return entries.size(); }

    /// Return how many times `record()` added an entry under a key that already had a live entry.
    ///
    /// A snarl recorded twice, or two snarls whose names hash alike, would do that. `retract` and
    /// every lookup reach only the first live entry for a key, so the second is decoded but cannot
    /// be replaced.
    size_t num_duplicate_live_keys() const { return entries.num_duplicate_live_keys(); }

    /// Get the parameters of the model the collector runs.
    const LinkageModel::Params& model_params() const { return params; }

    /// Return how many phased strands so far the model explained by a mutation.
    size_t mutated_strands() const { return model.counters().mutated_strands.load(); }

    /// Return how many live entries decode with a site-specific frequency exponent
    /// (`SiteContext::freq_prior`), or only with the given one if it is not negative, for
    /// reporting. Entries store only the exponent, so when `hp_prior` equals `sv_prior` a count
    /// for either is the count for both.
    size_t num_site_prior_entries(double exponent = -1.0) const {
        size_t n = 0;
        for (const Entry& e : entries) {
            if (!e.retracted && e.freq_prior >= 0.0f
                && (exponent < 0.0 || e.freq_prior == (float)exponent)) {
                ++n;
            }
        }
        return n;
    }

private:

    /// The record of one site, as the table stores it.
    using Entry = EntryTable::Entry;

    LinkageModel::Params params;
    /// Decodes the linkage chains and groups.
    LinkageModel model;

    /// Holds every recorded site.
    ///
    /// `record`, `rescore`, `retract`, `mark_emitted`, `set_position`, `has_entry`,
    /// `emitted_records` and the `chosen_traversals` lookups hold `mutex` while they use it, so
    /// they can run on several threads at once. Every other method uses it without the lock, so it
    /// must not run while any other method does.
    EntryTable entries;

    /// The quality of each live site whose genotype the model changed when its level was last
    /// resolved, by record key.
    std::unordered_map<size_t, MovedQuality> moved_quality_by_record;

    /// What the parent's chosen pair implies about a child's chain, by `relate_to_parent`.
    Relation relation_to(const Entry& child, const Entry& parent) const;

    /// Build the compact space and translate the likelihoods into it. `ok` is false where the site
    /// cannot be described: no candidates, or a called traversal that is not in the space.
    CompactSite compact_site(const map<vector<int>, double>& genotype_ln_likelihood,
                             const vector<int>& haplotype_traversal,
                             int called_trav_i, int called_trav_j, size_t ploidy) const;

    //------------------------------------------------------------------------------
    // Resolving a level
    //
    // `resolve_level` cuts a level's sites into decode chains, decodes each chain with the model,
    // and applies the results to the entries and the phasing in chain order.

    /// The phase chosen for a site of an earlier level, by which a later level pins the site when
    /// it holds it, and places the site's ploidy-1 children on its strands.
    struct PinnedPhase {
        /// The panel haplotype each strand copies.
        size_t first;
        size_t second;
        /// The candidate traversal on each strand.
        int trav_first;
        int trav_second;
        size_t ploidy;
        /// For a nested site at ploidy 1, which of the parent's two strands carries it, 0 or 1, or
        /// -1 otherwise.
        int nested_strand;
        /// Whether nothing ordered the pair, so that the written phase is arbitrary.
        bool order_arbitrary;
        size_t phase_set;

        /// Return which of this parent's strands, 0 or 1, carries a nested chain at ploidy 1
        /// that the parent traversal `carrying` crosses, or -1 where no strand can be named.
        int strand_carrying(int carrying) const;
    };

    /// Where a nested ploidy-1 site sits on its parent's strands.
    struct NestedPlacement {
        /// The parent strand that carries the site, 0 or 1, or -1 where none is named.
        int strand = -1;
        /// Whether the parent's pair was in arbitrary order. The strand is then that arbitrary
        /// choice, one level down.
        bool order_arbitrary = false;
        /// Whether the site may name a panel haplotype. Under a haploid parent there is one
        /// strand and the child sits on it. Under a diploid parent, the site names none when no
        /// strand carries it alone.
        bool nameable = true;
    };

    /// A run of sites that the model decodes together: a top-level linkage chain, a nested chain
    /// grouped with its parent, or a site that could not be grouped.
    struct DecodeChain {
        /// Entry indices, in decoding order. A group holding its parent holds it first.
        vector<size_t> sites;
        /// The message over the model's states entering the first site, from the parent's
        /// chosen state, or empty for none.
        vector<double> entering;
        /// The phase set to give the chain's sites, or the largest `size_t` to name it by the
        /// chain's first position.
        size_t phase_set = (size_t)-1;
    };

    /// What decoding one chain gives, before it is applied to the entries.
    struct ChainDecode {
        /// The value of `best` for a site with no posterior.
        static constexpr size_t NO_POSTERIOR = (size_t)-1;

        /// The chain's sites of the level being resolved.
        size_t live_here = 0;
        /// The chain's sites of earlier levels that have a phase to pin them to.
        size_t pinned_here = 0;
        /// The genotype each site ends up with, whether or not linkage moved it. The phasing is
        /// constrained to these.
        vector<size_t> final_genotype;
        /// For each site of this level, the most probable genotype under its posterior, or
        /// `NO_POSTERIOR`.
        vector<size_t> best;
        /// The posterior probability of `best`.
        vector<double> best_posterior;
        /// The haplotypes the path chose, when phasing.
        vector<LinkageModel::Phase> phase;
        /// The allele the path's haplotype carries on each strand, or -1 where it names none.
        vector<int> allele_first;
        vector<int> allele_second;
        size_t phase_set = 0;
    };

    /// Whether entry `a` comes before entry `b` in position, then in record key.
    ///
    /// Sites arrive in whatever order the threads finished, and two records can share a position,
    /// so ordering on position alone would make the output depend on the thread count. The key is
    /// derived from the snarl ID, so it is a property of the site rather than of the run.
    bool before_in_position(size_t a, size_t b) const;

    /// The phase of each parent in `parent_keys`, from `phasing`. A key's last PhaseCall wins.
    static unordered_map<size_t, PinnedPhase> pinned_phases(const unordered_set<size_t>& parent_keys,
                                                            const vector<PhaseCall>& phasing);

    /// Cut the live sites of level 0 into linkage chains: maximal runs of one ploidy on one
    /// contig, in reference order.
    vector<DecodeChain> top_level_chains(const vector<uint32_t>& this_level);

    /// Group the live sites of a nested level by parent, chain, ploidy and carrying traversal,
    /// with each group conditioned on its parent's phase. A site that cannot be grouped becomes
    /// a chain of its own.
    ///
    /// Record each grouped ploidy-1 site in `placements`, and add the grouped sites and groups to
    /// `grouped_sites` and `grouped_groups`.
    vector<DecodeChain> parent_groups(const vector<uint32_t>& this_level,
                                      const unordered_set<size_t>& parent_keys,
                                      const unordered_map<size_t, PinnedPhase>& pinned_phase,
                                      unordered_map<size_t, NestedPlacement>& placements,
                                      size_t& grouped_sites, size_t& grouped_groups);

    /// Build the decode chain for one group of `members` under the entry `parent`, at
    /// `group_ploidy`. Sort `members` into position order.
    DecodeChain parent_group(size_t parent, size_t group_ploidy, vector<size_t>& members,
                             const unordered_map<size_t, PinnedPhase>& pinned_phase,
                             unordered_map<size_t, NestedPlacement>& placements);

    /// Return the message over single haplotypes entering a ploidy-1 group under the entry
    /// `parent`, whose phase is `pin`, or empty for none. Record the members' placements.
    vector<double> haploid_group_message(size_t parent, bool parent_in_group,
                                         const vector<size_t>& members, const PinnedPhase& pin,
                                         unordered_map<size_t, NestedPlacement>& placements);

    /// Build the model's input for the entries `indices`. Clamp sites of levels before `level` to
    /// their chosen genotypes, and pin those with a phase in `pinned_phase`.
    vector<LinkageModel::Site> model_sites(const vector<size_t>& indices, size_t level,
                                           const unordered_map<size_t, PinnedPhase>& pinned_phase)
        const;

    /// Fill the genotype fields of `d` from the posteriors of the sites `indices`.
    void choose_genotypes(const vector<size_t>& indices, size_t level,
                          const vector<vector<double>>& posteriors, ChainDecode& d) const;

    /// Decode one chain at `level`, and also phase it if `phase` is set. Writes nothing, so that
    /// chains can be decoded in parallel.
    ChainDecode decode_chain(const DecodeChain& chain, size_t level,
                             const unordered_map<size_t, PinnedPhase>& pinned_phase,
                             bool phase) const;

    /// Decode every chain at `level`, in parallel, and return the results in chain order.
    vector<ChainDecode> decode_chains(const vector<DecodeChain>& chains, size_t level,
                                      const unordered_map<size_t, PinnedPhase>& pinned_phase,
                                      bool phase) const;

    /// Write the genotypes a decode chose into the entries `indices` of `level`, and update
    /// `moved_quality_by_record`. Return how many sites moved off their called genotype.
    size_t apply_chosen_genotypes(const vector<size_t>& indices, const ChainDecode& d,
                                  size_t level);

    /// Build the PhaseCall of entry `e`, the site at index `t` of a decoded chain.
    PhaseCall phase_call_for(const Entry& e, const ChainDecode& d, size_t t,
                             const unordered_map<size_t, NestedPlacement>& placements) const;

    /// Append the PhaseCall of each site of `level` among the entries `indices` of a decoded
    /// chain to `phasing_out`.
    void append_phase_calls(const vector<size_t>& indices, const ChainDecode& d, size_t level,
                            const unordered_map<size_t, NestedPlacement>& placements,
                            vector<PhaseCall>& phasing_out) const;

    /// Return the record keys of the parents of the live sites among `this_level`.
    unordered_set<size_t> parent_keys_of(const vector<uint32_t>& this_level) const;

    /// Log what resolving `level` counted.
    void report_level(size_t level, size_t grouped_sites, size_t grouped_groups) const;

    /// Serialises the methods that may run on several threads at once. See `entries`.
    mutable std::mutex mutex;
};

}

#endif
