#include <algorithm>
#include <array>
#include <limits>
#include <map>
#include <numeric>
#include <set>
#include <unordered_set>
#include <optional>
#include <stdexcept>

#include "block_records.hpp"
#include "../src/gref.hpp"
#include "../src/path.hpp"
#include "../src/utility.hpp"

namespace vg::multipass {

// The names of the AtomizeRefusal reasons, in order. The initializer sets the size, so that the
// check below fails when a name is missing as well as when one is extra.
static constexpr auto g_atomize_refuse_name = std::to_array<const char*>({
    "the genotyper returned no genotype: ploidy 0, or no read the matrix could place",
    "no reference traversal",
    "the snarl does not resolve",
    "the reference projection is empty",
    "the alignment's reference-to-alt step map has the wrong length",
    "no difference blocks: every called haplotype takes the reference route here",
    "an indel needs an anchor base and the snarl has none to its left",
    "the visit left of the anchor has no sequence",
    "every block spelled the reference's own bases: a route difference with no sequence difference",
    "one block, saying what the site record already says",
    "-L merged the called alleles, which blocks would spell apart again",
    "one block that two strands' routes spell differently within one site allele, so the site cannot give it a genotype",
    "one block, where a chain crossed more than once may leave its record short of what the site record says",
    "a called allele puts bases of its own on a boundary node of the site, which no block spells",
});
/// A description of each `FlatRefusal`, in the order of the enum.
static constexpr auto g_flat_refuse_name = std::to_array<const char*>({
    "no genotype is written",
    "the site has no phase",
    "the strands of the phase do not carry the written genotype",
    "the resolved reference is not the site's reference allele",
    "the aligner reached its limit",
    "a gap at the first base of the site has no reference base before it",
    "a strand cannot be spelled along the run",
});
static_assert(g_flat_refuse_name.size() == (size_t)FlatRefusal::Count,
              "g_flat_refuse_name must have one entry per FlatRefusal value");

static_assert(g_atomize_refuse_name.size() == (size_t)AtomizeRefusal::Count,
              "each AtomizeRefusal must have a name in g_atomize_refuse_name, "
              "and each name must have a reason");

namespace {

/// Return whether `step` is the symbol of the chain with boundary nodes `chain_start` and
/// `chain_end`.
bool is_chain_step(const SymbolicStep& step, nid_t chain_start, nid_t chain_end) {
    return step.is_chain() && step.id == chain_start && step.end_id == chain_end;
}

/// Return whether step `j` of an ALT projection lies inside one of `blocks`.
bool in_a_block(const vector<DiffBlock>& blocks, size_t j) {
    return std::ranges::any_of(blocks, [&](const DiffBlock& b) {
        return (size_t)b.alt_begin <= j && j < (size_t)b.alt_end;
    });
}

/// Return whether a projection crosses one chain more than once.
bool crosses_a_chain_twice(const SymbolicAllele& sym) {
    set<pair<nid_t, nid_t>> chains;
    for (const SymbolicStep& step : sym) {
        if (step.is_chain() && !chains.insert(make_pair(step.id, step.end_id)).second) {
            return true;
        }
    }
    return false;
}

/// Return the index of the handle of walk `t` at which step boundary `step` of its projection
/// falls.
///
/// `ranges` gives the range of handles that each step of the projection covers. The ranges cover
/// the walk in order, so boundary k falls at the first handle of step k, and the boundary after
/// the last step falls at the end of the walk.
int visit_of_step(const vector<pair<int, int>>& ranges, size_t step, const Traversal& t) {
    return step < ranges.size() ? ranges[step].first : (int)t.size();
}

/// One slot of the genotype of a site, aligned to the reference traversal by symbolic projection.
struct StrandAlignment {
    /// The traversal the slot carries, or an allele marker.
    int trav = -1;
    /// The projection of the traversal.
    SymbolicAllele sym;
    /// For each step of `sym`, the range of handles of the traversal it covers.
    vector<pair<int, int>> ranges;
    /// The difference blocks between the reference projection and `sym`, in reference order.
    vector<DiffBlock> blocks;
};

/// What the reference and each slot of the genotype spell over one cluster of difference blocks.
struct ClusterSpelling {
    /// The first visit of the reference traversal in the cluster.
    int vb = 0;
    /// The visit of the reference traversal after the cluster.
    int ve = 0;
    /// The sequence of the reference over the cluster.
    string ref_str;
    /// For each slot, the visits that spell its allele over the cluster.
    vector<Traversal> slot_span;
    /// For each slot, the sequence of its allele over the cluster.
    vector<string> slot_str;
    /// For each slot, whether it holds an allele marker, which spells nothing.
    vector<bool> slot_marker;
    /// For each slot, the start nodes of the child chains inside its own difference blocks, which
    /// its allele spells by its own route.
    vector<vector<nid_t>> slot_chains;
    /// Whether the alleles keep their common first and last bases, as those of a parent do, so
    /// that its route still places the fragment's bases in its ALT.
    bool keep_ends = false;
};

/**
 * The slots of the genotype of a site, each aligned to the reference traversal by symbolic
 * projection.
 *
 * Block records are cut from this alignment. Its positions are boundaries between the steps of
 * the reference projection, which `visit_of_step` turns into visits of the reference traversal.
 */
class SiteAlignment {
public:
    /// Align each slot of `genotype` to the reference traversal `called_traversals[ref_trav_idx]`.
    ///
    /// If the alignment cannot be made, `refusal()` says why. An allele of a slot is spelled by
    /// its step sequences in `sequences`, where it has them. With `own_steps`, a step whose bases
    /// differ from its node's differs from the reference, though the reference visits the node.
    ///
    /// @throws std::out_of_range if an entry of `genotype` is neither an allele marker nor the
    /// number of a traversal in `called_traversals`.
    SiteAlignment(const PathPositionHandleGraph& graph, const SiteChildren& children,
                  const vector<Traversal>& called_traversals, const vector<int>& genotype,
                  int ref_trav_idx, const AlleleSequences* sequences, bool own_steps)
        : graph(graph), called_traversals(called_traversals), ref_trav_idx(ref_trav_idx),
          sequences(sequences), ref_trav(called_traversals[ref_trav_idx]) {
        sref = symbolic_allele(graph, ref_trav, children, &ref_ranges);
        if (sref.empty() || ref_ranges.size() != sref.size()) {
            failure = AtomizeRefusal::EmptyReferenceProjection;
            return;
        }
        // The reference traversal is consecutive steps of the reference path, so the running sum
        // of node lengths is the offset of each visit from the first base of the site.
        ref_visit_off.assign(ref_trav.size() + 1, 0);
        for (size_t v = 0; v < ref_trav.size(); ++v) {
            ref_visit_off[v + 1] = ref_visit_off[v] + graph.get_length(ref_trav[v]);
        }
        slots.resize(genotype.size());
        for (size_t s = 0; s < genotype.size(); ++s) {
            slots[s].trav = genotype[s];
            if (genotype[s] >= 0 && (size_t)genotype[s] >= called_traversals.size()) {
                throw std::out_of_range("genotype entry " + std::to_string(genotype[s])
                                        + " names no called traversal");
            }
            // A marker has nothing to align, and the reference matches itself everywhere.
            if (genotype[s] < 0 || genotype[s] == ref_trav_idx) {
                continue;
            }
            slots[s].sym = symbolic_allele(graph, called_traversals[genotype[s]], children,
                                           &slots[s].ranges);
            // A changed step is compared as node 0, which no walk visits.
            SymbolicAllele compared = slots[s].sym;
            const StepSequences* own = own_sequences(sequences, (size_t)genotype[s]);
            for (size_t k = 0; own_steps && own != nullptr && k < compared.size(); ++k) {
                for (int v = slots[s].ranges[k].first; v < slots[s].ranges[k].second; ++v) {
                    if (own->at(v) != graph.get_sequence(called_traversals[genotype[s]][v])) {
                        compared[k].id = 0;
                    }
                }
            }
            vector<int> alt_before_ref;
            slots[s].blocks = symbolic_diff(sref, compared, &alt_before_ref);
            if (alt_before_ref.size() != sref.size() + 1) {
                failure = AtomizeRefusal::StepMapLength;
                return;
            }
        }
    }

    /// The slots are in the order of the genotype, not of the strands of the site's phase.
    static constexpr bool slots_are_strands = false;

    /// Get why the alignment could not be made, if it could not.
    optional<AtomizeRefusal> refusal() const { return failure; }

    /// Get the number of slots of the genotype.
    size_t slot_count() const { return slots.size(); }

    /// Get the traversal slot `s` carries, or its allele marker.
    int traversal_of(size_t s) const { return slots[s].trav; }

    /// Get the offset of visit `v` of the reference traversal from the first base of the site.
    size_t ref_offset(int v) const { return ref_visit_off[v]; }

    /// A cluster of difference blocks, as a range of reference steps, and the slots that spell
    /// their own alleles over it. The other slots spell the reference there.
    struct Cluster {
        int rb = 0;
        int re = 0;
        /// Whether each slot spells its own allele; empty where every slot does.
        vector<bool> own;
    };

    /**
     * Return the clusters of the difference blocks of all slots, as ranges of reference steps.
     *
     * Blocks whose ranges overlap or touch go in one cluster, so that a deletion on one strand
     * next to an insertion on the other is one record. As two records, their alleles would
     * disagree about the same reference span. The clusters are in reference order.
     *
     * A cluster that holds a child chain which a slot with blocks in it matches is cut per slot
     * instead, into the slot's own blocks, joined where they touch, since the chain's own records
     * report that slot's route through it. Slots with the same range share a cluster.
     */
    vector<Cluster> difference_clusters() const {
        vector<Cluster> clusters;
        for (const auto& [rb, re] : joined_blocks()) {
            if (!holds_matched_chain(rb, re)) {
                clusters.push_back(Cluster{rb, re, {}});
                continue;
            }
            vector<Cluster> parts;
            for (size_t s = 0; s < slots.size(); ++s) {
                for (const auto& [b, e] : joined_blocks(s, rb, re)) {
                    auto part = std::ranges::find_if(parts, [&](const Cluster& c) { return c.rb == b && c.re == e; });
                    if (part == parts.end()) {
                        part = parts.insert(parts.end(), Cluster{b, e, vector<bool>(slots.size(), false)});
                    }
                    part->own[s] = true;
                }
            }
            std::ranges::sort(parts, {}, [](const Cluster& c) { return pair(c.rb, c.re); });
            clusters.insert(clusters.end(), parts.begin(), parts.end());
        }
        return clusters;
    }

    /// Return whether reference steps [rb, re) hold a child chain that a slot with a block among
    /// them matches outside its blocks and spells otherwise than the reference, so that the
    /// chain's own records change that slot there.
    bool holds_matched_chain(int rb, int re) const {
        return std::ranges::any_of(slots, [&](const StrandAlignment& slot) {
            auto blocked = [&](int a, int b) {
                return std::ranges::any_of(slot.blocks, [&](const DiffBlock& d) { return d.ref_begin <= a && b <= d.ref_end; });
            };
            for (int j = rb; j < re && std::ranges::any_of(slot.blocks, [&](const DiffBlock& d) { return rb <= d.ref_begin && d.ref_end <= re; }); ++j) {
                const auto k = std::ranges::find_if(slot.sym, [&](const SymbolicStep& step) {
                    return sref[j].is_chain() && is_chain_step(step, sref[j].id, sref[j].end_id);
                }) - slot.sym.begin();
                if ((size_t)k < slot.sym.size() && !blocked(j, j + 1)
                    && spell(called_traversals[slot.trav], slot.ranges[k].first, slot.ranges[k].second, own_sequences(sequences, slot.trav))
                           != spell(ref_trav, ref_ranges[j].first, ref_ranges[j].second)) {
                    return true;
                }
            }
            return false;
        });
    }

    /**
     * Return the ranges of reference steps of the difference blocks of slot `s`, or of every slot
     * if `s` is not given, that lie in steps [rb, re], joined where they overlap or touch, in
     * reference order.
     */
    vector<pair<int, int>> joined_blocks(optional<size_t> s = std::nullopt, int rb = 0,
                                         int re = std::numeric_limits<int>::max()) const {
        vector<pair<int, int>> ivs;
        for (size_t k = 0; k < slots.size(); ++k) {
            for (const DiffBlock& b : slots[k].blocks) {
                if ((!s || *s == k) && rb <= b.ref_begin && b.ref_end <= re) {
                    ivs.emplace_back(b.ref_begin, b.ref_end);
                }
            }
        }
        if (ivs.empty()) {
            return ivs;
        }
        std::ranges::sort(ivs);
        vector<pair<int, int>> clusters;
        clusters.push_back(ivs[0]);
        for (size_t k = 1; k < ivs.size(); ++k) {
            if (ivs[k].first <= clusters.back().second) {
                clusters.back().second = std::max(clusters.back().second, ivs[k].second);
            } else {
                clusters.push_back(ivs[k]);
            }
        }
        return clusters;
    }

    /**
     * Return what the reference and each slot spell over the cluster from reference step `rb` to
     * reference step `re`.
     *
     * A slot spells its own visits inside its difference blocks, and the visits of the reference
     * over the steps it matches. A matched chain step is only the same chain, which the slot may
     * cross by another route, and that route is for the record of the chain to report.
     */
    ClusterSpelling spell_cluster(const Cluster& cluster) const {
        const auto rb = (size_t)cluster.rb;
        const auto re = (size_t)cluster.re;
        ClusterSpelling spelling;
        spelling.vb = ref_visit(rb);
        spelling.ve = ref_visit(re);
        spelling.ref_str = spell(ref_trav, spelling.vb, spelling.ve);
        spelling.slot_span.resize(slots.size());
        spelling.slot_str.resize(slots.size());
        spelling.slot_marker.assign(slots.size(), false);
        spelling.slot_chains.resize(slots.size());
        for (size_t s = 0; s < slots.size(); ++s) {
            if (slots[s].trav < 0) {
                spelling.slot_marker[s] = true;
                continue;
            }
            Traversal& span = spelling.slot_span[s];
            if (slots[s].trav == ref_trav_idx || (!cluster.own.empty() && !cluster.own[s])) {
                append_visits(span, ref_trav, spelling.vb, spelling.ve);
                spelling.slot_str[s] = spelling.ref_str;
                continue;
            }
            spelling.slot_str[s] = spell_slot_over(s, rb, re, span, spelling.slot_chains[s]);
        }
        return spelling;
    }

    /// Return the sequence of visits [vb, ve) of the reference traversal.
    string spell_reference(int vb, int ve) const { return spell(ref_trav, vb, ve); }

    /// Return visits [vb, ve) of the reference traversal.
    Traversal reference_visits(int vb, int ve) const {
        Traversal ref_span;
        for (int v = vb; v < ve && v < (int)ref_trav.size(); ++v) {
            ref_span.push_back(ref_trav[v]);
        }
        return ref_span;
    }

    /// Return whether the reference, or the allele of a slot, crosses one chain more than once.
    bool crosses_a_chain_twice() const {
        if (multipass::crosses_a_chain_twice(sref)) {
            return true;
        }
        return std::ranges::any_of(slots, [&](const StrandAlignment& slot) {
            return slot.trav >= 0 && slot.trav != ref_trav_idx
                   && multipass::crosses_a_chain_twice(slot.sym);
        });
    }

    /**
     * Return whether the site record spells the allele of some slot differently from one block.
     *
     * The site record spells the site allele of each slot in full. A block spells the visits of
     * the reference over the steps the slot matches, including any child chain there, whose own
     * record reports the route of the slot through it. So the site record says more exactly where
     * the route of some slot through a matched chain spells other bases. `trav_to_allele` gives
     * the site allele of each traversal.
     */
    bool site_says_more(const map<int, int>& trav_to_allele) const {
        bool says_more = false;
        for (size_t s = 0; s < slots.size(); ++s) {
            if (slots[s].trav < 0 || slots[s].trav == ref_trav_idx) {
                continue;
            }
            const Traversal& t = called_traversals[slots[s].trav];
            const StepSequences* own = own_sequences(sequences, slots[s].trav);
            string as_blocks;
            size_t next = 0;
            for (const DiffBlock& b : slots[s].blocks) {
                as_blocks += spell(ref_trav, ref_visit(next), ref_visit((size_t)b.ref_begin));
                as_blocks += spell(t, slot_visit(s, (size_t)b.alt_begin),
                                   slot_visit(s, (size_t)b.alt_end), own);
                next = (size_t)b.ref_end;
            }
            as_blocks += spell(ref_trav, ref_visit(next), (int)ref_trav.size());
            // A route that differs from the reference only inside child chains has the reference
            // as its site allele.
            auto allele = trav_to_allele.find(slots[s].trav);
            const string site_allele =
                allele != trav_to_allele.end() && allele->second == 0
                    ? spell(ref_trav, ref_visit(0), (int)ref_trav.size())
                    : spell(t, slot_visit(s, 0), (int)t.size(), own);
            says_more = says_more || as_blocks != site_allele;
        }
        return says_more;
    }

private:
    /// Return the visit of the reference traversal at reference step boundary `step`.
    int ref_visit(size_t step) const { return visit_of_step(ref_ranges, step, ref_trav); }

    /// Return the visit of the traversal of slot `s` at boundary `step` of its projection.
    int slot_visit(size_t s, size_t step) const {
        return visit_of_step(slots[s].ranges, step, called_traversals[slots[s].trav]);
    }

    /// Return the sequence of visits [vb, ve) of walk `t`, spelled by `own` where it is given.
    string spell(const Traversal& t, int vb, int ve, const StepSequences* own = nullptr) const {
        string s;
        // Start at 0 even if `vb` is negative, so that we never read t[-1].
        for (int v = std::max(vb, 0); v < ve && v < (int)t.size(); ++v) {
            s += own != nullptr ? own->at(v) : graph.get_sequence(t[v]);
        }
        return s;
    }

    /// Append visits [from, to) of walk `t` to `span`, and what they spell to `spelled`.
    void append_visits(Traversal& span, const Traversal& t, int from, int to,
                       string* spelled = nullptr, const StepSequences* own = nullptr) const {
        for (int v = std::max(from, 0); v < to && v < (int)t.size(); ++v) {
            span.push_back(t[v]);
            if (spelled != nullptr) {
                *spelled += own != nullptr ? own->at(v) : graph.get_sequence(t[v]);
            }
        }
    }

    /// Append to `span` the visits that spell the ALT of slot `s` over the cluster of reference
    /// steps [rb, re], and return what they spell.
    string spell_slot_over(size_t s, size_t rb, size_t re, Traversal& span, vector<nid_t>& chains) const {
        const Traversal& t = called_traversals[slots[s].trav];
        const StepSequences* own = own_sequences(sequences, slots[s].trav);
        string spelled;
        // Every block that overlaps or touches the cluster lies inside it, since the clusters are
        // the unions of all blocks, so `next` walks the reference steps of the cluster in order.
        size_t next = rb;
        for (const DiffBlock& b : slots[s].blocks) {
            if ((size_t)b.ref_begin <= re && rb <= (size_t)b.ref_end) {
                append_visits(span, ref_trav, ref_visit(next), ref_visit((size_t)b.ref_begin),
                              &spelled);
                append_visits(span, t, slot_visit(s, (size_t)b.alt_begin),
                              slot_visit(s, (size_t)b.alt_end), &spelled, own);
                for (int k = b.alt_begin; k < b.alt_end; ++k) {
                    if (slots[s].sym[k].is_chain()) {
                        chains.push_back(slots[s].sym[k].id);
                    }
                }
                next = (size_t)b.ref_end;
            }
        }
        append_visits(span, ref_trav, ref_visit(next), ref_visit(re), &spelled);
        return spelled;
    }

    const PathPositionHandleGraph& graph;
    /// The traversals the genotype numbers.
    const vector<Traversal>& called_traversals;
    /// The number of the reference traversal.
    int ref_trav_idx;
    /// The step sequences of the alleles that have them, or null.
    const AlleleSequences* sequences;
    /// The reference traversal.
    const Traversal& ref_trav;
    /// The projection of the reference traversal.
    SymbolicAllele sref;
    /// For each step of `sref`, the range of visits of the reference traversal it covers.
    vector<pair<int, int>> ref_ranges;
    /// For each visit boundary of the reference traversal, its offset from the first base of the
    /// site.
    vector<size_t> ref_visit_off;
    /// The alignment of each slot of the genotype.
    vector<StrandAlignment> slots;
    /// Why the alignment could not be made, if it could not.
    optional<AtomizeRefusal> failure;
};

/**
 * The strands of a run of sites, each aligned base by base to the run's reference, as one site
 * of the run writes them.
 *
 * Flat records are cut from this alignment, as block records are cut from a `SiteAlignment`. Its
 * positions are offsets in the run's reference, and a slot is a strand of the phase. No walk
 * spells what it cuts, so its visits are empty.
 */
class FlatAlignment {
public:
    /// Make the alignment of `flat`, which must outlive it.
    explicit FlatAlignment(const FlatSite& flat) : flat(flat), run(*flat.run) {}

    /// The slots are the strands of the phase, in order.
    static constexpr bool slots_are_strands = true;

    /// Get the number of strands.
    size_t slot_count() const { return run.strands.size(); }

    /// Get the traversal of the site that strand `s` carries.
    int traversal_of(size_t s) const { return flat.travs[s]; }

    /// Get the offset of reference offset `v` from the first base of the site.
    size_t ref_offset(int v) const { return (size_t)v - flat.origin; }

    /// Return the records the site writes.
    vector<FlatCut> difference_clusters() const {
        vector<FlatCut> cuts;
        for (const size_t cut : flat.cuts) {
            cuts.push_back(run.cuts[cut]);
        }
        return cuts;
    }

    /// Return what the reference and each strand spell for the record `cut`: its difference on
    /// the strands that have it, and the reference on the others.
    ClusterSpelling spell_cluster(const FlatCut& cut) const {
        const FlatDifference& difference = cut.difference;
        ClusterSpelling spelling;
        spelling.vb = cut.begin();
        spelling.ve = (int)difference.ref_end;
        spelling.ref_str = spell_reference(spelling.vb, spelling.ve);
        spelling.slot_span.resize(run.strands.size());
        spelling.slot_marker.assign(run.strands.size(), false);
        for (size_t s = 0; s < run.strands.size(); ++s) {
            const optional<FlatDifference>& own = cut.on_strand[s];
            spelling.slot_str.push_back(
                own ? spell_reference(spelling.vb, (int)own->ref_begin) + own->alt
                    : (cut.star[s] ? "*" : spelling.ref_str));
            // A strand not on the fragment a run is cut against has no allele there.
            spelling.slot_marker[s] = s < run.absent.size() && run.absent[s];
            spelling.keep_ends = spelling.keep_ends || (own && !own->route.empty());
        }
        return spelling;
    }

    /// Return the reference bases at offsets [vb, ve).
    string spell_reference(int vb, int ve) const {
        return run.reference.substr((size_t)vb, (size_t)(ve - vb));
    }

    /// Return no visits, since no walk spells the reference between two offsets.
    Traversal reference_visits(int, int) const { return Traversal(); }

private:
    const FlatSite& flat;
    const FlatRun& run;
};

/// Return whether the alleles of a cluster need an anchor base, which VCF requires of an indel,
/// since it has no empty allele.
bool needs_anchor_base(const ClusterSpelling& spelling) {
    bool needs_anchor = spelling.ref_str.empty();
    for (size_t s = 0; s < spelling.slot_str.size(); ++s) {
        if (!spelling.slot_marker[s] && spelling.slot_str[s].empty()) {
            needs_anchor = true;
        }
    }
    return needs_anchor;
}

/// The alleles of a block record, numbered as VCF numbers them, and its genotype.
struct BlockAlleles {
    /// The sequence of each allele, the reference first.
    vector<string> alleles;
    /// For each allele, the site allele it takes its evidence from: the one the same strand
    /// carries at the site.
    vector<int> site_of_block;
    /// For each slot of the genotype, its allele, or MISSING_ALLELE_MARKER.
    vector<int> block_gt;

    /// Return whether no two alleles stand for one site allele.
    bool one_to_one() const {
        return set<int>(site_of_block.begin(), site_of_block.end()).size() == site_of_block.size();
    }
};

/// Number the alleles of a block record, giving slots that spell the same sequence one allele,
/// as the site record does.
///
/// Two strands that take different routes to the same sequence are then homozygous.
/// `trav_to_allele` gives the site allele of each traversal. `alignment` is a `SiteAlignment` or
/// a `FlatAlignment`.
template<typename Alignment>
BlockAlleles number_block_alleles(const ClusterSpelling& spelling, const Alignment& alignment,
                                  const map<int, int>& trav_to_allele) {
    BlockAlleles block;
    map<string, int> allele_to_gt;
    allele_to_gt[spelling.ref_str] = 0;
    block.alleles.push_back(spelling.ref_str);
    block.site_of_block.push_back(0);
    block.block_gt.assign(alignment.slot_count(), MISSING_ALLELE_MARKER);
    for (size_t s = 0; s < alignment.slot_count(); ++s) {
        if (spelling.slot_marker[s] || spelling.slot_str[s] == "*") {
            continue;
        }
        if (auto found = allele_to_gt.find(spelling.slot_str[s]); found != allele_to_gt.end()) {
            block.block_gt[s] = found->second;
            continue;
        }
        auto a = (int)block.alleles.size();
        allele_to_gt[spelling.slot_str[s]] = a;
        block.alleles.push_back(spelling.slot_str[s]);
        auto sa = trav_to_allele.find(alignment.traversal_of(s));
        block.site_of_block.push_back(sa != trav_to_allele.end() ? sa->second : 0);
        block.block_gt[s] = a;
    }
    // A strand that another record changes here is "*", the last allele.
    for (size_t s = 0; s < alignment.slot_count(); ++s) {
        if (!spelling.slot_marker[s] && spelling.slot_str[s] == "*") {
            if (block.alleles.back() != "*") {
                auto sa = trav_to_allele.find(alignment.traversal_of(s));
                block.alleles.emplace_back("*");
                block.site_of_block.push_back(sa != trav_to_allele.end() ? sa->second : 0);
            }
            block.block_gt[s] = (int)block.alleles.size() - 1;
        }
    }
    return block;
}

/// Return the first GT entry of `sample_name` in `site`, or null if it has none.
const string* site_gt_text(const vcflib::Variant& site, const string& sample_name) {
    auto site_gt = site.samples.find(sample_name);
    if (site_gt == site.samples.end()) {
        return nullptr;
    }
    auto gt_field = site_gt->second.find("GT");
    if (gt_field == site_gt->second.end() || gt_field->second.empty()) {
        return nullptr;
    }
    return &gt_field->second[0];
}

/// Match the slots of a diploid block to the phased site GT "left|right".
///
/// `s0` and `s1` are the site alleles the strands of slots 0 and 1 carry, or -1. Return false if
/// the slots are in the order of the GT, true if they are swapped, or nothing if they do not match
/// it.
optional<bool> slots_swapped(const string& left, const string& right, int s0, int s1) {
    int a = -1;
    int b = -1;
    try {
        a = std::stoi(left);
        b = std::stoi(right);
    } catch (const std::logic_error&) {
        // std::stoi throws std::invalid_argument or std::out_of_range.
        a = -1;
    }
    if (a < 0 || s0 < 0 || s1 < 0) {
        return std::nullopt;
    }
    if (s0 == a && s1 == b) {
        return false;
    }
    if (s0 == b && s1 == a) {
        return true;
    }
    return std::nullopt;
}

/// How the phase of a site GT carries over to a block record.
struct BlockPhase {
    /// Whether the block GT is phased, so that PS still applies.
    bool keep_phase_set = false;
    /// For a nested ploidy-1 block, which side of "a|." its allele sits on, or -1.
    int nested_strand = -1;
    /// For a diploid block, whether its two slots are in the reverse order of the site GT.
    bool swapped = false;
};

/// Work out how the phase of the site GT `site_gt` carries over to a block with genotype
/// `block_gt`, as `phase_block_genotype` describes.
BlockPhase carry_site_phase(const string* site_gt, const vector<int>& block_gt,
                            const vector<int>& slot_site_allele) {
    BlockPhase phase;
    if (site_gt == nullptr || site_gt->find('/') != string::npos) {
        return phase;
    }
    const bool one_allele = block_gt.size() == 1 && block_gt[0] >= 0;
    const size_t bar = site_gt->find('|');
    if (bar == string::npos) {
        phase.keep_phase_set = one_allele;
        return phase;
    }
    const string left = site_gt->substr(0, bar);
    const string right = site_gt->substr(bar + 1);
    if (one_allele && (left == "." || right == ".")) {
        phase.keep_phase_set = true;
        phase.nested_strand = left == "." ? 1 : 0;
    } else if (block_gt.size() == 2 && block_gt[0] >= 0 && block_gt[1] >= 0) {
        const optional<bool> swapped =
            slots_swapped(left, right, slot_site_allele[0], slot_site_allele[1]);
        phase.keep_phase_set = swapped.has_value();
        phase.swapped = swapped.value_or(false);
    }
    return phase;
}

/// The GT of a block record, and whether the record keeps the phase set of the site.
struct BlockGenotype {
    /// The GT text.
    string gt;
    /// Whether the GT is phased, so that PS still applies.
    bool keep_phase_set = false;
};

/**
 * Return the GT of a block record, keeping the phase of the site GT `site_gt` where it can.
 *
 * The site GT is in site alleles, and the slots of the block are in genotyper order, so each
 * slot is matched to the site allele its strand carries, which `slot_site_allele` gives. Three
 * forms of site GT carry a phase set:
 *
 *   - "a|b", a phased diploid pair, whose order carries over by slot.
 *   - "a|." or ".|a", a nested chain at ploidy 1, on one strand of its parent. A block of it is
 *     part of the same allele on the same strand, so the strand carries over.
 *   - "a", a haploid locus (chrY, or chrX outside the pseudoautosomal regions), with no order,
 *     whose PS still labels its phase set.
 *
 * A GT with "/" is unphased.
 */
BlockGenotype phase_block_genotype(const string* site_gt, const vector<int>& block_gt,
                                   const vector<int>& slot_site_allele) {
    const BlockPhase phase = carry_site_phase(site_gt, block_gt, slot_site_allele);
    BlockGenotype result;
    result.keep_phase_set = phase.keep_phase_set;
    if (phase.nested_strand >= 0) {
        result.gt = nested_strand_genotype(block_gt[0], phase.nested_strand);
        return result;
    }
    for (size_t s = 0; s < block_gt.size(); ++s) {
        // With the slots swapped, the two entries of a diploid GT are written in reverse.
        const size_t slot = phase.swapped ? block_gt.size() - 1 - s : s;
        const int value = block_gt[slot];
        result.gt += value == MISSING_ALLELE_MARKER ? string(".") : std::to_string(value);
        if (s + 1 != block_gt.size()) {
            result.gt += result.keep_phase_set ? '|' : '/';
        }
    }
    return result;
}

/// Return the GT of a block record whose slots are the strands of the site's phase, in order.
///
/// The GT is phased, and the record keeps the phase set of the site, unless the site GT
/// `site_gt` is missing or unphased.
BlockGenotype strand_block_genotype(const string* site_gt, const vector<int>& block_gt) {
    BlockGenotype result;
    result.keep_phase_set = site_gt != nullptr && site_gt->find('/') == string::npos;
    for (size_t s = 0; s < block_gt.size(); ++s) {
        result.gt += block_gt[s] == MISSING_ALLELE_MARKER ? string(".")
                                                          : std::to_string(block_gt[s]);
        if (s + 1 != block_gt.size()) {
            result.gt += result.keep_phase_set ? '|' : '/';
        }
    }
    return result;
}

/// Return the GL of a block record, taken from the GL of the site, or nothing if an entry it
/// needs is missing.
///
/// `site_allele_count` is the number of alleles of the site, and `gl_layout` the order of both
/// GLs. Only a haploid or diploid genotype has a GL.
optional<vector<string>> block_likelihoods(const vector<string>& site_gl, size_t site_allele_count,
                                           const BlockAlleles& block, GLLayout gl_layout) {
    const size_t k = block.alleles.size();
    vector<string> gl;
    if (block.block_gt.size() == 1) {
        gl.resize(k);
        for (size_t a = 0; a < k; ++a) {
            auto si = (size_t)block.site_of_block[a];
            if (si >= site_gl.size()) {
                return std::nullopt;
            }
            gl[a] = site_gl[si];
        }
        return gl;
    }
    if (block.block_gt.size() != 2) {
        return std::nullopt;
    }
    gl.resize(k * (k + 1) / 2);
    for (size_t j = 0; j < k; ++j) {
        for (size_t i = 0; i <= j; ++i) {
            auto si = (size_t)block.site_of_block[i];
            auto sj = (size_t)block.site_of_block[j];
            size_t src = gl_genotype_index(std::min(si, sj), std::max(si, sj), site_allele_count,
                                           gl_layout);
            size_t dst = gl_genotype_index(i, j, k, gl_layout);
            if (src >= site_gl.size() || dst >= gl.size()) {
                return std::nullopt;
            }
            gl[dst] = site_gl[src];
        }
    }
    return gl;
}

/// Copy AD and GL from the site onto a block record, through the site allele of each block
/// allele.
///
/// Every block of a site so reports the same evidence. INFO/SB lets a consumer count it once.
void copy_site_evidence(vcflib::Variant& b_var, const vcflib::Variant& site,
                        const string& sample_name, const BlockAlleles& block,
                        GLLayout gl_layout) {
    auto& fmt = b_var.samples[sample_name];
    auto site_fmt = site.samples.find(sample_name);
    if (site_fmt == site.samples.end()) {
        return;
    }
    if (auto site_ad = site_fmt->second.find("AD"); site_ad != site_fmt->second.end()) {
        vector<string> ad;
        for (size_t a = 0; a < block.alleles.size(); ++a) {
            auto si = (size_t)block.site_of_block[a];
            ad.push_back(si < site_ad->second.size() ? site_ad->second[si] : "0");
        }
        fmt["AD"] = ad;
    }
    auto site_gl = site_fmt->second.find("GL");
    if (site_gl == site_fmt->second.end()
        || std::ranges::any_of(block.block_gt, [](int a) { return a < 0; })) {
        return;
    }
    optional<vector<string>> gl =
        block_likelihoods(site_gl->second, site.alleles.size(), block, gl_layout);
    if (gl) {
        fmt["GL"] = *gl;
    } else {
        fmt.erase("GL");
        std::erase(b_var.format, "GL");
    }
}

/**
 * A cutter that cuts the record of a site into block records, one for each cluster of difference
 * blocks that some strand spells differently from the reference.
 *
 * The clusters come from `Alignment`: a `SiteAlignment`, which aligns the called alleles to the
 * reference by their symbolic projections, or a `FlatAlignment`, which aligns the strands to the
 * resolved reference base by base.
 *
 * Each block record copies every field of the site record that it does not redefine.
 */
template<typename Alignment>
class BlockCutter {
public:
    /// Make a cutter for the site record `record`, aligned as `alignment`.
    ///
    /// The block records are for `sample_name`, with nodes named by `translation` if it is not
    /// null. `gl_layout` is the order of GL in the site record.
    BlockCutter(const PathPositionHandleGraph& graph, const Alignment& alignment,
                const SiteRecord& record, const string& sample_name,
                const NodeTranslation* translation, GLLayout gl_layout)
        : graph(graph), alignment(alignment), record(record), sample_name(sample_name),
          translation(translation), gl_layout(gl_layout) {}

    /// Cut each of `clusters`, from `difference_clusters()` of the alignment, into a block record,
    /// and add it to `built`. Return why not, if a cluster cannot be cut.
    ///
    /// A cluster every strand spells as the reference gets no record. For each record, add to
    /// `one_to_one` whether no two of its alleles stand for one site allele, and to `spelled` the
    /// child chains it spells by a strand's own route, each with that strand's GT field.
    template<typename Clusters>
    optional<AtomizeRefusal> cut(const Clusters& clusters, vector<vcflib::Variant>& built,
                                 vector<bool>& one_to_one,
                                 vector<vector<pair<nid_t, int>>>& spelled) const {
        for (const auto& cluster : clusters) {
            ClusterSpelling spelling = alignment.spell_cluster(cluster);
            int64_t pos = record.unflattened_position + (int64_t)alignment.ref_offset(spelling.vb);
            if (needs_anchor_base(spelling)) {
                if (optional<AtomizeRefusal> refused = add_anchor_base(spelling)) {
                    return refused;
                }
                pos -= 1;
            }
            BlockAlleles block = number_block_alleles(spelling, alignment, record.trav_to_allele);
            if (block.alleles.size() < 2) {
                continue;
            }
            built.push_back(block_record(spelling, block, pos, built.size()));
            one_to_one.push_back(block.one_to_one());
            spelled.emplace_back();
            const vector<int> fields = gt_alleles(built.back().samples[sample_name]["GT"].front());
            for (int f = 0; f < (int)fields.size() && !spelling.slot_chains.empty(); ++f) {
                const auto s = std::ranges::find(block.block_gt, fields[f]) - block.block_gt.begin();
                for (size_t k = 0; fields[f] > 0 && k < spelling.slot_chains[s].size(); ++k) {
                    spelled.back().emplace_back(spelling.slot_chains[s][k], f);
                }
            }
        }
        return std::nullopt;
    }

private:
    /// Put the reference base before the cluster at the start of the reference and of each
    /// allele of `spelling`. Return why not, if there is no such base.
    optional<AtomizeRefusal> add_anchor_base(ClusterSpelling& spelling) const {
        if (spelling.vb <= 0) {
            // This also keeps us from reading the visit before the first, which a cluster at
            // the first visit has when the start node appears twice in the reference traversal.
            return AtomizeRefusal::NoAnchorBase;
        }
        string left = alignment.spell_reference(spelling.vb - 1, spelling.vb);
        if (left.empty()) {
            return AtomizeRefusal::AnchorWithoutSequence;
        }
        string base(1, left.back());
        spelling.ref_str = base + spelling.ref_str;
        for (size_t s = 0; s < spelling.slot_str.size(); ++s) {
            if (!spelling.slot_marker[s] && spelling.slot_str[s] != "*") {
                spelling.slot_str[s] = base + spelling.slot_str[s];
            }
        }
        return std::nullopt;
    }

    /// Build block record number `index` of the site, at `pos`, and trim its alleles.
    vcflib::Variant block_record(const ClusterSpelling& spelling, const BlockAlleles& block,
                                 int64_t pos, size_t index) const {
        // Inherit INFO, FORMAT and every field of the site record.
        vcflib::Variant b_var = record.variant;
        b_var.position = pos;
        b_var.ref = block.alleles[0];
        b_var.alt.assign(block.alleles.begin() + 1, block.alleles.end());
        b_var.alleles = block.alleles;
        b_var.info["AT"].clear();
        b_var.info["AT"].resize(block.alleles.size());
        // The second field, the number of records, is known once every cluster is cut.
        b_var.info["SB"] = {std::to_string(index), ""};

        add_block_paths(b_var, spelling, block);

        vector<int> slot_site_allele(block.block_gt.size());
        for (size_t s = 0; s < block.block_gt.size(); ++s) {
            auto found = record.trav_to_allele.find(alignment.traversal_of(s));
            slot_site_allele[s] = found != record.trav_to_allele.end() ? found->second : -1;
        }
        const string* site_gt = site_gt_text(record.variant, sample_name);
        const BlockGenotype genotype =
            Alignment::slots_are_strands
                ? strand_block_genotype(site_gt, block.block_gt)
                : phase_block_genotype(site_gt, block.block_gt, slot_site_allele);
        b_var.samples[sample_name]["GT"] = {genotype.gt};
        if (!genotype.keep_phase_set) {
            // PS labels a phase block, so it means nothing on an unphased genotype.
            b_var.samples[sample_name].erase("PS");
            std::erase(b_var.format, "PS");
        }

        copy_site_evidence(b_var, record.variant, sample_name, block, gl_layout);

        b_var.updateAlleleIndexes();
        if (!spelling.keep_ends) {
            vg::flatten_common_allele_ends(b_var, true, 0);
            vg::flatten_common_allele_ends(b_var, false, 0);
        }
        return b_var;
    }

    /// Write AT for each allele of a block record, as the visits that spell it over the cluster.
    void add_block_paths(vcflib::Variant& b_var, const ClusterSpelling& spelling,
                         const BlockAlleles& block) const {
        add_allele_path_to_info(b_var, 0,
                                visits_of(graph, alignment.reference_visits(spelling.vb, spelling.ve)),
                                false, translation);
        for (size_t a = 1; a < block.alleles.size(); ++a) {
            // Spell the allele by the first slot that carries it.
            Traversal span;
            for (size_t s = 0; s < block.block_gt.size(); ++s) {
                if (!spelling.slot_marker[s] && block.block_gt[s] == (int)a) {
                    span = spelling.slot_span[s];
                    break;
                }
            }
            add_allele_path_to_info(b_var, (int)a, visits_of(graph, span), false, translation);
        }
    }

    const PathPositionHandleGraph& graph;
    /// The alignment the clusters are cut from.
    const Alignment& alignment;
    /// The finished site record.
    const SiteRecord& record;
    /// The sample the records are written for.
    const string& sample_name;
    /// Names for node IDs, or null to write the IDs.
    const NodeTranslation* translation;
    /// The order of GL in the site record.
    GLLayout gl_layout;
};

/// Return why a site that cuts into one block record keeps its site record instead, if it does.
///
/// `one_to_one` says whether no two alleles of the block stand for one site allele.
optional<AtomizeRefusal> single_block_refusal(const SiteAlignment& alignment,
                                              const SiteRecord& record, bool one_to_one) {
    if (!alignment.site_says_more(record.trav_to_allele)) {
        return AtomizeRefusal::SameAsSiteRecord;
    }
    // A chain is genotyped from the first crossing of it by each allele, so where the reference
    // or a strand crosses a chain more than once, the record of the chain need not report the
    // crossing the block leaves to it.
    if (alignment.crosses_a_chain_twice()) {
        return AtomizeRefusal::ChainCrossedTwice;
    }
    // The block takes its genotype, likelihoods and phase from the site, through the site allele
    // each of its alleles stands for, so it cannot be written where two of its alleles stand for
    // one. Two routes can spell one site allele and still differ here, where a difference outside
    // a child chain is cancelled by one inside it.
    if (!one_to_one) {
        return AtomizeRefusal::StrandsDisagree;
    }
    return std::nullopt;
}

}

void BlockRecordWriter::count_flat_run(const FlatRun& run, size_t sites) const {
    ++(run.cuts.empty() ? flat_counters.reference_runs : flat_counters.runs);
    flat_counters.sites += sites;
    flat_counters.long_runs += (size_t)(sites > 1);
}

/// Print the reasons of `refused` that occurred, with their counts, and end the line.
static void report_flat_reasons(
    const std::array<std::atomic<size_t>, (size_t)FlatRefusal::Count>& refused) {
    bool first = true;
    for (size_t i = 0; i < refused.size(); ++i) {
        if (const size_t n = refused[i].load(); n > 0) {
            cerr << (first ? ": " : "; ") << n << " " << g_flat_refuse_name[i];
            first = false;
        }
    }
    cerr << endl;
}

void BlockRecordWriter::report_flat() const {
    size_t refused = 0;
    for (const std::atomic<size_t>& reason : flat_counters.refuse) {
        refused += reason.load();
    }
    size_t runs_refused = 0;
    for (const std::atomic<size_t>& reason : flat_counters.run_refuse) {
        runs_refused += reason.load();
    }
    if (flat_counters.runs.load() + flat_counters.reference_runs.load() + refused == 0) {
        return;
    }
    cerr << "[vg call] flatten: " << flat_counters.runs.load()
         << " runs of top-level sites written as flat records, " << flat_counters.lines.load()
         << " lines; " << flat_counters.reference_runs.load()
         << " runs whose strands spell the reference, with no line; " << flat_counters.sites.load()
         << " sites in the runs, " << flat_counters.long_runs.load()
         << " runs of two or more sites; " << flat_counters.withheld.load()
         << " nested sites and " << flat_counters.withheld_between.load()
         << " edit sites between the sites of a run left without a line because the flat records"
         << " spell them" << endl;
    cerr << "[vg call] flatten: " << runs_refused
         << " runs of two or more sites written site by site";
    report_flat_reasons(flat_counters.run_refuse);
    cerr << "[vg call] flatten: " << refused << " sites written as without --flatten-records,"
         << " with the sites nested in them";
    report_flat_reasons(flat_counters.refuse);
    if (flat_check) {
        cerr << "[vg call] flatten check: " << flat_counters.checked.load()
             << " runs whose flat records were put into the reference, "
             << flat_counters.check_failed.load()
             << " FAILED to spell their strands" << endl;
    }
    if (has_route_fragments()) {
        cerr << "[vg call] flatten routes: " << flat_counters.route_stretches.load()
             << " stretches of strands on selected gRef fragments of " << RouteFragments::MIN_BASES
             << " bases or more in a difference of their strand; " << flat_counters.route_nested.load()
             << " records whose strand differs from the fragment in one; " << flat_counters.route_parents.load()
             << " parent records, " << flat_counters.route_merged.load()
             << " of them made of several records; " << flat_counters.route_lines.load()
             << " records on fragments; " << flat_counters.route_refused.load() << " runs left without parents" << endl;
    }
}

void BlockRecordWriter::report() const {
    report_flat();
    // Report whenever block emission ran, even if it refused nothing.
    if (counters.sites.load() == 0) {
        return;
    }

    // The first number should be zero when every site is a snarl the manager knows, since a
    // reversed one resolves through its reversed bounds. A chain called as a site is a
    // constructed snarl the manager does not know.
    cerr << "[vg call] atomize: " << counters.site_unresolvable.load()
         << " sites where projection is inert because the snarl does not resolve, "
         << counters.site_reversed.load()
         << " resolved as the reversal flip_snarl produces" << endl;

    if (counters.child_inlined.load() > 0) {
        cerr << "[vg call] atomize: " << counters.child_inlined.load()
             << " child chains left without a line because a block ALT already spells them" << endl;
    }
    report_refusals();
    if (counters.split_sites.load() > 0) {
        cerr << "[vg call] atomize: " << counters.split_sites.load()
             << " sites written as their difference blocks rather than their site record, "
             << counters.split_lines.load()
             << " lines" << endl;
    }
}

void BlockRecordWriter::report_refusals() const {
    size_t total = 0;
    for (const std::atomic<size_t>& refused : counters.refuse) {
        total += refused.load();
    }
    if (total == 0) {
        return;
    }
    cerr << "[vg call] atomize: " << total << " sites declined block emission, so the site"
         << " record stands:";
    // List only the reasons that occurred.
    bool first = true;
    for (size_t i = 0; i < counters.refuse.size(); ++i) {
        size_t n = counters.refuse[i].load();
        if (n > 0) {
            cerr << (first ? " " : "; ") << n << " " << g_atomize_refuse_name[i];
            first = false;
        }
    }
    cerr << endl;
}

BlockRecordWriter::ChainInlineContext BlockRecordWriter::chain_inline_context(
    const HandleGraph& graph, const SiteChildren& children, const vector<Traversal>& travs,
    const vector<int>& genotype, int ref_trav_idx) const {
    ChainInlineContext ctx;
    // With one record per snarl, no chain is inside a block.
    if (!enabled || !nested) {
        return ctx;
    }
    if (ref_trav_idx < 0 || (size_t)ref_trav_idx >= travs.size() || genotype.empty()) {
        return ctx;
    }
    // A snarl whose projection has no symbols would answer that no child is reported.
    if (!children.known) {
        return ctx;
    }
    // A strand that carries the reference allele matches every reference step, including the
    // chain.
    if (std::ranges::find(genotype, ref_trav_idx) != genotype.end()) {
        return ctx;
    }

    ctx.sref = symbolic_allele(graph, travs[ref_trav_idx], children);

    for (int allele : genotype) {
        if (allele < 0 || (size_t)allele >= travs.size()) {
            continue;
        }
        ChainInlineContext::Alt alt;
        alt.salt = symbolic_allele(graph, travs[allele], children);
        alt.blocks = symbolic_diff(ctx.sref, alt.salt);
        ctx.alts.push_back(std::move(alt));
    }
    ctx.usable = true;
    return ctx;
}

bool BlockRecordWriter::chain_reported_inline(const HandleGraph& graph,
                                              const ChainInlineContext& ctx,
                                              const ChildChain& chain) const {
    if (!ctx.usable) {
        return false;
    }
    const nid_t chain_start = graph.get_id(chain.start);
    const nid_t chain_end = graph.get_id(chain.end);

    // A chain the reference does not cross is for the caller to handle.
    if (std::ranges::none_of(ctx.sref, [&](const SymbolicStep& step) {
            return is_chain_step(step, chain_start, chain_end);
        })) {
        return false;
    }

    bool any_crossing = false;
    for (const ChainInlineContext::Alt& alt : ctx.alts) {
        // Look for the crossings of the chain in the projection of this strand itself. A strand
        // that deletes the chain has none, so no block can report a copy of it, even when the
        // step of the reference for the chain lies inside a block.
        for (size_t j = 0; j < alt.salt.size(); ++j) {
            if (!is_chain_step(alt.salt[j], chain_start, chain_end)) {
                continue;
            }
            any_crossing = true;
            if (!in_a_block(alt.blocks, j)) {
                // The strand matches the reference here, so the record of the chain reports it.
                return false;
            }
        }
    }

    if (!any_crossing) {
        // No called strand crosses the chain, so no block ALT spells it.
        return false;
    }

    // Every crossing by every called strand lies inside a difference block, whose ALT spells the
    // route through the chain.
    ++counters.child_inlined;
    return true;
}

void BlockRecordWriter::count_site(const SiteChildren& children, const vector<Traversal>& travs,
                                   int ref_trav_idx) const {
    if (!nested || ref_trav_idx < 0 || (size_t)ref_trav_idx >= travs.size()) {
        return;
    }
    ++counters.sites;
    if (!children.known) {
        // The projection would be a bare node list here.
        ++counters.site_unresolvable;
        return;
    }
    if (children.reversed) {
        // Count it here, once per record, rather than where the projection is made, which can
        // happen many times per record.
        ++counters.site_reversed;
    }
}

int BlockRecordWriter::refuse(AtomizeRefusal reason) const {
    ++counters.refuse[(size_t)reason];
    return -1;
}

int BlockRecordWriter::write(const PathPositionHandleGraph& graph, const SiteChildren& children,
                             const vector<Traversal>& called_traversals,
                             const vector<int>& genotype, int ref_trav_idx,
                             const string& sample_name, const NodeTranslation* translation,
                             const SiteRecord& record, GLLayout gl_layout, bool genotype_snarls,
                             const function<bool(vcflib::Variant&, size_t)>& add_line,
                             const AlleleSequences* sequences, bool own_steps,
                             vector<pair<nid_t, int>>* spelled) const {
    // Block emission being off is not a refusal, so it is not counted.
    if (!enabled || !nested || genotype_snarls) {
        return -1;
    }
    if (genotype.empty()) {
        return refuse(AtomizeRefusal::NoGenotype);
    }
    if (record.alleles_merged) {
        return refuse(AtomizeRefusal::AllelesMerged);
    }
    if (ref_trav_idx < 0 || (size_t)ref_trav_idx >= called_traversals.size()) {
        return refuse(AtomizeRefusal::NoReferenceTraversal);
    }
    if (!children.known) {
        // The projection would see no child chains here.
        return refuse(AtomizeRefusal::Unresolvable);
    }

    const SiteAlignment alignment(graph, children, called_traversals, genotype, ref_trav_idx,
                                  sequences, own_steps);
    if (optional<AtomizeRefusal> refused = alignment.refusal()) {
        return refuse(*refused);
    }
    const vector<SiteAlignment::Cluster> clusters = alignment.difference_clusters();
    if (clusters.empty()) {
        return refuse(AtomizeRefusal::NoDifferenceBlocks);
    }
    // Every allele visits the two boundary nodes of the site, so no block covers them, and a
    // block takes them from the reference. An allele whose step sequences put other bases
    // there, as a sequence allele does (see `add_sequence_allele`), is spelled only by the site
    // record.
    for (const int allele : genotype) {
        const StepSequences* own = allele >= 0 ? own_sequences(sequences, (size_t)allele) : nullptr;
        if (own == nullptr || own->empty()) {
            continue;
        }
        const Traversal& walk = called_traversals[allele];
        if (own->front() != graph.get_sequence(walk.front())
            || own->back() != graph.get_sequence(walk.back())) {
            return refuse(AtomizeRefusal::BoundChanged);
        }
    }

    // Build every record before writing any, so that the decision to split is made on the
    // finished set.
    vector<vcflib::Variant> built;
    vector<bool> built_one_to_one;
    vector<vector<pair<nid_t, int>>> built_spelled;
    const BlockCutter cutter(graph, alignment, record, sample_name, translation, gl_layout);
    if (optional<AtomizeRefusal> refused = cutter.cut(clusters, built, built_one_to_one, built_spelled)) {
        return refuse(*refused);
    }
    if (built.empty()) {
        return refuse(AtomizeRefusal::ReferenceBasesOnly);
    }
    if (built.size() == 1) {
        if (optional<AtomizeRefusal> refused = single_block_refusal(alignment, record,
                                                                     built_one_to_one[0])) {
            return refuse(*refused);
        }
    }

    int added = 0;
    size_t block_index = 0;
    for (vcflib::Variant& b_var : built) {
        // Count only the records the site writes, not the clusters every strand spells as the
        // reference.
        b_var.info["SB"][1] = std::to_string(built.size());
        // VCF allows an ID on one record only, so each block record takes the ID of the site
        // with its index appended. The name of a snarl has no '_', so the ID of the site can be
        // read back from it (see block_site_name).
        b_var.id += "_" + b_var.info["SB"][0];
        if (add_line(b_var, block_index)) {
            ++added;
            if (spelled != nullptr) {
                spelled->insert(spelled->end(), built_spelled[block_index].begin(), built_spelled[block_index].end());
            }
        }
        ++block_index;
    }
    ++counters.split_sites;
    counters.split_lines += (size_t)added;
    return added;
}

/// Return the differences of a strand `sequence` from `reference` under the alignment `runs`:
/// each longest run of columns that are not matches.
static vector<FlatDifference> differences_of(const string& sequence,
                                             const vector<AlignmentRun>& runs) {
    vector<FlatDifference> differences;
    // The numbers of bases of the reference and of the strand before the run.
    size_t i = 0;
    size_t j = 0;
    bool in_difference = false;
    for (const AlignmentRun& run : runs) {
        if (run.op == AlignmentOp::Match) {
            i += run.length;
            j += run.length;
            in_difference = false;
            continue;
        }
        if (!in_difference) {
            differences.push_back(FlatDifference{i, i, string()});
            in_difference = true;
        }
        if (run.op != AlignmentOp::Insertion) {
            i += run.length;
            differences.back().ref_end = i;
        }
        if (run.op != AlignmentOp::Deletion) {
            differences.back().alt += sequence.substr(j, run.length);
            j += run.length;
        }
    }
    return differences;
}

Traversal SpelledWalk::steps_spelling(size_t begin, size_t end) const {
    const auto first = std::ranges::lower_bound(starts, begin);
    const auto last = std::ranges::lower_bound(starts, end);
    if (steps.empty() || first == starts.end() || *first != begin || last == starts.end()
        || *last != end || last <= first) {
        return Traversal();
    }
    return Traversal(steps.begin() + (first - starts.begin()), steps.begin() + (last - starts.begin()));
}

void FlatRun::cut_differences() {
    cuts.clear();
    // Each difference, in the order of its reference bases, then of its bases and then of its
    // route.
    map<tuple<size_t, size_t, string, vector<size_t>>, vector<pair<size_t, const FlatDifference*>>> strands_of;
    for (size_t s = 0; s < strands.size(); ++s) {
        for (const FlatDifference& difference : strands[s].differences) {
            vector<size_t> route;
            for (const RoutePiece& piece : difference.route) {
                route.insert(route.end(), {piece.fragment, piece.begin, piece.end, piece.alt_offset});
            }
            strands_of[{difference.ref_begin, difference.ref_end, difference.alt, route}].emplace_back(s, &difference);
        }
    }
    vector<FlatCut> each;
    for (const auto& [key, on] : strands_of) {
        each.push_back(FlatCut{*on.front().second, vector<optional<FlatDifference>>(strands.size()),
                               vector<bool>(strands.size(), false)});
        for (const auto& [s, difference] : on) {
            each.back().on_strand[s] = *difference;
        }
    }
    // A gap starts at the base before it, so it comes before a difference at its first base.
    std::ranges::stable_sort(each, {}, &FlatCut::begin);
    // Differences that cover the same bases are one record, where the first of them is.
    map<pair<int, size_t>, size_t> record_at;
    for (FlatCut& cut : each) {
        const auto [at, added] =
            record_at.try_emplace({cut.begin(), cut.difference.ref_end}, cuts.size());
        if (added) {
            cuts.push_back(std::move(cut));
            continue;
        }
        for (size_t s = 0; s < strands.size(); ++s) {
            if (cut.on_strand[s]) {
                cuts[at->second].on_strand[s] = cut.on_strand[s];
            }
        }
    }
    // The records of each strand cover bases that follow one another, so the one that ends
    // first after a record's first base is the only one that can cover its bases.
    for (size_t s = 0; s < strands.size(); ++s) {
        vector<size_t> mine;
        for (size_t c = 0; c < cuts.size(); ++c) {
            if (cuts[c].on_strand[s]) {
                mine.push_back(c);
            }
        }
        for (FlatCut& cut : cuts) {
            auto other = std::ranges::upper_bound(mine, (size_t)cut.begin(), {}, [&](size_t c) {
                return cuts[c].difference.ref_end;
            });
            cut.star[s] = !cut.on_strand[s] && other != mine.end()
                          && cuts[*other].begin() < (int)cut.difference.ref_end;
        }
    }
}

vector<pair<size_t, size_t>> flat_guide(const SpelledWalk& walk, const vector<GuideSite>& sites) {
    vector<pair<size_t, size_t>> corners;
    size_t j = 0;
    auto step_on = [&](const handle_t& node) {
        while (j < walk.steps.size() && walk.steps[j] != node) {
            ++j;
        }
        return j;
    };
    for (const GuideSite& site : sites) {
        const size_t first = step_on(site.start);
        j = std::min(first + 1, walk.steps.size());
        const size_t last = step_on(site.end);
        if (last == walk.steps.size()) {
            break;
        }
        corners.emplace_back(site.first, walk.starts[first + 1]);
        corners.emplace_back(site.last, walk.starts[last]);
    }
    return corners;
}

vector<AlignmentRun> BlockRecordWriter::align_anchored(const string& reference,
                                                       const string& sequence,
                                                       const vector<FlatAnchor>& anchors) const {
    vector<AlignmentRun> runs;
    auto add = [&](AlignmentOp op, size_t length) {
        if (length > 0 && !runs.empty() && runs.back().op == op) {
            runs.back().length += length;
        } else if (length > 0) {
            runs.push_back(AlignmentRun{op, length});
        }
    };
    // Where the bases of the reference and of the strand not yet aligned start.
    size_t from = 0;
    size_t strand_from = 0;
    auto align_to = [&](size_t to, size_t strand_to) {
        const string first = reference.substr(from, to - from);
        const string second = sequence.substr(strand_from, strand_to - strand_from);
        const optional<StringAlignment> aligned =
            first.empty() || second.empty() ? std::nullopt : align_global(first, second, flat_aligner);
        for (const AlignmentRun& run : aligned ? aligned->runs : vector<AlignmentRun>{
                 {AlignmentOp::Deletion, first.size()}, {AlignmentOp::Insertion, second.size()}}) {
            add(run.op, run.length);
        }
        from = to;
        strand_from = strand_to;
    };
    for (const FlatAnchor& anchor : anchors) {
        align_to(anchor.reference, anchor.strand);
        add(AlignmentOp::Match, anchor.length);
        from += anchor.length;
        strand_from += anchor.length;
    }
    align_to(reference.size(), sequence.size());
    return runs;
}

shared_ptr<FlatRun> BlockRecordWriter::align_flat(
    string reference, vector<string> strands, FlatRefusal& refused,
    const vector<vector<pair<size_t, size_t>>>& guides,
    const function<vector<FlatAnchor>(size_t, const string&, const string&)>& anchors) const {
    auto run = std::make_shared<FlatRun>();
    run->reference = std::move(reference);
    // Align a strand with `params`, inside the region its guide gives where it has one.
    auto align = [&](size_t s, const string& sequence, const StringAlignerParams& params) {
        return s < guides.size()
                   ? align_guided(run->reference, sequence, guides[s], FLAT_GUIDE_MARGIN, params)
                   : align_global(run->reference, sequence, params);
    };
    for (size_t s = 0; s < strands.size(); ++s) {
        FlatStrand strand{std::move(strands[s]), {}};
        if (!run->strands.empty() && run->strands.front().sequence == strand.sequence) {
            strand.differences = run->strands.front().differences;
        } else if (strand.sequence != run->reference) {
            optional<StringAlignment> aligned = align(s, strand.sequence, flat_aligner);
            if (!aligned && flat_wide_cells > flat_aligner.max_cells) {
                StringAlignerParams wide = flat_aligner;
                wide.max_cells = flat_wide_cells;
                std::scoped_lock lock(flat_wide_lock);
                aligned = align(s, strand.sequence, wide);
            }
            if (!aligned && anchors) {
                aligned = StringAlignment{
                    0, align_anchored(run->reference, strand.sequence,
                                      anchors(s, run->reference, strand.sequence))};
            }
            if (!aligned) {
                refused = FlatRefusal::AlignerLimit;
                return nullptr;
            }
            left_align_gaps(run->reference, strand.sequence, aligned->runs, true);
            strand.differences = differences_of(strand.sequence, aligned->runs);
            // A gap and the gap beside it can put back the bases they take away, where the
            // alignment is not of least cost (see `align_anchored`). That changes nothing.
            std::erase_if(strand.differences, [&](const FlatDifference& difference) {
                return run->reference.compare(difference.ref_begin,
                                              difference.ref_end - difference.ref_begin,
                                              difference.alt) == 0;
            });
            if (!strand.differences.empty() && strand.differences.front().needs_anchor()
                && strand.differences.front().ref_begin == 0) {
                refused = FlatRefusal::NoAnchorBase;
                return nullptr;
            }
        }
        run->strands.push_back(std::move(strand));
    }
    run->cut_differences();
    return run;
}

namespace {

/// A stretch of a strand's walk that follows a fragment: from its step `walk_first` to its step
/// `walk_last`, on the fragment's steps `first` to `last`, spelling the strand's bases
/// [begin, end).
struct Stretch {
    size_t fragment;
    size_t first;
    size_t last;
    size_t walk_first;
    size_t walk_last;
    size_t begin;
    size_t end;
};

/// Return the stretches of `walk` that follow a fragment of `fragments` over at least
/// `RouteFragments::MIN_BASES` of its bases, and lie in no longer one, in walk order. A stretch
/// on a fragment goes on while the walk visits nodes of the fragment forward, each further along
/// it than the one before, whatever other nodes it visits between them. It ends where the walk
/// visits a node of `parent`, the contig its run is cut against, or visits a node of the fragment
/// otherwise.
vector<Stretch> stretches_of(const HandleGraph& graph, const SpelledWalk& walk,
                             const unordered_set<nid_t>& parent, const RouteFragments& fragments) {
    vector<Stretch> stretches;
    map<size_t, Stretch> open;
    auto close = [&](size_t fragment) {
        const auto found = open.find(fragment);
        if (found == open.end()) {
            return;
        }
        const Stretch& stretch = found->second;
        const SpelledWalk& along = fragments.fragments[fragment].walk;
        if (along.starts[stretch.last + 1] - along.starts[stretch.first] >= RouteFragments::MIN_BASES) {
            stretches.push_back(stretch);
        }
        open.erase(found);
    };
    for (size_t k = 0; k < walk.steps.size(); ++k) {
        const nid_t id = graph.get_id(walk.steps[k]);
        if (parent.contains(id)) {
            while (!open.empty()) {
                close(open.begin()->first);
            }
            continue;
        }
        const auto found = fragments.step_of.find(id);
        if (found == fragments.step_of.end()) {
            continue;
        }
        const auto [fragment, step] = found->second;
        const auto on = open.find(fragment);
        const bool forward = fragments.fragments[fragment].walk.steps[step] == walk.steps[k];
        if (forward && on != open.end() && step > on->second.last) {
            on->second.last = step;
            on->second.walk_last = k;
            on->second.end = walk.starts[k + 1];
            continue;
        }
        close(fragment);
        if (forward) {
            open.emplace(fragment, Stretch{fragment, step, step, k, k, walk.starts[k], walk.starts[k + 1]});
        }
    }
    while (!open.empty()) {
        close(open.begin()->first);
    }
    // A stretch inside a longer one is found when that one is cut against its fragment.
    std::ranges::stable_sort(stretches, std::greater<>(), [](const Stretch& s) { return s.end - s.begin; });
    vector<Stretch> outer;
    for (const Stretch& stretch : stretches) {
        if (std::ranges::none_of(outer, [&](const Stretch& o) { return stretch.begin < o.end && o.begin < stretch.end; })) {
            outer.push_back(stretch);
        }
    }
    std::ranges::sort(outer, {}, &Stretch::begin);
    return outer;
}

/// Return the bases [first, second) of a strand's sequence that each of its differences has.
vector<pair<size_t, size_t>> strand_bases_of(const FlatStrand& strand) {
    vector<pair<size_t, size_t>> bases;
    int64_t shift = 0;
    for (const FlatDifference& difference : strand.differences) {
        const auto begin = (size_t)((int64_t)difference.ref_begin + shift);
        bases.emplace_back(begin, begin + difference.own_size());
        shift += (int64_t)difference.own_size() - (int64_t)(difference.ref_end - difference.ref_begin);
    }
    return bases;
}

/// A stretch of the reference that one parent record of each strand in `on` covers.
struct ParentSpan {
    size_t begin;
    size_t end;
    vector<bool> on;
};

}

RouteFragments index_route_fragments(const PathHandleGraph& graph,
                                     const function<bool(const string&)>& selected,
                                     const function<int64_t(const string&)>& offset_of) {
    RouteFragments index;
    graph.for_each_path_handle([&](const path_handle_t& path) {
        const string name = graph.get_path_name(path);
        if (!GrefCover::is_gref_fragment(name) || !selected(name)) {
            return;
        }
        // The fragment is named and placed as a record on it is (see `place_record`).
        subrange_t subrange;
        const string base = Paths::strip_subrange(name, &subrange);
        const string locus = PathMetadata::parse_locus_name(base);
        RouteFragment fragment;
        fragment.contig = locus != PathMetadata::NO_LOCUS_NAME ? locus : base;
        fragment.offset = offset_of(name) + (subrange == PathMetadata::NO_SUBRANGE ? 0 : (int64_t)subrange.first);
        fragment.walk.starts.push_back(0);
        graph.for_each_step_in_path(path, [&](const step_handle_t& step) {
            const handle_t node = graph.get_handle_of_step(step);
            index.step_of.try_emplace(graph.get_id(node), index.fragments.size(), fragment.walk.steps.size());
            fragment.walk.steps.push_back(node);
            fragment.walk.starts.push_back(fragment.walk.starts.back() + graph.get_length(node));
        });
        index.fragments.push_back(std::move(fragment));
    });
    return index;
}

void BlockRecordWriter::route_flat(const HandleGraph& graph, FlatRun& run) const {
    if (!has_route_fragments()) {
        return;
    }
    const RouteFragments& fragments = *route_fragments;
    const size_t n = run.strands.size();
    unordered_set<nid_t> parent;
    for (const handle_t& step : run.reference_walk.steps) {
        parent.insert(graph.get_id(step));
    }
    // Whether bases [first, past) of a strand, which are a point where first == past, meet
    // bases [begin, end).
    auto meets = [](size_t begin, size_t end, size_t first, size_t past) {
        return first == past ? begin < first && first < end : begin < past && first < end;
    };
    // The stretches of each strand that meet a difference of it, by route: a fragment and its
    // steps from first to last.
    using Route = tuple<size_t, size_t, size_t>;
    vector<vector<pair<size_t, size_t>>> bases(n);
    vector<vector<pair<Route, Stretch>>> stretches(n);
    map<Route, vector<pair<size_t, Stretch>>> on_route;
    for (size_t s = 0; s < n; ++s) {
        bases[s] = strand_bases_of(run.strands[s]);
        for (const Stretch& stretch : stretches_of(graph, run.strands[s].walk, parent, fragments)) {
            if (std::ranges::any_of(bases[s], [&](const auto& b) { return meets(stretch.begin, stretch.end, b.first, b.second); })) {
                const Route route{stretch.fragment, stretch.first, stretch.last};
                stretches[s].emplace_back(route, stretch);
                on_route[route].emplace_back(s, stretch);
                ++flat_counters.route_stretches;
            }
        }
    }
    // Each route's stretches, aligned to the fragment's bases over the route.
    map<Route, shared_ptr<FlatRun>> on_fragment;
    for (const auto& [route, held] : on_route) {
        const auto [fragment, first, last] = route;
        const SpelledWalk& along = fragments.fragments[fragment].walk;
        string reference;
        for (size_t i = first; i <= last; ++i) {
            reference += graph.get_sequence(along.steps[i]);
        }
        vector<string> strands(n, reference);
        for (const auto& [s, stretch] : held) {
            if (strands[s] != reference || std::ranges::count(held, s, &pair<size_t, Stretch>::first) > 1) {
                // A strand that follows the same stretch of a fragment twice.
                ++flat_counters.route_refused;
                return;
            }
            strands[s] = run.strands[s].sequence.substr(stretch.begin, stretch.end - stretch.begin);
        }
        // A strand's steps on the fragment that spell their nodes' bases.
        auto anchors = [&](size_t s, const string&, const string& sequence) {
            vector<FlatAnchor> found;
            const SpelledWalk& walk = run.strands[s].walk;
            const Stretch& stretch = std::ranges::find(held, s, &pair<size_t, Stretch>::first)->second;
            for (size_t k = stretch.walk_first; k <= stretch.walk_last; ++k) {
                const auto on = fragments.step_of.find(graph.get_id(walk.steps[k]));
                const size_t length = walk.starts[k + 1] - walk.starts[k];
                if (on != fragments.step_of.end() && on->second.first == fragment
                    && length == graph.get_length(walk.steps[k])
                    && sequence.compare(walk.starts[k] - stretch.begin, length, graph.get_sequence(walk.steps[k])) == 0) {
                    found.push_back(FlatAnchor{along.starts[on->second.second] - along.starts[first],
                                               walk.starts[k] - stretch.begin, length});
                }
            }
            return found;
        };
        FlatRefusal refused{};
        shared_ptr<FlatRun> cut = align_flat(std::move(reference), std::move(strands), refused, {}, anchors);
        if (!cut) {
            ++flat_counters.route_refused;
            return;
        }
        cut->id = run.id;
        cut->phase_set = run.phase_set;
        cut->fragment = fragment;
        cut->fragment_begin = along.starts[first];
        auto part = [](const SpelledWalk& walk, size_t from, size_t to) {
            SpelledWalk out;
            out.steps.assign(walk.steps.begin() + (ptrdiff_t)from, walk.steps.begin() + (ptrdiff_t)to + 1);
            for (size_t k = from; k <= to + 1; ++k) {
                out.starts.push_back(walk.starts[k] - walk.starts[from]);
            }
            return out;
        };
        cut->reference_walk = part(along, first, last);
        for (const auto& [s, stretch] : held) {
            cut->strands[s].walk = part(run.strands[s].walk, stretch.walk_first, stretch.walk_last);
        }
        on_fragment[route] = std::move(cut);
    }
    // The part of a stretch in a strand's bases [first, past), with the fragment's bases it
    // follows there, where they are at least `RouteFragments::MIN_BASES`; whether the strand
    // differs from the fragment there; and the side, -1 or 1, where a difference from the
    // fragment reaches past it.
    struct Piece {
        Route route;
        Stretch stretch;
        size_t begin;
        size_t end;
        size_t fragment_begin;
        size_t fragment_end;
        bool nested = false;
        int beyond = 0;
    };
    auto pieces_in = [&](size_t s, size_t first, size_t past) {
        vector<Piece> pieces;
        for (const auto& [route, stretch] : stretches[s]) {
            const size_t begin = std::max(first, stretch.begin) - stretch.begin;
            const size_t end = std::min(past, stretch.end) - stretch.begin;
            if (first >= stretch.end || stretch.begin >= past || begin >= end) {
                continue;
            }
            const FlatStrand& strand = on_fragment.at(route)->strands[s];
            const vector<pair<size_t, size_t>> own = strand_bases_of(strand);
            // The offset in the fragment's bases a strand offset begins or ends at.
            auto fragment_at = [&](size_t at, bool ends) {
                int64_t shift = 0;
                for (size_t d = 0; d < own.size(); ++d) {
                    const FlatDifference& difference = strand.differences[d];
                    if (ends ? at <= own[d].first : at < own[d].first) {
                        break;
                    }
                    if (ends ? at <= own[d].second : at < own[d].second) {
                        return ends ? difference.ref_end : difference.ref_begin;
                    }
                    shift += (int64_t)(own[d].second - own[d].first) - (int64_t)(difference.ref_end - difference.ref_begin);
                }
                return (size_t)((int64_t)at - shift);
            };
            Piece piece{route, stretch, begin + stretch.begin, end + stretch.begin, fragment_at(begin, false), fragment_at(end, true)};
            if (piece.fragment_end - piece.fragment_begin < RouteFragments::MIN_BASES) {
                continue;
            }
            for (size_t d = 0; d < own.size(); ++d) {
                const FlatDifference& difference = strand.differences[d];
                if (meets(begin, end, own[d].first, own[d].second)) {
                    piece.nested = true;
                    if ((int64_t)difference.ref_begin - (difference.needs_anchor() ? 1 : 0) < (int64_t)piece.fragment_begin) {
                        piece.beyond = -1;
                    } else if (difference.ref_end > piece.fragment_end) {
                        piece.beyond = 1;
                    }
                }
            }
            pieces.push_back(piece);
        }
        return pieces;
    };
    // A record is a parent where it holds a piece of a route that some strand differs from the
    // fragment on in a record.
    set<Route> nested;
    for (size_t s = 0; s < n; ++s) {
        for (const auto& [first, past] : bases[s]) {
            for (const Piece& piece : pieces_in(s, first, past)) {
                if (piece.nested) {
                    nested.insert(piece.route);
                    ++flat_counters.route_nested;
                }
            }
        }
    }
    vector<ParentSpan> spans;
    for (size_t s = 0; s < n; ++s) {
        for (size_t d = 0; d < bases[s].size(); ++d) {
            const vector<Piece> pieces = pieces_in(s, bases[s][d].first, bases[s][d].second);
            if (std::ranges::any_of(pieces, [&](const Piece& piece) { return nested.contains(piece.route); })) {
                const FlatDifference& difference = run.strands[s].differences[d];
                spans.push_back(ParentSpan{difference.ref_begin, difference.ref_end, vector<bool>(n, false)});
                spans.back().on[s] = true;
            }
        }
    }
    if (spans.empty()) {
        return;
    }
    // The strand's bases over reference bases [begin, end), which hold its differences there whole.
    auto strand_bases_over = [&](size_t s, size_t begin, size_t end) {
        int64_t shift = 0;
        int64_t inside = 0;
        for (const FlatDifference& difference : run.strands[s].differences) {
            const int64_t change = (int64_t)difference.own_size() - (int64_t)(difference.ref_end - difference.ref_begin);
            if (difference.ref_end < begin) {
                shift += change;
            } else if (difference.ref_begin <= end && begin <= difference.ref_end) {
                inside += change;
            }
        }
        return pair((size_t)((int64_t)begin + shift), (size_t)((int64_t)end + shift + inside));
    };
    // Parents that overlap are one; a parent takes in each difference of its strands that
    // touches it, and the difference beside it of a strand whose difference from a fragment
    // reaches past it, if that one holds the same stretch.
    for (bool changed = true; changed;) {
        changed = false;
        std::ranges::sort(spans, {}, [](const ParentSpan& span) { return pair(span.begin, span.end); });
        vector<ParentSpan> joined;
        for (ParentSpan& span : spans) {
            if (!joined.empty() && (span.begin < joined.back().end || span.begin == joined.back().begin)) {
                joined.back().end = std::max(joined.back().end, span.end);
                for (size_t s = 0; s < n; ++s) {
                    joined.back().on[s] = joined.back().on[s] || span.on[s];
                }
            } else {
                joined.push_back(std::move(span));
            }
        }
        spans = std::move(joined);
        for (ParentSpan& span : spans) {
            for (size_t s = 0; s < n; ++s) {
                if (!span.on[s]) {
                    continue;
                }
                const vector<FlatDifference>& differences = run.strands[s].differences;
                for (const FlatDifference& difference : differences) {
                    if (difference.ref_begin <= span.end && span.begin <= difference.ref_end
                        && (difference.ref_begin < span.begin || span.end < difference.ref_end)) {
                        span.begin = std::min(span.begin, difference.ref_begin);
                        span.end = std::max(span.end, difference.ref_end);
                        changed = true;
                    }
                }
                const auto [first, past] = strand_bases_over(s, span.begin, span.end);
                for (const Piece& piece : changed ? vector<Piece>() : pieces_in(s, first, past)) {
                    if (piece.beyond == 0) {
                        continue;
                    }
                    // The strand's differences are in reference order.
                    auto beside = piece.beyond < 0
                        ? std::ranges::find_if(differences, [&](const FlatDifference& d) { return d.ref_end >= span.begin; })
                        : std::ranges::find_if(differences, [&](const FlatDifference& d) { return d.ref_begin > span.end; });
                    if (piece.beyond < 0) {
                        beside = beside == differences.begin() ? differences.end() : beside - 1;
                    }
                    const auto d = (size_t)(beside - differences.begin());
                    if (beside == differences.end()
                        || !meets(piece.stretch.begin, piece.stretch.end, bases[s][d].first, bases[s][d].second)) {
                        // The difference from the fragment would lie partly outside any parent.
                        ++flat_counters.route_refused;
                        return;
                    }
                    span.begin = std::min(span.begin, beside->ref_begin);
                    span.end = std::max(span.end, beside->ref_end);
                    changed = true;
                    break;
                }
            }
        }
    }
    // Each strand's parent: its bases over the parent, with each piece given the fragment's bases.
    vector<vector<FlatDifference>> differences(n);
    // The fragment's bases [first, second) that each strand's parents hold on each route.
    map<Route, vector<vector<pair<size_t, size_t>>>> held_on;
    for (size_t s = 0; s < n; ++s) {
        for (const FlatDifference& difference : run.strands[s].differences) {
            if (!std::ranges::any_of(spans, [&](const ParentSpan& span) {
                    return span.on[s] && span.begin <= difference.ref_begin && difference.ref_end <= span.end;
                })) {
                differences[s].push_back(difference);
            }
        }
    }
    size_t parents = 0;
    size_t merged = 0;
    for (const ParentSpan& span : spans) {
        bool written = false;
        bool joins = false;
        for (size_t s = 0; s < n; ++s) {
            if (!span.on[s]) {
                continue;
            }
            const auto [first, past] = strand_bases_over(s, span.begin, span.end);
            joins = joins || std::ranges::none_of(run.strands[s].differences, [&](const FlatDifference& d) {
                return d.ref_begin == span.begin && d.ref_end == span.end;
            });
            const string& sequence = run.strands[s].sequence;
            FlatDifference made{span.begin, span.end, string(), {}, sequence.substr(first, past - first)};
            size_t at = first;
            for (const Piece& piece : pieces_in(s, first, past)) {
                const FlatRun& cut = *on_fragment.at(piece.route);
                made.alt += sequence.substr(at, piece.begin - at);
                made.route.push_back(RoutePiece{get<0>(piece.route), cut.fragment_begin + piece.fragment_begin,
                                                cut.fragment_begin + piece.fragment_end, made.alt.size()});
                made.alt += cut.reference.substr(piece.fragment_begin, piece.fragment_end - piece.fragment_begin);
                at = piece.end;
                auto& held = held_on[piece.route];
                held.resize(n);
                held[s].emplace_back(piece.fragment_begin, piece.fragment_end);
            }
            made.alt += sequence.substr(at, past - at);
            if (run.reference.compare(span.begin, span.end - span.begin, made.alt) == 0) {
                if (made.own != made.alt) {
                    // The parent would spell the reference, though the strand does not.
                    ++flat_counters.route_refused;
                    return;
                }
                continue;
            }
            differences[s].push_back(std::move(made));
            written = true;
        }
        parents += (size_t)written;
        merged += (size_t)(written && joins);
    }
    // The records on each fragment: each strand's differences from it inside its parents.
    vector<shared_ptr<FlatRun>> routes;
    for (auto& [route, cut] : on_fragment) {
        const auto held = held_on.find(route);
        if (held == held_on.end()) {
            continue;
        }
        cut->absent.assign(n, true);
        for (size_t s = 0; s < n; ++s) {
            cut->absent[s] = held->second[s].empty();
            std::erase_if(cut->strands[s].differences, [&](const FlatDifference& d) {
                return std::ranges::none_of(held->second[s], [&](const pair<size_t, size_t>& piece) {
                    return piece.first + (d.needs_anchor() ? 1 : 0) <= d.ref_begin && d.ref_end <= piece.second;
                });
            });
        }
        cut->cut_differences();
        route_flat(graph, *cut);
        routes.push_back(cut);
    }
    flat_counters.route_parents += parents;
    flat_counters.route_merged += merged;
    for (size_t s = 0; s < n; ++s) {
        std::ranges::sort(differences[s], {}, [](const FlatDifference& d) { return pair(d.ref_begin, d.ref_end); });
        run.strands[s].differences = std::move(differences[s]);
    }
    run.cut_differences();
    run.routes = std::move(routes);
    // The first parent with a piece on a route's fragment writes the route's records.
    vector<bool> written(run.routes.size(), false);
    for (FlatCut& cut : run.cuts) {
        for (const optional<FlatDifference>& on : cut.on_strand) {
            for (size_t p = 0; on && p < on->route.size(); ++p) {
                for (size_t r = 0; r < run.routes.size(); ++r) {
                    const FlatRun& route = *run.routes[r];
                    if (!written[r] && *route.fragment == on->route[p].fragment
                        && route.fragment_begin <= on->route[p].begin
                        && on->route[p].end <= route.fragment_begin + route.reference.size()) {
                        written[r] = true;
                        cut.routes.push_back(r);
                    }
                }
            }
        }
    }
}

void BlockRecordWriter::cut_flat(const PathPositionHandleGraph& graph, const FlatSite& flat,
                                 const SiteRecord& bare, const string& sample_name,
                                 const NodeTranslation* translation, GLLayout gl_layout,
                                 vector<vcflib::Variant>& built, vector<size_t>& cut_of) const {
    const FlatRun& run = *flat.run;
    const FlatAlignment alignment(flat);
    vector<vcflib::Variant> lines;
    vector<bool> built_one_to_one;
    vector<vector<pair<nid_t, int>>> built_spelled;
    const BlockCutter cutter(graph, alignment, bare, sample_name, translation, gl_layout);
    if (cutter.cut(alignment.difference_clusters(), lines, built_one_to_one, built_spelled)
        || lines.size() != flat.cuts.size()) {
        // Every record holds a difference, and the base before a difference that needs one, so
        // the cutter has no anchor base to look for and leaves no record out.
        throw std::logic_error("a flat record of " + run.id + " has an empty allele");
    }
    // The position of the run's first base.
    const int64_t first_position = bare.unflattened_position - (int64_t)flat.origin;
    for (size_t i = 0; i < lines.size(); ++i) {
        vcflib::Variant& line = lines[i];
        line.infoFlags["FL"] = true;
        // The strands are those of the run, so the run says whether they are ordered.
        auto& fields = line.samples[sample_name];
        string& gt = fields["GT"].front();
        std::ranges::replace(gt, run.phase_set >= 0 ? '/' : '|', run.phase_set >= 0 ? '|' : '/');
        fields.erase("PS");
        std::erase(line.format, "PS");
        if (run.phase_set >= 0) {
            line.format.emplace_back("PS");
            fields["PS"] = {std::to_string(run.phase_set)};
        }
        // The walk that spells each allele, where whole steps do.
        const FlatCut& cut = run.cuts[flat.cuts[i]];
        const auto begin = (size_t)(line.position - first_position);
        line.info["AT"].assign(line.alleles.size(), "");
        add_allele_path_to_info(line, 0, visits_of(graph, run.reference_walk.steps_spelling(begin, begin + line.ref.size())),
                                false, translation);
        const vector<int> alleles = gt_alleles(gt);
        // The route of each ALT, where some ALT has one.
        vector<string> routes(line.alt.size(), ".");
        for (int a = 1; a < (int)line.alleles.size(); ++a) {
            // The first strand with the allele, whose bases before the record match the
            // reference's up to its difference.
            const auto s = (size_t)(std::ranges::find(alleles, a) - alleles.begin());
            const optional<FlatDifference>& own = s < cut.on_strand.size() ? cut.on_strand[s] : std::nullopt;
            Traversal spelling;
            if (own && !own->route.empty()) {
                // A parent's ALT has the fragment's bases, which no walk of the strand spells.
                string& route = routes[a - 1];
                route.clear();
                for (const RoutePiece& piece : own->route) {
                    const RouteFragment& fragment = route_fragments->fragments[piece.fragment];
                    route += (route.empty() ? "" : "|") + fragment.contig + ":"
                             + std::to_string(fragment.offset + (int64_t)piece.begin + 1) + "-"
                             + std::to_string(fragment.offset + (int64_t)piece.end) + "@"
                             + std::to_string(line.alleles[a].size() - own->alt.size() + piece.alt_offset);
                }
            } else if (own && begin <= own->ref_begin) {
                int64_t moved = 0;
                for (const FlatDifference& before : run.strands[s].differences) {
                    if (before.ref_begin >= own->ref_begin) {
                        break;
                    }
                    moved += (int64_t)before.own_size() - (int64_t)(before.ref_end - before.ref_begin);
                }
                const auto at = (size_t)((int64_t)begin + moved);
                spelling = run.strands[s].walk.steps_spelling(at, at + line.alleles[a].size());
            }
            add_allele_path_to_info(line, a, visits_of(graph, spelling), false, translation);
        }
        if (std::ranges::any_of(routes, [](const string& route) { return route != "."; })) {
            line.info["RT"] = routes;
        }
        built.push_back(std::move(line));
        cut_of.push_back(run.fragment ? std::numeric_limits<size_t>::max() : flat.cuts[i]);
        // The records of the parent's routes, on their fragments.
        for (const size_t r : cut.routes) {
            const FlatRun& route = *run.routes[r];
            const RouteFragment& fragment = route_fragments->fragments[*route.fragment];
            FlatSite on_fragment{run.routes[r], 0, flat.travs, vector<size_t>(route.cuts.size())};
            std::iota(on_fragment.cuts.begin(), on_fragment.cuts.end(), 0);
            SiteRecord placed = bare;
            placed.variant.sequenceName = fragment.contig;
            placed.unflattened_position = fragment.offset + (int64_t)route.fragment_begin + 1;
            cut_flat(graph, on_fragment, placed, sample_name, translation, gl_layout, built, cut_of);
        }
    }
}

int BlockRecordWriter::write_flat(const PathPositionHandleGraph& graph, const FlatSite& flat,
                                  const string& sample_name, const NodeTranslation* translation,
                                  const SiteRecord& record, GLLayout gl_layout,
                                  const function<bool(vcflib::Variant&, size_t)>& add_line) const {
    const FlatRun& run = *flat.run;
    // Each record starts as a copy of the site record and replaces its alleles and their walks,
    // which at a large site are millions of bases, so the copies are made without them.
    SiteRecord bare = record;
    bare.variant.ref.clear();
    std::ranges::fill(bare.variant.alt, string());
    std::ranges::fill(bare.variant.alleles, string());
    bare.variant.info.erase("AT");
    vector<vcflib::Variant> built;
    // The index in the run's records of each record, or none for a record on a fragment.
    vector<size_t> cut_of;
    cut_flat(graph, flat, bare, sample_name, translation, gl_layout, built, cut_of);
    const size_t none = std::numeric_limits<size_t>::max();
    for (size_t i = 0; i < built.size(); ++i) {
        // The records are numbered among the site's.
        built[i].info["SB"] = {std::to_string(i), std::to_string(built.size())};
        built[i].id = record.variant.id + "_" + built[i].info["SB"][0];
    }
    if (flat_check) {
        std::scoped_lock lock(run.check_lock);
        for (size_t i = 0; i < built.size(); ++i) {
            if (cut_of[i] != none) {
                run.check_records.push_back(built[i]);
            }
        }
        if (--run.check_waiting == 0 && !run.check_records.empty()) {
            std::ranges::sort(run.check_records, {}, &vcflib::Variant::position);
            ++flat_counters.checked;
            if (!flat_records_spell(run, run.check_records,
                                    record.unflattened_position - (int64_t)flat.origin,
                                    sample_name)) {
                ++flat_counters.check_failed;
            }
            run.check_records.clear();
        }
    }
    int added = 0;
    // A record on a fragment is ordered after the run's records.
    size_t on_fragment = run.cuts.size();
    for (size_t i = 0; i < built.size(); ++i) {
        const bool routed = cut_of[i] == none;
        if (add_line(built[i], routed ? on_fragment++ : cut_of[i])) {
            ++added;
            flat_counters.route_lines += (size_t)routed;
        }
    }
    flat_counters.lines += (size_t)added;
    return added;
}

bool BlockRecordWriter::flat_records_spell(const FlatRun& run,
                                           const vector<vcflib::Variant>& records,
                                           int64_t first_position, const string& sample_name) {
    for (size_t s = 0; s < run.strands.size(); ++s) {
        string spelled;
        // The offset in the reference after the last record.
        size_t next = 0;
        for (const vcflib::Variant& line : records) {
            const string* gt = site_gt_text(line, sample_name);
            if (gt == nullptr || line.position < first_position) {
                return false;
            }
            // The entry of the GT for this strand.
            vector<string> entries(1);
            for (const char c : *gt) {
                if (c == '|' || c == '/') {
                    entries.emplace_back();
                } else {
                    entries.back() += c;
                }
            }
            if (entries.size() != run.strands.size()
                || !std::ranges::all_of(entries[s], [](unsigned char c) { return isdigit(c); })
                || entries[s].empty()) {
                return false;
            }
            const size_t allele = std::stoul(entries[s]);
            const auto at = (size_t)(line.position - first_position);
            if (allele >= line.alleles.size() || at + line.ref.size() > run.reference.size()
                || run.reference.compare(at, line.ref.size(), line.ref) != 0) {
                return false;
            }
            if (allele == 0 || line.alleles[allele] == "*") {
                // The strand has the reference here, or another record's difference.
                continue;
            }
            if (at < next) {
                return false;
            }
            spelled += run.reference.substr(next, at - next);
            spelled += line.alleles[allele];
            next = at + line.ref.size();
        }
        if (next > run.reference.size()) {
            return false;
        }
        spelled += run.reference.substr(next);
        // A parent's ALT has the fragment's bases where the strand follows the fragment, which
        // the records on the fragment change (see `NestedRecordCheck`).
        const vector<FlatDifference>& differences = run.strands[s].differences;
        string wanted;
        if (std::ranges::any_of(differences, [](const FlatDifference& d) { return !d.route.empty(); })) {
            next = 0;
            for (const FlatDifference& difference : differences) {
                wanted += run.reference.substr(next, difference.ref_begin - next) + difference.alt;
                next = difference.ref_end;
            }
            wanted += run.reference.substr(next);
        }
        if (spelled != (wanted.empty() ? run.strands[s].sequence : wanted)) {
            return false;
        }
    }
    return true;
}

}
