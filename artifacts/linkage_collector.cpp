#include "linkage_collector.hpp"
#include "linkage_hmm_internal.hpp"
#include "../src/log.hpp"

#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <iostream>
#include <limits>
#include <map>
#include <mutex>
#include <numeric>
#include <ostream>
#include <set>
#include <string>
#include <tuple>
#include <unordered_map>
#include <unordered_set>
#include <utility>
#include <vector>

namespace vg {

using namespace std;

/// The set is indexed by candidate traversal, so it is tested against traversals, never against
/// compact allele indices.
LinkageCollector::Relation LinkageCollector::relate_to_parent(const CrossingSet& crossing, int ta,
                                                              int tb) {
    LinkageCollector::Relation r;
    if (ta < 0 || crossing.empty()) {
        // Nothing was chosen, or no candidate traversal crosses the chain.
        return r;
    }
    r.known = true;
    const bool first = crossing.contains(ta);
    const bool second = crossing.contains(tb);
    r.copies = (uint8_t)((int)first + (int)second);
    if (r.copies == 2) {
        r.carrying_trav = -2;
    } else if (r.copies == 1) {
        r.carrying_trav = first ? ta : tb;
    }
    return r;
}

vector<int> LinkageCollector::compact_allele_space(const vector<int>& haplotype_traversal,
                                                   int called_trav_i, int called_trav_j) {
    // Keep only the traversals that can matter, so that the space and its likelihood vector stay
    // small. build_emission reads the likelihoods only at pairs of panel-carried alleles, and the
    // constraint needs only the called pair.
    set<int> needed;
    if (called_trav_i >= 0) {
        needed.insert(called_trav_i);
    }
    if (called_trav_j >= 0) {
        needed.insert(called_trav_j);
    }
    for (int t : haplotype_traversal) {
        if (t >= 0) {
            needed.insert(t);
        }
    }
    // Sort by candidate index, so the compact numbering is a function of the site alone and not
    // of the order haplotypes happen to be visited in.
    return vector<int>(needed.begin(), needed.end());
}

CompactSite LinkageCollector::compact_site(
        const map<vector<int>, double>& genotype_ln_likelihood,
        const vector<int>& haplotype_traversal,
        int called_trav_i, int called_trav_j, size_t ploidy) const {
    CompactSite cs;
    cs.space = compact_allele_space(haplotype_traversal, called_trav_i, called_trav_j);
    if (cs.space.empty()) {
        return cs;
    }
    cs.ci = cs.compact_of(called_trav_i);
    cs.cj = called_trav_j >= 0 ? cs.compact_of(called_trav_j) : cs.ci;
    if (cs.ci < 0 || cs.cj < 0) {
        // The called pair is in the space by construction, so this cannot happen.
        return cs;
    }
    const size_t k = cs.space.size();
    cs.site_ploidy = (ploidy == 1 ? 1 : 2);
    const size_t n_gt = cs.site_ploidy == 1 ? k : k * (k + 1) / 2;
    cs.gls.assign(n_gt, -numeric_limits<float>::infinity());
    for (const auto& [genotype, ln_likelihood] : genotype_ln_likelihood) {
        if (genotype.size() != cs.site_ploidy) {
            continue;
        }
        if (cs.site_ploidy == 1) {
            if (const int a = cs.compact_of(genotype[0]); a >= 0) {
                cs.gls[(size_t)a] = (float)ln_likelihood;
            }
            continue;
        }
        const int a = cs.compact_of(genotype[0]);
        const int b = cs.compact_of(genotype[1]);
        if (a >= 0 && b >= 0) {
            cs.gls[LinkageModel::genotype_index((size_t)a, (size_t)b)] = (float)ln_likelihood;
        }
    }
    cs.ok = true;
    return cs;
}

void LinkageCollector::record(const SiteLocus& locus,
                              const map<vector<int>, double>& genotype_ln_likelihood,
                              const vector<int>& haplotype_traversal, const DirectCall& call,
                              size_t record_key, const SiteContext& ctx) {
    if (genotype_ln_likelihood.empty() || call.called_i < 0) {
        return;
    }
    // A site that cannot be described, such as one with no candidates, loses its linkage rather
    // than being mis-linked.
    const CompactSite cs = compact_site(genotype_ln_likelihood, haplotype_traversal,
                                        call.called_i, call.called_j, call.ploidy);
    if (!cs.ok) {
        return;
    }

    std::scoped_lock guard(mutex);

    Entry e;
    e.position = (uint32_t)locus.position;
    e.contig = entries.contig_id(locus.contig);
    e.called_i = (uint16_t)cs.ci;
    e.called_j = (uint16_t)cs.cj;
    e.record_key = record_key;
    e.explained_share = (float)call.quality.explained_share;
    e.gq_factor = (float)call.quality.gq_factor;
    e.achievable_gap = (float)call.quality.achievable_gap;
    e.start_node = ctx.start_node;
    e.end_node = ctx.end_node;
    e.ploidy = (uint8_t)cs.site_ploidy;
    e.emitted = ctx.emitted;
    e.parent_record_key = ctx.parent_record_key;
    e.unpositioned = ctx.unpositioned;
    e.chain_key = ctx.chain_key;
    e.level = (uint8_t)(ctx.level > 255 ? 255 : ctx.level);
    e.freq_prior = (float)ctx.freq_prior;
    entries.add(e, cs, haplotype_traversal, ctx.parent_crossing);
}

size_t LinkageCollector::num_sites_at(size_t level) const {
    size_t n = 0;
    for (const Entry& e : entries) {
        if (e.level == level && !e.retracted) {
            ++n;
        }
    }
    return n;
}

size_t LinkageCollector::max_level() const {
    size_t g = 0;
    for (const Entry& e : entries) {
        g = max(g, (size_t)e.level);
    }
    return g;
}

bool LinkageCollector::chosen_traversals(size_t record_key, int* first, int* second,
                                         size_t* ploidy) const {
    std::scoped_lock guard(mutex);
    if (const uint32_t found = entries.live_index(record_key); found != EntryTable::NO_ENTRY) {
        const Entry& e = entries[found];
        const int a = entries.traversal_at(e, e.final_i);
        const int b = entries.traversal_at(e, e.final_j);
        if (a < 0 || b < 0) {
            return false;
        }
        *first = a;
        *second = b;
        *ploidy = e.ploidy;
        return true;
    }
    return false;
}

void LinkageCollector::chosen_traversals_for(const vector<size_t>& record_keys,
                                             vector<std::array<int, 3>>& out,
                                             vector<char>& found) const {
    std::scoped_lock guard(mutex);
    out.assign(record_keys.size(), {-1, -1, 0});
    found.assign(record_keys.size(), 0);
    // Each lookup only reads, and each writes its own slot.
#pragma omp parallel for schedule(dynamic, 4096)
    for (size_t i = 0; i < record_keys.size(); ++i) {
        const uint32_t idx = entries.live_index(record_keys[i]);
        if (idx == EntryTable::NO_ENTRY) {
            continue;
        }
        const Entry& e = entries[idx];
        const int a = entries.traversal_at(e, e.final_i);
        const int b = entries.traversal_at(e, e.final_j);
        if (a < 0 || b < 0) {
            continue;
        }
        out[i] = {a, b, (int)e.ploidy};
        found[i] = 1;
    }
}

std::unordered_set<size_t> LinkageCollector::emitted_records() const {
    std::scoped_lock guard(mutex);
    std::unordered_set<size_t> emitted;
    for (const Entry& e : entries) {
        if (!e.retracted && e.emitted) {
            emitted.insert(e.record_key);
        }
    }
    return emitted;
}

void LinkageCollector::mark_emitted(size_t record_key) {
    std::scoped_lock guard(mutex);
    if (const uint32_t found = entries.live_index(record_key); found != EntryTable::NO_ENTRY) {
        entries[found].emitted = true;
    }
}

bool LinkageCollector::has_entry(size_t record_key) const {
    std::scoped_lock guard(mutex);
    return entries.live_index(record_key) != EntryTable::NO_ENTRY;
}

bool LinkageCollector::set_position(size_t record_key, size_t position) {
    std::scoped_lock guard(mutex);
    const uint32_t found = entries.live_index(record_key);
    if (found == EntryTable::NO_ENTRY) {
        return false;
    }
    entries[found].position = (uint32_t)position;
    return true;
}

bool LinkageCollector::rescore(size_t record_key,
                               const map<vector<int>, double>& genotype_ln_likelihood,
                               const vector<int>& haplotype_traversal,
                               int called_trav_i, int called_trav_j) {
    std::scoped_lock guard(mutex);
    const uint32_t found = entries.live_index(record_key);
    if (found == EntryTable::NO_ENTRY) {
        return false;
    }
    Entry& e = entries[found];
    const CompactSite cs = compact_site(genotype_ln_likelihood, haplotype_traversal,
                                        called_trav_i, called_trav_j, e.ploidy);
    if (!cs.ok) {
        return false;
    }
    if (!entries.replace_site_data(e, cs, haplotype_traversal)) {
        return false;
    }
    // The called pair is re-compacted with the new space. `final_*` is left alone, since
    // `resolve_level` resets it from `called_*` before it decodes.
    e.called_i = (uint16_t)cs.ci;
    e.called_j = (uint16_t)cs.cj;
    return true;
}

bool LinkageCollector::retract(size_t record_key) {
    std::scoped_lock guard(mutex);
    if (!entries.retract(record_key)) {
        return false;
    }
    // A key with no live entry has no chosen genotype, so it is no longer moved.
    if (entries.live_index(record_key) == EntryTable::NO_ENTRY) {
        moved_quality_by_record.erase(record_key);
    }
    return true;
}

int LinkageCollector::PinnedPhase::strand_carrying(int carrying) const {
    if (carrying < 0) {
        return -1;
    }
    if (ploidy == 1 && nested_strand >= 0) {
        // A nested parent at ploidy 1 is on one strand, so everything inside it is on that
        // strand.
        return trav_first == carrying ? nested_strand : -1;
    }
    if (ploidy == 2) {
        if (trav_first == carrying) {
            return 0;
        }
        if (trav_second == carrying) {
            return 1;
        }
    }
    // A haploid top-level parent has only one strand, so its children are not written as `a|.`.
    return -1;
}

LinkageCollector::Relation LinkageCollector::relation_to(const Entry& child,
                                                         const Entry& parent) const {
    const int ta = entries.traversal_at(parent, parent.final_i);
    const int tb = parent.ploidy == 2 ? entries.traversal_at(parent, parent.final_j) : -1;
    return relate_to_parent(entries.crossing_of(child), ta, tb);
}

bool LinkageCollector::before_in_position(size_t a, size_t b) const {
    if (entries[a].position != entries[b].position) {
        return entries[a].position < entries[b].position;
    }
    return entries[a].record_key < entries[b].record_key;
}

unordered_map<size_t, LinkageCollector::PinnedPhase>
LinkageCollector::pinned_phases(const unordered_set<size_t>& parent_keys,
                                const vector<PhaseCall>& phasing) {
    unordered_map<size_t, PinnedPhase> pinned_phase;
    pinned_phase.reserve(parent_keys.size() * 2);
    for (const PhaseCall& pc : phasing) {
        if (parent_keys.contains(pc.record_key)) {
            pinned_phase[pc.record_key] = PinnedPhase{pc.hap_first, pc.hap_second,
                                                      pc.trav_first, pc.trav_second,
                                                      pc.ploidy, (int)pc.nested_strand,
                                                      pc.order_arbitrary, pc.phase_set};
        }
    }
    return pinned_phase;
}

vector<LinkageCollector::DecodeChain>
LinkageCollector::top_level_chains(const vector<uint32_t>& this_level) {
    // Group by contig, then sort by reference position. Node-ID order is close to reference order
    // but not the same, and the transition probabilities depend on the distances.
    vector<vector<size_t>> by_contig(entries.num_contigs());
    for (uint32_t i : this_level) {
        if (entries[i].retracted) {
            continue;
        }
        by_contig[entries[i].contig].push_back(i);
    }
    // A top-level linkage chain is a maximal run of one ploidy on one contig, since strands do not
    // correspond across a ploidy change such as the boundary of a region with its own ploidy.
    vector<DecodeChain> chains;
    for (vector<size_t>& contig_indices : by_contig) {
        std::ranges::sort(contig_indices,
                          [this](size_t a, size_t b) { return before_in_position(a, b); });
        size_t run_start = 0;
        while (run_start < contig_indices.size()) {
            size_t run_end = run_start + 1;
            while (run_end < contig_indices.size()
                   && entries[contig_indices[run_end]].ploidy
                          == entries[contig_indices[run_start]].ploidy) {
                ++run_end;
            }
            DecodeChain chain;
            chain.sites.assign(contig_indices.begin() + run_start,
                               contig_indices.begin() + run_end);
            chains.push_back(std::move(chain));
            run_start = run_end;
        }
    }
    return chains;
}

vector<LinkageCollector::DecodeChain> LinkageCollector::parent_groups(
        const vector<uint32_t>& this_level, const unordered_set<size_t>& parent_keys,
        const unordered_map<size_t, PinnedPhase>& pinned_phase,
        unordered_map<size_t, NestedPlacement>& placements, size_t& grouped_sites,
        size_t& grouped_groups) {
    // The live entry of each parent key; a key's last live entry wins.
    unordered_map<size_t, size_t> index_of_key;
    index_of_key.reserve(parent_keys.size() * 2);
    for (size_t i = 0; i < entries.size(); ++i) {
        if (!entries[i].retracted && parent_keys.contains(entries[i].record_key)) {
            index_of_key[entries[i].record_key] = i;
        }
    }

    // A group is keyed by (parent record key, chain, ploidy, carrying traversal).
    //
    // The chain is its boundary pair from the graph. A snarl the decomposition puts in no chain
    // becomes its own group rather than being pooled with every other such snarl under this
    // parent.
    //
    // A group is decoded at one ploidy, and a site decoded at the wrong ploidy would index past
    // its likelihood vector. Children in one chain of one parent can differ in ploidy, since a
    // child's ploidy is the number of the parent's chosen alleles that cross it.
    //
    // At ploidy 1, the parent's chosen traversal that carries the site names the strand the site
    // is on. A group is placed on one strand, and two sites of one chain can be carried by
    // different strands of the parent.
    using GroupKey = std::tuple<size_t, size_t, size_t, int>;
    auto group_key = [&](const Entry& e, const Entry& parent) {
        const size_t chain = e.chain_key != 0
                                 ? e.chain_key
                                 : numeric_limits<size_t>::max() - e.record_key;
        const int carrying = e.ploidy == 1 ? relation_to(e, parent).carrying_trav : -1;
        return GroupKey(e.parent_record_key, chain, e.ploidy, carrying);
    };
    // Group every live site of this level with its parent. A site that cannot be grouped is
    // decoded alone, so that it is still chosen and phased.
    map<GroupKey, vector<size_t>> by_parent;
    vector<DecodeChain> ungrouped;
    for (uint32_t idx : this_level) {
        const Entry& e = entries[idx];
        if (e.retracted) {
            continue;
        }
        auto par = index_of_key.find(e.parent_record_key);
        if (e.parent_record_key == 0) {
            ++model.counters().grp_no_parent;
        } else if (par == index_of_key.end()) {
            ++model.counters().grp_no_entry;
        } else {
            by_parent[group_key(e, entries[par->second])].push_back(idx);
            continue;
        }
        ++model.counters().grp_vetoed;
        DecodeChain alone;
        alone.sites.push_back(idx);
        ungrouped.push_back(std::move(alone));
    }

    vector<DecodeChain> chains;
    for (auto& [key, members] : by_parent) {
        const size_t parent = index_of_key[std::get<0>(key)];
        chains.push_back(parent_group(parent, std::get<2>(key), members, pinned_phase,
                                      placements));
        grouped_sites += chains.back().sites.size();
        ++grouped_groups;
    }
    for (DecodeChain& alone : ungrouped) {
        chains.push_back(std::move(alone));
    }
    return chains;
}

LinkageCollector::DecodeChain LinkageCollector::parent_group(
        size_t parent, size_t group_ploidy, vector<size_t>& members,
        const unordered_map<size_t, PinnedPhase>& pinned_phase,
        unordered_map<size_t, NestedPlacement>& placements) {
    DecodeChain group;
    // The parent joins its group when their ploidies match, as for a haploid child of a haploid
    // parent. A haploid child of a diploid parent is decoded without it, and the parent reaches
    // the group through the entering message instead.
    const bool parent_in_group = entries[parent].ploidy == group_ploidy;
    if (parent_in_group) {
        group.sites.push_back(parent);
    }
    std::ranges::sort(members, [this](size_t a, size_t b) { return before_in_position(a, b); });
    group.sites.insert(group.sites.end(), members.begin(), members.end());

    const size_t parent_key = entries[parent].record_key;
    auto pin = pinned_phase.find(parent_key);
    if (pin == pinned_phase.end()) {
        // No PhaseCall for the parent, so nothing ties this group's orientation to it.
        ++model.counters().group_parent_unpinned;
        return group;
    }
    ++model.counters().group_parent_pinned;
    // The phase set a group belongs to is its parent's. A group is a unit of decoding and a phase
    // block a unit of meaning, so taking the phase set from the group's own first site would
    // fragment the output.
    group.phase_set = pin->second.phase_set;

    const size_t m = entries.panel_size();
    if (group_ploidy == 1) {
        group.entering = haploid_group_message(parent, parent_in_group, members, pin->second,
                                               placements);
    } else if (pin->second.first < m && pin->second.second < m) {
        // A point mass at the parent's pair, which a parent strand naming no haplotype cannot
        // give.
        group.entering.assign(m * m, 0.0);
        group.entering[pin->second.first * m + pin->second.second] = 1.0;
    }
    return group;
}

vector<double> LinkageCollector::haploid_group_message(
        size_t parent, bool parent_in_group, const vector<size_t>& members,
        const PinnedPhase& pin, unordered_map<size_t, NestedPlacement>& placements) {
    // The group sits on the parent strand that `PinnedPhase::strand_carrying` names. Every member is carried
    // by the same parent traversal, which is part of the group key, so the first member stands
    // for all.
    const Entry& child = entries[members.front()];
    const int carrying = relation_to(child, entries[parent]).carrying_trav;
    const int strand = pin.strand_carrying(carrying);
    // A haploid parent records its haplotype in the slot its own `nested_strand` names:
    // `hap_second` on strand 1 and `hap_first` otherwise.
    const int slot = pin.ploidy == 1 ? pin.nested_strand : strand;
    const size_t hap = slot == 1 ? pin.second : pin.first;
    // A haploid parent has one haplotype, so the child needs no strand of its own to find it.
    const bool have_hap = pin.ploidy == 1 || strand >= 0;

    for (size_t idx : members) {
        placements[entries[idx].record_key] =
            NestedPlacement{strand, strand >= 0 ? pin.order_arbitrary : false, have_hap};
    }
    if (strand >= 0) {
        model.counters().nest_strand += members.size();
    } else if (have_hap) {
        model.counters().nest_one_hap += members.size();
    } else if (carrying == -2) {
        model.counters().nest_both += members.size();
    } else {
        model.counters().nest_unreadable += members.size();
    }

    // Give no message where the parent's haplotype does not pass through the child, since it
    // names no allele there.
    const size_t m = entries.panel_size();
    if (!(have_hap && hap < m && (int)entries.haplotype_allele(child, hap) >= 0)) {
        return {};
    }
    // A group that starts at its parent starts at the parent's haplotype, as a point mass. A group
    // without its parent starts at its first child, so the haplotype is carried through one
    // transition to it, which leaves the child's reads free to overrule it.
    const double rho = parent_in_group
                           ? 0.0
                           : model.switch_probability(position_gap(
                                 entries[parent].position, entries[parent].unpositioned, true,
                                 child.position, child.unpositioned));
    vector message(m, rho / (double)m);
    message[hap] += 1.0 - rho;
    return message;
}

vector<LinkageModel::Site> LinkageCollector::model_sites(
        const vector<size_t>& indices, size_t level,
        const unordered_map<size_t, PinnedPhase>& pinned_phase) const {
    vector<LinkageModel::Site> sites;
    sites.reserve(indices.size());
    for (size_t k = 0; k < indices.size(); ++k) {
        const Entry& e = entries[indices[k]];
        LinkageModel::Site s;
        s.position = e.position;
        s.unpositioned = e.unpositioned;
        s.num_alleles = e.num_alleles;
        s.freq_prior = e.freq_prior;
        const size_t n_gt = e.ploidy == 1
                                ? (size_t)e.num_alleles
                                : (size_t)e.num_alleles * ((size_t)e.num_alleles + 1) / 2;
        s.genotype_ln_likelihood.reserve(n_gt);
        for (size_t g = 0; g < n_gt; ++g) {
            s.genotype_ln_likelihood.push_back((double)entries.likelihood_at(e, g));
        }
        s.haplotype_allele.reserve(entries.panel_size());
        for (size_t h = 0; h < entries.panel_size(); ++h) {
            s.haplotype_allele.push_back((int)entries.haplotype_allele(e, h));
        }
        if (e.level < level) {
            // Clamp the site with a point-mass emission at its chosen genotype. It still carries
            // transition context for its neighbours, which is why it is in the chain at all, but
            // cannot move. build_emission maps a non-finite entry to zero mass.
            const size_t chosen = e.chosen_genotype();
            for (size_t g = 0; g < s.genotype_ln_likelihood.size(); ++g) {
                s.genotype_ln_likelihood[g] =
                    (g == chosen) ? 0.0 : -numeric_limits<double>::infinity();
            }
            // The one clamped site of a group is its parent, held first.
            s.group_parent = (k == 0);
            if (auto pin = pinned_phase.find(e.record_key); pin != pinned_phase.end()) {
                s.pinned = true;
                s.pin_first = pin->second.first;
                s.pin_second = pin->second.second;
            }
        }
        sites.push_back(std::move(s));
    }
    return sites;
}

void LinkageCollector::choose_genotypes(const vector<size_t>& indices, size_t level,
                                        const vector<vector<double>>& posteriors,
                                        ChainDecode& d) const {
    d.final_genotype.assign(indices.size(), LinkageModel::NO_CONSTRAINT);
    d.best.assign(indices.size(), ChainDecode::NO_POSTERIOR);
    d.best_posterior.assign(indices.size(), 0.0);
    for (size_t t = 0; t < indices.size(); ++t) {
        const Entry& e = entries[indices[t]];
        const vector<double>& post = posteriors[t];
        if (e.level < level) {
            // Clamped. The site was chosen, reported and emitted at its own level, but the
            // phasing is constrained to its genotype too.
            d.final_genotype[t] = e.chosen_genotype();
            continue;
        }
        if (post.empty()) {
            d.final_genotype[t] = e.called_genotype();
            continue;
        }
        size_t best = 0;
        for (size_t g = 1; g < post.size(); ++g) {
            if (post[g] > post[best]) {
                best = g;
            }
        }
        d.final_genotype[t] = best;
        d.best[t] = best;
        d.best_posterior[t] = post[best];
    }
}

LinkageCollector::ChainDecode LinkageCollector::decode_chain(
        const DecodeChain& chain, size_t level,
        const unordered_map<size_t, PinnedPhase>& pinned_phase, bool phase) const {
    ChainDecode d;
    const vector<size_t>& indices = chain.sites;
    if (indices.empty()) {
        return d;
    }
    for (size_t idx : indices) {
        if (entries[idx].level == level) {
            ++d.live_here;
        } else if (pinned_phase.contains(entries[idx].record_key)) {
            ++d.pinned_here;
        }
    }
    if (d.live_here == 0) {
        // Every site is clamped, so there is nothing to decide.
        return d;
    }
    // A one-site chain has nothing to link to, so the model cannot change its genotype. It is
    // still phased, so that it appears in `phasing_out` and the mosaic.

    const size_t chain_ploidy = entries[indices.front()].ploidy;
    for (size_t idx : indices) {
        assert(entries[idx].ploidy == chain_ploidy
               && "a decode chain must be homogeneous in ploidy");
    }

    const vector<LinkageModel::Site> sites = model_sites(indices, level, pinned_phase);

    // The entering message is over ordered pairs for a diploid group and over single haplotypes
    // for a haploid one. Each decode ignores a message of the wrong size for its states.
    const vector<double>* entering = chain.entering.empty() ? nullptr : &chain.entering;
    vector<vector<double>> posteriors;
    if (chain_ploidy == 1) {
        posteriors = model.posteriors(sites, 1, entering);
    } else if (entering != nullptr) {
        model.segment_posteriors(sites, entering, posteriors);
    } else {
        posteriors = model.posteriors(sites, 2);
    }
    choose_genotypes(indices, level, posteriors, d);
    vector<vector<double>>().swap(posteriors);

    if (!phase) {
        return d;
    }
    // Phase the genotypes each site ends up with. Phasing the pre-linkage calls would describe a
    // genotype set that never reaches the VCF.
    d.phase = model.phasing(sites, d.final_genotype, chain_ploidy, entering);
    // One phase set per chain, named by its first site's position unless the chain has its
    // parent's. The windows are pinned to each other, so the path is continuous across the chain.
    d.phase_set = chain.phase_set != numeric_limits<size_t>::max() ? chain.phase_set
                                                                    : sites.front().position;
    // Read the alleles the path's haplotypes carry now, so that `sites` need not be kept until
    // the results are applied.
    d.allele_first.assign(d.phase.size(), -1);
    d.allele_second.assign(d.phase.size(), -1);
    for (size_t t = 0; t < indices.size() && t < d.phase.size(); ++t) {
        const LinkageModel::Phase& ph = d.phase[t];
        if (ph.first != LinkageModel::NO_HAPLOTYPE
            && ph.first < sites[t].haplotype_allele.size()) {
            d.allele_first[t] = sites[t].haplotype_allele[ph.first];
        }
        if (ph.second != LinkageModel::NO_HAPLOTYPE
            && ph.second < sites[t].haplotype_allele.size()) {
            d.allele_second[t] = sites[t].haplotype_allele[ph.second];
        }
    }
    return d;
}

vector<LinkageCollector::ChainDecode> LinkageCollector::decode_chains(
        const vector<DecodeChain>& chains, size_t level,
        const unordered_map<size_t, PinnedPhase>& pinned_phase, bool phase) const {
    // Each chain reads only what was fixed before decoding, so the chains are decoded in
    // parallel. Start the longest first, so that the longest decode is not left until last.
    vector<ChainDecode> decoded(chains.size());
    vector<size_t> decode_order(chains.size());
    std::iota(decode_order.begin(), decode_order.end(), 0);
    std::ranges::stable_sort(decode_order, [&](size_t a, size_t b) {
        return chains[a].sites.size() > chains[b].sites.size();
    });
#pragma omp parallel for schedule(dynamic, 1)
    for (size_t order_i = 0; order_i < decode_order.size(); ++order_i) {
        const size_t chain_i = decode_order[order_i];
        decoded[chain_i] = decode_chain(chains[chain_i], level, pinned_phase, phase);
    }
    return decoded;
}

size_t LinkageCollector::apply_chosen_genotypes(const vector<size_t>& indices,
                                                const ChainDecode& d, size_t level) {
    size_t moved = 0;
    for (size_t t = 0; t < indices.size(); ++t) {
        Entry& e = entries[indices[t]];
        if (e.level < level) {
            // Clamped; it was applied at its own level.
            continue;
        }
        if (d.best[t] == ChainDecode::NO_POSTERIOR) {
            moved_quality_by_record.erase(e.record_key);
            continue;
        }
        const size_t before = e.called_genotype();
        const size_t best = d.best[t];
        // At ploidy 1 the genotype index is the allele, and both slots carry it.
        size_t i = best;
        size_t j = best;
        if (e.ploidy != 1) {
            genotype_alleles(best, i, j);
        }
        // A later level clamps the site here instead of reconsidering it, which makes a parent's
        // genotype final before any of its children is called.
        e.final_i = (uint16_t)i;
        e.final_j = (uint16_t)j;
        if (best != before) {
            // Keep the posterior, since the record's GQ is computed from it.
            MovedQuality& q = moved_quality_by_record[e.record_key];
            q.posterior = d.best_posterior[t];
            q.direct.explained_share = e.explained_share;
            q.direct.gq_factor = e.gq_factor;
            q.direct.achievable_gap = e.achievable_gap;
            ++moved;
        } else {
            // The site is unmoved in this resolution, whatever an earlier linkage pass concluded.
            moved_quality_by_record.erase(e.record_key);
        }
    }
    return moved;
}

/// Put a diploid site's chosen genotype `want` on strands, from the alleles `a` and `b` that the
/// haplotypes the path chose carry there, or -1 for none. Return the compact allele on each strand.
///
/// Where neither haplotype's allele orders the pair, the genotype's own order is written and
/// `pc.order_arbitrary` is set. The phase is then unsupported rather than wrong.
static std::pair<size_t, size_t> order_on_strands(LinkageCollector::PhaseCall& pc, size_t want,
                                                  int a, int b) {
    size_t i = 0;
    size_t j = 0;
    genotype_alleles(want, i, j);
    if (a >= 0 && b >= 0 && LinkageModel::genotype_index((size_t)a, (size_t)b) == want) {
        return {(size_t)a, (size_t)b};
    }
    if (a >= 0 && a == b && i != j) {
        // Both haplotypes carry the same allele, and a mutation gave one strand another. Either
        // strand could have mutated, so nothing orders the pair.
        pc.order_arbitrary = true;
        return {i, j};
    }
    if (a >= 0 && ((size_t)a == i || (size_t)a == j)) {
        return {(size_t)a, ((size_t)a == i) ? j : i};
    }
    if (b >= 0 && ((size_t)b == i || (size_t)b == j)) {
        return {((size_t)b == i) ? j : i, (size_t)b};
    }
    // Neither panel haplotype spells either called allele. Sorted order is written, which pairs
    // the first allele with hap_first only by accident.
    pc.order_arbitrary = (i != j);
    return {i, j};
}

LinkageCollector::PhaseCall LinkageCollector::phase_call_for(
        const Entry& e, const ChainDecode& d, size_t t,
        const unordered_map<size_t, NestedPlacement>& placements) const {
    const LinkageModel::Phase& ph = d.phase[t];
    const size_t want = d.final_genotype[t];
    const int a = d.allele_first[t];
    const int b = d.allele_second[t];

    PhaseCall pc;
    pc.ploidy = e.ploidy;
    pc.level = e.level;
    pc.record_key = e.record_key;
    pc.contig = entries.contig_name(e.contig);
    pc.position = e.position;
    pc.start_node = e.start_node;
    pc.end_node = e.end_node;
    pc.phase_set = d.phase_set;

    // The strand of its parent that a nested ploidy-1 site sits on.
    auto found = placements.find(e.record_key);
    const NestedPlacement placement = found != placements.end() ? found->second
                                                                : NestedPlacement{};
    pc.nested_strand = (int8_t)placement.strand;
    pc.order_arbitrary = placement.order_arbitrary;
    // Fill the slot that `nested_strand` names, since the mosaic reads that slot and treats the
    // other as empty.
    if (!placement.nameable) {
        pc.hap_first = LinkageModel::NO_HAPLOTYPE;
        pc.hap_second = LinkageModel::NO_HAPLOTYPE;
    } else if (placement.strand == 1) {
        pc.hap_first = LinkageModel::NO_HAPLOTYPE;
        pc.hap_second = ph.first;
    } else {
        pc.hap_first = ph.first;
        pc.hap_second = ph.second;
    }

    // At ploidy 1 the one strand carries the chosen allele.
    const auto [on_first, on_second] =
        e.ploidy == 1 ? std::pair(want, want) : order_on_strands(pc, want, a, b);
    // A strand whose haplotype carries another allele than the strand's own is a mutation.
    model.counters().mutated_strands += (size_t)(a >= 0 && (size_t)a != on_first)
                                        + (size_t)(e.ploidy != 1 && b >= 0
                                                   && (size_t)b != on_second);
    // Crossing sets are tested against the traversals, and the record is phased from them.
    pc.trav_first = entries.traversal_at(e, on_first);
    pc.trav_second = entries.traversal_at(e, on_second);
    return pc;
}

void LinkageCollector::append_phase_calls(
        const vector<size_t>& indices, const ChainDecode& d, size_t level,
        const unordered_map<size_t, NestedPlacement>& placements,
        vector<PhaseCall>& phasing_out) const {
    for (size_t t = 0; t < indices.size() && t < d.phase.size(); ++t) {
        const Entry& e = entries[indices[t]];
        if (e.level < level) {
            // Its PhaseCall was emitted at its own level.
            continue;
        }
        phasing_out.push_back(phase_call_for(e, d, t, placements));
    }
}

unordered_set<size_t> LinkageCollector::parent_keys_of(const vector<uint32_t>& this_level) const {
    unordered_set<size_t> parent_keys;
    for (uint32_t idx : this_level) {
        if (!entries[idx].retracted) {
            parent_keys.insert(entries[idx].parent_record_key);
        }
    }
    return parent_keys;
}

void LinkageCollector::report_level(size_t level, size_t grouped_sites,
                                    size_t grouped_groups) const {
    const LinkageCounters& c = model.counters();
    if (level > 0 && (c.pin_applied.load() + c.pin_declined.load()) > 0) {
#pragma omp critical (cerr)
        std::cerr << "[vg call] linkage level " << level << ": pins -- "
                  << c.pin_applied.load() << " applied, " << c.pin_declined.load()
                  << " REFUSED (the pinned pair cannot spell the constrained genotype, so that"
                  << " site's orientation is free); groups whose parent was pinnable: "
                  << c.group_parent_pinned.load() << ", not pinnable: "
                  << c.group_parent_unpinned.load() << std::endl;
    }

    // Report grouping only when something was declined.
    if (level > 0
        && (c.grp_no_parent.load() + c.grp_no_entry.load() + c.grp_vetoed.load()) > 0) {
#pragma omp critical (cerr)
        std::cerr << "[vg call] linkage level " << level << ": grouping declines so far -- "
                  << c.grp_no_parent.load() << " sites with no parent key, "
                  << c.grp_no_entry.load() << " whose parent has no live entry; "
                  << c.grp_vetoed.load() << " chains kept ungrouped in total" << std::endl;
    }

    if (grouped_groups > 0) {
#pragma omp critical (cerr)
        std::cerr << "[vg call] linkage level " << level << ": decoded " << grouped_sites
                  << " sites in " << grouped_groups << " per-parent groups instead of the contig"
                  << " chain" << std::endl;
    }

    if (level > 0
        && (c.nest_strand.load() + c.nest_one_hap.load() + c.nest_both.load()
            + c.nest_unreadable.load()) > 0) {
#pragma omp critical (cerr)
        std::cerr << "[vg call] nested strands: " << c.nest_strand.load()
                  << " on one of a diploid parent's two strands, " << c.nest_one_hap.load()
                  << " on a haploid parent's single haplotype (no strand to choose), "
                  << c.nest_both.load() << " carried on both parent strands, "
                  << c.nest_unreadable.load()
                  << " whose parent's chosen pair could not be read -- the last two name no"
                  << " haplotype" << std::endl;
    }
}

size_t LinkageCollector::resolve_level(size_t level, bool last, vector<PhaseCall>* phasing_out) {
    if (!model.active() || entries.empty()) {
        return 0;
    }

    // This level's entries, in append order.
    const vector<uint32_t>& this_level = entries.at_level(level);

    // The lookups below are built over the parents' keys only, so that their cost follows the
    // level rather than the genome.
    const unordered_set<size_t> parent_keys =
        level > 0 ? parent_keys_of(this_level) : unordered_set<size_t>();
    // Below the top level, sites are grouped by parent only when an earlier level was phased.
    const bool have_pins = phasing_out != nullptr && level > 0 && !phasing_out->empty();
    // The phase of each parent, rebuilt from `phasing_out` on each call, since the last call sorts
    // `phasing_out` in place.
    unordered_map<size_t, PinnedPhase> pinned_phase;
    if (have_pins) {
        pinned_phase = pinned_phases(parent_keys, *phasing_out);
    }

    // Default every site of this level to its own call, so that a site no chain decodes still has
    // a coherent genotype for a later level to clamp.
    for (uint32_t idx : this_level) {
        Entry& e = entries[idx];
        e.final_i = e.called_i;
        e.final_j = e.ploidy == 1 ? e.called_i : e.called_j;
    }

    // At the top level, decode each contig's linkage chains. Below it, decode each nested chain
    // on its own, conditioned on its parent's chosen state, so the cost grows with the number of
    // children rather than with the length of the contig.
    unordered_map<size_t, NestedPlacement> placements;
    size_t grouped_sites = 0;
    size_t grouped_groups = 0;
    vector<DecodeChain> chains;
    if (level == 0) {
        chains = top_level_chains(this_level);
    } else if (have_pins) {
        chains = parent_groups(this_level, parent_keys, pinned_phase, placements, grouped_sites,
                               grouped_groups);
    }

    vector<ChainDecode> decoded =
        decode_chains(chains, level, pinned_phase, phasing_out != nullptr);

    // Apply the results one chain at a time, in chain order, so the entries,
    // `moved_quality_by_record` and `phasing_out` do not depend on the threads. Write the
    // per-chain lines to the log in one piece, since a level can have tens of thousands of chains.
    size_t moved = 0;
    string chain_lines;
    for (size_t chain_i = 0; chain_i < chains.size(); ++chain_i) {
        const vector<size_t>& indices = chains[chain_i].sites;
        ChainDecode& d = decoded[chain_i];
        if (indices.empty() || d.live_here == 0) {
            continue;
        }
        if (level > 0) {
            chain_lines += "[vg call] linkage level " + std::to_string(level) + ": chain decodes " +
                std::to_string(indices.size()) + " sites for " + std::to_string(d.live_here) +
                " of its own, " + std::to_string(d.pinned_here) + " pinned\n";
        }
        moved += apply_chosen_genotypes(indices, d, level);
        if (phasing_out != nullptr) {
            append_phase_calls(indices, d, level, placements, *phasing_out);
        }
        // Free the applied decode.
        d = ChainDecode();
    }
    if (!chain_lines.empty()) {
#pragma omp critical (cerr)
        std::cerr << chain_lines << std::flush;
    }
    report_level(level, grouped_sites, grouped_groups);

    if (phasing_out != nullptr && last) {
        // Sort `phasing_out` into reference order for the mosaic writer, since nested sites were
        // appended after their parents' chains. Sort stably, because a site re-rendered at the
        // linkage pass has two PhaseCalls with the same record key. Readers keep the last one for
        // a key, which must be the later level's, and `phasing_out` is appended one level at a
        // time.
        std::ranges::stable_sort(*phasing_out, [](const PhaseCall& a, const PhaseCall& b) {
            if (a.contig != b.contig) {
                return a.contig < b.contig;
            }
            if (a.position != b.position) {
                return a.position < b.position;
            }
            return a.record_key < b.record_key;
        });
    }
    return moved;
}

}
