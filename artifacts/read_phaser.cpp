#include <omp.h>

#include "read_phaser.hpp"
#include "read_likelihood_caller.hpp"

namespace vg::multipass {

void ReadPhaser::configure(bool enable, const ReadPhasingParams& settings) {
    on = enable;
    params = settings;
}

/**
 * Reduce one record's read evidence to the heterozygous pair its phase names.
 *
 * Slot 0 of the result holds the phase's first traversal, so slot 0 is strand 0, as for the first
 * field of GT and the slot column of the anchor file.
 *
 * @return Whether `site` was filled. It is not filled for a site with no two distinct strands to
 * order, no read evidence, or no read that fits either allele.
 */
static bool pair_evidence(const StagedSite& rec, const LinkageCollector::PhaseCall& pc,
                          PhaseSite& site) {
    if (pc.ploidy != 2 || pc.trav_first < 0 || pc.trav_second < 0
        || pc.trav_first == pc.trav_second) {
        return false;
    }
    const SiteScore* score = rec.score;
    if (score == nullptr) {
        return false;
    }
    PhaseReadEvidence converted;
    const PhaseReadEvidence* pe = score->read_phasing_evidence(converted);
    if (pe == nullptr) {
        return false;
    }
    const auto a0 = (size_t)pc.trav_first;
    const auto a1 = (size_t)pc.trav_second;
    if (a0 >= pe->n_alleles || a1 >= pe->n_alleles) {
        // The phase names a traversal the evidence has no column for, so any column we read
        // would belong to another allele.
        return false;
    }
    site = reduce_to_pair(*pe, a0, a1);
    if (site.read_key.empty()) {
        return false;
    }
    // Only a het the reads establish on their own gives its reads strands: under the direct pass's
    // likelihoods, before any strand tilt or linkage, no genotype may beat the called het. A het
    // with reads on one allele would otherwise put them all on one strand, and so make the het
    // likelier at its neighbours too. Its reads still order it.
    const map<vector<int>, double>& lls =
        score->uncorrected_lls != nullptr ? *score->uncorrected_lls : score->genotype_lls;
    const auto het = lls.find(vector<int> {min(pc.trav_first, pc.trav_second),
                                           max(pc.trav_first, pc.trav_second)});
    site.gives_strands = het != lls.end()
                         && std::ranges::none_of(lls, [&](const auto& g) {
                                return g.second > het->second;
                            });
    site.record_key = rec.record_key;
    site.position = pc.position;
    site.panel_ordered = !pc.order_arbitrary;
    return true;
}

void ReadPhaser::collect_sites(
    StagedSiteTable& staged, const PhaseTable& phases,
    const unordered_map<size_t, size_t>& phase_index, vector<PhaseSite>& sites,
    const function<size_t(const string& contig, size_t phase_set)>& phase_set_id) const {
    const vector<LinkageCollector::PhaseCall>& calls = phases.calls();
    // Build the sites on several threads, a block of records at a time into each block's own
    // list. Then gather them in record order, numbering the phase sets as they are first seen.
    const vector<StagedSite*> records = staged.in_order(true);
    const size_t block_records = 4096;
    const size_t n_blocks = (records.size() + block_records - 1) / block_records;
    vector<vector<PhaseSite>> block_sites(n_blocks);
    // For each site in a block, the index in `calls` of its phase.
    vector<vector<size_t>> block_calls(n_blocks);
#pragma omp parallel for schedule(dynamic, 1)
    for (size_t b = 0; b < n_blocks; ++b) {
        const size_t end = min(records.size(), (b + 1) * block_records);
        for (size_t r = b * block_records; r < end; ++r) {
            const StagedSite& rec = *records[r];
            const auto found = phase_index.find(rec.record_key);
            if (found == phase_index.end()) {
                continue;
            }
            PhaseSite site;
            if (pair_evidence(rec, calls[found->second], site)) {
                block_sites[b].push_back(std::move(site));
                block_calls[b].push_back(found->second);
            }
        }
    }
    size_t total_sites = 0;
    for (const vector<PhaseSite>& block : block_sites) {
        total_sites += block.size();
    }
    sites.reserve(total_sites);
    for (size_t b = 0; b < n_blocks; ++b) {
        for (size_t i = 0; i < block_sites[b].size(); ++i) {
            const LinkageCollector::PhaseCall& pc = calls[block_calls[b][i]];
            block_sites[b][i].phase_set = phase_set_id(pc.contig, pc.phase_set);
            sites.push_back(std::move(block_sites[b][i]));
        }
        vector<PhaseSite>().swap(block_sites[b]);
    }
}

/**
 * List the phased sites of `staged` that are not dropped, with their parents and levels.
 *
 * A dropped chain is left out, since the sample carries neither it nor anything inside it.
 */
static vector<PhaseTable::NestedLink> nested_links(
    StagedSiteTable& staged, const unordered_map<size_t, size_t>& phase_index) {
    vector<PhaseTable::NestedLink> links;
    staged.for_each([&](const StagedSite& rec) {
        if (!rec.dropped && phase_index.contains(rec.record_key)) {
            links.emplace_back(rec.record_key, rec.placement.parent_record_key,
                               rec.placement.level);
        }
    });
    return links;
}

/// Return the guide strand that strand 0 of `pc` carries, from its alleles' assembled strands, or
/// -1 where they name no strand or the same one.
static int guide_strand_of_first(const StagedSite& site, const LinkageCollector::PhaseCall& pc) {
    if (pc.ploidy != 2 || pc.trav_first < 0 || pc.trav_first == pc.trav_second) {
        return -1;
    }
    const int first = site.assembled_strand(pc.trav_first);
    const int second = site.assembled_strand(pc.trav_second);
    if (first == second) {
        return -1;
    }
    return first >= 0 ? first : 1 - second;
}

GuideJunctions set_guide_junctions(StagedSiteTable& staged, PhaseTable& phases,
                                   const GuideFrame& frame, unordered_set<size_t>& read_flips) {
    GuideJunctions counts;
    if (frame.pairs.empty()) {
        return counts;
    }
    vector<StagedSite*> rebuilt;
    staged.for_each([&](StagedSite& site) {
        if (!site.dropped && !site.assembled_strands.empty()
            && site.guide_phase_set != std::numeric_limits<size_t>::max()) {
            rebuilt.push_back(&site);
        }
    });
    for (StagedSite* site : rebuilt) {
        for (const bool start_bound : {true, false}) {
            const unordered_map<size_t, size_t> phase_index = phases.index();
            vector<LinkageCollector::PhaseCall>& calls = phases.calls();
            const auto at = phase_index.find(site->record_key);
            if (at == phase_index.end()
                || guide_strand_of_first(*site, calls[at->second]) < 0) {
                break;
            }
            const LinkageCollector::PhaseCall& own = calls[at->second];
            // At a crossed end, the allele built for guide strand g continues the flank of g's
            // other strand.
            const ScaffoldEndVotes& votes = site->guide_ends[start_bound ? 0 : 1];
            counts.crossed += votes.is_crossed() ? 1 : 0;
            counts.no_votes += votes.straight + votes.crossed == 0 ? 1 : 0;
            const int built0 = guide_strand_of_first(*site, own);
            const int strand0 = votes.is_crossed() ? 1 - built0 : built0;
            // The site's phase set, in position order, one phase per site.
            vector<size_t> set;
            for (const auto& [key, index] : phase_index) {
                const LinkageCollector::PhaseCall& pc = calls[index];
                if (pc.contig == own.contig && pc.phase_set == own.phase_set) {
                    set.push_back(index);
                }
            }
            std::ranges::sort(set, {}, [&](size_t i) {
                return make_pair(calls[i].position, calls[i].record_key);
            });
            // Walk outwards from the bound to the first site that still calls the allele the
            // guide strand that strand 0 continues carried next to it there.
            const auto own_at = std::ranges::find(set, at->second) - set.begin();
            int swap = -1;
            size_t junction = at->second;
            for (ptrdiff_t i = own_at + (start_bound ? -1 : 1);
                 i >= 0 && i < (ptrdiff_t)set.size() && swap < 0; i += start_bound ? -1 : 1) {
                const LinkageCollector::PhaseCall& pc = calls[set[i]];
                const auto guided = frame.pairs.find(pc.record_key);
                if (pc.position == own.position || pc.ploidy != 2
                    || pc.trav_first == pc.trav_second || guided == frame.pairs.end()
                    || guided->second.phase_set != site->guide_phase_set) {
                    continue;
                }
                const int with = strand0 == 0 ? guided->second.first : guided->second.second;
                if (pc.trav_first == with) {
                    swap = 0;
                } else if (pc.trav_second == with) {
                    swap = 1;
                    junction = set[i];
                }
            }
            if (swap < 0) {
                ++counts.unusable;
                continue;
            }
            ++counts.set;
            if (swap == 0) {
                continue;
            }
            ++counts.changed;
            // Swap the side of the junction away from the start bound's neighbour: the site and
            // all past it at its start bound, and the neighbour and all past it at its end bound.
            const size_t from = start_bound ? at->second : junction;
            const auto from_at = std::ranges::find(set, from) - set.begin();
            unordered_set<size_t> flips;
            for (size_t i = from_at; i < set.size(); ++i) {
                if (calls[set[i]].ploidy == 2) {
                    flips.insert(calls[set[i]].record_key);
                }
            }
            phases.swap_strands(flips, nested_links(staged, phase_index));
            // The reads' strands are kept against the phase read phasing collected, so a site
            // swapped here is one more reversal of it.
            for (const size_t key : flips) {
                if (!read_flips.erase(key)) {
                    read_flips.insert(key);
                }
            }
        }
    }
    return counts;
}

void ReadPhaser::phase(
    StagedSiteTable& staged, PhaseTable& phases, ReadStrandTable& strands,
    const function<size_t(const string& contig, size_t phase_set)>& phase_set_id) {
    if (!on || phases.calls().empty()) {
        return;
    }
    // Re-genotyping calls this again on new genotypes, and the report describes only the phase
    // the output carries.
    counters = ReadPhasingCounters();
    const std::unordered_map<size_t, size_t> phase_index = phases.index();

    // Keep the sites in `strands`, since re-genotyping uses them.
    vector<PhaseSite>& sites = strands.sites();
    sites.clear();
    collect_sites(staged, phases, phase_index, sites, phase_set_id);
    if (sites.empty()) {
        return;
    }

    strands.read_ordered().clear();
    strands.flips() = read_phase_flips(sites, params, counters, &strands.read_ordered());
    strands.run_correlations() = RunCorrelationTable(sites);

    // Block records spell the phase in their ALTs, so swapping a nested site can change the
    // allele numbers in its GT.
    counters.strands_rederived += phases.swap_strands(strands.flips(),
                                                      nested_links(staged, phase_index));
    report();
}

void ReadPhaser::report() const {
    const ReadPhasingCounters& c = counters;
    cerr << "[vg call] read phasing: " << c.sites << " het sites, " << c.reliable
         << " reliable, " << c.chains << " blocks, " << c.breaks << " chain breaks ("
         << c.breaks_no_reads << " with no spanning read), " << c.hung
         << " sites hung off the chain (" << c.hung_no_reads << " with no read), " << c.flipped
         << " re-phased against the panel, " << c.strands_rederived
         << " nested strands carried with their parent" << endl;
    if (c.demoted_incoherent > 0) {
        cerr << "[vg call] read phasing: " << c.demoted_incoherent
             << " sites demoted for low phase coherence over " << c.coherence_rounds_run
             << " rounds";
        if (c.coherence_unconverged) {
            cerr << " -- " << c.coherence_unconverged
                 << " chains were STILL demoting at the round cap, so their chain is not"
                    " a coherent fixed point";
        } else {
            cerr << " (every chain reached a coherent fixed point)";
        }
        cerr << endl;
    }
    cerr << "[vg call] panel phase against the reads: " << c.panel_pairs_reversed << " of "
         << c.panel_pairs << " pairs of neighbouring panel-ordered sites in one piece reversed";
    if (c.panel.fitted) {
        cerr << "; it switches once per " << 1.0 / c.panel.switch_rate << " bases and flips "
             << c.panel.flip_rate << " of sites" << endl;
    } else {
        cerr << "; too few to fit its error rates" << endl;
    }
}

}
