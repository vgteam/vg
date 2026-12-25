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
    const SiteScore* score = rec.score.get();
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
    // A pinned genotype is not one the reads established.
    site.gives_strands = !score->pinned && het != lls.end()
                         && std::ranges::none_of(lls, [&](const auto& g) {
                                return g.second > het->second;
                            });
    site.record_key = rec.record_key;
    site.position = pc.position;
    site.panel_ordered = !pc.order_arbitrary;
    site.assembled = rec.has_assembled_alleles();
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

/// The reads at one junction whose strand at the site agrees with their strand at the sites
/// outside it, in the phase the passes gave, and those whose strand does not.
struct JunctionReads {
    size_t with = 0;
    size_t against = 0;
};

/**
 * Count the reads of the site `site` that have evidence there and at a site of `sites` in its
 * phase set on one side of it (`before`, or after, by position, other than those `inside` it). A
 * read takes the strand its probability of slot 0 favours, in the phase the passes gave (the
 * collected order, reversed at `flips`), and is with the passes where its strand at the site is
 * its strand at the most of those outside sites.
 */
static JunctionReads junction_reads(const vector<PhaseSite>& sites, const PhaseSite* site,
                                    bool before, const unordered_set<size_t>& flips,
                                    const function<bool(size_t)>& inside) {
    JunctionReads counted;
    if (site == nullptr) {
        return counted;
    }
    auto strand = [&](const PhaseSite& at, size_t i) {
        return at.q0[i] == 0.5f ? -1 : ((at.q0[i] > 0.5f ? 0 : 1) ^ (int)flips.contains(at.record_key));
    };
    unordered_map<uint64_t, int> own;
    for (size_t i = 0; i < site->read_key.size(); ++i) {
        if (const int s = strand(*site, i); s >= 0) {
            own[site->read_key[i]] = s;
        }
    }
    // Each read's votes outside: how many sites put it on strand 0 and on strand 1.
    unordered_map<uint64_t, array<size_t, 2>> outside;
    for (const PhaseSite& other : sites) {
        if (other.phase_set != site->phase_set || &other == site || inside(other.record_key)
            || (before ? other.position >= site->position : other.position <= site->position)) {
            continue;
        }
        for (size_t i = 0; i < other.read_key.size(); ++i) {
            const int s = strand(other, i);
            if (s >= 0 && own.contains(other.read_key[i])) {
                ++outside[other.read_key[i]][s];
            }
        }
    }
    for (const auto& [read, votes] : outside) {
        const int majority = votes[0] > votes[1] ? 0 : votes[1] > votes[0] ? 1 : -1;
        if (majority >= 0) {
            (majority == own.at(read) ? counted.with : counted.against) += 1;
        }
    }
    return counted;
}

AssembledJunctions report_assembled_junctions(StagedSiteTable& staged, const PhaseTable& phases,
                                              const ReadStrandTable& strands, ostream& out) {
    AssembledJunctions counts;
    vector<const StagedSite*> assembled;
    unordered_map<size_t, size_t> parent_of;
    staged.for_each([&](StagedSite& site) {
        parent_of[site.record_key] = site.placement.parent_record_key;
        if (!site.dropped && site.has_assembled_alleles()) {
            assembled.push_back(&site);
        }
    });
    if (assembled.empty()) {
        return counts;
    }
    unordered_map<size_t, const PhaseSite*> evidence;
    for (const PhaseSite& ps : strands.sites()) {
        evidence[ps.record_key] = &ps;
    }
    const unordered_map<size_t, size_t> phase_index = phases.index();
    for (const StagedSite* site : assembled) {
        // Only a heterozygous diploid site has a phase to join to its flanks.
        const auto at = phase_index.find(site->record_key);
        if (at == phase_index.end()) {
            continue;
        }
        const LinkageCollector::PhaseCall& own = phases.calls()[at->second];
        if (own.ploidy != 2 || own.trav_first < 0 || own.trav_first == own.trav_second) {
            continue;
        }
        // Whether a record is the site or lies inside it.
        auto inside = [&](size_t key) {
            for (size_t up_from = key, steps = 0; steps < parent_of.size(); ++steps) {
                if (up_from == site->record_key) {
                    return true;
                }
                const auto up = parent_of.find(up_from);
                if (up == parent_of.end() || up->second == up_from) {
                    return false;
                }
                up_from = up->second;
            }
            return false;
        };
        const auto found = evidence.find(site->record_key);
        const PhaseSite* ps = found == evidence.end() ? nullptr : found->second;
        for (const bool start_bound : {true, false}) {
            const JunctionReads reads =
                junction_reads(strands.sites(), ps, start_bound, strands.flips(), inside);
            const bool linked = reads.with + reads.against > 0;
            ++(linked ? counts.linked : counts.unlinked);
            out << "[vg call] assembly unit site " << site->id << " "
                << (start_bound ? "left" : "right") << " junction: reads: ";
            if (ps != nullptr) {
                out << reads.with << " with, " << reads.against
                    << " against the passes' phase (site reliability " << ps->reliability
                    << (ps->gives_strands ? ", gives strands, " : ", gives no strands, ")
                    << (ps->chain_state == PhaseSite::ON_CHAIN ? "on the chain"
                        : ps->chain_state == PhaseSite::INCOHERENT
                            ? "removed from the chain as incoherent"
                            : "off the chain")
                    << ")";
            } else {
                out << "none, the site has no read phasing evidence";
            }
            if (!linked) {
                out << "; no read links this junction; the phase across it is not from reads";
            }
            out << endl;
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
