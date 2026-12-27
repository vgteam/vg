#include "pass_reports.hpp"

#include <iostream>
#include <map>

/** \file
 * Implements the reports of the passes.
 */

namespace vg::multipass {

/// Count the bytes of a map of genotype likelihoods, with an estimate of 48 bytes per map node.
static size_t gl_bytes(const map<vector<int>, double>& gl) {
    size_t n = 0;
    for (const auto& kv : gl) {
        n += 48 + kv.first.capacity() * sizeof(int) + sizeof(double);
    }
    return n;
}

/// Add the memory that the read-likelihood score of a staged site keeps to the totals.
static void measure_score(const SiteScore& rl, size_t& bytes, size_t& gls) {
    for (const auto& kv : rl.genotype_lls) {
        ++gls;
        bytes += 48 + kv.first.capacity() * sizeof(int) + sizeof(double);
    }
    if (rl.anchor_evidence != nullptr) {
        bytes += rl.anchor_evidence->bytes();
    }
    if (rl.phase_evidence != nullptr) {
        bytes += rl.phase_evidence->bytes();
    }
    if (rl.uncorrected_lls != nullptr) {
        bytes += gl_bytes(*rl.uncorrected_lls);
    }
    bytes += rl.scored_traversals.capacity() * sizeof(Traversal)
             + rl.allele_support.capacity() * sizeof(double);
    if (rl.alt_ploidy_info != nullptr) {
        const auto& alt = *rl.alt_ploidy_info;
        bytes += alt.scored_traversals.capacity() * sizeof(Traversal)
                 + alt.allele_support.capacity() * sizeof(double);
        if (alt.uncorrected_lls != nullptr) {
            bytes += gl_bytes(*alt.uncorrected_lls);
        }
        for (const auto& kv : alt.genotype_lls) {
            ++gls;
            bytes += 48 + kv.first.capacity() * sizeof(int) + sizeof(double);
        }
    }
}

/// Add the memory that a staged site keeps to the totals.
static void measure_staged(const StagedSite& rec, size_t& bytes, size_t& visits, size_t& gls) {
    bytes += sizeof(StagedSite) + rec.reference.path_name.capacity()
             + rec.genotype.capacity() * sizeof(int)
             + (rec.panel_cache ? rec.panel_cache->capacity() * sizeof(int) : 0);
    bytes += rec.alleles.walks.capacity() * sizeof(Traversal);
    for (const Traversal& t : rec.alleles.walks) {
        visits += t.size();
        bytes += t.capacity() * sizeof(handle_t);
    }
    bytes += rec.children.chains.capacity() * sizeof(ChildChain)
             + rec.children.entries.capacity() * sizeof(rec.children.entries[0]);
    if (rec.score != nullptr) {
        measure_score(*rec.score, bytes, gls);
    }
}

void report_descent(const DescentCounters& descent_counters) {
    size_t total = 0;
    for (int d = 0; d < 16; ++d) {
        total += descent_counters.depth_hist[d].load();
    }
    if (total == 0) {
        // Nested descent did not run.
        return;
    }
    cerr << "[vg call] descent depth:";
    for (int d = 1; d < 16; ++d) {
        size_t n = descent_counters.depth_hist[d].load();
        if (n > 0) {
            cerr << " " << d << "=" << n;
        }
    }
    cerr << " (" << total << " child calls)" << endl;
    if (descent_counters.child_multi_crossing.load() > 0) {
        cerr << "[vg call] descent: " << descent_counters.child_multi_crossing.load()
             << " children a called traversal enters more than once; visits after the first are"
             << " masked, so each contributes one copy and its first crossing's distance" << endl;
    }
    cerr << "[vg call] descent skipped: " << descent_counters.skipped_no_copy.load()
         << " children no called allele reaches, " << descent_counters.skipped_no_ref.load()
         << " with no reference path through them" << endl;
    if (descent_counters.off_reference.load() > 0 || descent_counters.no_ref_recorded.load() > 0) {
        cerr << "[vg call] off-reference nested: " << descent_counters.off_reference.load()
             << " chains the reference does not cross were descended into, "
             << descent_counters.no_ref_recorded.load() << " recorded into the linkage layer with no line;"
             << " copies 0/1/2 = " << descent_counters.no_ref_copies[0].load() << "/"
             << descent_counters.no_ref_copies[1].load() << "/" << descent_counters.no_ref_copies[2].load() << endl;
    }
}

void report_linkage_pass(StagedSiteTable& staged_sites, const ReadStrandTable& read_strands,
                         const GenotypeLinker::PassCounts& counts) {
    const vector<StagedSite>& pending = staged_sites.nested();
    // Walk the objects in parallel. The totals are sums, so they do not depend on how the walk is
    // split.
    size_t retained_bytes = 0;
    size_t retained_visits = 0;
    size_t retained_gls = 0;
#pragma omp parallel reduction(+ : retained_bytes, retained_visits, retained_gls)
    {
        for (size_t q = 0; q < staged_sites.queue_count(); ++q) {
            const vector<StagedSite>& queue = staged_sites.queue(q);
#pragma omp for schedule(dynamic, 4096) nowait
            for (size_t r = 0; r < queue.size(); ++r) {
                measure_staged(queue[r], retained_bytes, retained_visits, retained_gls);
            }
        }
#pragma omp for schedule(dynamic, 4096) nowait
        for (size_t r = 0; r < pending.size(); ++r) {
            measure_staged(pending[r], retained_bytes, retained_visits, retained_gls);
        }
    }
    // Add the read-phasing evidence.
    for (const PhaseSite& ps : read_strands.sites()) {
        retained_bytes += sizeof(PhaseSite) + ps.read_key.capacity() * sizeof(uint64_t)
                          + ps.q0.capacity() * sizeof(float) + ps.c.capacity() * sizeof(float);
    }
    retained_bytes += read_strands.flips().size() * (sizeof(size_t) + 16);
    // The sites the linkage pass will not revise are the top-level ones, and the children that
    // RecurseOnFail reaches without a ploidy override.
    cerr << "[vg call] retained for rendering: " << staged_sites.queued_count()
         << " snarls the linkage pass will not revise, plus " << pending.size()
         << " nested chains; " << (retained_bytes / (1024.0 * 1024.0)) << " MB over "
         << retained_visits << " traversal visits and " << retained_gls
         << " genotype likelihoods" << endl;
    cerr << "[vg call] linkage pass exits: " << counts.no_crossing
         << " dropped because no parent candidate crosses them, " << counts.no_chosen
         << " whose parent's chosen pair could not be read, " << counts.unrenderable
         << " unrenderable so left unrevised, " << counts.ploidy_unscored
         << " stranded at a ploidy the direct pass never scored" << endl;
    cerr << "[vg call] single direct pass: " << pending.size() << " nested chains retained over "
         << (counts.levels + 1) << " levels; " << counts.revised << " revised, "
         << counts.gained << " reachable only under the chosen parent, " << counts.retracted
         << " retracted";
    if (counts.unspecifiable > 0) {
        cerr << ", " << counts.unspecifiable << " dropped from the layer because the site's "
             << "compact allele space could not be built";
    }
    cerr << endl;
}

void report_phasing(const vector<LinkageCollector::PhaseCall>& calls,
                    const unordered_set<size_t>& emitted_records) {
    size_t unexplained = 0;
    size_t order_arbitrary = 0;
    // Count the phased sites, separating those that became records from those that did not.
    size_t phased_unwritten = 0;
    for (const LinkageCollector::PhaseCall& pc : calls) {
        if (emitted_records.count(pc.record_key) == 0) {
            // Phased, since its children take their strand from it, but not a record, so it is kept
            // out of the mosaic and the record counts.
            ++phased_unwritten;
            continue;
        }
        // Count only the strands a site has. A haploid site has one strand and an empty slot, and
        // the empty slot can be either: a haploid contig fills the first slot, while a nested site
        // on its parent's second strand fills the second.
        const bool first_unexplained = pc.hap_first == LinkageModel::NO_HAPLOTYPE;
        const bool second_unexplained = pc.hap_second == LinkageModel::NO_HAPLOTYPE;
        if (pc.ploidy == 1 ? (first_unexplained && second_unexplained)
                           : (first_unexplained || second_unexplained)) {
            ++unexplained;
        }
        if (pc.order_arbitrary) {
            ++order_arbitrary;
        }
    }
    // At sites where a strand names no panel haplotype, the phase across them rests on the
    // transitions alone.
    cerr << "[vg call] phasing: " << (calls.size() - phased_unwritten)
         << " sites phased, " << unexplained
         << " with a strand the panel does not explain" << endl;
    if (phased_unwritten > 0) {
        // Sites that wrote no VCF line but are phased. A parent whose alleles differ only inside
        // its children is written as the reference and has no line, and its children still need
        // to know which of its strands carries the chain.
        cerr << "[vg call] phasing: " << phased_unwritten
             << " collapsed sites phased with no line of their own, so their children can"
             << " inherit a strand" << endl;
    }
    if (order_arbitrary > 0) {
        // Heterozygous sites where no panel haplotype on either strand carries either called
        // allele. The record is still phased and in the phase set, but its order came from
        // sorting the pair, so it is arbitrary.
        cerr << "[vg call] phasing: " << order_arbitrary
             << " heterozygous sites carry an allele order the panel does not determine"
             << endl;
    }
}

}
