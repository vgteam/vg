#include <algorithm>
#include <cmath>
#include <limits>
#include <set>

#include <omp.h>

#include "record_renderer.hpp"
#include "read_likelihood_caller.hpp"

namespace vg::multipass {

RecordRenderer::RecordRenderer(const PhaseTable& phases, const ReadStrandTable& strands,
                               const GenotypeLinker& linker, AnchorCollector& anchors,
                               FillAnchors& fill) :
    phases(phases), strands(strands), linker(linker), anchors(anchors), fill(fill) {
    // Nothing to do
}

double RecordRenderer::anchor_gqn(const StagedSite& rec, const vector<int>& chosen,
                                  const vector<int>& written, const LinkageCollector* model) {
    const SiteScore* score = rec.score;
    // The value of the direct pass, with -1, which means there was no gap to normalise, turned
    // into NaN, so that it stays apart from the signed range [-1, 1].
    const double direct_value = (score == nullptr || score->gq_fraction < 0.0)
        ? std::numeric_limits<double>::quiet_NaN()
        : score->gq_fraction;
    const double blank = std::numeric_limits<double>::quiet_NaN();
    if (model == nullptr) {
        return direct_value;
    }
    const auto& moved = model->moved_quality();
    const auto found = moved.find(rec.record_key);
    if (found == moved.end()) {
        // The linkage model left the call alone, so the value of the direct pass still holds.
        return direct_value;
    }
    // The model changed the call, so the value of the direct pass describes the wrong genotype.
    // Any failure below gives NaN.
    if (score == nullptr || score->genotype_lls.empty()) {
        return blank;
    }
    // Divide the margin by the achievable gap of the direct pass and multiply it by its explained
    // share, so that it agrees with GQN in the VCF.
    const LinkageCollector::DirectQuality& direct = found->second.direct;
    if (!(direct.achievable_gap > 0.0)) {
        return blank;
    }
    const double achievable_phred = 10.0 * direct.achievable_gap / log(10.0);

    // Use the chosen genotype. `rec.genotype` is the call of the direct pass, which the reads
    // prefer, so its margin would have the wrong sign.
    vector<int> called = chosen;
    std::ranges::sort(called);
    const auto mine = score->genotype_lls.find(called);
    if (mine == score->genotype_lls.end()) {
        return blank;
    }
    // Compare only with genotypes over the written alleles, as GL in the VCF does. Without a line,
    // those would be the reference traversal and the traversals the chosen genotype names.
    set<int> emitted(written.begin(), written.end());
    if (written.empty()) {
        emitted.insert(called.begin(), called.end());
        if (rec.alleles.ref_allele >= 0) {
            emitted.insert(rec.alleles.ref_allele);
        }
    }
    double best_other = -numeric_limits<double>::infinity();
    for (const auto& [other, ll] : score->genotype_lls) {
        if (other == called) {
            continue;
        }
        bool all_emitted = true;
        for (int a : other) {
            if (!emitted.contains(a)) {
                all_emitted = false;
                break;
            }
        }
        if (all_emitted) {
            best_other = max(best_other, ll);
        }
    }
    if (!std::isfinite(best_other)) {
        return blank;
    }
    // Nats to phred, matching the VCF's GL, which is log10.
    const double margin_phred = 10.0 * (mine->second - best_other) / log(10.0);
    return min(1.0, max(-1.0, margin_phred / achievable_phred * direct.explained_share));
}

void RecordRenderer::mark_fill_points(const StagedSite& rec, const vector<int>& genotype) const {
    const vector<Traversal>& walks = rec.alleles.walks;
    if (!fill.is_enabled() || genotype.empty()
        || !std::ranges::all_of(genotype, [&](int a) { return a >= 0 && (size_t)a < walks.size(); })) {
        // A star or missing allele has no walk, so no point can be put on a strand.
        return;
    }
    const vector<int> ordered = phases.phase_ordered_genotype(rec.record_key, genotype);
    for (const auto& [allele, bits] :
         fill_marks_of_call(ordered, phases.nested_strand(rec.record_key, genotype),
                            rec.placement.level > 0)) {
        fill.mark_walk(rec.net, walks[allele], bits);
    }
}

void RecordRenderer::collect_anchors(const StagedSite& rec, const vector<int>& genotype,
                                     const WrittenAlleles& written) const {
    // Mark first: a site with no evidence of its own still has called walks.
    mark_fill_points(rec, genotype);
    if (rec.call_info == nullptr) {
        return;
    }
    const SiteScore* score = rec.score;
    if (score == nullptr || score->anchor_evidence == nullptr) {
        // The genotype came from a parent, or the run uses another caller, so there are no
        // per-read responsibilities to collect anchors from.
        return;
    }
    // Each called traversal that the line spells from another traversal, with that traversal.
    // Two called traversals that spell one sequence share a VCF allele, and a traversal that is
    // symbolically the reference is allele 0, so the line's GT can be 1|1 or 0|1 where the
    // genotype names two other traversals.
    vector<pair<int, int>> written_as;
    if (!written.traversals.empty() && written.genotype.size() == genotype.size()) {
        for (size_t i = 0; i < genotype.size(); ++i) {
            const int allele = written.genotype[i];
            if (allele >= 0 && (size_t)allele < written.traversals.size()
                && written.traversals[allele] >= 0 && written.traversals[allele] != genotype[i]) {
                written_as.emplace_back(genotype[i], written.traversals[allele]);
            }
        }
    }
    auto as_written = [&](int trav) {
        for (const auto& [from, to] : written_as) {
            if (from == trav) {
                return to;
            }
        }
        return trav;
    };
    // The phase table orders the called traversals, so order them before renaming them.
    vector<int> ordered = phases.phase_ordered_genotype(rec.record_key, genotype);
    std::ranges::transform(ordered, ordered.begin(), as_written);
    vector<int> called = genotype;
    std::ranges::transform(called, called.begin(), as_written);
    const AnchorCall call{std::move(ordered), phases.haploid_slot(rec.record_key, genotype),
                          anchor_gqn(rec, called, written.traversals, linker.collector()),
                          score->explained_share};
    const bool leaf = anchors.wants_leaf_test() ? rec.is_leaf() : true;
    if (written_as.empty()) {
        anchors.collect(*score->anchor_evidence, call, rec.id, leaf, strands, rec.record_key);
    } else {
        anchors.collect(pool_written_alleles(*score->anchor_evidence, written_as), call, rec.id,
                        leaf, strands, rec.record_key);
    }
}

void RecordRenderer::hand_off(StagedSiteTable& staged, bool show_progress) const {
    if (!staged.active()) {
        return;
    }
    const vector<StagedSite>& pending = staged.nested();
    // Collect anchors for the chains that get no line. Those are the chains whose variation the ALT
    // of an enclosing block already spells, and the chains with no reference path, whose anchors
    // are placed by node ID. The anchor writer sorts every anchor before writing, so the chains can
    // be done on several threads.
#pragma omp parallel for schedule(dynamic, 256)
    for (size_t i = 0; i < pending.size(); ++i) {
        const StagedSite& pr = pending[i];
        if (anchors.is_enabled() && !pr.dropped
            && (pr.placement.reported_inline || pr.reference.no_reference)) {
            collect_anchors(pr, linker.chosen_genotype(pr), WrittenAlleles());
        }
    }
    // Hand the other chains to the render queues, so that nested and top-level records are
    // written in one place from their chosen genotypes.
    const StagedSiteTable::HandOff held = staged.hand_off();
    if (held.inline_unrendered > 0 && show_progress) {
        cerr << "[vg call] block emission: " << held.inline_unrendered
             << " chains genotyped, recorded and phased, but left unrendered because an enclosing"
             << " block's ALT already spells them out" << endl;
    }
    if (held.no_ref_unrendered > 0 && show_progress) {
        cerr << "[vg call] off-reference nested: " << held.no_ref_unrendered
             << " chains chosen and left unrendered, having no reference position to write" << endl;
    }
}

void RecordRenderer::render(StagedSiteTable& staged, const LineWriter& write_line,
                            bool show_progress, const function<void()>& before_lines,
                            const function<size_t(const StagedSite&)>& level) const {
    hand_off(staged, show_progress);
    if (!staged.active()) {
        return;
    }
    if (before_lines) {
        before_lines();
    }
    const size_t n_threads = staged.queue_count();
    size_t levels = 1;
    for (size_t t = 0; level && t < n_threads; ++t) {
        for (const StagedSite& rec : staged.queue(t)) {
            levels = std::max(levels, level(rec) + 1);
        }
    }
    for (size_t at = 0; at < levels; ++at) {
#pragma omp parallel for schedule(dynamic, 1)
        for (size_t t = 0; t < n_threads; ++t) {
            for (StagedSite& rec : staged.queue(t)) {
                if (level && level(rec) != at) {
                    continue;
                }
                // Write the line from the genotype the linkage model chose, so that the ALT list,
                // QUAL, AD, GL and GQI agree with the call. It stays sorted, since the line is built
                // from its order, and the anchors put it in phase order themselves.
                vector<int> genotype = linker.chosen_genotype(rec);
                const WrittenAlleles written = write_line(rec, genotype);
                // Collect the anchors after the line, so that they follow the alleles it numbered.
                if (anchors.is_enabled()) {
                    collect_anchors(rec, genotype, written);
                }
            }
        }
    }
    if (show_progress) {
        cerr << "[vg call] rendered " << staged.queued_count()
             << " retained records after the direct pass" << endl;
    }
}

}
