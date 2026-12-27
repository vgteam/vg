#include "site_anchors.hpp"
#include "read_phasing.hpp"
#include "read_strands.hpp"
#include "../src/utility.hpp"

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <functional>
#include <optional>
#include <string_view>
#include <unordered_map>
#include <utility>
#include <vector>

namespace vg {

using namespace std;

/// Return whether every allele of a genotype is one of the site's candidate traversals.
///
/// A star or missing allele has no traversal to assign reads to.
static bool genotype_has_traversals(const vector<int>& genotype, size_t n_alleles) {
    return std::ranges::all_of(genotype, [n_alleles](int a) {
        return a >= 0 && (size_t)a < n_alleles;
    });
}

/// Return whether every allele of a genotype is the same one, as in a homozygote or a haploid.
static bool all_alleles_equal(const vector<int>& genotype) {
    return std::ranges::all_of(genotype, [&genotype](int a) { return a == genotype[0]; });
}

/**
 * Return whether a diploid homozygous site's reads divide confidently between the two strands.
 *
 * A read counts when it crosses a pin and its strand log-odds are at least `params.phase_min` in
 * size. Each strand needs at least `params.phase_min_side` such reads.
 */
static bool reads_divide_by_strand(const AnchorSiteEvidence& evidence,
                                   const vector<double>& read_strand, const AnchorParams& params) {
    size_t side0 = 0;
    size_t side1 = 0;
    for (size_t r = 0; r < evidence.reads.size(); ++r) {
        if (!evidence.reads[r].start_pin.placed() && !evidence.reads[r].end_pin.placed()) {
            continue;
        }
        const double lo = read_strand[r];
        // NaN is a strand from another phase set, and 0 is no strand log-odds at all. Neither is
        // evidence for strand 1, though the `lo > 0.0` test below would count a 0 there.
        if (std::isnan(lo) || lo == 0.0 || std::abs(lo) < params.phase_min) {
            continue;
        }
        if (lo > 0.0) {
            ++side0;
        } else {
            ++side1;
        }
    }
    return side0 >= params.phase_min_side && side1 >= params.phase_min_side;
}

/**
 * Return whether to split a homozygous site into two slots, one for each strand, and count the
 * decision.
 *
 * Only a diploid site with the strand log-odds of all its reads is considered, and only under
 * `params.hom_split`.
 */
static bool split_homozygote(const AnchorSiteEvidence& evidence, const vector<int>& genotype,
                             const vector<double>* read_strand, const AnchorParams& params,
                             AnchorCounters& counters) {
    if (!params.hom_split || genotype.size() != 2 || read_strand == nullptr
        || read_strand->size() != evidence.reads.size()) {
        return false;
    }
    if (reads_divide_by_strand(evidence, *read_strand, params)) {
        ++counters.hom_split;
        return true;
    }
    ++counters.hom_unsplit;
    return false;
}

/// Count the reads of a site that share a name with another of its reads, which the file cannot
/// tell apart.
static void count_shared_names(const vector<AnchorRead>& reads, AnchorCounters& counters) {
    unordered_map<uint32_t, size_t> name_count;
    name_count.reserve(reads.size() * 2);
    for (const AnchorRead& read : reads) {
        ++name_count[read.read];
    }
    for (const auto& [name, count] : name_count) {
        if (count > 1) {
            counters.shared_name += count;
        }
    }
}

/// The two anchors of one slot of a site, filled as reads are placed.
struct SlotAnchors {
    /// The anchor at the start pin.
    AnchorWriter::Anchor start;
    /// The anchor at the end pin.
    AnchorWriter::Anchor end;
    /// The number of reads placed in the slot that cross the end pin but not the start pin.
    ///
    /// Counted per slot rather than per site, since anchors are written and filtered by
    /// `min_reads` per slot. See AnchorParams::end_pin_min_new.
    size_t new_at_end = 0;
};

/// The slot a read joins, with the responsibilities its confidence comes from.
struct SlotChoice {
    /// The slot.
    size_t slot = 0;
    /// The untilted responsibility of the slot's allele for the read.
    double resp = 0.0;
    /// The sum of the read's untilted responsibilities, the mismapping outcome included.
    double total = 0.0;
    /// The read's phred-scaled confidence in the slot, from its share `resp / total`.
    double score = 0.0;
};

/**
 * Choose the slot of a read at a homozygous site split by strand, or return nothing to drop the
 * read.
 *
 * Both slots spell the same allele, so the responsibilities cannot choose between them, and the
 * read's strand log-odds `lo` decide instead. The read's share is computed over the site's one
 * distinct allele rather than over the two slots. So a read's confidence, and with it
 * `min_read_score` and the reliability column, mean the same at split sites as elsewhere.
 */
static std::optional<SlotChoice> choose_split_slot(const AnchorSiteEvidence& evidence, size_t r,
                                                   int allele, double lo, AnchorCounters& counters) {
    const AnchorRead& read = evidence.reads[r];
    SlotChoice choice;
    if (std::isnan(lo)) {
        // The read has a strand only in another phase set, or in more than one, and phase sets
        // number their strands independently. Where the read also crosses a heterozygous site of
        // this phase set, a coin would contradict the slot that site's allele gives it half the
        // time. Elsewhere a coin would join two phase sets that the phasing left apart.
        ++counters.hom_split_no_opinion;
        return std::nullopt;
    }
    if (lo == 0.0) {
        // The read reached no other phased site, or none whose alleles it can tell apart. Either
        // slot spells its allele, so place it by a hash of its name. The read then gets the same
        // slot at every site and both pins, so it stays on one strand.
        ++counters.hom_split_no_opinion;
        ++counters.hom_split_coin;
        choice.slot = (size_t)(std::hash<string_view>{}(read_names().name(read.read)) & 1ULL);
    } else {
        choice.slot = lo > 0.0 ? 0 : 1;
    }
    const auto mismap = (double)read.mismap;
    choice.resp = (1.0 - mismap) * (double)evidence.rel_at(r, (size_t)allele);
    choice.total = mismap + choice.resp;
    return choice;
}

/**
 * Choose the slot of a read from its allele match, tilted by its strand log-odds as `params` say.
 *
 * Under `params.phase_hets` the disfavoured slot's weight is multiplied by exp(-|strand|). This
 * gives the weights `phase_aware_correction` uses in re-genotyping, without overflow. The read's
 * confidence comes from the untilted responsibilities. The confidence feeds the reliability, which
 * measures whether the site's own reads tell its alleles apart, so the strand log-odds must not
 * enter it.
 *
 * @param strand The read's strand log-odds, or 0 where they cannot be used here.
 */
static SlotChoice choose_allele_slot(const AnchorSiteEvidence& evidence, size_t r,
                                     const vector<int>& slot_allele, const vector<double>& weight,
                                     double strand, const AnchorParams& params,
                                     AnchorCounters& counters) {
    const auto mismap = (double)evidence.reads[r].mismap;
    const bool has_opinion = strand != 0.0;
    // The slot whose weight is tilted down, or none, and the factor applied to it.
    size_t disfavoured = slot_allele.size();
    double tilt = 1.0;
    if (params.phase_hets && has_opinion) {
        tilt = std::exp(-std::abs(strand));
        disfavoured = strand > 0.0 ? 1 : 0;
        ++counters.het_phase_tilted;
    }
    SlotChoice choice;
    choice.total = mismap;
    double best_resp = -1.0;
    for (size_t i = 0; i < slot_allele.size(); ++i) {
        const auto rel = (double)evidence.rel_at(r, (size_t)slot_allele[i]);
        const double plain = (1.0 - mismap) * weight[i] * rel;
        const double tilted_weight = i == disfavoured ? weight[i] * tilt : weight[i];
        const double resp = (1.0 - mismap) * tilted_weight * rel;
        choice.total += plain;
        // Break ties on the allele, not on the slot. `slot_allele` is in phase order, which read
        // phasing can change, and the division of reads must not depend on the phase. A tie is
        // the same `rel` value for both alleles, so it is exact.
        if (resp > best_resp
            || (resp == best_resp && slot_allele[i] < slot_allele[choice.slot])) {
            best_resp = resp;
            choice.resp = plain;
            choice.slot = i;
        }
    }
    return choice;
}

/// Return whether a read fits a called allele at least as well as it fits every candidate
/// allele.
static bool called_allele_fits_best(const AnchorSiteEvidence& evidence, size_t r,
                                    const vector<int>& slot_allele) {
    double row_best = 0.0;
    for (size_t a = 0; a < evidence.n_alleles; ++a) {
        row_best = max(row_best, (double)evidence.rel_at(r, a));
    }
    bool called_is_best = false;
    for (int allele : slot_allele) {
        if ((double)evidence.rel_at(r, (size_t)allele) >= row_best) {
            called_is_best = true;
        }
    }
    return called_is_best;
}

/// Return the phred-scaled confidence of a read whose slot has `share` of its responsibility, or
/// 99 when the share is whole.
static double share_confidence(double share) {
    double score = 99.0;
    if (share < 1.0) {
        score = -10.0 * log10(1.0 - share);
    }
    return score;
}

/**
 * A judge that decides which slot of a site each read joins, and how confident the read is there.
 *
 * At a homozygous site split by strand, the strand log-odds of the read decide. Elsewhere the
 * allele match decides, tilted by the strand log-odds as the parameters say. The judge turns away
 * a read that fits no called allele, or that fits an uncalled allele better unless
 * `AnchorParams::keep_off_call`, or whose confidence is below `AnchorParams::min_read_score`.
 */
class SlotJudge {
public:
    /**
     * Make a judge for one site.
     *
     * @param slot_allele The allele each slot holds.
     * @param weight The allele-length weight of each slot.
     * @param read_strand Each read's strand log-odds, or null. Must be present when
     * `phase_split` is true.
     * @param phase_split Whether the site is a homozygote split by strand.
     */
    SlotJudge(const AnchorSiteEvidence& evidence, const vector<int>& slot_allele,
              const vector<double>& weight, const vector<double>* read_strand, bool phase_split,
              const AnchorParams& params, AnchorCounters& counters)
        : evidence(evidence), slot_allele(slot_allele), weight(weight), read_strand(read_strand),
          phase_split(phase_split),
          tiltable(read_strand != nullptr && slot_allele.size() == 2
                   && read_strand->size() == evidence.reads.size()
                   && slot_allele[0] != slot_allele[1]),
          params(params), counters(counters) {}

    /// Return the slot read `r` joins and its confidence, or nothing if the read is turned away.
    std::optional<SlotChoice> judge(size_t r) const;

private:
    const AnchorSiteEvidence& evidence;
    const vector<int>& slot_allele;
    const vector<double>& weight;
    const vector<double>* read_strand;
    bool phase_split;
    /// Whether the strand log-odds can tilt a read's choice between two slots with different
    /// alleles.
    bool tiltable;
    const AnchorParams& params;
    /// Counts the reads turned away and how slots were chosen.
    AnchorCounters& counters;
};

/// Return a read's strand log-odds if they name a strand, or 0 if they are 0 or NaN.
static double strand_opinion(double lo) {
    return std::isnan(lo) ? 0.0 : lo;
}

std::optional<SlotChoice> SlotJudge::judge(size_t r) const {
    std::optional<SlotChoice> choice;
    if (phase_split) {
        choice = choose_split_slot(evidence, r, slot_allele[0], (*read_strand)[r], counters);
        if (!choice) {
            return std::nullopt;
        }
    } else {
        const double strand = tiltable ? strand_opinion((*read_strand)[r]) : 0.0;
        choice = choose_allele_slot(evidence, r, slot_allele, weight, strand, params, counters);
    }
    if (!(choice->resp > 0.0) || !(choice->total > 0.0)) {
        // The read fits no called allele at all.
        ++counters.off_call;
        return std::nullopt;
    }
    if (!called_allele_fits_best(evidence, r, slot_allele)) {
        ++counters.off_call;
        if (!params.keep_off_call) {
            return std::nullopt;
        }
    }
    choice->score = share_confidence(choice->resp / choice->total);
    if (choice->score < params.min_read_score) {
        return std::nullopt;
    }
    return choice;
}

/**
 * Add a read to the anchors of its slot, at each pin it crosses.
 *
 * @param degenerate Whether the site's two pins are one point, so that only the start anchor is
 * used.
 */
static void add_read_rows(const AnchorRead& read, float score, bool degenerate, SlotAnchors& slot,
                          AnchorCounters& counters) {
    AnchorWriter::ReadRow row;
    row.read = read.read;
    row.alignment = read.start_pin.alignment;
    row.score = score;
    if (read.start_pin.placed()) {
        row.offset = read.start_pin.offset;
        row.direction = read.start_pin.direction;
        slot.start.reads.push_back(row);
    }
    if (degenerate || !read.end_pin.placed()) {
        return;
    }
    // A read that crosses straight from the start boundary to the end boundary carries an allele
    // deleting the site's interior, so both its pins are at one read position. Keep it at the start
    // pin only, so that a read position is in at most one anchor.
    if (read.start_pin.placed() && read.end_pin.offset == read.start_pin.offset
        && read.end_pin.direction == read.start_pin.direction) {
        ++counters.coincident;
        return;
    }
    row.offset = read.end_pin.offset;
    row.direction = read.end_pin.direction;
    slot.end.reads.push_back(row);
}

/// Append the anchors of each slot that hold enough reads to `out`.
///
/// A slot's end anchor is left out where the site is degenerate, or where it has too few reads of
/// its own; see AnchorParams::end_pin_min_new.
static void emit_slot_anchors(vector<SlotAnchors>& slots, bool degenerate,
                              const AnchorParams& params, AnchorCounters& counters,
                              vector<AnchorWriter::Anchor>& out) {
    for (SlotAnchors& slot : slots) {
        if (slot.start.reads.size() >= params.min_reads) {
            out.push_back(std::move(slot.start));
        }
        bool drop_end = degenerate;
        if (!drop_end && params.end_pin_min_new > 0 && slot.new_at_end < params.end_pin_min_new) {
            drop_end = true;
            ++counters.single_pin;
        }
        if (!drop_end && slot.end.reads.size() >= params.min_reads) {
            out.push_back(std::move(slot.end));
        }
    }
}

/**
 * Set the reliability of a site's anchors, `out[begin]` onward, to the mean confidence of the
 * reads they hold.
 *
 * Reads are keyed by name, which counts a read once across both pins and slots. Paired mates also
 * count once, at the higher of their scores, as `merge_mates` keeps the more confident mate.
 */
static void set_site_reliability(vector<AnchorWriter::Anchor>& out, size_t begin) {
    // Key by the name itself, not by its index in read_names(). The scores are summed in the map's
    // iteration order, which depends on the hashes of the keys, and the last digits of a
    // floating-point sum depend on that order. The hash of a name does not depend on the order in
    // which names were numbered.
    unordered_map<string_view, float> per_read;
    for (size_t i = begin; i < out.size(); ++i) {
        for (const AnchorWriter::ReadRow& row : out[i].reads) {
            auto [entry, added] = per_read.try_emplace(read_names().name(row.read), row.score);
            if (!added && row.score > entry->second) {
                entry->second = row.score;
            }
        }
    }
    double sum = 0.0;
    for (const auto& [name, score] : per_read) {
        sum += (double)score;
    }
    const double site_reliability = per_read.empty() ? -1.0 : sum / (double)per_read.size();
    for (size_t i = begin; i < out.size(); ++i) {
        out[i].reliability = site_reliability;
    }
}

/// Return whether a site's two pins are one point, as for a snarl whose two boundaries are the
/// same node, or an insertion with no repeat tract.
static bool pins_coincide(const AnchorSiteEvidence& evidence) {
    return evidence.start_node == evidence.end_node
           && (!evidence.inside_node || evidence.start_pin == evidence.end_pin);
}

/**
 * Make the empty anchors of each slot of a site.
 *
 * @param first_slot The slot number of the first slot.
 * @param site_anchor An anchor with the fields every anchor of the site shares.
 */
static vector<SlotAnchors> make_slot_anchors(const AnchorSiteEvidence& evidence,
                                             const vector<int>& slot_allele, int first_slot,
                                             const AnchorWriter::Anchor& site_anchor) {
    vector<SlotAnchors> slots(slot_allele.size());
    for (size_t i = 0; i < slots.size(); ++i) {
        AnchorWriter::Anchor& start = slots[i].start;
        start = site_anchor;
        start.node = evidence.start_node;
        start.pin = evidence.start_pin;
        start.slot = (int)i + first_slot;
        start.allele = slot_allele[i];
        slots[i].end = start;
        slots[i].end.node = evidence.end_node;
        slots[i].end.pin = evidence.end_pin;
    }
    return slots;
}

/// Return the kind of the anchors of a site whose called alleles are `genotype`, in which
/// `phase_split` says whether a homozygote was divided by strand.
static AnchorKind site_anchor_kind(const vector<int>& genotype, bool phase_split) {
    if (genotype.size() == 1) {
        return AnchorKind::haploid;
    }
    if (phase_split) {
        return AnchorKind::hom_split;
    }
    return all_alleles_equal(genotype) ? AnchorKind::hom : AnchorKind::het;
}

void build_site_anchors(const AnchorSiteEvidence& evidence, const AnchorCall& call,
                        string_view snarl_id, const AnchorParams& params,
                        vector<AnchorWriter::Anchor>& out,
                        const vector<double>* read_strand) {
    const vector<int>& genotype = call.genotype;
    const double gqn = call.gqn;
    AnchorCounters& counters = *params.counters;

    if (genotype.empty() || evidence.reads.empty() || evidence.n_alleles == 0
        || !genotype_has_traversals(genotype, evidence.n_alleles)) {
        return;
    }
    // A haploid genotype counts as homozygous here, so that `het_only` drops it too.
    const bool hom = all_alleles_equal(genotype);
    if (hom && params.het_only) {
        return;
    }
    // NaN means the site had no gap to normalise, which is different from zero, and is filtered
    // out. A negative GQN, on a record whose genotype the linkage model changed, is a real value
    // and is compared like any other.
    if (params.min_gqn > 0.0 && (std::isnan(gqn) || gqn < params.min_gqn)) {
        return;
    }

    // Make one slot per strand of the genotype, or one slot holding every read for a homozygote
    // that is not split.
    const bool phase_split = hom && split_homozygote(evidence, genotype, read_strand, params, counters);
    vector<int> slot_allele = genotype;
    if (hom) {
        slot_allele.assign((size_t)(phase_split ? 2 : 1), genotype[0]);
    }

    // A homozygote's single slot is slot 0 and names no strand. A nested haploid site's single
    // slot is the strand the phasing gave it, which is 1 for a `.|a` site. Only 0 or 1 is
    // written, since a slot indexes a GT field.
    const int base_slot = (genotype.size() == 1 && call.haploid_slot == 1) ? 1 : 0;

    const vector<double> weight = allele_length_weights(
        evidence.allele_length, evidence.n_alleles, evidence.mean_read_length,
        evidence.length_weighted, slot_allele);

    // Skip the end pin where the two pins are one point.
    const bool degenerate = pins_coincide(evidence);
    if (degenerate) {
        ++counters.degenerate_site;
    }
    AnchorWriter::Anchor site_anchor;
    site_anchor.snarl = snarl_id;
    site_anchor.gqn = gqn;
    site_anchor.explained = call.explained;
    site_anchor.source = evidence.inside_node ? PinSource::off_panel : PinSource::snarl;
    site_anchor.kind = site_anchor_kind(genotype, phase_split);
    vector<SlotAnchors> slots = make_slot_anchors(evidence, slot_allele, base_slot, site_anchor);

    count_shared_names(evidence.reads, counters);

    const SlotJudge judge(evidence, slot_allele, weight, read_strand, phase_split, params, counters);
    for (size_t r = 0; r < evidence.reads.size(); ++r) {
        const AnchorRead& read = evidence.reads[r];
        if (!read.start_pin.placed() && !read.end_pin.placed()) {
            continue;
        }
        const std::optional<SlotChoice> choice = judge.judge(r);
        if (!choice) {
            continue;
        }
        if (read.end_pin.placed() && !read.start_pin.placed()) {
            ++slots[choice->slot].new_at_end;
        }
        add_read_rows(read, (float)choice->score, degenerate, slots[choice->slot], counters);
    }

    const size_t out_begin = out.size();
    emit_slot_anchors(slots, degenerate, params, counters, out);
    if (out.size() > out_begin) {
        // Average only the reads a consumer can see, after the filters removed slots and end
        // anchors.
        set_site_reliability(out, out_begin);
    }
}

AnchorSiteEvidence pool_written_alleles(const AnchorSiteEvidence& evidence,
                                        const vector<pair<int, int>>& written_as) {
    AnchorSiteEvidence pooled = evidence;
    const size_t n = pooled.n_alleles;
    for (const auto& [from, to] : written_as) {
        if (from == to || from < 0 || to < 0 || (size_t)from >= n || (size_t)to >= n) {
            continue;
        }
        for (size_t r = 0; r < pooled.reads.size(); ++r) {
            float* row = pooled.rel.data() + r * n;
            row[to] += row[from];
            row[from] = 0.0f;
        }
    }
    return pooled;
}

}
