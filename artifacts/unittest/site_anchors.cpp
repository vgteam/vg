/// \file site_anchors.cpp
/// Tests for the anchors made at one site: which slot each read goes to, which pins are kept, and how
/// a homozygous site is split.

#include <cmath>
#include <limits>
#include <set>
#include <string>
#include <vector>

#include "../../src/unittest/catch.hpp"
#include "../anchor_pins.hpp"
#include "../anchor_writer.hpp"
#include "../site_anchors.hpp"

namespace vg {
namespace unittest {

using namespace std;

/// Evidence for one site with two alleles, `n` reads, each perfectly fitting allele `prefers[i]`.
static AnchorSiteEvidence two_allele_evidence(const vector<int>& prefers,
                                              const vector<AnchorPlacement>& start_pins,
                                              const vector<AnchorPlacement>& end_pins) {
    AnchorSiteEvidence ev;
    ev.n_alleles = 2;
    ev.start_node = 1;
    ev.end_node = 4;
    ev.allele_length = {9, 9};
    ev.mean_read_length = 10.0f;
    ev.length_weighted = true;
    for (size_t i = 0; i < prefers.size(); ++i) {
        AnchorRead r;
        r.read = read_names().intern("r" + std::to_string(i));
        r.mismap = 0.02f;
        r.start_pin = start_pins[i];
        r.end_pin = end_pins[i];
        ev.reads.push_back(r);
        ev.rel.push_back(prefers[i] == 0 ? 1.0f : 0.0f);
        ev.rel.push_back(prefers[i] == 1 ? 1.0f : 0.0f);
    }
    return ev;
}

TEST_CASE("A coincident read is kept at one pin only", "[site_anchors]") {
    // Four reads, two per allele; every one of them has both pins at the same position, which is
    // what a read spanning a whole-site deletion looks like.
    vector<AnchorPlacement> starts, ends;
    for (int i = 0; i < 4; ++i) {
        AnchorPlacement p;
        p.offset = 10 + i;
        p.direction = 0;
        starts.push_back(p);
        ends.push_back(p);
    }
    AnchorSiteEvidence ev = two_allele_evidence({0, 0, 1, 1}, starts, ends);

    AnchorParams params;
    params.min_reads = 1;
    AnchorCounters counters;
    params.counters = &counters;
    vector<AnchorWriter::Anchor> out;
    build_site_anchors(ev, AnchorCall{{0, 1}, 0, 0.9, 1.0}, ">1>4", params, out);

    REQUIRE(counters.coincident.load() == 4);
    // Only the two start anchors survive; every end anchor lost all its reads.
    REQUIRE(out.size() == 2);
    for (const auto& anchor : out) {
        REQUIRE(anchor.node == 1);
    }
}

TEST_CASE("The two slots of a site partition the reads, and score is mismap-bounded", "[site_anchors]") {
    vector<AnchorPlacement> starts, ends;
    for (int i = 0; i < 4; ++i) {
        AnchorPlacement s;
        s.offset = 10 + i;
        starts.push_back(s);
        AnchorPlacement e;
        e.offset = 30 + i;   // distinct from the start pin, so both survive
        ends.push_back(e);
    }
    AnchorSiteEvidence ev = two_allele_evidence({0, 0, 1, 1}, starts, ends);

    AnchorParams params;
    params.min_reads = 1;
    AnchorCounters counters;
    params.counters = &counters;
    vector<AnchorWriter::Anchor> out;
    build_site_anchors(ev, AnchorCall{{0, 1}, 0, 0.9, 1.0}, ">1>4", params, out);

    REQUIRE(out.size() == 4);   // two slots at each of two pins
    size_t total = 0;
    for (const auto& anchor : out) {
        REQUIRE(anchor.reads.size() == 2);
        total += anchor.reads.size();
        for (const auto& row : anchor.reads) {
            // A perfectly discriminating read on a balanced het, at a 0.02 mismap floor, is worth
            // about 14 phred and no more. The bound is the point: it is what stops a per-read score
            // claiming more confidence than the read's own mapping supports.
            REQUIRE(row.score > 13.0);
            REQUIRE(row.score < 15.0);
        }
    }
    REQUIRE(total == 8);
}

TEST_CASE("An end pin holding no reads of its own is dropped", "[site_anchors]") {
    // Four reads, every one of them placed at BOTH pins. The end pin therefore holds nothing the
    // start pin does not, and the two are joined by all the same reads.
    vector<AnchorPlacement> starts, ends;
    for (int i = 0; i < 4; ++i) {
        AnchorPlacement s; s.offset = 10 + i; starts.push_back(s);
        AnchorPlacement e; e.offset = 30 + i; ends.push_back(e);
    }
    AnchorSiteEvidence ev = two_allele_evidence({0, 0, 1, 1}, starts, ends);
    AnchorParams params;
    params.min_reads = 1;
    AnchorCounters counters;
    params.counters = &counters;

    vector<AnchorWriter::Anchor> out;
    build_site_anchors(ev, AnchorCall{{0, 1}, 0, 0.9, 1.0}, ">1>4", params, out);
    REQUIRE(out.size() == 4);            // two slots at each of two pins

    out.clear();
    params.end_pin_min_new = 1;
    build_site_anchors(ev, AnchorCall{{0, 1}, 0, 0.9, 1.0}, ">1>4", params, out);
    REQUIRE(out.size() == 2);            // two slots, start pin only
    for (const auto& anchor : out) {
        REQUIRE(anchor.node == ev.start_node);
    }
    // Counted per slot, because the decision is per slot: both end anchors were redundant.
    REQUIRE(counters.single_pin.load() == 2);
}

TEST_CASE("An end pin reached by a read the start pin misses is kept", "[site_anchors]") {
    // One read reaches only the end pin -- it started inside the site, so it never crossed the start
    // boundary. That read's linkage exists nowhere else, so the end pin has to stay.
    vector<AnchorPlacement> starts, ends;
    for (int i = 0; i < 4; ++i) {
        AnchorPlacement s;
        if (i != 3) {
            s.offset = 10 + i;           // read 3 does not reach the start pin
        }
        starts.push_back(s);
        AnchorPlacement e; e.offset = 30 + i; ends.push_back(e);
    }
    AnchorSiteEvidence ev = two_allele_evidence({0, 0, 1, 1}, starts, ends);
    AnchorParams params;
    params.min_reads = 1;
    params.end_pin_min_new = 1;
    AnchorCounters counters;
    params.counters = &counters;

    vector<AnchorWriter::Anchor> out;
    build_site_anchors(ev, AnchorCall{{0, 1}, 0, 0.9, 1.0}, ">1>4", params, out);

    // Read 3 sits in slot 1, so it is slot 1's end anchor that earns its place. Slot 0's end anchor
    // is entirely redundant and goes -- the decision is per slot, and a site-level one would have
    // kept a wholly redundant anchor on the strength of a read in the other slot.
    REQUIRE(out.size() == 3);
    REQUIRE(counters.single_pin.load() == 1);
    size_t end_anchors = 0;
    for (const auto& anchor : out) {
        if (anchor.node == ev.end_node) {
            ++end_anchors;
            REQUIRE(anchor.slot == 1);
        }
    }
    REQUIRE(end_anchors == 1);

    // Raising the bar past what it contributes drops it too: one new read is not always worth
    // carrying a whole anchor's worth of otherwise-redundant rows.
    out.clear();
    params.end_pin_min_new = 2;
    build_site_anchors(ev, AnchorCall{{0, 1}, 0, 0.9, 1.0}, ">1>4", params, out);
    REQUIRE(out.size() == 2);
}

TEST_CASE("A homozygous site is emitted unless excluded", "[site_anchors]") {
    vector<AnchorPlacement> starts, ends;
    for (int i = 0; i < 4; ++i) {
        AnchorPlacement s;
        s.offset = 10 + i;
        starts.push_back(s);
        AnchorPlacement e;
        e.offset = 30 + i;
        ends.push_back(e);
    }
    AnchorSiteEvidence ev = two_allele_evidence({0, 0, 0, 0}, starts, ends);

    AnchorCounters counters;
    AnchorParams params;
    params.counters = &counters;
    params.min_reads = 1;
    vector<AnchorWriter::Anchor> out;
    // By default a homozygous site still anchors: one anchor per pin, both slots collapsed into one.
    // It partitions nothing, but it links reads, and an anchor graph needs contiguity too.
    build_site_anchors(ev, AnchorCall{{0, 0}, 0, 0.9, 1.0}, ">1>4", params, out);
    REQUIRE(out.size() == 2);
    REQUIRE(out[0].slot == 0);
    REQUIRE(out[0].reads.size() == 4);

    out.clear();
    params.het_only = true;
    build_site_anchors(ev, AnchorCall{{0, 0}, 0, 0.9, 1.0}, ">1>4", params, out);
    REQUIRE(out.empty());
}

TEST_CASE("A homozygous site splits by read phase only when both strands are supported",
          "[site_anchors]") {
    // Both haplotypes at a homozygous site spell the same allele, so the site's alleles say
    // nothing about which strand a read is on. With `hom_split` on, the site's reads are divided
    // between two slots by the strand log-odds they carry from other sites. The site is split
    // only when its reads lean both ways. If every read leaned one way, they would all land in
    // one slot, which relabels the site without dividing its reads.
    vector<AnchorPlacement> starts, ends;
    for (int i = 0; i < 4; ++i) {
        AnchorPlacement s;
        s.offset = 10 + i;
        starts.push_back(s);
        AnchorPlacement e;
        e.offset = 30 + i;
        ends.push_back(e);
    }
    AnchorSiteEvidence ev = two_allele_evidence({0, 0, 0, 0}, starts, ends);

    AnchorCounters counters;
    AnchorParams params;
    params.counters = &counters;
    params.min_reads = 1;
    params.hom_split = true;
    // Pinned, not inherited. The fixture has four reads, so the shipped default could never be met
    // and every section below would collapse for the wrong reason -- the two that expect a
    // collapse would stop testing one-sidedness and start testing an unreachable quota, which is
    // the shape of a check that cannot fire.
    params.phase_min_side = 2;
    vector<AnchorWriter::Anchor> out;

    SECTION("reads that lean both ways are split into two slots carrying the SAME allele") {
        vector<double> strand{+5.0, +5.0, -5.0, -5.0};
        build_site_anchors(ev, AnchorCall{{0, 0}, 0, 0.9, 1.0}, ">1>4", params, out, &strand);
        // Two pins x two slots.
        REQUIRE(out.size() == 4);
        size_t in_slot[2] = {0, 0};
        for (const AnchorWriter::Anchor& a : out) {
            REQUIRE(a.slot >= 0);
            REQUIRE(a.slot <= 1);
            REQUIRE(a.allele == 0);   // equal alleles across the two slots is the tell
            in_slot[a.slot] += a.reads.size();
        }
        // Each pin carries the same partition, so 2 reads per slot per pin.
        REQUIRE(in_slot[0] == 4);
        REQUIRE(in_slot[1] == 4);
    }

    SECTION("reads that all lean one way leave the site collapsed") {
        vector<double> strand{+5.0, +5.0, +5.0, +5.0};
        build_site_anchors(ev, AnchorCall{{0, 0}, 0, 0.9, 1.0}, ">1>4", params, out, &strand);
        REQUIRE(out.size() == 2);       // one anchor per pin, as with `hom_split` off
        REQUIRE(out[0].slot == 0);
        REQUIRE(out[0].reads.size() == 4);
    }

    SECTION("reads with no cross-site opinion leave the site collapsed") {
        vector<double> strand{0.0, 0.0, 0.0, 0.0};
        build_site_anchors(ev, AnchorCall{{0, 0}, 0, 0.9, 1.0}, ">1>4", params, out, &strand);
        REQUIRE(out.size() == 2);
        REQUIRE(out[0].reads.size() == 4);
    }

    SECTION("a read with no cross-site opinion is placed by the coin, on ONE haplotype") {
        // `lo > 0 ? 0 : 1` would send every zero to slot 1, systematically, in one direction, with
        // nothing behind it. Dropping the read would be wrong for a different reason: it IS placed
        // at het sites and at unsplit homozygous ones, so leaving it out here alone would punch a
        // hole in its trail, and a read that vanishes between two anchors and comes back is the
        // shape of a deletion.
        //
        // So it is placed, by the read name's hash parity. The site is homozygous, so both slots
        // spell the same allele and the read's sequence fits either haplotype: only the label is
        // arbitrary. What must hold is that the label is CONSISTENT -- one haplotype, at both pins.
        // The all-zero section above cannot catch any of this: there the site never splits.
        params.phase_min_side = 1;   // so three opinionated reads are enough to split
        vector<double> strand{+5.0, -5.0, +5.0, 0.0};
        build_site_anchors(ev, AnchorCall{{0, 0}, 0, 0.9, 1.0}, ">1>4", params, out, &strand);
        REQUIRE(out.size() == 4);
        size_t placed = 0;
        for (const AnchorWriter::Anchor& a : out) {
            placed += a.reads.size();
        }
        // All 4 reads x 2 pins: no read is dropped for want of strand log-odds.
        REQUIRE(placed == 8);
        REQUIRE(counters.hom_split_no_opinion.load() > 0);
        REQUIRE(counters.hom_split_coin.load() > 0);

        // The coin's load-bearing property: the no-opinion read is on exactly one slot, and the
        // same one at both pins. A per-site or per-pin random choice would satisfy the count above
        // and fail this.
        const uint32_t quiet = ev.reads[3].read;
        set<int> slots_held;
        size_t rows = 0;
        for (const AnchorWriter::Anchor& a : out) {
            for (const AnchorWriter::ReadRow& row : a.reads) {
                if (row.read == quiet) {
                    slots_held.insert(a.slot);
                    ++rows;
                }
            }
        }
        REQUIRE(rows == 2);                 // one row per pin
        REQUIRE(slots_held.size() == 1);    // and both on the same haplotype
    }

    SECTION("a read whose strand is from another phase set is left out of a split site only") {
        // NaN is what `read_strand_log_odds` returns for a read whose strand belongs to another
        // phase set, or to more than one. Its strand says nothing about this phase set's, so a
        // split site drops it rather than letting the coin pick a strand for it; where it also
        // crosses a heterozygous site of this phase set, a coin would contradict the slot that
        // site's allele gives it half the time.
        params.phase_min_side = 1;
        const double nan = std::numeric_limits<double>::quiet_NaN();
        vector<double> strand{+5.0, -5.0, +5.0, nan};
        build_site_anchors(ev, AnchorCall{{0, 0}, 0, 0.9, 1.0}, ">1>4", params, out, &strand);
        REQUIRE(out.size() == 4);
        size_t placed = 0;
        for (const AnchorWriter::Anchor& a : out) {
            placed += a.reads.size();
            for (const AnchorWriter::ReadRow& row : a.reads) {
                REQUIRE(row.read != ev.reads[3].read);
            }
        }
        REQUIRE(placed == 6);   // three reads x two pins
        REQUIRE(counters.hom_split_no_opinion.load() == 1);
        REQUIRE(counters.hom_split_coin.load() == 0);

        // At a site left collapsed no strand is used, so the same read is kept there.
        out.clear();
        vector<double> one_sided{+5.0, +5.0, +5.0, nan};
        build_site_anchors(ev, AnchorCall{{0, 0}, 0, 0.9, 1.0}, ">1>4", params, out, &one_sided);
        REQUIRE(out.size() == 2);
        REQUIRE(out[0].reads.size() == 4);
    }

    SECTION("with hom_split off the same evidence stays collapsed") {
        vector<double> strand{+5.0, +5.0, -5.0, -5.0};
        params.hom_split = false;
        build_site_anchors(ev, AnchorCall{{0, 0}, 0, 0.9, 1.0}, ">1>4", params, out, &strand);
        REQUIRE(out.size() == 2);
        REQUIRE(out[0].reads.size() == 4);
    }

    SECTION("a split read keeps the score it would have had unsplit") {
        // Both slots spell one allele, so the share must be taken over that one allele. Halving
        // the mixture would drop a clean read from about 13 phred to about 3. That would change
        // what `min_read_score` and the reliability column mean at split sites.
        vector<AnchorWriter::Anchor> unsplit;
        params.hom_split = false;
        build_site_anchors(ev, AnchorCall{{0, 0}, 0, 0.9, 1.0}, ">1>4", params, unsplit);
        REQUIRE(!unsplit.empty());
        const float want = unsplit[0].reads.at(0).score;

        out.clear();
        params.hom_split = true;
        vector<double> strand{+5.0, +5.0, -5.0, -5.0};
        build_site_anchors(ev, AnchorCall{{0, 0}, 0, 0.9, 1.0}, ">1>4", params, out, &strand);
        REQUIRE(!out.empty());
        REQUIRE(out[0].reads.at(0).score == Approx(want));
    }
}

TEST_CASE("A site's reliability is the mean score of the reads it emitted", "[site_anchors]") {
    // Site-level, so every anchor of the site carries the same value, and it is computed over the
    // reads that actually reached the file -- a consumer averaging the R rows must get the same
    // number back, which is the only reason to write a derivable column at all.
    vector<AnchorPlacement> starts, ends;
    for (int i = 0; i < 4; ++i) {
        AnchorPlacement s;
        s.offset = 10 + i;
        starts.push_back(s);
        AnchorPlacement e;
        e.offset = 30 + i;
        ends.push_back(e);
    }
    AnchorSiteEvidence ev = two_allele_evidence({0, 0, 1, 1}, starts, ends);

    AnchorCounters counters;
    AnchorParams params;
    params.counters = &counters;
    params.min_reads = 1;
    vector<AnchorWriter::Anchor> out;
    build_site_anchors(ev, AnchorCall{{0, 1}, 0, 0.9, 1.0}, ">1>4", params, out);
    REQUIRE(out.size() == 4);

    // Every row of the site agrees, and none is the "no reads" sentinel.
    for (const AnchorWriter::Anchor& a : out) {
        REQUIRE(a.reliability == Approx(out[0].reliability));
        REQUIRE(a.reliability >= 0.0);
    }

    // And it equals the mean over the site's DISTINCT reads -- each counted once, though every
    // one of them appears at two pins.
    std::map<string, double> per_read;
    size_t rows = 0;
    for (const AnchorWriter::Anchor& a : out) {
        for (const AnchorWriter::ReadRow& r : a.reads) {
            per_read[string(read_names().name(r.read))] = r.score;
            ++rows;
        }
    }
    REQUIRE(per_read.size() == 4);
    REQUIRE(rows == 8);                  // four reads, two pins each: the dedupe is not a no-op
    double sum = 0.0;
    for (const auto& e : per_read) {
        sum += e.second;
    }
    REQUIRE(out[0].reliability == Approx(sum / 4.0));
}

TEST_CASE("A nested haploid site takes the slot its strand names", "[site_anchors]") {
    // One allele, not two: a nested chain the parent's other allele deletes, so there is nothing to
    // genotype on the other strand. It has one slot like a homozygote, but that slot is a strand --
    // the VCF writes the site as `a|.` or `.|a` from the same strand -- so it must not always be
    // slot 0.
    vector<AnchorPlacement> starts, ends;
    for (int i = 0; i < 4; ++i) {
        AnchorPlacement s;
        s.offset = 10 + i;
        starts.push_back(s);
        AnchorPlacement e;
        e.offset = 30 + i;
        ends.push_back(e);
    }
    AnchorSiteEvidence ev = two_allele_evidence({0, 0, 0, 0}, starts, ends);

    AnchorCounters counters;
    AnchorParams params;
    params.counters = &counters;
    params.min_reads = 1;

    vector<AnchorWriter::Anchor> out;
    build_site_anchors(ev, AnchorCall{{0}, 0, 0.9, 1.0}, ">1>4", params, out);
    REQUIRE(out.size() == 2);            // one per pin
    REQUIRE(out[0].slot == 0);
    REQUIRE(out[1].slot == 0);
    REQUIRE(out[0].reads.size() == 4);   // the single slot holds every read either way

    out.clear();
    build_site_anchors(ev, AnchorCall{{0}, 1, 0.9, 1.0}, ">1>4", params, out);
    REQUIRE(out.size() == 2);
    REQUIRE(out[0].slot == 1);
    REQUIRE(out[1].slot == 1);
    REQUIRE(out[0].reads.size() == 4);   // strand changes the label, not the partition

    // The strand is meaningless for a pair and must not leak into one: a diploid site's slots are
    // its GT's field order, which `phase_ordered_genotype` has already applied. Its own evidence,
    // with the reads actually split between the alleles -- against the all-allele-0 fixture above,
    // slot 1 would hold nothing and `min_reads` would drop it before the slot could be checked.
    AnchorSiteEvidence split = two_allele_evidence({0, 0, 1, 1}, starts, ends);
    out.clear();
    build_site_anchors(split, AnchorCall{{0, 1}, 1, 0.9, 1.0}, ">1>4", params, out);
    REQUIRE(out.size() == 4);
    int seen0 = 0, seen1 = 0;
    for (const AnchorWriter::Anchor& a : out) {
        REQUIRE(a.slot >= 0);
        REQUIRE(a.slot <= 1);
        a.slot == 0 ? ++seen0 : ++seen1;
    }
    REQUIRE(seen0 == 2);
    REQUIRE(seen1 == 2);

    // With `het_only` on, the haploid site is dropped whatever its strand, since `het_only` keeps
    // only heterozygous sites. The strand changes only which slot holds the reads.
    out.clear();
    params.het_only = true;
    build_site_anchors(ev, AnchorCall{{0}, 1, 0.9, 1.0}, ">1>4", params, out);
    REQUIRE(out.empty());
}

TEST_CASE("An off-panel site whose two pins are one point writes one anchor per slot", "[site_anchors]") {
    vector<AnchorPlacement> starts(4), ends(4);
    for (int i = 0; i < 4; ++i) {
        starts[i].offset = 10 + i;
        ends[i].offset = 20 + i;
    }
    AnchorSiteEvidence ev = two_allele_evidence({0, 1, 0, 1}, starts, ends);
    ev.inside_node = true;
    ev.start_node = 7;
    ev.end_node = 7;
    ev.start_pin = 3;
    ev.end_pin = 3;
    AnchorParams params;
    params.min_reads = 1;
    AnchorCounters counters;
    params.counters = &counters;
    vector<AnchorWriter::Anchor> out;
    build_site_anchors(ev, AnchorCall{{0, 1}, 0, 0.9, 1.0}, "op7.2.IG", params, out);
    REQUIRE(out.size() == 2);
    REQUIRE(counters.degenerate_site.load() == 1);
    for (const AnchorWriter::Anchor& a : out) {
        REQUIRE(a.source == PinSource::off_panel);
        REQUIRE(a.pin == 3);
    }
    // Pins at two points of one node are two anchors per slot.
    ev.end_pin = 4;
    out.clear();
    build_site_anchors(ev, AnchorCall{{0, 1}, 0, 0.9, 1.0}, "op7.3.SG", params, out);
    REQUIRE(out.size() == 4);
}


TEST_CASE("Each anchor names the kind of genotype it comes from", "[site_anchors]") {
    vector<AnchorPlacement> starts(4), ends(4);
    for (int i = 0; i < 4; ++i) {
        starts[i].offset = 10 + i;
        ends[i].offset = 30 + i;
    }
    AnchorParams params;
    params.min_reads = 1;
    AnchorCounters counters;
    params.counters = &counters;
    vector<AnchorWriter::Anchor> out;
    auto kinds = [&]() {
        set<AnchorKind> found;
        for (const AnchorWriter::Anchor& a : out) {
            found.insert(a.kind);
            REQUIRE(a.source == PinSource::snarl);
        }
        out.clear();
        return found;
    };

    SECTION("two different alleles are het") {
        build_site_anchors(two_allele_evidence({0, 0, 1, 1}, starts, ends),
                           AnchorCall{{0, 1}, 0, 0.9, 1.0}, ">1>4", params, out);
        REQUIRE(kinds() == set<AnchorKind>{AnchorKind::het});
    }
    SECTION("a homozygote is hom") {
        build_site_anchors(two_allele_evidence({0, 0, 0, 0}, starts, ends),
                           AnchorCall{{0, 0}, 0, 0.9, 1.0}, ">1>4", params, out);
        REQUIRE(kinds() == set<AnchorKind>{AnchorKind::hom});
    }
    SECTION("a homozygote divided by strand is hom-split") {
        params.hom_split = true;
        params.phase_min_side = 2;
        vector<double> strand{+5.0, +5.0, -5.0, -5.0};
        build_site_anchors(two_allele_evidence({0, 0, 0, 0}, starts, ends),
                           AnchorCall{{0, 0}, 0, 0.9, 1.0}, ">1>4", params, out, &strand);
        REQUIRE(kinds() == set<AnchorKind>{AnchorKind::hom_split});
    }
    SECTION("a genotype of one allele is haploid, on either strand") {
        for (int strand : {0, 1}) {
            build_site_anchors(two_allele_evidence({0, 0, 0, 0}, starts, ends),
                               AnchorCall{{0}, strand, 0.9, 1.0}, ">1>4", params, out);
            REQUIRE(kinds() == set<AnchorKind>{AnchorKind::haploid});
        }
    }
}

TEST_CASE("Two called traversals written as one allele pool their reads in one slot", "[site_anchors]") {
    // Three candidate alleles; one read fits allele 0, two fit 1 and two fit 2. The site is called
    // 1/2, but its line spells 1 and 2 as one sequence, so its GT is 1|1.
    AnchorSiteEvidence ev;
    ev.n_alleles = 3;
    ev.start_node = 1;
    ev.end_node = 4;
    ev.allele_length = {9, 9, 9};
    ev.mean_read_length = 10.0f;
    const vector<int> prefers{0, 1, 1, 2, 2};
    for (size_t i = 0; i < prefers.size(); ++i) {
        AnchorRead r;
        r.read = read_names().intern("pool" + std::to_string(i));
        r.mismap = 0.02f;
        r.start_pin.offset = 10 + (int64_t)i;
        r.end_pin.offset = 30 + (int64_t)i;
        ev.reads.push_back(r);
        for (int a = 0; a < 3; ++a) {
            ev.rel.push_back(prefers[i] == a ? 1.0f : 0.0f);
        }
    }
    const AnchorSiteEvidence pooled = pool_written_alleles(ev, {{2, 1}});
    for (size_t r = 0; r < pooled.reads.size(); ++r) {
        REQUIRE(pooled.rel_at(r, 0) + pooled.rel_at(r, 1) + pooled.rel_at(r, 2) == 1.0f);
        REQUIRE(pooled.rel_at(r, 2) == 0.0f);
    }

    AnchorParams params;
    params.min_reads = 1;
    AnchorCounters counters;
    params.counters = &counters;
    vector<AnchorWriter::Anchor> out;
    build_site_anchors(pooled, AnchorCall{{1, 1}, 0, 0.9, 1.0}, ">1>4", params, out);
    // One slot at each pin, holding the reads of both traversals, and none of allele 0's.
    REQUIRE(out.size() == 2);
    for (const AnchorWriter::Anchor& a : out) {
        REQUIRE(a.kind == AnchorKind::hom);
        REQUIRE(a.slot == 0);
        REQUIRE(a.allele == 1);
        REQUIRE(a.reads.size() == 4);
    }

    // Without pooling, the reads of traversal 2 fit an allele the call does not name, and are left
    // out.
    out.clear();
    build_site_anchors(ev, AnchorCall{{1, 1}, 0, 0.9, 1.0}, ">1>4", params, out);
    REQUIRE(out.size() == 2);
    REQUIRE(out[0].reads.size() == 2);
}

}
}
