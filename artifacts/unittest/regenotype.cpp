/// \file unittest/regenotype.cpp
///
/// Unit tests for the phase-aware genotype correction, `GenotypeRescorer` and `RoundHistory`.
///
/// A run with a temper of 0 does not exercise `Lambda`, since at tau = 0 the weighting is the
/// identity whatever `Lambda` holds. A run limited to one linkage pass does not either, since it
/// computes and reports the correction but does not apply it.
///
/// At a heterozygous genotype, the correction uses whichever order of the two alleles on the
/// strands fits the reads better. So a `Lambda` whose sign is wrong at every site gives the same
/// corrected likelihoods as the right one. A `Lambda` wired backwards at some sites would look
/// like a `Lambda` with its sign chosen at random. These tests are what check the sign of
/// `Lambda`.

#include <cmath>
#include <map>
#include <vector>

#include "../../src/unittest/catch.hpp"
#include "../../src/alignment_scorer.hpp"
#include "../allele_likelihood.hpp"
#include "../in_memory_read_source.hpp"
#include "../read_phaser.hpp"
#include "../regenotype.hpp"
#include "support/nested_graph.hpp"
#include "support/phased_het_sites.hpp"

namespace vg {
namespace unittest {

using namespace std;
using namespace vg::multipass;

/// A site's retained evidence: `n_reads` reads over two alleles, read `i` carrying allele
/// `i % 2` cleanly. `len0`/`len1` are the alleles' spelled lengths, which is what decides whether
/// the slot weights are equal.
static PhaseReadEvidence evidence(size_t n_reads, uint32_t len0, uint32_t len1,
                                  float mismap = 0.02f, float mean_read_length = 15000.0f) {
    PhaseReadEvidence ev;
    ev.n_alleles = 2;
    ev.allele_length = {len0, len1};
    ev.mean_read_length = mean_read_length;
    ev.length_weighted = true;
    for (size_t i = 0; i < n_reads; ++i) {
        ev.read_key.push_back((uint64_t)(i + 1));
        ev.mismap.push_back(mismap);
        const bool carries_1 = (i % 2) == 1;
        ev.rel.push_back(carries_1 ? 0.0f : 1.0f);
        ev.rel.push_back(carries_1 ? 1.0f : 0.0f);
    }
    return ev;
}

/// Every read confidently on the strand matching the allele it carries, from other sites.
static LambdaTable confident(const PhaseReadEvidence& ev, double magnitude = 4.0, size_t sites = 8) {
    LambdaTable t;
    for (size_t i = 0; i < ev.num_reads(); ++i) {
        ReadLambda rl;
        rl.lambda = (i % 2 == 0) ? magnitude : -magnitude;
        rl.sites = sites;
        rl.phase_set = 1;
        t[ev.read_key[i]] = rl;
    }
    return t;
}

static map<vector<int>, double> flat_gl() {
    return {{{0, 0}, -50.0}, {{0, 1}, -20.0}, {{1, 1}, -50.0}};
}

/// The run correlations of a phase set whose runs nothing relates.
static const RunCorrelationTable UNCORRELATED {};

/// Return the strand model of `lambda` under `params`, with `calibration` and `correlations`.
static StrandModel model(const LambdaTable& lambda, const RegenotypeParams& params,
                         StrandCalibration calibration = {1.0, 1.0},
                         const RunCorrelationTable& correlations = UNCORRELATED) {
    return StrandModel {lambda, calibration, correlations, params};
}

TEST_CASE("a temper of zero leaves every genotype likelihood bit-identical",
          "[regenotype]") {
    // At tau = 0 the tilted weights equal the slot weights, so the corrected and uncorrected
    // mixtures are the same arithmetic on the same values. The likelihoods must therefore be
    // equal, not merely close.
    RegenotypeParams params;
    RegenotypeCounters counters;
    for (uint32_t len1 : {10u, 400u, 12000u}) {
        PhaseReadEvidence ev = evidence(30, 10, len1);
        LambdaTable lambda = confident(ev);
        map<vector<int>, double> gl = flat_gl();
        const map<vector<int>, double> before = gl;
        phase_aware_correction(ev, model(lambda, params, {0.0, 1.0}), RunKey{1, NO_RUN}, 0, {}, gl,
                               counters);
        for (const auto& kv : before) {
            REQUIRE(gl.at(kv.first) == kv.second);
        }
    }
    // The two orders of the alleles on the strands must also score equal, so that no site
    // counts as preferring the reversed order. A difference in the last bit would make the
    // correction at temper 0 near zero rather than zero, and a temper of 0 must change nothing.
    REQUIRE(counters.order_reversed == 0);
}

TEST_CASE("homozygous likelihoods never move, at any temper", "[regenotype]") {
    // A homozygote's mixture collapses to rel(r, a) whatever the weights are. This is what
    // confines the correction to re-ranking hets against each other and hets against homs.
    RegenotypeParams params;
    RegenotypeCounters counters;
    PhaseReadEvidence ev = evidence(30, 10, 12000);
    LambdaTable lambda = confident(ev);
    for (double tau : {0.25, 1.0, 50.0}) {
        map<vector<int>, double> gl = flat_gl();
        phase_aware_correction(ev, model(lambda, params, {tau, 1.0}), RunKey{1, NO_RUN}, 0, {}, gl,
                               counters);
        REQUIRE(gl.at({0, 0}) == -50.0);
        REQUIRE(gl.at({1, 1}) == -50.0);
        REQUIRE(gl.at({0, 1}) > -20.0);   // and the het does move
    }
}

TEST_CASE("a read that spans nothing else contributes exactly nothing", "[regenotype]") {
    // Leave-one-out gives such a read Lambda = 0, at which point its tilted weights ARE the slot
    // weights and its term cancels between the two sides of the delta. This is what makes the
    // correction degenerate harmlessly on short reads, where most reads span one site.
    //
    // The length ratio is deliberately extreme: it is the case where pinning the weights to the
    // SLOT rather than the ALLELE would break the property, because the two orders would then
    // score differently on reads carrying no phase information at all.
    RegenotypeParams params;
    RegenotypeCounters counters;
    PhaseReadEvidence ev = evidence(30, 10, 12000);
    LambdaTable lambda;
    for (size_t i = 0; i < ev.num_reads(); ++i) {
        ReadLambda rl;
        rl.lambda = 0.0;
        rl.sites = 1;
        rl.phase_set = 1;
        lambda[ev.read_key[i]] = rl;
    }
    map<vector<int>, double> gl = flat_gl();
    const map<vector<int>, double> before = gl;
    phase_aware_correction(ev, model(lambda, params, {2.0, 1.0}), RunKey{1, NO_RUN}, 0, {}, gl,
                           counters);
    for (const auto& kv : before) {
        REQUIRE(gl.at(kv.first) == kv.second);
    }
}

TEST_CASE("reversing the pair leaves the uncorrected mixture bit-identical", "[regenotype]") {
    // The property above rests on `allele_length_weights` deriving each slot's weight from that slot's
    // allele, so reordering the pair reorders the weights with it. Keeping `w = (w0, w1)` across the
    // swap would make a read that spans no other site depend on the order, with no phase
    // information in it, even at tau = 0.
    PhaseReadEvidence ev = evidence(6, 10, 12000);
    const vector<double> fwd = allele_length_weights(ev.allele_length, ev.n_alleles,
                                                 ev.mean_read_length, ev.length_weighted,
                                                 vector<int>{0, 1});
    const vector<double> rev = allele_length_weights(ev.allele_length, ev.n_alleles,
                                                 ev.mean_read_length, ev.length_weighted,
                                                 vector<int>{1, 0});
    REQUIRE(fwd.size() == 2);
    REQUIRE(rev.size() == 2);
    REQUIRE(fwd[0] == rev[1]);
    REQUIRE(fwd[1] == rev[0]);
    // And they are genuinely unequal here, so the test can fail.
    REQUIRE(fwd[0] != fwd[1]);
}

TEST_CASE("the correction rewards a phase-coherent split and punishes an incoherent one",
          "[regenotype]") {
    // The direction of the whole thing, and it is not the obvious one. A het whose reads split
    // along the phase gains; a het whose reads do not is pushed toward hom. So the exposure is
    // recall rather than precision, and the het count should be expected to fall.
    RegenotypeParams params;
    RegenotypeCounters counters;
    PhaseReadEvidence ev = evidence(30, 10, 10);   // equal lengths, so the weights are 1/2 each

    LambdaTable coherent = confident(ev);
    map<vector<int>, double> gl_coherent = flat_gl();
    phase_aware_correction(ev, model(coherent, params), RunKey{1, NO_RUN}, 0, {}, gl_coherent,
                           counters);

    // Same magnitudes, strand assignment uncorrelated with the allele carried.
    LambdaTable incoherent = confident(ev);
    for (size_t i = 0; i < ev.num_reads(); ++i) {
        incoherent[ev.read_key[i]].lambda = ((i / 2) % 2 == 0) ? 4.0 : -4.0;
    }
    map<vector<int>, double> gl_incoherent = flat_gl();
    phase_aware_correction(ev, model(incoherent, params), RunKey{1, NO_RUN}, 0, {}, gl_incoherent,
                           counters);

    const double het_gap_coherent = gl_coherent.at({0, 1}) - gl_coherent.at({0, 0});
    const double het_gap_incoherent = gl_incoherent.at({0, 1}) - gl_incoherent.at({0, 0});
    const double het_gap_before = -20.0 - -50.0;
    REQUIRE(het_gap_coherent > het_gap_before);
    REQUIRE(het_gap_incoherent < het_gap_coherent);
}

TEST_CASE("the haploid inclusion weight is the identity at temper 0", "[regenotype]") {
    // The parameterisation exists for this. Written as the read's POSTERIOR for this strand the
    // inclusion would be 1/2 at tau = 0 and half of every read's weight would vanish on a run
    // that is meant to change nothing; capped at 1 it is exactly 1 there.
    RegenotypeParams params;
    RegenotypeCounters counters;
    PhaseReadEvidence ev = evidence(30, 10, 12000);
    LambdaTable lambda = confident(ev);
    map<vector<int>, double> gl = {{{0}, -20.0}, {{1}, -35.0}};
    const map<vector<int>, double> before = gl;
    for (int sign : {1, -1}) {
        gl = before;
        haploid_inclusion_correction(ev, model(lambda, params, {0.0, 0.95}), RunKey{1, NO_RUN},
                                     sign, {}, gl, counters);
        for (const auto& kv : before) {
            REQUIRE(gl.at(kv.first) == kv.second);
        }
    }
}

TEST_CASE("the haploid inclusion weight only removes evidence, never adds it", "[regenotype]") {
    // A read that fits the allele perfectly contributes the same whether it is included or not,
    // so excluding reads cannot manufacture support; a read that fits it not at all stops
    // penalising the allele as it is excluded, which is the entire mechanism.
    RegenotypeParams params;
    RegenotypeCounters counters;
    // ASYMMETRIC support -- 25 reads for allele 0, 5 for allele 1 -- because the property under
    // test is that excluding reads removes their DISCRIMINATING power. With the symmetric fixture
    // used elsewhere both alleles shift by the same amount and the gap is preserved, which says
    // nothing.
    PhaseReadEvidence ev;
    ev.n_alleles = 2;
    ev.allele_length = {10, 10};
    ev.mean_read_length = 15000.0f;
    ev.length_weighted = true;
    for (size_t i = 0; i < 30; ++i) {
        ev.read_key.push_back((uint64_t)(i + 1));
        ev.mismap.push_back(0.02f);
        const bool carries_1 = i >= 25;
        ev.rel.push_back(carries_1 ? 0.0f : 1.0f);
        ev.rel.push_back(carries_1 ? 1.0f : 0.0f);
    }
    // Every read placed on the OTHER strand, so every one of them is discounted.
    LambdaTable lambda;
    for (size_t i = 0; i < ev.num_reads(); ++i) {
        ReadLambda rl;
        rl.lambda = -60.0;
        rl.sites = 8;
        rl.phase_set = 1;
        lambda[ev.read_key[i]] = rl;
    }
    // The likelihoods must be the read term, as the direct pass's are: the correction subtracts the read
    // term, so likelihoods unrelated to `rel` would leave an arbitrary residue.
    auto read_term = [&](int a) {
        double t = 0.0;
        for (size_t r = 0; r < ev.num_reads(); ++r) {
            const double e = (double)ev.mismap[r];
            t += std::log((1.0 - e) * (double)ev.rel_at(r, (size_t)a) + e);
        }
        return t;
    };
    map<vector<int>, double> gl = {{{0}, read_term(0)}, {{1}, read_term(1)}};
    const double gap_before = gl.at({0}) - gl.at({1});
    REQUIRE(std::abs(gap_before) > 10.0);   // and the alleles really are discriminated to start
    haploid_inclusion_correction(ev, model(lambda, params), RunKey{1, NO_RUN}, +1, {}, gl,
                                 counters);
    // Both alleles rise, since reads that do not belong here no longer count against them. The
    // correction is added to the direct pass's likelihood, so the result is not bounded above by zero.
    REQUIRE(gl.at({0}) > read_term(0));
    REQUIRE(gl.at({1}) > read_term(1));
    // With every read excluded, every read term is log(1) = 0, and the two alleles are not told
    // apart at all.
    REQUIRE(std::abs(gl.at({0}) - gl.at({1})) < 1e-9);

    // Whereas with every read placed ON this strand, nothing is excluded and nothing moves.
    LambdaTable here;
    for (size_t i = 0; i < ev.num_reads(); ++i) {
        ReadLambda rl;
        rl.lambda = +60.0;
        rl.sites = 8;
        rl.phase_set = 1;
        here[ev.read_key[i]] = rl;
    }
    map<vector<int>, double> kept = {{{0}, read_term(0)}, {{1}, read_term(1)}};
    const map<vector<int>, double> kept_before = kept;
    haploid_inclusion_correction(ev, model(here, params), RunKey{1, NO_RUN}, +1, {}, kept,
                                 counters);
    REQUIRE(kept.at({0}) == kept_before.at({0}));
    REQUIRE(kept.at({1}) == kept_before.at({1}));
}

TEST_CASE("a read found in another phase set is not used", "[regenotype]") {
    // Each phase set labels its strands independently, so a read's strand from phase set 2 says
    // nothing about which strand of phase set 1 it is on.
    RegenotypeParams params;
    RegenotypeCounters counters;
    PhaseReadEvidence ev = evidence(30, 10, 10);
    LambdaTable lambda;
    for (size_t i = 0; i < ev.num_reads(); ++i) {
        ReadLambda rl;
        rl.lambda = -60.0;
        rl.sites = 8;
        rl.phase_set = 2;
        lambda[ev.read_key[i]] = rl;
    }
    const map<vector<int>, double> before = {{{0}, -20.0}, {{1}, -35.0}};
    map<vector<int>, double> elsewhere = before;
    haploid_inclusion_correction(ev, model(lambda, params), RunKey{1, NO_RUN}, +1, {}, elsewhere,
                                 counters);
    REQUIRE(elsewhere == before);
    map<vector<int>, double> here = before;
    haploid_inclusion_correction(ev, model(lambda, params), RunKey{2, NO_RUN}, +1, {}, here,
                                 counters);
    REQUIRE(here != before);
    // A site with no phase set takes any read found in one phase set.
    map<vector<int>, double> unphased = before;
    haploid_inclusion_correction(ev, model(lambda, params), RunKey{NO_PHASE_SET, NO_RUN}, +1, {},
                                 unphased, counters);
    REQUIRE(unphased == here);

    map<vector<int>, double> gl = flat_gl();
    phase_aware_correction(ev, model(confident(ev), params), RunKey{2, NO_RUN}, 0, {}, gl,
                           counters);
    REQUIRE(gl == flat_gl());
}

TEST_CASE("a globally sign-flipped Lambda is invisible, and that is why these tests exist",
          "[regenotype]") {
    // Pinned deliberately. The max over the two orders absorbs a global sign flip, so no arm
    // downstream can detect one -- which is exactly why the leave-one-out and the flip-sign tests
    // above have to carry the weight.
    RegenotypeParams params;
    RegenotypeCounters counters;
    PhaseReadEvidence ev = evidence(30, 10, 10);
    LambdaTable normal = confident(ev);
    LambdaTable flipped = confident(ev);
    for (auto& kv : flipped) {
        kv.second.lambda = -kv.second.lambda;
    }
    map<vector<int>, double> a = flat_gl(), b = flat_gl();
    phase_aware_correction(ev, model(normal, params), RunKey{1, NO_RUN}, 0, {}, a, counters);
    phase_aware_correction(ev, model(flipped, params), RunKey{1, NO_RUN}, 0, {}, b, counters);
    REQUIRE(a.at({0, 1}) == Approx(b.at({0, 1})).epsilon(1e-12));
}

TEST_CASE("the reads' order is compared with the chain's order, not the sorted one",
          "[regenotype]") {
    // In `confident`, reads carrying allele 0 are on strand 0, so the reads put allele 0 on
    // strand 0. They agree with a chain that does the same, and disagree with one that puts
    // allele 1 there. Negating Lambda moves allele 1 to strand 0, which then agrees with the
    // second chain.
    RegenotypeParams params;
    PhaseReadEvidence ev = evidence(30, 10, 10);
    LambdaTable allele0_first = confident(ev);
    LambdaTable allele1_first = confident(ev);
    for (auto& kv : allele1_first) {
        kv.second.lambda = -kv.second.lambda;
    }
    auto reversed = [&](const LambdaTable& lambda, int strand0_allele) {
        RegenotypeCounters counters;
        map<vector<int>, double> gl = flat_gl();
        phase_aware_correction(ev, model(lambda, params), RunKey{1, NO_RUN}, strand0_allele, {}, gl,
                               counters);
        REQUIRE(counters.sites_corrected == 1);
        return counters.order_reversed;
    };
    REQUIRE(reversed(allele0_first, 0) == 0);
    REQUIRE(reversed(allele0_first, 1) == 1);
    REQUIRE(reversed(allele1_first, 1) == 0);
    REQUIRE(reversed(allele1_first, 0) == 1);
    // With no chain order there is nothing to disagree with.
    REQUIRE(reversed(allele1_first, -1) == 0);
}

/// Put every read of `t` in run `run` of its phase set, all its sites there.
static LambdaTable in_run(LambdaTable t, size_t run) {
    for (auto& [key, rl] : t) {
        rl.run_parts[0].run = run;
        rl.run_parts[0].sites = rl.sites;
        rl.run_parts[0].lambda = rl.lambda;
    }
    return t;
}

/// Two runs of phase set 1, the second with correlation `correlation` with the first (see
/// `PhaseSite::run_correlation`).
static RunCorrelationTable two_runs(double correlation) {
    vector<PhaseSite> sites(2);
    for (size_t i = 0; i < 2; ++i) {
        sites[i].phase_set = 1;
        sites[i].run = i;
        sites[i].run_correlation = i == 0 ? 0.0 : correlation;
    }
    return RunCorrelationTable(sites);
}

TEST_CASE("a site whose reads all lie in its own run is scored as if there were no runs",
          "[regenotype]") {
    RegenotypeParams params;
    RegenotypeCounters counters;
    PhaseReadEvidence ev = evidence(30, 10, 25);
    map<vector<int>, double> plain = flat_gl();
    phase_aware_correction(ev, model(confident(ev), params), RunKey{1, NO_RUN}, 0, {}, plain,
                           counters);
    map<vector<int>, double> own_run = flat_gl();
    phase_aware_correction(ev, model(in_run(confident(ev), 3), params), RunKey{1, 3}, 0, {},
                           own_run, counters);
    // A site with no run of its own whose reads all lie in one run is one group too.
    map<vector<int>, double> no_site_run = flat_gl();
    phase_aware_correction(ev, model(in_run(confident(ev), 3), params), RunKey{1, NO_RUN}, 0, {},
                           no_site_run, counters);
    REQUIRE(own_run == plain);
    REQUIRE(no_site_run == plain);
    REQUIRE(counters.sites_split_runs == 0);
}

TEST_CASE("reads from two runs are oriented apart", "[regenotype]") {
    // The second half of the reads lie in a run that read phasing oriented the other way round, so
    // their strands are all reversed. Scored as one group, every heterozygous order disagrees
    // with one half and the het loses. Scored per run, the first half takes the better order and
    // the second half's order is averaged over. Its reads all say the same, so it costs ln 2
    // against the halves' being in one frame.
    RegenotypeParams params;
    RegenotypeCounters counters;
    PhaseReadEvidence ev = evidence(30, 10, 10);
    LambdaTable one_frame = confident(ev);
    LambdaTable inverted = confident(ev);
    for (size_t i = 0; i < ev.num_reads(); ++i) {
        ReadLambda& rl = inverted[ev.read_key[i]];
        if (i >= 15) {
            rl.lambda = -rl.lambda;
        }
        rl.run_parts[0].run = i >= 15 ? 1 : 0;
        rl.run_parts[0].sites = rl.sites;
        rl.run_parts[0].lambda = rl.lambda;
    }
    LambdaTable unlabelled = inverted;
    for (auto& [key, rl] : unlabelled) {
        rl.run_parts[0].run = NO_RUN;
        rl.run_parts[0].sites = 0;
        rl.run_parts[0].lambda = 0.0;
    }
    const StrandCalibration calibration{1.0, 1.0};
    map<vector<int>, double> coherent = flat_gl();
    phase_aware_correction(ev, model(one_frame, params, calibration), RunKey{1, NO_RUN}, 0, {},
                           coherent, counters);
    map<vector<int>, double> one_group = flat_gl();
    phase_aware_correction(ev, model(unlabelled, params, calibration), RunKey{1, NO_RUN}, 0, {},
                           one_group, counters);
    REQUIRE(counters.sites_split_runs == 0);
    map<vector<int>, double> per_run = flat_gl();
    phase_aware_correction(ev, model(inverted, params, calibration), RunKey{1, 0}, 0, {}, per_run,
                           counters);
    REQUIRE(counters.sites_split_runs == 1);
    REQUIRE(one_group.at({0, 1}) < per_run.at({0, 1}));
    REQUIRE(per_run.at({0, 1}) == Approx(coherent.at({0, 1}) - log(2.0)));
    REQUIRE(per_run.at({0, 0}) == coherent.at({0, 0}));
    // Trusting the panel's orientation of the two runs, here wrong, costs the het the odds against
    // the other orientation, ln(1 - p), and no more.
    map<vector<int>, double> trusting = flat_gl();
    phase_aware_correction(ev, model(inverted, params, calibration, two_runs(1.0 - 2e-5)),
                           RunKey{1, 0}, 0, {}, trusting, counters);
    const double p = two_runs(1.0 - 2e-5).agreement({1, 0}, {1, 1});
    REQUIRE(trusting.at({0, 1}) == Approx(coherent.at({0, 1}) + log(1.0 - p)));
    REQUIRE(trusting.at({0, 1}) > one_group.at({0, 1}));
    // At temper 0 the groups' sums cancel exactly, however far the panel is trusted.
    map<vector<int>, double> untempered = flat_gl();
    phase_aware_correction(ev, model(inverted, params, {0.0, 1.0}, two_runs(exp(-0.4))),
                           RunKey{1, 0}, 0, {}, untempered, counters);
    REQUIRE(untempered == flat_gl());
    untempered = flat_gl();
    phase_aware_correction(ev, model(inverted, params, {0.0, 1.0}), RunKey{1, 0}, 0, {}, untempered,
                           counters);
    REQUIRE(untempered == flat_gl());
}

TEST_CASE("a read whose other sites lie in two runs keeps the part of the site's run",
          "[regenotype]") {
    // Every read is at this site, of run 0, at one other site of run 0, and at one of run 1.
    // Leaving this site out, its strand is its run-0 part alone.
    RegenotypeParams params;
    PhaseReadEvidence ev = evidence(30, 10, 10);
    const LambdaTable coherent = confident(ev);
    unordered_map<uint64_t, double> own;
    LambdaTable mixed;
    LambdaTable plain;
    for (size_t i = 0; i < ev.num_reads(); ++i) {
        const uint64_t key = ev.read_key[i];
        const double part = coherent.at(key).lambda;
        own[key] = 0.5 * part;
        ReadLambda rl;
        rl.phase_set = 1;
        rl.sites = 3;
        rl.run_parts[0].run = 0;
        rl.run_parts[0].sites = 2;
        rl.run_parts[0].lambda = own[key] + part;
        rl.run_parts[1].run = 1;
        rl.run_parts[1].sites = 1;
        rl.run_parts[1].lambda = -0.25 * part;
        rl.lambda = rl.run_parts[0].lambda + rl.run_parts[1].lambda;
        mixed[key] = rl;
        ReadLambda one = rl;
        one.lambda = own[key] + part;
        one.run_parts[1].run = NO_RUN;
        one.run_parts[1].sites = 0;
        one.run_parts[1].lambda = 0.0;
        one.sites = 2;
        plain[key] = one;
    }
    RegenotypeCounters counters;
    map<vector<int>, double> with_mixed = flat_gl();
    phase_aware_correction(ev, model(mixed, params), RunKey{1, 0}, 0, own, with_mixed, counters);
    REQUIRE(counters.sites_split_runs == 0);
    map<vector<int>, double> without = flat_gl();
    phase_aware_correction(ev, model(plain, params), RunKey{1, 0}, 0, own, without, counters);
    REQUIRE(with_mixed.at({0, 1}) == Approx(without.at({0, 1})));
    REQUIRE(with_mixed.at({0, 1}) > flat_gl().at({0, 1}));
}

TEST_CASE("a lone read from another run adds nothing where the panel is not trusted",
          "[regenotype]") {
    // Its order is averaged over, and with equal allele lengths the average of its two terms is
    // its unphased term, so the site scores as if the read had no strand.
    RegenotypeParams params;
    RegenotypeCounters counters;
    PhaseReadEvidence ev = evidence(30, 10, 10);
    LambdaTable lone = in_run(confident(ev), 0);
    lone[ev.read_key[29]].run_parts[0].run = 1;
    LambdaTable strandless = lone;
    strandless[ev.read_key[29]].lambda = 0.0;
    strandless[ev.read_key[29]].run_parts[0].lambda = 0.0;
    map<vector<int>, double> with_lone = flat_gl();
    phase_aware_correction(ev, model(lone, params), RunKey{1, 0}, 0, {}, with_lone, counters);
    REQUIRE(counters.sites_split_runs == 1);
    map<vector<int>, double> without = flat_gl();
    phase_aware_correction(ev, model(strandless, params), RunKey{1, 0}, 0, {}, without, counters);
    REQUIRE(with_lone.at({0, 1}) == Approx(without.at({0, 1})));
}

TEST_CASE("a nested chain counts the part of its own run from a read in two runs", "[regenotype]") {
    // Each read's run-0 part points it away from strand 0, where the chain is, and its larger
    // run-1 part points it toward strand 0. The chain's strand is in run 0's frame, so only the
    // run-0 part counts, and it makes the reads count less.
    RegenotypeParams params;
    PhaseReadEvidence ev = evidence(30, 10, 10);
    LambdaTable lambda;
    for (size_t i = 0; i < ev.num_reads(); ++i) {
        ReadLambda rl;
        rl.phase_set = 1;
        rl.sites = 3;
        rl.run_parts[0].run = 0;
        rl.run_parts[0].sites = 1;
        rl.run_parts[0].lambda = -4.0;
        rl.run_parts[1].run = 1;
        rl.run_parts[1].sites = 2;
        rl.run_parts[1].lambda = 60.0;
        rl.lambda = 56.0;
        lambda[ev.read_key[i]] = rl;
    }
    const map<vector<int>, double> before = {{{0}, -20.0}, {{1}, -35.0}};
    RegenotypeCounters counters;
    map<vector<int>, double> own_run = before;
    haploid_inclusion_correction(ev, model(lambda, params), RunKey{1, 0}, +1, {}, own_run,
                                 counters);
    REQUIRE(own_run != before);
    map<vector<int>, double> other_run = before;
    haploid_inclusion_correction(ev, model(lambda, params), RunKey{1, 1}, +1, {}, other_run,
                                 counters);
    REQUIRE(other_run == before);
}

TEST_CASE("a nested chain weighs a run's reads by the panel's orientation of that run",
          "[regenotype]") {
    // The chain's strand is named in the frame of run 0, its parent's, and every read's strand
    // comes from run 1, pointing away from the chain. Where the panel orients run 1 against run 0
    // as reads would, the reads count as if they were in run 0. Where nothing is known, the two
    // orientations are equally likely.
    RegenotypeParams params;
    PhaseReadEvidence ev = evidence(30, 10, 10);
    LambdaTable lambda;
    for (size_t i = 0; i < ev.num_reads(); ++i) {
        ReadLambda rl;
        rl.lambda = -60.0;
        rl.sites = 8;
        rl.phase_set = 1;
        lambda[ev.read_key[i]] = rl;
    }
    lambda = in_run(lambda, 1);
    const map<vector<int>, double> before = {{{0}, -20.0}, {{1}, -35.0}};
    const StrandCalibration calibration{1.0, 1.0};
    RegenotypeCounters counters;
    map<vector<int>, double> same_run = before;
    haploid_inclusion_correction(ev, model(lambda, params, calibration), RunKey{1, 1}, +1, {},
                                 same_run, counters);
    REQUIRE(same_run != before);
    REQUIRE(counters.haploid_split_runs == 0);
    map<vector<int>, double> trusted = before;
    haploid_inclusion_correction(ev, model(lambda, params, calibration, two_runs(1.0 - 2e-5)),
                                 RunKey{1, 0}, +1, {}, trusted, counters);
    REQUIRE(counters.haploid_split_runs == 1);
    map<vector<int>, double> unknown = before;
    haploid_inclusion_correction(ev, model(lambda, params, calibration, two_runs(0.0)),
                                 RunKey{1, 0}, +1, {}, unknown, counters);
    for (const auto& [g, ll] : before) {
        REQUIRE(trusted.at(g) == Approx(same_run.at(g)));
        // The other orientation includes every read whole, which is no correction.
        REQUIRE(unknown.at(g) == Approx(ll + log(0.5 * exp(same_run.at(g) - ll) + 0.5)));
    }
}

namespace {

/// Two clear heterozygous sites and, between them, one whose reads tell its alleles apart poorly,
/// so that its own likelihoods favour a homozygote. All of its reads span the other two.
struct WeakSiteBetweenClearOnes {
    using Likelihoods = map<vector<int>, double>;

    PhasedHetSites sites;
    ReadStrandTable strands;
    TemperFit fit;
    GenotypeRescorer rescorer;
    NestedGraph nested;
    InMemorySiteReadSource source;
    QualAdjAlignmentScorer qual_scorer;
    MatrixAlignmentScorer plain_scorer;
    GraphAlignedAlleleLikelihoodCalculator calculator{nested.graph, source, qual_scorer,
                                                      plain_scorer};
    ReadLikelihoodSnarlCaller genotyper{calculator};
    const Likelihoods weak_lls{{{0, 0}, 0.0}, {{0, 1}, -1.0}, {{1, 1}, -20.0}};

    WeakSiteBetweenClearOnes() {
        sites.add(1, 1000, 0);
        sites.add(2, 1100, 0, 0.5F);
        sites.add(3, 1200, 0);
        weak().genotype_lls = weak_lls;
        rescorer.set_site_reader(SiteReader{nullptr, nullptr, &genotyper});
    }

    SiteScore& weak() { return *sites.site(2).score; }

    /// Phase the sites by their reads and correct their likelihoods, as one round of
    /// re-genotyping with at most `passes` linkage passes does.
    bool rescore(size_t passes, bool enable = true) {
        ReadPhaser phaser;
        phaser.configure(true, ReadPhasingParams());
        phaser.phase(sites.staged, sites.phases, strands, PhasedHetSites::phase_set_id);
        RegenotypeParams params;
        params.temper = 1.0;
        rescorer.configure(enable, params, passes);
        return rescorer.rescore(sites.staged, sites.phases, strands, fit,
                                PhasedHetSites::phase_set_id, false);
    }
};

}

TEST_CASE("Reads whose strands their other sites give move a weak site to the heterozygote",
          "[regenotype]") {
    WeakSiteBetweenClearOnes fixture;
    REQUIRE(fixture.rescore(2));
    // If these failed, re-genotyping would not use the phase of the reads, or would change a
    // homozygote, which the phase says nothing about.
    const auto& lls = fixture.weak().genotype_lls;
    REQUIRE(lls.at({0, 1}) > lls.at({0, 0}));
    REQUIRE(lls.at({0, 0}) == 0.0);
    REQUIRE(lls.at({1, 1}) == -20.0);
    REQUIRE(fixture.rescorer.last_counters().moved_hom_to_het == 1);
    // If this failed, GQ would be that of the genotype the site no longer has.
    REQUIRE(fixture.weak().gq > 0.0);

    // If these failed, each round would add its correction to the last round's.
    const double once = lls.at({0, 1});
    REQUIRE(*fixture.weak().uncorrected_lls == fixture.weak_lls);
    fixture.rescore(2);
    REQUIRE(fixture.weak().genotype_lls.at({0, 1}) == Approx(once));
}

TEST_CASE("Re-genotyping leaves likelihoods alone where it has nothing to say or may not say it",
          "[regenotype]") {
    WeakSiteBetweenClearOnes fixture;

    SECTION("With one linkage pass the correction is counted and thrown away") {
        // If this failed, GL and QUAL would change while the genotypes stood still.
        REQUIRE(fixture.rescore(1));
        REQUIRE(fixture.rescorer.last_counters().sites_would_move == 1);
        REQUIRE(fixture.weak().genotype_lls == fixture.weak_lls);
        REQUIRE(fixture.weak().uncorrected_lls == nullptr);
    }

    SECTION("When it is off") {
        // If this failed, the option that turns re-genotyping off would not.
        REQUIRE(!fixture.rescore(2, false));
        REQUIRE(fixture.weak().genotype_lls == fixture.weak_lls);
    }

    SECTION("At a site none of whose reads spans another site") {
        for (uint64_t& key : fixture.weak().phase_evidence->read_key) {
            key += 1000;
        }
        // If this failed, a site would confirm its own genotype with its own reads.
        REQUIRE(!fixture.rescore(2));
        REQUIRE(fixture.weak().genotype_lls == fixture.weak_lls);
    }

    SECTION("At a site with no reads") {
        fixture.weak().phase_evidence.reset();
        // If this failed, a site with no evidence would be corrected or would crash the pass.
        REQUIRE(!fixture.rescore(2));
        REQUIRE(fixture.weak().genotype_lls == fixture.weak_lls);
    }
}

TEST_CASE("RoundHistory finds the first round that reached a state", "[regenotype]") {
    RoundHistory history;
    RoundHistory::State one{{10, {0, 1, 2}}, {20, {1, 1, 2}}};
    RoundHistory::State two{{10, {0, 0, 2}}, {20, {1, 1, 2}}};
    history.remember(one);
    history.remember(two);
    REQUIRE(history.rounds() == 2);
    REQUIRE(history.first_round_with(one) == 1);
    REQUIRE(history.first_round_with(two) == 2);
    REQUIRE(history.first_round_with(RoundHistory::State{{10, {0, 1, 2}}}) == 0);

    // The same state filed in another order is the same state.
    RoundHistory::State reordered;
    reordered[20] = {1, 1, 2};
    reordered[10] = {0, 0, 2};
    REQUIRE(history.first_round_with(reordered) == 2);
}

TEST_CASE("RoundHistory does not match different states with equal hashes",
          "[regenotype]") {
    // Mixing a site's fields as base-1000003 digits makes these two sites hash alike, since
    // 1 * 1000003 + 0 == 0 * 1000003 + 1000003.
    RoundHistory history;
    history.remember(RoundHistory::State{{0, {-3, -2, 0}}});
    REQUIRE(history.first_round_with(RoundHistory::State{{0, {-3, -3, 1000003}}}) == 0);
}

}
}
