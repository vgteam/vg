/// \file read_strands.cpp
///
/// Unit tests for the strand each read came from, and how far it is believed.

#include <cmath>
#include <functional>
#include <map>
#include <string>
#include <string_view>
#include <vector>

#include "../../src/unittest/catch.hpp"
#include "../limit_counts.hpp"
#include "../read_strands.hpp"

namespace vg {
namespace unittest {

using namespace std;
using namespace vg::multipass;

TEST_CASE("A temper fit skipped for too few strand checks is counted", "[read_strands][limits]") {
    RegenotypeParams params;
    RegenotypeCounters counters;
    clear_limit_counts();
    fit_calibration({}, {}, LambdaTable(), params, counters);
    const LimitCount skipped = limit_count(Limit::temper_checks);
    REQUIRE(skipped.times == 1);
    REQUIRE(skipped.largest == 0);
    REQUIRE(skipped.limit == params.fit_min_per_bin);
    REQUIRE(limit_count(Limit::temper_cap).times == 0);
}

TEST_CASE("leave-one-out equals accumulating without the site", "[read_strands]") {
    // The subtraction is the whole of the leave-one-out, and it has to be exact rather than
    // close: if a site's own evidence leaks into the prior that re-genotypes it, the site
    // confirms itself and the arm measures its own assumption.
    vector<PhaseSite> sites;
    for (size_t s = 0; s < 4; ++s) {
        PhaseSite site;
        site.record_key = s;
        site.phase_set = 1;
        site.position = 100 * s;
        for (size_t i = 0; i < 10; ++i) {
            site.read_key.push_back((uint64_t)(i + 1));
            site.q0.push_back((i % 2 == 0) ? 0.98f : 0.02f);
            site.c.push_back(0.9f);
        }
        sites.push_back(site);
    }
    RegenotypeCounters counters;
    LambdaTable all;
    accumulate_lambda(sites, {}, all, counters);

    // Drop site 2 and accumulate again: that is what the subtraction must reproduce.
    vector<PhaseSite> without;
    for (const PhaseSite& s : sites) {
        if (s.record_key != 2) {
            without.push_back(s);
        }
    }
    RegenotypeCounters c2;
    LambdaTable minus_one;
    accumulate_lambda(without, {}, minus_one, c2);

    unordered_map<uint64_t, double> own;
    site_own_log_odds(sites[2], false, own);
    for (const auto& kv : minus_one) {
        const double by_subtraction = all.at(kv.first).lambda - own.at(kv.first);
        REQUIRE(by_subtraction == Approx(kv.second.lambda).epsilon(1e-12));
    }
}

TEST_CASE("a flipped site enters Lambda with the opposite sign", "[read_strands]") {
    // `read_phase_flips` swaps a site's slot order after the PhaseSites were built, so a site in the
    // flip set describes the panel's order, not the chosen one, and its contribution must enter
    // with the opposite sign.
    PhaseSite site;
    site.record_key = 7;
    site.phase_set = 1;
    site.position = 0;
    for (size_t i = 0; i < 8; ++i) {
        site.read_key.push_back((uint64_t)(i + 1));
        site.q0.push_back(0.95f);
        site.c.push_back(0.9f);
    }
    RegenotypeCounters ca, cb;
    LambdaTable plain, flipped;
    accumulate_lambda({site}, {}, plain, ca);
    accumulate_lambda({site}, {site.record_key}, flipped, cb);
    for (const auto& kv : plain) {
        REQUIRE(flipped.at(kv.first).lambda == Approx(-kv.second.lambda).epsilon(1e-12));
    }
    REQUIRE(plain.at(1).lambda > 0.0);
}

TEST_CASE("a paired mate counts once", "[read_strands]") {
    // Paired mates share a read name and so a read_key, but the read source keeps both, as separate
    // rows under one key. A fragment lies on one strand, so it counts once. `merge_mates` leaves
    // one row per key, and a site that still holds several adds the key once.
    PhaseSite site;
    site.record_key = 1;
    site.phase_set = 1;
    site.position = 0;
    for (size_t i = 0; i < 4; ++i) {
        site.read_key.push_back(42);   // one fragment, four rows
        site.q0.push_back(0.95f);
        site.c.push_back(0.9f);
    }
    PhaseSite single = site;
    single.read_key.assign(1, 42);
    single.q0.assign(1, 0.95f);
    single.c.assign(1, 0.9f);

    RegenotypeCounters ca, cb;
    LambdaTable many, one;
    accumulate_lambda({site}, {}, many, ca);
    accumulate_lambda({single}, {}, one, cb);
    REQUIRE(many.size() == 1);
    REQUIRE(many.at(42).lambda == Approx(one.at(42).lambda).epsilon(1e-12));
    REQUIRE(many.at(42).sites == 1);
}

TEST_CASE("at temper 0 every read's log-odds are 0, whatever the ceiling", "[read_strands]") {
    // A temper of 0 must change nothing, so every read's log-odds must be 0 there for any
    // ceiling c. At tau = 0 the sigmoid is 1/2, so the probability is c / 2 + (1 - c) / 2 = 1/2,
    // and its logit is 0.
    for (double c : {1.0, 0.99, 0.95, 0.5, 0.01}) {
        for (double lam : {0.0, 17.3, -1215.0, 1e9, -1e-9}) {
            REQUIRE(StrandCalibration{0.0, c}.log_odds(lam) == 0.0);
        }
    }
}

TEST_CASE("the ceiling caps how confident a read may be", "[read_strands]") {
    // A read with |Lambda| = 1215, at a temper of about 0.05, has tau * Lambda of about 60. With
    // a ceiling of 1, its strand probability is within 1e-12 of 1, so its log-odds are large.
    // With a ceiling of 0.95, the probability is at most 0.975, and the log-odds are at most
    // about 3.7.
    const double tau = 0.0498438;
    const double wild = StrandCalibration{tau, 1.0}.log_odds(1215.0);
    const double held = StrandCalibration{tau, 0.95}.log_odds(1215.0);
    REQUIRE(wild > 20.0);
    REQUIRE(held < 5.0);
    REQUIRE(std::isfinite(wild));   // clamped off 1, or the logit is infinite
    // Under the ceiling, the log-odds still grow with |Lambda|, and negating Lambda negates them.
    REQUIRE(StrandCalibration{tau, 0.95}.log_odds(102.0) < held);
    REQUIRE(StrandCalibration{tau, 0.95}.log_odds(-1215.0) == Approx(-held).epsilon(1e-12));
}

TEST_CASE("the later rounds temper with the ceiling the first round fitted against",
          "[read_strands]") {
    // The first round fits the temper against the ceiling it was given, and the later rounds
    // reuse that fit rather than fitting again, so they must reuse the ceiling too.
    RegenotypeCounters first_round;
    first_round.calibration = StrandCalibration{0.05, 0.9};
    multipass::TemperFit fit;
    fit.keep(first_round);

    RegenotypeCounters later_round;
    fit.restore(later_round);
    REQUIRE(later_round.calibration.temper == 0.05);
    REQUIRE(later_round.calibration.ceiling == 0.9);
}

TEST_CASE("a read's strand comes from one run, leaving out the site being corrected",
          "[read_strands]") {
    // Three sites of run 2, with log-odds 3 in all, and one of run 5, with log-odds 1.
    ReadLambda rl;
    rl.sites = 4;
    rl.lambda = 4.0;
    rl.run_parts[0] = {2, 3, 3.0};
    rl.run_parts[1] = {5, 1, 1.0};
    auto strand = [&](size_t site_run, bool has_own, double own) {
        const ReadStrand s = read_strand(rl, site_run, has_own, own);
        return std::make_pair(s.run.run, s.log_odds);
    };
    // Off the site's runs, the larger part counts.
    REQUIRE(strand(NO_RUN, false, 0.0) == std::make_pair(size_t(2), 3.0));
    // Leaving out the one site of run 5 leaves only run 2, and the whole sum counts.
    REQUIRE(strand(5, true, 1.0) == std::make_pair(size_t(2), 3.0));
    // At a site of run 2, the part of run 2 counts, whichever is larger.
    REQUIRE(strand(2, true, 2.5) == std::make_pair(size_t(2), 0.5));
    // At a site of run 5 the read is not at, the part of run 5 counts.
    REQUIRE(strand(5, false, 0.0) == std::make_pair(size_t(5), 1.0));
    // A read in more than two runs has no strand.
    rl.many_runs = true;
    REQUIRE(strand(2, true, 1.0) == std::make_pair(NO_RUN, 0.0));
    // A read on no other site has no strand either.
    ReadLambda alone;
    alone.sites = 1;
    alone.lambda = 2.0;
    alone.run_parts[0] = {2, 1, 2.0};
    REQUIRE(read_strand(alone, 2, true, 2.0).log_odds == 0.0);
    REQUIRE(read_strand(alone, NO_RUN, false, 0.0).run.run == 2);
}

TEST_CASE("accumulate_lambda keeps each run's part of a read's log-odds", "[read_strands]") {
    // Read 7 is at three sites: two in run 0 and one in run 1.
    vector<PhaseSite> sites(3);
    for (size_t i = 0; i < sites.size(); ++i) {
        sites[i].record_key = i + 1;
        sites[i].phase_set = 1;
        sites[i].run = i < 2 ? 0 : 1;
        sites[i].read_key = {7};
        sites[i].q0 = {i == 2 ? 0.1f : 0.9f};
        sites[i].c = {0.9f};
    }
    LambdaTable lambda;
    RegenotypeCounters counters;
    accumulate_lambda(sites, {}, lambda, counters);
    const ReadLambda& rl = lambda.at(7);
    REQUIRE(rl.run_parts[0].run == 0);
    REQUIRE(rl.run_parts[0].sites == 2);
    REQUIRE(rl.run_parts[1].run == 1);
    REQUIRE(rl.run_parts[1].sites == 1);
    REQUIRE(rl.run_parts[0].lambda == Approx(2.0 * site_read_log_odds(0.9, 0.9)));
    REQUIRE(rl.run_parts[1].lambda == Approx(site_read_log_odds(0.1, 0.9)));
    REQUIRE(rl.lambda == Approx(rl.run_parts[0].lambda + rl.run_parts[1].lambda));
    REQUIRE(!rl.many_runs);
    // A fourth site in a third run is one run too many to keep apart.
    sites.push_back(sites[0]);
    sites.back().record_key = 4;
    sites.back().run = 2;
    LambdaTable more;
    accumulate_lambda(sites, {}, more, counters);
    REQUIRE(more.at(7).many_runs);
}

TEST_CASE("two runs are trusted to be oriented alike as far as their correlations say",
          "[read_strands]") {
    const PanelErrorModel errors {1e-5, 0.01, true};
    REQUIRE(errors.correlation(0) == Approx(0.98 * 0.98));
    REQUIRE(errors.correlation(50000) == Approx(0.98 * 0.98 * exp(-1.0)));
    const double c = errors.correlation(1000);
    REQUIRE(errors.vote(1000) == Approx(log10((1.0 + c) / (1.0 - c))));
    REQUIRE(PanelErrorModel().correlation(10) == 0.0);
    REQUIRE(PanelErrorModel().vote(10) == 0.0);
    // Three runs, the second with correlation 0.5 with the first and the third 0.4 with the second.
    vector<PhaseSite> sites(3);
    for (size_t i = 0; i < 3; ++i) {
        sites[i].phase_set = 1;
        sites[i].run = i;
    }
    sites[1].run_correlation = 0.5;
    sites[2].run_correlation = 0.4;
    const RunCorrelationTable table(sites);
    REQUIRE(table.agreement({1, 0}, {1, 2}) == Approx(0.6));
    REQUIRE(table.agreement({1, 2}, {1, 1}) == Approx(0.7));
    REQUIRE(table.agreement({1, 1}, {1, 1}) == 1.0);
    REQUIRE(table.agreement({1, 0}, {2, 1}) == 0.5);
    REQUIRE(table.agreement({1, 0}, {1, NO_RUN}) == 0.5);
    REQUIRE(RunCorrelationTable().agreement({1, 0}, {1, 1}) == 0.5);
    // A strand seen from another run shrinks towards 0 with the agreement.
    REQUIRE(reoriented_log_odds(3.0, 1.0) == Approx(3.0));
    REQUIRE(reoriented_log_odds(-3.0, 0.5) == 0.0);
    const double shrunk = log((0.75 * exp(3.0) + 0.25) / (0.25 * exp(3.0) + 0.75));
    REQUIRE(reoriented_log_odds(-3.0, 0.75) == Approx(-shrunk));
}

TEST_CASE("A strand from another phase set is NaN in the anchor path, and no strand is 0",
          "[read_strands]") {
    // When homozygous sites are split for the anchors, a NaN read is dropped from a split site and
    // a 0 read is placed by a coin, so the two must stay distinct here. Re-genotyping does not use
    // this lookup, and gives both 0.
    auto key = [](const string& name) { return (uint64_t)std::hash<std::string_view>{}(name); };
    // Each read carries the allele in slot 0, so each site it is on points it to strand 0.
    auto site = [&](size_t record_key, size_t phase_set, const vector<string>& reads) {
        PhaseSite s;
        s.record_key = record_key;
        s.phase_set = phase_set;
        for (const string& name : reads) {
            s.read_key.push_back(key(name));
            s.q0.push_back(0.9f);
            s.c.push_back(1.0f);
        }
        return s;
    };
    ReadStrandTable strands;
    // "here" is on two sites of phase set 7, "elsewhere" on one site of phase set 9, and "both" on
    // one site of each.
    strands.sites() = {site(10, 7, {"here", "both"}), site(11, 7, {"here"}),
                       site(12, 9, {"elsewhere", "both"})};
    // Site 1 is in phase set 7 and has no read evidence of its own. Site 2 has no phase set.
    auto call = [](size_t record_key, size_t phase_set) {
        PhaseCall pc;
        pc.record_key = record_key;
        pc.phase_set = phase_set;
        return pc;
    };
    strands.build_lambda({call(1, 7), call(12, 9)},
                         [](const string&, size_t phase_set) { return phase_set; },
                         StrandCalibration{1.0, 1.0}, RegenotypeParams());

    const double here = strands.read_strand_log_odds(1, "here");
    REQUIRE(std::isfinite(here));
    REQUIRE(here > 0.0);
    REQUIRE(std::isnan(strands.read_strand_log_odds(1, "elsewhere")));
    REQUIRE(std::isnan(strands.read_strand_log_odds(1, "both")));
    REQUIRE(strands.read_strand_log_odds(1, "unseen") == 0.0);

    // A site with no phase set takes any read found in one phase set, but not one found in two.
    REQUIRE(strands.read_strand_log_odds(2, "elsewhere") > 0.0);
    REQUIRE(std::isnan(strands.read_strand_log_odds(2, "both")));

    // A site's own evidence is left out, so a read on no other site has no strand there.
    REQUIRE(strands.read_strand_log_odds(10, "here") > 0.0);
    REQUIRE(strands.read_strand_log_odds(10, "here") < here);
    REQUIRE(strands.read_strand_log_odds(12, "elsewhere") == 0.0);
}

TEST_CASE("A strand from another run counts in the anchor path as far as the runs correlate",
          "[read_strands]") {
    // Reads fix one run's strands relative to each other but not to another run's. At a site of
    // run 0, a read whose other sites lie in run 1 has no strand to tilt its slot by where the
    // runs' correlation is 0, and its own strand where the correlation is all but 1. A read whose
    // other sites lie in both runs keeps the part from run 0.
    auto key = [](const string& name) { return (uint64_t)std::hash<std::string_view>{}(name); };
    auto site = [&](size_t record_key, size_t run, const vector<string>& reads, float q0) {
        PhaseSite s;
        s.record_key = record_key;
        s.phase_set = 7;
        s.run = run;
        s.run_correlation = 0.0;
        for (const string& name : reads) {
            s.read_key.push_back(key(name));
            s.q0.push_back(q0);
            s.c.push_back(1.0f);
        }
        return s;
    };
    ReadStrandTable strands;
    // Site 20 is in run 0. "near" is also on site 21 of run 0, "far" on site 30 of run 1, and
    // "both" on both, where site 30 points it the other way.
    strands.sites() = {site(20, 0, {"near", "far", "both"}, 0.9f),
                       site(21, 0, {"near", "both"}, 0.9f), site(30, 1, {"far", "both"}, 0.1f)};
    PhaseCall pc;
    pc.record_key = 20;
    pc.phase_set = 7;
    strands.build_lambda({pc}, [](const string&, size_t phase_set) { return phase_set; },
                         StrandCalibration{1.0, 1.0}, RegenotypeParams());
    strands.run_correlations() = RunCorrelationTable(strands.sites());
    const double near = strands.read_strand_log_odds(20, "near");
    REQUIRE(near > 0.0);
    REQUIRE(strands.read_strand_log_odds(20, "far") == 0.0);
    REQUIRE(strands.read_strand_log_odds(20, "both") == Approx(near));
    // Where the runs' correlation is all but 1, a strand from run 1 counts as fully as one from
    // run 0.
    strands.sites()[2].run_correlation = 1.0 - 1e-6;
    strands.run_correlations() = RunCorrelationTable(strands.sites());
    REQUIRE(strands.read_strand_log_odds(20, "far") == Approx(-near).epsilon(1e-4));
}

}
}
