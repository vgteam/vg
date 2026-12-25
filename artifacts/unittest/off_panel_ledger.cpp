/// \file off_panel_ledger.cpp
///
/// Unit tests for OffPanelLedger, which counts what became of the off-panel candidates.

#include "../../src/unittest/catch.hpp"
#include "../off_panel_ledger.hpp"
#include "support/captured_stderr.hpp"

#include <string>
#include <vector>

namespace vg {
namespace unittest {

using namespace vg::multipass;

namespace {

/// A read source with no reads, which counted a substitution, a deletion and an insertion.
struct CountedCandidates : public SiteReadSource {
    void for_each_read(const vector<pair<nid_t, nid_t>>& /*ranges*/,
                       const function<void(const SiteRead&)>& /*iteratee*/) const override {
        // It has no reads.
    }
    size_t get_read_count() const override { return 0; }
    vector<EditCandidate> counted_edit_candidates() const override {
        vector<EditCandidate> candidates(3);
        candidates[1].kind = 'D';
        candidates[2].kind = 'I';
        return candidates;
    }
};

}

TEST_CASE("The off-panel ledger counts each candidate by where it was placed and if it was staged",
          "[off_panel_ledger]") {
    const CountedCandidates source;
    OffPanelLedger ledger;
    ledger.configure(&source, EditCallBar());
    REQUIRE(ledger.is_enabled());
    REQUIRE(ledger.outcomes() == nullptr);
    ledger.open(1);
    REQUIRE(ledger.outcomes() != nullptr);
    ledger.outcomes()->add(EditOutcome{'S', "top", true});
    ledger.outcomes()->add(EditOutcome{'S', "top", false});
    ledger.outcomes()->add(EditOutcome{'S', "nested", true});
    ledger.outcomes()->add(EditOutcome{'D', "nested", true});
    ledger.outcomes()->add(EditOutcome{'I', "nested", false});
    ledger.outcomes()->add(EditOutcome{'I', "walk_leaves_site", false});

    const string report = captured_stderr([&]() { ledger.report(7); });
    // If these failed, the log would misstate how many off-panel sites were called.
    REQUIRE(report.find("3 candidates counted") != string::npos);
    REQUIRE(report.find("2 top-level and 3 nested sites, 1 left unplaced; 3 staged")
            != string::npos);
    REQUIRE(report.find("7 nodes' top-level sites") != string::npos);
    REQUIRE(report.find("2 of the candidates are indels; 1 indels staged") != string::npos);
}

TEST_CASE("The off-panel ledger is silent when off-panel detection is off", "[off_panel_ledger]") {
    // If this failed, a run without off-panel detection would crash or report on it.
    const OffPanelLedger ledger;
    REQUIRE(!ledger.is_enabled());
    REQUIRE(captured_stderr([&]() { ledger.report(0); }).empty());
}

}
}
