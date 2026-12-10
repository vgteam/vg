/// \file unittest/limit_counts.cpp
///
/// Unit tests for the limits vg call counts or stops at.

#include <sstream>
#include <string>

#include "../../src/unittest/catch.hpp"
#include "../limit_counts.hpp"

namespace vg {
namespace unittest {

TEST_CASE("Nesting past 255 levels stops the run", "[limits]") {
    REQUIRE(nesting_error("the site at chr1:10", 255).empty());
    REQUIRE(nesting_error("the site at chr1:10", 256)
            == "the site at chr1:10 lies 256 nested snarls deep, past vg call's limit of 255");
}

TEST_CASE("Read filters are reported after the limits, under their own prefix", "[limits]") {
    clear_limit_counts();
    count_limit(Limit::offpanel_mapq, 0, 3, 5);
    count_limit(Limit::vcf_line, 0, 7, 6);
    std::ostringstream out;
    report_limits(out);
    clear_limit_counts();
    REQUIRE(out.str()
            == "[vg call] limits: vcf-line: 1 records too long to write; largest 7 against 6\n"
               "[vg call] filters: offpanel-mapq: 1 reads left out of off-panel counts; largest 3 "
               "against 5\n");
}

}
}
