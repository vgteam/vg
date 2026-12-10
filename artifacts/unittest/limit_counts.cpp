/// \file unittest/limit_counts.cpp
///
/// Unit tests for the limits vg call counts or stops at.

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

}
}
