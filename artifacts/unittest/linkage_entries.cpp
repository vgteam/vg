/// \file linkage_entries.cpp
/// Tests for the table that holds the entries of the linkage layer, and its limits.

#include <limits>
#include <stdexcept>
#include <vector>

#include "../../src/unittest/catch.hpp"
#include "../limit_counts.hpp"
#include "../linkage_entries.hpp"

namespace vg {
namespace unittest {

using namespace std;


/// A biallelic diploid site in compact form, with candidate traversals 3 and 5.
static CompactSite biallelic_compact(float ln_het) {
    CompactSite cs;
    cs.space = {3, 5};
    cs.gls = {0.0f, ln_het, -10.0f};
    cs.ci = 0;
    cs.cj = 1;
    cs.site_ploidy = 2;
    cs.ok = true;
    return cs;
}

TEST_CASE("Sites with many alleles keep every allele, and only overflowing fields stop the run",
          "[linkage_entries][limits]") {
    SECTION("a site with more than 127 alleles is filed with every allele") {
        const size_t alleles = 300;
        EntryTable table(alleles);
        EntryTable::Entry e;
        e.record_key = 7;
        e.contig = table.contig_id("chr1");
        CompactSite cs;
        vector<int> panel(alleles);
        for (size_t a = 0; a < alleles; ++a) {
            cs.space.push_back((int)a);
            panel[a] = (int)a;
        }
        cs.gls.assign(alleles * (alleles + 1) / 2, -1.0f);
        cs.ci = 0;
        cs.cj = (int)alleles - 1;
        cs.site_ploidy = 2;
        cs.ok = true;
        table.add(e, cs, panel);
        REQUIRE(table[0].num_alleles == alleles);
        REQUIRE(table.haplotype_allele(table[0], 200) == 200);
    }
    SECTION("an entry keeps a crossing set of any width") {
        EntryTable table(1);
        EntryTable::Entry e;
        e.record_key = 7;
        CrossingSet wide;
        wide.insert(3);
        wide.insert(130);
        table.add(e, biallelic_compact(-1.0f), {3}, wide);
        table.add(e, biallelic_compact(-1.0f), {3});
        REQUIRE(table.crossing_of(table[0]) == wide);
        REQUIRE(table.crossing_of(table[1]).empty());
    }
    SECTION("an offset past 32 bits, a traversal past 65,535 or an allele past 32,767 stops the run") {
        // Any of them would name another site's slices, another traversal or another allele.
        REQUIRE(narrow_field_error("chr1:100", numeric_limits<uint32_t>::max(), 65535, 32767)
                    .empty());
        REQUIRE(narrow_field_error("chr1:100", (size_t)numeric_limits<uint32_t>::max() + 1, -1)
                == "the linkage model's arena offset 4294967296 at site chr1:100 passes its "
                   "32-bit limit of 4294967295");
        REQUIRE(narrow_field_error("chr1:100", 0, 70000)
                == "traversal 70000 at site chr1:100 passes the linkage model's 16-bit limit of "
                   "65535");
        REQUIRE(narrow_field_error("chr1:100", 0, -1, 40000)
                == "allele 40000 at site chr1:100 passes the linkage model's 16-bit limit of "
                   "32767");
    }
}

TEST_CASE("An entry table finds each key's live entry and keeps every slice in place",
          "[linkage_entries]") {
    EntryTable table(2);
    EntryTable::Entry e;
    e.record_key = 7;
    e.contig = table.contig_id("chr1");
    e.level = 1;
    // Haplotype 0 carries traversal 5, and haplotype 1 does not visit the site.
    table.add(e, biallelic_compact(-1.0f), {5, -1});
    table.add(e, biallelic_compact(-2.0f), {3, 3});

    REQUIRE(table.contig_id("chr1") == 0);
    REQUIRE(table.contig_id("chr2") == 1);
    REQUIRE(table.contig_name(1) == "chr2");
    REQUIRE(table.size() == 2);
    REQUIRE(table.at_level(1) == vector<uint32_t>{0, 1});
    REQUIRE(table.at_level(5).empty());
    // The second entry for key 7 is counted but not live.
    REQUIRE(table.num_duplicate_live_keys() == 1);
    REQUIRE(table.live_index(7) == 0);
    REQUIRE(table.live_index(8) == EntryTable::NO_ENTRY);

    const EntryTable::Entry& first = table[0];
    REQUIRE(table.traversal_at(first, 1) == 5);
    REQUIRE(table.traversal_at(first, 2) == -1);
    REQUIRE(table.likelihood_at(first, 1) == -1.0f);
    REQUIRE(table.haplotype_allele(first, 0) == 1);
    REQUIRE(table.haplotype_allele(first, 1) == -1);

    // An unchanged space is overwritten in place.
    REQUIRE(table.replace_site_data(table[0], biallelic_compact(-3.0f), {5, -1}));
    REQUIRE(table[0].gl_offset == 0);
    REQUIRE(table.likelihood_at(table[0], 1) == -3.0f);

    // A wider space gets new slices, and leaves the second entry's alone.
    CompactSite wider = biallelic_compact(-4.0f);
    wider.space = {3, 5, 6};
    wider.gls = {0.0f, -4.0f, -9.0f, -9.0f, -9.0f, -9.0f};
    REQUIRE(table.replace_site_data(table[0], wider, {6, -1}));
    REQUIRE(table[0].num_alleles == 3);
    REQUIRE(table.traversal_at(table[0], 2) == 6);
    REQUIRE(table.haplotype_allele(table[0], 0) == 2);
    REQUIRE(table.likelihood_at(table[1], 1) == -2.0f);

    // Retracting the live entry makes the next one live, and then leaves none.
    REQUIRE(table.retract(7));
    REQUIRE(table.live_index(7) == 1);
    REQUIRE(table.retract(7));
    REQUIRE(table.live_index(7) == EntryTable::NO_ENTRY);
    REQUIRE(!table.retract(7));
}

}
}
