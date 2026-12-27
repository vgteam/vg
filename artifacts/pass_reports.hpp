#ifndef VG_PASS_REPORTS_HPP_INCLUDED
#define VG_PASS_REPORTS_HPP_INCLUDED

#include <cstddef>
#include <unordered_set>
#include <vector>

#include "descent_policy.hpp"
#include "genotype_linker.hpp"
#include "linkage_collector.hpp"
#include "read_strand_table.hpp"
#include "staged_site.hpp"

/** \file
 * The reports, on stderr, of what the passes of `MultiPassCaller` did.
 */

namespace vg::multipass {

using namespace std;

/// Report what nested descent did: the depth histogram, and how many children it skipped and
/// why.
///
/// Do nothing in a run without nested descent.
void report_descent(const DescentCounters& descent_counters);

/// Report the memory kept for the staged sites, and what the linkage pass did.
void report_linkage_pass(StagedSiteTable& staged_sites, const ReadStrandTable& read_strands,
                         const GenotypeLinker::PassCounts& counts);

/// Report how many sites `calls` phases, and how many of them the panel leaves in doubt.
/// `emitted_records` holds the record keys of the sites with a line.
void report_phasing(const vector<LinkageCollector::PhaseCall>& calls,
                    const unordered_set<size_t>& emitted_records);

}

#endif
