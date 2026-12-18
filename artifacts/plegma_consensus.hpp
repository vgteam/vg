#ifndef VG_PLEGMA_CONSENSUS_HPP_INCLUDED
#define VG_PLEGMA_CONSENSUS_HPP_INCLUDED

/** \file
 * The consensus of reads that span one window, built by plegma's partial order alignment.
 *
 * plegma (https://github.com/kokyriakidis/plegma) is linked in where vg is built with
 * `make plegma=on PLEGMA_DIR=<a plegma tree with build/libplegma.a>`.
 */

#include <optional>
#include <string>
#include <vector>

namespace vg {

using namespace std;

/// Return whether this vg was built with plegma.
bool have_plegma();

/**
 * Return the consensus of `reads`, which all span one window from end to end in one orientation.
 *
 * The reads are aligned to one partial order graph, each to the whole graph, and the consensus
 * is the graph's heaviest path, polished against the reads (plegma's defaults).
 *
 * Safe to call from several threads at once.
 *
 * @return Nothing if this vg was built without plegma, or plegma gives no single consensus.
 */
optional<string> plegma_consensus(const vector<const string*>& reads);

}

#endif
