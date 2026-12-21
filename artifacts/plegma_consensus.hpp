#ifndef VG_PLEGMA_CONSENSUS_HPP_INCLUDED
#define VG_PLEGMA_CONSENSUS_HPP_INCLUDED

/** \file
 * The consensus of reads that span one window, built by plegma's partial order alignment.
 *
 * plegma (https://github.com/kokyriakidis/plegma) is linked in where vg is built with
 * `make plegma=on PLEGMA_DIR=<a plegma tree with build/libplegma.a>`.
 */

#include <cstdint>
#include <memory>
#include <optional>
#include <string>
#include <vector>

namespace vg {

using namespace std;

/// An immutable homopolymer error model loaded by plegma, safe to share across threads.
struct PlegmaModel;

/// Read strand codes matching plegma.h (PLEGMA_STRAND_*).
constexpr int32_t PLEGMA_READ_STRAND_FORWARD = 0;
constexpr int32_t PLEGMA_READ_STRAND_REVERSE = 1;
constexpr int32_t PLEGMA_READ_STRAND_UNKNOWN = 2;

/// Return whether this vg was built with plegma.
bool have_plegma();

/**
 * Load a shasta2-format CSV homopolymer error model for plegma.
 *
 * @return A shared immutable model, or null if this vg was built without plegma or loading fails.
 *         On failure, `error_out` receives the error message.
 */
shared_ptr<const PlegmaModel> load_plegma_model(const string& path, string& error_out);

/**
 * Return the consensus of `reads`, which all span one window from end to end in one orientation.
 *
 * The reads are aligned to one partial order graph, each to the whole graph, and the consensus
 * is the graph's heaviest path, polished against the reads (plegma's defaults). When `model` is
 * given, plegma chooses each homopolymer run's most likely length using `model` and `strands`
 * (or unknown strand when `strands` is null).
 *
 * Safe to call from several threads at once.
 *
 * @return Nothing if this vg was built without plegma, or plegma gives no single consensus.
 */
optional<string> plegma_consensus(const vector<const string*>& reads,
                                  const vector<int32_t>* strands = nullptr,
                                  const PlegmaModel* model = nullptr);

}

#endif
