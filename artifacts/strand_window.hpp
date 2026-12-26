#ifndef VG_STRAND_WINDOW_HPP_INCLUDED
#define VG_STRAND_WINDOW_HPP_INCLUDED

/** \file strand_window.hpp
 *
 * Where the two called strands run over the reference around a site, and the bases they and the
 * reference have there.
 */

#include <functional>
#include <string>
#include <unordered_map>
#include <unordered_set>
#include <utility>
#include <vector>

#include "proposal_parts.hpp"
#include "allele_splicer.hpp"
#include "staged_site.hpp"

namespace vg::multipass {

using namespace std;

/// Return the bases of `path` from its first step on any of `nodes` to its last, inclusive: the
/// stretch of reference those nodes span, nodes the path visits between them included. Return no
/// bases where the path visits none of `nodes`. Where the path visits a node more than once, one
/// of its visits is taken.
string reference_stretch(const PathPositionHandleGraph& graph, path_handle_t path,
                         const unordered_set<nid_t>& nodes);

/// Visit the steps that strand `strand` takes after `from`, reading on the way `from` faces:
/// along the reference path `path`, with the strand's allele of each edit site of `edits_on`
/// on it, and along the strand's walk across each top-level site of `entered` that it enters,
/// other than `left`. Visit each step's node, read the way the walk reads it, and its bases,
/// until `visit` returns false or the path ends. Each node's bases carry the strand's changes at
/// the edit sites on it, however the node is reached and read. A site the strand has no walk
/// across is followed along
/// the path; where `off_walk` is given, it is set before the first such step.
void walk_on(const PathPositionHandleGraph& graph, const AlleleSplicer& splicer,
             const unordered_map<handle_t, pair<const StagedSite*, bool>>& entered,
             const unordered_map<nid_t, vector<const StagedSite*>>& edits_on, path_handle_t path,
             handle_t from, int strand, const StagedSite* left,
             const function<bool(handle_t, const string&)>& visit, bool* off_walk = nullptr);

}

#endif
