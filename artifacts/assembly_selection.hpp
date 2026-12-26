#ifndef VG_ASSEMBLY_SELECTION_HPP_INCLUDED
#define VG_ASSEMBLY_SELECTION_HPP_INCLUDED

/** \file assembly_selection.hpp
 *
 * Which sites are assembled, and as what span: the share of the local reads that disagree with
 * the call at a site, and the runs of sites that are taken as one span.
 */

#include <array>
#include <functional>
#include <optional>
#include <unordered_map>
#include <unordered_set>
#include <vector>

#include "proposal_parts.hpp"
#include "allele_proposal.hpp"
#include "contig_scaffold.hpp"
#include "phase_table.hpp"
#include "staged_site.hpp"

namespace vg::multipass {

using namespace std;

/// Why the selected sites of a unit are not made one site across their run.
enum class SpanRefusal {
    /// They are not on one chain, in order, within the unit's window.
    chain,
    /// A top-level site with no phase or call lies between two of them.
    uncalled,
    /// Two sites of the run differ in their phase set, ploidy or placement.
    phase,
    /// A strand has a walk across some of the sites but not all, or none crosses the run.
    walk,
    /// The run keeps no allele.
    none_kept,
    /// The run's site could not be made.
    not_made,
    /// A strand's called bases across the run are not the guide's bases between the bounds its
    /// allele was built for.
    spelled,
    /// A site of the run is already in a site made with an assembled allele.
    claimed
};

/**
 * Return the run of top-level sites from the first of `selected` to the last, in the order of
 * their chain, with every site between them, or nothing, with `refusal` set, where there is
 * none. Sites are indices: each has an end bound in `ends` and is named by its start bound in
 * `starts`, as the chain reads them. From each selected site the walk goes from its end bound
 * to the next site's start bound through nodes that every walk of the chain takes
 * (`walk_to_next_site`, at most `max_bases` bases), and on across that site, until it comes to
 * a selected site. It stops at a start bound in `uncalled`, a site with no call, and where the
 * next start bound is not in `window`, the nodes of the unit's window.
 */
optional<SiteRun> chain_run(const HandleGraph& graph, const vector<handle_t>& ends,
                            const unordered_map<handle_t, size_t>& starts,
                            const unordered_set<handle_t>& uncalled,
                            const vector<size_t>& selected, const unordered_set<nid_t>& window,
                            size_t max_bases, SpanRefusal& refusal);

/**
 * Return the run that `chain_run` finds for `selected`, of `top_level`, where it can be one site:
 * none of its members is in `claimed`, each is placed as the first is (`placed_alike`) and each
 * two neighbours share a phase in `phases` (`same_phase`). Otherwise return nothing, with
 * `refusal` set.
 */
optional<SiteRun> run_of(const HandleGraph& graph, const PhaseTable& phases,
                         const vector<StagedSite*>& top_level, const vector<handle_t>& ends,
                         const unordered_map<handle_t, size_t>& starts,
                         const unordered_set<handle_t>& uncalled, const vector<size_t>& selected,
                         const unordered_set<nid_t>& window, size_t max_bases,
                         const unordered_set<size_t>& claimed, SpanRefusal& refusal);

/// A place a bound of a run of top-level sites may move to: the site whose outer bound node it
/// is, and the position of that node's end (before the run) or start (after it) on each strand's
/// guide.
struct BoundCandidate {
    size_t site = 0;
    ScaffoldBoundPair pair{};
};

/**
 * Return the places the start bound (first) and the end bound (second) of the run of top-level
 * sites from `head` to `tail` may move to, nearest first. Sites are indices, with start bounds
 * `starts_of` and end bounds `ends_of` as their chain reads them, and are named by their start
 * bound in `starts` and by their end bound read backwards in `flipped_ends`. From the run's end
 * bound the chain is followed as `chain_run` follows it (`walk_to_next_site`, at most `max_bases`
 * bases) to the next site, whose end bound node is the next place, and on; from its start bound,
 * backwards, each site's start bound node. `position` gives a place's pair from its side (0
 * before the run, 1 after it) and node, or nothing where a strand's guide does not reach the
 * node. A side's list stops there, where the chain cannot be followed, and at a node `stops`
 * holds, which adds one to `stopped`.
 */
array<vector<BoundCandidate>, 2> bound_candidates(
        const HandleGraph& graph, const vector<handle_t>& starts_of, const vector<handle_t>& ends_of,
        const unordered_map<handle_t, size_t>& starts,
        const unordered_map<handle_t, size_t>& flipped_ends, size_t head, size_t tail,
        size_t max_bases, const function<bool(const handle_t&)>& stops,
        const function<optional<ScaffoldBoundPair>(int, const handle_t&)>& position,
        size_t& stopped);

/// The visits of one read to the steps of a walk, by step index, and the steps at which it has
/// a large indel.
struct ReadMarks {
    vector<size_t> visited;
    vector<size_t> events;
};

/**
 * Return the share of the reads over one stretch of `window` bases of a walk whose steps have
 * `step_lengths` bases that have a large indel there: in the stretch where most of `reads` have
 * one, that number over the number of reads that visit a step of the stretch. Return 0 where no
 * read has one.
 */
double local_share(const vector<size_t>& step_lengths, const vector<ReadMarks>& reads,
                   size_t window);

/// Return the steps of `aln`'s path, by mapping index, at which it has an insertion or a
/// deletion of `LARGE_INDEL_MIN_LENGTH` bases or more, an unaligned end among them.
vector<size_t> large_indel_mappings(const Alignment& aln);

}

#endif
