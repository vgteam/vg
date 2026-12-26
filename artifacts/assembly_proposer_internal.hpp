#ifndef VG_ASSEMBLY_PROPOSER_INTERNAL_HPP_INCLUDED
#define VG_ASSEMBLY_PROPOSER_INTERNAL_HPP_INCLUDED

/** \file assembly_proposer_internal.hpp
 *
 * The nested types of AssemblyProposer, and the helpers, that its .cpp files share and that no
 * other module needs.
 */

#include <array>
#include <map>
#include <memory>
#include <optional>
#include <string>
#include <unordered_map>
#include <unordered_set>
#include <utility>
#include <vector>

#include "assembly_proposer.hpp"
#include "allele_proposal.hpp"
#include "allele_splicer.hpp"
#include "assembly_selection.hpp"
#include "contig_scaffold.hpp"
#include "limit_counts.hpp"
#include "materialized_site.hpp"
#include "read_assembler.hpp"
#include "staged_site.hpp"

namespace vg::multipass {

using namespace std;

/// A site is assembled where, on either strand, at least this share of the strand's reads over
/// one stretch of `signal_window` bases of its called walk have a large indel there (see
/// `local_share`).
static constexpr double min_share = 0.1;
static constexpr size_t signal_window = 1000;
/// A strand's reads are those with a record that has `min_window_bases` bases or more on the
/// nodes the strand's walk takes within `flank_bases` bases of the site, on either strand. The
/// strand's guide for the scaffolder has as many bases on either side.
static constexpr size_t flank_bases = 300000;
static constexpr size_t min_window_bases = 1000;
/// The region's reads, those with a record on the nodes either strand's walk takes within this
/// many bases of the site, are aligned to each new allele with this many bases of its strand on
/// either side.
static constexpr size_t realign_flank = 100000;
static constexpr size_t flank_max = realign_flank;
/// The fewest threads the assembler runs on.
static constexpr int assembler_threads = 4;
/// The most units whose reads are written at once: each holds its reads in memory.
static constexpr int preparing_threads = 8;
/// The most threads a unit's finish starts with: what it runs on them, the placement of its
/// alleles and their indexes, gains little from more, and its realignment is handed out as runs
/// of giraffe, which take threads of their own.
static constexpr int finish_threads = 16;
/// The fewest reads in a run of giraffe where an allele's reads are split into several runs so
/// that more can go at once, and the most threads a run asks for: one thread for each 125 of its
/// reads, and no fewer than `assembler_threads`.
static constexpr size_t realign_batch = 300;
static constexpr int realign_threads = 8;

struct AssemblyProposer::StrandWalks {
    /// The top-level site a walk enters at each node, as the node is read on entering, and
    /// whether it enters at the site's end bound, reading the site backwards.
    unordered_map<handle_t, pair<const StagedSite*, bool>> entered;
    /// The top-level edit sites with a phase on each node.
    unordered_map<nid_t, vector<const StagedSite*>> edits_on;
};

struct AssemblyProposer::Window {
    /// The walk the strand takes across the site, from its start bound node to its end bound
    /// node.
    Traversal walk;
    /// The nodes of the window, each once.
    vector<nid_t> nodes;
    /// The nodes of the window within `realign_flank` bases of the site.
    vector<nid_t> near;
    /// The strand's bases up to the end of the start bound node, and from the start of the end
    /// bound node, `flank_max` of each where the walk has them.
    string before;
    string after;
    /// The strand's bases up to the end of the start bound node, and from the start of the end
    /// bound node, `flank_bases` of each where its called walk has them: the scaffolder's guide.
    string guide_before;
    string guide_after;
    /// The start bound node of each top-level site before the site, read forwards, that the
    /// guide spells as the node's own bases, and where it ends on the guide.
    unordered_map<handle_t, size_t> start_ends;
    /// The end bound node of each top-level site after the site, likewise, and where it starts,
    /// counted from the start of `guide_after`.
    unordered_map<handle_t, size_t> end_starts;
    /// The bases of the start and end bound nodes on the strand.
    size_t start_bound = 0;
    size_t end_bound = 0;
    /// The bases of each step of `walk`.
    StepSequences steps;
};

struct AssemblyProposer::Assembly {
    /// The directory it runs in, and its contigs or why it failed. A copy of its run moved to the
    /// lane runs in `lane` under it.
    string directory;
    ReadAssembler::Contigs result;
    /// The strand whose reads it assembles, or none where it assembles all of a unit's.
    optional<int> strand;
    /// The bases of its reads.
    size_t bases = 0;
    /// The copies of the unit's region its reads cover: the fewest of its sites' ploidies for all of
    /// the unit's reads, and one for one strand's.
    int copies = 2;
};

struct AssemblyProposer::Unit {
    /// The sites, as indices of the sites the proposer was given, and their windows.
    vector<size_t> members;
    vector<array<optional<Window>, 2>> windows;
    /// The directory of the unit's reads, empty where it has no reads.
    string directory;
    /// The unit's assemblies: one of all its reads, in `directory`, or, where each strand's reads
    /// are assembled apart, one for each strand with reads, in `strand0` or `strand1` under it.
    vector<Assembly> assemblies;
    /// Whether one read's record visits both bound nodes of every site of the unit.
    bool spanned = false;
    /// Whether each strand's reads were asked to be assembled apart but could not be told apart.
    bool unseparated = false;
    /// The records left out of the unit's reads for having fewer than `min_window_bases` bases
    /// on its window.
    LimitCount short_reads;
    /// The nodes its reads are taken on beyond its windows' (`unit_read_nodes`).
    size_t site_nodes = 0;
    /// The unit's name for its report and kept directory: its first site's id, made safe for a
    /// file name.
    string name;
    /// The index of each member in the top-level sites.
    vector<size_t> top_members;
    /// The run of a unit of several sites, where they can be one site.
    unique_ptr<Span> span;
    /// Whether the unit was made of several by `AssemblyOptions::pools`: its sites are never made
    /// one site.
    bool pooled = false;
    /// Its report line on its reads, under `AssemblyOptions::report`, written once all units'
    /// reads are.
    string report;
    /// The alleles its finish offered for proposal, scaffolded.
    vector<ScaffoldedAllele> alleles;
    /// The top-level sites in a site its finish made again with an assembled allele. A unit's
    /// growths reach only sites on its own windows, which no other unit's share, so each unit
    /// keeps its own.
    unordered_set<size_t> claimed;
};

struct AssemblyProposer::Span {
    /// The run, its members as indices in the top-level sites, and those sites in its order.
    SiteRun run;
    vector<const StagedSite*> sites;
    /// The record keys of the edit sites inside the nodes of the junctions.
    vector<size_t> edits_between;
    /// How many of them have a change called and no phase, which no strand's called bases carry.
    size_t unphased_edits = 0;
    /// Each strand's window across the run, from the first site's start bound to the last
    /// site's end bound.
    array<optional<Window>, 2> windows;
    /// The name of the run in the report and the kept files.
    string label;
};

/// The reads taken for one site, by name.
struct TakenRead {
    /// The read's bases and qualities.
    string sequence;
    string quality;
    /// Whether the read has more than one record, and so is not taken.
    bool several = false;
};

/// Write `names` of `reads` to `directory`, as `reads.fq` (or `reads.fa` where a read has no
/// qualities), in the order of their names. Return the bases of the reads written. Throw
/// where a file cannot be written.
size_t write_reads(const string& directory, const map<string, TakenRead>& reads,
                          const vector<string>& names);

/// Add the counts of `more` to `into`.
void add_counters(ScaffoldCounters& into, const ScaffoldCounters& more);

struct AssemblyProposer::Selected {
    /// The splicer that gives the strands' walks, which outlives the selection.
    const AlleleSplicer* splicer = nullptr;
    StrandWalks walks;
    /// The units, by their first site.
    map<size_t, Unit> units;
    /// The top-level sites with a phase and a call, and their start and end bounds as their
    /// chain reads them.
    vector<StagedSite*> top_level;
    vector<handle_t> starts_of;
    vector<handle_t> ends_of;
    /// Each of them by its start bound, and by its end bound read backwards.
    unordered_map<handle_t, size_t> starts;
    unordered_map<handle_t, size_t> flipped_ends;
    /// The start bounds of the top-level sites with no phase or call.
    unordered_set<handle_t> uncalled;
    /// The edit sites on each node, with or without a phase.
    unordered_map<nid_t, vector<const StagedSite*>> edits_on;
    /// The selected sites, as indices in `top_level`, by the IDs of their bound nodes.
    unordered_map<nid_t, vector<size_t>> selected_bounds;
};

/// Return `name` with each character other than a letter, digit, `.` or `-` made `_`.
string file_safe(const string& name);

/// Return the bases a strand's walk across a site with step bases `steps` is called as between
/// the site's bounds: those of its steps other than the bound nodes.
string called_bases(const StepSequences& steps);

struct AssemblyProposer::Scaffolding {
    /// The site or run scaffolded: its name in the report and the kept files, its top-level
    /// sites, and its strands' windows, whose guides the scaffolder is given.
    string label;
    vector<size_t> members;
    const array<optional<Window>, 2>* windows = nullptr;
    /// The places its bounds may move to, before it and after it, and their pairs, sorted.
    array<vector<BoundCandidate>, 2> candidates;
    vector<ScaffoldBoundPair> pairs;
    /// What the scaffolder made of it, with its bounds where they are where a move could not
    /// be made.
    ScaffoldResult result;
    /// Its sides whose candidate list stops at the bound of another site or run the proposer
    /// assembles.
    size_t candidates_stopped = 0;
};

}

#endif
