#include "gref.hpp"
#include "path.hpp"
#include <cassert>
#include <sstream>
#include <algorithm>
#include <functional>
#include <queue>
#include <limits>
#include <iomanip>
#include <cctype>
#include <tuple>

//#define debug

namespace vg {

using namespace std;

const string GrefCover::gref_prefix = "gref_";
const string GrefCover::gref_suffix = "_alt";

bool GrefCover::is_gref_derived(const string& name) {
    return name.compare(0, gref_prefix.length(), gref_prefix) == 0;
}


string GrefCover::make_gref_name(const string& base_path_name, int64_t gref_index) {
    // New naming convention: {base}_{N}_alt
    return base_path_name + "_" + to_string(gref_index) + gref_suffix;
}

bool GrefCover::is_gref_name(const string& path_name) {
    // Check for pattern: _{digits}_alt at the end
    // Must end with "_alt"
    if (path_name.length() < 7) {  // minimum: "x_1_alt" (7 chars)
        return false;
    }
    if (path_name.substr(path_name.length() - 4) != gref_suffix) {
        return false;
    }
    // Find the underscore before the digits
    size_t alt_pos = path_name.length() - 4;  // position of "_alt"
    size_t underscore_pos = path_name.rfind('_', alt_pos - 1);
    if (underscore_pos == string::npos || underscore_pos == alt_pos - 1) {
        return false;  // no underscore found, or nothing between underscore and _alt
    }
    // Check that everything between underscore and _alt is digits
    for (size_t i = underscore_pos + 1; i < alt_pos; ++i) {
        if (!isdigit(path_name[i])) {
            return false;
        }
    }
    return true;
}

bool GrefCover::is_gref_fragment(const string& path_name) {
    if (!is_gref_derived(path_name)) {
        return false;
    }
    std::string locus = PathMetadata::parse_locus_name(path_name);
    return is_gref_name(locus);
}

string GrefCover::parse_base_path(const string& gref_name) {
    if (!is_gref_name(gref_name)) {
        return gref_name;
    }
    // Find _{N}_alt and strip it
    size_t alt_pos = gref_name.length() - 4;  // position of "_alt"
    size_t underscore_pos = gref_name.rfind('_', alt_pos - 1);
    return gref_name.substr(0, underscore_pos);
}

int64_t GrefCover::parse_gref_index(const string& gref_name) {
    if (!is_gref_name(gref_name)) {
        return -1;
    }
    // Extract N from _{N}_alt
    size_t alt_pos = gref_name.length() - 4;  // position of "_alt"
    size_t underscore_pos = gref_name.rfind('_', alt_pos - 1);
    return stoll(gref_name.substr(underscore_pos + 1, alt_pos - underscore_pos - 1));
}

void GrefCover::set_verbose(bool verbose) {
    this->verbose = verbose;
}

void GrefCover::set_excluded_samples(const unordered_set<string>& samples) {
    this->excluded_samples = samples;
}


void GrefCover::clear(MutablePathMutableHandleGraph* graph) {
    // Everything in the gref namespace goes, copied base contigs included: a
    // recomputed cover replaces all of it, and leaving stale copies behind would
    // let them outlive the reference they were copied from.
    vector<path_handle_t> gref_paths_to_remove;
    graph->for_each_path_handle([&](path_handle_t path_handle) {
        if (is_gref_derived(graph->get_path_name(path_handle))) {
            gref_paths_to_remove.push_back(path_handle);
        }
    });
    for (path_handle_t path_handle : gref_paths_to_remove) {
        graph->destroy_path(path_handle);
    }
}

void GrefCover::compute(const PathHandleGraph* graph,
                            const bdsg::SnarlDistanceIndex* distance_index,
                            const unordered_set<path_handle_t>& reference_paths,
                            int64_t minimum_length) {

    // start from scratch
    this->gref_intervals.clear();
    this->interval_snarl_bounds.clear();
    this->node_to_interval.clear();
    this->graph = graph;
    // start with the reference paths
    for (const path_handle_t& ref_path_handle : reference_paths) {
        // A reference contig whose own name ends in _{N}_alt puts its gref copy into the same
        // name space as the fragments: copy_base_paths_to_gref() would create
        // gref_CHM13#0#chr1_1_alt as a base copy while a fragment off CHM13#0#chr1 wants that
        // same name.  Refuse rather than let the two collide, which is what the per-base index
        // scans in apply() and write_gref_segments() used to paper over -- and they papered
        // over it inconsistently, because one ran before the base copies existed and one after,
        // so the segments table named a path holding entirely different sequence.
        // Test the base name the fragments hang off: the path name can end in a phase block
        // (CHM13#0#chr1_1_alt#0, from a PanSN GFA without an RS header) and the copy name in a
        // subrange (gref_CHM13#0#chr1_1_alt[100-200]), either of which hides the _alt.
        string ref_name = graph->get_path_name(ref_path_handle);
        string base_name = make_gref_base_name(ref_name);
        if (is_gref_name(base_name)) {
            cerr << "[gref error]: reference path " << ref_name << " would be copied to "
                 << make_gref_copy_name(ref_name) << ", which is a gref fragment name (_{N}_alt), so it would"
                 << " collide with the fragments hanging off "
                 << parse_base_path(base_name) << ". Rename the contig, or select reference"
                 << " paths that are not in the gref namespace." << endl;
            exit(1);
        }
        this->gref_intervals.push_back(make_pair(graph->path_begin(ref_path_handle),
                                                    graph->path_end(ref_path_handle)));
        this->interval_snarl_bounds.push_back({0, 0});
        graph->for_each_step_in_path(ref_path_handle, [&](step_handle_t step_handle) {
            nid_t node_id = graph->get_id(graph->get_handle_of_step(step_handle));
            if (node_to_interval.count(node_id)) {
                cerr << "[gref error]: node " << node_id << " covered by two reference paths,"
                     << " including " << graph->get_path_name(ref_path_handle) << " and "
                     << graph->get_path_name(graph->get_path_handle_of_step(gref_intervals.at(node_to_interval.at(node_id)).first))
                     << ". Graph reference path support currently requires disjoint acyclic reference paths" << endl;
                exit(1);
            }
            node_to_interval[node_id] = gref_intervals.size() - 1;
        });
    }
    this->num_ref_intervals = this->gref_intervals.size();

#ifdef debug
#pragma omp critical(cerr)
    cerr << "[gref] Selected " << gref_intervals.size() << " rank=0 reference paths" << endl;
#endif

    // Reference nodes are now claimed, which is what makes the anchoring test meaningful, and
    // nothing has been covered yet, which is what makes withholding possible.
    this->excluded_nodes.clear();
    this->excluded_units = 0;
    this->excluded_bp = 0;
    if (distance_index != nullptr) {
        enforce_top_level_anchoring(*distance_index);
    }

    // The whole cover comes from fill_uncovered_nodes(): maximal runs of uncovered nodes
    // along each source path.  There is no snarl-traversal phase and no fold, because there
    // is nothing for them to add.
    //
    // A snarl traversal is bounded by its bubble, so it could never offer a candidate longer
    // than one snarl however far the haplotype actually agreed with the graph, and the cover
    // then had to reassemble the pieces afterwards -- which only worked when the same source
    // path happened to win every adjacent snarl.  That reassembly is what broke when ranking
    // changed in 8c42f5b54 (+36% fragments genome-wide).  Whole-path runs are maximal by
    // construction, so nothing needs reassembling.
    //
    // An admissible fragment is contiguous on one source path, single-orientation, free of
    // repeated node IDs, and free of reference nodes and of withheld nodes.  The runs are
    // cut wherever one of those rules would break, so an admissible fragment is a sub-run
    // of one enumerated run, with one exception.  Where a path visits a node twice with
    // none of the other cuts between the visits, the run is cut at the second visit.  A
    // fragment that starts after the first visit and goes on through the second is then in
    // no run.  A path that visits a b c a d gives the runs [a b c] and [a d], and never
    // offers [b c a d], which covers all four nodes.
    // TODO: In that case the cover uses two fragments where one would do, and the length
    // filter can drop the shorter one.  Offer the fragments that straddle a second visit
    // as well.

    // Build the cover.  minimum_length is deferred: a run that is too short on its own may
    // still be the longest thing available for its nodes, and filtering before selection
    // would free those nodes back into competition for no gain.
    fill_uncovered_nodes(1);

    // debug: verify all nodes are covered
    verify_cover(minimum_length);

    filter_short_intervals(minimum_length);

    // the cover is final here: nothing below adds, merges or extends an interval
    verify_disjoint();

    // With the cover final, record where each fragment sits in the top-level decomposition,
    // and how deeply it is nested inside other fragments.
    if (distance_index != nullptr) {
        assign_top_level_snarls(*distance_index);
        assign_nesting(*distance_index);
    }

    if (verbose) {
        int64_t final_alt = gref_intervals.size() - num_ref_intervals;
        cerr << "[gref] After length filter (min " << minimum_length << " bp): "
             << final_alt << " alt intervals" << endl;
    }
}

void GrefCover::fill_uncovered_nodes(int64_t minimum_length) {
    // Collect all uncovered nodes and the paths that pass through them
    unordered_set<nid_t> uncovered_nodes;
    map<string, path_handle_t> candidate_paths;  // sorted by name for deterministic ordering

    graph->for_each_handle([&](handle_t handle) {
        nid_t node_id = graph->get_id(handle);
        // Withheld nodes are never offered as candidates, so no run can enter one and no
        // fragment can be built from one.  See enforce_top_level_anchoring().
        if (!node_to_interval.count(node_id) && !this->excluded_nodes.count(node_id)) {
            uncovered_nodes.insert(node_id);
            graph->for_each_step_on_handle(handle, [&](step_handle_t step) {
                path_handle_t path_handle = graph->get_path_handle_of_step(step);
                string path_name = graph->get_path_name(path_handle);
                // Skip existing gref paths: covering a fragment with a copy of itself would
                // make the cover depend on whether one was already there.  And any the caller
                // said were no source (see set_excluded_samples())
                if (!is_gref_derived(path_name) &&
                    (excluded_samples.empty() || !excluded_samples.count(graph->get_sample_name(path_handle)))) {
                    candidate_paths[path_name] = path_handle;
                }
                return true;
            });
        }
    });

    // Enumerate every maximal uncovered run on every candidate path, then select from all of
    // them at once, longest first.
    //
    // Walking the paths in name order and letting each claim greedily as it goes -- which is
    // what this used to do -- means the first path to reach a node wins it regardless of how
    // much either path could have covered in one piece.  With snarl-bounded candidates that
    // hardly mattered, because a run could not exceed its bubble anyway.  With whole-path
    // runs it decides the answer: a path that offers 40 kb in one piece has to beat one that
    // offers 200 bp of the same nodes, and only a global ordering can express that.
    struct FillRun {
        int64_t length;
        bool reverse;
        const string* name;
        int64_t start_index;  // index, along the path, of the step at start
        step_handle_t start;
        step_handle_t end;   // one past the last step
        bool operator<(const FillRun& other) const {   // max-heap: "worse than"
            if (this->length != other.length) {
                return this->length < other.length;
            }
            // A run a path walks forwards needs no flipping to emit; prefer it, but only
            // between runs of equal length, never at the cost of covering less in one piece.
            if (this->reverse != other.reverse) {
                return this->reverse;
            }
            int name_order = this->name->compare(*other.name);
            if (name_order != 0) {
                return name_order > 0;   // flipped: low name wins
            }
            // Two runs of one path never share a step, so no two runs compare equal.  The
            // order of claims, and with it the numbering of the fragments, then depends on
            // the runs alone and not on how the heap orders equal elements.
            return this->start_index > other.start_index;   // flipped: the earlier run wins
        }
    };

    // Split one path into maximal runs of currently-uncovered nodes, breaking at orientation
    // flips and at a repeated node id so no run can contain a cycle.  The break at a repeated
    // node loses some fragments; see the TODO in compute().
    // TODO: A run that takes in every step of a circular path ends at the step it starts
    // at, so it reads as empty and its nodes are never claimed.
    auto enumerate_runs = [&](const string& path_name, path_handle_t path_handle,
                              vector<FillRun>& out) {
        bool in_run = false;
        step_handle_t run_start;
        int64_t run_start_index = 0;
        int64_t step_index = 0;
        int64_t run_length = 0;
        bool run_reverse = false;
        unordered_set<nid_t> run_nodes;
        step_handle_t run_end;

        auto close_run = [&]() {
            if (in_run) {
                if (run_length >= minimum_length) {
                    out.push_back({run_length, run_reverse, &path_name, run_start_index, run_start, run_end});
                }
                // Guarded: this is called for every already-covered step, which on a
                // haplotype means every reference node it walks.  clear() memsets the whole
                // bucket array and the table never shrinks, so an unguarded clear costs
                // O(largest run this path has produced) on each of those steps.  run_nodes
                // only ever gains entries on the path that also sets in_run, so in_run is
                // false exactly when the set is already empty.
                run_nodes.clear();
            }
            in_run = false;
            run_length = 0;
        };

        graph->for_each_step_in_path(path_handle, [&](step_handle_t step) {
            handle_t handle = graph->get_handle_of_step(step);
            nid_t node_id = graph->get_id(handle);
            bool is_reverse = graph->get_is_reverse(handle);
            if (!uncovered_nodes.count(node_id) ||
                (in_run && (run_nodes.count(node_id) || is_reverse != run_reverse))) {
                close_run();
            }
            if (uncovered_nodes.count(node_id)) {
                if (!in_run) {
                    in_run = true;
                    run_start = step;
                    run_start_index = step_index;
                    run_reverse = is_reverse;
                }
                run_end = graph->get_next_step(step);
                run_length += graph->get_length(handle);
                run_nodes.insert(node_id);
            }
            ++step_index;
            return true;
        });
        close_run();
    };

    vector<FillRun> runs;
    for (const auto& name_path : candidate_paths) {
        enumerate_runs(name_path.first, name_path.second, runs);
    }
    std::make_heap(runs.begin(), runs.end());

    // Claim longest-first.  A run may have been partly taken since it was pushed, so verify
    // before claiming and re-push whatever is still free: the standard lazy-priority-queue
    // pattern, rather than keeping the heap consistent as nodes are claimed.
    while (!runs.empty()) {
        FillRun best = runs.front();
        std::pop_heap(runs.begin(), runs.end());
        runs.pop_back();

        // Re-split the run against what is still uncovered.
        bool chopped = false;
        bool in_piece = false;
        step_handle_t piece_start;
        step_handle_t piece_end;
        int64_t piece_start_index = 0;
        int64_t piece_length = 0;
        unordered_set<nid_t> piece_nodes;
        vector<FillRun> pieces;
        auto close_piece = [&]() {
            if (in_piece) {
                if (piece_length >= minimum_length) {
                    pieces.push_back({piece_length, best.reverse, best.name, piece_start_index, piece_start, piece_end});
                }
                // Guarded for the same reason as close_run() above: called once per
                // already-claimed step, and an unguarded clear() is O(bucket count).
                piece_nodes.clear();
            }
            in_piece = false;
            piece_length = 0;
        };
        int64_t step_index = best.start_index;
        for (step_handle_t step = best.start; step != best.end; step = graph->get_next_step(step), ++step_index) {
            handle_t handle = graph->get_handle_of_step(step);
            nid_t node_id = graph->get_id(handle);
            if (!uncovered_nodes.count(node_id) || piece_nodes.count(node_id)) {
                if (!uncovered_nodes.count(node_id)) {
                    chopped = true;
                }
                close_piece();
                if (!uncovered_nodes.count(node_id)) {
                    continue;
                }
            }
            if (!in_piece) {
                in_piece = true;
                piece_start = step;
                piece_start_index = step_index;
            }
            piece_end = graph->get_next_step(step);
            piece_length += graph->get_length(handle);
            piece_nodes.insert(node_id);
        }
        close_piece();

        if (chopped) {
            // Something claimed part of it; the survivors go back and compete on their own
            // lengths rather than inheriting this run's priority.
            for (const FillRun& piece : pieces) {
                runs.push_back(piece);
                std::push_heap(runs.begin(), runs.end());
            }
            continue;
        }
        if (pieces.empty()) {
            continue;
        }

        for (const FillRun& piece : pieces) {
            add_interval(this->gref_intervals, this->node_to_interval,
                         make_pair(piece.start, piece.end),
                         &this->interval_snarl_bounds, {0, 0});
            for (step_handle_t step = piece.start; step != piece.end;
                 step = graph->get_next_step(step)) {
                uncovered_nodes.erase(graph->get_id(graph->get_handle_of_step(step)));
            }
        }
    }

    if (verbose) {
        // The nodes left are in no run that was claimed.  With a minimum_length of 1, which
        // is what compute() passes, every run is claimed, whole or in pieces, so they are
        // the nodes on no source path.  A larger minimum_length also leaves the nodes of
        // the runs, and of the pieces of runs, that are shorter than it.
        int64_t unclaimed_bp = 0;
        for (nid_t node_id : uncovered_nodes) {
            unclaimed_bp += graph->get_length(graph->get_handle(node_id));
        }
        cerr << "[gref] " << uncovered_nodes.size() << " nodes (" << unclaimed_bp
             << " bp) are on no source path";
        if (minimum_length > 1) {
            cerr << " or only in runs shorter than " << minimum_length << " bp";
        }
        cerr << endl;
    }
}


string GrefCover::make_gref_copy_name(const string& path_name) {
    PathSense sense;
    string sample, locus;
    size_t haplotype, phase_block;
    subrange_t subrange;
    PathMetadata::parse_path_name(path_name, sense, sample, locus, haplotype, phase_block, subrange);

    // The phase block has to go: make_gref_name() appends "_{N}_alt" to the base name
    // derived from this one, and a trailing phase block would turn SAMPLE#HAP#CONTIG#0
    // into SAMPLE#HAP#CONTIG#0_1_alt, which no longer parses as a path name at all (it
    // comes back GENERIC, with no sample and a '#' inside the locus).  The subrange
    // stays: it is what keeps subpaths of one contig distinct, and dropping it here
    // would collapse them onto one name.
    bool structured = sample != PathMetadata::NO_SAMPLE_NAME && locus != PathMetadata::NO_LOCUS_NAME;
    string copy_name = structured ?
        PathMetadata::create_path_name(PathSense::REFERENCE, sample, locus, haplotype,
                                       PathMetadata::NO_PHASE_BLOCK, subrange) :
        path_name;

    // Everything the cover writes lives in the gref namespace.  For a PanSN name the
    // prefix lands on the sample (GRCh38#0#chr1 -> gref_GRCh38#0#chr1), so the gref
    // paths form their own sample and both directions of the base <-> gref link stay
    // recoverable from the name alone.
    return gref_prefix + copy_name;
}

string GrefCover::make_gref_base_name(const string& path_name) {
    // A fragment name is this plus "_{N}_alt", which has to land on the locus, so the
    // subrange comes off here (and only here).
    subrange_t subrange;
    return Paths::strip_subrange(make_gref_copy_name(path_name), &subrange);
}

void GrefCover::apply(MutablePathMutableHandleGraph* mutable_graph) {
    if (this->graph != static_cast<const PathHandleGraph*>(mutable_graph)) {
        cerr << "[gref] error: apply() called with a different graph than compute()" << endl;
        exit(1);
    }
#ifdef debug
    cerr << "applying gref cover with " << this->num_ref_intervals << " ref intervals "
         << " and " << this->gref_intervals.size() << " total intervals" << endl;
#endif

    // Copy the base reference paths into the gref namespace first, so the gref
    // reference is complete: the copies carry the reference sequence and the
    // fragments hang off them.
    {
        // Collect reference path handles from the reference intervals
        unordered_set<path_handle_t> reference_paths;
        for (int64_t i = 0; i < this->num_ref_intervals; ++i) {
            reference_paths.insert(graph->get_path_handle_of_step(gref_intervals[i].first));
        }
        copy_base_paths_to_gref(mutable_graph, reference_paths);
    }

    // Fragments are numbered from scratch.  clear() removes every gref path before the cover
    // is computed, and a reference path can no longer be named like a fragment, so there is
    // never a pre-existing index to continue from.
    base_path_gref_counter.clear();

    // write the gref paths
    int64_t written_intervals = 0;
    int64_t written_length = 0;
    int64_t skipped_intervals = 0;
    for (int64_t i = this->num_ref_intervals; i < this->gref_intervals.size(); ++i) {
        // Nothing decommissions an interval any more -- the sentinel protocol went with the
        // merging in e6ddb380a and the two-pass filter in f8acd1d53 -- so this should never
        // fire.  Kept as a net, and counted, so that if one ever appears it is visible in the
        // --progress output rather than emitted as a zero-length path.
        path_handle_t interval_path = graph->get_path_handle_of_step(gref_intervals[i].first);
        if (gref_intervals[i].first == graph->path_end(interval_path)) {
            skipped_intervals++;
            continue;
        }

        // Find the reference path this gref path extends from.  write_gref_segments() has
        // already predicted this name using the same call; see resolve_base_path_name().
        string base_path_name = this->resolve_base_path_name(i);

        // Check if this interval is all-reverse (needs to be flipped when writing)
        bool all_reverse = graph->get_is_reverse(graph->get_handle_of_step(gref_intervals[i].first));

        // Safety check: verify consistent orientation (should be guaranteed by upstream filtering)
        bool mixed = false;
        for (step_handle_t step_handle = gref_intervals[i].first; step_handle != gref_intervals[i].second;
             step_handle = graph->get_next_step(step_handle)) {
            if (graph->get_is_reverse(graph->get_handle_of_step(step_handle)) != all_reverse) {
                mixed = true;
                break;
            }
        }
        if (mixed) {
            // Mixed-orientation interval should not reach here; skip as safety net
            skipped_intervals++;
            continue;
        }

        // Get next available gref index for this base path
        int64_t gref_index = ++base_path_gref_counter[base_path_name];

        // Create the gref path name
        string gref_name = make_gref_name(base_path_name, gref_index);

        // Create the path as REFERENCE sense
        path_handle_t gref_handle = mutable_graph->create_path_handle(gref_name, false);

        int64_t interval_length = 0;
        if (!all_reverse) {
            // Forward interval: walk forward and append steps as-is
            for (step_handle_t step_handle = gref_intervals[i].first; step_handle != gref_intervals[i].second;
                 step_handle = mutable_graph->get_next_step(step_handle)) {
                mutable_graph->append_step(gref_handle, mutable_graph->get_handle_of_step(step_handle));
                interval_length += mutable_graph->get_length(mutable_graph->get_handle_of_step(step_handle));
            }
        } else {
            // All-reverse interval: collect handles, reverse order, flip each to forward
            vector<handle_t> handles;
            for (step_handle_t step_handle = gref_intervals[i].first; step_handle != gref_intervals[i].second;
                 step_handle = graph->get_next_step(step_handle)) {
                handles.push_back(mutable_graph->flip(mutable_graph->get_handle_of_step(step_handle)));
            }
            std::reverse(handles.begin(), handles.end());
            for (handle_t h : handles) {
                mutable_graph->append_step(gref_handle, h);
                interval_length += mutable_graph->get_length(h);
            }
        }
        written_intervals++;
        written_length += interval_length;
    }

#ifdef debug
    cerr << "[gref] apply: wrote " << written_intervals << " gref paths (" << written_length << " bp), skipped " << skipped_intervals << " empty intervals" << endl;
#endif
}












void GrefCover::add_interval(vector<pair<step_handle_t, step_handle_t>>& thread_gref_intervals,
                             unordered_map<nid_t, int64_t>& thread_node_to_interval,
                             const pair<step_handle_t, step_handle_t>& new_interval,
                             vector<pair<nid_t, nid_t>>* snarl_bounds_vec,
                             pair<nid_t, nid_t> snarl_bounds) {
    // Record the interval and give it every node it walks.  Nothing merges, extends or
    // decommissions: candidates are maximal runs of *uncovered* nodes, so a new interval
    // can never abut an existing one on the same path (the node between them would have to
    // be both covered and uncovered), and can never share a node with one.  Measured before
    // the merging code was removed: 708,097 add_interval calls on chrY produced 0 merges of
    // any kind, and 0 across all 60 nesting-fixture configurations.
    int64_t interval_idx = (int64_t)thread_gref_intervals.size();
    thread_gref_intervals.push_back(new_interval);
    if (snarl_bounds_vec != nullptr) {
        snarl_bounds_vec->push_back(snarl_bounds);
    }
    for (step_handle_t step = new_interval.first; step != new_interval.second;
         step = graph->get_next_step(step)) {
        thread_node_to_interval[graph->get_id(graph->get_handle_of_step(step))] = interval_idx;
    }
}


void GrefCover::filter_short_intervals(int64_t minimum_length) {
    if (minimum_length <= 1) {
        return;
    }
    // Build the surviving cover directly.  This used to decommission an interval by writing
    // path_end/path_front_end sentinels into it and then compact the sentinels away in a
    // second pass (defragment_intervals(), whose only caller this was).  The sentinel
    // protocol dated from when merging could retire an interval mid-computation; nothing
    // retires one now, so there is no state between the two passes worth having.
    vector<pair<step_handle_t, step_handle_t>> kept;
    vector<pair<nid_t, nid_t>> kept_bounds;
    kept.reserve(this->gref_intervals.size());
    kept_bounds.reserve(this->gref_intervals.size());

    // Reference intervals are never filtered: dropping one would shift a fragment into the
    // reference block and silently make every "idx < num_ref_intervals" test wrong.
    for (int64_t i = 0; i < this->num_ref_intervals; ++i) {
        kept.push_back(this->gref_intervals[i]);
        kept_bounds.push_back(this->interval_snarl_bounds[i]);
    }
    int64_t dropped_fragments = 0;
    int64_t dropped_nodes = 0;
    int64_t dropped_bp = 0;
    for (int64_t i = this->num_ref_intervals; i < (int64_t)this->gref_intervals.size(); ++i) {
        const pair<step_handle_t, step_handle_t>& interval = this->gref_intervals[i];
        int64_t length = 0;
        // A fragment visits no node twice, so the number of its steps is the number of
        // its nodes.
        int64_t nodes = 0;
        for (step_handle_t step = interval.first; step != interval.second;
             step = graph->get_next_step(step)) {
            length += graph->get_length(graph->get_handle_of_step(step));
            ++nodes;
        }
        if (length >= minimum_length) {
            kept.push_back(interval);
            kept_bounds.push_back(this->interval_snarl_bounds[i]);
        } else {
            ++dropped_fragments;
            dropped_nodes += nodes;
            dropped_bp += length;
        }
    }
    if (verbose) {
        cerr << "[gref] Length filter (min " << minimum_length << " bp): dropped "
             << dropped_fragments << " fragments (" << dropped_nodes << " nodes, "
             << dropped_bp << " bp)" << endl;
    }

    this->gref_intervals = std::move(kept);
    this->interval_snarl_bounds = std::move(kept_bounds);

    this->node_to_interval.clear();
    for (int64_t i = 0; i < (int64_t)this->gref_intervals.size(); ++i) {
        const pair<step_handle_t, step_handle_t>& interval = this->gref_intervals[i];
        for (step_handle_t step = interval.first; step != interval.second;
             step = graph->get_next_step(step)) {
            this->node_to_interval[graph->get_id(graph->get_handle_of_step(step))] = i;
        }
    }
}



string GrefCover::resolve_base_path_name(int64_t interval_index,
                                         path_handle_t* out_ref_path,
                                         nid_t* out_ref_node) const {
    // Trace back to the nearest reference node and name the fragment after the reference
    // path that node sits on.
    nid_t first_node = graph->get_id(graph->get_handle_of_step(this->gref_intervals[interval_index].first));
    vector<pair<int64_t, nid_t>> ref_nodes = this->get_reference_nodes(first_node, true);

    if (!ref_nodes.empty()) {
        nid_t ref_node_id = ref_nodes.at(0).second;
        int64_t ref_interval_idx = this->node_to_interval.at(ref_node_id);
        path_handle_t ref_path_handle =
            graph->get_path_handle_of_step(this->gref_intervals[ref_interval_idx].first);
        if (out_ref_path != nullptr) {
            *out_ref_path = ref_path_handle;
        }
        if (out_ref_node != nullptr) {
            *out_ref_node = ref_node_id;
        }
        return make_gref_base_name(graph->get_path_name(ref_path_handle));
    }

    // Nothing to trace back to: this fragment is in a component with no reference path in
    // it, which get_reference_nodes() notes is expected after clipping.  Name it after the
    // path it was taken from instead, and leave the out-parameters alone.
    path_handle_t source_path_handle =
        graph->get_path_handle_of_step(this->gref_intervals[interval_index].first);
    return make_gref_base_name(graph->get_path_name(source_path_handle));
}

vector<pair<int64_t, nid_t>> GrefCover::get_reference_nodes(nid_t node_id, bool first) const {

    // search back to reference in order to find the rank.
    unordered_set<nid_t> visited;
    // Min-heap by distance: explore nearest nodes first to find shortest path to reference
    priority_queue<pair<int64_t, nid_t>, vector<pair<int64_t, nid_t>>,
                   std::greater<pair<int64_t, nid_t>>> queue;
    queue.push(make_pair(0, node_id));

    nid_t current_id;
    int64_t distance = 0;

    // output reference intervals
    vector<pair<int64_t, nid_t>> output_reference_nodes;

    while (!queue.empty()) {
        std::tie(distance, current_id) = queue.top();
        queue.pop();

        if (!visited.count(current_id)) {

            visited.insert(current_id);

            if (this->node_to_interval.count(current_id)) {
                int64_t interval_idx = this->node_to_interval.at(current_id);

                const pair<step_handle_t, step_handle_t>& gref_interval = this->gref_intervals.at(interval_idx);

                // we've hit the reference, fish out its step and stop searching.
                if (interval_idx < this->num_ref_intervals) {
                    output_reference_nodes.push_back(make_pair(distance, current_id));
                    if (first) {
                        break;
                    }
                    continue;
                }

                // search out of the snarl -- any parent traversals will overlap here
                graph->follow_edges(graph->get_handle_of_step(gref_interval.first), true, [&](handle_t prev) {
                    queue.push(make_pair(distance + 1, graph->get_id(prev)));
                });
                // hack around gbwtgraph bug (feature?) that does not let you decrement path_end
                path_handle_t path_handle = graph->get_path_handle_of_step(gref_interval.first);
                step_handle_t last_step;
                if (gref_interval.second == graph->path_end(path_handle)) {
                    last_step = graph->path_back(path_handle);
                } else {
                    last_step = graph->get_previous_step(gref_interval.second);
                }
                graph->follow_edges(graph->get_handle_of_step(last_step), false, [&](handle_t next) {
                    queue.push(make_pair(distance + 1, graph->get_id(next)));
                });

            } else {
                // revert to graph search if node not in interval (distance doesn't increase -- we only count intervals)
                graph->follow_edges(graph->get_handle(current_id), false, [&](handle_t next) {
                    queue.push(make_pair(distance, graph->get_id(next)));
                });
                graph->follow_edges(graph->get_handle(current_id), true, [&](handle_t next) {
                    queue.push(make_pair(distance, graph->get_id(next)));
                });
            }

        }
    }

    // Note: output_reference_nodes may be empty if the node is in a disconnected
    // component that cannot trace back to any reference interval (e.g., after clipping)
    return output_reference_nodes;
}

void GrefCover::verify_disjoint() const {
    // One owner per node, established by walking the intervals rather than by trusting
    // node_to_interval -- see the header comment for why that map cannot detect this.
    unordered_map<nid_t, int64_t> owner;
    owner.reserve(this->node_to_interval.size());

    int64_t shared_nodes = 0;
    int64_t repeated_nodes = 0;
    // Report a bounded sample: on a whole chromosome an unbounded list would bury the count.
    const int64_t max_reported = 10;
    vector<string> reports;

    auto describe = [&](int64_t interval_idx) {
        const pair<step_handle_t, step_handle_t>& interval = this->gref_intervals.at(interval_idx);
        path_handle_t path = graph->get_path_handle_of_step(interval.first);
        string kind = interval_idx < this->num_ref_intervals ? "reference" : "fragment";
        return kind + " interval " + std::to_string(interval_idx) + " on " + graph->get_path_name(path);
    };

    for (int64_t i = 0; i < (int64_t)this->gref_intervals.size(); ++i) {
        const pair<step_handle_t, step_handle_t>& interval = this->gref_intervals[i];
        path_handle_t interval_path = graph->get_path_handle_of_step(interval.first);
        // Decommissioned intervals are empty and are skipped by apply(); skip them here too.
        if (interval.first == graph->path_end(interval_path)) {
            continue;
        }
        unordered_set<nid_t> seen_in_interval;
        for (step_handle_t step = interval.first; step != interval.second;
             step = graph->get_next_step(step)) {
            nid_t node_id = graph->get_id(graph->get_handle_of_step(step));

            // A3: no interval contains the same node twice.
            if (!seen_in_interval.insert(node_id).second) {
                ++repeated_nodes;
                if ((int64_t)reports.size() < max_reported) {
                    reports.push_back("node " + std::to_string(node_id) + " appears twice in "
                                      + describe(i));
                }
                continue;
            }

            auto found = owner.find(node_id);
            if (found == owner.end()) {
                owner.emplace(node_id, i);
            } else {
                ++shared_nodes;
                if ((int64_t)reports.size() < max_reported) {
                    reports.push_back("node " + std::to_string(node_id) + " is claimed by both "
                                      + describe(found->second) + " and " + describe(i));
                }
            }
        }
    }

    if (shared_nodes > 0 || repeated_nodes > 0) {
        cerr << "[gref error]: the cover is not node-disjoint: "
             << shared_nodes << " nodes claimed by more than one gref interval, "
             << repeated_nodes << " nodes repeated within one interval" << endl;
        for (const string& report : reports) {
            cerr << "[gref error]:   " << report << endl;
        }
        if (shared_nodes + repeated_nodes > (int64_t)reports.size()) {
            cerr << "[gref error]:   ... and "
                 << (shared_nodes + repeated_nodes - (int64_t)reports.size())
                 << " more" << endl;
        }
        exit(1);
    }

    if (verbose) {
        cerr << "[gref] Node-disjointness verified: " << owner.size()
             << " nodes, each claimed by exactly one of " << this->gref_intervals.size()
             << " intervals" << endl;
    }
}



void GrefCover::enforce_top_level_anchoring(const bdsg::SnarlDistanceIndex& distance_index) {
    using handlegraph::net_handle_t;
    this->excluded_nodes.clear();
    this->excluded_units = 0;
    this->excluded_bp = 0;

    auto interval_of = [&](nid_t node_id) {
        auto found = this->node_to_interval.find(node_id);
        return found == this->node_to_interval.end() ? (int64_t)-1 : found->second;
    };
    // Reference intervals are gref_intervals[0, num_ref_intervals), one per reference path,
    // so the interval index doubles as the identity of the reference contig.
    auto reference_contig_of = [&](nid_t node_id) {
        int64_t idx = interval_of(node_id);
        return (idx >= 0 && idx < this->num_ref_intervals) ? idx : (int64_t)-1;
    };

    // Withhold every node beneath net.  Reference nodes are already claimed and can never be
    // taken by a fragment, so excluding them would be meaningless; only alt sequence counts.
    std::function<void(const net_handle_t&)> withhold = [&](const net_handle_t& net) {
        if (distance_index.is_node(net)) {
            nid_t node_id = distance_index.node_id(net);
            if (reference_contig_of(node_id) < 0 && this->excluded_nodes.insert(node_id).second) {
                this->excluded_bp += graph->get_length(graph->get_handle(node_id));
            }
            return;
        }
        distance_index.for_each_child(net, [&](net_handle_t child) {
            withhold(child);
            return true;
        });
    };

    int64_t snarls_seen = 0;
    int64_t spine_nodes_seen = 0;
    int64_t non_reference_spine_nodes = 0;
    int64_t bridging_snarls = 0;
    vector<string> failures;
    const int64_t max_reported_failures = 5;
    // TODO: Where the index holds a root snarl, as for two cycles that share a node, this
    // throws std::out_of_range.  The index throws it when it reads the record of a chain
    // that for_each_child() on the root gave for the root snarl.
    net_handle_t root = distance_index.get_root();
    distance_index.for_each_child(root, [&](net_handle_t top_chain) {
        distance_index.for_each_child(top_chain, [&](net_handle_t child) {
            if (distance_index.is_snarl(child)) {
                ++snarls_seen;
                // The bounds are sentinels owned by the parent chain, so node_id() is valid
                // on them even though is_node() is not.
                nid_t start_id = distance_index.node_id(distance_index.get_bound(child, false, true));
                nid_t end_id = distance_index.node_id(distance_index.get_bound(child, true, false));
                int64_t start_contig = reference_contig_of(start_id);
                int64_t end_contig = reference_contig_of(end_id);
                if (start_contig < 0 || end_contig < 0 || start_contig != end_contig) {
                    ++this->excluded_units;
                    // Name what failed and how.  "Bridges two contigs" and "has a bound off
                    // the reference" are different problems with different causes, and a bare
                    // count cannot be acted on.
                    if ((int64_t)failures.size() < max_reported_failures) {
                        auto describe = [&](nid_t node_id, int64_t contig) {
                            if (contig < 0) {
                                return string("node ") + std::to_string(node_id) + " (off-reference)";
                            }
                            path_handle_t ref_path = graph->get_path_handle_of_step(
                                this->gref_intervals.at(contig).first);
                            return graph->get_path_name(ref_path);
                        };
                        failures.push_back(describe(start_id, start_contig) + " .. "
                                           + describe(end_id, end_contig));
                    }
                    if (start_contig >= 0 && end_contig >= 0) {
                        ++bridging_snarls;
                    }
                    withhold(child);
                }
            } else if (distance_index.is_node(child)) {
                ++spine_nodes_seen;
                // A bare chain node is linear spine sequence, not a site.  A non-reference one
                // does mean the spine is discontinuous here, but it costs nothing: a run of
                // spine nodes is covered by a single fragment, so there is no second fragment
                // to merge it with.  What has to be excluded is a snarl a fragment could cross
                // INTO, and that is handled above.  Measured: dangling_node, hap_extends_ref_-
                // start/end and unpathed_node each carry a non-reference spine node and
                // produce zero fragments spanning two units.  Withholding these would drop
                // sequence past a reference contig end for no gain.
                if (reference_contig_of(distance_index.node_id(child)) < 0) {
                    ++non_reference_spine_nodes;
                }
            } else {
                // Neither snarl nor node: not observed on any graph tested.  Withhold it
                // rather than assume it is safe.
                ++this->excluded_units;
                withhold(child);
            }
            return true;
        });
        return true;
    });

    if (this->excluded_units > 0) {
        cerr << "[gref] warning: " << this->excluded_units << " of " << snarls_seen
             << " top-level snarls do not have both bounds on one reference contig;"
             << " withholding " << this->excluded_nodes.size() << " nodes ("
             << this->excluded_bp << " bp) from the cover." << endl;
        cerr << "[gref] warning:   " << bridging_snarls << " bridge two reference contigs, "
             << (this->excluded_units - bridging_snarls)
             << " have a bound off the reference" << endl;
        for (const string& failure : failures) {
            cerr << "[gref] warning:   " << failure << endl;
        }
        if (this->excluded_units > (int64_t)failures.size()) {
            cerr << "[gref] warning:   ... and "
                 << (this->excluded_units - (int64_t)failures.size()) << " more" << endl;
        }
    } else if (verbose) {
        cerr << "[gref] Top-level anchoring: all " << snarls_seen
             << " snarls have both bounds on one reference contig ("
             << spine_nodes_seen << " spine nodes, " << non_reference_spine_nodes
             << " off-reference)" << endl;
    }
}

void GrefCover::assign_nesting(const bdsg::SnarlDistanceIndex& distance_index) {
    using handlegraph::net_handle_t;
    int64_t n = (int64_t)this->gref_intervals.size();
    this->interval_parent.assign(n, -1);
    this->interval_level.assign(n, 0);

    auto owner_of = [&](nid_t node_id) {
        auto found = this->node_to_interval.find(node_id);
        return found == this->node_to_interval.end() ? (int64_t)-1 : found->second;
    };

    // Each fragment's depth in the snarl tree: the shallowest depth any of its nodes sits at.
    // A fragment is a run of nodes and they need not all be at one depth, so taking the first
    // node's depth as the fragment's would be arbitrary -- and it was: doing that produced a
    // parent chain with a cycle on chr22, because a fragment could resolve to a parent that
    // was really nested inside it. Depth is what makes ancestry well founded, so it is
    // computed for the whole fragment and a parent must be strictly shallower.
    // Reference intervals are the outermost thing in their component by definition, so they
    // need no walk; only fragments have a depth worth measuring.
    vector<int64_t> depth(n, 0);
    for (int64_t i = this->num_ref_intervals; i < n; ++i) {
        depth[i] = std::numeric_limits<int64_t>::max();
    }
    for (int64_t i = this->num_ref_intervals; i < n; ++i) {
        const pair<step_handle_t, step_handle_t>& interval = this->gref_intervals[i];
        path_handle_t interval_path = graph->get_path_handle_of_step(interval.first);
        if (interval.first == graph->path_end(interval_path)) {
            continue;
        }
        for (step_handle_t step = interval.first; step != interval.second;
             step = graph->get_next_step(step)) {
            nid_t node_id = graph->get_id(graph->get_handle_of_step(step));
            int64_t node_depth =
                (int64_t)distance_index.get_depth(distance_index.get_node_net_handle(node_id));
            depth[i] = min(depth[i], node_depth);
        }
    }

    // Pass 1: each interval's parent.  Climb until a snarl whose bounds are owned by a gref
    // interval that can enclose this one -- that interval's path is the one a caller reports
    // this one's enclosing site against.
    //
    // Reference intervals are included, not assumed to be at the top.  A reference contig can
    // itself sit inside a top-level snarl of another one: on chrOther-v2.1,
    // chrUn_KI270442v1 is nested in chr16_KI270728v1_random, and deconstruct reports it at
    // CH=1 accordingly.
    for (int64_t i = 0; i < n; ++i) {
        const pair<step_handle_t, step_handle_t>& interval = this->gref_intervals[i];
        path_handle_t interval_path = graph->get_path_handle_of_step(interval.first);
        if (interval.first == graph->path_end(interval_path)) {
            continue;
        }
        path_handle_t my_source = graph->get_path_handle_of_step(interval.first);
        auto qualifies = [&](int64_t owner) {
            if (owner < 0 || owner == i) {
                return false;
            }
            if (owner < this->num_ref_intervals) {
                return true;
            }
            // A reference contig is never inside a fragment: fragments are off-reference
            // sequence by construction, so only another reference contig can enclose one.
            if (i < this->num_ref_intervals) {
                return false;
            }
            // Two runs of the same haplotype are rejected as parent and child. This is a heuristic:
            // runs that are disjoint in sequence can still nest in the snarl tree.
            // TODO: On whole-genome CHM13 it may be what gives chr5_1998_alt and chr5_2201_alt
            // level 1 where INFO/CH says 2.
            if (graph->get_path_handle_of_step(this->gref_intervals[owner].first) == my_source) {
                return false;
            }
            return depth[owner] < depth[i];
        };
        // A snarl counts as lying inside a fragment only when that fragment owns BOTH of its
        // boundary nodes.  Owning one is satisfied by a sibling allele that merely touches the
        // boundary, and a sibling is not an ancestor: on chr22 all 48 wrong parents shared a
        // top-level snarl with the fragment they were wrongly given.
        auto owner_of_snarl = [&](const net_handle_t& snarl) -> int64_t {
            nid_t s = distance_index.node_id(distance_index.get_bound(snarl, false, true));
            nid_t e = distance_index.node_id(distance_index.get_bound(snarl, true, false));
            int64_t so = owner_of(s), eo = owner_of(e);
            return (so == eo && qualifies(so)) ? so : (int64_t)-1;
        };

        // Start from the smallest net_handle containing the WHOLE fragment, not from its
        // first node.  A fragment is an allele of one site, and that site is the common
        // ancestor of all its nodes.  Climbing from the first node instead finds the first
        // ancestor bounded by any owned node, which can be a SIBLING allele that happens to
        // touch that boundary -- measured on chr22, that made chr22_1002_alt a child of
        // chr22_1756_alt when the VCF has both at CH=1 with the same PS, two alleles of one
        // site.
        nid_t first_node = graph->get_id(graph->get_handle_of_step(interval.first));
        vector<net_handle_t> lineage;
        unordered_map<size_t, int64_t> lineage_pos;
        for (net_handle_t up = distance_index.get_node_net_handle(first_node); ;
             up = distance_index.get_parent(up)) {
            lineage_pos[handlegraph::as_integer(up)] = (int64_t)lineage.size();
            lineage.push_back(up);
            if (distance_index.is_root(up)) {
                break;
            }
        }
        int64_t common = 0;
        for (step_handle_t step = interval.first; step != interval.second;
             step = graph->get_next_step(step)) {
            net_handle_t up = distance_index.get_node_net_handle(
                graph->get_id(graph->get_handle_of_step(step)));
            while (lineage_pos.find(handlegraph::as_integer(up)) == lineage_pos.end()) {
                if (distance_index.is_root(up)) {
                    break;
                }
                up = distance_index.get_parent(up);
            }
            auto found = lineage_pos.find(handlegraph::as_integer(up));
            if (found != lineage_pos.end()) {
                common = max(common, found->second);
            }
        }

        net_handle_t net = lineage[common];
        // The common ancestor may itself be the site.
        if (distance_index.is_snarl(net) && !distance_index.is_root(net)) {
            int64_t owner = owner_of_snarl(net);
            if (owner >= 0) {
                this->interval_parent[i] = owner;
                continue;
            }
        }
        while (!distance_index.is_root(net)) {
            net_handle_t up = distance_index.get_parent(net);
            if (distance_index.is_root(up)) {
                break;
            }
            if (distance_index.is_snarl(up)) {
                int64_t owner = owner_of_snarl(up);
                if (owner >= 0) {
                    this->interval_parent[i] = owner;
                    break;
                }
            }
            net = up;
        }
    }

    // Pass 2: levels, from the parent chain.  Memoised, and guarded against a cycle -- the
    // snarl tree is a tree so one cannot arise, but a wrong parent would otherwise hang here
    // rather than produce a visibly wrong number.
    const int64_t IN_PROGRESS = -1;
    // level is the length of the parent chain, uniformly: an outermost reference contig is 0,
    // a reference contig nested in another is 1, a fragment hanging off the base reference is
    // 1, one inside a level-1 fragment is 2.  That makes it equal to INFO/CH for every record
    // on the contig, which is the whole point of the column.
    std::function<int64_t(int64_t)> level_of = [&](int64_t i) -> int64_t {
        if (this->interval_level[i] == IN_PROGRESS) {
            cerr << "[gref error]: nesting cycle at interval " << i
                 << "; the parent chain is not a tree" << endl;
            exit(1);
        }
        if (this->interval_level[i] != 0) {
            return this->interval_level[i];
        }
        this->interval_level[i] = IN_PROGRESS;
        int64_t parent = this->interval_parent[i];
        int64_t level = parent < 0 ? 0 : level_of(parent) + 1;
        this->interval_level[i] = level;
        return level;
    };
    for (int64_t i = 0; i < n; ++i) {
        level_of(i);
    }

    if (verbose) {
        map<int64_t, int64_t> histogram;
        for (int64_t i = this->num_ref_intervals; i < n; ++i) {
            ++histogram[this->interval_level[i]];
        }
        cerr << "[gref] Nesting levels:";
        for (const auto& level_count : histogram) {
            cerr << " " << level_count.first << ":" << level_count.second;
        }
        cerr << endl;
    }
}

void GrefCover::assign_top_level_snarls(const bdsg::SnarlDistanceIndex& distance_index) {
    // The unit of the top-level decomposition is a child of a top-level chain: either a
    // top-level snarl or a bare node of the chain (the spine).  Every node of the graph is
    // in exactly one unit.  A fragment can be processed independently of every other
    // fragment exactly when all of its nodes are in one unit -- that is the property this
    // measures, and the containing snarl it records is only meaningful when it holds.
    //
    // Spine nodes get one unit each rather than sharing a "spine" bucket, because two
    // distinct spine nodes are as separable as two snarls: whatever lies between them on
    // the chain is a top-level snarl a fragment would have had to cross to touch both.
    using handlegraph::net_handle_t;
    auto start_time = std::chrono::steady_clock::now();
    TopLevelSnarlStats stats;

    // unit >= 0 indexes snarl_bounds; unit <= -2 is a spine node.
    vector<pair<nid_t, nid_t>> snarl_bounds;
    int64_t next_spine_unit = -2;

    // Node -> unit, kept only for the nodes a fragment owns.  Reference nodes are
    // pre-assigned and verify_disjoint() forbids a fragment from holding one, so skipping
    // them loses nothing and holds the map to the size of the alt cover rather than the
    // graph (388k entries instead of 2.2M on chrY).
    unordered_map<nid_t, int64_t> node_unit;

    auto interval_of = [&](nid_t node_id) {
        auto found = this->node_to_interval.find(node_id);
        return found == this->node_to_interval.end() ? (int64_t)-1 : found->second;
    };
    auto is_fragment_node = [&](nid_t node_id) {
        return interval_of(node_id) >= this->num_ref_intervals;
    };

    // Record node -> unit, flagging any node two units both claim.  The decomposition is a
    // partition, so that cannot happen; if it did, every count below would be meaningless,
    // so it is counted rather than assumed.
    auto place = [&](nid_t node_id, int64_t unit) {
        auto placed = node_unit.emplace(node_id, unit);
        if (!placed.second && placed.first->second != unit) {
            ++stats.nodes_claimed_twice;
            placed.first->second = unit;
        }
    };

    // Claim every node beneath net for unit.  Top-down descent, not a per-node climb:
    // measured 10x cheaper, and it produces the node -> unit grouping directly.
    std::function<void(const net_handle_t&, int64_t)> claim =
        [&](const net_handle_t& net, int64_t unit) {
        if (distance_index.is_node(net)) {
            nid_t node_id = distance_index.node_id(net);
            if (is_fragment_node(node_id)) {
                place(node_id, unit);
            }
            return;
        }
        distance_index.for_each_child(net, [&](net_handle_t child) {
            claim(child, unit);
            return true;
        });
    };

    // One child of a top-level chain.
    auto handle_chain_child = [&](const net_handle_t& child) {
        if (distance_index.is_snarl(child)) {
            // The bounds are sentinels belonging to the parent chain, so they are spine
            // nodes: node_id() is valid on them even though is_node() is not.  That is what
            // makes "anchored" mean "both bounds are pre-assigned reference nodes", and
            // therefore uncrossable by any fragment.  Whether they are is checked and
            // reported by enforce_top_level_anchoring(), before the cover is built.
            nid_t start_id = distance_index.node_id(distance_index.get_bound(child, false, true));
            nid_t end_id = distance_index.node_id(distance_index.get_bound(child, true, false));
            int64_t unit = (int64_t)snarl_bounds.size();
            snarl_bounds.push_back({start_id, end_id});
            ++stats.top_level_snarls;
            claim(child, unit);
        } else if (distance_index.is_node(child)) {
            nid_t node_id = distance_index.node_id(child);
            ++stats.spine_nodes;
            if (is_fragment_node(node_id)) {
                place(node_id, next_spine_unit);
            }
            --next_spine_unit;
        } else {
            // Not observed on any graph tested.  Give it a unit of its own so the
            // per-fragment test stays total, and count it so it cannot pass unnoticed.
            ++stats.unexpected_chain_children;
            claim(child, next_spine_unit--);
        }
    };

    // Top-level chains are the children of the root.  Where the index holds a root snarl,
    // for_each_child() on the root gives the chains of that root snarl in its place, and it
    // gives a lone node as a chain, so every child here is a chain.
    net_handle_t root = distance_index.get_root();
    distance_index.for_each_child(root, [&](net_handle_t top_chain) {
        ++stats.top_level_chains;
        distance_index.for_each_child(top_chain, [&](net_handle_t child) {
            handle_chain_child(child);
            return true;
        });
        return true;
    });

    // Now test every fragment against the partition.
    const int64_t max_reported = 10;
    vector<string> reports;
    unordered_set<int64_t> units;
    unordered_set<int64_t> occupied_snarls;

    for (int64_t i = this->num_ref_intervals; i < (int64_t)this->gref_intervals.size(); ++i) {
        const pair<step_handle_t, step_handle_t>& interval = this->gref_intervals[i];
        this->interval_snarl_bounds[i] = {0, 0};
        if (interval.first == graph->path_end(graph->get_path_handle_of_step(interval.first))) {
            // decommissioned: apply() skips it, so it is not a fragment
            continue;
        }
        ++stats.fragments;

        units.clear();
        int64_t unmapped = 0;
        nid_t first_node = 0;
        nid_t last_node = 0;
        for (step_handle_t step = interval.first; step != interval.second;
             step = graph->get_next_step(step)) {
            nid_t node_id = graph->get_id(graph->get_handle_of_step(step));
            if (first_node == 0) {
                first_node = node_id;
            }
            last_node = node_id;
            auto found = node_unit.find(node_id);
            if (found == node_unit.end()) {
                ++unmapped;
            } else {
                units.insert(found->second);
            }
        }

        int64_t snarl_units = 0;
        int64_t only_snarl_unit = -1;
        for (int64_t unit : units) {
            if (unit >= 0) {
                ++snarl_units;
                only_snarl_unit = unit;
            }
        }
        stats.max_snarls_in_one_fragment = max(stats.max_snarls_in_one_fragment, snarl_units);
        stats.max_units_in_one_fragment = max(stats.max_units_in_one_fragment,
                                              (int64_t)units.size());
        if (unmapped > 0) {
            ++stats.fragments_with_unmapped_nodes;
        }
        if ((int64_t)units.size() > snarl_units) {
            ++stats.fragments_touching_spine;
        }
        if (snarl_units >= 2) {
            ++stats.fragments_spanning_snarls;
        }
        if ((int64_t)units.size() >= 2) {
            ++stats.fragments_spanning_units;
        }

        if (units.size() == 1 && unmapped == 0) {
            if (snarl_units == 1) {
                ++stats.fragments_in_one_snarl;
                occupied_snarls.insert(only_snarl_unit);
                // The only case where a containing top-level snarl exists.
                this->interval_snarl_bounds[i] = snarl_bounds[only_snarl_unit];
            } else {
                ++stats.fragments_on_one_spine_node;
            }
        } else if ((int64_t)reports.size() < max_reported) {
            reports.push_back("interval " + std::to_string(i) + " on "
                              + graph->get_path_name(graph->get_path_handle_of_step(interval.first))
                              + " nodes " + std::to_string(first_node) + ".." + std::to_string(last_node)
                              + " touches " + std::to_string(snarl_units) + " top-level snarl(s), "
                              + std::to_string((int64_t)units.size() - snarl_units) + " spine node(s), "
                              + std::to_string(unmapped) + " unplaced node(s)");
        }
    }

    stats.distinct_snarls_with_fragments = (int64_t)occupied_snarls.size();
    this->top_level_snarl_stats = stats;

    if (verbose) {
        double seconds = std::chrono::duration<double>(
            std::chrono::steady_clock::now() - start_time).count();
        cerr << "[gref] Mapped the cover onto the top-level decomposition in "
             << std::fixed << std::setprecision(2) << seconds << " s" << endl;
        cerr << "[gref] Top-level decomposition: " << stats.top_level_chains << " chains, "
             << stats.top_level_snarls << " top-level snarls, " << stats.spine_nodes
             << " spine nodes" << endl
             // Anchoring is reported by enforce_top_level_anchoring(), which tests the
             // condition that is actually enforced -- both bounds on ONE reference contig.
             // This used to print the weaker "has a non-reference bound" count beside it, so
             // chrOther-v2.1 showed 7 failures in one line and 2 in the next.
             << "[gref]   fragments: " << stats.fragments << " total, "
             << stats.fragments_in_one_snarl << " wholly inside one top-level snarl ("
             << stats.distinct_snarls_with_fragments << " distinct snarls), "
             << stats.fragments_on_one_spine_node << " on a single spine node" << endl
             << "[gref]   fragments spanning >1 top-level snarl: "
             << stats.fragments_spanning_snarls << " (max " << stats.max_snarls_in_one_fragment
             << " snarls in one fragment)" << endl
             << "[gref]   fragments spanning >1 unit: " << stats.fragments_spanning_units
             << " (max " << stats.max_units_in_one_fragment << " units); "
             << stats.fragments_touching_spine << " touch the spine; "
             << stats.fragments_with_unmapped_nodes << " have unplaced nodes" << endl;
        if (stats.unexpected_chain_children > 0) {
            cerr << "[gref]   warning: " << stats.unexpected_chain_children
                 << " top-level chain children were neither a snarl nor a node" << endl;
        }
        if (stats.nodes_claimed_twice > 0) {
            cerr << "[gref]   warning: " << stats.nodes_claimed_twice
                 << " nodes were placed in two different top-level units" << endl;
        }
        for (const string& report : reports) {
            cerr << "[gref]   " << report << endl;
        }
        if (stats.fragments - stats.fragments_in_one_snarl - stats.fragments_on_one_spine_node
            > (int64_t)reports.size()) {
            cerr << "[gref]   ... and "
                 << (stats.fragments - stats.fragments_in_one_snarl
                     - stats.fragments_on_one_spine_node - (int64_t)reports.size())
                 << " more not contained in a single unit" << endl;
        }
    }
}

void GrefCover::verify_cover(int64_t minimum_length) const {
    // Report sequence no fragment claims.  Only meaningful at minimum_length <= 1: above it,
    // short intervals are filtered after this runs and their nodes are expected to be
    // uncovered, so the count would be noise.
    //
    // There used to be a verbose summary here reporting node and interval totals.  It was
    // deleted rather than fixed: it ran before filter_short_intervals() and reported the
    // pre-filter interval count as though it were the result -- "169 ref + 45537 alt" on
    // chrOther-v2.1, against 92 actual fragments -- and its uncovered figure restated what
    // enforce_top_level_anchoring() had already printed three lines earlier.  The true count
    // is printed by compute() after the filter, and the useful checks live in
    // verify_disjoint() and assign_top_level_snarls().
    if (minimum_length > 1) {
        return;
    }
    int64_t uncovered_nodes = 0;
    int64_t uncovered_length = 0;
    graph->for_each_handle([&](handle_t handle) {
        if (!node_to_interval.count(graph->get_id(handle))) {
            ++uncovered_nodes;
            uncovered_length += graph->get_length(handle);
        }
    });
    if (uncovered_nodes > 0) {
        cerr << "[gref] warning: " << uncovered_nodes << " nodes ("
             << uncovered_length << " bp) not covered by gref paths" << endl;
    }
}

void GrefCover::copy_base_paths_to_gref(MutablePathMutableHandleGraph* mutable_graph,
                                            const unordered_set<path_handle_t>& reference_paths) {
    for (const path_handle_t& ref_path : reference_paths) {
        string ref_name = mutable_graph->get_path_name(ref_path);

        // Same naming rule the fragments use, minus the subrange strip, so a fragment
        // and the contig it hangs off always agree on their base name while subpaths of
        // one contig stay distinct.
        string new_name = make_gref_copy_name(ref_name);

        // Two reference paths mapping to one gref name would mean silently publishing
        // only one of them, so refuse rather than drop sequence on the floor.
        if (mutable_graph->has_path(new_name)) {
            cerr << "[gref] error: reference path " << ref_name << " maps to gref path "
                 << new_name << ", which already exists. Reference paths must have distinct"
                 << " gref names; run vg paths --compute-gref on a graph with no gref paths"
                 << " in it." << endl;
            exit(1);
        }

        // Create the new path with same sense as original
        path_handle_t new_path = mutable_graph->create_path_handle(new_name, false);

        // Copy all steps from original path to new path
        mutable_graph->for_each_step_in_path(ref_path, [&](step_handle_t step) {
            mutable_graph->append_step(new_path, mutable_graph->get_handle_of_step(step));
            return true;
        });

#ifdef debug
        cerr << "[gref] copy_base_paths_to_gref: copied " << ref_name << " -> " << new_name << endl;
#endif
    }
}

void GrefCover::write_gref_segments(ostream& os) {
    // Header, '#'-prefixed so it is skipped by the usual conventions (grep -v '^#',
    // pandas comment='#', bedtools).  Cactus concatenates the per-chromosome tables and drops
    // every header but the first, so the merged file keeps exactly one.
    // Columns 1-6 are a valid BED6: chrom/start/end/name/score/strand.  The score slot
    // carries the nesting level rather than a placeholder -- it is a small non-negative
    // integer, which is what that field wants, and it is the column people filter on.  That
    // makes `cut -f1-6` usable by bedtools directly, including strand-aware operations.
    os << "#source_path\tsource_start\tsource_end\tgref_contig\tlevel\tstrand"
       << "\tref_contig\tref_start\tref_end"
       << "\ttop_level_snarl" << endl;

    // Numbering starts from scratch, exactly as apply() does; see the note there.

    // Pre-compute reference node positions by walking all reference intervals once.
    // Maps node ID -> (ref_path_handle, offset of node start on ref path)
    unordered_map<nid_t, pair<path_handle_t, int64_t>> ref_node_positions;
    for (int64_t i = 0; i < this->num_ref_intervals; ++i) {
        const pair<step_handle_t, step_handle_t>& ref_interval = this->gref_intervals[i];
        path_handle_t ref_path_handle = graph->get_path_handle_of_step(ref_interval.first);
        int64_t offset = 0;
        for (step_handle_t step = ref_interval.first; step != ref_interval.second;
             step = graph->get_next_step(step)) {
            nid_t node_id = graph->get_id(graph->get_handle_of_step(step));
            ref_node_positions[node_id] = make_pair(ref_path_handle, offset);
            offset += graph->get_length(graph->get_handle_of_step(step));
        }
    }

    // Collect the specific steps whose offsets we need (interval boundaries only).
    // This avoids caching every step of every source path.
    unordered_set<step_handle_t> needed_steps;
    unordered_set<path_handle_t> source_paths_needed;
    for (int64_t i = this->num_ref_intervals; i < this->gref_intervals.size(); ++i) {
        const pair<step_handle_t, step_handle_t>& interval = this->gref_intervals[i];
        path_handle_t ph = graph->get_path_handle_of_step(interval.first);
        source_paths_needed.insert(ph);
        needed_steps.insert(interval.first);
        needed_steps.insert(interval.second);
    }
    // Walk each source path once, caching offsets only for needed steps.
    // Also cache path_end -> total path length for computing interval end offsets.
    unordered_map<step_handle_t, int64_t> step_offset_cache;
    // Where each source path touches the reference, in path order.  A fragment's enclosing
    // reference window is the span between the last such touch before it and the first
    // after it: the reference interval the fragment is an alternative to.  That is what the
    // snarl bounds used to approximate, derived from the path itself instead, so it is
    // available whether or not the cover was built from snarl traversals.
    unordered_map<path_handle_t, vector<pair<int64_t, nid_t>>> ref_anchors;
    for (const path_handle_t& ph : source_paths_needed) {
        int64_t offset = 0;
        vector<pair<int64_t, nid_t>>& anchors = ref_anchors[ph];
        for (step_handle_t step = graph->path_begin(ph);
             step != graph->path_end(ph);
             step = graph->get_next_step(step)) {
            if (needed_steps.count(step)) {
                step_offset_cache[step] = offset;
            }
            nid_t step_node = graph->get_id(graph->get_handle_of_step(step));
            if (ref_node_positions.count(step_node)) {
                anchors.emplace_back(offset, step_node);
            }
            offset += graph->get_length(graph->get_handle_of_step(step));
        }
        // Cache path_end sentinel with total path length
        step_handle_t path_end = graph->path_end(ph);
        if (needed_steps.count(path_end)) {
            step_offset_cache[path_end] = offset;
        }
    }

    // Cache resolved source display names per path handle to avoid
    // repeated parse_path_name/create_path_name per interval.
    // Stores (display_name, subrange_offset) per source path.
    unordered_map<path_handle_t, pair<string, int64_t>> source_display_cache;
    // Subrange offset of each reference path, for columns 8-9.
    unordered_map<path_handle_t, int64_t> ref_offset_cache;

    // One pass: skip what apply() skips, name each surviving interval as we go.
    //
    // This used to be two passes over a precomputed list, because the parent_contig column
    // needed the name of an interval that might sit at a higher index.  That column is gone
    // (it restated ref_contig on 76% of rows and named a contig without a position on the
    // rest), so nothing needs a name but the row being written.
    //
    // Skipped: an interval decommissioned to a path_end sentinel, and one of mixed
    // orientation, which apply() also refuses to write.  Runs split at orientation flips so a
    // mixed interval should be unreachable; the check is a net, matching apply()'s.
    unordered_map<string, int64_t> gref_counter;

    // Write each gref interval
    for (int64_t i = this->num_ref_intervals; i < (int64_t)this->gref_intervals.size(); ++i) {
        const pair<step_handle_t, step_handle_t>& interval = this->gref_intervals[i];
        path_handle_t source_path_handle = graph->get_path_handle_of_step(interval.first);
        if (interval.first == graph->path_end(source_path_handle)) {
            continue;
        }
        bool all_reverse = graph->get_is_reverse(graph->get_handle_of_step(interval.first));
        bool mixed = false;
        for (step_handle_t step = interval.first; step != interval.second;
             step = graph->get_next_step(step)) {
            if (graph->get_is_reverse(graph->get_handle_of_step(step)) != all_reverse) {
                mixed = true;
                break;
            }
        }
        if (mixed) {
            continue;
        }

        // Look up pre-computed source path offsets
        int64_t source_start = step_offset_cache.at(interval.first);
        int64_t source_end = step_offset_cache.at(interval.second);

        // Name the fragment with the same call apply() will use, so the two agree by
        // construction rather than by two implementations happening to match.  Only the
        // reference *window* below varies with what information is available; the contig it
        // is measured on is always the one named in the gref path name.
        string ref_path_name = ".";
        int64_t ref_start = 0;
        int64_t ref_end = 0;
        path_handle_t ref_path_handle;
        nid_t traced_ref_node = 0;
        string base_path_name = this->resolve_base_path_name(i, &ref_path_handle, &traced_ref_node);

        if (traced_ref_node != 0) {
            ref_path_name = graph->get_path_name(ref_path_handle);

            // Narrowest honest window: the single reference node the trace landed on.  The
            // two branches below widen it when they can.
            ref_start = ref_node_positions[traced_ref_node].second;
            ref_end = ref_start + graph->get_length(graph->get_handle(traced_ref_node));

            // The window comes from this fragment's own source path: the last place it
            // touches this reference contig before the fragment and the first at or after
            // it.  Anchors on any other contig are skipped -- the window has to be measured
            // on the contig named in column 7.
            //
            // interval_snarl_bounds now holds the containing top-level snarl, and it is
            // deliberately NOT used here.  A top-level snarl is a child of the top-level
            // chain, not a bubble: on chrY the median one spans 185 kb of CHM13 and the
            // largest holds a quarter of the graph, because 77% of reference nodes live
            // *inside* top-level snarls rather than on the chain.  Measured over the 2,742
            // chrY fragments, taking the window from the snarl bounds instead of the anchors
            // moves the median window from 111 bp to 185,051 bp, the mean from 7.1 kb to
            // 425 kb, and the share of rows whose window is indistinguishable from another
            // row's from 41% to 83%.  It is a correct containment window and a useless one.
            const vector<pair<int64_t, nid_t>>& anchors = ref_anchors[source_path_handle];
            const pair<int64_t, nid_t>* left_anchor = nullptr;
            const pair<int64_t, nid_t>* right_anchor = nullptr;
            for (auto it = std::lower_bound(anchors.begin(), anchors.end(),
                                            make_pair(source_start, (nid_t)0));
                 it != anchors.begin(); ) {
                --it;
                if (ref_node_positions[it->second].first == ref_path_handle) {
                    left_anchor = &*it;
                    break;
                }
            }
            for (auto it = std::lower_bound(anchors.begin(), anchors.end(),
                                            make_pair(source_end, (nid_t)0));
                 it != anchors.end(); ++it) {
                if (ref_node_positions[it->second].first == ref_path_handle) {
                    right_anchor = &*it;
                    break;
                }
            }

            auto anchor_span = [&](const pair<int64_t, nid_t>* a) {
                const auto& pos = ref_node_positions[a->second];
                return make_pair(pos.second,
                                 pos.second + graph->get_length(graph->get_handle(a->second)));
            };
            if (left_anchor != nullptr || right_anchor != nullptr) {
                auto l = anchor_span(left_anchor != nullptr ? left_anchor : right_anchor);
                auto r = anchor_span(right_anchor != nullptr ? right_anchor : left_anchor);
                ref_start = min(l.first, r.first);
                ref_end = max(l.second, r.second);
            }
        }

        string gref_name = make_gref_name(base_path_name, ++gref_counter[base_path_name]);

        // Resolve source path name to full-path coordinates using cached result.
        // Parses path name once per source path to extract subrange offset and
        // strip the #0 phase block.
        auto cache_it = source_display_cache.find(source_path_handle);
        if (cache_it == source_display_cache.end()) {
            string source_path_name = graph->get_path_name(source_path_handle);
            PathSense sense;
            string sample, locus;
            size_t haplotype, phase_block;
            subrange_t subrange;
            PathMetadata::parse_path_name(source_path_name, sense, sample, locus, haplotype, phase_block, subrange);
            int64_t subrange_offset = (subrange != PathMetadata::NO_SUBRANGE) ? subrange.first : 0;
            if (phase_block == 0) {
                phase_block = PathMetadata::NO_PHASE_BLOCK;
                sense = PathSense::REFERENCE;
            }
            string display_name = PathMetadata::create_path_name(sense, sample, locus, haplotype, phase_block, PathMetadata::NO_SUBRANGE);
            cache_it = source_display_cache.emplace(source_path_handle, make_pair(std::move(display_name), subrange_offset)).first;
        }
        const string& display_source_name = cache_it->second.first;
        int64_t display_source_start = source_start + cache_it->second.second;
        int64_t display_source_end = source_end + cache_it->second.second;

        // Reference coordinates carry the reference path's own subrange offset, for the same
        // reason the source coordinates above carry the source path's: ref_node_positions is
        // built by walking the reference interval from zero, so on a graph whose reference is
        // a subpath (GRCh38#0#chr1[1000-1260]) the offsets are relative to the subpath while
        // both vg deconstruct and vg call add the offset to POS.  Without this, columns 8-9
        // are shifted by the offset against every coordinate in the VCF they are meant to be
        // read beside.  No current corpus has subranged reference paths, so this changes
        // nothing today and prevents a silent shift the first time one does.
        int64_t ref_offset = 0;
        if (traced_ref_node != 0) {
            auto ref_cache_it = ref_offset_cache.find(ref_path_handle);
            if (ref_cache_it == ref_offset_cache.end()) {
                subrange_t ref_subrange = graph->get_subrange(ref_path_handle);
                ref_cache_it = ref_offset_cache.emplace(
                    ref_path_handle,
                    ref_subrange != PathMetadata::NO_SUBRANGE ? (int64_t)ref_subrange.first : 0).first;
            }
            ref_offset = ref_cache_it->second;
        }

        // The top-level snarl this fragment sits in.  Both bounds are reference nodes on one
        // contig (enforce_top_level_anchoring), so it names the site the fragment is an allele
        // of, and every fragment inside that snarl reports the same one.
        //
        // Ordered by position on the reference, not by the orientation the decomposition
        // happened to traverse the chain in, so the same site reads the same on every row.
        pair<nid_t, nid_t> top_snarl = this->interval_snarl_bounds[i];
        if (top_snarl.first != 0 && top_snarl.second != 0) {
            auto left = ref_node_positions.find(top_snarl.first);
            auto right = ref_node_positions.find(top_snarl.second);
            if (left != ref_node_positions.end() && right != ref_node_positions.end() &&
                left->second.first == right->second.first &&
                right->second.second < left->second.second) {
                std::swap(top_snarl.first, top_snarl.second);
            }
        }
        // Spelled exactly as vg deconstruct and vg call spell the record ID of that snarl, so
        // it joins straight to a VCF ID or to the PS of a record nested inside this fragment.
        // "." when the fragment sits on a top-level chain spine node rather than inside any
        // snarl, and so has no site to name.
        string top_snarl_id = (top_snarl.first == 0 && top_snarl.second == 0)
            ? "."
            : ">" + std::to_string(top_snarl.first) + ">" + std::to_string(top_snarl.second);

        // Output the BED line
        os << display_source_name << "\t"
           << display_source_start << "\t"
           << display_source_end << "\t"
           << gref_name << "\t"
           << (this->interval_level.empty() ? 0 : this->interval_level[i]) << "\t"
           // Strand of the fragment against columns 1-3.  apply() reverse-complements an
           // all-reverse run so the emitted contig always reads forward, which means the
           // sequence at source_path[source_start:source_end] is the REVERSE COMPLEMENT of
           // the gref contig for these.  26 of 2137 chr22 fragments.  Without this column
           // cols 1-3 are a BED interval whose sequence silently disagrees with the VCF's
           // REF/ALT, and nothing else in the table or the VCF reveals it.
           << (all_reverse ? '-' : '+') << "\t"
           << ref_path_name << "\t"
           << (ref_start + ref_offset) << "\t"
           << (ref_end + ref_offset) << "\t"
           << top_snarl_id << "\n";
    }
}

/// Return the gRef path with a step on `handle`, or "" if there is none.
static string gref_path_on(const PathHandleGraph& graph, handle_t handle) {
    string owner;
    graph.for_each_step_on_handle(handle, [&](const step_handle_t& step) {
        if (const string n = graph.get_path_name(graph.get_path_handle_of_step(step));
            GrefCover::is_gref_derived(n)) {
            owner = n;
            return false;
        }
        return true;
    });
    return owner;
}

/**
 * Return a gRef path, other than `path_name` itself, that has a node next to an end of path
 * `path_name`, or "" if there is none.
 *
 * For a fragment, either end will do. A fragment is a maximal run of uncovered nodes, so its
 * neighbours at both ends are boundary nodes of the same enclosing snarl.
 */
static string gref_neighbor_of(const PathHandleGraph& graph, const string& path_name) {
    string neighbor;
    if (!graph.has_path(path_name)) {
        return neighbor;
    }
    const path_handle_t p = graph.get_path_handle(path_name);
    if (graph.is_empty(p)) {
        return neighbor;
    }
    for (bool left : {true, false}) {
        const handle_t end = graph.get_handle_of_step(left ? graph.path_begin(p) : graph.path_back(p));
        graph.follow_edges(end, left, [&](const handle_t& next) {
            if (const string owner = gref_path_on(graph, next); !owner.empty() && owner != path_name) {
                neighbor = owner;
                return false;
            }
            return true;
        });
        if (!neighbor.empty()) {
            break;
        }
    }
    return neighbor;
}

/**
 * Return how many levels of non-reference sequence a path lies in.
 *
 * A base contig, or the gRef copy of one, is level 0. A fragment is one level deeper than the gRef
 * path next to it, since the paths of a gRef cover share no nodes. A fragment with no gRef path
 * next to it is level 1, as when the fragment next to it was too short to be written.
 *
 * @param by_path The levels found so far, by path name.
 * @param in_progress The paths whose levels are being found.
 */
static int gref_level_of(const PathHandleGraph& graph, const string& path_name,
                         map<string, int>& by_path, unordered_set<string>& in_progress) {
    // A clipped fragment is a subpath, so its name ends in [offset].
    if (!GrefCover::is_gref_name(Paths::strip_subrange(path_name))) {
        return 0;
    }
    if (auto seen = by_path.find(path_name); seen != by_path.end()) {
        return seen->second;
    }
    if (!in_progress.insert(path_name).second) {
        // A cover is a tree, so this means a broken cover. Stop rather than recurse forever.
        return 1;
    }
    const string neighbor = gref_neighbor_of(graph, path_name);
    const int level = neighbor.empty() ? 1 : gref_level_of(graph, neighbor, by_path, in_progress) + 1;
    in_progress.erase(path_name);
    by_path[path_name] = level;
    return level;
}

map<string, int> gref_contig_levels(const PathHandleGraph& graph,
                                    const vector<string>& ref_paths) {
    map<string, int> gref_levels;
    map<string, int> by_path;
    unordered_set<string> in_progress;
    for (const string& ref_path : ref_paths) {
        const int level = gref_level_of(graph, ref_path, by_path, in_progress);
        if (level > 0) {
            const string locus = PathMetadata::parse_locus_name(ref_path);
            gref_levels[locus != PathMetadata::NO_LOCUS_NAME ? locus : ref_path] = level;
        }
    }
    return gref_levels;
}

namespace {

/// Return the index of the last column with the given name, or otherwise if no
/// column has it.
size_t column_named(const vector<string>& columns, string_view name, size_t otherwise) {
    auto found = std::find(columns.rbegin(), columns.rend(), name);
    return found == columns.rend() ? otherwise : columns.rend() - found - 1;
}

}

unordered_map<string, string> GrefCover::read_top_level_snarls(istream& is) {
    // Find the columns by their names in the header.
    size_t contig_column = string::npos;
    size_t snarl_column = string::npos;
    unordered_map<string, string> result;
    string line;
    vector<string> columns;
    while (getline(is, line)) {
        if (line.empty()) {
            continue;
        }
        bool is_header = line[0] == '#';
        columns.clear();
        stringstream fields(is_header ? line.substr(1) : line);
        for (string field; getline(fields, field, '\t');) {
            columns.push_back(field);
        }
        if (is_header) {
            contig_column = column_named(columns, "gref_contig", contig_column);
            snarl_column = column_named(columns, "top_level_snarl", snarl_column);
            continue;
        }
        if (contig_column == string::npos || snarl_column == string::npos) {
            throw runtime_error("gref segments table has no header naming gref_contig and top_level_snarl columns");
        }
        if (columns.size() <= std::max(contig_column, snarl_column)) {
            throw runtime_error("gref segments table row has too few columns: " + line);
        }
        if (columns[snarl_column] != ".") {
            result[columns[contig_column]] = columns[snarl_column];
        }
    }
    return result;
}


//------------------------------------------------------------------------------

using gbwtgraph::GBWTGraph;

GrefIndex::GrefIndex(const gbwtgraph::GBZ& gbz, const std::string& name_prefix) : graph(gbz.graph) {
    if (graph.get_node_count() > 0) {
        min_id = graph.min_node_id();
        positions.resize(graph.max_node_id() - min_id + 1);
    }

    // Put the gref paths in order along the gref. Each key holds the name
    // without its _<N>_alt suffix, the length of the suffix, the suffix, the
    // start on the full path, and the GBWT path. A name with no suffix has a
    // suffix of length 0, which puts it before the alt contigs named for it.
    // A longer suffix has a larger N, and suffixes of one length are in order
    // of N, because N has no leading zeros.
    std::vector<std::tuple<std::string, size_t, std::string, uint64_t, gbwt::size_type>> found;
    for_each_path_start(gbz.index, [&](gbwt::size_type path_id, const std::string& name, uint64_t start) {
        if (name.compare(0, name_prefix.size(), name_prefix) != 0) {
            return;
        }
        std::string base = GrefCover::parse_base_path(name);
        std::string suffix = name.substr(base.size());
        found.emplace_back(std::move(base), suffix.size(), std::move(suffix), start, path_id);
    });
    std::sort(found.begin(), found.end());

    for (const auto& [base, suffix_length, suffix, start, path_id] : found) {
        std::string name = base + suffix;
        auto rank = static_cast<uint32_t>(paths.size());
        PathSteps steps(graph, path_id);
        // Alt contigs have fragment names, which end in _<N>_alt.
        bool is_alt_contig = GrefCover::is_gref_name(name) && steps.length() > 0;
        paths.emplace_back(name, start, std::move(steps), is_alt_contig);
        for (const PathSteps::Step& step : paths.back().steps.steps()) {
            Position& position = positions[graph.get_id(step.handle) - min_id];
            if (position.path == NO_PATH) {
                position.path = rank;
                position.is_reverse = graph.get_is_reverse(step.handle);
                position.offset = step.start;
            } else {
                // The gref should be node-disjoint. Keep the visit of the
                // path that comes first along the gref.
                repeats++;
            }
        }
    }

    // Find each path by the names vg paths gives a path with a subrange,
    // NAME[START] and NAME[START-END], and by NAME alone where it is unique.
    //
    // The bracketed names go in for every path, including one that starts at 0.
    // A GBWT keeps a subrange's start in the count field of the path name and
    // reads it back only when it is nonzero, so a path covering a whole contig
    // and a path whose subrange begins at 0 arrive here alike, and a tool that
    // read the second one writes NAME[0-END] for what it found there.
    std::unordered_map<std::string, size_t> name_counts;
    for (const Path& path : paths) {
        name_counts[path.name]++;
    }
    for (uint32_t rank = 0; rank < paths.size(); rank++) {
        const Path& path = paths[rank];
        if (name_counts[path.name] == 1) {
            path_ranks[path.name] = rank;
        }
        std::string start = std::to_string(path.shift);
        path_ranks[path.name + '[' + start + ']'] = rank;
        path_ranks[path.name + '[' + start + '-' + std::to_string(path.shift + path_length(rank)) + ']'] = rank;
    }
}

const GrefIndex::Position& GrefIndex::find(nid_t id) const {
    static const Position nowhere;
    if (id < min_id || size_t(id - min_id) >= positions.size()) {
        return nowhere;
    }
    return positions[id - min_id];
}

uint64_t GrefIndex::path_length(uint32_t path) const {
    return paths[path].steps.length();
}

uint32_t GrefIndex::find_path(const std::string& name) const {
    auto found = path_ranks.find(name);
    return found == path_ranks.end() ? NO_PATH : found->second;
}

WalkInterval GrefIndex::interval(uint32_t path, uint64_t start, uint64_t end) const {
    return paths[path].steps.interval(start, end);
}

char GrefIndex::base(uint32_t path, uint64_t coord) const {
    return paths[path].steps.base(graph, coord);
}

uint64_t GrefIndex::total_length() const {
    uint64_t total = 0;
    for (uint32_t path = 0; path < paths.size(); path++) {
        total += path_length(path);
    }
    return total;
}

handle_t GrefIndex::last_handle(uint32_t path, bool is_reverse) const {
    const std::vector<PathSteps::Step>& steps = paths[path].steps.steps();
    return is_reverse ? graph.flip(steps.front().handle) : steps.back().handle;
}

bool GrefIndex::on_reference(handle_t step) const {
    uint32_t path = find(graph.get_id(step)).path;
    return path != NO_PATH && !is_alt_contig(path);
}

std::optional<size_t> GrefIndex::step_past_contig_end(const std::vector<handle_t>& walk, size_t last_step,
                                                      uint32_t contig, bool is_reverse) const {
    handle_t end = last_handle(contig, is_reverse);
    for (size_t i = last_step + 1; i < walk.size() && find(graph.get_id(walk[i])).path != contig; i++) {
        if (graph.has_edge(end, walk[i])) {
            return i;
        }
        if (on_reference(walk[i])) {
            break;
        }
    }
    return std::nullopt;
}

std::optional<size_t> GrefIndex::step_before_contig_start(const std::vector<handle_t>& walk, size_t first_step,
                                                          uint32_t contig, bool is_reverse) const {
    // The contig's first node, as the walk reads the contig, is its last node
    // as the reverse walk reads it.
    handle_t start = graph.flip(last_handle(contig, !is_reverse));
    for (size_t i = first_step; i-- > 0 && find(graph.get_id(walk[i])).path != contig;) {
        if (graph.has_edge(walk[i], start)) {
            return i;
        }
        if (on_reference(walk[i])) {
            break;
        }
    }
    return std::nullopt;
}

std::vector<GrefIndex::Run> GrefIndex::runs(const WalkInterval& interval) const {
    std::vector<Run> result;
    size_t node_start = 0;
    for (size_t step = 0; step < interval.walk.size(); step++) {
        const handle_t& handle = interval.walk[step];
        size_t node_length = graph.get_length(handle);
        const Position& position = find(graph.get_id(handle));
        // Walk coordinates of the bases of the interval on this node.
        size_t from = std::max(node_start, interval.offset);
        if (size_t to = std::min(node_start + node_length, interval.offset + interval.length);
            position.path != NO_PATH && from < to) {
            bool is_reverse = (graph.get_is_reverse(handle) != position.is_reverse);
            uint64_t coord = is_reverse ? position.offset + node_length - 1 - (from - node_start)
                                        : position.offset + (from - node_start);
            from -= interval.offset;
            to -= interval.offset;
            if (!result.empty() && result.back().end == from && result.back().path == position.path &&
                result.back().is_reverse == is_reverse && result.back().coord_at(from) == coord) {
                result.back().end = to;
                result.back().last_step = step;
            } else {
                result.emplace_back(from, to, position.path, is_reverse, coord, step, step);
            }
        }
        node_start += node_length;
    }
    return result;
}

namespace {

/// A placement of part of an interval on one gref path.
struct Segment {
    uint32_t path;
    bool is_reverse;
    /// The lowest and highest path coordinates in the placement.
    uint64_t low;
    uint64_t high;
    /// Path coordinate the next base would have if there were no edit.
    int64_t next;
    /// The CIGAR operations, in the order of the interval's bases.
    std::vector<std::pair<size_t, char>> cigar;

    /// Add an operation to the CIGAR, merging it with the last one if they match.
    void add(size_t length, char op) {
        if (length == 0) {
            return;
        }
        if (!cigar.empty() && cigar.back().second == op) {
            cigar.back().first += length;
        } else {
            cigar.emplace_back(length, op);
        }
    }

    /// Widen the placement to hold a path coordinate.
    void cover(uint64_t coord) {
        low = std::min(low, coord);
        high = std::max(high, coord);
    }

    /// Return the part of the path that the segment lies on, and the strand,
    /// as PATH:START-END:STRAND. PATH has no subrange. START and END are
    /// 1-based, inclusive coordinates on the full path.
    std::string region(const GrefIndex& gref) const {
        uint64_t shift = gref.path_shift(path) + 1;
        return gref.path_name(path) + ':' + std::to_string(low + shift) + '-' +
               std::to_string(high + shift) + ':' + (is_reverse ? '-' : '+');
    }

    /// Return the placement as PATH:START-END:STRAND:CIGAR, with the CIGAR in
    /// path order.
    std::string text(const GrefIndex& gref) const {
        std::string result = region(gref) + ':';
        std::vector<std::pair<size_t, char>> path_order = cigar;
        if (is_reverse) {
            std::reverse(path_order.begin(), path_order.end());
        }
        for (const auto& [length, op] : path_order) {
            result += std::to_string(length) + op;
        }
        return result;
    }
};

/**
 * A builder that lays the runs of an interval on gref segments, in order
 * along the interval.
 *
 * A run on the path and strand of the last segment, and further along it,
 * continues the segment, and the bases between become edits. Any other run
 * starts a segment, and the bases between go as an insertion at the end of
 * the earlier segment. Where the interval leaves an alt contig before its end
 * and rejoins the graph past that end, the bases up to the rejoining step
 * become edits against the rest of the contig instead of an insertion. The
 * start of an alt contig works the same way.
 */
class SegmentBuilder {
public:
    /// Start laying an interval. Its runs come next, in order, and then finish().
    SegmentBuilder(const GrefIndex& gref, const GBWTGraph& graph, const WalkInterval& interval) :
        gref(gref), graph(graph), interval(interval), step_starts(interval.walk.size() + 1) {
        step_starts[0] = -int64_t(interval.offset);
        for (size_t i = 0; i < interval.walk.size(); i++) {
            step_starts[i + 1] = step_starts[i] + int64_t(graph.get_length(interval.walk[i]));
        }
    }

    /// Lay the next run of the interval.
    void add(const GrefIndex::Run& run) {
        if (std::optional<size_t> deleted = deleted_before(run)) {
            replace(segments.back(), position, run.begin, segments.back().next, *deleted);
        } else {
            start_segment(run);
        }
        Segment& segment = segments.back();
        segment.add(run.end - run.begin, '=');
        segment.cover(run.coord);
        segment.cover(run.last());
        segment.next = run.is_reverse ? int64_t(run.last()) - 1 : int64_t(run.last()) + 1;
        position = run.end;
        previous = &run;
    }

    /// Lay the bases after the last run, and give the placement its segments.
    void finish(GrefPlacement& placement) {
        if (segments.empty()) {
            placement.text = "*:" + std::to_string(interval.length) + "I";
            placement.regions = "*";
            return;
        }
        position = replace_tail(segments.back(), *previous, interval.length);
        segments.back().add(interval.length - position, 'I');
        placement.path = segments.front().path;
        placement.coord = segments.front().low;
        for (const Segment& segment : segments) {
            if (!placement.text.empty()) {
                placement.text += ',';
                placement.regions += ',';
            }
            placement.text += segment.text(gref);
            placement.regions += segment.region(gref);
        }
    }

private:
    /// Return the number of path bases that the run skips past the end of the
    /// last segment. Return nothing if the run cannot continue the segment,
    /// because it is on another path or strand, or behind the segment's end.
    std::optional<size_t> deleted_before(const GrefIndex::Run& run) const {
        if (segments.empty() || segments.back().path != run.path || segments.back().is_reverse != run.is_reverse) {
            return std::nullopt;
        }
        const Segment& segment = segments.back();
        int64_t deleted = run.is_reverse ? segment.next - int64_t(run.coord) : int64_t(run.coord) - segment.next;
        if (deleted < 0) {
            return std::nullopt;
        }
        return size_t(deleted);
    }

    /// Start a segment at the run, after ending the last segment.
    void start_segment(const GrefIndex::Run& run) {
        if (!segments.empty()) {
            position = replace_tail(segments.back(), *previous, run.begin);
        }
        std::optional<size_t> head = head_start(run, position);
        size_t joined = head.value_or(run.begin);
        // Bases between placements on different paths go with the earlier
        // one. Bases before the first placement start it.
        if (!segments.empty()) {
            segments.back().add(joined - position, 'I');
        }
        segments.push_back({ run.path, run.is_reverse, run.coord, run.coord, 0, {} });
        Segment& segment = segments.back();
        if (segments.size() == 1) {
            segment.add(joined - position, 'I');
        }
        if (head.has_value()) {
            uint64_t first_coord = run.is_reverse ? gref.path_length(run.path) - 1 : 0;
            uint64_t rest = run.is_reverse ? first_coord - run.coord : run.coord;
            replace(segment, joined, run.begin, first_coord, rest);
            segment.cover(first_coord);
        }
    }

    /**
     * Put the interval's bases [from, to) in place of the segment's path bases
     * that start at first_coord, going along the segment.
     *
     * When as many bases go in as come out, they align base for base. Only
     * these edits need the bases of the interval, so we spell them only then.
     */
    void replace(Segment& segment, size_t from, size_t to, int64_t first_coord, size_t replaced) {
        size_t inserted = to - from;
        if (inserted != replaced) {
            segment.add(replaced, 'D');
            segment.add(inserted, 'I');
            return;
        }
        if (sequence.empty()) {
            sequence = interval.sequence(graph);
        }
        for (size_t t = 0; t < inserted; t++) {
            int64_t coord = segment.is_reverse ? first_coord - int64_t(t) : first_coord + int64_t(t);
            char gref_base = gref.base(segment.path, coord);
            if (segment.is_reverse) {
                gref_base = gbwtgraph::complement(gref_base);
            }
            segment.add(1, std::toupper(sequence[from + t]) == std::toupper(gref_base) ? '=' : 'X');
        }
    }

    /**
     * Replace the rest of an alt contig after the segment's last run, if the
     * walk rejoins the graph past the contig's end.
     *
     * The run leaves its alt contig at the end of a node, short of the
     * contig's end. If the walk rejoins the graph past that end within the
     * first limit bases, and after some bases of the interval, those bases
     * replace the rest of the contig.
     *
     * @returns The base after the bases that the segment holds.
     */
    size_t replace_tail(Segment& segment, const GrefIndex::Run& run, size_t limit) {
        if (!gref.is_alt_contig(run.path) || step_starts[run.last_step + 1] != int64_t(run.end)) {
            return run.end;
        }
        uint64_t last_coord = run.is_reverse ? 0 : gref.path_length(run.path) - 1;
        uint64_t rest = run.is_reverse ? run.last() : last_coord - run.last();
        std::optional<size_t> rejoin;
        if (rest > 0) {
            rejoin = gref.step_past_contig_end(interval.walk, run.last_step, run.path, run.is_reverse);
        }
        if (!rejoin || step_starts[*rejoin] > int64_t(limit) || step_starts[*rejoin] == int64_t(run.end)) {
            return run.end;
        }
        size_t end = step_starts[*rejoin];
        replace(segment, run.end, end, segment.next, rest);
        segment.cover(last_coord);
        return end;
    }

    /**
     * Return the base of the interval where bases that replace the start of
     * the run's alt contig begin, or nothing if no bases replace it.
     *
     * The run joins its alt contig at the start of a node, past the contig's
     * start. If the walk comes past that start from a step that ends at or
     * after base from, and before the run, the bases from the end of that step
     * to the run replace the start of the contig.
     */
    std::optional<size_t> head_start(const GrefIndex::Run& run, size_t from) const {
        if (!gref.is_alt_contig(run.path) || step_starts[run.first_step] != int64_t(run.begin) ||
            run.coord == (run.is_reverse ? gref.path_length(run.path) - 1 : 0)) {
            return std::nullopt;
        }
        std::optional<size_t> join = gref.step_before_contig_start(interval.walk, run.first_step, run.path,
                                                                   run.is_reverse);
        if (!join || step_starts[*join + 1] < int64_t(from) || step_starts[*join + 1] == int64_t(run.begin)) {
            return std::nullopt;
        }
        return size_t(step_starts[*join + 1]);
    }

    const GrefIndex& gref;
    const GBWTGraph& graph;
    const WalkInterval& interval;
    /// Where each step of the walk starts, in bases of the interval, with one
    /// more entry for the end of the walk. Steps before the interval start at
    /// negative bases.
    std::vector<int64_t> step_starts;
    /// The bases of the interval, once an edit needs them.
    std::string sequence;
    std::vector<Segment> segments;
    /// The run laid last, or null before the first.
    const GrefIndex::Run* previous = nullptr;
    /// The base of the interval after the bases laid so far.
    size_t position = 0;
};

}

GrefPlacement GrefIndex::place(const WalkInterval& bases, std::optional<handle_t> before,
                               std::optional<handle_t> after) const {
    // Work on the interval of the same bases on a walk that the nodes on
    // either side extend.
    WalkInterval interval = bases;
    if (before) {
        interval.walk.insert(interval.walk.begin(), *before);
        interval.offset += graph.get_length(*before);
    }
    if (after) {
        interval.walk.push_back(*after);
    }

    GrefPlacement placement;
    std::vector<Run> runs = this->runs(interval);
    for (const Run& run : runs) {
        (run.is_reverse ? placement.reverse_bases : placement.forward_bases) += run.end - run.begin;
    }
    placement.along_one_path = (runs.size() == 1 && runs.front().begin == 0 && runs.front().end == interval.length);

    SegmentBuilder builder(*this, graph, interval);
    for (const Run& run : runs) {
        builder.add(run);
    }
    builder.finish(placement);
    return placement;
}

std::vector<std::pair<std::string, size_t>> unsupported_gref_paths(const gbwtgraph::GBZ& gbz,
                                                                   const std::string& name_prefix) {
    std::vector<std::pair<std::string, size_t>> result;
    for_each_path_start(gbz.index, [&](gbwt::size_type path_id, const std::string& name, uint64_t) {
        if (name.compare(0, name_prefix.size(), name_prefix) != 0) {
            return;
        }
        std::vector<handle_t> walk;
        size_t length = 0;
        for (gbwt::node_type node : gbz.index.extract(gbwt::Path::encode(path_id, false))) {
            walk.push_back(GBWTGraph::node_to_handle(node));
            length += gbz.graph.get_length(walk.back());
        }
        // The gref path is one occurrence of its own walk. A second one means some
        // other path contains it, unless the walk is its own reverse, which is too
        // unlikely in a real gref to be worth a slower check.
        if (!walk.empty() && gbz.graph.bd_find(walk).size() < 2) {
            result.emplace_back(name, length);
        }
    });
    return result;
}

}
