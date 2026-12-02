#ifndef VG_SURJECTOR_HPP_INCLUDED
#define VG_SURJECTOR_HPP_INCLUDED

/** \file
 *
 *  A class to hold surjection algorithms that do lossy realignment restricted to paths in the graph
 */

#include <set>
#include <map>
#include <atomic>
#include <sstream>
#include <algorithm>
#include <functional>
#include <limits>
#include <queue>
#include <optional>

#include "aligner.hpp"
#include "crash.hpp"
#include "handle.hpp"
#include "path.hpp"
#include <vg/vg.pb.h>
#include "multipath_alignment.hpp"
#include "annotation.hpp"
#include "algorithms/pad_band.hpp"


namespace vg {

using namespace std;
    
    /**
     * Widget to surject alignments down to linear paths in the graph.
     *
     * Assumes the alignments actually go with the graph; the caller is
     * repsonsible for ensuring that e.g. all nodes referenced by the
     * alignments actually exist.
     *
     * Each input graph alignment may be primary or secondary. Surjection
     * classifies target-path placements locally: overlapping alternatives
     * are secondary, while disjoint read pieces may be supplementary when
     * supplementary reporting is enabled.
     *
     * A supplementary group consists of one non-supplementary placement
     * and the supplementary pieces associated with that placement. SA tags
     * link these members to each other; locally classified secondary
     * alternatives are not members of the group.
     *
     * Outputs also inherit secondary status from their input. A supplementary
     * piece of a secondary input is therefore both secondary and supplementary.
     * This inherited status is separate from local alternative classification.
     */
    class Surjector : public AlignerClient {
    public:
        
        Surjector(const PathPositionHandleGraph* graph);
        
        /// Override alignment score setting to let DP use slightly adjusted scores.
        /// The provided scores will be adjusted to increase gap open cost
        /// slightly when doing DP, but output scores will be scored with the
        /// provided parameters.
        virtual void set_alignment_scores(const int8_t* score_matrix, int8_t gap_open, int8_t gap_extend, int8_t full_length_bonus);
        
        /// Extract the portions of an alignment that are on a chosen set of paths and try to
        /// align realign the portions thaet are off of the chosen paths to the intervening
        /// path segments to obtain an alignment that is fully restricted to the paths.
        ///
        /// Does not populate the alignment's refpos.
        ///
        /// Also returns the path name, position, and strand of the new alignment.
        ///
        /// Optionally either allow softclips so that the alignment has a nonnegative score on
        /// the path or require the full-length alignment, possibly creating a negative score.
        ///
        /// Also optionally leaves deletions against the reference path in the final alignment
        /// (useful for splicing).
        vector<Alignment> surject(const Alignment& source,
                                  const unordered_set<path_handle_t>& paths,
                                  vector<tuple<string, int64_t, bool>>& positions_out,
                                  bool allow_negative_scores = false,
                                  bool preserve_deletions = false) const;
                          
        /// Extract the portions of an alignment that are on a chosen set of
        /// paths and try to align realign the portions that are off of the
        /// chosen paths to the intervening path segments to obtain an
        /// alignment that is fully restricted to the paths.
        ///
        /// Replaces the alignment's refpos with the path name, position, and
        /// strand the alignment has been surjected to.
        ///
        /// Optionally either allow softclips so that the alignment has a
        /// nonnegative score on the path or require the full-length alignment,
        /// possibly creating a negative score.
        ///
        /// Also optionally leaves deletions against the reference path in the final
        /// alignment (useful for splicing).
        vector<Alignment> surject(const Alignment& source,
                                  const unordered_set<path_handle_t>& paths,
                                  bool allow_negative_scores = false,
                                  bool preserve_deletions = false) const;
        
        /// Jointly surject alternative graph placements of one unpaired read.
        ///
        /// For each input placement, find candidate alignments on the selected
        /// target paths. Each candidate contains one non-supplementary alignment
        /// and any supplementary pieces. Rank candidates by the non-supplementary
        /// alignment's score; supplementary scores do not contribute.
        ///
        /// Return the winning candidate first and mark other candidates secondary.
        /// Supplementary pieces inherit their candidate's secondary status.
        ///
        /// Haplotype quality compares candidates from the same input placement.
        /// Final mapping quality (global quality) compares all candidates and is
        /// capped by the input primary alignment's MAPQ when available.
        ///
        /// Paired and mapper-provided supplementary inputs are not supported.
        vector<Alignment> surject_diploid(const vector<Alignment>& placements,
                                         const unordered_set<path_handle_t>& paths,
                                         bool allow_negative_scores = false,
                                         bool preserve_deletions = false) const;

        /// Cap for computed diploid haplotype and global qualities
        int32_t max_diploid_mapping_quality = 60;

        /// Fixed fragment model, supplied after learning or directly by a caller.
        /// The standard deviation must be positive; parameters must be finite.
        struct DiploidFragmentModel {
            double mean = 0.0;
            double stddev = 1.0;
        };

        /// Pair compatibility and scoring configuration; no learning occurs here.
        struct DiploidPairingParameters {
            /// Maximum fragment length in bases; zero means unlimited.
            int64_t maximum_fragment_length = 0;

            /// Fragment length distribution used for scoring.
            /// If absent, pairs are scored using alignment scores alone.
            optional<DiploidFragmentModel> fragment_model;
        };

        /// A paired surjection result containing both mates' alignments and supplementary pieces.
        /// The alignments have their final flags, mapping qualities, and mate links.
        struct DiploidPairResult {
            /// Index of the original graph-placement pair in the input placements vector.
            size_t source_pair_index = 0;

            /// Mate 1: non-supplementary alignment first, followed by supplementary pieces.
            /// Contains one unmapped alignment if this mate has no placement.
            vector<Alignment> first;

            /// Mate 2
            vector<Alignment> second;

            /// Sum of the non-supplementary alignment scores, including the
            /// fragment length penalty when a model is supplied.
            double score = 0.0;

            /// Whether the pair passed the path, orientation, and distance checks.
            bool compatible = false;
        };

        /// Surject all graph placements of one read pair.
        /// Returns the winning pair first, followed by secondary alternatives.
        ///
        /// placements: the alternative graph placements of one fragment, each as
        /// (mate 1, mate 2) with reciprocal fragment links. Exactly one pair is
        /// primary; the rest are secondary on both mates. All placements of a mate
        /// must share its name, sequence, and qualities. Supplementary alignments
        /// are not allowed in the input.
        ///
        /// paths: the target paths to surject onto.
        ///
        /// parameters: the maximum fragment length and an optional fragment length
        /// model for scoring.
        ///
        /// Each mate is paired only with its partner from the same input placement.
        /// A pair is compatible if both mates land on the same target path, facing
        /// each other, within the maximum fragment length (mates may overlap).
        /// Each mate's MAPQ is capped by its original primary input MAPQ,
        /// unless that value is 255 (unavailable).
        ///
        /// If no pair is compatible, returns one improper pair with MAPQ 0, chosen
        /// by most mapped mates and then total alignment score. Empty input returns
        /// an empty vector.
        vector<DiploidPairResult> surject_diploid_paired(
            const vector<pair<Alignment, Alignment>>& placements,
            const unordered_set<path_handle_t>& paths,
            const DiploidPairingParameters& parameters,
            bool allow_negative_scores = false, bool preserve_deletions = false) const;

        /// Get a fragment length for learning from a surject_diploid_paired() result.
        ///
        /// Returns the outer reference span of the first (best) pair, or nullopt if
        /// that pair should not be used for learning: it is the incompatible fallback,
        /// either mate has supplementary pieces, or either mate's output or original
        /// input MAPQ is below min_diploid_fragment_mapping_quality. An unavailable
        /// original input MAPQ (255) is also rejected. Empty input returns nullopt.
        optional<int64_t> diploid_fragment_length(const vector<DiploidPairResult>& candidates) const;
        int32_t min_diploid_fragment_mapping_quality = 20;

        /// Same semantics as with alignments except that connections are always
        /// preserved as splices. The output consists of a multipath alignment with
        /// a single path, separated by splices (either from large deletions or from
        /// connections)
        vector<multipath_alignment_t> surject(const multipath_alignment_t& source,
                                              const unordered_set<path_handle_t>& paths,
                                              vector<tuple<string, int64_t, bool>>& positions_out,
                                              bool allow_negative_scores = false,
                                              bool preserve_deletions = false) const;
        
        /// Surject a whole collection of Alignment or multipath_alignment_t
        /// objects for an unpaired read.
        ///
        /// On return, alns contains the surjected versions of the alignments.
        ///
        /// For Alignment, populates refpos.
        /// 
        /// There can be more output surjections than there were input alignments.
        template<class AlnType>
        void surject_in_place(vector<AlnType>& alns,
                              const unordered_set<path_handle_t>& paths,
                              bool allow_negative_scores = false,
                              bool preserve_deletions = false) const;

        /// Surject a whole collection of Alignment or multipath_alignment_t
        /// objects for an unpaired read.
        ///
        /// On return, alns contains the surjected versions of the alignments,
        /// and positions_out contains their linear start positions.
        ///
        /// For Alignment, does not populate refpos.
        /// 
        /// There can be more output surjections than there were input alignments.
        template<class AlnType>
        void surject_in_place(vector<AlnType>& alns,
                              vector<tuple<string, int64_t, bool>>& positions_out,
                              const unordered_set<path_handle_t>& paths,
                              bool allow_negative_scores = false,
                              bool preserve_deletions = false) const;

        /// Surject paired-end reads and pull aside supplementary alignments.
        ///
        /// Assumes that corresponding entries in alns1 and alns2 are paired
        /// with each other.
        ///
        /// On return, alns1 and alns2 will be corresponding paired
        /// best surjections, and supplementary_alns1_out and supplementary_alns2_out will be
        /// supplementary alignments of each read annotated to attach them to the
        /// appropriate non-supplementary alignments.
        ///
        /// All out vectors must be empty when passed in. You may pass one
        /// vector for both supplementary_alns1_out and
        /// supplementary_alns2_out.
        ///
        /// For Alignment, populates refpos.
        ///
        ///
        /// In non-multimapped-surjection mode, each input read pair will
        /// produce one non-supplementary output surjection.
        ///
        /// In multimapped surjection mode, each input read pair can produce
        /// multiple non-supplementary output surjections, which will be in the
        /// same order as the input reads.
        template<class AlnType>
        void surject_paired_in_place(vector<AlnType>& alns1, vector<AlnType>& alns2,
                                     vector<AlnType>& supplementary_alns1_out,
                                     vector<AlnType>& supplementary_alns2_out,
                                     const unordered_set<path_handle_t>& paths,
                                     bool allow_negative_scores = false,
                                     bool preserve_deletions = false) const;

        /// Surject paired-end reads and pull aside supplementary alignments.
        ///
        /// Assumes that corresponding entries in alns1 and alns2 are paired
        /// with each other.
        ///
        /// On return, alns1 and alns2 will be corresponding paired
        /// best surjections, positions1_out and positions2_out will be their
        /// surjected linear positions, supplementary_alns1_out and
        /// supplementary_alns2_out will be supplementary alignments of each
        /// read annotated to attach them to the appropriate non-supplementary
        /// alignments, and supplementary_positions1_out and
        /// supplementary_positions2_out will be their positions.
        ///
        /// All out vectors must be empty when passed in. You may pass one
        /// vector for both supplementary_alns1_out and
        /// supplementary_alns2_out, and you may pass one vector for both
        /// supplementary_positions1_out and supplementary_positions2_out, but
        /// you probably want to use either a combined vector for both or
        /// separate vectors for both so you can find the position that goes
        /// with each alignment.
        ///
        /// For Alignment, does not populate refpos.
        ///
        /// In non-multimapped-surjection mode, each input read pair will
        /// produce one non-supplementary output surjection.
        ///
        /// In multimapped surjection mode, each input read pair can produce
        /// multiple non-supplementary output surjections, which will be in the
        /// same order as the input reads. 
        template<class AlnType>
        void surject_paired_in_place(vector<AlnType>& alns1, vector<AlnType>& alns2,
                                     vector<tuple<string, int64_t, bool>>& positions1_out,
                                     vector<tuple<string, int64_t, bool>>& positions2_out,
                                     vector<AlnType>& supplementary_alns1_out,
                                     vector<AlnType>& supplementary_alns2_out,
                                     vector<tuple<string, int64_t, bool>>& supplementary_positions1_out,
                                     vector<tuple<string, int64_t, bool>>& supplementary_positions2_out,
                                     const unordered_set<path_handle_t>& paths,
                                     bool allow_negative_scores = false,
                                     bool preserve_deletions = false) const;

        /// Populate refpos on Alignments from a separate collection of
        /// positions.
        void set_refpos(vector<Alignment>& alns, const vector<tuple<string, int64_t, bool>>& positions) const;
        
        /// a local type that represents a read interval matched to a portion
        /// of the alignment path
        using path_chunk_t = pair<pair<string::const_iterator, string::const_iterator>, path_t>;

        /// When doing DP alignments, we use slightly adjusted alignment
        /// scores, which need to live in their own Aligner
        std::unique_ptr<Aligner> dp_aligner;
        
        /// When doing DP alignments, we multiply scores by this factor before
        /// slightly increasing gap open. (Changes won't take effect until
        /// set_alignment_scores() is called.)
        int8_t dp_score_scale = 10;
        /// When doing DP alignment, we increase gap open score by this much.
        /// (Changes won't take effect until set_alignment_scores() is called.)
        int8_t dp_gap_open_extra_cost = 0;

        

        /// the minimum length deletion that the spliced algorithm will
        /// interpret as a splice event
        int64_t min_splice_length = 20;
        
        int64_t dominated_path_chunk_diff = 10;

        /// the minimum length apparent intron that we will try to repair
        int64_t min_splice_repair_length = 250;

        /// the maximum length of a tail that we will try to align
        size_t max_tail_length = 10000;

        // the maximum number of estimated band cells that we are willing to try to fill when connecting anchors
        uint64_t max_band_cells = 8000000000;
        
        /// We have a different default max_subgraph_bases_per_read_base to use for spliced alignment.
        static constexpr double SPLICED_DEFAULT_SUBGRAPH_LIMIT = 16 * 1024 * 1024 / 125.0;
        /// And an accessible default max_subgraph_bases_per_read_base for normal alignment.
        static constexpr double DEFAULT_SUBGRAPH_LIMIT = 100 * 1024 / 125.0;
        /// How big of a graph (in graph bases per read base) should we ever try to align against for realigning surjection?
        double max_subgraph_bases_per_read_base = DEFAULT_SUBGRAPH_LIMIT;
        /// Don't refuse to align  (graph size) * (read size) is at least this size (overrides max_subgraph_bases_per_read_base)
        int64_t min_absolute_align_size_to_refuse = 1024;
        
        /// in spliced surject, downsample if the base-wise average coverage by chunks is this high
        int64_t min_fold_coverage_for_downsample = 8;
        /// while downsampling, try to get down to this coverage on each base
        int64_t downsample_coverage = 16;
        
        int64_t min_shift_for_prune = 32 * 1024;
        int64_t shift_prune_diff = 16 * 1024;
        
        /// And have we complained about hitting it?
        mutable atomic_flag warned_about_subgraph_size = ATOMIC_FLAG_INIT;
        
        bool prune_suspicious_anchors = false;
        /// Remove anchors contained entirely within mapper-declared read tails.
        /// Tail coordinates are relative to the stored read sequence.
        bool prune_tail_region_anchors = false;
        int64_t max_tail_anchor_prune = 4;
        static constexpr int64_t DEFAULT_MAX_SLIDE = 6;
        /// Declare an anchor suspicious if it appears again at any offset up
        /// to this limit or the anchor length.
        int64_t max_slide = DEFAULT_MAX_SLIDE;
        double low_complexity_p_value = .0075;
        int64_t max_low_complexity_anchor_prune = 40;
        int64_t max_low_complexity_anchor_trim = 65;
        /// When examining anchors for low complexity, try and make them at
        /// least this long. To ensure orientation symmetry, we will make
        /// anchors with the oppsite parity (even if this is odd, or odd if
        /// this is even) 1bp longer.
        int64_t pad_suspicious_anchors_to_length = 12;

        /// Return alignments to overlapping paths as secondaries instead of just the best one
        bool multimap_to_all_paths = false;
        
        // A function for computing band padding
        std::function<size_t(const Alignment&, const HandleGraph&)> choose_band_padding;

        /// Attempt to left-align indels relative to the forward strand of the surjection path
        bool left_align = false;
        
        /// How many anchors (per path) will we use when surjecting using
        /// anchors?
        /// Excessive anchors will be pruned away.
        size_t max_anchors = std::numeric_limits<size_t>::max();
        
        /// Should we report supplementary alignments?
        bool report_supplementary = true;
        /// What fraction of a read length separation should we expect before separating into supplementaries?
        double read_length_prop_disjoint_gap = 1.0;
        /// The maximum gap size before we always separate into supplementary alignments
        size_t max_disjoint_gap = 10000;
        /// The minimum gap size we should never separate into supplementary alignments
        size_t min_disjoint_gap = 50;
        /// The max size overlap on the read between supplementaries before we designate them as non-colinear
        int64_t disjoint_interval_allowable_overlap = 4;
        
        bool annotate_with_all_path_scores = false;
        bool annotate_with_graph_alignment = false;

        /// Annotate reads whose alignments are lost during surjection with the nearest reference position
        bool annotate_off_reference_pos = false;
        /// How far we will traverse the graph in search of a reference position?  
        size_t off_reference_pos_search_limit = 20000;

        /// If a read's primary alignment is unmapped after surjection, tag its
        /// best surjected secondary alignment as rescued (the rescued_secondary
        /// annotation, written as YF:i:1 in SAM). Only alignments that are
        /// already present are considered; nothing is realigned.
        bool tag_secondary_with_unmapped_primary = false;

        /// Like tag_secondary_with_unmapped_primary, and also clear the
        /// secondary flag of the rescued alignment. Callers should not set both.
        bool promote_secondary_with_unmapped_primary = false;

        /// If true, the one-time "no rescuable secondary" warning notes that
        /// the input may not be collated by read name. Set this only for
        /// input that is read in name-grouped runs; alignment subcommands
        /// always hold a read's whole multimapping together.
        bool warn_about_input_collation = false;

        /// Have we already warned that a read's primary failed to surject and
        /// no surjected secondary was available to rescue?
        mutable atomic_flag warned_about_no_rescuable_secondary = ATOMIC_FLAG_INIT;

        /// Rescue a secondary alignment of one read, if
        /// tag_secondary_with_unmapped_primary or
        /// promote_secondary_with_unmapped_primary is set.
        ///
        /// surjected_group holds all surjected alignments of the read: the
        /// primary alignment, its secondaries and supplementary alignments,
        /// in any order. The primary is the first alignment that is neither
        /// secondary nor supplementary. If it is unmapped, the mapped,
        /// non-supplementary alignment with the highest score (then the
        /// highest mapping quality) is rescued. Alignments are never added,
        /// removed or reordered. Warns once if there is nothing to rescue.
        ///
        /// Returns true iff an alignment was rescued.
        /// AlnType is Alignment or multipath_alignment_t.
        template<class AlnType>
        bool rescue_secondary_if_primary_unmapped(vector<AlnType>& surjected_group) const;

        /// Paired-end counterpart of rescue_secondary_if_primary_unmapped().
        ///
        /// surjected1[k] and surjected2[k] are the two mates of the same
        /// alignment pair; supplementary alignments must have been set aside.
        /// The primary pair is the first one whose mates are not secondary. It
        /// is left alone unless both its mates are unmapped. Then, among the
        /// other pairs with at least one mapped mate, the pair with the highest
        /// summed score of its mapped mates is rescued, preferring (on ties)
        /// a pair with both mates mapped and then a higher summed mapping
        /// quality. Both mates of the chosen pair are rescued. Nothing is
        /// done if the two vectors differ in length.
        ///
        /// Returns true iff a pair was rescued.
        template<class AlnType>
        bool rescue_secondary_pair_if_primary_unmapped(vector<AlnType>& surjected1,
                                                       vector<AlnType>& surjected2) const;
        
        
    protected:

        /// One candidate target-path placement of a read, used during diploid selection.
        /// Unpaired and paired diploid selection rank these to choose primary and
        /// secondary output; until then, the alignments in pieces do not have
        /// their final flags or MAPQs.
        struct DiploidCandidate {
            /// Non-supplementary alignment first, followed by its supplementary pieces.
            vector<Alignment> pieces;

            /// Target-path name, offset, and orientation for each corresponding piece.
            vector<tuple<string, int64_t, bool>> positions;

            /// Serialized input graph path, used to break ties between placements.
            string source_path;

            /// Whether this is the preferred target placement for its input placement.
            bool preferred = false;

            /// Phred-scaled confidence in the preferred target rather than the
            /// other targets for the same input placement.
            int32_t haplotype_quality = 0;
        };
        vector<DiploidCandidate> diploid_candidates(const Alignment& source,
            const unordered_set<path_handle_t>& paths, bool allow_negative_scores,
            bool preserve_deletions) const;

        /// Return the outer reference span of a compatible inward-facing pair, else nullopt.
        /// Uses the same mapped reference bounds as SAM TLEN, excluding terminal gaps/clips.
        optional<int64_t> diploid_pair_span(const Alignment& first, const Alignment& second,
                                          int64_t maximum_fragment_length) const;

        /// Return the sum of the mate alignment scores, minus the fragment length
        /// penalty when a model is supplied. The caller must check compatibility first.
        double score_diploid_pair(const Alignment& first, const Alignment& second,
                                  int64_t fragment_length,
                                  const DiploidPairingParameters& parameters) const;

        /// Remove SA tags from the alignment's stored SAM tags.
        static void clear_diploid_sa(Alignment& alignment);

        /// Do the extra score setup for the DP-only Aligner.
        void set_dp_alignment_scores(const int8_t* score_matrix, int8_t gap_open, int8_t gap_extend, int8_t full_length_bonus);
        
        /// When candidate_groups is provided, keep all candidate placements on the
        /// target paths and store their indices in alns_out as groups.
        /// Each group starts with a non-supplementary alignment, followed by its
        /// supplementary pieces. Secondary alternative placements get separate groups.
        /// candidate_groups can only be used with Alignment input, not multipath input.
        void surject_internal(const Alignment* source_aln, const multipath_alignment_t* source_mp_aln,
                              vector<Alignment>* alns_out, vector<multipath_alignment_t>* mp_alns_out,
                              const unordered_set<path_handle_t>& paths,
                              vector<tuple<string, int64_t, bool>>& positions_out,
                              bool allow_negative_scores, bool preserve_deletions,
                              vector<vector<size_t>>* candidate_groups = nullptr) const;
        
        vector<pair<Alignment, pair<step_handle_t, step_handle_t>>>
        realigning_surject(const PathPositionHandleGraph* graph, const Alignment& source,
                           const path_handle_t& path_handle, bool rev_strand,
                           const vector<path_chunk_t>& path_chunks,
                           const vector<pair<step_handle_t, step_handle_t>>& ref_chunks,
                           bool allow_negative_scores,
                           bool preserve_N_alignments = false,
                           bool sinks_are_anchors = false,
                           bool sources_are_anchors = false,
                           vector<vector<pair<step_handle_t, step_handle_t>>>* all_path_ranges_out = nullptr,
                           size_t override_read_length = 0) const;
        
        vector<pair<multipath_alignment_t, pair<step_handle_t, step_handle_t>>>
        spliced_surject(const PathPositionHandleGraph* path_position_graph,
                        const string& src_sequence, const string& src_quality,
                        const int32_t src_mapping_quality,
                        const path_handle_t& path_handle, bool rev_strand,
                        vector<path_chunk_t>& path_chunks,
                        vector<pair<step_handle_t, step_handle_t>>& ref_chunks,
                        vector<tuple<size_t, size_t, int32_t>>& connections,
                        bool allow_negative_scores, bool deletions_as_splices) const;
        
        ///////////////////////
        // Support methods for the realigning surject algorithm
        ///////////////////////
        
        /// get the chunks of the alignment path that follow the given reference paths
        unordered_map<pair<path_handle_t, bool>, pair<vector<path_chunk_t>, vector<pair<step_handle_t, step_handle_t>>>>
        extract_overlapping_paths(const PathPositionHandleGraph* graph, const Alignment& source,
                                  const unordered_set<path_handle_t>& surjection_paths) const;
        
        /// same semantics except for a multipath alignment
        unordered_map<pair<path_handle_t, bool>, pair<vector<path_chunk_t>, vector<pair<step_handle_t, step_handle_t>>>>
        extract_overlapping_paths(const PathPositionHandleGraph* graph,
                                  const multipath_alignment_t& source,
                                  const unordered_set<path_handle_t>& surjection_paths,
                                  unordered_map<pair<path_handle_t, bool>, vector<tuple<size_t, size_t, int32_t>>>& connections_out) const;
        
        /// remove any path chunks and corresponding ref chunks that are identical to a longer
        /// path chunk over the region where they overlap
        void filter_redundant_path_chunks(bool path_rev, vector<path_chunk_t>& path_chunks,
                                          vector<pair<step_handle_t, step_handle_t>>& ref_chunks,
                                          vector<tuple<size_t, size_t, int32_t>>& connections) const;
        
        /// Return true if the anchor sequence occurs again at a start position
        /// within max_slide bases in the read or on its target path.
        ///
        /// Search radius is min(max_slide, 2 * anchor span), measured in
        /// read bases (query sequence) for the read search and reference
        /// bases (target-path sequence) for the path search.
        bool anchor_has_nearby_repeat(
            const string& sequence, const path_chunk_t& chunk,
            const pair<step_handle_t, step_handle_t>& step_range) const;

        void prune_and_trim_anchors(const string& sequence, vector<path_chunk_t>& path_chunks,
                                    vector<pair<step_handle_t, step_handle_t>>& step_ranges,
                                    size_t left_tail_length = 0, size_t right_tail_length = 0) const;
        
        /// Compute the widest end-inclusive interval of path positions that
        /// the realigned sequence could align to, or an interval where start >
        /// end if there are no path chunks.
        pair<size_t, size_t>
        compute_path_interval(const PathPositionHandleGraph* graph, const Alignment& source, path_handle_t path_handle,
                              bool rev_strand, const vector<path_chunk_t>& path_chunks,
                              const vector<pair<step_handle_t, step_handle_t>>& ref_chunks,
                              bool no_left_expansion, bool no_right_expansion) const;
        
        /// Compute a set of end-inclusive intervals of path positions that the
        /// realign sequence could align to, and associate with each one a vector
        /// indexes into path_chunks to indicate which path chunks it contains.
        vector<tuple<size_t, size_t, vector<size_t>>>
        compute_disjoint_path_intervals(const PathPositionHandleGraph* graph, const Alignment& source, path_handle_t path_handle,
                                        bool rev_strand, const vector<path_chunk_t>& path_chunks,
                                        const vector<pair<step_handle_t, step_handle_t>>& ref_chunks,
                                        bool no_left_expansion, bool no_right_expansion, size_t max_gap) const;
        
        /// use the graph position bounds and the path range bounds to assign a path position to a surjected read
        void set_path_position(const PathPositionHandleGraph* graph, const pos_t& init_surj_pos,
                               const pos_t& final_surj_pos,
                               const step_handle_t& range_begin, const step_handle_t& range_end,
                               bool rev_strand, string& path_name_out, int64_t& path_pos_out, bool& path_rev_out) const;
        
        /// get the nearest reference position for a mapped read that does not overlap a reference path
        ///
        /// the final two fields in return value indicate 1) the distance traversed to reach the NR position from
        /// the end of the alignment that would be further in the direction of low coordinates of the oriented
        /// path, and 2) true if the traversal direction was in the direction of low coordinates, else false
        tuple<string, int64_t, bool, size_t, bool> nearest_ref_pos(const Alignment& source, const PathPositionHandleGraph* graph,
                                                                   const unordered_set<path_handle_t>& paths) const;
        tuple<string, int64_t, bool, size_t, bool> nearest_ref_pos(const multipath_alignment_t& source, const PathPositionHandleGraph* graph,
                                                                   const unordered_set<path_handle_t>& paths) const;

        template<class AlnType>
        string path_score_annotations(const unordered_map<pair<path_handle_t, bool>, vector<pair<AlnType, pair<step_handle_t, step_handle_t>>>>& surjections) const;
        
        // helpers to choose one alignment as primary and classify the alternatives
        /// Select the highest-scoring surjection as the local primary.
        ///
        /// Non-primary surjections that overlap the primary's query interval by more
        /// than disjoint_interval_allowable_overlap are retained as secondary.
        /// Disjoint surjections are retained as supplementary when
        /// report_supplementary is enabled and are otherwise omitted.
        ///
        /// Classifies candidates relative to one input placement, without
        /// accounting for whether that input was itself secondary.
        /// Places the selected primary first and preserves the relative
        /// order of the remaining retained candidates.
        template<class AlnType>
        void choose_primary_internal(vector<pair<AlnType, pair<step_handle_t, step_handle_t>>>& surjections,
                                     const function<void(AlnType&)>& annotate_supplementary,
                                     const function<void(AlnType&)>& annotate_secondary) const;
        void choose_primary(vector<pair<Alignment, pair<step_handle_t, step_handle_t>>>& surjections) const {
            function<void(Alignment&)> annotate_supplementary = [](Alignment& aln) { set_annotation<bool>(aln, "supplementary", true); };
            function<void(Alignment&)> annotate_secondary = [](Alignment& aln) { aln.set_is_secondary(true); };
            choose_primary_internal(surjections, annotate_supplementary, annotate_secondary);
        }
        void choose_primary(vector<pair<multipath_alignment_t, pair<step_handle_t, step_handle_t>>>& surjections) const {
            function<void(multipath_alignment_t&)> annotate_supplementary = [](multipath_alignment_t& mp_aln) { mp_aln.set_annotation("supplementary", true); };
            function<void(multipath_alignment_t&)> annotate_secondary = [](multipath_alignment_t& mp_aln) { mp_aln.set_annotation("secondary", true); };
            choose_primary_internal(surjections, annotate_supplementary, annotate_secondary);
        }
        
        vector<tuple<Alignment, size_t, size_t>> generate_hard_clipped_alignments(const Alignment& source) const;

        void restore_hard_clips(vector<Alignment>& clipped_surjected, const Alignment& source, size_t subseq_begin, size_t subseq_end) const;
        
        // helpers to add the SA tag
        template<class AlnType>
        void add_SA_tag_internal(vector<AlnType>& surjected, const vector<tuple<string, int64_t, bool>>& positions,
                                 const PathPositionHandleGraph& graph, bool spliced, const function<void(AlnType&,const string&)>& update_sa) const;
        static string update_tag_string_for_SA(const string& tags, const string& sa_val);
        void add_SA_tag(vector<Alignment>& surjected, const vector<tuple<string, int64_t, bool>>& positions,
                        const PathPositionHandleGraph& graph, bool spliced) const {
            function<void(Alignment&,const string&)> update_sa = [](Alignment& aln,const string& val) {
                string annotation;
                if (has_annotation(aln, "tags")) {
                    annotation = std::move(get_annotation<string>(aln, "tags"));
                }
                annotation = update_tag_string_for_SA(annotation, val);
                set_annotation(aln, "tags", annotation);
            };
            add_SA_tag_internal(surjected, positions, graph, spliced, update_sa);
        }
        void add_SA_tag(vector<multipath_alignment_t>& surjected, const vector<tuple<string, int64_t, bool>>& positions,
                        const PathPositionHandleGraph& graph, bool spliced) const {
            function<void(multipath_alignment_t&,const string&)> update_sa = [](multipath_alignment_t& mp_aln,const string& val) {
                string annotation;
                if (mp_aln.has_annotation("tags")) {
                    annotation = *((const string*) mp_aln.get_annotation("tags").second);
                }
                annotation = update_tag_string_for_SA(annotation, val);
                mp_aln.set_annotation("tags", annotation);
            };
            add_SA_tag_internal(surjected, positions, graph, spliced, update_sa);
        }
        
        // calculate the total length of overlaps between alignments, measured in terms of read sequence
        template<class AlnType>
        int64_t total_overlap(const vector<pair<AlnType, pair<step_handle_t, step_handle_t>>>& surjections) const;
        
        // choose a primary strand, and if it is possible to cover the read with disjoint alignments, follow it with supplementary strands
        template<class AlnType>
        vector<pair<path_handle_t, bool>> 
        supplementary_cover(const unordered_map<pair<path_handle_t, bool>, vector<pair<AlnType, pair<step_handle_t, step_handle_t>>>>& surjections) const;
        
        /// Select the path and orientation with the best combined score from its
        /// local primary alignment and supplementary pieces.
        /// If among_strands is provided, consider only the path/orientation pairs it contains.
        /// Secondary alternatives contribute to neither the score nor the overlap penalty.
        template<class AlnType>
        pair<path_handle_t, bool> choose_primary_strand(const unordered_map<pair<path_handle_t, bool>, vector<pair<AlnType, pair<step_handle_t, step_handle_t>>>>& surjections,
                                                        const unordered_set<pair<path_handle_t, bool>>* among_strands = nullptr) const;

        ///////////////////////
        // Support methods for the spliced surject algorithm
        ///////////////////////
        
        /// reverses an adjacency list
        vector<vector<size_t>> reverse_adjacencies(const vector<vector<size_t>>& adj) const;
        
        /// returns a vector assignming each node to a connectd component, requires both the forward and reverse adjacency
        /// lists. optionally also returns the total number of components
        vector<size_t> connected_components(const vector<vector<size_t>>& adj,
                                            const vector<vector<size_t>>& rev_adj,
                                            size_t* num_comps_out) const;
        
        /// returns the transitive reduction of a topologically sorted DAG's adjacency list
        vector<vector<size_t>> transitive_reduction(const vector<vector<size_t>>& adj) const;
        
        /// eliminate any path chunks that have the exact same colinearities as another but are much shorter
        vector<vector<size_t>> remove_dominated_chunks(const string& src_sequence,
                                                       const vector<vector<size_t>>& adj,
                                                       vector<path_chunk_t>& path_chunks,
                                                       vector<pair<step_handle_t, step_handle_t>>& ref_chunks,
                                                       vector<tuple<size_t, size_t, int32_t>>& connections) const;
        
        /// if any anchors overlap each other, cut the second at the implied overlap position
        void cut_anchors(bool rev_strand, vector<path_chunk_t>& path_chunks,
                         vector<pair<step_handle_t, step_handle_t>>& ref_chunks,
                         vector<tuple<size_t, size_t, int32_t>>& connections) const;
        
        /// if there are too many chunks, downsample to a given level
        void downsample_chunks(const string& src_sequence,
                               vector<path_chunk_t>& path_chunks,
                               vector<pair<step_handle_t, step_handle_t>>& ref_chunks,
                               vector<tuple<size_t, size_t, int32_t>>& connections) const;
        
        /// returns all sets of chunks such that 1) all of chunks on the left set abut all of the chunks on the right
        /// set on the read, 2) all source-to-sink paths in the connected component go through an edge between
        /// the left and right sides, 3) all of the chunks that do not have a connection between them are fully
        /// connected (i.e. form a biclique)
        vector<pair<vector<size_t>, vector<size_t>>> find_constriction_bicliques(const vector<vector<size_t>>& adj,
                                                                                 const string& src_sequence,
                                                                                 const string& src_quality,
                                                                                 vector<path_chunk_t>& path_chunks,
                                                                                 vector<pair<step_handle_t, step_handle_t>>& ref_chunks,
                                                                                 const vector<tuple<size_t, size_t, int32_t>>& connections) const;
        
        void prune_unconnectable(vector<vector<size_t>>& adj,
                                 vector<vector<tuple<size_t, int32_t, bool>>>& splice_adj,
                                 vector<size_t>& component,
                                 vector<vector<size_t>>& comp_groups,
                                 vector<path_chunk_t>& path_chunks,
                                 vector<pair<step_handle_t, step_handle_t>>& ref_chunks) const;

        /// make a sentinel meant to indicate an unmapped read
        static Alignment make_null_alignment(const Alignment& source);
        
        static multipath_alignment_t make_null_mp_alignment(const string& src_sequence,
                                                            const string& src_quality);
        
        pair<string, size_t> nearest_ref_pos(const Alignment& source, const PathPositionHandleGraph* graph) const;

        void annotate_graph_cigar(vector<Alignment>& surjections, const Alignment& source, 
                                  const vector<tuple<string, int64_t, bool>>& positions) const;
        
        void annotate_graph_cigar(vector<multipath_alignment_t>& surjections, const multipath_alignment_t& source, 
                                  const vector<tuple<string, int64_t, bool>>& positions) const;
        
        template<class AlnType>
        static int32_t get_score(const AlnType& aln);

        template<class AlnType>
        static size_t count_mismatches(const AlnType& surjected);

        template<class AlnType>
        vector<pair<int, char>> get_cigar(const AlnType& surjected, const tuple<string, int64_t, bool>& position, const PathPositionHandleGraph& graph, bool spliced) const;
        
        /**
         * Mark a read alignment as primary or secondary.
         */
        template<class AlnType>
        static void set_is_secondary(AlnType& aln, bool value);
        
        /**
         * Check whether a read alignment is primary or secondary.
         */
        template<class AlnType>
        static bool get_is_secondary(const AlnType& aln);
        
        /// Check whether a surjected alignment is placed on a path.
        template<class AlnType>
        static bool get_is_mapped(const AlnType& aln);
        
        /// Set an annotation on a read alignment, which can be an Alignment
        /// or a multipath_alignment_t.
        template<class AnnotationType, class AlnType>
        static void set_annotation(AlnType& aln, const string& name, const AnnotationType& value);
        
        /// Get the name of the read, or "" if the type doesn't carry one.
        template<class AlnType>
        static string get_read_name(const AlnType& aln);
        
        /// the graph we're surjecting onto
        const PathPositionHandleGraph* graph = nullptr;
    };

    template<class AnnotationType, class AlnType>
    void Surjector::set_annotation(AlnType& aln, const string& name, const AnnotationType& value) {
        // Qualified, so we get the free overloads and not this member.
        vg::set_annotation(aln, name, value);
    }

    template<class AlnType>
    void Surjector::surject_in_place(vector<AlnType>& alns,
                                     const unordered_set<path_handle_t>& paths,
                                     bool allow_negative_scores,
                                     bool preserve_deletions) const {
        for (size_t i = 0, n = alns.size(); i < n; ++i) {
            // Surject each alignment and annotate with surjected path position
            auto& aln = alns[i];
            auto surjected = surject(aln, paths, allow_negative_scores, preserve_deletions);
            aln = std::move(surjected.front());
            for (size_t j = 1; j < surjected.size(); ++j) {
                alns.emplace_back(std::move(surjected[j]));
            }
        }
    }

    template<class AlnType>
    void Surjector::surject_in_place(vector<AlnType>& alns,
                                     vector<tuple<string, int64_t, bool>>& positions_out,
                                     const unordered_set<path_handle_t>& paths,
                                     bool allow_negative_scores,
                                     bool preserve_deletions) const {
        positions_out.resize(alns.size());
        for (size_t i = 0, n = alns.size(); i < n; ++i) {
            // Surject each alignment and annotate with surjected path position
            auto& aln = alns[i];
            vector<tuple<string, int64_t, bool>> positions;
            auto surjected = surject(aln, paths, positions, allow_negative_scores, preserve_deletions);
            crash_unless(surjected.size() == positions.size());
            aln = std::move(surjected.front());
            positions_out[i] = std::move(positions.front());
            for (size_t j = 1; j < surjected.size(); ++j) {
                alns.emplace_back(std::move(surjected[j]));
                positions_out.emplace_back(std::move(positions[j]));
            }
        }
    }

    template<class AlnType>
    void Surjector::surject_paired_in_place(vector<AlnType>& alns1, vector<AlnType>& alns2,
                                            vector<AlnType>& supplementary_alns1_out,
                                            vector<AlnType>& supplementary_alns2_out,
                                            const unordered_set<path_handle_t>& paths,
                                            bool allow_negative_scores,
                                            bool preserve_deletions) const {

        vector<tuple<string, int64_t, bool>> positions1, positions2, supplementary_positions1, supplementary_positions2_storage;
        vector<tuple<string, int64_t, bool>>& supplementary_positions2 = (&supplementary_alns1_out == &supplementary_alns2_out) ? supplementary_positions1 : supplementary_positions2_storage;

        surject_paired_in_place(alns1, alns2,
                                positions1,
                                positions2,
                                supplementary_alns1_out,
                                supplementary_alns2_out,
                                supplementary_positions1,
                                supplementary_positions2,
                                paths,
                                allow_negative_scores,
                                preserve_deletions);

        static_assert(std::is_same<AlnType, Alignment>::value ||
                      std::is_same<AlnType, multipath_alignment_t>::value);

        if constexpr (std::is_same<AlnType, Alignment>::value) {
            // We promised to populate refpos for Alignment.
            // TODO: Why exist for multipath_alignment_t at all?
            set_refpos(alns1, positions1);
            set_refpos(alns2, positions2);
            set_refpos(supplementary_alns1_out, supplementary_positions1);
            if (&supplementary_alns1_out != &supplementary_alns2_out) {
                set_refpos(supplementary_alns2_out, supplementary_positions2);
            }
        }
    }
   
    template<class AlnType>
    void Surjector::surject_paired_in_place(vector<AlnType>& alns1, vector<AlnType>& alns2,
                                            vector<tuple<string, int64_t, bool>>& positions1_out,
                                            vector<tuple<string, int64_t, bool>>& positions2_out,
                                            vector<AlnType>& supplementary_alns1_out,
                                            vector<AlnType>& supplementary_alns2_out,
                                            vector<tuple<string, int64_t, bool>>& supplementary_positions1_out,
                                            vector<tuple<string, int64_t, bool>>& supplementary_positions2_out,
                                            const unordered_set<path_handle_t>& paths,
                                            bool allow_negative_scores,
                                            bool preserve_deletions) const {
        
        // TODO: This all needs to be replaced when Sagorika's real surject alternatives logic is merged!!!

        crash_unless(alns1.size() == alns2.size());
        positions1_out.resize(alns1.size());
        positions2_out.resize(alns2.size());

        // This holds the number of input pairs
        size_t aln_num = alns1.size();

        // If we generate any new pairs, we will need to resort later to put
        // them with the original alignments they came from. This holds, for
        // each additional pair, the index of the original pair it came from.
        std::vector<size_t> source_index;
        
        for (size_t aln_i = 0; aln_i < aln_num; ++aln_i) {
            // If the reads are paired, they need to be the same kind of primary or secondary-ness.
            if (get_is_secondary(alns1[aln_i]) != get_is_secondary(alns2[aln_i])) {
                throw std::runtime_error("Trying to surject paired reads that aren't both consistently primary or secondary");
            }

            // Surject the reads and get the positions 
            vector<tuple<string, int64_t, bool>> positions1, positions2;
            auto surjected1 = surject(alns1[aln_i], paths, positions1, allow_negative_scores, preserve_deletions);
            auto surjected2 = surject(alns2[aln_i], paths, positions2, allow_negative_scores, preserve_deletions);

            // Each surjection needs a position entry.
            // TODO:Go loog if this is guaranteed and if so drop the runtime checks.
            crash_unless(positions1.size() == surjected1.size());
            crash_unless(positions2.size() == surjected2.size());

            crash_unless(!surjected1.empty());
            crash_unless(!surjected2.empty());
            // TODO: We're assuming surject() is responsible for making
            // unmapped alignments when a read dosn't surject. Those we assume
            // might not have a position assigned, which we assume we can detect
            // by checking for an empty path name.
            if (surjected1.size() > 1 || surjected2.size() > 1) {

                // We have multiple surjections on at least one side.
                // 
                // We might have several pairs of placements, or we might have
                // supplementary alignments that go with non-supplementary
                // placements, or both.
                //
                // We want to pair up non-supplementary placements on
                // consistent paths and strands, but we need to keep reads
                // paired when they are improperly paired and not on consistent
                // paths and strands.
                
                // Build maps, for each read, from path and strand to the last
                // surjection on that path and strand.
                //
                // TODO: Why will surject() put what it would get as the only
                // option for single-path surject last for multipath surject?
                //
                // These are keyed by read 1 actual orientation; we flip the
                // orientation on the read 2 annotated position.
                unordered_map<pair<string, bool>, size_t> strand_primary_idx1, strand_primary_idx2;
                // We also track the score
                unordered_map<pair<string, bool>, int32_t> strand_primary_score1, strand_primary_score2;
                for (size_t i = 0; i < surjected1.size(); ++i) {
                    if (!is_supplementary(surjected1[i]) && !get<0>(positions1[i]).empty()) {
                        const auto& pos = positions1[i];
                        auto new_score = get_score(surjected1[i]);
                        auto key = make_pair(get<0>(pos), get<2>(pos));
                        auto found = strand_primary_idx1.find(key);
                        if (found == strand_primary_idx1.end()) {
                            // This is the first non-supplementary thing on
                            // this path and strand.
                            strand_primary_idx1.emplace_hint(found, key, i);
                            strand_primary_score1.emplace(key, new_score);
                        } else {
                            // We need to pick the winner based on score,
                            // breaking ties by later wins.
                            auto& old_score = strand_primary_score1[key];
                            if (old_score <= new_score) {
                                // Replace it
                                found->second = i;
                                old_score = new_score;
                            }
                        }
                    }
                }
                for (size_t i = 0; i < surjected2.size(); ++i) {
                    if (!is_supplementary(surjected2[i]) && !get<0>(positions2[i]).empty()) {
                        const auto& pos = positions2[i];
                        auto new_score = get_score(surjected2[i]);
                        // We need to key by the opposite strand for read 2
                        auto key = make_pair(get<0>(pos), !get<2>(pos));
                        auto found = strand_primary_idx2.find(key);
                        if (found == strand_primary_idx2.end()) {
                            // This is the first non-supplementary thing on
                            // this path and strand.
                            strand_primary_idx2.emplace_hint(found, key, i);
                            strand_primary_score2.emplace(key, new_score);
                        } else {
                            // We need to pick the winner based on score,
                            // breaking ties by later wins.
                            auto& old_score = strand_primary_score2[key];
                            if (old_score <= new_score) {
                                // Replace it
                                found->second = i;
                                old_score = new_score;
                            }
                        }
                    }
                }

                // Pick a winning pair
                int primary_idx1 = -1;
                int primary_idx2 = -1;
                std::pair<string, bool> primary_path_strand;
                int primary_score = std::numeric_limits<int>::min();
                // And track secondary pairs.
                //
                // TODO: We only consider secondary surjections on other
                // path-and-strands, not on the same one. We probably can't
                // handle that until we really implement
                // secondaries/supplementary-sets at surjection properly.
                std::vector<std::pair<size_t, size_t>> secondary_pairs;

                for (auto& kv : strand_primary_idx1) {
                    auto found = strand_primary_idx2.find(kv.first);
                    if (found != strand_primary_idx2.end()) {
                        // This is a possible pair of path-and-strand-consistent, non-supplementary surjections
                        int pair_score = strand_primary_score1[kv.first] + strand_primary_score2[kv.first];
                        if (primary_idx1 == -1 || pair_score > primary_score || pair_score == primary_score && kv.second > primary_idx1) {
                            // This pair is deterministically better: better
                            // score or same score and read1 is later.
                            

                            if (primary_idx1 != -1) {
                                // Save the pair it is replacing
                                secondary_pairs.emplace_back(primary_idx1, primary_idx2);
                            }
                            
                            // Become the new best pair
                            primary_idx1 = kv.second;
                            primary_idx2 = found->second;
                            primary_path_strand = kv.first;
                            primary_score = pair_score;
                        } else {
                            // Become a secondary pair.
                            secondary_pairs.emplace_back(kv.second, found->second);
                        }
                    }
                }

                if (primary_idx1 == -1) {
                    // We didn't find a consistent pair to win, so pick an inconsistent best pair.
                    for (size_t i = 0; i < surjected1.size(); ++i) {
                        if (!is_supplementary(surjected1[i])) {
                            primary_idx1 = i;
                            break;
                        }
                    }
                    for (size_t i = 0; i < surjected2.size(); ++i) {
                        if (!is_supplementary(surjected2[i])) {
                            primary_idx2 = i;
                            break;
                        }
                    }
                }

                // Surjection shouldn't give us 100% supplementary alignments.
                // Otherwise we'd need to generate unmapped alignments
                // ourselves in the main slots and that would be weird.
                crash_unless(primary_idx1 != -1);
                crash_unless(primary_idx2 != -1);

                // annotate supplementaries with primary mate info
                for (size_t i = 0; i < surjected1.size(); ++i) {
                    if (is_supplementary(surjected1[i])) {
                        // We have a supplementary alignment. Try and find a mate it should attach to.
                        // All supplementary alignments must have a position assigned.
                        crash_unless(!get<0>(positions1[i]).empty());
                        const auto& pos = positions1[i];
                        auto it = strand_primary_idx2.find(make_pair(get<0>(pos), get<2>(pos)));
                        // There is always a non-supplementary alignment available.
                        // Prefer the one consistent with this path strand, if any.
                        size_t mate_index = it != strand_primary_idx2.end() ? it->second : primary_idx2;
                        const auto& mate = surjected2[mate_index];
                        const auto& mate_pos = positions2[mate_index];
                        string annotation;
                        if (!get<0>(mate_pos).empty()) {
                            // The mate is mapped somewhere
                            annotation = std::move(mate_info(get<0>(mate_pos), get<1>(mate_pos), get<2>(mate_pos), false));
                        }
                        else {
                            // We don't have access to a mapped mate, but we can still record the read 1/2 identity
                            annotation = std::move(mate_info("", -1, false, false));
                        }
                        set_annotation(surjected1[i], "mate_info", annotation);

                        supplementary_alns1_out.emplace_back(std::move(surjected1[i]));
                        supplementary_positions1_out.emplace_back(std::move(positions1[i]));
                    }
                }
                for (size_t i = 0; i < surjected2.size(); ++i) {
                    if (is_supplementary(surjected2[i])) {
                        // We have a supplementary alignment. Try and find a mate it should attach to.
                        // All supplementary alignments must have a position assigned.
                        crash_unless(!get<0>(positions2[i]).empty());
                        const auto& pos = positions2[i];
                        // We need to invert the orientation because we're lookign up from read 2.
                        auto it = strand_primary_idx1.find(make_pair(get<0>(pos), !get<2>(pos)));
                        // There is always a non-supplementary alignment available.
                        // Prefer the one consistent with this path strand, if any.
                        size_t mate_index = it != strand_primary_idx1.end() ? it->second : primary_idx1;
                        const auto& mate = surjected1[mate_index];
                        const auto& mate_pos = positions1[mate_index];
                        string annotation;
                        if (!get<0>(mate_pos).empty()) {
                            // The mate is mapped somewhere
                            annotation = std::move(mate_info(get<0>(mate_pos), get<1>(mate_pos), get<2>(mate_pos), true));
                        }
                        else {
                            // We don't have access to a mapped mate, but we can still record the read 1/2 identity
                            annotation = std::move(mate_info("", -1, false, true));
                        }
                        set_annotation(surjected2[i], "mate_info", annotation);

                        supplementary_alns2_out.emplace_back(std::move(surjected2[i]));
                        supplementary_positions2_out.emplace_back(std::move(positions2[i]));
                    }
                }

                // Promote primary pair to primary if input pair was primary
                set_is_secondary(surjected1[primary_idx1], get_is_secondary(alns1[aln_i]));
                set_is_secondary(surjected2[primary_idx2], get_is_secondary(alns2[aln_i]));

                // Install the winning pair.
                alns1[aln_i] = std::move(surjected1[primary_idx1]);
                positions1_out[aln_i] = std::move(positions1[primary_idx1]);
                alns2[aln_i] = std::move(surjected2[primary_idx2]);
                positions2_out[aln_i] = std::move(positions2[primary_idx2]);
                
                for (auto& indexes : secondary_pairs) {
                    // Ship out all the secondary pairs.
                    alns1.emplace_back(std::move(surjected1[indexes.first]));
                    set_is_secondary(alns1.back(), true);
                    positions1_out.emplace_back(std::move(positions1[indexes.first]));
                    alns2.emplace_back(std::move(surjected2[indexes.second]));
                    set_is_secondary(alns2.back(), true);
                    positions2_out.emplace_back(std::move(positions2[indexes.second]));
                    source_index.push_back(aln_i);
                }
                
            }
            else {
                // There is only one surjection per read, so each wins by default.
                alns1[aln_i] = std::move(surjected1.front());
                positions1_out[aln_i] = std::move(positions1.front());
                alns2[aln_i] = std::move(surjected2.front());
                positions2_out[aln_i] = std::move(positions2.front());
            }
        }

        if (!source_index.empty()) {
            // We need to re-order alns1, positions1_out, alns2, and
            // positions2_out to move secondary pairs to right after the
            // primary pair they came from.
            
            // We know source_index is sorted ascending, so we can walk up the
            // primary and secondary alignments and arrange them in a new set
            // of vectors.
            
            vector<AlnType> new_alns1, new_alns2;
            vector<tuple<string, int64_t, bool>> new_positions1, new_positions2;

            new_alns1.reserve(alns1.size());
            new_alns2.reserve(alns2.size());
            new_positions1.reserve(positions1_out.size());
            new_positions2.reserve(positions2_out.size());

            size_t secondary_cursor = 0;
            for (size_t aln_i = 0; aln_i < aln_num; ++aln_i) {
                // Put this primary pair
                new_alns1.emplace_back(std::move(alns1[aln_i]));
                new_positions1.emplace_back(std::move(positions1_out[aln_i]));
                new_alns2.emplace_back(std::move(alns2[aln_i]));
                new_positions2.emplace_back(std::move(positions2_out[aln_i]));

                while (secondary_cursor < source_index.size() && source_index[secondary_cursor] == aln_i) {
                    // Put each secondary that belongs to it.
                    // We stop when we run out or hit a secondary for the next primary.
                    new_alns1.emplace_back(std::move(alns1[aln_num + secondary_cursor]));
                    new_positions1.emplace_back(std::move(positions1_out[aln_num + secondary_cursor]));
                    new_alns2.emplace_back(std::move(alns2[aln_num + secondary_cursor]));
                    new_positions2.emplace_back(std::move(positions2_out[aln_num + secondary_cursor]));
                    ++secondary_cursor;
                }
            }

            // Move in the new vectors.
            alns1 = std::move(new_alns1);
            positions1_out = std::move(new_positions1);
            alns2 = std::move(new_alns2);
            positions2_out = std::move(new_positions2);
        }
    }

    template<class AlnType>
    string Surjector::path_score_annotations(const unordered_map<pair<path_handle_t, bool>, vector<pair<AlnType, pair<step_handle_t, step_handle_t>>>>& surjections) const {
        
        vector<tuple<int32_t, string, bool>> paths;
        for (const auto& path_surjections : surjections) {
            for (const auto& surjection : path_surjections.second) {
                if (!is_supplementary(surjection.first)) {
                    paths.emplace_back(get_score(surjection.first),
                                       graph->get_path_name(path_surjections.first.first), path_surjections.first.second);
                }
            }
        }
        sort(paths.begin(), paths.end(), greater<tuple<int32_t, string, bool>>());
        
        stringstream sstrm;
        
        for (size_t i = 0; i < paths.size(); ++i) {
            if (i != 0) {
                sstrm << ',';
            }
            sstrm << get<1>(paths[i]);
            sstrm << (get<2>(paths[i]) ? '-' : '+');
            sstrm << get<0>(paths[i]);
        }
        
        return sstrm.str();
    }

    template<class AlnType>
    void Surjector::choose_primary_internal(vector<pair<AlnType, pair<step_handle_t, step_handle_t>>>& surjections,
                                            const function<void(AlnType&)>& annotate_supplementary,
                                            const function<void(AlnType&)>& annotate_secondary) const {
        // Classify alternatives relative to this input placement.
        for (auto& surjection : surjections) {
            set_is_secondary(surjection.first, false);
        }
        if (surjections.size() > 1) {
            size_t opt_idx = 0;
            int32_t opt_score = get_score(surjections.front().first);
            for (size_t i = 1; i < surjections.size(); ++i) {
                int32_t score = get_score(surjections[i].first);
                if (score > opt_score) {
                    opt_score = score;
                    opt_idx = i;
                }
            }

            // Put the local primary first, preserving alternative order.
            std::rotate(surjections.begin(), surjections.begin() + opt_idx,
                        surjections.begin() + opt_idx + 1);
            opt_idx = 0;
            const auto best_interval = aligned_interval(surjections[opt_idx].first);

            // Iterate backward so supplementaries can be removed safely.
            for (size_t i = surjections.size(); i-- > 0;) {
                if (i == opt_idx) {
                    continue;
                }
                // Compare query coverage
                const auto interval = aligned_interval(surjections[i].first);
                const int64_t query_overlap = max<int64_t>(
                    0,
                    min(best_interval.second, interval.second)
                    - max(best_interval.first, interval.first));

                // TODO: This makes overlapping alternatives secondary even when
                // multimap_to_all_paths is off, which says secondaries are opt-in.
                // TODO: What if two supplementaries overlap each other? Only
                // overlap with the primary is checked.
                if (query_overlap > disjoint_interval_allowable_overlap) {
                    annotate_secondary(surjections[i].first);
                }
                else if (report_supplementary) {
                    annotate_supplementary(surjections[i].first);
                }
                else {
                    surjections.erase(surjections.begin() + i);
                }
            }
        }
    }

    template<class AlnType>
    int64_t Surjector::total_overlap(const vector<pair<AlnType, pair<step_handle_t, step_handle_t>>>& surjections) const {
        
        vector<pair<int64_t, int64_t>> intervals(surjections.size());
        for (size_t i = 0; i < surjections.size(); ++i) {
            intervals[i] = aligned_interval(surjections[i].first);
        }
        sort(intervals.begin(), intervals.end());
        
        priority_queue<int64_t, vector<int64_t>, greater<int64_t>> ends;
        int64_t overlap = 0;
        int64_t previous = -1;
        for (size_t i = 0; i < intervals.size(); ++i) {
            
            const auto& interval = intervals[i];
            // add overlaps from constant-depth sub-intervals that end before this interval starts
            while (!ends.empty() && ends.top() <= interval.first) {
                overlap += (ends.size() - 1) * (ends.top() - previous);
                previous = ends.top();
                ends.pop();
            }
            
            if (!ends.empty()) {
                // add the constant-depth sub-interval that ends at this interval's beginning
                overlap += (ends.size() - 1) * (interval.first - previous);
            }
            previous = interval.first;
            // queue up the point at which this interval is subtracted from the depth
            ends.push(interval.second);
        }
        // clear out the queue
        while (!ends.empty()) {
            overlap += (ends.size() - 1) * (ends.top() - previous);
            previous = ends.top();
            ends.pop();
        }
        
        return overlap;
    }

    template<class AlnType>
    void Surjector::add_SA_tag_internal(vector<AlnType>& surjected, const vector<tuple<string, int64_t, bool>>& positions, 
                                        const PathPositionHandleGraph& graph, bool spliced, const function<void(AlnType&,const string&)>& update_sa) const {
        
        if (surjected.size() <= 1) {
            // there are no other reads to get supplementary information from
            return;
        }
        size_t primary_idx = -1;
        bool has_supplementary = false;
        for (size_t i = 0; i < surjected.size() && (!has_supplementary || primary_idx == -1); ++i) {
            if (!is_supplementary(surjected[i])) {
                if (primary_idx == -1) {
                    primary_idx = i;
                }
            }
            else {
                has_supplementary = true;
            }
        }
        if (primary_idx == -1 || !has_supplementary) {
            // there is no primary or no supplementaries
            return;
        }

        // gather the information from each alignment that will go into the other alignment's SA tag
        vector<string> SA_entry(surjected.size());
        for (size_t i = 0; i < surjected.size(); ++i) {
            if (i == primary_idx || is_supplementary(surjected[i])) {
                
                const auto& surj = surjected[i];

                stringstream strm;

                const auto& pos = positions[i];
                // note: convert to 1-based
                strm << (get<0>(pos).empty() ? string("*") : get<0>(pos)) << ',' << (get<1>(pos) >= 0 ? get<1>(pos) + 1 : (int64_t) 0) << ',' << (get<2>(pos) ? '-' : '+') << ',';
                auto cigar = get_cigar(surj, pos, graph, spliced);
                if (cigar.empty()) {
                    strm << '*';
                }
                else {
                    for (const auto& op : cigar)  {
                        strm << op.first << op.second;
                    }
                }
                strm << ',' << surj.mapping_quality() << ',' << count_mismatches(surj) << ';';

                SA_entry[i] = std::move(strm.str());
            }
        }

        // add the SA tag onto the primary and the supplementaries
        for (size_t i = 0; i < surjected.size(); ++i) {
            if (i != primary_idx && !is_supplementary(surjected[i])) {
                continue;
            }
            // this is a primary or a supplementary that needs the SA tag
            stringstream strm;
            for (size_t j = 0; j < surjected.size(); ++j) {
                if (j == i || (j != primary_idx && !is_supplementary(surjected[j]))) {
                    continue;
                }
                strm << SA_entry[j];
            }

            update_sa(surjected[i], strm.str());
        }
    }
    
    template<class AlnType>
    pair<path_handle_t, bool> 
    Surjector::choose_primary_strand(const unordered_map<pair<path_handle_t, bool>, vector<pair<AlnType, pair<step_handle_t, step_handle_t>>>>& surjections,
                                     const unordered_set<pair<path_handle_t, bool>>* among_strands) const {

        pair<path_handle_t, bool> best_path_strand;
        int32_t score = numeric_limits<int32_t>::min();
        for (const auto& strand_surjections : surjections) {
            if (among_strands && !among_strands->count(strand_surjections.first)) {
                continue;
            }
            vector<pair<AlnType, pair<step_handle_t, step_handle_t>>> scoring_surjections;
            scoring_surjections.reserve(strand_surjections.second.size());
            int32_t total_score = 0;
            for (const auto& surjection : strand_surjections.second) {
                if (get_is_secondary(surjection.first)) {
                    continue;
                }
                scoring_surjections.push_back(surjection);
                total_score += get_score(surjection.first);
            }
            // Approximate the overlap penalty among the primary and supplementary pieces.
            // TODO: it would be possible to make this exact
            total_score -= total_overlap(scoring_surjections) * get_aligner()->scorer->match;
            
            if (total_score >= score) {
#ifdef debug_anchored_surject
                cerr << "surjection against path " << graph->get_path_name(surjections.first.first) << " strand " << surjections.first.second << " achieves highest score (so far) of " << total_score << endl;
#endif
                score = total_score;
                best_path_strand = strand_surjections.first;
            }
        }
        return best_path_strand;
    }

    template<class AlnType>
    vector<pair<path_handle_t, bool>> 
    Surjector::supplementary_cover(const unordered_map<pair<path_handle_t, bool>, vector<pair<AlnType, pair<step_handle_t, step_handle_t>>>>& strand_surjections) const {

        int64_t read_len = strand_surjections.begin()->second.front().first.sequence().size();

        // identify each strand with the interval of the read it aligns
        vector<tuple<int64_t, int64_t, path_handle_t, bool, size_t>> intervals;
        for (const auto& strand_surjection : strand_surjections) {            
            for (size_t i = 0; i < strand_surjection.second.size(); ++i) {
                const auto& surjection = strand_surjection.second[i];
                // Use only local primary and supplementary alignments to cover the read;
                // exclude secondary alternative placements.
                if (get_is_secondary(surjection.first)) {
                    continue;
                }
                auto interval = aligned_interval(surjection.first);
                if (interval.first < interval.second) {
                    intervals.emplace_back(interval.first, interval.second, strand_surjection.first.first, strand_surjection.first.second, i);
                }
            }
        }

        sort(intervals.begin(), intervals.end());
        
        // try to find a set of path strands that completely partition the read

        // sparse DP structure, records of (end index -> (bases covered, interval idx, backpointer))
        map<int64_t, tuple<int64_t, size_t, int64_t>> dp;
        // boundary condition
        dp[0] = tuple<int64_t, size_t, int64_t>(0, -1, -1);
        for (size_t i = 0; i < intervals.size(); ++i) {

            const auto& interval = intervals[i];
            
            auto here = dp.find(get<1>(interval));

            // TODO: with a sparse RMQ, I could guarantee O(log n) time here
            int64_t lower_lim = get<0>(interval) - disjoint_interval_allowable_overlap;
            int64_t upper_lim = min<int64_t>(get<0>(interval) + disjoint_interval_allowable_overlap, get<1>(interval));
            for (auto it = dp.lower_bound(lower_lim); it != dp.end() && it->first < upper_lim; ++it) {
                int64_t cov = get<0>(it->second) + (get<1>(interval) - max<int64_t>(it->first, get<0>(interval)));

                if (here == dp.end()) {
                    here = dp.insert(make_pair(get<1>(interval), tuple<int64_t, size_t, int64_t>(cov, i, it->first))).first;
                }
                else if (cov > get<0>(here->second)) {
                    here->second = tuple<int64_t, size_t, int64_t>(cov, i, it->first);
                }
            }
        }

        // choose a feasible optimum
        auto opt = dp.end();
        for (auto it = dp.lower_bound(max<int64_t>(read_len - disjoint_interval_allowable_overlap, 0)); it != dp.end(); ++it) {
            if (opt == dp.end() || get<0>(it->second) > get<0>(opt->second)) {
                opt = it;
            }
        }

        // traceback
        // FIXME: unless we implement a system to select a subset of supplementaries from each strand, it's possible that
        // we select non-disjoint alignment sets here
        unordered_set<pair<path_handle_t, bool>> strands;
        if (opt != dp.end()) {
            auto here = opt;
            while (get<2>(here->second) >= 0) {
                const auto& interval = intervals[get<1>(here->second)];
                strands.emplace(get<2>(interval), get<3>(interval));
                here = dp.find(get<2>(here->second));
            }
        }

        // convert into the output
        vector<pair<path_handle_t, bool>> return_val;
        if (!strands.empty()) {
            return_val.insert(return_val.end(), strands.begin(), strands.end());
            sort(return_val.begin(), return_val.end());
            auto primary = choose_primary_strand(strand_surjections, &strands);
            auto it = find(return_val.begin(), return_val.end(), primary);
            std::swap(*it, return_val.front());
        }
        else {
            return_val.emplace_back(choose_primary_strand(strand_surjections));
        }
        return return_val;
    }

}

#endif
