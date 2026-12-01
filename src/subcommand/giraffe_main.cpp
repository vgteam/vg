/**
 * \file giraffe_main.cpp: G(ir)AF (Graph Alignment Format) Fast Emitter: a fast read-to-haplotypes mapper
 */

#include <omp.h>
#include <unistd.h>
#include <getopt.h>
#include <fstream>
#include <iostream>
#include <cassert>
#include <cstring>
#include <ctime>
#include <filesystem>
#include <map>
#include <optional>
#include <vector>
#include <unordered_set>
#include <chrono>
#include <mutex>

#include "subcommand.hpp"
#include "options.hpp"
#include "giraffe_options.hpp"
#include "safari_citation.hpp"

#include "../snarl_seed_clusterer.hpp"
#include "../mapper.hpp"
#include "../annotation.hpp"
#include <vg/io/vpkg.hpp>
#include <vg/io/stream.hpp>
#include "../hts_alignment_emitter.hpp"
#include "../tee_alignment_emitter.hpp"
#include "../minimizer_mapper.hpp"
#include "../index_registry.hpp"
#include "../utility.hpp"
#include "../watchdog.hpp"
#include "../crash.hpp"
#include <bdsg/overlays/overlay_helper.hpp>

#include "../gbwtgraph_helper.hpp"
#include "../recombinator.hpp"
#include "../deamination_profile.hpp"
#include "../rymer_index.hpp"
#include "../rymer_seed_rescue.hpp"

#include <gbwtgraph/gbz.h>
#include <gbwtgraph/minimizer.h>

//#define USE_CALLGRIND

#ifdef USE_CALLGRIND
#include <valgrind/callgrind.h>
#endif

//#define USE_MEMORY_PROFILING

#ifdef USE_MEMORY_PROFILING
#include "../config/allocator_config.hpp"
#endif

#include <sys/ioctl.h>
#ifdef __linux__
#include <linux/perf_event.h>
#include <asm/unistd.h>
/// Bind perf_event_open for counting instructions.
/// See <https://stackoverflow.com/a/64863392>
static long perf_event_open(struct perf_event_attr* hw_event, pid_t pid, int cpu, int group_fd, unsigned long flags) {
    return syscall(__NR_perf_event_open, hw_event, pid, cpu, group_fd, flags);
}
#endif

//#define debug

using namespace std;
using namespace vg;
using namespace vg::subcommand;

static Logger logger("vg giraffe");

/// Options struct for options for the Giraffe driver (i.e. this file)
struct GiraffeMainOptions {
    /// How long should we wait while mapping a read before complaining, in seconds.
    static constexpr size_t default_watchdog_timeout = 10;
    size_t watchdog_timeout = default_watchdog_timeout;
    /// Should we log all the reads we map?
    static constexpr bool default_log_reads = false;
    bool log_reads = default_log_reads;
    /// How many reads to send to a thread at a time
    static constexpr size_t default_batch_size = vg::io::DEFAULT_PARALLEL_BATCHSIZE;
    size_t batch_size = default_batch_size;
    /// Should we prune low-complexity anchors when surjecting?
    static constexpr bool default_prune_low_cplx = false;
    bool prune_low_cplx = default_prune_low_cplx;
};

/// Options struct for scoring-related parameters. Defaults are in aligner.hpp.
struct ScoringOptions {
    int8_t match = default_match;
    int8_t mismatch = default_mismatch;
    int8_t gap_open = default_gap_open;
    int8_t gap_extend = default_gap_extension;
    int8_t full_length_bonus = default_full_length_bonus;
};

/// Options struct for vg safari's seed finding in reads with DNA damage.
struct RymerSeedingOptions {
    /// The posterior that a graph k-mer needs to stand in for a read k-mer.
    static constexpr double default_posterior_threshold = 0.5;
    double posterior_threshold = default_posterior_threshold;
    /// The prior probability that a graph k-mer with the RYmer of a read
    /// k-mer comes from somewhere other than the read.
    static constexpr double default_spurious_prior = 0.5;
    double spurious_prior = default_spurious_prior;
};

/// Make the option parser of vg giraffe, or of vg safari, which has vg
/// giraffe's options and its own.
static std::unique_ptr<GroupedOptionGroup> get_options(GiraffeCommand command = GiraffeCommand::GIRAFFE) {
    std::unique_ptr<GroupedOptionGroup> parser(new GroupedOptionGroup());
    
    // Configure Giraffe program settings
    auto& main_opts = parser->add_group<GiraffeMainOptions>("program options");
    main_opts.add_range(
        "watchdog-timeout", 
        &GiraffeMainOptions::watchdog_timeout,
        GiraffeMainOptions::default_watchdog_timeout,
        "complain after INT seconds working on a read or read pair"
    );
    main_opts.add_flag(
        "log-reads",
        &GiraffeMainOptions::log_reads,
        GiraffeMainOptions::default_log_reads,
        "log each read being mapped"
    );
    main_opts.add_range(
        "batch-size", 'B',
        &GiraffeMainOptions::batch_size,
        GiraffeMainOptions::default_batch_size,
        "complain after INT seconds working on a read or read pair"
    );
    main_opts.add_flag(
        "prune-low-cplx", 'P',
        &GiraffeMainOptions::prune_low_cplx,
        GiraffeMainOptions::default_prune_low_cplx,
        "prune short and low complexity anchors during linear format realignment (on by default for long reads)"
    );

    // Configure scoring
    auto& scoring_opts = parser->add_group<ScoringOptions>("scoring options");
    scoring_opts.add_range(
        "match",
        &ScoringOptions::match,
        default_match,
        "use this match score"
    );
    scoring_opts.add_range(
        "mismatch",
        &ScoringOptions::mismatch,
        default_mismatch,
        "use this mismatch penalty"
    );
    scoring_opts.add_range(
        "gap-open",
        &ScoringOptions::gap_open,
        default_gap_open,
        "use this gap open penalty"
    );
    scoring_opts.add_range(
        "gap-extend",
        &ScoringOptions::gap_extend,
        default_gap_extension,
        "use this gap extension penalty"
    );
    scoring_opts.add_range(
        "full-l-bonus",
        &ScoringOptions::full_length_bonus,
        default_full_length_bonus,
        "the full-length alignment bonus"
    );

    // Configure output settings on the MinimizerMapper
    auto& result_opts = parser->add_group<MinimizerMapper>("result options");
    result_opts.add_range(
        "max-multimaps", 'M',
        &MinimizerMapper::max_multimaps,
        MinimizerMapper::default_max_multimaps,
        "produce up to INT alignments for each read"
    );
    result_opts.add_flag(
        "supplementary",
        &MinimizerMapper::find_supplementaries,
        MinimizerMapper::default_find_supplementaries,
        "identify and report supplementary alignments"
    );
    
    // Configure normal Giraffe mapping computation
    auto& comp_opts = parser->add_group<MinimizerMapper>("computational parameters");
    comp_opts.add_range(
        "hit-cap", 'c',
        &MinimizerMapper::hit_cap,
        MinimizerMapper::default_hit_cap,
        "use all minimizers with at most INT hits"
    );
    comp_opts.add_range(
        "hard-hit-cap", 'C',
        &MinimizerMapper::hard_hit_cap,
        MinimizerMapper::default_hard_hit_cap,
        "ignore all minimizers with more than INT hits",
        size_t_is_positive
    );
    comp_opts.add_range(
        "score-fraction", 'F',
        &MinimizerMapper::minimizer_score_fraction,
        MinimizerMapper::default_minimizer_score_fraction,
        "select minimizers between hit caps until score is FLOAT of total"
    );
    comp_opts.add_range(
        "max-min", 'U',
        &MinimizerMapper::max_unique_min,
        MinimizerMapper::default_max_unique_min,
        "use at most INT minimizers, 0 for no limit"
    );
    comp_opts.add_range(
        "min-coverage-flank",
        &MinimizerMapper::minimizer_coverage_flank,
        MinimizerMapper::default_minimizer_coverage_flank,
        "when trying to cover the read with minimizers, count INT towards the coverage of each minimizer on each side"
    );
    comp_opts.add_range(
        "num-bp-per-min",
        &MinimizerMapper::num_bp_per_min,
        MinimizerMapper::default_num_bp_per_min,
        "use maximum of number minimizers calculated by READ_LENGTH / INT and --max-min"
    );
    comp_opts.add_range(
        "downsample-window-length",
        &MinimizerMapper::minimizer_downsampling_max_window_length,
        MinimizerMapper::default_minimizer_downsampling_max_window_length,
        "maximum window length for downsampling"
    );
    comp_opts.add_range(
        "downsample-window-count",
        &MinimizerMapper::minimizer_downsampling_window_count,
        MinimizerMapper::default_minimizer_downsampling_window_count,
        "downsample minimizers with windows of length read_length/INT, 0 for no downsampling"
    );
    comp_opts.add_range(
        "distance-limit", 'D',
        &MinimizerMapper::distance_limit,
        MinimizerMapper::default_distance_limit,
        "cluster using this distance limit"
    );
    comp_opts.add_range(
        "min-extensions",
        &MinimizerMapper::min_extensions,
        MinimizerMapper::default_min_extensions,
        "extend at least INT clusters",
        size_t_is_positive
    );
    comp_opts.add_range(
        "max-extensions", 'e',
        &MinimizerMapper::max_extensions,
        MinimizerMapper::default_max_extensions,
        "extend up to INT clusters",
        size_t_is_positive
    );
    comp_opts.add_range(
        "max-alignments", 'a',
        &MinimizerMapper::max_alignments,
        MinimizerMapper::default_max_alignments,
        "align up to INT extensions"
    );
    comp_opts.add_range(
        "cluster-score", 's',
        &MinimizerMapper::cluster_score_threshold,
        MinimizerMapper::default_cluster_score_threshold,
        "only extend clusters if they are within INT of the best score",
        double_is_nonnegative
    );
    comp_opts.add_range(
        "pad-cluster-score", 'S',
        &MinimizerMapper::pad_cluster_score_threshold,
        MinimizerMapper::default_pad_cluster_score_threshold,
        "also extend clusters within INT of above threshold to get a second-best cluster",
        double_is_nonnegative
    );
    comp_opts.add_range(
        "cluster-coverage", 'u',
        &MinimizerMapper::cluster_coverage_threshold,
        MinimizerMapper::default_cluster_coverage_threshold,
        "only extend clusters if they are within FLOAT of the best read coverage",
        double_is_nonnegative
    );
    comp_opts.add_range(
        "max-extension-mismatches",
        &MinimizerMapper::max_extension_mismatches,
        MinimizerMapper::default_max_extension_mismatches,
        "maximum number of mismatches to pass through in a gapless extension"
    );
    comp_opts.add_range(
        "extension-score", 'v',
        &MinimizerMapper::extension_score_threshold,
        MinimizerMapper::default_extension_score_threshold,
        "only align extensions if their score is within INT of the best score",
        int_is_nonnegative
    );
    comp_opts.add_range(
        "extension-set", 'w',
        &MinimizerMapper::extension_set_score_threshold,
        MinimizerMapper::default_extension_set_score_threshold,
        "only align extension sets if their score is within INT of the best score",
        double_is_nonnegative
    );
    comp_opts.add_flag(
        "no-dp",
        &MinimizerMapper::do_dp,
        MinimizerMapper::default_do_dp,
        "disable all gapped alignment"
    );
    comp_opts.add_range(
        "rescue-attempts", 'r',
        &MinimizerMapper::max_rescue_attempts,
        MinimizerMapper::default_max_rescue_attempts,
        "attempt up to INT rescues per read in a pair"
    );
    comp_opts.add_range(
        "max-fragment-length", 'L',
        &MinimizerMapper::max_fragment_length,
        MinimizerMapper::default_max_fragment_length,
        "assume that fragment lengths should be smaller than INT when estimating the fragment length distribution"
    );
    comp_opts.add_flag(
        "exclude-overlapping-min",
        &MinimizerMapper::exclude_overlapping_min,
        MinimizerMapper::default_exclude_overlapping_min,
        "exclude overlapping minimizers"
    );
    comp_opts.add_range(
        "paired-distance-limit",
        &MinimizerMapper::paired_distance_stdevs,
        MinimizerMapper::default_paired_distance_stdevs,
        "cluster pairs of read using a distance limit FLOAT standard deviations greater than the mean"
    );
    comp_opts.add_range(
        "rescue-subgraph-size",
        &MinimizerMapper::rescue_subgraph_stdevs,
        MinimizerMapper::default_rescue_subgraph_stdevs,
        "search for rescued alignments FLOAT standard deviations greater than the mean"
    );
    comp_opts.add_range(
        "rescue-seed-limit",
        &MinimizerMapper::rescue_seed_limit,
        MinimizerMapper::default_rescue_seed_limit,
        "attempt rescue with at most INT seeds"
    );
    comp_opts.add_flag(
        "explored-cap",
        &MinimizerMapper::use_explored_cap,
        MinimizerMapper::default_use_explored_cap,
        "use explored minimizer layout cap on mapping quality"
    );
    comp_opts.add_range(
        "mapq-score-window",
        &MinimizerMapper::mapq_score_window,
        MinimizerMapper::default_mapq_score_window,
        "window to rescale score to for mapping quality, or 0 if not used"
    );
    comp_opts.add_range(
        "mapq-score-scale",
        &MinimizerMapper::mapq_score_scale,
        MinimizerMapper::default_mapq_score_scale,
        "scale scores for mapping quality"
    );
    comp_opts.add_range(
        "min-mapq0-score",
        &MinimizerMapper::min_mapq0_score,
        MinimizerMapper::default_min_mapq0_score,
        "discard MAPQ 0 alignments with scores lower than threshold"
    );
    
    // Configure chaining
    auto& chaining_opts = parser->add_group<MinimizerMapper>("long-read/chaining parameters");
    chaining_opts.add_flag(
        "align-from-chains",
        &MinimizerMapper::align_from_chains,
        MinimizerMapper::default_align_from_chains,
        "chain up extensions to create alignments, instead of doing each separately"
    );
    chaining_opts.add_range(
        "zipcode-tree-score-threshold",
        &MinimizerMapper::zipcode_tree_score_threshold,
        MinimizerMapper::default_zipcode_tree_score_threshold,
        "only chain trees if they are within INT of the best score",
        double_is_nonnegative
    );
    chaining_opts.add_range(
        "pad-zipcode-tree-score-threshold",
        &MinimizerMapper::pad_zipcode_tree_score_threshold,
        MinimizerMapper::default_pad_zipcode_tree_score_threshold,
        "also chain trees within INT of above threshold to get a second-best cluster",
        double_is_nonnegative
    );
    chaining_opts.add_range(
        "zipcode-tree-coverage-threshold",
        &MinimizerMapper::zipcode_tree_coverage_threshold,
        MinimizerMapper::default_zipcode_tree_coverage_threshold,
        "only chain trees if they are within FLOAT of the best read coverage",
        double_is_nonnegative
    );
    chaining_opts.add_range(
        "zipcode-tree-scale",
        &MinimizerMapper::zipcode_tree_scale,
        MinimizerMapper::default_zipcode_tree_scale,
        "at what fraction of the read length should zipcode trees be split up"
    );
    chaining_opts.add_range(
        "gapless-extension-limit",
        &MinimizerMapper::gapless_extension_limit,
        MinimizerMapper::default_gapless_extension_limit,
        "do gapless extension to seeds in a tree before chaining if the read length is less than this"
    );
    chaining_opts.add_range(
        "min-chaining-problems",
        &MinimizerMapper::min_chaining_problems,
        MinimizerMapper::default_min_chaining_problems,
        "ignore score threshold to get this many chaining problems",
        int_is_nonnegative
    );
    chaining_opts.add_range(
        "max-chaining-problems",
        &MinimizerMapper::max_chaining_problems,
        MinimizerMapper::default_max_chaining_problems,
        "do no more than this many chaining problems",
        int_is_nonnegative
    );
    chaining_opts.add_range(
        "max-graph-lookback-bases",
        &MinimizerMapper::max_graph_lookback_bases,
        MinimizerMapper::default_max_graph_lookback_bases,
        "maximum distance to look back in the graph when chaining"
    );
    chaining_opts.add_range(
        "max-graph-lookback-bases-per-base",
        &MinimizerMapper::max_graph_lookback_bases_per_base,
        MinimizerMapper::default_max_graph_lookback_bases_per_base,
        "maximum distance to look back in the graph when chaining, per read base"
    );
    chaining_opts.add_range(
        "max-read-lookback-bases",
        &MinimizerMapper::max_read_lookback_bases,
        MinimizerMapper::default_max_read_lookback_bases,
        "maximum distance to look back in the read when chaining"
    );
    chaining_opts.add_range(
        "max-read-lookback-bases-per-base",
        &MinimizerMapper::max_read_lookback_bases_per_base,
        MinimizerMapper::default_max_read_lookback_bases_per_base,
        "maximum distance to look back in the read when chaining, per read base"
    );
    chaining_opts.add_range(
        "max-indel-bases",
        &MinimizerMapper::max_indel_bases,
        MinimizerMapper::default_max_indel_bases,
        "maximum indel length in a transition when chaining"
    );
    chaining_opts.add_range(
        "max-indel-bases-per-base",
        &MinimizerMapper::max_indel_bases_per_base,
        MinimizerMapper::default_max_indel_bases_per_base,
        "maximum indel length in a transition when chaining, per read base"
    );
    chaining_opts.add_flag(
        "allow-seed-overlap",
        &MinimizerMapper::allow_seed_overlap,
        MinimizerMapper::default_allow_seed_overlap,
        "allow seeds to overlap when chaining"
    );
    chaining_opts.add_range(
        "item-bonus",
        &MinimizerMapper::item_bonus,
        MinimizerMapper::default_item_bonus,
        "bonus for taking each item when chaining"
    );
    chaining_opts.add_range(
        "gap-scale",
        &MinimizerMapper::gap_scale,
        MinimizerMapper::default_gap_scale,
        "scale for gap scores when chaining",
        double_is_nonnegative
    );
    chaining_opts.add_range(
        "rec-penalty",
        &MinimizerMapper::rec_penalty,
        MinimizerMapper::default_rec_penalty,
        "penalty for a recombination in recombination-aware mode",
        int_is_nonnegative
    );
    chaining_opts.add_range(
        "rec-consistency-bonus",
        &MinimizerMapper::rec_consistency_bonus,
        MinimizerMapper::default_rec_consistency_bonus,
        "untracked bonus for chains staying consistent with haplotypes to avoid recombinations in recombination-aware mode",
        int_is_nonnegative
    );
    
    chaining_opts.add_range(
        "chain-score-threshold",
        &MinimizerMapper::chain_score_threshold,
        MinimizerMapper::default_chain_score_threshold,
        "only align chains if their score is within this many points of the best score"
    );
    chaining_opts.add_range(
        "target-alignment-attempts",
        &MinimizerMapper::target_alignment_attempts,
        MinimizerMapper::default_target_alignment_attempts,
        "ignore score threshold (but not min score) to get this many chains aligned"
    );
    chaining_opts.add_range(
        "min-chain-score-per-base",
        &MinimizerMapper::min_chain_score_per_base,
        MinimizerMapper::default_min_chain_score_per_base,
        "do not align chains with less than this score per read base",
        double_is_nonnegative
    );
    chaining_opts.add_range(
        "max-min-chain-score",
        &MinimizerMapper::max_min_chain_score,
        MinimizerMapper::default_max_min_chain_score,
        "accept chains with this score or more regardless of read length",
        int_is_nonnegative
    );
    chaining_opts.add_range(
        "min-indel-avoid-bases",
        &MinimizerMapper::min_indel_avoid_bases,
        MinimizerMapper::default_min_indel_avoid_bases,
        "skip seeds in a chain for alignment which would force an indel of INT bases or more"
    );
    chaining_opts.add_range(
        "max-skipped-bases",
        &MinimizerMapper::max_skipped_bases,
        MinimizerMapper::default_max_skipped_bases,
        "when skipping seeds in a chain for alignment, connect seeds at most INT bases apart"
    );
    chaining_opts.add_range(
        "max-chains-per-tree",
        &MinimizerMapper::max_chains_per_tree,
        MinimizerMapper::default_max_chains_per_tree,
        "align up to this many chains from each tree",
        size_t_is_positive
    );
    
    chaining_opts.add_range(
        "max-chain-connection",
        &MinimizerMapper::max_chain_connection,
        MinimizerMapper::default_max_chain_connection,
        "maximum distance across which to connect seeds with WFAExtender when aligning a chain"
    );
    chaining_opts.add_range(
        "max-tail-length",
        &MinimizerMapper::max_tail_length,
        MinimizerMapper::default_max_tail_length,
        "maximum length of a tail to align with WFAExtender when aligning a chain"
    );
    chaining_opts.add_range(
        "max-dp-cells",
        &MinimizerMapper::max_dp_cells,
        MinimizerMapper::default_max_dp_cells,
        "maximum number of alignment cells to allow in a tail or BGA connection"
    );
    chaining_opts.add_range(
        "max-tail-gap",
        &MinimizerMapper::max_tail_gap,
        MinimizerMapper::default_max_tail_gap,
        "maximum number of gap bases to allow in a Dozeu tail"
    );
    chaining_opts.add_range(
        "max-middle-gap",
        &MinimizerMapper::max_middle_gap,
        MinimizerMapper::default_max_middle_gap,
        "maximum number of gap bases to allow in a middle connection"
    );
    chaining_opts.add_range(
        "max-tail-dp-length",
        &MinimizerMapper::max_tail_dp_length,
        MinimizerMapper::default_max_tail_dp_length,
        "maximum number of bases in a tail to do DP for, to avoid score overflow"
    );
    chaining_opts.add_range(
        "max-middle-dp-length",
        &MinimizerMapper::max_middle_dp_length,
        MinimizerMapper::default_max_middle_dp_length,
        "maximum number of bases in a middle connection to do DP for, before making it a tail"
    );
    chaining_opts.add_range(
        "wfa-max-mismatches",
        &MinimizerMapper::wfa_max_mismatches,
        MinimizerMapper::default_wfa_max_mismatches,
        "maximum mismatches (or equivalent-scoring gaps) to allow in the shortest WFA connection or tail"
    );
    chaining_opts.add_range(
        "wfa-max-mismatches-per-base",
        &MinimizerMapper::wfa_max_mismatches_per_base,
        MinimizerMapper::default_wfa_max_mismatches_per_base,
        "maximum additional mismatches (or equivalent-scoring gaps) to allow per involved read base in WFA connections or tails"
    );
    chaining_opts.add_range(
        "wfa-max-max-mismatches",
        &MinimizerMapper::wfa_max_max_mismatches,
        MinimizerMapper::default_wfa_max_max_mismatches,
        "maximum mismatches (or equivalent-scoring gaps) to allow in the longest WFA connection or tail"
    );
    chaining_opts.add_range(
        "wfa-distance",
        &MinimizerMapper::wfa_distance,
        MinimizerMapper::default_wfa_distance,
        "band distance to allow in the shortest WFA connection or tail"
    );
    chaining_opts.add_range(
        "wfa-distance-per-base",
        &MinimizerMapper::wfa_distance_per_base,
        MinimizerMapper::default_wfa_distance_per_base,
        "band distance to allow per involved read base in WFA connections or tails"
    );
    chaining_opts.add_range(
        "wfa-max-distance",
        &MinimizerMapper::wfa_max_distance,
        MinimizerMapper::default_wfa_max_distance,
        "band distance to allow in the longest WFA connection or tail"
    );
    chaining_opts.add_range(
        "rec-penalty-aln",
        &MinimizerMapper::rec_penalty_aln,
        MinimizerMapper::default_rec_penalty_aln,
        "penalty per recombination for final alignment scoring in recombination-aware mode",
        int_is_nonnegative
    );
    chaining_opts.add_range(
        "softclip-penalty",
        &MinimizerMapper::softclip_penalty,
        MinimizerMapper::default_softclip_penalty,
        "penalize candidate alignment scores this many points per softclipped base",
        double_is_nonnegative
    );
    chaining_opts.add_range(
        "min-unique-node-fraction",
        &MinimizerMapper::min_unique_node_fraction,
        MinimizerMapper::default_min_unique_node_fraction,
        "minimum fraction of an alignment that must be from distinct oriented nodes for the alignment to be distinct",
        double_is_fraction
    );

    if (command == GiraffeCommand::SAFARI) {
        // Configure SAFARI's seed finding for ancient DNA
        auto& rymer_opts = parser->add_group<RymerSeedingOptions>("SAFARI damage model options");
        rymer_opts.add_range(
            "posterior-threshold", 'j',
            &RymerSeedingOptions::posterior_threshold,
            RymerSeedingOptions::default_posterior_threshold,
            "seed from a damaged k-mer's graph k-mer if its posterior is above FLOAT",
            double_is_fraction
        );
        rymer_opts.add_range(
            "spurious-prior", 'V',
            &RymerSeedingOptions::spurious_prior,
            RymerSeedingOptions::default_spurious_prior,
            "prior probability that a graph k-mer with a read k-mer's RYmer is not where the read is from",
            double_is_fraction
        );
    }

    return parser;
}

/// vg giraffe's parameter presets, by name.
static std::map<std::string, Preset> make_giraffe_presets(GiraffeCommand command = GiraffeCommand::GIRAFFE) {
    // Map preset names to presets
    std::map<std::string, Preset> presets;
    // We have a fast preset that sets a bunch of stuff
    presets["fast"]
        .add_entry<size_t>("hit-cap", 10)
        .add_entry<size_t>("hard-hit-cap", 500)
        .add_entry<double>("score-fraction", 0.5)
        .add_entry<size_t>("max-multimaps", 1)
        .add_entry<size_t>("max-extensions", 400)
        .add_entry<size_t>("max-alignments", 8)
        .add_entry<double>("cluster-score", 50)
        .add_entry<double>("pad-cluster-score", 0)
        .add_entry<double>("cluster-coverage", 0.2)
        .add_entry<double>("extension-set", 20)
        .add_entry<int>("extension-score", 1);
    // And a default preset that doesn't.
    presets["default"]
        // This is always on in the non-chaining codepath right now, but just to be sure...
        .add_entry<bool>("explored-cap", true);
    
    presets["hifi"]
        .add_entry<bool>("align-from-chains", true)
        .add_entry<bool>("explored-cap", false)
        .add_entry<size_t>("watchdog-timeout", 30)
        .add_entry<size_t>("batch-size", 10)
        // Use downsampling instead of max unique minimizer count
        .add_entry<size_t>("max-min", 79)
        .add_entry<size_t>("num-bp-per-min", 152)
        .add_entry<size_t>("downsample-window-count", 15)
        .add_entry<size_t>("downsample-window-length", 227)
        // Don't use the hit-cap||score-fraction filter because it doesn't do anything after downsampling
        .add_entry<size_t>("hit-cap", 0)
        .add_entry<double>("score-fraction", 1.0)
        .add_entry<size_t>("hard-hit-cap", 13614)
        // Don't do gapless extension
        .add_entry<size_t>("gapless-extension-limit", 0)
        .add_entry<double>("mapq-score-scale", 0.001)
        .add_entry<double>("zipcode-tree-score-threshold", 100.0)
        .add_entry<double>("pad-zipcode-tree-score-threshold", 50.0)
        .add_entry<double>("zipcode-tree-coverage-threshold", 0.5)
        .add_entry<double>("zipcode-tree-scale", 2.0)
        .add_entry<int>("min-chaining-problems", 6)
        .add_entry<int>("max-chaining-problems", std::numeric_limits<int>::max())
        .add_entry<size_t>("max-graph-lookback-bases", 20000)
        .add_entry<double>("max-graph-lookback-bases-per-base", 0.10501002120802233)
        .add_entry<size_t>("max-indel-bases", 5000)
        .add_entry<double>("max-indel-bases-per-base", 2.45)
        .add_entry<int>("item-bonus", 2)
        .add_entry<double>("gap-scale", 0.27579)
        .add_entry<int>("rec-penalty", 2)
        .add_entry<int>("rec-consistency-bonus", 12)
        .add_entry<size_t>("chain-score-threshold", 234)
        .add_entry<size_t>("target-alignment-attempts", 2)
        .add_entry<double>("min-unique-node-fraction", 0.2)
        .add_entry<double>("min-chain-score-per-base", 0.24)
        .add_entry<size_t>("max-chains-per-tree", 3)
        .add_entry<int>("max-min-chain-score", 46)
        .add_entry<size_t>("min-indel-avoid-bases", 50)
        .add_entry<size_t>("max-skipped-bases", 1000)
        .add_entry<size_t>("max-alignments", 3)
        .add_entry<size_t>("max-chain-connection", 233)
        .add_entry<size_t>("max-tail-length", 68)
        .add_entry<size_t>("max-tail-gap", 150)
        .add_entry<size_t>("max-middle-gap", 500)
        .add_entry<size_t>("max-dp-cells", 8000000000)
        .add_entry<int>("wfa-distance", 33)
        .add_entry<double>("wfa-distance-per-base", 0.195722)
        .add_entry<int>("wfa-max-distance", 240)
        .add_entry<int>("wfa-max-mismatches", 2)
        .add_entry<double>("wfa-max-mismatches-per-base", 0.05)
        .add_entry<int>("wfa-max-max-mismatches", 15)
        .add_entry<int>("rec-penalty-aln", 28)
        .add_entry<bool>("prune-low-cplx", true);

    // The "blat" preset maps BLAT-style queries of any length. It is hifi, but
    // reports every copy that scores nearly as well as the best, up to 20, with
    // MAPQ that does not depend on query length. It keeps hifi's chain score
    // thresholds, so weak partial hits are still dropped. The first value a
    // preset gives for an option wins, so these entries go before hifi's.
    Preset blat;
    blat
        .add_entry<size_t>("max-multimaps", 20)
        .add_entry<size_t>("max-alignments", 20)
        // Nearby copies, such as a tandem array or SMN1 and SMN2, fall in one
        // zipcode tree.
        .add_entry<size_t>("max-chains-per-tree", 20)
        // Keep aligning chains after a clear best one, so the other copies are
        // found.
        .add_entry<size_t>("target-alignment-attempts", 20)
        // Compute MAPQ from scores rescaled to a 150 bp window, with no other
        // scaling. This makes MAPQ independent of query length. hifi's 0.001
        // scale gives a unique short query a low MAPQ.
        .add_entry<double>("mapq-score-scale", 1)
        .add_entry<size_t>("mapq-score-window", 150);
    Preset hifi_entries = presets.at("hifi");
    for (auto& entry : hifi_entries.entries) {
        blat.entries.push_back(std::move(entry));
    }
    presets.emplace("blat", std::move(blat));

    Preset r10_base;

    r10_base
        .add_entry<bool>("align-from-chains", true)
        .add_entry<bool>("explored-cap", false)
        .add_entry<size_t>("watchdog-timeout", 30)
        .add_entry<size_t>("batch-size", 10)
        // Use downsampling instead of max unique minimizer count
        .add_entry<size_t>("max-min", 79)
        .add_entry<size_t>("num-bp-per-min", 152)
        .add_entry<size_t>("downsample-window-count", 15)
        .add_entry<size_t>("downsample-window-length", 227)
        // Don't use the hit-cap||score-fraction filter because it doesn't do anything after downsampling
        .add_entry<size_t>("hit-cap", 0)
        .add_entry<double>("score-fraction", 1.0)
        .add_entry<size_t>("hard-hit-cap", 13614)
        .add_entry<double>("mapq-score-scale", 1)
        .add_entry<size_t>("mapq-score-window", 150)
        .add_entry<size_t>("min-mapq0-score", 67)
        .add_entry<double>("zipcode-tree-score-threshold", 100.0)
        .add_entry<double>("pad-zipcode-tree-score-threshold", 50.0)
        .add_entry<double>("zipcode-tree-coverage-threshold", 0.5)
        .add_entry<double>("zipcode-tree-scale", 2.0)
        // Don't do gapless extension
        .add_entry<size_t>("gapless-extension-limit", 0)
        .add_entry<int>("min-chaining-problems", 6)
        .add_entry<int>("max-chaining-problems", std::numeric_limits<int>::max())
        .add_entry<size_t>("max-graph-lookback-bases", 20000)
        .add_entry<double>("max-graph-lookback-bases-per-base", 0.036)
        .add_entry<size_t>("max-read-lookback-bases", 20000)
        .add_entry<double>("max-read-lookback-bases-per-base", 0.036)
        .add_entry<size_t>("max-indel-bases", 5000)
        .add_entry<double>("max-indel-bases-per-base", 2.45)
        .add_entry<int>("item-bonus", 20)
        .add_entry<double>("gap-scale", 0.06759721757973396)
        .add_entry<int>("rec-penalty", 2)
        .add_entry<int>("rec-consistency-bonus", 13)
        .add_entry<size_t>("chain-score-threshold", 160)
        .add_entry<size_t>("target-alignment-attempts", 2)
        .add_entry<double>("min-unique-node-fraction", 0.2)
        .add_entry<size_t>("max-chains-per-tree", 3)
        // Lowering this can reduce wrong reads in mapping experiments, but
        // seems to *increase* miscalls; see
        // https://ucsc-gi.slack.com/archives/CJ2EHEH1A/p1779202719223779?thread_ts=1779127572.303779&cid=CJ2EHEH1A
        .add_entry<double>("min-chain-score-per-base", 0.052)
        .add_entry<int>("max-min-chain-score", 1900.0)
        .add_entry<size_t>("min-indel-avoid-bases", 50)
        .add_entry<size_t>("max-skipped-bases", 1000)
        .add_entry<size_t>("max-alignments", 3)
        .add_entry<size_t>("max-chain-connection", 233)
        .add_entry<size_t>("max-tail-length", 68)
        .add_entry<size_t>("max-tail-gap", 150)
        .add_entry<size_t>("max-middle-gap", 500)
        .add_entry<size_t>("max-dp-cells", 8000000000)
        .add_entry<int>("wfa-distance", 33)
        .add_entry<double>("wfa-distance-per-base", 0.195722)
        .add_entry<int>("wfa-max-distance", 240)
        .add_entry<int>("wfa-max-mismatches", 2)
        .add_entry<double>("wfa-max-mismatches-per-base", 0.05)
        .add_entry<int>("wfa-max-max-mismatches", 15)
        .add_entry<int>("rec-penalty-aln", 32)
        .add_entry<bool>("prune-low-cplx", true);

    presets.emplace("r10", r10_base);

    // TODO: Add a dedicated r10y2025 preset that diverges slightly.

    // And a short reads with chaining preset
    presets["chaining-sr"]
        .add_entry<bool>("align-from-chains", true)
        .add_entry<bool>("explored-cap", true)
        // Cap minimizers at a number we won't reach.
        .add_entry<size_t>("max-min", 500)
        .add_entry<size_t>("num-bp-per-min", 500)
        // Don't downsample
        .add_entry<size_t>("downsample-window-count", 0)
        .add_entry<size_t>("downsample-window-length", std::numeric_limits<size_t>::max())
        // Use the hit-cap||score-fraction filter
        .add_entry<size_t>("hit-cap", 15)
        .add_entry<double>("score-fraction", 0.9)
        .add_entry<size_t>("hard-hit-cap", 500) // Default: 500
        // Grab the best trees
        .add_entry<double>("zipcode-tree-scale", 1.5)
        .add_entry<double>("zipcode-tree-score-threshold", 70)
        .add_entry<double>("pad-zipcode-tree-score-threshold", 50)
        .add_entry<double>("zipcode-tree-coverage-threshold", 0.13)
        // And extend them
        .add_entry<size_t>("gapless-extension-limit", std::numeric_limits<size_t>::max())
        // Allowing a lot of mismatches because we chop later
        .add_entry<size_t>("max-extension-mismatches", 15)
        .add_entry<double>("gap-scale", 2.2)
        // And take those to chains
        .add_entry<int>("min-chaining-problems", 7)
        .add_entry<int>("max-chaining-problems", std::numeric_limits<int>::max())
        .add_entry<size_t>("max-graph-lookback-bases", 1000)
        .add_entry<double>("max-graph-lookback-bases-per-base", 0)
        .add_entry<size_t>("max-indel-bases", 1600)
        .add_entry<double>("max-indel-bases-per-base", 0)
        .add_entry<size_t>("chain-score-threshold", 100)
        .add_entry<double>("min-chain-score-per-base", 0.01)
        .add_entry<int>("max-min-chain-score", 200.0)
        .add_entry<int>("item-bonus", 0)
        .add_entry<size_t>("target-alignment-attempts", 3)
        .add_entry<size_t>("max-chains-per-tree", 5)
        .add_entry<size_t>("max-alignments", 4)
        // Don't use the WFAExtender to connect anchors because it can take tenths of seconds sometimes.
        .add_entry<size_t>("max-chain-connection", 65)
        .add_entry<size_t>("max-tail-gap", 115)
        .add_entry<double>("mapq-score-scale", 1.5);
    presets["srold"]
        .add_entry<bool>("align-from-chains", true)
        .add_entry<bool>("explored-cap", false)
        // Use downsampling instead of max unique minimizer count
        .add_entry<size_t>("max-min", 0)
        .add_entry<size_t>("downsample-window-count", 100)
        .add_entry<size_t>("downsample-window-length", std::numeric_limits<size_t>::max())
        // Don't use the hit-cap||score-fraction filter because it doesn't do anything after downsampling
        .add_entry<size_t>("hit-cap", 0)
        .add_entry<double>("score-fraction", 1.0)
        // Use a high hard hit cap to allow centromeres
        .add_entry<size_t>("hard-hit-cap", 16384)
        .add_entry<double>("mapq-score-scale", 1.0)
        .add_entry<int>("min-chaining-problems", 1)
        .add_entry<int>("max-chaining-problems", std::numeric_limits<int>::max())
        .add_entry<double>("max-graph-lookback-bases-per-base", 0)
        .add_entry<double>("max-indel-bases-per-base", 0)
        .add_entry<size_t>("target-alignment-attempts", 4)
        .add_entry<size_t>("max-chains-per-tree", 5)
        .add_entry<size_t>("max-alignments", 5);
    if (command == GiraffeCommand::SAFARI) {
        // vg safari's default. Its hard hit cap is high so that a damaged
        // read still has seeds in repeats.
        presets["safari"]
            .add_entry<size_t>("hard-hit-cap", 50000);
    }
    return presets;
}

// Try stripping all suffixes in the vector, one at a time, and return on failure.
std::string strip_suffixes(std::string filename, const std::vector<std::string>& suffixes) {
    for (const std::string& suffix : suffixes) {
        if (filename.length() > suffix.length() && filename.substr(filename.length() - suffix.length()) == suffix) {
            filename = filename.substr(0, filename.length() - suffix.length());
        } else {
            break;
        }
    }
    return filename;
}

/**
 * Make sure that variables set by options independently controlling the min
 * and max of something actually make sense as a min and max.
 */
template<typename T> void enforce_min_max(const T& low, const std::string& low_option, const T& high, const std::string& high_option) {
    if (low > high) {
        logger.error() << "Empty range: --" << low_option << " of " << low << " exceeds --" << high_option << " of " << high << std::endl;
    }
}

namespace vg {
namespace subcommand {

std::vector<std::string> giraffe_preset_names() {
    std::vector<std::string> names;
    for (const auto& kv : make_giraffe_presets()) {
        names.push_back(kv.first);
    }
    return names;
}

std::unique_ptr<GroupedOptionGroup> make_giraffe_parser(const GiraffeParameters& params) {
    std::unique_ptr<GroupedOptionGroup> parser = get_options();
    std::map<std::string, Preset> presets = make_giraffe_presets();
    auto found = presets.find(params.preset);
    if (found == presets.end()) {
        logger.error() << "invalid parameter preset: " << params.preset << std::endl;
    }
    found->second.apply(*parser);

    
    std::vector<struct option> known;
    parser->make_long_options(known);
    std::map<std::string, const struct option*> by_name;
    for (const struct option& o : known) {
        if (o.name != nullptr) {
            by_name.emplace(o.name, &o);
        }
    }

    // Parse each option as if it came from the command line. The option's
    // own type parses the value, and it replaces the preset's value.
    // A flag that a preset turned on is turned off with its no- form, as on
    // the command line.
    for (const auto& kv : params.options) {
        auto it = by_name.find(kv.first);
        if (it == by_name.end()) {
            logger.error() << "unknown option: --" << kv.first << std::endl;
        }
        const struct option& o = *it->second;
        const bool is_flag = (o.has_arg == no_argument);
        if (is_flag && !kv.second.empty()) {
            logger.error() << "--" << kv.first << " is a flag and takes no value" << std::endl;
        }
        if (!parser->parse(o.val, is_flag ? nullptr : kv.second.c_str())) {
            logger.error() << "could not set --" << kv.first << " to " << kv.second << std::endl;
        }
    }

    return parser;
}

bool giraffe_preset_maps_long_reads(const std::string& preset) {
    // TODO: Can we make the presets know if they are long read presets and not
    // list their names here? What if someone manually turns on chaining?
    return preset == "hifi" || preset == "r10" || preset == "blat";
}

bool giraffe_rec_mode(const gbwtgraph::DefaultMinimizerIndex& minimizer_index,
                      bool map_long_reads, std::optional<bool> rec_mode) {
    if (rec_mode.value_or(false) && !map_long_reads) {
        // TODO: Get a better idea of if reads are long.
        logger.error() << "Recombination-aware mode cannot be used with short reads yet." << std::endl;
    }
    bool default_rec_mode = map_long_reads &&
        has_payload(minimizer_index, MinimizerIndexParameters::PAYLOAD_ZIPCODES_WITH_PATHS);
    bool use_rec_mode = rec_mode.value_or(default_rec_mode);

    // Recombination-aware mapping needs paths in the minimizer payload.
    // Otherwise zipcodes alone are enough.
    std::vector<MinimizerIndexParameters::PayloadType> allowed_payloads;
    allowed_payloads.push_back(MinimizerIndexParameters::PAYLOAD_ZIPCODES_WITH_PATHS);
    if (!use_rec_mode) {
        allowed_payloads.push_back(MinimizerIndexParameters::PAYLOAD_ZIPCODES);
    }
    require_payload(minimizer_index, allowed_payloads);
    return use_rec_mode;
}

void set_up_giraffe_mapper(GroupedOptionGroup& parser, bool use_rec_mode, MinimizerMapper& mapper) {
    ScoringOptions scoring_options;
    parser.apply(mapper);
    parser.apply(scoring_options);

    enforce_min_max(mapper.wfa_max_mismatches, "wfa-max-mismatches",
                    mapper.wfa_max_max_mismatches, "wfa-max-max-mismatches");
    enforce_min_max(mapper.wfa_distance, "wfa-distance",
                    mapper.wfa_max_distance, "wfa-max-distance");
    enforce_min_max(mapper.min_chaining_problems, "min-chaining-problems",
                    mapper.max_chaining_problems, "max-chaining-problems");
    enforce_min_max(mapper.min_extensions, "min-extensions",
                    mapper.max_extensions, "max-extensions");

    mapper.set_alignment_scores(scoring_options.match, scoring_options.mismatch,
        scoring_options.gap_open, scoring_options.gap_extend, scoring_options.full_length_bonus);
    mapper.use_payload_paths &= use_rec_mode;
}


} // namespace subcommand
} // namespace vg

// Tries to set the given haplotype sampling preset in `IndexingParameters`.
void apply_haplotype_sampling_preset(std::string_view preset_name, Logger& logger) {
    auto preset = Recombinator::Parameters::parse_preset(preset_name);
    if (preset) {
        IndexingParameters::haplotype_sampling_preset = *preset;
    } else {
        logger.error() << "unknown haplotype sampling preset: " << preset_name << std::endl;
    }
}

//----------------------------------------------------------------------------

void help_giraffe(char** argv, const BaseOptionGroup& parser, const std::map<std::string, Preset>& presets, bool full_help, GiraffeCommand command) {
    cerr << "usage:" << endl;
    if (command == GiraffeCommand::SAFARI) {
        cerr << "  " << argv[0] << " safari -Z graph.gbz --deam-5p 5p.prof --deam-3p 3p.prof" << endl
             << "      [-d graph.dist -m graph.withzip.min -z graph.zipcodes -q graph.ry]" << endl
             << "      <input options> [other options] > output.gam" << endl
             << endl
             << "SAFARI: map ancient DNA reads, finding seeds even for k-mers changed by DNA" << endl
             << "damage. Indexes not given are found or built from the graph name, including" << endl
             << "the RYmer index (.ry), which vg rymer also builds. vg safari takes the" << endl
             << "options of vg giraffe as well as its own." << endl
             << endl;
        vg::subcommand::print_safari_citation(cerr);
        cerr << endl
             << "SAFARI options:" << endl
             << "  -q, --rymer-name FILE         use this RYmer index" << endl
             << "      --deam-5p FILE            deamination profile of the 5' end (required)" << endl
             << "      --deam-3p FILE            deamination profile of the 3' end (required)" << endl;
        if (!full_help) {
            cerr << "The settings of the damage model are in the full help (-h)." << endl;
        }
        cerr << endl;
    } else {
        cerr << "  " << argv[0] << " giraffe -Z graph.gbz [-d graph.dist [-m graph.withzip.min -z graph.zipcodes]] <input options> [other options] > output.gam" << endl
             << "  " << argv[0] << " giraffe -Z graph.gbz --haplotype-name graph.hapl --kff-name sample.kff <input options> [other options] > output.gam" << endl
             << endl
             << "Fast haplotype-aware read mapper." << endl
             << endl;
    }

    cerr << "basic options:" << endl
         << "  -Z, --gbz-name FILE           map to this GBZ graph" << endl
         << "  -m, --minimizer-name FILE     use this minimizer index" << endl
         << "  -z, --zipcode-name FILE       use these additional distance hints" << endl
         << "  -d, --dist-name FILE          cluster using this distance index" << endl
         << "  -p, --progress                show progress" << endl
         << "  -t, --threads N               number of mapping threads to use" << endl
         << "  -b, --parameter-preset NAME   set computational parameters [default]" << endl
         << "                                (";
    for (auto p = presets.begin(); p != presets.end(); ++p) {
        // Announce each preset name, slash-separated
        cerr << p->first;
        auto next_p = p;
        ++next_p;
        if (next_p != presets.end()) {
            // There's another preset.
            cerr << " / ";
        }
    }
    cerr << ")" << endl
         << "  -h, --help                    print full help with all available options" << endl;

    cerr << "input options:" << endl
         << "  -G, --gam-in FILE             read and realign these GAM-format reads" << endl
         << "  -f, --fastq-in FILE           read and align these FASTQ/FASTA-format reads" << endl
         << "                                (two are allowed, one for each mate)" << endl
         << "  -i, --interleaved             GAM/FASTQ/FASTA input is interleaved pairs," << endl
         << "                                for paired-end alignment" << endl
         << "      --comments-as-tags        treat comments in name lines as SAM-style tags" << endl
         << "                                and annotate alignments with them" << endl
         << "      --index-basename STR      name prefix for autodetected and generated" << endl
         << "                                graph/index files (default: from graph and" << endl
         << "                                sample)" << endl;

    cerr << "haplotype sampling:" << endl
         << "      --haplotype-sampling      use per-sample personalized graph (will be" << endl
         << "                                built if not found)" << endl
         << "      --haplotype-name FILE     sample from haplotype information in FILE" << endl
         << "                                (implies --haplotype-sampling)" << endl
         << "      --kff-name FILE           sample according to kmer counts in FILE (implies" << endl
         << "                                --haplotype-sampling)" << endl
         << "      --set-reference STR       include this sample as a reference" << endl
         << "                                in the personalized graph (may repeat)" << endl
         << "      --sampling-preset STR     use this haplotype sampling preset" << endl
         << "                                " << Recombinator::Parameters::preset_list(" / ") << endl
         << "      --num-haplotypes N        override the number of sampled haplotypes" << endl
         << "      --no-diploid-sampling     turn off downsampling candidates to best diploid" << endl;

    cerr << "alternate graphs:" << endl
         << "  -x, --xg-name FILE            map to this graph (if no -Z / -g)," << endl
         << "                                or use this graph for HTSLib output" << endl
         << "  -g, --graph-name FILE         map to this GBWTGraph (if no -Z)" << endl
         << "  -H, --gbwt-name FILE          use this GBWT index (when mapping to -x / -g)" << endl;

    cerr << "output options:" << endl
         << "  -N, --sample NAME             add this sample name" << endl
         << "  -R, --read-group NAME         add this read group" << endl
         << "  -o, --output-format NAME      write the alignments to standard output in" << endl
         << "                                NAME format [gam]" << endl
         << "                                {gam / gaf / json / tsv / SAM / BAM / CRAM} " << endl
         << "  -O, --output-file FILE        write the alignments to FILE instead of standard" << endl
         << "                                output. File must have a supported extension." << endl
         << "                                {gam / gaf / json / tsv / sam / bam / cram}" << endl
         << "                                (may repeat, one file per format)" << endl
         << "      --ref-paths FILE          ordered list of paths in the graph, one per line" << endl
         << "                                or HTSlib .dict, for HTSLib @SQ headers" << endl
         << "      --ref-name NAME           name of reference in the graph for HTSlib output" << endl
         << "      --named-coordinates       make GAM/GAF output in named-segment (GFA) space" << endl;
    if (full_help) {
        cerr << "      --add-graph-aln           annotate linear formats with graph alignment" << endl
             << "      --left-align              attempt to left-align indels in linear formats" << endl
             << "                                in the GR tag as a cs-style difference string" << endl
             << "      --off-ref-position        annotate off-reference mappings in HTSLib output" << endl
             << "                                with the nearest reference position in NR tag" << endl
             << "  -n, --discard                 discard all output alignments (for profiling)" << endl
             << "      --report-name FILE        write a TSV of output files and mapping speed" << endl
             << "      --show-work               log how the mapper comes to its conclusions" << endl
             << "                                about mapping locations (use one read at a time)" << endl
             << endl
             << "Setting values for many options can be provided as ranges in the format" << endl
             << "start[:end[:step]], with end being inclusive. This maps the reads for each"
             << "combination of values, to files with the settings added before the extension." << endl;
             
    }

    if (full_help) {
        cerr << "Giraffe parameters:" << endl
             << "  -E, --rec-mode                activate recombination-aware mode" << endl
             << "      --no-rec-mode             deactivate recombination-aware mode" << endl
             << "  -A, --rescue-algorithm NAME   use this rescue algorithm [dozeu]" << endl
             << "                                {none / dozeu / gssw}" << endl
             << "      --fragment-mean FLOAT     force fragment length distribution to have this" << endl
             << "                                mean (requires --fragment-stdev)" << endl
             << "      --fragment-stdev FLOAT    force fragment length distribution to have this" << endl
             << "                                standard deviation (requires --fragment-mean)" << endl
             << "      --set-refpos              set refpos field on reads" << endl
             << "                                to reference path positions they visit" << endl
             << "      --track-provenance        track how internal intermediate alignment" << endl
             << "                                candidates were arrived at" << endl
             << "      --track-correctness       track if internal intermediate alignment" << endl
             << "                                candidates are correct" << endl
             << "                                (implies --track-provenance)" << endl
             << "      --track-position          coarsely track linear reference positions of" << endl
             << "                                good intermediate alignment candidates" << endl
             << "                                (implies --track-provenance)" << endl
             << "      --haplotype-positions     index all haplotypes for position reporting" << endl;
             

        auto helps = parser.get_help();
        print_table(helps, cerr);
    }
}

//----------------------------------------------------------------------------

int vg::subcommand::run_giraffe(int argc, char** argv, GiraffeCommand command) {

    if (command == GiraffeCommand::SAFARI) {
        logger = Logger("vg safari");
    }

    std::chrono::time_point<std::chrono::system_clock> launch = std::chrono::system_clock::now();

    // For haplotype sampling.
    gbwt::Verbosity::set(gbwt::Verbosity::SILENT);

    // Set up to parse options
    std::unique_ptr<GroupedOptionGroup> parser = get_options(command);

    constexpr int OPT_REPORT_NAME = 1001;
    constexpr int OPT_SET_REFPOS = 1002;
    constexpr int OPT_FRAGMENT_MEAN = 1003;
    constexpr int OPT_FRAGMENT_STDEV = 1004;
    constexpr int OPT_REF_PATHS = 1005;
    constexpr int OPT_REF_NAME = 1006;
    constexpr int OPT_NAMED_COORDINATES = 1011;
    constexpr int OPT_ADD_GRAPH_ALIGNMENT = 1012;
    constexpr int OPT_COMMENTS_AS_TAGS = 1013;
    constexpr int OPT_OFF_REF_POSITION = 1014;
    constexpr int OPT_LEFT_ALIGN = 1015;
    constexpr int OPT_NO_REC_MODE = 1016;
    constexpr int OPT_HAPLOTYPE_NAME = 1100;

    constexpr int OPT_KFF_NAME = 1101;
    constexpr int OPT_INDEX_BASENAME = 1102;
    constexpr int OPT_SET_REFERENCE = 1103;
    constexpr int OPT_HAPLOTYPE_SAMPLING = 1104;
    constexpr int OPT_SAMPLING_PRESET = 1105;
    constexpr int OPT_NUM_HAPLOTYPES = 1106;
    constexpr int OPT_NO_DIPLOID_SAMPLING = 1107;

    constexpr int OPT_TRACK_PROVENANCE = 1201;
    constexpr int OPT_TRACK_CORRECTNESS = 1202;
    constexpr int OPT_TRACK_POSITION = 1203;
    constexpr int OPT_HAPLOTYPE_POSITIONS = 1204;
    constexpr int OPT_SHOW_WORK = 1205;

    constexpr int OPT_DEAM_5P = 1301;
    constexpr int OPT_DEAM_3P = 1302;



    // initialize parameters with their default options
    
    // This holds and manages finding our indexes.
    IndexRegistry registry = VGIndexes::get_vg_index_registry();

    // Indexes provided to IndexRegistry in the arguments. We do not apply them
    // immediately, because we may want to do haplotype sampling. We need them
    // indexed for lookup. We only support one file per index (FASTQs get
    // handled separately).
    std::unordered_map<string, string> provided_indexes;
    string index_basename_guess, index_basename;

    // For haplotype sampling.
    string kff_filename;
    bool haplotype_sampling_flag = false;
    gbwtgraph::sample_name_set reference_samples;

    string report_name;
    bool show_progress = false;
    
    // Main Giraffe program options struct
    // Not really initialized until after we load all the indexes though...
    GiraffeMainOptions main_options;
    // What GAM should we realign?
    string gam_filename;
    // What FASTQs should we align.
    // Multiple FASTQs are interpreted as paired.
    string fastq_filename_1;
    string fastq_filename_2;
    // Is the input interleaved/are we in paired-end mode?
    bool interleaved = false;
    // True if fastq_filename_2 or interleaved is set.
    bool paired = false;
    // True if the FASTQ's name line comments are SAM-style tags that we want to preserve
    bool comments_as_tags = false;
    string param_preset = "default";
    // Attempt up to this many rescues of reads with no pairs
    bool forced_rescue_attempts = false;
    // Which rescue algorithm do we use?
    MinimizerMapper::RescueAlgorithm rescue_algorithm = MinimizerMapper::rescue_dozeu;
    //Did we force the fragment length distribution?
    bool forced_mean = false;
    //And if so what is it?
    double fragment_mean = 0.0;
    bool forced_stdev = false;
    double fragment_stdev = 0.0;
    // How many pairs should we be willing to buffer before giving up on fragment length estimation?
    size_t MAX_BUFFERED_PAIRS = 100000;
    // What sample name if any should we apply?
    string sample_name;
    // What read group if any should we apply?
    string read_group;
    // Should we set the alignment refpos fields?
    bool set_refpos = MinimizerMapper::default_set_refpos;
    // Should we track candidate provenance?
    bool track_provenance = MinimizerMapper::default_track_provenance;
    // Should we track candidate correctness?
    bool track_correctness = MinimizerMapper::default_track_correctness;
    // Should we track candidate position?
    bool track_position = MinimizerMapper::default_track_position;
    // Should we log our mapping decision making?
    bool show_work = MinimizerMapper::default_show_work;
    // Should we index all haplotypes for more informative logs and dumps?
    bool haplotype_positions = MinimizerMapper::default_haplotype_positions;
    // TODO: We could also add machinery to index particular haplotypes for
    // debugging using positions on them.
    
    // Should we throw out our alignments instead of outputting them?
    bool discard_alignments = false;
    
    // Chain all the ranges and get a function that loops over all combinations.
    auto for_each_combo = parser->get_iterator();
    

    // Format for alignment output to standard output, if set.
    std::optional<std::string> output_format;
    // Files to write alignments to instead of standard output.
    std::vector<std::string> output_file_names;
    // Formats for alignment output.
    std::set<std::string> output_formats = { "GAM", "GAF", "JSON", "TSV", "SAM", "BAM", "CRAM" };

    // For HTSlib formats, where do we get sequence header info?
    std::string ref_paths_name;
    // What assemblies shoudl we use when autodetecting reference paths?
    std::unordered_set<std::string> reference_assembly_names;
    // When surjecting, should we annotate the reads with the graph alignment?
    bool add_graph_alignment = false;

    // When surjecting, should we attempt to left-align relative to the reference?
    bool left_align = false;
    
    // When surjecting, should we annotate the off-reference reads with the nearest reference position?
    bool annotate_off_ref_position = false;

    // For GAM format, should we report in named-segment space instead of node ID space?
    bool named_coordinates = false;

    // Are we mapping long reads or short reads? According to the parameter preset
    bool map_long_reads = false;
    
    // User-provided option for whether to do recombination-aware mapping. 
    //
    // If true, use a minimizer index with paths in the payloads, and do
    // recombination-aware chaining. If false, use minimizer-only payloads and
    // don't do recombination-aware chaining.
    std::optional<bool> rec_mode;

    // Deamination profiles of the 5' and 3' ends of the fragments, for vg safari.
    std::string five_prime_profile;
    std::string three_prime_profile;

    // Map algorithm names to rescue algorithms
    std::map<std::string, MinimizerMapper::RescueAlgorithm> rescue_algorithms = {
        { "none", MinimizerMapper::rescue_none },
        { "dozeu", MinimizerMapper::rescue_dozeu },
        { "gssw", MinimizerMapper::rescue_gssw },
    };
    std::map<MinimizerMapper::RescueAlgorithm, std::string> algorithm_names =  {
        { MinimizerMapper::rescue_none, "none" },
        { MinimizerMapper::rescue_dozeu, "dozeu" },
        { MinimizerMapper::rescue_gssw, "gssw" },
    };
    //TODO: Right now there can be two versions of the distance index. This ensures that the correct minimizer type gets built

    std::map<std::string, Preset> presets = make_giraffe_presets(command);

    std::vector<struct option> long_options =
    {
        {"help", no_argument, 0, 'h'},
        {"gbz-name", required_argument, 0, 'Z'},
        {"xg-name", required_argument, 0, 'x'},
        {"graph-name", required_argument, 0, 'g'},
        {"gbwt-name", required_argument, 0, 'H'},
        {"minimizer-name", required_argument, 0, 'm'},
        {"zipcode-name", required_argument, 0, 'z'},
        {"dist-name", required_argument, 0, 'd'},
        {"progress", no_argument, 0, 'p'},
        {"index-basename", required_argument, 0, OPT_INDEX_BASENAME},
        {"haplotype-sampling", no_argument, 0, OPT_HAPLOTYPE_SAMPLING},
        {"haplotype-name", required_argument, 0, OPT_HAPLOTYPE_NAME},
        {"kff-name", required_argument, 0, OPT_KFF_NAME},
        {"set-reference", required_argument, 0, OPT_SET_REFERENCE},
        {"sampling-preset", required_argument, 0, OPT_SAMPLING_PRESET},
        {"num-haplotypes", required_argument, 0, OPT_NUM_HAPLOTYPES},
        {"no-diploid-sampling", no_argument, 0, OPT_NO_DIPLOID_SAMPLING},
        {"gam-in", required_argument, 0, 'G'},
        {"fastq-in", required_argument, 0, 'f'},
        {"interleaved", no_argument, 0, 'i'},
        {"comments-as-tags", no_argument, 0, OPT_COMMENTS_AS_TAGS},
        {"sample", required_argument, 0, 'N'},
        {"read-group", required_argument, 0, 'R'},
        {"output-format", required_argument, 0, 'o'},
        {"ref-paths", required_argument, 0, OPT_REF_PATHS},
        {"ref-name", required_argument, 0, OPT_REF_NAME},
        {"add-graph-aln", no_argument, 0, OPT_ADD_GRAPH_ALIGNMENT},
        {"off-ref-position", no_argument, 0, OPT_OFF_REF_POSITION},
        {"left-align", no_argument, 0, OPT_LEFT_ALIGN},
        {"named-coordinates", no_argument, 0, OPT_NAMED_COORDINATES},
        {"output-file", required_argument, 0, 'O'},
        {"discard", no_argument, 0, 'n'},
        {"report-name", required_argument, 0, OPT_REPORT_NAME},
        {"parameter-preset", required_argument, 0, 'b'},
        {"rec-mode", no_argument, 0, 'E'},
        {"no-rec-mode", no_argument, 0, OPT_NO_REC_MODE},
        {"rescue-algorithm", required_argument, 0, 'A'},
        {"fragment-mean", required_argument, 0, OPT_FRAGMENT_MEAN },
        {"fragment-stdev", required_argument, 0, OPT_FRAGMENT_STDEV },
        {"set-refpos", no_argument, 0, OPT_SET_REFPOS},
        {"track-provenance", no_argument, 0, OPT_TRACK_PROVENANCE},
        {"track-correctness", no_argument, 0, OPT_TRACK_CORRECTNESS},
        {"track-position", no_argument, 0, OPT_TRACK_POSITION},
        {"haplotype-positions", no_argument, 0, OPT_HAPLOTYPE_POSITIONS},
        {"show-work", no_argument, 0, OPT_SHOW_WORK},
        {"threads", required_argument, 0, 't'},
        {"rymer-name", required_argument, 0, 'q'},
        {"deam-5p", required_argument, 0, OPT_DEAM_5P},
        {"deam-3p", required_argument, 0, OPT_DEAM_3P},
    };
    parser->make_long_options(long_options);
    long_options.push_back({0, 0, 0, 0});
    
    std::string short_options = "h?Z:x:g:H:m:z:d:pG:f:iN:R:o:O:nb:t:A:Eq:";
    parser->make_short_options(short_options);

    // Apply a parameter preset: its values sit under any actually-parsed
    // values, so the order of processing doesn't matter.
    bool preset_named = false;
    auto use_preset = [&](const std::string& name) {
        param_preset = name;
        auto found = presets.find(param_preset);
        if (found == presets.end()) {
            // Complain this isn't a preset.
            logger.error() << "invalid parameter preset: " << param_preset << std::endl;
        } else {
            found->second.apply(*parser);
        }
        if (giraffe_preset_maps_long_reads(param_preset)) {
            map_long_reads = true;
        }
        // TODO: We would have to move all haplotype sampling options
        // to option groups to include them in parameter presets.
        if (param_preset == "hifi") {
            apply_haplotype_sampling_preset("hifi", logger);
        } else if (param_preset == "r10") {
            apply_haplotype_sampling_preset("ont", logger);
        }
    };

    // Refuse an option that only vg safari has.
    auto require_safari = [&](const char* option) {
        if (command != GiraffeCommand::SAFARI) {
            logger.error() << option << " is an option of vg safari" << std::endl;
        }
    };

    if (argc == 2) {
        help_giraffe(argv, *parser, presets, false, command);
        return 1;
    }

    int c;
    optind = 2; // force optind past command positional argument
    while (true) {
        

        int option_index = 0;
        c = getopt_long (argc, argv, short_options.c_str(),
                         &long_options[0], &option_index);


        // Detect the end of the options.
        if (c == -1)
            break;
            
        if (parser->parse(c, optarg)) {
            // Parser took care of it
            continue;
        }

        // Otherwise handle it manually
        switch (c)
        {
            case 'Z':
                // All provided_indexes are later validated
                // with require_exists()
                provided_indexes.emplace("GBZ", optarg);

                // If we have a GBZ we probably want to use its name as the base name.
                index_basename_guess = strip_suffixes(std::string(optarg), { ".gbz", ".giraffe" });

                break;

            case 'x':
                provided_indexes.emplace("XG", optarg);
                
                // If we have an XG we probably want to use its name as the base name.
                index_basename_guess = split_ext(optarg).first;
                
                break;

            case 'g':
                provided_indexes.emplace("GBWTGraph", optarg);
                
                // If we have a GBWTGraph we probably want to use its name as the base name.
                index_basename_guess = split_ext(optarg).first;
                
                break;

            case 'H':
                provided_indexes.emplace("Giraffe GBWT", optarg);
                break;
                
            case 'm':
                provided_indexes.emplace("Long Read Minimizers", optarg);
                provided_indexes.emplace("Short Read Minimizers", optarg);
                break;
                
            case 'z':
                provided_indexes.emplace("Long Read Zipcodes", optarg);
                provided_indexes.emplace("Short Read Zipcodes", optarg);
                break;
            case 'q':
                require_safari("--rymer-name");
                provided_indexes.emplace("RYmer Index", optarg);
                break;

            case OPT_DEAM_5P:
                require_safari("--deam-5p");
                five_prime_profile = require_exists(logger, optarg);
                break;

            case OPT_DEAM_3P:
                require_safari("--deam-3p");
                three_prime_profile = require_exists(logger, optarg);
                break;

            case 'd':
                provided_indexes.emplace("Giraffe Distance Index", optarg);
                break;

            case 'p':
                show_progress = true;
                break;

            case OPT_INDEX_BASENAME:
                index_basename = optarg;
                break;

            case OPT_HAPLOTYPE_SAMPLING:
                haplotype_sampling_flag = true;
                break;

            case OPT_HAPLOTYPE_NAME:
                provided_indexes.emplace("Haplotype Index", optarg);
                break;

            case OPT_KFF_NAME:
                // We need to provide the KFF with sample scope if we provide
                // it, but we're not sure of the sample name yet.
                kff_filename = require_exists(logger, optarg);
                break;

            case OPT_SET_REFERENCE:
                reference_samples.insert(optarg);
                break;

            case OPT_SAMPLING_PRESET:
                apply_haplotype_sampling_preset(optarg, logger);
                break;

            case OPT_NUM_HAPLOTYPES:
                IndexingParameters::haplotype_sampling_num_haplotypes = parse<size_t>(optarg);
                if (IndexingParameters::haplotype_sampling_num_haplotypes == 0) {
                    logger.error() << "number of haplotypes cannot be 0" << std::endl;
                }
                break;

            case OPT_NO_DIPLOID_SAMPLING:
                IndexingParameters::haplotype_sampling_diploid = false;
                break;

            case 'G':
                gam_filename = require_exists(logger, optarg);
                break;
            
            case 'f':
                assign_fastq_files(logger, optarg, fastq_filename_1, fastq_filename_2);
                if (!fastq_filename_2.empty()) {
                    paired = true;
                }
                break;

            case 'i':
                interleaved = true;
                paired = true;
                break;
                
            case OPT_COMMENTS_AS_TAGS:
                comments_as_tags = true;
                break;
                
            case 'N':
                sample_name = optarg;
                break;
                
            case 'R':
                read_group = optarg;
                break;

            case 'o':
                output_format = vg::toUppercase(optarg);
                break;
                
            case OPT_REF_PATHS:
                ref_paths_name = optarg;
                break;

            case OPT_REF_NAME:
                reference_assembly_names.insert(optarg);
                break;

            case OPT_NAMED_COORDINATES:
                named_coordinates = true;
                break;

            case 'O':
                output_file_names.push_back(optarg);
                break;
                
            case OPT_ADD_GRAPH_ALIGNMENT:
                add_graph_alignment = true;
                break;
                
            case OPT_OFF_REF_POSITION:
                annotate_off_ref_position = true;
                break;
                
            case OPT_LEFT_ALIGN:
                left_align = true;
                break;
                
            case 'n':
                discard_alignments = true;
                break;
                

            case OPT_REPORT_NAME:
                report_name = ensure_writable(logger, optarg);
                break;

            case 'b':
                use_preset(optarg);
                preset_named = true;
                break;
            case 'E':
                rec_mode = true;
                break;
            case OPT_NO_REC_MODE:
                rec_mode = false;
                break;
            case 'A':
                {
                    std::string algo_name = optarg;
                    for (char& c : algo_name) {
                        c = std::tolower(c);
                    }
                    auto iter = rescue_algorithms.find(algo_name);
                    if (iter == rescue_algorithms.end()) {
                        logger.error() << "Invalid rescue algorithm: " << algo_name << std::endl;
                    }
                    rescue_algorithm = iter->second;
                }
                break;

            case OPT_FRAGMENT_MEAN:
                forced_mean = true;
                fragment_mean = parse<double>(optarg);
                break;

            case OPT_FRAGMENT_STDEV:
                forced_stdev = true;
                fragment_stdev = parse<double>(optarg);
                break;

            case OPT_SET_REFPOS:
                set_refpos = true;
                break;

            case OPT_TRACK_PROVENANCE:
                track_provenance = true;
                break;
            
            case OPT_TRACK_CORRECTNESS:
                track_provenance = true;
                track_correctness = true;
                break;

            case OPT_TRACK_POSITION:
                track_provenance = true;
                track_position = true;
                break;

            case OPT_HAPLOTYPE_POSITIONS:
                haplotype_positions = true;
                break;
                
            case OPT_SHOW_WORK:
                show_work = true;
                // Also turn on saving explanations
                Explainer::save_explanations = true;
                break;
                
            case 't':
                set_thread_count(logger, optarg);
                break;
                
            case 'h':
            case '?':
            default:
                help_giraffe(argv, *parser, presets, true, command);
                exit(1);
                break;
        }
    }

    if (command == GiraffeCommand::SAFARI) {
        if (!preset_named) {
            // vg safari has its own default preset.
            use_preset("safari");
        }
        if (five_prime_profile.empty() || three_prime_profile.empty()) {
            logger.error() << "deamination profiles for both ends are required "
                           << "(--deam-5p and --deam-3p)" << std::endl;
        }
    }

    // Get positional arguments before validating user intent
    if (have_input_file(optind, argc, argv)) {
        // Must be the FASTA, but check.
        
        string fasta_filename = get_input_file_name(optind, argc, argv);
        
        auto fasta_parts = split_ext(fasta_filename);
        if (fasta_parts.second == "gz") {
            fasta_parts = split_ext(fasta_parts.first);
        }
        if (fasta_parts.second != "fa" && fasta_parts.second != "fasta" && fasta_parts.second != "fna") {
            logger.error() << "FASTA file " << fasta_filename 
                           << " is not named like a FASTA" << std::endl;
        }
        
        provided_indexes.emplace("Reference FASTA", fasta_filename);
        // Everything else should be named like the FASTA by default. This is a
        // better guess than the other siurces.
        index_basename_guess = fasta_parts.first;
        
        if (have_input_file(optind, argc, argv)) {
            // Next one must be VCF, but check.
            // TODO: Unify with FASTA check?
            
            string vcf_filename = get_input_file_name(optind, argc, argv);
            
            auto vcf_parts = split_ext(vcf_filename);
            if (vcf_parts.second == "gz") {
                vcf_parts = split_ext(vcf_parts.first);
            }
            if (vcf_parts.second != "vcf") {
                logger.error() << "VCF file " << vcf_filename 
                               << " is not named like a VCF" << std::endl;
            }
            
            // Determine if it is phased or not
            string file_type = IndexRegistry::vcf_is_phased(vcf_filename) ? "VCF w/ Phasing" : "VCF";
            
            // Feed it to the index registry to maybe use
            provided_indexes.emplace(file_type, vcf_filename);
        }
    }

    if (index_basename.empty()) {
        // Try to pick an index basename now
        index_basename = index_basename_guess;
    }

    // If we don't want rescue, let the user see we don't try it.
    if (parser->get_option_value<size_t>("rescue-attempts") == 0 || rescue_algorithm == MinimizerMapper::rescue_none) {
        // Replace any parsed values
        parser->set_option_value<size_t>("rescue-attempts", 0);
        rescue_algorithm = MinimizerMapper::rescue_none;
    }
    
    // Now all the arguments are parsed, so see if they make sense

    for (const auto& type_and_filename : provided_indexes) {
        require_exists(logger, type_and_filename.second);
    }
    
    if (output_format && !output_file_names.empty()) {
        logger.error() << "-o/--output-format only applies to standard output."
                       << " Format for -O/--output-file is autodetected from the extension."
                       << std::endl;
    }
    if (discard_alignments && !output_file_names.empty()) {
        logger.error() << "Cannot discard alignments (-n) and also write them "
                       << "to -O/--output-file." << std::endl;
    }

    // Map each output format to the file to write it to.
    std::unordered_map<std::string, std::string> output_files;
    if (output_file_names.empty()) {
        std::string format = output_format.value_or("GAM");
        if (output_formats.find(format) == output_formats.end()) {
            logger.error() << "Invalid output format: " << format << std::endl;
        }
        output_files.emplace(format, "-");
    }
    for (const std::string& file_name : output_file_names) {
        std::string format = vg::toUppercase(split_ext(file_name).second);
        if (output_formats.find(format) == output_formats.end()) {
            logger.error() << "Output file " << file_name << " must have an alignment format as its extension: "
                           << join_delim(std::vector<std::string>(output_formats.begin(), output_formats.end()), ' ')
                           << std::endl;
        }
        auto found = output_files.find(format);
        if (found != output_files.end()) {
            // It's convenient for us to have one file per format, and the user
            // probably wouldn't try to generate the same file twice on
            // purpose.
            logger.error() << "Command line asked for " << format << " in both " << found->second
                           << " and " << file_name << ". Probably only one was really intended."<< std::endl;
        }
        output_files.emplace_hint(found, format, file_name);
    }

    // Decide if we are outputting to an htslib format, and so need to surject.
    bool hts_output = output_files.count("SAM") || output_files.count("BAM") || output_files.count("CRAM");
    
    if (!ref_paths_name.empty() && !hts_output) {
        logger.warn() << "Reference path file (--ref-paths) is only used "
                      << "when writing SAM, BAM, or CRAM." << std::endl;
    }
    if (!reference_assembly_names.empty() && !hts_output) {
        logger.warn() << "Reference assembly names (--ref-name) are only used "
                      << "when writing SAM, BAM, or CRAM." << std::endl;
    }
    
    if (interleaved && !fastq_filename_2.empty()) {
        logger.error() << "Cannot designate both interleaved paired ends (-i) "
                       << "and separate paired end file (-f)." << std::endl;
    }

    if (!fastq_filename_1.empty() && !gam_filename.empty()) {
        logger.error() << "Cannot designate both FASTQ input (-f) and GAM input (-G) in same run." << std::endl;
    }
    
    if (have_input_file(optind, argc, argv)) {
        // TODO: work out how to interpret additional files as reads.
        logger.error() << "Extraneous input file: " << get_input_file_name(optind, argc, argv) << std::endl;
    }

    if ((forced_mean && ! forced_stdev) || (!forced_mean && forced_stdev)) {
        logger.warn() << "Both a mean and standard deviation must be specified "
                      << "for the fragment length distribution. "
                      << "Detecting fragment length distribution automatically" << std::endl;
        forced_mean = false;
        forced_stdev = false;
        fragment_mean = 0.0;
        fragment_stdev = 0.0;
    }
    if ((forced_mean || forced_stdev || forced_rescue_attempts) && (!paired)) {
        logger.warn() << "Attempting to set paired-end parameters but running in single-end mode" << std::endl;
    }

    if (parser->get_option_value<bool>("align-from-chains") && paired) {
        // TODO: Implement chaining for paired-end alignment
        logger.error() << "Paired-end alignment is not yet implemented "
                       << "for --align-from-chains or chaining-based presets" << std::endl;
    }
    if (rec_mode.has_value() && rec_mode.value() && !map_long_reads) {
        // The user has specifically asked fro recombination-aware mapping on short reads, which isn't available.
        // TODO: Get a better idea of if reads are long.
        logger.error() << "Recombination-aware mode cannot be used with short reads yet." << endl;
    }

    // TODO: We don't have an O(1) way to find out if we are going to visit multiple parameter combinations.
    size_t combinations = 0;
    for_each_combo([&]() {
        ++combinations;
    });
    if (combinations > 1) {
        logger.info() << "Going to run " << combinations << " parameter combinations" << std::endl;
    }
    if (combinations == 1) {
        // We're going to use the actual filenames specified on the command
        // line, so make sure we can write to them before loading the indexes.
        for (const std::string& file_name : output_file_names) {
            if (file_name != "-") {
                // We're unusual in using "-" to represent standard output;
                // usually it represents standard input, so the checker thinks
                // it can't be writable.
                ensure_writable(logger, file_name);
            }
        }
    }
    
    // Use all the provided indexes
    for (auto& index : provided_indexes) {
        registry.provide(index.first, index.second);
    }

    // Haplotype sampling is active when explicitly requested (--haplotype-sampling)
    // or when either --haplotype-name or --kff-name is given.
    // Otherwise we'd always sample when we had reads available.
    bool haplotype_sampling = haplotype_sampling_flag || provided_indexes.count("Haplotype Index") || !kff_filename.empty();

    string sample_scope;
    if (haplotype_sampling) {

        // Determine sample scope so we can incorporate it into the
        // index basename; downstream indexes (dist, min) will then be
        // scoped to the sample.
        sample_scope = sample_name;
        if (sample_scope.empty()) {
            if (!kff_filename.empty()) {
                sample_scope = file_base_name(kff_filename);
                if (show_progress) {
                    logger.info() << "Guessing from " << kff_filename
                                  << " that sample name is " << sample_scope << std::endl;
                }
            } else if (!fastq_filename_1.empty()) {
                // Strip .gz then use file_base_name to strip .fq/.fastq, since
                // strip_suffixes stops at the first one that's not there.
                sample_scope = file_base_name(strip_suffixes(fastq_filename_1, {".gz"}));
                if (show_progress) {
                    logger.info() << "Guessing from " << fastq_filename_1
                                  << " that sample name is " << sample_scope << std::endl;
                }
            } else {
                logger.error() << "Unable to determine a sample name for haplotype sampling; provide --sample" << endl;
            }
        }
        if (sample_scope == "giraffe") {
            logger.warn() << "Using \"giraffe\" as a sample name may lead to filename collisions." << std::endl;
        }

        // Pass parameters not directly provided in option parsers to the
        // recipes through IndexingParameters.
        IndexingParameters::haplotype_sampling_reference_samples = reference_samples;
        
        if (kff_filename.empty() && fastq_filename_1.empty()) {
            // TODO: Eventually learn to kmer count from GAM
            logger.error() << "Cannot do haplotype sampling without kmer counts (--kff-name) or FASTQ input (--fastq-in/-f)" << std::endl; 
        }

        if (!kff_filename.empty()) {
            registry.provide("KFF Kmer Counts", kff_filename, {{"sample", sample_scope}});
        }
        if (!fastq_filename_1.empty()) {
            // If FASTQs are available, send those and we will do haplotype sampling.
            vector<string> fastqs = {fastq_filename_1};
            if (!fastq_filename_2.empty()) {
                fastqs.push_back(fastq_filename_2);
            }
            // Provide the FASTQs to the index registry, but mark everything
            // derived from them as being scoped to the particular sample.
            registry.provide("FASTQ", fastqs, {{"sample", sample_scope}});
        }
        
        
        if (!index_basename.empty()) {
            // We have some idea where indexes might be, so guess them.
            if (!registry.available("Top Level Chain Distance Index")) {
                // Look for base GBZ distance index
                string tcdist_candidate = index_basename + ".tcdist";
                string dist_candidate = index_basename + ".dist";
                if (file_exists(tcdist_candidate)) {
                    registry.provide("Top Level Chain Distance Index", tcdist_candidate);
                } else if (file_exists(dist_candidate)) {
                    // Provide it as a top level chain index even though it has more stuff
                    registry.provide("Top Level Chain Distance Index", dist_candidate);
                }
            }
            
            if (!registry.available("Haplotype Index")) {
                // Look for hapl index
                string hapl_candidate = index_basename + ".hapl";
                if (file_exists(hapl_candidate)) {
                    registry.provide("Haplotype Index", hapl_candidate);
                }
            }

            if (!registry.available("r Index")) {
                // Look for r index
                string r_candidate = index_basename + ".ri";
                if (file_exists(r_candidate)) {
                    registry.provide("r Index", r_candidate);
                }
            }
        }

    }
    
    if (!index_basename.empty()) {
        // Use the basename we've determined for generated indexes
        registry.set_prefix(index_basename);
    }

    // The IndexRegistry doesn't try to infer index files based on the
    // basename, so do that here. We can have multiple extension options that
    // we try in order of priority.
    // When found, the index is removed from this map.
    unordered_map<string, vector<string>> indexes_and_extensions = {
        {"Giraffe GBZ", {"giraffe.gbz", "gbz"}},
        {"XG", {"xg"}},
        {"Giraffe GBWT", {"gbwt"}},
        {"GBWTGraph", {"gg"}},
        {"Giraffe Distance Index", {"dist"}}
    };
    if (map_long_reads) {
        indexes_and_extensions.emplace(std::string("Long Read Minimizers"), std::vector<std::string>({"longread.path.min", "longread.withzip.min", "path.min", "withzip.min", "min"}));
        indexes_and_extensions.emplace(std::string("Long Read Zipcodes"), std::vector<std::string>({"longread.path.zipcodes", "longread.zipcodes", "path.zipcodes", "zipcodes"}));
    } else {
        indexes_and_extensions.emplace(std::string("Short Read Minimizers"), std::vector<std::string>({"shortread.withzip.min","withzip.min", "min"}));
        indexes_and_extensions.emplace(std::string("Short Read Zipcodes"), std::vector<std::string>({"shortread.zipcodes", "zipcodes"}));
    }

    if (command == GiraffeCommand::SAFARI) {
        indexes_and_extensions.emplace(std::string("RYmer Index"), std::vector<std::string>({"ry"}));
    }

    if (!haplotype_sampling && registry.available("GBZ")) {
        // If we're not doing haplotype sampling and we got a GBZ, it should really be the Giraffe GBZ.
        // Instead of relying on the alias rule, just provide it again.
        // TODO: This is a hack. But otherwise, we end up guessing the Giraffe
        // GBZ path and finding it at the GBZ path, which seems worse.
        registry.provide("Giraffe GBZ", registry.require("GBZ").at(0));
    }
    // TODO: What if you want to add a pre-made GBZ to an existing hap sampling
    // command line that already included a GBZ? We'd need a different option.
    
    for (auto& completed : registry.completed_indexes()) {
        // Drop anything we already got from the list
        indexes_and_extensions.erase(completed);
    }
    for (auto index_and_extensions = indexes_and_extensions.begin(); index_and_extensions != indexes_and_extensions.end(); ) {
        // For each index type
        bool found = false;
        for (auto& extension : index_and_extensions->second) {
            // For each extension in priority order
            string inferred_filename = registry.get_prefix();
            if (haplotype_sampling) {
                // All these are sample-scoped if we're haplotype sampling.
                // TODO: Let index registry generate the filenames, which it knows how to do.
                inferred_filename += "." + sample_scope;
            }
            
            inferred_filename += "." + extension;
            if (file_exists(inferred_filename)) {
                // A file with the appropriate name exists and we can read it.
                // Report it because this may not be desired behavior.
                logger.info() << "Guessing that " << inferred_filename
                              << " is " << index_and_extensions->first << endl;
                std::map<std::string, std::string> scopes;
                if (haplotype_sampling) {
                    scopes.emplace("sample", sample_scope);
                }
                registry.provide(index_and_extensions->first, inferred_filename, scopes);
                found = true;
                // Skip other extension options for the index
                break;
            }
        }
        if (found) {
            // Erase this one and go to the next one.
            index_and_extensions = indexes_and_extensions.erase(index_and_extensions);
        } else {
            // Leave this one and go to the next one.
            ++index_and_extensions;
        }
    }

    //If we're making new zipcodes, we should rebuild the minimizers too
    if (!indexes_and_extensions.count(std::string("Long Read Minimizers")) && indexes_and_extensions.count(std::string("Long Read Zipcodes"))) {
        logger.info() << "Rebuilding minimizer index to include zipcodes" << endl;
        registry.reset(std::string("Long Read Minimizers"));
    } else if (indexes_and_extensions.count(std::string("Long Read Minimizers")) && !indexes_and_extensions.count(std::string("Long Read Zipcodes"))) {
        logger.info() << "Rebuilding zipcodes index to match new minimizers" << endl;
        registry.reset(std::string("Long Read Zipcodes"));
    } else if (!indexes_and_extensions.count(std::string("Short Read Minimizers")) && indexes_and_extensions.count(std::string("Short Read Zipcodes"))) {
        logger.info() << "Rebuilding minimizer index to include zipcodes" << endl;
        registry.reset(std::string("Short Read Minimizers"));
    } else if (indexes_and_extensions.count(std::string("Short Read Minimizers")) && !indexes_and_extensions.count(std::string("Short Read Zipcodes"))) {
        logger.info() << "Rebuilding zipcodes to match new minimizers" << endl;
        registry.reset(std::string("Short Read Zipcodes"));
    }

    // create in-memory objects
    
    // Don't try and use all the memory.
    // TODO: add memory options like autoindex?
    registry.set_target_memory_usage(IndexRegistry::get_system_memory() / 2);

    std::vector<std::string> index_targets;
    if (!map_long_reads) {
        index_targets = VGIndexes::get_default_short_giraffe_indexes();
    } else {
        index_targets = VGIndexes::get_default_long_giraffe_indexes();
    }
    if (command == GiraffeCommand::SAFARI) {
        index_targets.emplace_back("RYmer Index");
    }
#ifdef debug
    for (auto& needed : index_targets) {
        logger.info() << "Want index: " << needed << endl;
    }
#endif
    
    try {
        if (show_progress) {
            logger.info() << "Preparing Indexes" << endl;
        }
        registry.make_indexes(index_targets);
    }
    catch (InsufficientInputException ex) {
        logger.error() << "Input is not sufficient to create indexes\n" << ex.what() << endl;
    }
   
#ifdef debug
    for (auto& completed : registry.completed_indexes()) {
        logger.info() << "Have index: " << completed << endl;
        for (auto& filename : registry.require(completed)) {
            logger.info() << "\tAt: " << filename << endl;
        }
    }
#endif
    
    // Grab the minimizer index
    if (show_progress) {
        logger.info() << "Loading Minimizer Index" << endl;
    }
    IndexName minimizer_indexname;
    unique_ptr<gbwtgraph::DefaultMinimizerIndex> minimizer_index;
    if (map_long_reads) {
        // Use the long read minimizers
        minimizer_indexname = "Long Read Minimizers";
    } else {
        minimizer_indexname = "Short Read Minimizers";
    }
    if (!registry.predates("Giraffe Distance Index", minimizer_indexname)) {
        logger.error() << registry.require("Giraffe Distance Index").at(0) << " is newer than " << registry.require(minimizer_indexname).at(0) << " which depends on it" << std::endl;
    }
    minimizer_index = vg::io::VPKG::load_one<gbwtgraph::DefaultMinimizerIndex>(registry.require(minimizer_indexname).at(0));

    // Decide on recombination-aware mapping, and make sure we have a usable
    // minimizer index payload for it.
    bool use_rec_mode = giraffe_rec_mode(*minimizer_index, map_long_reads, rec_mode);

    // Load what vg safari's seed finding needs.
    unique_ptr<gbwtgraph::DefaultMinimizerIndex> rymer_index;
    unique_ptr<DeaminationProfile> deamination_profile;
    if (command == GiraffeCommand::SAFARI) {
        logger.info() << "If you use SAFARI in published work, please cite "
                      << vg::subcommand::SAFARI_SHORT_CITATION << endl;
        if (show_progress) {
            logger.info() << "Loading RYmer Index" << endl;
        }
        std::string rymer_filename = registry.require("RYmer Index").at(0);
        rymer_index = vg::io::VPKG::load_one<gbwtgraph::DefaultMinimizerIndex>(rymer_filename);
        if (!is_rymer_index(*rymer_index)) {
            logger.error() << rymer_filename << " is not an RYmer index; build one with vg rymer" << endl;
        }
        if (rymer_index->uses_syncmers() || minimizer_index->uses_syncmers()) {
            logger.error() << "finding seeds with RYmers needs minimizer indexes without syncmers" << endl;
        }
        if (rymer_index->k() != minimizer_index->k()) {
            logger.error() << "RYmer index " << rymer_filename << " has k-mers of length " << rymer_index->k()
                           << " but the minimizer index has k-mers of length " << minimizer_index->k()
                           << "; rebuild it with vg rymer -k " << minimizer_index->k() << endl;
        }
        try {
            deamination_profile = std::make_unique<DeaminationProfile>(five_prime_profile, three_prime_profile);
        } catch (const std::runtime_error& e) {
            logger.error() << e.what() << endl;
        }
    }
    
    // Grab the zipcodes
    if (show_progress) {
        logger.info() << "Loading Zipcodes" << endl;
    }
    IndexName oversized_zipcodes_indexname;
    ZipCodeCollection oversized_zipcodes;        
    if (map_long_reads) {
        oversized_zipcodes_indexname = "Long Read Zipcodes";
    } else {
        oversized_zipcodes_indexname = "Short Read Zipcodes";
    }
    if (!registry.predates("Giraffe Distance Index", oversized_zipcodes_indexname)) {
        logger.error() << registry.require("Giraffe Distance Index").at(0) << " is newer than " << registry.require(oversized_zipcodes_indexname).at(0) << " which depends on it" << std::endl;
    }
    ifstream zip_in (registry.require(oversized_zipcodes_indexname).at(0));
    oversized_zipcodes.deserialize(zip_in);
    zip_in.close();


    // Grab the GBZ
    if (show_progress) {
        logger.info() << "Loading GBZ" << endl;
    }
    auto gbz = vg::io::VPKG::load_one<gbwtgraph::GBZ>(registry.require("Giraffe GBZ").at(0));
    require_compatible_graphs(*gbz, "GBZ", *minimizer_index, "Minimizer Index");

    // Grab the distance index
    if (show_progress) {
        logger.info() << "Loading Distance Index" << endl;
    }
    // TODO: Now that we enforce that the minimizer and zipcodes files are
    // newer than the distance index, we really shouldn't modify it ourselves
    // by fixing any indirect pointers that may still be in it. So we should be
    // able to open the file read-only and map the file read-only here, which
    // in turn would solve problems with writable mappings being slow on shared
    // filesystems even when not being written. But the VPKG system doesn't
    // really support doing that, so we'd have to get the file descriptor
    // manually and deserialize() on it and close() it later.
    auto distance_index = vg::io::VPKG::load_one<SnarlDistanceIndex>(registry.require("Giraffe Distance Index").at(0));
    
    if (show_progress) {
        logger.info() << "Paging in Distance Index" << endl;
    }
    std::chrono::time_point<std::chrono::system_clock> preload_start = std::chrono::system_clock::now();
    // Make sure the distance index is paged in from disk.
    // This does a blocking load; a nonblocking hint to the kernel doesn't seem to help at all.
    distance_index->preload(true);
    std::chrono::time_point<std::chrono::system_clock> preload_end = std::chrono::system_clock::now();
    std::chrono::duration<double> di2_preload_seconds = preload_end - preload_start;
    
    // If we are tracking correctness, we will fill this in with a graph for
    // getting offsets along ref paths.
    PathPositionHandleGraph* path_position_graph = nullptr;
    // If we need an overlay for position lookup, we might be pointing into
    // this overlay. We want one that's good for reference path queries.
    bdsg::ReferencePathOverlayHelper overlay_helper;
    // And we might load an XG
    unique_ptr<PathHandleGraph> xg_graph;
    if (show_work || track_correctness || track_position || set_refpos || hts_output) {
        // Usually we will get our paths from the GBZ
        PathHandleGraph* base_graph = &gbz->graph;
        // But if an XG is around, and we don't need haplotype paths, we should
        // use that instead. Otherwise, it's not possible to provide paths when
        // using an old GBWT/GBZ that doesn't have them.
        if (registry.available("XG") && !haplotype_positions) {
            if (show_progress) {
                logger.info() << "Loading XG Graph" << endl;
            }
            xg_graph = vg::io::VPKG::load_one<PathHandleGraph>(registry.require("XG").at(0));
            base_graph = xg_graph.get();
        }

        // If we want to be able to spit out positions along haplotype paths,
        // for debugging, we need to index them for position queries.
        std::unordered_set<std::string> extra_indexed_paths;
        if (haplotype_positions) {
            base_graph->for_each_path_of_sense(PathSense::HAPLOTYPE, [&](const path_handle_t& path) {
                // Say every haplotype path is in the "extra" path set to
                // index, so we index everything.
                extra_indexed_paths.insert(base_graph->get_path_name(path));
            });
        }

    
        // Apply the overlay if needed.
        if (show_progress) {
            logger.info() << "Applying overlay" << endl;
        }
        path_position_graph = overlay_helper.apply(base_graph, extra_indexed_paths);
    }

    // Set up the mapper
    if (show_progress) {
        logger.info() << "Initializing MinimizerMapper" << endl;
    }
    unique_ptr<MinimizerMapper> minimizer_mapper_ptr;
    crash_unless(minimizer_index);
    minimizer_mapper_ptr = std::make_unique<MinimizerMapper>(
        gbz->graph, *minimizer_index, distance_index.get(),
        &oversized_zipcodes, path_position_graph
    );
    MinimizerMapper& minimizer_mapper = *minimizer_mapper_ptr;
    // The source of stand-in k-mers for the mapper, for vg safari. Its
    // settings can vary between combinations of options.
    unique_ptr<RymerSeedRescue> seed_rescue;
    if (forced_mean && forced_stdev) {
        minimizer_mapper.force_fragment_length_distr(fragment_mean, fragment_stdev);
    }
    
    std::chrono::time_point<std::chrono::system_clock> init = std::chrono::system_clock::now();
    std::chrono::duration<double> init_seconds = init - launch;
    if (show_progress) {
        logger.info() << "Loading and initialization: "
                      << init_seconds.count() << " seconds" << endl;
        logger.info() << "Of which Distance Index paging: "
                      << di2_preload_seconds.count() << " seconds" << endl;
    }
    
    // Set up to write a report of mapping speed if requested, instead of just dumping to stderr.
    ofstream report;
    if (!report_name.empty()) {
        // Open the report
        report.open(report_name);
        // Add a header
        report << "#";
        for (const auto& format_and_file : output_files) {
            report << format_and_file.first << " file\t";
        }
        report << "reads/second/thread" << endl;
    }

    // We need to loop over all the ranges...
    for_each_combo([&]() {
    
        // Generate file names with the variable settings (if any) before the extension.
        std::unordered_map<std::string, std::string> tick_output_files;
        for (const auto& format_and_file : output_files) {
            std::string file_name = format_and_file.second;
            if (file_name != "-") {
                std::pair<std::string, std::string> parts = split_ext(file_name);
                std::stringstream name_stream;
                name_stream << parts.first;
                parser->print_options(name_stream, OptionFormat::SLUG);
                name_stream << "." << parts.second;
                file_name = name_stream.str();
                ensure_writable(logger, file_name);
            }
            tick_output_files.emplace(format_and_file.first, file_name);
        }
    
        if (show_progress) {
            if (discard_alignments) {
                logger.info() << "Discarding output alignments" << endl;
            } else {
                for (const auto& format_and_file : tick_output_files) {
                    logger.info() << "Mapping reads to \"" << format_and_file.second
                                  << "\" (" << format_and_file.first << ")" << endl;
                }
            }
        }

        // Show and apply all the parser-managed options
        if (show_progress) {
            parser->print_options(cerr);
        }
        set_up_giraffe_mapper(*parser, use_rec_mode, minimizer_mapper);
        parser->apply(main_options);
        if (rymer_index) {
            RymerSeedingOptions rymer_options;
            parser->apply(rymer_options);
            DamageModelParameters model;
            model.spurious_prior = rymer_options.spurious_prior;
            seed_rescue = std::make_unique<RymerSeedRescue>(*rymer_index, *deamination_profile,
                                                            rymer_options.posterior_threshold, model);
            minimizer_mapper.stand_in_kmers = [rescue = seed_rescue.get()](const Alignment& aln) {
                return rescue->stand_in_kmers(aln.sequence());
            };
        }

        // Make a line of JSON about our command line options.
        // We may embed it in the output file later.
        std::stringstream params_json;
        params_json << "{";
        parser->print_options(params_json, OptionFormat::JSON);
        
        // We make this helper to report flags we manage both places, to deduplicate code.
        auto report_flag = [&](const std::string& name, bool value) {
            if (value) {
                params_json << ",\"" << name << "\":true";
                if (show_progress) {
                    cerr << "--" << name << endl;
                }
            }
        };
        auto report_paired_flag = [&](const std::string& name, bool value) {
            if (value) {
                params_json << ",\"" << name << "\":" << (value ? "true" : "false");
                if (show_progress) {
                    cerr << "--" << (value ? "" : "no-") << name << endl;
                }
            }
        };
        auto report_number = [&](const std::string& name, size_t value) {
            params_json << ",\"" << name << "\":" << value;
            if (show_progress) {
                cerr << "--" << name << " " << value << endl;
            }
        };
        auto report_string = [&](const std::string& name, const std::string& value) {
            params_json << ",\"" << name << "\":\"" << value << "\"";
            if (show_progress) {
                cerr << "--" << name << " " << value << endl;
            }
        };

        report_flag("interleaved", interleaved);
        report_flag("add-graph-aln", add_graph_alignment);
        report_flag("off-ref-position", annotate_off_ref_position);
        report_flag("left-align", left_align);
        report_flag("set-refpos", set_refpos);
        minimizer_mapper.set_refpos = set_refpos;
        report_flag("track-provenance", track_provenance);
        minimizer_mapper.track_provenance = track_provenance;
        report_flag("track-correctness", track_correctness);
        minimizer_mapper.track_correctness = track_correctness;
        report_flag("track-position", track_position);
        minimizer_mapper.track_position = track_position;
        report_flag("haplotype-positions", haplotype_positions);
        minimizer_mapper.haplotype_positions = haplotype_positions;
        report_flag("show-work", show_work);
        minimizer_mapper.show_work = show_work;
        if (paired) {
            if (forced_mean) {
                report_number("fragment-mean", fragment_mean);
            }
            if (forced_stdev) {
                report_number("fragment-stdev", fragment_stdev);
            }
            report_string("rescue-algorithm", algorithm_names[rescue_algorithm]);
        }
        minimizer_mapper.rescue_algorithm = rescue_algorithm;
        report_paired_flag("rec-mode", use_rec_mode);
        

        params_json << "}" << std::endl;

        minimizer_mapper.sample_name = sample_name;
        minimizer_mapper.read_group = read_group;

        // Work out the number of threads we will have
        size_t thread_count = omp_get_max_threads();

        // Set up counters per-thread for total reads mapped
        vector<size_t> reads_mapped_by_thread(thread_count, 0);
        
        // For timing, we may run one thread first and then switch to all threads. So track both start times.
        std::chrono::time_point<std::chrono::system_clock> first_thread_start;
        std::chrono::time_point<std::chrono::system_clock> all_threads_start \
            = std::chrono::time_point<std::chrono::system_clock>::min();
        
        // We also time in terms of CPU time
        clock_t cpu_time_before;
        
        // We may also have access to perf stats.
        vector<int> perf_fds;
        
#ifdef __linux__
        // Set up a counter for executed instructions.
        // See <https://stackoverflow.com/a/64863392/402891>
        struct perf_event_attr perf_config;
        memset(&perf_config, 0, sizeof(struct perf_event_attr));
        perf_config.type = PERF_TYPE_HARDWARE;
        perf_config.size = sizeof(struct perf_event_attr);
        perf_config.config = PERF_COUNT_HW_INSTRUCTIONS;
        perf_config.exclude_kernel = 1;
        perf_config.exclude_hv = 1;
        
        perf_fds.resize(thread_count);
        
        perf_fds[omp_get_thread_num()] = perf_event_open(&perf_config, 0, -1, -1, 0);
        if (show_progress && perf_fds[omp_get_thread_num()] == -1) {
            int problem = errno;
            logger.info() << "Not counting CPU instructions because perf events are unavailable: "
                          << strerror(problem) << endl;
            perf_fds.clear();
        }
        
        // Each OMP thread will call this to make sure perf is on.
        auto ensure_perf_for_thread = [&]() {
            if (!perf_fds.empty() && perf_fds[omp_get_thread_num()] == 0) {
                perf_fds[omp_get_thread_num()] = perf_event_open(&perf_config, 0, -1, -1, 0);
            }
        };
        
        // Main thread will call this to turn it off
        auto stop_perf_for_thread = [&]() {
            if (!perf_fds.empty() && perf_fds[omp_get_thread_num()] != 0) {
                ioctl(perf_fds[omp_get_thread_num()], PERF_EVENT_IOC_DISABLE, 0);
            }
        };
        
        // Main thread will call this when mapping starts to reset the counter.
        auto reset_perf_for_thread = [&]() {
            if (!perf_fds.empty() && perf_fds[omp_get_thread_num()] != 0) {
                ioctl(perf_fds[omp_get_thread_num()], PERF_EVENT_IOC_RESET, 0);
            }
        };
        
        // TODO: we won't count the output thread, but it will appear in CPU time!
#endif

        // Establish a watchdog to find reads that take too long to map.
        // If we see any, we will issue a warning.
        unique_ptr<Watchdog> watchdog(new Watchdog(thread_count, chrono::seconds(main_options.watchdog_timeout)));

        {
        
            // Look up all the paths we might need to surject to.
            SequenceDictionary paths;
            if (hts_output) {
                // For htslib we need a non-empty list of paths.
                assert(path_position_graph != nullptr);
                paths = get_sequence_dictionary(ref_paths_name, {}, reference_assembly_names, *path_position_graph);
            }
            
            // Set up output to an emitter that will handle serialization and surjection.
            // Unless we want to discard all the alignments in which case do that.
            unique_ptr<AlignmentEmitter> alignment_emitter;
            if (discard_alignments) {
                alignment_emitter = make_unique<NullAlignmentEmitter>();
            } else {
                // We actually want to emit alignments.
                // Encode flags describing what we want to happen.
                int flags = ALIGNMENT_EMITTER_FLAG_NONE;
                if (main_options.prune_low_cplx) {
                    // When surjecting, do anchor pruning.
                    flags |= ALIGNMENT_EMITTER_FLAG_HTS_PRUNE_SUSPICIOUS_ANCHORS;
                }
                if (named_coordinates) {
                    // When not surjecting, use named segments instead of node IDs.
                    flags |= ALIGNMENT_EMITTER_FLAG_VG_USE_SEGMENT_NAMES;
                }
                if (add_graph_alignment) {
                    // When surjecting, add the graph alignment tag
                    flags |= ALIGNMENT_EMITTER_FLAG_HTS_ADD_GRAPH_ALIGNMENT_TAG;
                }
                if (minimizer_mapper.find_supplementaries) {
                    // When surjecting, also report supplementary alignments
                    flags |= ALIGNMENT_EMITTER_FLAG_HTS_SUPPLEMENTARY;
                }
                if (annotate_off_ref_position) {
                    // When surjecting, annotate the position of off-reference reads
                    flags |= ALIGNMENT_EMITTER_FLAG_HTS_OFF_REF_POSITION;
                }
                if (left_align) {
                    // When surjecting, attempt to left align
                    flags |= ALIGNMENT_EMITTER_FLAG_HTS_LEFT_ALIGN;
                }
                
                std::vector<unique_ptr<AlignmentEmitter>> output_emitters;
                for (const auto& format_and_file : tick_output_files) {
                    const std::string& format = format_and_file.first;
                    // To surject, we need a positional graph. But for GAF/GAM
                    // in named segment space, we need a graph that knows about
                    // the named node back-translation, so we can't use the
                    // positional graph all the time.
                    bool is_hts = (format == "SAM" || format == "BAM" || format == "CRAM");
                    const HandleGraph* emitter_graph = is_hts ? (const HandleGraph*)path_position_graph
                                                              : (const HandleGraph*)&(gbz->graph);
                    output_emitters.push_back(get_alignment_emitter(
                        format_and_file.second, format,
                        paths, thread_count, emitter_graph, flags
                    ));
                }

                // Emit GAF header lines now, if applicable.
                // TODO: Redesign this to be a more general way to pass header information to formats.
                for (auto& emitter : output_emitters) {
                    io::GafAlignmentEmitter* gaf_emitter = dynamic_cast<io::GafAlignmentEmitter*>(emitter.get());
                    if (gaf_emitter != nullptr) {
                        gbwtgraph::GraphName graph_name = gbz->graph_name();
                        std::vector<std::string> header_lines = graph_name.gaf_header_lines();
                        gaf_emitter->emit_header_lines(header_lines);
                    }
                }

                if (output_emitters.size() == 1) {
                    alignment_emitter = std::move(output_emitters.front());
                } else {
                    alignment_emitter = make_unique<TeeAlignmentEmitter>(std::move(output_emitters));
                }
            }

            // Stick any metadata in the emitter near the front of the stream.
            alignment_emitter->emit_extra_message("PARAMS_JSON", params_json.str());

#ifdef USE_MEMORY_PROFILING
            // Start profiling memory allocations
            AllocatorConfig::set_profiling(true);
            // And dump an initial snapshot
            AllocatorConfig::snapshot();
#endif

#ifdef USE_CALLGRIND
            // We want to profile the alignment, not the loading.
            CALLGRIND_START_INSTRUMENTATION;
#endif

            // Start timing overall mapping time now that indexes are loaded.
            first_thread_start = std::chrono::system_clock::now();
            cpu_time_before = clock();
            
#ifdef __linux__
            reset_perf_for_thread();
#endif

            if (interleaved || !fastq_filename_2.empty()) {
                //Map paired end from either one GAM or FASTQ file or two FASTQ files

                // a buffer to hold read pairs that can't be unambiguously mapped before the fragment length distribution
                // is estimated
                // note: sufficient to have only one buffer because multithreading code enforces single threaded mode
                // during distribution estimation
                vector<pair<Alignment, Alignment>> ambiguous_pair_buffer;
                
                // Track whether the distribution was ready, so we can detect when it becomes ready and capture the all-threads start time.
                bool distribution_was_ready = false;

                // Define how to know if the paired end distribution is ready
                auto distribution_is_ready = [&]() {
                    bool is_ready = minimizer_mapper.fragment_distr_is_finalized();
                    if (is_ready && !distribution_was_ready) {
                        // It has become ready now.
                        distribution_was_ready = true;
                        
                        if (show_progress) {
                            // Report that it is now ready
                            #pragma omp critical (cerr)
                            {
                                logger.info() << "Using fragment length estimate: "
                                              << minimizer_mapper.get_fragment_length_mean()
                                              << " +/- " << minimizer_mapper.get_fragment_length_stdev() << endl;
                            }
                        }
                        
                        // Remember when now is.
                        all_threads_start = std::chrono::system_clock::now();
                    }
                    return is_ready;
                };

                // Define a way to force the distribution ready
                auto require_distribution_finalized = [&]() {
                    if (!minimizer_mapper.fragment_distr_is_finalized()) {
                        logger.warn() << "Finalizing fragment length distribution "
                                      << "before reaching maximum sample size.\nmapped"
                                      << minimizer_mapper.get_fragment_length_sample_size()
                                      << " reads single ended with" << ambiguous_pair_buffer.size()
                                      << " pairs of reads left unmapped.\nmean: "
                                      << minimizer_mapper.get_fragment_length_mean() << ", stdev: "
                                      << minimizer_mapper.get_fragment_length_stdev() << endl;
                        minimizer_mapper.finalize_fragment_length_distr();
                    }
                };
                
                // Define how to align and output a read pair, in a thread.
                auto map_read_pair = [&](Alignment& aln1, Alignment& aln2) {
                    try {
                        set_crash_context(aln1.name() + ", " + aln2.name());
                        
                        auto thread_num = omp_get_thread_num();
#ifdef __linux__
                        ensure_perf_for_thread();
#endif
                        
                        if (watchdog) {
                            watchdog->check_in(thread_num, aln1.name() + ", " + aln2.name());
                        }
                        if (main_options.log_reads) {
                            #pragma omp critical (cerr)
                            logger.info() << "Thread " << thread_num << " now mapping "
                                          << aln1.name() << ", " << aln2.name() << std::endl;
                        }
                        

                        check_quality_length(aln1);
                        check_quality_length(aln2);
                        toUppercaseInPlace(*aln1.mutable_sequence());
                        toUppercaseInPlace(*aln2.mutable_sequence());

                        pair<vector<Alignment>, vector<Alignment>> mapped_pairs = minimizer_mapper.map_paired(aln1, aln2, ambiguous_pair_buffer);
                        if (!mapped_pairs.first.empty() && !mapped_pairs.second.empty()) {
                            //If we actually tried to map this paired end
                            
                            // Work out whether it could be properly paired or not, if that is relevant.
                            // If we're here, let the read be properly paired in
                            // HTSlib terms no matter how far away it is in linear
                            // space (on the same contig), because it went into
                            // pair distribution estimation.
                            // TODO: The semantics are weird here. 0 means
                            // "properly paired at any distance" and
                            // numeric_limits<int64_t>::max() doesn't.
                            int64_t tlen_limit = 0;
                            if (hts_output && minimizer_mapper.fragment_distr_is_finalized()) {
                                 tlen_limit = minimizer_mapper.get_fragment_length_mean() + FragmentLengthDistribution::DEFAULT_FRAGMENT_LENGTH_STD_DEVS * minimizer_mapper.get_fragment_length_stdev();
                            }
                            // Emit it
                            alignment_emitter->emit_mapped_pair(std::move(mapped_pairs.first), std::move(mapped_pairs.second), tlen_limit);
                            // Record that we mapped a read.
                            reads_mapped_by_thread.at(thread_num) += 2;
                        }
                        
                        if (!minimizer_mapper.fragment_distr_is_finalized() && ambiguous_pair_buffer.size() >= MAX_BUFFERED_PAIRS) {
                            // We risk running out of memory if we keep this up.
                            logger.warn() << "Encountered " << ambiguous_pair_buffer.size()
                                          << " ambiguously-paired reads before finding enough "
                                          << "unambiguously-paired reads to learn fragment length distribution. "
                                          << "Are you sure your reads are paired "
                                          << "and your graph is not a hairball?" << std::endl;
                            require_distribution_finalized();
                        }
                        
                        if (watchdog) {
                            watchdog->check_out(thread_num);
                        }
                        
                        clear_crash_context();
                            
                    } catch (const std::exception& ex) {
                        report_exception(ex);
                    }
                };

                if (!gam_filename.empty()) {
                    // GAM file to remap
                    get_input_file(gam_filename, [&](istream& in) {
                        // Map pairs of reads to the emitter
                        vg::io::for_each_interleaved_pair_parallel_after_wait<Alignment>(in, map_read_pair, distribution_is_ready);
                    });
                } else if (!fastq_filename_2.empty()) {
                    //A pair of FASTQ files to map
                    fastq_paired_two_files_for_each_parallel_after_wait(fastq_filename_1, fastq_filename_2, map_read_pair,
                        distribution_is_ready, comments_as_tags, main_options.batch_size);


                } else if ( !fastq_filename_1.empty()) {
                    // An interleaved FASTQ file to map, map all its pairs in parallel.
                    fastq_paired_interleaved_for_each_parallel_after_wait(fastq_filename_1, map_read_pair,
                        distribution_is_ready, comments_as_tags, main_options.batch_size);
                }

                // Now map all the ambiguous pairs
                // Make sure fragment length distribution is finalized first.
                require_distribution_finalized();
                for (pair<Alignment, Alignment>& alignment_pair : ambiguous_pair_buffer) {
                    try {
                        set_crash_context(alignment_pair.first.name() + ", " + alignment_pair.second.name());
                        auto mapped_pairs = minimizer_mapper.map_paired(alignment_pair.first, alignment_pair.second);
                        // Work out whether it could be properly paired or not, if that is relevant.
                        int64_t tlen_limit = 0;
                        if (hts_output && minimizer_mapper.fragment_distr_is_finalized()) {
                             tlen_limit = minimizer_mapper.get_fragment_length_mean() + FragmentLengthDistribution::DEFAULT_FRAGMENT_LENGTH_STD_DEVS * minimizer_mapper.get_fragment_length_stdev();
                        }
                        // Emit the read
                        alignment_emitter->emit_mapped_pair(std::move(mapped_pairs.first), std::move(mapped_pairs.second), tlen_limit);
                        // Record that we mapped a read.
                        reads_mapped_by_thread.at(omp_get_thread_num()) += 2;
                        clear_crash_context();
                    } catch (const std::exception& ex) {
                        report_exception(ex);
                    }
                }
            } else {
                // Map single-ended
                
#ifdef USE_MEMORY_PROFILING
                size_t reads_mapped = 0;
                size_t reads_mapped_threshold = 1;
#endif

                // All the threads start at once.
                all_threads_start = first_thread_start;
            
                // Define how to align and output a read, in a thread.
                auto map_read = [&](Alignment& aln) {
                    try {
                        set_crash_context(aln.name());
                        auto thread_num = omp_get_thread_num();
#ifdef __linux__
                        ensure_perf_for_thread();
#endif
                        if (watchdog) {
                            watchdog->check_in(thread_num, aln.name());
                        }
                        if (main_options.log_reads) {
                            #pragma omp critical (cerr)
                            logger.info() << "Thread " << thread_num
                                          << " now mapping " << aln.name() << std::endl;
                        }
                        
                        check_quality_length(aln);
                        toUppercaseInPlace(*aln.mutable_sequence());
                    
                        // Map the read with the MinimizerMapper.
                        minimizer_mapper.map(aln, *alignment_emitter);
                        // Record that we mapped a read.
                        reads_mapped_by_thread.at(thread_num)++;

#ifdef USE_MEMORY_PROFILING
                        #pragma omp critical (reads_mapped)
                        {
                            reads_mapped++;
                            if (reads_mapped == reads_mapped_threshold) {
                                reads_mapped_threshold *= 2;
                                // Dump a memory snapshot every time the mapped reads doubles.
                                AllocatorConfig::snapshot();
                            }
                        }
#endif
                        
                        if (watchdog) {
                            watchdog->check_out(thread_num);
                        }
                        clear_crash_context();
                    } catch (const std::exception& ex) {
                        report_exception(ex);
                    }
                };
                    
                if (!gam_filename.empty()) {
                    // GAM file to remap
                    get_input_file(gam_filename, [&](istream& in) {
                        // Open it and map all the reads in parallel.
                        vg::io::for_each_parallel<Alignment>(in, map_read, main_options.batch_size);
                    });
                }
                
                if (!fastq_filename_1.empty()) {
                    // FASTQ file to map, map all its reads in parallel.
                    fastq_unpaired_for_each_parallel(fastq_filename_1, map_read, comments_as_tags, main_options.batch_size);
                }
            }
        
        } // Make sure alignment emitter is destroyed and all alignments are on disk.

        // Now mapping is done
        std::chrono::time_point<std::chrono::system_clock> end = std::chrono::system_clock::now();
        clock_t cpu_time_after = clock();
#ifdef __linux__
        stop_perf_for_thread();
#endif

#ifdef USE_MEMORY_PROFILING
            // Dump a final snapshot
            AllocatorConfig::snapshot();
            // Stop profiling memory allocations
            AllocatorConfig::set_profiling(false);
#endif
        
        // Compute wall clock elapsed
        std::chrono::duration<double> all_threads_seconds = (
            all_threads_start == std::chrono::time_point<std::chrono::system_clock>::min()
        ) ? std::chrono::duration<double>(0.0) : end - all_threads_start;
        std::chrono::duration<double> first_thread_additional_seconds = (
            all_threads_start == std::chrono::time_point<std::chrono::system_clock>::min()
        ) ? end - first_thread_start : all_threads_start - first_thread_start;
        
        // Compute CPU time elapsed
        double cpu_seconds = (cpu_time_after - cpu_time_before) / (double)CLOCKS_PER_SEC;
        
        // Compute instructions used
        long long total_instructions = 0;
        for (auto& perf_fd : perf_fds) {
            if (perf_fd > 0) {
                long long thread_instructions;
                if (read(perf_fd, &thread_instructions, sizeof(long long)) != sizeof(long long)) {
                    // Read failed for some reason.
                    logger.warn() << "Could not count CPU instructions executed" << std::endl;
                    thread_instructions = 0;
                }
                if (close(perf_fd)) {
                    int problem = errno;
                    logger.warn() << "Error closing perf event instruction counter:\n"
                                  << strerror(problem) << std::endl;
                }
                total_instructions += thread_instructions;
            }
        }
        
        // How many reads did we map?
        size_t total_reads_mapped = 0;
        for (auto& reads_mapped : reads_mapped_by_thread) {
            total_reads_mapped += reads_mapped;
        }
        
        // Compute speed (as reads per thread-second)
        double reads_per_second_per_thread = total_reads_mapped / (all_threads_seconds.count() * thread_count + first_thread_additional_seconds.count());
        // And per CPU second (including any IO threads)
        double reads_per_cpu_second = total_reads_mapped / cpu_seconds;
        double mega_instructions_per_read = total_instructions / (double)total_reads_mapped / 1E6;
        double mega_instructions_per_second = total_instructions / cpu_seconds / 1E6;
        
        if (show_progress) {
            // Log to standard error
            logger.info() << "Mapped " << total_reads_mapped << " reads across "
                          << thread_count << " threads in "
                          << all_threads_seconds.count() << " seconds with " 
                          << first_thread_additional_seconds.count()
                          << " additional single-threaded seconds." << endl;
            logger.info() << "Mapping speed: " << reads_per_second_per_thread
                          << " reads per second per thread" << endl;
            
            logger.info() << "Used " << cpu_seconds << " CPU-seconds (including output)." << endl;
            logger.info() << "Achieved " << reads_per_cpu_second
                          << " reads per CPU-second (including output)" << endl;
            
            if (total_instructions != 0) {
                logger.info() << "Used " << total_instructions
                              << " CPU instructions (not including output)." << endl;
                logger.info() << "Mapping slowness: " << mega_instructions_per_read
                              << " M instructions per read at " << mega_instructions_per_second
                              << " M mapping instructions per inclusive CPU-second" << endl;
            }

            logger.info() << "Memory footprint: " << gbwt::inGigabytes(gbwt::memoryUsage()) << " GB" << endl;
        }
        
        
        if (report) {
            // Log output filenames and mapping speed in reads/second/thread to report TSV
            for (const auto& format_and_file : output_files) {
                report << tick_output_files.at(format_and_file.first) << "\t";
            }
            report << reads_per_second_per_thread << endl;
        }
    });

    return 0;
}

//----------------------------------------------------------------------------

int main_giraffe(int argc, char** argv) {
    return run_giraffe(argc, argv, GiraffeCommand::GIRAFFE);
}

// Register subcommand
static Subcommand vg_giraffe("giraffe", "fast haplotype-aware read alignment", PIPELINE, 6, main_giraffe);
