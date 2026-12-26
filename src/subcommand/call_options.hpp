#ifndef VG_SUBCOMMAND_CALL_OPTIONS_HPP_INCLUDED
#define VG_SUBCOMMAND_CALL_OPTIONS_HPP_INCLUDED

/** \file call_options.hpp
 * The settings of vg call, and the options of its read-likelihood path.
 *
 * Everything vg call does with a read-likelihood option before it loads the graph is derived from
 * one table in call_options.cpp, with one row per option. The options of the pack-based callers,
 * and those of both paths, are in call_main.cpp.
 */

#include <getopt.h>
#include <iostream>
#include <limits>
#include <optional>
#include <regex>
#include <string>
#include <unordered_set>
#include <vector>

#include "../log.hpp"
#include "../../artifacts/multipass_caller.hpp"
#include "../../artifacts/open_read_source.hpp"
#include "../../artifacts/read_likelihood_caller.hpp"

namespace vg {
namespace subcommand {

using namespace std;

const string DEFAULT_SAMPLE_NAME = "SAMPLE";

/// The default --phase-min-q under --optimal-pairing.
constexpr double OPTIMAL_PAIRING_PHASE_MIN_Q = 8.5;

/// The settings of vg call, one per option, each with its default. The options the command line
/// gave are recorded too, since a setting the command line did not give may be changed where it
/// cannot apply, while an explicit one is an error there.
struct CallOptions {
    string pack_filename;
    string vcf_filename;
    string sample_name = DEFAULT_SAMPLE_NAME;
    string snarl_filename;
    // --dist-name: the distance index that the read-likelihood path takes its snarls from, in
    // place of finding them.
    string dist_filename;
    string gbwt_filename;
    bool   gbz_paths = false;
    bool   enumerate_support = false;
    // Phasing comes from the linkage model. Where the model cannot run, an explicit --phased is
    // an error, and the default is turned off.
    bool   phased_output = true;
    string mosaic_out;
    string anchors_out;
    // Where the table of marked stretches goes, or empty for nowhere.
    string marks_out;
    // Whether to genotype off-reference chains: nested chains that the reference paths do not
    // pass through. Their variants have no position on the reference, so they only get VCF records
    // when a gref fragment path (see gref.hpp) gives them a contig of their own. Selecting such a
    // path as a reference turns this on, as do --anchors-out and --off-ref-nesting.
    bool off_ref_nesting = false;
    AnchorParams anchor_params;
    // The spacing of the fill anchors in bp, from --anchors-fill.
    int64_t anchors_fill = 1000;
    // Mosaic settings. Where no haplotype can be followed, fill the gap with the reference.
    bool mosaic_patch_gaps = true;
    // Whether a strand can switch haplotypes inside nested snarls. If not, it follows its
    // enclosing site's haplotype through them.
    bool mosaic_keep_nested = true;
    // Where no haplotype explains a stretch, continue the flanking haplotype through it.
    bool mosaic_connect_unexplained = true;
    // The output graph (as GFA) and GAF, and whether the graph's nodes are split at changes.
    string graph_out;
    string gaf_out;
    // The called strands as FASTA.
    string fasta_out;
    bool graph_out_split = false;
    bool graph_out_uncompressed = false;
    bool check_output = false;
    // The step that adds alleles built from the reads to snarls.
    vg::multipass::ReadConsensusOptions read_consensus;
    // The proposer that assembles the reads of each strand of a large site.
    vg::multipass::AssemblyOptions assembly;
    string translation_file_name;
    bool   gbz_translation = false;
    string ref_fasta_filename;
    string ins_fasta_filename;
    vector<string> ref_paths;
    vector<string> ref_path_prefixes;
    string ref_sample;
    vector<size_t> ref_path_offsets;
    vector<size_t> ref_path_lengths;
    string min_support_string;
    string baseline_error_string;
    string bias_string;
    // require at least some support for all breakpoint edges
    // inceases sv precision, but at some recall cost.
    // think this is worth leaving on by default and not adding an option (famouse last words)
    bool expect_bp_edges = true;
    bool ratio_caller = false;
    bool legacy = false;
    int ploidy = 2;
    // copied over from vg sim
    std::vector<std::pair<std::regex, size_t>> ploidy_rules;
    string ploidy_bed_filename;
    optional<string> ploidy_preset;

    bool traversals_only = false;
    bool gaf_output = false;
    size_t trav_padding = 0;
    bool genotype_snarls = false;
    bool top_down = false;
    bool bottom_up = false;
    // Both on by default; check_call_options and resolve_call_settings turn them off where
    // they cannot apply.
    bool nested_calling = true;
    bool group_candidates = true;
    bool call_chains = false;
    bool all_snarls = false;
    size_t min_allele_len = 0;
    size_t max_allele_len = numeric_limits<size_t>::max();
    bool show_progress = false;

    // Nested calling option (for use with --top-down)
    bool star_allele = false;

    // -L: after genotyping, merge called ALT alleles whose similarity is at least this.
    double cluster_threshold = 1.0;
    // --cluster-min-len: the shortest site at which -L merges alleles. The similarity counts
    // sequence that all alleles share, so at a short site almost any two alleles look alike. The
    // default is the usual size of a structural variant.
    int64_t cluster_min_allele_len = 50;
    bool cluster_min_len_set = false;

    // Options for the read-likelihood genotyper (--read-likelihood).
    bool read_likelihood = false;
    ReadInputOptions reads;
    bool no_mismap_term = false;
    bool no_share_quality = false;
    double depth_quality = 0.0;
    // Gap penalties for scoring reads against alleles.
    int gap_open = default_gap_open;
    int gap_extend = default_gap_extension;
    // Phase heterozygous sites with the reads, as well as with the haplotypes.
    bool read_phasing = false;
    bool regenotype = false;
    RegenotypeParams regenotype_params;
    // The number of linkage passes under --regenotype. The first pass chooses the genotypes. Each
    // later pass applies a correction from the read phasing and chooses them again.
    size_t regenotype_passes = 2;
    // Off-panel detection.
    bool off_panel = true;
    EditCallBar off_panel_bar;
    ReadPhasingParams read_phasing_params;
    // The preset, which sets the options the command line does not give.
    string preset;
    double insertion_gap_nats = 0.0;
    bool optimal_pairing = false;
    double min_confidence = 0.0;
    double linkage_weight = 2.0;
    double linkage_scale = 10000.0;
    double linkage_freq_prior = 5.0;
    double linkage_mutation = LinkageModel::Params().mutation;
    int linkage_haplotypes = (int)LinkageModel::Params().haplotypes;
    double hp_prior = 0.0;
    int hp_prior_run = 11;
    double sv_prior = 0.0;
    bool flat_mixture = false;
    double depth_weight = 0.1;
    bool depth_count_raw = false;
    double max_mismap_prob = 0.95;
    double min_mismap_prob = 0.02;
    // 0 keeps reads from aligners that give every read MAPQ 0.
    int read_min_mapq = 0;
    // If not given, set after parsing, since the default depends on the traversal finder.
    size_t max_snarl_edges_opt = 0;

    /// The long name of each option given on the command line. An alias counts as the option it is
    /// another name of.
    unordered_set<string> given;

    /// Return whether the command line gave the option `name`, or its "no-" form, which sets the
    /// same thing. A setting the command line did not give has its default, or the preset's value.
    bool is_explicit(const string& name) const;
};

/// Add the long options of the read-likelihood path to getopt_long's array.
void add_read_likelihood_options(vector<struct option>& long_options);

/// Set the option that getopt_long returned `number` for, with its argument, or null for a switch.
/// Return false if it is not an option of the read-likelihood path. A malformed argument is a user
/// error, which exits.
bool apply_read_likelihood_option(CallOptions& opts, int number, const char* argument,
                                  const Logger& logger);

/// Settle the options once the command line is parsed: choose the read-likelihood path where reads
/// are given, and apply the defaults of the consensus method and then the --preset to the options
/// the command line does not give. An unknown preset is a user error, which exits.
void settle_read_likelihood_options(CallOptions& opts, const Logger& logger);

/// Print the help of the read-likelihood options.
void print_read_likelihood_help(ostream& out);

/// Refuse the options given for a part of the read-likelihood path that is off, and exit.
void refuse_inactive_options(const CallOptions& opts, const Logger& logger);

/// Check the options that need nothing but each other. A conflict is a user error, which exits.
void check_call_options(CallOptions& opts, const Logger& logger);

/// Return the option that chose the read-likelihood path, for messages: --read-likelihood where it
/// was given, and otherwise the read input.
string read_path(const CallOptions& opts);

/// Join items into one list, separated by ", ".
string join_with_commas(const vector<string>& items);

/// Refuse a combination of options, with `message`, and exit. These refusals keep the wording
/// "error [vg call]: " that they had before vg call used a Logger.
[[noreturn]] void refuse(const string& message);

}
}

#endif
