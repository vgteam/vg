#ifndef VG_SUBCOMMAND_CALL_READ_LIKELIHOOD_HPP_INCLUDED
#define VG_SUBCOMMAND_CALL_READ_LIKELIHOOD_HPP_INCLUDED

/** \file call_read_likelihood.hpp
 * The read-likelihood path of vg call: decide its settings, build its caller, and run it.
 *
 * main_call calls these functions in the order they have here.
 */

#include <memory>
#include <string>
#include <vector>

#include "call_options.hpp"
#include "../gbzgraph.hpp"
#include "../graph_caller.hpp"
#include "../snarl_distance_index.hpp"
#include "../snarl_manager_decomposition.hpp"
#include "../sorted_vcf_writer.hpp"

namespace vg {
namespace subcommand {

/// The read-likelihood caller, and what it reads from. Each part holds references to the ones
/// before it, so the parts must not be replaced. The parts are null in a run without it.
struct ReadLikelihoodCaller {
    ReadLikelihoodCaller() = default;
    ReadLikelihoodCaller(const ReadLikelihoodCaller&) = delete;
    ReadLikelihoodCaller& operator=(const ReadLikelihoodCaller&) = delete;

    /// What the MultiPassCaller does besides genotyping, which it is given once it is all decided.
    multipass::MultiPassCaller::Settings settings;
    /// Counts of how the anchor code placed reads in this run.
    AnchorCounters anchor_counters;
    /// The linkage model, and the haplotype of each sequence of the GBWT it was made from.
    unique_ptr<LinkageCollector> linkage_collector;
    vector<size_t> sequence_to_haplotype;
    /// Where the reads of each site come from.
    unique_ptr<SiteReadSource> read_source;
    /// The scorers of reads with base qualities, and of reads without.
    unique_ptr<EditAlignmentScorer> qual_scorer;
    unique_ptr<EditAlignmentScorer> plain_scorer;
    /// The likelihood of each read given each allele.
    unique_ptr<AlleleLikelihoodCalculator> likelihood_calculator;
    /// The genotyper.
    unique_ptr<ReadLikelihoodSnarlCaller> genotyper;
    /// The sites of the loaded snarls, where they do not come from a distance index.
    unique_ptr<SnarlManagerDecomposition> sites;
    /// Where the records go.
    unique_ptr<SortedVCFWriter> output;
    /// The caller.
    unique_ptr<multipass::MultiPassCaller> caller;
};

/**
 * Decide the settings of the caller that are known before it is built, with the linkage model on the
 * haplotypes `gbwt_index`, or null. An explicit option that cannot apply is a user error, which
 * exits; one that a default or a preset turned on is turned off. In a run without
 * --read-likelihood, this turns off every default that needs it.
 */
void resolve_read_likelihood_settings(ReadLikelihoodCaller& rl, CallOptions& opts,
                                      const gbwt::GBWT* gbwt_index, const string& graph_filename,
                                      const Logger& logger);

/**
 * Build the read-likelihood genotyper into `rl`: open the read source and make
 * the scorers, the likelihood calculator and the genotyper on `graph`.
 *
 * It sets the default --read-window, and points the anchor parameters at the counters of `rl`,
 * which the likelihood calculator counts into too. A read source that cannot be opened is a user
 * error, which exits.
 */
void build_read_likelihood_genotyper(ReadLikelihoodCaller& rl, CallOptions& opts,
                                     PathHandleGraph* graph, const Logger& logger);

/**
 * Make the MultiPassCaller of `rl`, which genotypes with the genotyper of `rl` the candidate alleles
 * that `traversal_finder` gives. It reads the sites of `snarl_index` where there is one, and else
 * those of `snarl_manager`, and all it is given must outlive it. A unary snarl is a user error,
 * which exits.
 */
void make_multipass_caller(ReadLikelihoodCaller& rl, const CallOptions& opts, PathHandleGraph* graph,
                           const SnarlManager* snarl_manager, const SnarlDistanceIndex* snarl_index,
                           TraversalFinder& traversal_finder, const vector<int>& ref_path_ploidies,
                           const Logger& logger);

/**
 * Decide the rest of the settings, estimating the base coverage where it is not given, give them to
 * the MultiPassCaller of `rl`, and add its header lines. `gbz` is the graph as a GBZ, or null, whose
 * GBWT may tag the stretches of the reference without a panel haplotype; a malformed tag is a user
 * error, which exits.
 */
void configure_multipass_caller(ReadLikelihoodCaller& rl, CallOptions& opts, PathHandleGraph* graph,
                                const string& graph_filename, const GBZGraph* gbz,
                                const vector<int>& ref_path_ploidies, const Logger& logger);

/// Run every pass of the caller, and report on its reads.
void call_read_likelihood(ReadLikelihoodCaller& rl, const CallOptions& opts,
                          GraphCaller::RecurseType recurse_type, const Logger& logger);

}
}

#endif
