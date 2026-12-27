/** \file call_read_likelihood.cpp
 * Building and running the caller of the read-likelihood path of vg call.
 */

#include "call_read_likelihood.hpp"

#include <algorithm>
#include <cmath>
#include <iomanip>
#include <sstream>

#include "../gbwtgraph_helper.hpp"
#include "../gref.hpp"
#include "../path.hpp"
#include "../../artifacts/coverage_estimate.hpp"
#include "../../artifacts/external_program.hpp"
#include "../../artifacts/gaf_base_read_source.hpp"
#include "../../artifacts/open_read_source.hpp"
#include "../../artifacts/output_file.hpp"
#include "../../artifacts/panel_lookup.hpp"
#include "../../artifacts/plegma_consensus.hpp"
#include "../../artifacts/tabix_gaf_read_source.hpp"
#include "../../artifacts/windowed_read_source.hpp"

namespace vg {
namespace subcommand {

/**
 * Decide the settings of nested calling, re-genotyping, block records, flat records and read
 * consensus, and copy those of read consensus and assembly into the MultiPassCaller's `settings`,
 * if there is one. An explicit option that cannot apply is a user error, which exits; one that a
 * default or a preset turned on is turned off.
 */
static void resolve_call_settings(CallOptions& opts,
                                  multipass::MultiPassCaller::Settings* settings) {
    // Nested calling: a called traversal that takes the reference's route through a snarl,
    // differing only inside nested snarls, is called as the reference allele, and the differences
    // are called at the nested snarls. It is part of the read-likelihood genotyper, and on by
    // default there.
    if (!opts.read_likelihood) {
        opts.nested_calling = false;
    }
    // A coverage has an effect only through the off-panel call bar or allele assembly.
    if (opts.is_explicit("base-coverage") && !opts.off_panel && !opts.assembly.enabled) {
        refuse("--base-coverage sets the off-panel call bar and allele assembly's genome size,"
               " and neither is on");
    }
    // An explicit --regenotype without read phasing is an error. One set by a preset is turned
    // off, as with --preset ont --no-read-phasing.
    if (opts.regenotype && !opts.read_phasing) {
        if (opts.is_explicit("regenotype")) {
            refuse("--regenotype needs --read-phasing, which gives each read"
                   " the strand log-odds it uses");
        }
        opts.regenotype = false;
    }
    // Splitting homozygous sites and re-genotyping use each read's strand log-odds, which read
    // phasing computes.
    if (opts.anchor_params.hom_split && !opts.read_phasing) {
        refuse("--anchors-hom-split needs --read-phasing, which gives each read"
               " the strand log-odds the split uses");
    }
    // -A already calls every nested snarl as a snarl of its own, so with nested calling each would
    // be called twice.
    if (opts.nested_calling && opts.all_snarls) {
        if (opts.is_explicit("nested")) {
            refuse("-A/--all-snarls calls every snarl independently while"
                   " --nested calls children through their parent; they are alternatives, not a"
                   " combination");
        }
        opts.nested_calling = false;
    }
    // Nested sites are written as flat records only. -a writes one site record per snarl, so it
    // calls the snarls at the top level, with the variation of the snarls nested in them in
    // their alleles.
    if (opts.nested_calling && opts.genotype_snarls) {
        if (opts.is_explicit("nested")) {
            refuse("--nested (or --atomize-blocks) writes nested sites as flat records, which"
                   " -a/--genotype-snarls replaces with one site record per snarl");
        }
        opts.nested_calling = false;
    }
    if (settings != nullptr) {
        // The linkage model can change a record's GQN, so the caller re-applies the lowconf
        // filter with the same threshold.
        settings->linkage_min_confidence = opts.min_confidence;
    }
    if (opts.read_consensus.enabled && settings != nullptr) {
        settings->read_consensus = opts.read_consensus;
    }
    if (opts.assembly.enabled && settings != nullptr) {
        settings->assembly = opts.assembly;
        settings->assembly.report = opts.show_progress;
    }
}

/**
 * Turn nested calling off, since it needs `needs`: a nested site's ploidy and strand come from
 * its parent's phased genotype. An explicit --nested is an error; the default is turned off.
 */
static void turn_off_nested_calling(CallOptions& opts, const string& needs, const Logger& logger) {
    if (opts.is_explicit("nested")) {
        refuse("--nested needs " + needs + ", because a nested site's ploidy and strand come "
               "from its parent's phased genotype");
    }
    opts.nested_calling = false;
    if (opts.show_progress) {
        logger.info() << "Nested calling is off: it needs " << needs << ", because a nested "
                      << "site's ploidy and strand come from its parent's phased genotype" << endl;
    }
}

/**
 * Decide whether the linkage model runs, and with it phasing, under the haplotypes `gbwt_index`.
 * Refuse the mosaic and read consensus without phasing, and turn nested calling off
 * without the linkage model or without phasing. An explicit option that cannot apply
 * is a user error, which exits.
 */
static void resolve_phasing_settings(CallOptions& opts, const gbwt::GBWT* gbwt_index,
                                     multipass::MultiPassCaller::Settings& settings,
                                     const Logger& logger) {
    // The linkage model compares genotypes with the haplotypes (-z or -g), and uses the
    // read-likelihood genotyper's likelihoods. If either is missing, the default weight is set
    // to 0, and an explicit weight is an error. This is decided first because phasing, the mosaic
    // and nested calling depend on it.
    if (opts.linkage.weight > 0.0 && !(gbwt_index != nullptr && opts.read_likelihood)) {
        if (opts.is_explicit("linkage-weight")) {
            refuse("--linkage-weight needs haplotype enumeration (-z or -g) "
                   "and reads (--gam, --gaf-reads or --gaf-base)");
        }
        opts.linkage.weight = 0.0;
    }
    if (!opts.mosaic.path.empty() && opts.linkage.weight <= 0.0) {
        // The mosaic is built from the linkage model's phasing.
        logger.error() << "--mosaic-out needs the linkage model, which needs haplotype "
                       << "enumeration (-z or -g) and reads (--gam, --gaf-reads or --gaf-base)" << endl;
    }
    if (opts.graph_out.enabled()
        && (opts.linkage.weight <= 0.0 || !opts.phased_output)) {
        // The called paths are the strands of the phase, as the mosaic rebuilds them.
        logger.error() << "--graph-out, --gaf-out and --fasta-out need the phase the linkage model "
                       << "gives each site (--phased), which needs haplotype enumeration (-z or -g)"
                       << endl;
    }
    if (!opts.graph_out.gaf_path.empty() && opts.reads.gaf.empty()) {
        logger.error() << "--gaf-out needs --gaf-reads, whose records it writes" << endl;
    }
    if (!opts.mosaic.path.empty() && opts.is_explicit("phased") && !opts.phased_output) {
        // The mosaic is written from the phasing, so it cannot be written without it.
        logger.error() << "--mosaic-out cannot be combined with --no-phased, because the mosaic "
                       << "is written from the phasing" << endl;
    }
    // These files are written once the call finishes, so one that cannot be written must stop the
    // run before it starts.
    const vector<pair<const char*, string>> output_files{
        {"--anchors-out", opts.anchors_out},
        {"--mosaic-out", opts.mosaic.path},
        {"--graph-out", opts.graph_out.graph_path},
        {"--graph-out", opts.graph_out.split && !opts.graph_out.graph_path.empty()
                            ? opts.graph_out.graph_path + ".translation" : string()},
        {"--gaf-out", opts.graph_out.gaf_path},
        {"--fasta-out", opts.graph_out.fasta_path},
        {"--marks-out", opts.marks_out}};
    for (const auto& [option, path] : output_files) {
        if (!path.empty() && !can_write_file(path)) {
            logger.error() << "cannot write " << option << " to " << path << endl;
        }
    }
    if (opts.phased_output && opts.linkage.weight <= 0.0) {
        // Phasing comes from the linkage model. Without it, an explicit --phased is an error,
        // and the default is turned off.
        if (opts.is_explicit("phased")) {
            logger.error() << "--phased needs the linkage model, which needs haplotype "
                           << "enumeration (-z or -g) and reads (--gam, --gaf-reads or --gaf-base)" << endl;
        }
        opts.phased_output = false;
    }
    if (opts.read_consensus.enabled && opts.read_consensus.min_gain <= 0.0) {
        logger.error() << "--consensus-min-gain must be more than 0" << endl;
    }
    if (opts.read_consensus.enabled
        && (!std::isfinite(opts.read_consensus.run_min_gain)
            || opts.read_consensus.run_min_gain <= 0.0)) {
        logger.error() << "--consensus-run-min-gain must be more than 0" << endl;
    }
    if (opts.read_consensus.consensus.method == ConsensusMethod::plegma && !have_plegma()) {
        logger.error() << "--consensus-method plegma needs a vg built with plegma "
                       << "(make plegma=on)" << endl;
    }
    if (!opts.read_consensus.consensus.hp_model_path.empty()) {
        if (opts.read_consensus.consensus.method != ConsensusMethod::plegma) {
            logger.error() << "--consensus-hp-model needs --consensus-method plegma" << endl;
        }
        string model_error;
        opts.read_consensus.consensus.hp_model =
            load_plegma_model(opts.read_consensus.consensus.hp_model_path, model_error);
        if (!opts.read_consensus.consensus.hp_model) {
            logger.error() << model_error << endl;
        }
    }
    if (opts.read_consensus.enabled) {
        settings.read_consensus = opts.read_consensus;
    }
    if (opts.read_consensus.enabled && !opts.phased_output) {
        // The step compares the reads of a strand with what the phase puts on it.
        logger.error() << "--read-consensus needs the phase the linkage model gives each "
                       << "site (--phased), which needs haplotype enumeration (-z or -g)"
                       << endl;
    }
    if (opts.assembly.enabled && !opts.phased_output) {
        // Each strand's reads are assembled, and the phase says which strand is which.
        logger.error() << "--assemble-alleles needs the phase the linkage model gives each "
                       << "site (--phased), which needs haplotype enumeration (-z or -g)"
                       << endl;
    }
    if (opts.assembly.enabled && !opts.read_phasing) {
        // Each read goes to the strand read phasing gives it.
        logger.error() << "--assemble-alleles needs --read-phasing, which gives each read its strand"
                       << endl;
    }
    if (opts.assembly.no_realign && !opts.graph_out.gaf_path.empty()) {
        // The GAF moves each read of a rebuilt allele onto it by its alignment to the allele.
        logger.error() << "--assemble-no-realign cannot be used with --gaf-out, which writes the "
                       << "reads aligned to the assembled alleles" << endl;
    }
    if (opts.assembly.enabled) {
        if (const optional<string> missing = opts.assembly.assembler->missing()) {
            logger.error() << "--assemble-alleles cannot find " << *missing << endl;
        }
    }
    if (opts.nested_calling && opts.linkage.weight <= 0.0) {
        turn_off_nested_calling(opts, "the linkage model, which needs haplotype enumeration "
                                "(-z or -g) and reads", logger);
    } else if (opts.nested_calling && !opts.phased_output) {
        turn_off_nested_calling(opts, "--phased", logger);
    }
}

/**
 * Set up the linkage model of `rl`, where the linkage weight is above 0, on the haplotypes of
 * `gbwt_index`: number them, make the model, and point the caller's settings at it and at the mosaic.
 * A panel of fewer than 2 haplotypes turns the model off, and with it what starts from its phase
 * (see `refuse_phase_dependents`).
 */
static void set_up_linkage(ReadLikelihoodCaller& rl, CallOptions& opts,
                           const gbwt::GBWT* gbwt_index, const string& graph_filename,
                           const Logger& logger) {
    if (opts.linkage.weight > 0.0) {
        const map<PanelHaplotype, size_t> hap_index =
            number_panel_haplotypes(*gbwt_index, rl.sequence_to_haplotype);
        // The model's states are pairs of haplotypes, so it needs at least two.
        if (hap_index.size() < 2) {
            cerr << "warning [vg call]: linkage disabled -- the GBWT carries "
                 << hap_index.size() << " haplotype(s) and the model needs at least 2" << endl;
            opts.linkage.weight = 0.0;
            refuse_phase_dependents(opts, "and the linkage model needs at least 2 haplotypes", logger);
            if (opts.nested_calling) {
                turn_off_nested_calling(opts, "the linkage model, which needs at least 2 "
                                        "haplotypes", logger);
            }
        } else {
            // The default weight suits panels of tens of haplotypes, and does little on very
            // small ones.
            if (hap_index.size() < 8) {
                cerr << "warning [vg call]: linkage on a " << hap_index.size()
                     << "-haplotype panel; the default --linkage-weight suits panels of tens of"
                     << " haplotypes and does little on small ones (consider --linkage-weight 0)"
                     << endl;
            }
            rl.linkage_collector.reset(new LinkageCollector(opts.linkage, hap_index.size()));
            rl.settings.linkage = rl.linkage_collector.get();
            rl.settings.gbwt = gbwt_index;
            rl.settings.sequence_to_haplotype = &rl.sequence_to_haplotype;
            rl.settings.emit_phasing = opts.phased_output;
            vector<string> hap_names = panel_haplotype_names(gbwt_index->metadata, hap_index);
            // The mosaic's rows name only the contig, so it also records the full names of
            // the reference paths.
            rl.settings.mosaic = opts.mosaic;
            rl.settings.mosaic.graph_name = graph_filename;
            rl.settings.mosaic.haplotype_names = hap_names;
            rl.settings.mosaic.reference_paths = opts.ref_paths;
            rl.settings.mosaic.called_paths = opts.graph_out.enabled();
            rl.settings.graph_out = opts.graph_out;
            rl.settings.graph_out.reads_gaf = opts.reads.gaf;
        }
        if (opts.show_progress) {
            logger.info() << "Linkage: " << hap_index.size() << " panel haplotypes over "
                          << gbwt_index->sequences() << " GBWT sequences" << endl;
        }
    }
}

void resolve_read_likelihood_settings(ReadLikelihoodCaller& rl, CallOptions& opts,
                                      const gbwt::GBWT* gbwt_index, const string& graph_filename,
                                      const Logger& logger) {
    if (opts.read_consensus.enabled && opts.show_progress) {
        const bool plegma = opts.read_consensus.consensus.method == ConsensusMethod::plegma;
        logger.info() << "Read consensus method: " << (plegma ? "plegma" : "vote") << endl;
    }
    // Only a run with --read-likelihood has a MultiPassCaller.
    resolve_call_settings(opts, opts.read_likelihood ? &rl.settings : nullptr);
    if (!opts.gaf_output) {
        resolve_phasing_settings(opts, gbwt_index, rl.settings, logger);
        set_up_linkage(rl, opts, gbwt_index, graph_filename, logger);
    }
    // Nested calling and flat records are decided, so the caller takes them once.
    rl.settings.nested_calling = opts.nested_calling;
    // Nested calling needs the linkage model and the phase, so it always writes flat records.
    rl.settings.flatten_records = opts.nested_calling;
    rl.settings.check_output = opts.check_output;
}

void build_read_likelihood_genotyper(ReadLikelihoodCaller& rl, CallOptions& opts,
                                     PathHandleGraph* graph, const Logger& logger) {
    // Read-likelihood genotyping. Support from a pack file, if given, is only used to
    // enumerate candidate alleles.
    if (opts.show_progress) logger.info() << "Loading reads for read-level genotyping" << endl;

    SiteReadFilter read_filter;
    read_filter.min_mapq = opts.read_min_mapq;

    if (opts.reads.window_size == 0) {
        opts.reads.window_size = default_read_window(opts.reads);
    }
    rl.read_source = open_site_read_source(*graph, opts.reads, read_filter, opts.show_progress, logger);
    if (opts.assembly.enabled
        && dynamic_cast<const WindowedSiteReadSource*>(rl.read_source.get()) == nullptr) {
        // `for_each_read_below_floor` and `for_each_secondary` give nothing from memory.
        logger.warn() << "--assemble-alleles uses no secondary alignments, nor reads below "
                      << "--read-min-mapq, when the reads are all loaded into memory; to use them, "
                      << "give --gaf-index, --gam-index or --gaf-base" << endl;
    }

    // Two scorers: quality-adjusted for reads that have base qualities, and plain for
    // reads that do not. We pick one per read, so we neither invent qualities for a read
    // nor ignore the ones it has.
    rl.qual_scorer.reset(new QualAdjAlignmentScorer(default_score_matrix,
                                                (int8_t)opts.gap_open,
                                                (int8_t)opts.gap_extend));
    rl.plain_scorer.reset(new MatrixAlignmentScorer(default_score_matrix,
                                                (int8_t)opts.gap_open,
                                                (int8_t)opts.gap_extend));

    AlleleLikelihoodParams likelihood_params = opts.likelihood;
    likelihood_params.collect_anchors = opts.anchor_params.enabled;
    // The likelihood calculator and the anchor writer count into the same counters.
    likelihood_params.anchor_counters = &rl.anchor_counters;
    opts.anchor_params.counters = &rl.anchor_counters;
    likelihood_params.collect_read_phasing = opts.read_phasing;
    if (opts.read_consensus.enabled || opts.assembly.enabled) {
        // Dispatch gives the assembly proposer the sites too few reads span, as these
        // summaries count them. The read-consensus step tests the snarls whose reads lose
        // enough under the call. The direct pass sums what each spanning read loses, up to
        // one read's say, and keeps the gaps around the bounds of as many reads as can gain
        // the step's run-seeding gain.
        const double clamp = -std::log(opts.likelihood.min_mismap_prob);
        likelihood_params.span_rank = opts.read_consensus.reads_needed(clamp);
        likelihood_params.run_span_rank = opts.read_consensus.run_reads_needed(clamp);
        likelihood_params.span_loss_cap = clamp;
        likelihood_params.span_gap_reach = opts.read_consensus.run_max_junction;
    }

    auto owned_calculator = make_unique<GraphAlignedAlleleLikelihoodCalculator>(
        *graph, *rl.read_source, *rl.qual_scorer, *rl.plain_scorer,
        likelihood_params);
    GraphAlignedAlleleLikelihoodCalculator* graph_calculator = owned_calculator.get();
    rl.likelihood_calculator = std::move(owned_calculator);
    // Place the depth-rate windows on the reference paths, so that they do not depend
    // on the node numbering. A graph without positions keeps node-ID windows.
    if (const auto* position_graph = dynamic_cast<const PathPositionHandleGraph*>(graph)) {
        vector<path_handle_t> rate_paths;
        for (const string& ref_path : opts.ref_paths) {
            if (position_graph->has_path(ref_path)) {
                rate_paths.push_back(position_graph->get_path_handle(ref_path));
            }
        }
        graph_calculator->set_rate_reference(position_graph, rate_paths);
    }

    auto rl_caller = new ReadLikelihoodSnarlCaller(*rl.likelihood_calculator);

    rl_caller->set_share_discount(!opts.no_share_quality);
    rl_caller->set_depth_quality(opts.depth_quality);
    rl_caller->set_min_confidence(opts.min_confidence);

    rl.genotyper.reset(rl_caller);
}

void make_multipass_caller(ReadLikelihoodCaller& rl, const CallOptions& opts, PathHandleGraph* graph,
                           const SnarlManager* snarl_manager, const SnarlDistanceIndex* snarl_index,
                           TraversalFinder& traversal_finder, const vector<int>& ref_path_ploidies,
                           const Logger& logger) {
    // The caller reads the sites through the SnarlDecomposition interface, which a distance
    // index has. The adapter over the loaded snarls gives it the same sites as every other
    // caller.
    const handlegraph::SnarlDecomposition* decomposition = snarl_index;
    if (decomposition == nullptr) {
        try {
            rl.sites.reset(new SnarlManagerDecomposition(*snarl_manager, *graph));
        } catch (const std::invalid_argument&) {
            // The view throws only on a unary snarl, which only the cactus snarl finder makes.
            logger.error() << "the snarls include a unary snarl, which the read-likelihood path "
                           << "cannot call; find the snarls with vg snarls -A integrated, which "
                           << "makes none" << endl;
        }
        decomposition = rl.sites.get();
    }
    rl.output.reset(new SortedVCFWriter(opts.sample_name));
    rl.caller.reset(new multipass::MultiPassCaller(
        *dynamic_cast<PathPositionHandleGraph*>(graph), *rl.genotyper,
        *decomposition, *rl.output, opts.sample_name,
        dynamic_cast<SiteTraversalFinder&>(traversal_finder),
        multipass::ReferencePathTable(opts.ref_paths, opts.ref_path_offsets, ref_path_ploidies),
        opts.genotype_snarls, make_pair(opts.min_allele_len, opts.max_allele_len)));
}

/**
 * Estimate the sample's read coverage of a diploid region from its reads, for a call not given
 * --base-coverage. Return nothing where too few reference positions have reads (see
 * `multipass::estimate_coverage`). With --progress, report the estimate.
 */
static optional<double> estimate_base_coverage(const ReadLikelihoodCaller& rl, const CallOptions& opts,
                                               const PathHandleGraph* graph,
                                               const vector<int>& ref_path_ploidies) {
    const optional<PloidyRegions>& ploidy_regions = rl.settings.ploidy_regions;
    // The fragments of a gRef are alleles few samples carry, not the reference.
    vector<string> names;
    std::ranges::copy_if(opts.ref_paths, std::back_inserter(names), [](const string& name) {
        return !GrefCover::is_gref_fragment(name);
    });
    const multipass::CoverageEstimate estimate = multipass::estimate_coverage(
        *dynamic_cast<const PathPositionHandleGraph*>(graph), *rl.read_source, names,
        multipass::ReferencePathTable(opts.ref_paths, opts.ref_path_offsets, ref_path_ploidies),
        ploidy_regions.has_value() ? &*ploidy_regions : nullptr);
    if (opts.show_progress) {
        // Format the line in its own stream, so that the precision stays off `cerr`.
        std::ostringstream line;
        line << "[vg call] base coverage: ";
        if (estimate.coverage > 0) {
            line << std::fixed << std::setprecision(1) << estimate.coverage << "x, the median of ";
        } else {
            line << "not estimated, from ";
        }
        line << estimate.covered << " positions with reads of " << estimate.sampled
             << " diploid reference positions sampled";
        cerr << line.str() << endl;
    }
    return estimate.coverage > 0 ? optional<double>(estimate.coverage) : std::nullopt;
}

void configure_multipass_caller(ReadLikelihoodCaller& rl, CallOptions& opts, PathHandleGraph* graph,
                                const string& graph_filename, const GBZGraph* gbz,
                                const vector<int>& ref_path_ploidies, const Logger& logger) {
    // The read-likelihood caller marks the stretches of the reference that the GBZ's haplotypes
    // tag as carrying only reference sequence, with no panel haplotype having it.
    if (gbz != nullptr && gbz->gbz.index.tags.contains(multipass::REFERENCE_ONLY_TAG)) {
        const string value = gbz->gbz.index.tags.get(multipass::REFERENCE_ONLY_TAG);
        try {
            rl.settings.reference_only = multipass::parse_reference_only(value);
        } catch (const std::invalid_argument& error) {
            logger.error() << "the GBWT tag " << multipass::REFERENCE_ONLY_TAG << " of "
                           << graph_filename << " is malformed: " << error.what() << endl;
        }
    }
    rl.settings.off_reference_nesting = opts.off_ref_nesting;
    if (!opts.anchors_out.empty()) {
        // The anchor file names the read file, since its read offsets refer to those reads.
        rl.settings.anchors_path = opts.anchors_out;
        rl.settings.anchor_params = opts.anchor_params;
        rl.settings.anchors_graph_name = graph_filename;
        rl.settings.anchors_reads_source = opts.reads.reads_file();
        rl.settings.anchors_mismap_min = opts.likelihood.min_mismap_prob;
        rl.settings.fill_scores = FillScoreParams{.use_mapping_quality = opts.likelihood.use_mismap_term,
                                                 .min_mismap = opts.likelihood.min_mismap_prob,
                                                 .max_mismap = opts.likelihood.max_mismap_prob};
    }
    rl.settings.read_phasing = opts.read_phasing;
    rl.settings.read_phasing_params = opts.read_phasing_params;
    optional<double> coverage = opts.assembly.coverage;
    if (!coverage.has_value() && (opts.off_panel || opts.assembly.enabled)) {
        coverage = estimate_base_coverage(rl, opts, graph, ref_path_ploidies);
        rl.settings.assembly.coverage = coverage;
    }
    if (opts.off_panel) {
        // The reads are counted as they are fetched, from the first site on.
        EditCountParams count_params;
        if (coverage.value_or(0.0) > 0) {
            opts.off_panel_bar.scale_to_coverage(*coverage, count_params.min_fragments);
        }
        count_params.bar = &opts.off_panel_bar;
        rl.read_source->count_edits(graph, count_params);
        rl.settings.off_panel_reads = rl.read_source.get();
        rl.settings.off_panel_bar = opts.off_panel_bar;
    }
    rl.settings.read_source = rl.read_source.get();
    rl.settings.regenotype = opts.regenotype;
    rl.settings.regenotype_params = opts.regenotype_params;
    rl.settings.regenotype_passes = opts.regenotype_passes;
    rl.settings.group_candidates = opts.group_candidates;
    rl.settings.show_progress = opts.show_progress;
    rl.settings.marks_path = opts.marks_out;
    // A read source that fetches reads by node-ID window works best when snarls are called
    // in node-ID order, batched by its window, so that each fetched window serves many
    // sites in a row.
    if (dynamic_cast<WindowedSiteReadSource*>(rl.read_source.get()) != nullptr) {
        rl.settings.snarl_batch_window = opts.reads.window_size;
    }
    rl.caller->configure(rl.settings);
    rl.caller->add_header_lines();
}

void call_read_likelihood(ReadLikelihoodCaller& rl, const CallOptions& opts,
                          GraphCaller::RecurseType recurse_type, const Logger& logger) {
    // The MultiPassCaller visits the snarls in node-ID order, in the windows of a windowed read
    // source.
    if (opts.show_progress && dynamic_cast<WindowedSiteReadSource*>(rl.read_source.get()) != nullptr) {
        logger.info() << "Visiting snarls in node-ID order, window " << opts.reads.window_size << endl;
    }
    // Run every pass of the multipass caller.
    if (opts.show_progress) logger.info() << "Calling top-level snarls" << endl;
    rl.caller->call(recurse_type, [&]() {
        // The passes after the first use the read likelihoods that the first pass stored, and
        // read no more reads. So we free the read source's cached windows, which use the most
        // memory, before those passes run.
        if (auto* windowed = dynamic_cast<WindowedSiteReadSource*>(rl.read_source.get())) {
            size_t freed = windowed->drop_cached_windows();
            if (opts.show_progress) {
                logger.info() << "Freed the read cache: " << freed << " reads" << endl;
            }
        }
        // Each thread's handle on an indexed GAF keeps blocks it decompressed.
        if (auto* indexed_gaf = dynamic_cast<TabixGafSiteReadSource*>(rl.read_source.get())) {
            indexed_gaf->close_handles();
        }
        // The gaf-base processes hold caches of their own, and no more reads are needed.
        if (auto* gaf_base = dynamic_cast<GafBaseSiteReadSource*>(rl.read_source.get())) {
            gaf_base->stop_processes();
            if (opts.show_progress) {
                logger.info() << "Stopped the gaf-base processes" << endl;
            }
        }
    });
    if (opts.show_progress) {
        if (const auto* windowed = dynamic_cast<const WindowedSiteReadSource*>(rl.read_source.get())) {
            log_windowed_read_source_stats(logger, *windowed, opts.off_panel);
        }
    }

    if (opts.show_progress) {
        const auto* graph_calculator =
            dynamic_cast<const GraphAlignedAlleleLikelihoodCalculator*>(rl.likelihood_calculator.get());
        if (graph_calculator != nullptr && graph_calculator->rate_id_fallbacks() > 0) {
            logger.info() << graph_calculator->rate_id_fallbacks() << " sites had no reference "
                          << "position for their depth-rate window and used a node-ID window"
                          << endl;
        }
    }
}

}
}
