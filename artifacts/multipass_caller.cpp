#include <atomic>
#include <cstdlib>
#include <fstream>
#include <limits>
#include <numeric>

#include <omp.h>

#include "multipass_caller.hpp"
#include "symbolic_allele.hpp"
#include "output_file.hpp"
#include "windowed_read_source.hpp"
#include "../src/utility.hpp"

namespace vg::multipass {

MultiPassCaller::MultiPassCaller(const PathPositionHandleGraph& graph,
                                 ReadLikelihoodSnarlCaller& genotyper,
                                 const SnarlDecomposition& decomposition,
                                 SortedVCFWriter& output, const string& sample_name,
                                 SiteTraversalFinder& traversal_finder,
                                 ReferencePathTable ref_paths, bool genotype_snarls,
                                 const pair<size_t, size_t>& allele_length_range) :
    graph(graph),
    snarl_caller(genotyper),
    sites(decomposition, graph),
    walker(sites, graph),
    output(output),
    sample_name(sample_name),
    ref_paths(std::move(ref_paths)),
    genotype_snarls(genotype_snarls),
    splicer(graph, sites, phase_table),
    flat_records({
        .graph = graph,
        .sites = sites,
        .splicer = splicer,
        .linker = linker,
        .phase_table = phase_table,
        .read_strands = read_strands,
        .rendered_sites = rendered_sites,
        .block_records = block_records,
        .output = output,
    }),
    assembly_marks(graph, sites, splicer),
    site_emitter({
        .graph = graph,
        .sites = sites,
        .genotyper = genotyper,
        .splicer = splicer,
        .linker = linker,
        .phase_table = phase_table,
        .read_strands = read_strands,
        .rendered_sites = rendered_sites,
        .flat_records = flat_records,
        .block_records = block_records,
        .assembly_marks = assembly_marks,
        .sample_name = this->sample_name,
        .output = output,
    }),
    candidates(graph, traversal_finder, this->ref_paths, allele_length_range),
    record_renderer(phase_table, read_strands, linker, anchor_collector, fill_anchors)
{
    site_emitter.genotype_snarls = genotype_snarls;
    // Every call info this caller writes is the read-likelihood genotyper's, which writes GL in
    // colexicographic order.
    site_emitter.gl_layout = GLLayout::Colexicographic;
    install_widgets();
}

void MultiPassCaller::call(GraphCaller::RecurseType recurse_type,
                           const function<void()>& release_reads_now) {
    release_reads = release_reads_now;
    // Sized here rather than inside the parallel region that writes it.
    staged_sites.start(max((size_t)get_thread_count(), (size_t)omp_get_max_threads()));
    if (off_panel.is_enabled()) {
        off_panel.open(max((size_t)get_thread_count(), (size_t)omp_get_max_threads()));
    }
    // Configured here, once call_main has set nested calling and off-reference descent.
    tree_genotyper.configure(
        TreeGenotyper::Parts{
            .graph = &graph,
            .candidates = &candidates,
            .genotyper = &snarl_caller,
            .linker = &linker,
            .staged_sites = &staged_sites,
            .descent_policy = &descent_policy,
            .descent_counters = &descent_counters,
            .ploidy_regions = &ploidy_regions,
            .ref_paths = &ref_paths,
            .site_id = [this](const handle_t& start, const handle_t& end) {
                return site_name(graph, start, end, output.translation());
            },
            .edit_source = off_panel.source(),
            .read_source = settings.read_source,
            .edit_outcomes = off_panel.outcomes(),
            .sites = &sites,
        },
        TreeGenotyper::Options{
            .nested_calling = settings.nested_calling,
            .off_reference = settings.off_reference_nesting,
            .group_candidates = settings.group_candidates,
            .edit_bar = off_panel.bar(),
        });

    // Place the fill points before the direct pass, and have the read source pass each window it
    // fetches whole to the fill anchors, which place the reads crossing that window's points while
    // the window is in memory. The fill windows must be the source's windows, or
    // `resolve_window_reads` takes none of them; `settings.snarl_batch_window` is the
    // source's window. The observer adds nothing to the source's tallies of read starts or to
    // its off-panel candidates, so it cannot change a genotype.
    const size_t fill_window = settings.snarl_batch_window > 0 ? settings.snarl_batch_window
                                                                   : FILL_READ_WINDOW;
    const bool fill_reads = fill_anchors.is_enabled() && settings.read_source != nullptr;
    if (fill_reads) {
        fill_anchors.place_points(graph, fill_window);
        settings.read_source->set_window_observer(
            [this](nid_t first, nid_t last, const SiteReadSource::WindowReads& reads) {
                fill_anchors.resolve_window_reads(first, last, reads);
            });
    }

    // The direct pass.
    walker.walk(recurse_type, settings.snarl_batch_window, settings.show_progress,
                [&](const net_handle_t& site) { return tree_genotyper.genotype(site); });
    if (off_panel.is_enabled()) {
        // The edit sites no site holds. A windowed source has counted only the windows the sites
        // fetched, so first it counts every window of the called reference paths: then it has the
        // candidates the in-memory source counts from all its reads.
        count_reference_windows();
        tree_genotyper.genotype_top_level_edits(off_panel.source()->counted_edit_candidates());
    }
    if (const auto* windowed = dynamic_cast<const WindowedSiteReadSource*>(settings.read_source)) {
        // The stretches of the reference whose reads no site's fetch examined.
        graph.for_each_path_handle([&](const path_handle_t& path) {
            if (ref_paths.contains(graph.get_path_name(path))) {
                add_limit_count(Limit::unexamined_reference,
                                unexamined_stretches(graph, path, [&](nid_t id) {
                                    return windowed->examined(id);
                                }));
            }
        });
    }
    if (settings.show_progress) {
        report_descent_instrumentation();
    }
    if (fill_reads) {
        // No fetch is running between the passes, so the observer can be removed. Then place the
        // reads at the fill points of the windows the direct pass never fetched whole, while the
        // read source is open. No pass after the direct pass reads reads, and this query adds
        // nothing to the source's tallies of read starts or to its off-panel candidates, so it
        // cannot change a genotype.
        settings.read_source->set_window_observer(nullptr);
        fill_anchors.place(sites);
        fill_anchors.resolve_reads(*settings.read_source);
    }
    release_reads();

    // Round 1's linkage pass, then read phasing and any further rounds, then the render.
    run_linkage_pass();
    phase_and_regenotype();
    render_retained_records();
    // Anchors are collected while records are built, so they are written afterwards. Does nothing
    // unless anchors are on. The render marked the called walks across the fill points, so the
    // fill anchors are made now.
    if (fill_anchors.is_enabled()) {
        fill_anchors.add_anchors(anchor_collector);
    }
    anchor_collector.write(sample_name);
    if (fill_anchors.is_enabled() && anchor_collector.is_enabled()) {
        fill_anchors.report(cerr);
    }

    // The reports, and the mosaic, need to know which sites have a line, so they come last.
    finalise_linkage_outputs();
    off_panel.report(tree_genotyper.edit_nodes_after_pass());
    site_emitter.report_declined();
    if (no_panel.has_value()) {
        no_panel->write_blocks(graph, ref_paths, ploidy_regions, output);
    }
    assembly_marks.write(settings.marks_path, no_panel, assembly.counts().unused);
    block_records.report();
}

void MultiPassCaller::count_reference_windows() const {
    const SiteReadSource* source = off_panel.source();
    if (dynamic_cast<const WindowedSiteReadSource*>(source) == nullptr) {
        // The in-memory source counted every read when it loaded them.
        return;
    }
    vector<nid_t> nodes;
    graph.for_each_path_handle([&](const path_handle_t& path) {
        if (ref_paths.contains(graph.get_path_name(path))) {
            graph.for_each_step_in_path(path, [&](const step_handle_t& step) {
                nodes.push_back(graph.get_id(graph.get_handle_of_step(step)));
            });
        }
    });
    std::ranges::sort(nodes);
    auto repeats = std::ranges::unique(nodes);
    nodes.erase(repeats.begin(), repeats.end());
    // Looking up a window's candidates fetches and counts the window if no site did. The nodes
    // are sorted, so each window's are consecutive, and the windows are looked up in parallel.
    vector<size_t> window_starts;
    for (size_t i = 0; i < nodes.size(); ++i) {
        if (i == 0 || !source->fetched_together(nodes[window_starts.back()], nodes[i])) {
            window_starts.push_back(i);
        }
    }
    const size_t windows = window_starts.size();
    window_starts.push_back(nodes.size());
#pragma omp parallel for schedule(dynamic, 1)
    for (size_t w = 0; w < windows; ++w) {
        const vector<nid_t> in_window(nodes.begin() + window_starts[w],
                                      nodes.begin() + window_starts[w + 1]);
        source->for_each_edit_candidate(in_window, [](const EditCandidate&) {});
    }
}

LimitCount unexamined_stretches(const PathHandleGraph& graph, const path_handle_t& path,
                                const function<bool(nid_t)>& examined) {
    LimitCount found;
    size_t open = 0;
    bool in_stretch = false;
    auto close = [&]() {
        if (in_stretch) {
            found.note(open, open, 0);
        }
        in_stretch = false;
        open = 0;
    };
    graph.for_each_step_in_path(path, [&](const step_handle_t& step) {
        const handle_t handle = graph.get_handle_of_step(step);
        if (examined(graph.get_id(handle))) {
            close();
        } else {
            in_stretch = true;
            open += graph.get_length(handle);
        }
    });
    close();
    return found;
}

string MultiPassCaller::record_id_of_site(const net_handle_t& site) const {
    if (sites.is_edit(site)) {
        auto found = edit_record_ids.find(sites.canonical(site));
        return found != edit_record_ids.end() ? found->second : string();
    }
    return site_name(graph, sites.get_site_start(site), sites.get_site_end(site),
                     output.translation());
}

void MultiPassCaller::report_descent_instrumentation() const {
    size_t total = 0;
    for (int d = 0; d < 16; ++d) {
        total += descent_counters.depth_hist[d].load();
    }
    if (total == 0) {
        // Nested descent did not run.
        return;
    }
    cerr << "[vg call] descent depth:";
    for (int d = 1; d < 16; ++d) {
        size_t n = descent_counters.depth_hist[d].load();
        if (n > 0) {
            cerr << " " << d << "=" << n;
        }
    }
    cerr << " (" << total << " child calls)" << endl;
    if (descent_counters.child_multi_crossing.load() > 0) {
        cerr << "[vg call] descent: " << descent_counters.child_multi_crossing.load()
             << " children a called traversal enters more than once; visits after the first are"
             << " masked, so each contributes one copy and its first crossing's distance" << endl;
    }
    cerr << "[vg call] descent skipped: " << descent_counters.skipped_no_copy.load()
         << " children no called allele reaches, " << descent_counters.skipped_no_ref.load()
         << " with no reference path through them" << endl;
    if (descent_counters.off_reference.load() > 0 || descent_counters.no_ref_recorded.load() > 0) {
        cerr << "[vg call] off-reference nested: " << descent_counters.off_reference.load()
             << " chains the reference does not cross were descended into, "
             << descent_counters.no_ref_recorded.load() << " recorded into the linkage layer with no line;"
             << " copies 0/1/2 = " << descent_counters.no_ref_copies[0].load() << "/"
             << descent_counters.no_ref_copies[1].load() << "/" << descent_counters.no_ref_copies[2].load() << endl;
    }
}

void MultiPassCaller::index_route_fragments() {
    route_fragments = vg::multipass::index_route_fragments(
        graph, [&](const string& name) { return ref_paths.contains(name); },
        [&](const string& name) { return (int64_t)ref_paths.offset_of(name); });
    block_records.set_route_fragments(&route_fragments);
}

void MultiPassCaller::add_header_lines() {
    if (no_panel.has_value()) {
        NoPanelMarks::add_header_lines(output);
    }
    site_emitter.add_header_lines(off_panel.is_enabled());
    if (settings.flatten_records) {
        block_records.add_header_lines(output);
    }
}

void MultiPassCaller::install_widgets() {
    const SiteReader reader{
        .graph = &graph,
        .sites = &sites,
        .genotyper = &snarl_caller,
    };
    linker.set_site_reader(reader);
    rescorer.set_site_reader(reader);
    descent_policy.configure(&graph, &sites, &descent_counters);
}

void MultiPassCaller::rerun_linkage_pass() {
    if (!linker.enabled()) {
        return;
    }
    // Give the linkage model the corrected likelihoods, then run the linkage pass again in full, so that
    // every child is reassessed against its parent's new chosen pair, as on the first pass.
    linker.resync(staged_sites);
    run_linkage_pass();
}

void MultiPassCaller::phase_reads() {
    // Read phasing changes the linkage model's phase, so it does not run without it.
    if (linker.enabled()) {
        read_phaser.phase(staged_sites, phase_table, read_strands,
                          [this](const string& contig, size_t phase_set) {
                              return phase_set_id(contig, phase_set);
                          });
    }
}

bool MultiPassCaller::rescore() {
    // Re-genotyping changes the likelihoods the linkage model chooses from, so it does not run
    // without it.
    return linker.enabled()
           && rescorer.rescore(staged_sites, phase_table, read_strands, temper_fit,
                               [this](const string& contig, size_t phase_set) {
                                   return phase_set_id(contig, phase_set);
                               },
                               settings.show_progress);
}

bool MultiPassCaller::run_regenotyping_round(size_t round, RoundHistory& history) {
    const RoundHistory::State before = RoundHistory::state(staged_sites, linker.collector());
    if (round == 2) {
        // Remember round 1's genotypes.
        history.remember(before);
    }
    const bool calls_moved = rescore();
    // Choose the genotypes even when the correction moved no direct call. It has already changed
    // every site's likelihoods in place, and GL is written from them.
    rerun_linkage_pass();
    phase_reads();
    const RoundHistory::State after = RoundHistory::state(staged_sites, linker.collector());
    const size_t moved = RoundHistory::changed(before, after);
    cerr << "[vg call] re-genotyping round " << round << ": " << moved
         << " chosen genotypes moved" << endl;
    if (!calls_moved) {
        cerr << "[vg call] re-genotyping: the correction moved no site's direct call;"
             << " stopping after round " << round << endl;
        return false;
    }
    if (moved == 0) {
        cerr << "[vg call] re-genotyping: converged after " << round << " rounds" << endl;
        return false;
    }
    if (const size_t entered = history.first_round_with(after); entered != 0) {
        cerr << "[vg call] re-genotyping: LIMIT CYCLE of period "
             << (history.rounds() - entered + 1) << ", entered at round " << entered
             << ". The iteration does not converge and no round of a cycle is more"
             << " the answer than another; stopping here and reporting it rather than"
             << " presenting round " << round << " as a fixed point" << endl;
        return false;
    }
    history.remember(after);
    if (round == rescorer.passes()) {
        if (rescorer.passes() == 2) {
            // This is the default number of passes.
            cerr << "[vg call] re-genotyping: one correction round applied; the iteration"
                 << " was not run further (--regeno-passes)" << endl;
        } else {
            cerr << "[vg call] re-genotyping: NOT CONVERGED and no repeated state seen --"
                 << " still moving " << moved << " genotypes at the round cap of "
                 << rescorer.passes() << ". A cycle longer than the rounds run"
                 << " cannot be detected, so raise the cap before concluding there is"
                 << " none" << endl;
        }
    }
    return true;
}

ReadConsensusStep::Parts MultiPassCaller::read_consensus_parts() {
    return ReadConsensusStep::Parts{
        .graph = &graph,
        .sites = &sites,
        .genotyper = &snarl_caller,
        .tree_genotyper = &tree_genotyper,
        .linker = &linker,
        .staged_sites = &staged_sites,
        .phase_table = &phase_table,
        .read_strands = &read_strands,
        .read_source = settings.read_source,
    };
}

void MultiPassCaller::add_read_consensus_alleles() {
    if ((!read_consensus.enabled() && !assembly.enabled()) || !linker.enabled()) {
        return;
    }
    // The step asks which strand each read is on, so the read strand table needs its sums, as
    // the render builds them. No round of re-genotyping has run, so the calibration is the
    // temper re-genotyping was given, or else one fitted here.
    const RegenotypeParams& regenotyping = rescorer.params();
    read_strands.build_lambda(
        phase_table.calls(),
        [&](const string& contig, size_t phase_set) { return phase_set_id(contig, phase_set); },
        StrandCalibration{std::max(regenotyping.temper, 0.0),
                          regenotyping.ceiling < 0.0 ? 1.0 : regenotyping.ceiling},
        regenotyping);
    // The reads realigned to the assembled alleles are written again only with the GAF.
    proposal_step.set_keep_realigned(!graph_out.gaf_path.empty());
    const size_t changed = proposal_step.run(read_consensus, assembly, read_consensus_parts());
    // The step fetched reads, which no later pass does.
    release_reads();
    if (changed > 0) {
        // The sites that gained an allele have new calls, so choose the genotypes and phase the
        // reads again, as a re-genotyping round does after its correction.
        rerun_linkage_pass();
        phase_reads();
    }
}

void MultiPassCaller::phase_and_regenotype() {
    // Round 1 ends with read phasing. Its linkage pass has already run.
    phase_reads();
    add_read_consensus_alleles();
    if (rescorer.enabled() && rescorer.passes() >= 2) {
        // Remember every state the rounds reach, so that a cycle is recognised.
        RoundHistory history;
        for (size_t round = 2; round <= rescorer.passes(); ++round) {
            if (!run_regenotyping_round(round, history)) {
                break;
            }
        }
    } else {
        // With one pass, compute and report the correction, and keep nothing.
        rescore();
    }
    // The junctions of the assembled sites, reported once the phase is final.
    AssembledJunctions junctions;
    if (assembly.enabled() && linker.enabled()) {
        junctions = report_assembled_junctions(staged_sites, phase_table, read_strands, cerr);
    }
    if (read_consensus.enabled() || assembly.enabled()) {
        proposal_step.count_called(read_consensus_parts());
    }
    if (read_consensus.enabled()) {
        const ReadConsensusCounts& consensus = read_consensus.counts();
        proposal_step.report(cerr, consensus);
        LimitCount left_alone;
        left_alone.times = consensus.over_cap;
        add_limit_count(Limit::consensus_cap, left_alone);
        add_limit_count(Limit::consensus_read_bases, consensus.long_reads);
    }
    if (assembly.enabled()) {
        const AssemblyCounts& assembled = assembly.counts();
        proposal_step.report_assembly(cerr, assembled);
        add_limit_count(Limit::asm_read_window, assembled.short_reads);
        add_limit_count(Limit::scaffold_no_anchor, assembled.scaffolder.no_anchor);
        add_limit_count(Limit::scaffold_min_anchors, assembled.scaffolder.min_anchors);
        add_limit_count(Limit::scaffold_jump, assembled.scaffolder.jump);
        add_limit_count(Limit::scaffold_flank_edge, assembled.scaffolder.flank_edge);
        add_limit_count(Limit::scaffold_band, assembled.scaffolder.band);
        cerr << "[vg call] assembly: " << junctions.linked + junctions.unlinked
             << " junctions of assembled sites: " << junctions.linked << " linked by reads, "
             << junctions.unlinked << " with no read linking them, whose phase is not from reads"
             << endl;
    }
}

void MultiPassCaller::render_retained_records() {
    // Each read's strand log-odds, for the anchors collected during the render and the hand-off.
    // Read phasing is done, so `read_strands` is final here.
    read_strands.build_lambda(
        phase_table.calls(),
        [&](const string& contig, size_t phase_set) { return phase_set_id(contig, phase_set); },
        rescorer.last_counters().calibration,
        rescorer.params());
    // The phase, before any record is built, so that each record is phased as it is rendered. Also
    // before the hand-off, which collects anchors for the records that get no line
    // (`no_reference`) and reads the frozen phase to order them. If read
    // phasing ran, the phase table already carries its swaps.
    phase_table.freeze_for_render(settings.emit_phasing);
    optional<NestedRecordCheck> nested_check;
    const bool check_paths = graph_out.enabled() && graph_out.check;
    if (settings.nested_calling && settings.check_output) {
        nested_check.emplace();
    }
    record_renderer.render(
        staged_sites,
        [&](StagedSite& site, const vector<int>& genotype) { return site_emitter.write_site(site, genotype); },
        settings.show_progress,
        [&]() {
            splicer.index(staged_sites, settings.emit_phasing);
            rendered_sites = staged_sites.by_key();
            if (settings.flatten_records) {
                flat_records.plan(staged_sites);
            }
            assembly_marks.collect(staged_sites);
            if (nested_check || check_paths) {
                // Each strand at each top-level site, as the splicer spells it, before the sites
                // are freed as they are rendered.
                // A run of flat records is one region, from its first site; its strands are
                // unordered where its records are unphased.
                staged_sites.for_each([&](const StagedSite& site) {
                    if (site.placement.parent_record_key != 0 || site.alleles.ref_allele < 0
                        || (site.flat && site.flat->origin > 0)
                        || flat_records.is_withheld(site.record_key)) {
                        return;
                    }
                    if (check_paths && !sites.is_edit(site.net)) {
                        strands_across.push_back(strand_across(site));
                    }
                    if (!nested_check) {
                        return;
                    }
                    // The site is placed as its record is, for its contig and position.
                    SiteRecord placed{};
                    place_record(graph, CalledSite{sites.get_site_start(site.net), sites.get_site_end(site.net),
                                                   site.reference.path_name, site.reference.offset, site.genotype, 0, 0, 0},
                                 nullptr, placed);
                    StrandRegion region{site.id, placed.variant.sequenceName, placed.variant.position,
                                        site.alleles.sequence(graph, site.alleles.ref_allele),
                                        {splicer.strand_sequence(site, 0), splicer.strand_sequence(site, 1)}};
                    if (site.flat) {
                        const FlatRun& run = *site.flat->run;
                        region.ref = run.reference;
                        for (size_t strand = 0; strand < 2; ++strand) {
                            region.strands[strand].reset();
                            if (strand < run.strands.size() && run.phase_set >= 0) {
                                region.strands[strand] = run.strands[strand].sequence;
                            }
                        }
                    }
                    (sites.is_edit(site.net) ? nested_check->edit_sites : nested_check->regions)
                        .push_back(std::move(region));
                });
            }
            if (mosaic_writer.is_enabled()) {
                // The mosaic needs each strand as the records spell it at every top-level
                // site, and the sites are freed as they are rendered. The phase is final here.
                StrandAlleles& kept = mosaic_writer.strand_alleles();
                staged_sites.for_each([&](const StagedSite& site) {
                    if (site.placement.parent_record_key != 0) {
                        return;
                    }
                    const bool edit_site = sites.is_edit(site.net);
                    kept.unphased_parents += (size_t)(splicer.has_children(site.record_key)
                                                      && !phase_table.rendered(site.record_key));
                    for (int strand = 0; strand < 2; ++strand) {
                        Traversal walk;
                        StepSequences steps;
                        const optional<int> trav = splicer.strand_traversal(site, strand);
                        if (!trav) {
                            continue;
                        }
                        if (!edit_site) {
                            splicer.strand_walk(site, strand, walk, steps);
                            kept.add_site(graph, site.record_key, strand, walk, steps);
                            if (graph_out.enabled() && !walk.empty()
                                && *trav < (int)site.alleles.realigned.size()
                                && site.alleles.realigned[*trav] != nullptr) {
                                rebuilt_reads.push_back(RebuiltSiteReads{
                                    strand,
                                    gbwt::Node::encode(graph.get_id(walk.front()), graph.get_is_reverse(walk.front())),
                                    gbwt::Node::encode(graph.get_id(walk.back()), graph.get_is_reverse(walk.back())),
                                    site.alleles.realigned[*trav]});
                            }
                        } else if (!site.alleles.spelled_by_walk(*trav)) {
                            kept.add_edit_site(graph, site.record_key, strand,
                                               site.alleles.walks[*trav],
                                               site.alleles.edits[*trav]);
                        }
                    }
                });
            }
        });
    if (nested_check) {
        check_nested_records(*nested_check);
    }
    rendered_sites.clear();
    flat_records.clear();
    assembly_marks.clear_sites();
    staged_sites.for_each([&](StagedSite& site) {
        if (sites.is_edit(site.net)) {
            edit_record_ids.emplace(sites.canonical(site.net), site.id);
        }
    });
    splicer.clear();
    staged_sites.release_unrendered();
}

StrandAcross MultiPassCaller::strand_across(const StagedSite& site) const {
    StrandAcross across;
    if (site.flat) {
        const FlatRun& run = *site.flat->run;
        across.start = gbwt::Node::encode(graph.get_id(run.reference_walk.steps.front()),
                                          graph.get_is_reverse(run.reference_walk.steps.front()));
        across.end = gbwt::Node::encode(graph.get_id(run.reference_walk.steps.back()),
                                        graph.get_is_reverse(run.reference_walk.steps.back()));
        for (size_t strand = 0; strand < 2 && strand < run.strands.size() && run.phase_set >= 0; ++strand) {
            const SpelledWalk& walk = run.strands[strand].walk;
            vector<string> steps;
            for (size_t k = 0; k + 1 < walk.starts.size(); ++k) {
                steps.push_back(run.strands[strand].sequence.substr(walk.starts[k], walk.starts[k + 1] - walk.starts[k]));
            }
            if (steps.size() >= 2) {
                across.strands[strand] = bases_between_bounds(steps, graph.get_sequence(walk.steps.front()),
                                                              graph.get_sequence(walk.steps.back()));
            }
        }
        return across;
    }
    const handle_t start = sites.get_site_start(site.net);
    const handle_t end = sites.get_site_end(site.net);
    across.start = gbwt::Node::encode(graph.get_id(start), graph.get_is_reverse(start));
    across.end = gbwt::Node::encode(graph.get_id(end), graph.get_is_reverse(end));
    for (int strand = 0; strand < 2; ++strand) {
        Traversal walk;
        StepSequences steps;
        if (splicer.strand_traversal(site, strand) && splicer.strand_walk(site, strand, walk, steps)
            && walk.size() >= 2) {
            vector<string> bases;
            for (size_t k = 0; k < walk.size(); ++k) {
                bases.push_back(steps.empty() ? graph.get_sequence(walk[k]) : steps[k]);
            }
            across.strands[strand] = bases_between_bounds(bases, graph.get_sequence(walk.front()),
                                                          graph.get_sequence(walk.back()));
        }
    }
    return across;
}

void MultiPassCaller::check_nested_records(NestedRecordCheck& regions) const {
    output.for_each_line([&](const string& text) {
        if (optional<WrittenLine> line = parse_written_line(text)) {
            regions.lines.push_back(std::move(*line));
        }
    });
    size_t unphased = 0;
    const vector<string> failures = regions.check(unphased);
    cerr << "[vg call] nested check: " << regions.lines.size() << " lines, " << failures.size() << " FAILED; "
         << unphased << " regions with no phase not checked" << endl;
    for (const string& failure : failures) {
        cerr << "[vg call] nested check FAILED: " << failure << endl;
    }
}

/// Count the bytes of a map of genotype likelihoods, with an estimate of 48 bytes per map node.
static size_t gl_bytes(const map<vector<int>, double>& gl) {
    size_t n = 0;
    for (const auto& kv : gl) {
        n += 48 + kv.first.capacity() * sizeof(int) + sizeof(double);
    }
    return n;
}

/// Add the memory that the read-likelihood score of a staged site keeps to the totals.
static void measure_score(const SiteScore& rl, size_t& bytes, size_t& gls) {
    for (const auto& kv : rl.genotype_lls) {
        ++gls;
        bytes += 48 + kv.first.capacity() * sizeof(int) + sizeof(double);
    }
    if (rl.anchor_evidence != nullptr) {
        bytes += rl.anchor_evidence->bytes();
    }
    if (rl.phase_evidence != nullptr) {
        bytes += rl.phase_evidence->bytes();
    }
    if (rl.uncorrected_lls != nullptr) {
        bytes += gl_bytes(*rl.uncorrected_lls);
    }
    bytes += rl.scored_traversals.capacity() * sizeof(Traversal)
             + rl.allele_support.capacity() * sizeof(double);
    if (rl.alt_ploidy_info != nullptr) {
        const auto& alt = *rl.alt_ploidy_info;
        bytes += alt.scored_traversals.capacity() * sizeof(Traversal)
                 + alt.allele_support.capacity() * sizeof(double);
        if (alt.uncorrected_lls != nullptr) {
            bytes += gl_bytes(*alt.uncorrected_lls);
        }
        for (const auto& kv : alt.genotype_lls) {
            ++gls;
            bytes += 48 + kv.first.capacity() * sizeof(int) + sizeof(double);
        }
    }
}

/// Add the memory that a staged site keeps to the totals.
static void measure_staged(const StagedSite& rec, size_t& bytes, size_t& visits, size_t& gls) {
    bytes += sizeof(StagedSite) + rec.reference.path_name.capacity()
             + rec.genotype.capacity() * sizeof(int)
             + (rec.panel_cache ? rec.panel_cache->capacity() * sizeof(int) : 0);
    bytes += rec.alleles.walks.capacity() * sizeof(Traversal);
    for (const Traversal& t : rec.alleles.walks) {
        visits += t.size();
        bytes += t.capacity() * sizeof(handle_t);
    }
    bytes += rec.children.chains.capacity() * sizeof(ChildChain)
             + rec.children.entries.capacity() * sizeof(rec.children.entries[0]);
    if (rec.score != nullptr) {
        measure_score(*rec.score, bytes, gls);
    }
}

void MultiPassCaller::report_linkage_pass(const GenotypeLinker::PassCounts& counts) {
    const vector<StagedSite>& pending = staged_sites.nested();
    // Walk the objects in parallel. The totals are sums, so they do not depend on how the walk is
    // split.
    size_t retained_bytes = 0;
    size_t retained_visits = 0;
    size_t retained_gls = 0;
#pragma omp parallel reduction(+ : retained_bytes, retained_visits, retained_gls)
    {
        for (size_t q = 0; q < staged_sites.queue_count(); ++q) {
            const vector<StagedSite>& queue = staged_sites.queue(q);
#pragma omp for schedule(dynamic, 4096) nowait
            for (size_t r = 0; r < queue.size(); ++r) {
                measure_staged(queue[r], retained_bytes, retained_visits, retained_gls);
            }
        }
#pragma omp for schedule(dynamic, 4096) nowait
        for (size_t r = 0; r < pending.size(); ++r) {
            measure_staged(pending[r], retained_bytes, retained_visits, retained_gls);
        }
    }
    // Add the read-phasing evidence.
    for (const PhaseSite& ps : read_strands.sites()) {
        retained_bytes += sizeof(PhaseSite) + ps.read_key.capacity() * sizeof(uint64_t)
                          + ps.q0.capacity() * sizeof(float) + ps.c.capacity() * sizeof(float);
    }
    retained_bytes += read_strands.flips().size() * (sizeof(size_t) + 16);
    // The sites the linkage pass will not revise are the top-level ones, and the children that
    // RecurseOnFail reaches without a ploidy override.
    cerr << "[vg call] retained for rendering: " << staged_sites.queued_count()
         << " snarls the linkage pass will not revise, plus " << pending.size()
         << " nested chains; " << (retained_bytes / (1024.0 * 1024.0)) << " MB over "
         << retained_visits << " traversal visits and " << retained_gls
         << " genotype likelihoods" << endl;
    cerr << "[vg call] linkage pass exits: " << counts.no_crossing
         << " dropped because no parent candidate crosses them, " << counts.no_chosen
         << " whose parent's chosen pair could not be read, " << counts.unrenderable
         << " unrenderable so left unrevised, " << counts.ploidy_unscored
         << " stranded at a ploidy the direct pass never scored" << endl;
    cerr << "[vg call] single direct pass: " << pending.size() << " nested chains retained over "
         << (counts.levels + 1) << " levels; " << counts.revised << " revised, "
         << counts.gained << " reachable only under the chosen parent, " << counts.retracted
         << " retracted";
    if (counts.unspecifiable > 0) {
        cerr << ", " << counts.unspecifiable << " dropped from the layer because the site's "
             << "compact allele space could not be built";
    }
    cerr << endl;
}

void MultiPassCaller::run_linkage_pass() {
    const GenotypeLinker::PassCounts counts = linker.link(staged_sites, phase_table, settings.emit_phasing);
    if (settings.show_progress) {
        report_linkage_pass(counts);
    }
}

void MultiPassCaller::set_linkage(LinkageCollector* collector, const gbwt::GBWT* gbwt,
                                  const vector<size_t>* sequence_to_haplotype) {
    this->panel_lookup = PanelLookup(&graph, gbwt, sequence_to_haplotype,
                                     collector != nullptr ? collector->panel_size() : 0);
    linker.configure(collector, &panel_lookup);
}

size_t MultiPassCaller::phase_set_id(const string& contig, size_t phase_set) {
    return phase_set_ids.emplace(make_pair(contig, phase_set), phase_set_ids.size()).first->second;
}

void MultiPassCaller::finalise_linkage_outputs() {
    // Built after every record has been rendered, since the mosaic needs to know which sites have
    // a line, which is not known while genotypes are being resolved.
    if (!linker.enabled()) {
        return;
    }
    // Read from the collector, since each PhaseCall's `emitted` was copied before any line was
    // written.
    const std::unordered_set<size_t> emitted_records = linker.collector()->emitted_records();
    size_t unexplained = 0;
    size_t order_arbitrary = 0;
    // Count the phased sites, separating those that became records from those that did not.
    size_t phased_unwritten = 0;
    for (const LinkageCollector::PhaseCall& pc : phase_table.calls()) {
        if (emitted_records.count(pc.record_key) == 0) {
            // Phased, since its children take their strand from it, but not a record, so it is kept
            // out of the mosaic and the record counts.
            ++phased_unwritten;
            continue;
        }
        // Count only the strands a site has. A haploid site has one strand and an empty slot, and
        // the empty slot can be either: a haploid contig fills the first slot, while a nested site
        // on its parent's second strand fills the second.
        const bool first_unexplained = pc.hap_first == LinkageModel::NO_HAPLOTYPE;
        const bool second_unexplained = pc.hap_second == LinkageModel::NO_HAPLOTYPE;
        if (pc.ploidy == 1 ? (first_unexplained && second_unexplained)
                           : (first_unexplained || second_unexplained)) {
            ++unexplained;
        }
        if (pc.order_arbitrary) {
            ++order_arbitrary;
        }
    }
    linker.report();
    if (settings.emit_phasing) {
        // At sites where a strand names no panel haplotype, the phase across them rests on the
        // transitions alone.
        cerr << "[vg call] phasing: " << (phase_table.calls().size() - phased_unwritten)
             << " sites phased, " << unexplained
             << " with a strand the panel does not explain" << endl;
        if (phased_unwritten > 0) {
            // Sites that wrote no VCF line but are phased. A parent whose alleles differ only inside
            // its children is written as the reference and has no line, and its children still need
            // to know which of its strands carries the chain.
            cerr << "[vg call] phasing: " << phased_unwritten
                 << " collapsed sites phased with no line of their own, so their children can"
                 << " inherit a strand" << endl;
        }
        if (order_arbitrary > 0) {
            // Heterozygous sites where no panel haplotype on either strand carries either called
            // allele. The record is still phased and in the phase set, but its order came from
            // sorting the pair, so it is arbitrary.
            cerr << "[vg call] phasing: " << order_arbitrary
                 << " heterozygous sites carry an allele order the panel does not determine"
                 << endl;
        }
    }
    if (mosaic_writer.is_enabled()) {
        // Records only: the mosaic's segments are runs over sites of the call set, and it accounts
        // for exactly the written records.
        vector<LinkageCollector::PhaseCall> written;
        written.reserve(phase_table.calls().size());
        for (const LinkageCollector::PhaseCall& pc : phase_table.calls()) {
            if (emitted_records.count(pc.record_key) != 0) {
                written.push_back(pc);
            }
        }
        // The mosaic also covers the genotyped sites with no record, since a strand's
        // haplotype can take another allele than the called one there too.
        mosaic_writer.unphased_records() = site_emitter.take_unphased_records();
        mosaic_writer.write(written, panel_lookup, sample_name, phase_table.calls(), graph);
        if (graph_out.enabled()) {
            write_graph_out();
        }
    }
}

void MultiPassCaller::write_graph_out() {
    // The mosaic runs from the first top-level site to the last; the strands are the reference
    // beyond them.
    vector<CalledPath>& paths = mosaic_writer.called_paths();
    const size_t not_extended = run_to_reference_ends(graph, ref_paths, paths);
    OutputGraph out(graph, paths, graph_out.split);
    cerr << "[vg call] graph-out: " << paths.size() << " called paths, " << out.new_nodes()
         << " new nodes, " << out.split_nodes() << " nodes split" << endl;
    if (not_extended > 0) {
        // A strand's first or last path ends on a node the reference path does not visit once,
        // forward, or its contig has no single reference path, so it stops short of the end.
        cerr << "[vg call] graph-out: " << not_extended
             << " called path ends not run to the end of the reference path" << endl;
    }
    const bool check = graph_out.check;
    size_t compared = 0;
    const vector<string> failures =
        check ? check_graph_out(out, paths, graph, strands_across, compared) : vector<string>();
    strands_across.clear();
    for (const string& failure : failures) {
        cerr << "[vg call] graph-out check FAILED: " << failure << endl;
    }
    GafCounts counts;
    if (!graph_out.graph_path.empty()) {
        write_maybe_compressed(graph_out.graph_path, graph_out.compress, [&](ostream& file) {
            out.write_gfa(file, *panel_lookup.gbwt(), paths, sample_name + ".vgcall");
        });
        if (graph_out.split) {
            write_maybe_compressed(graph_out.graph_path + ".translation", false,
                                   [&](ostream& table) { out.write_translation(table); });
        }
    }
    if (!graph_out.fasta_path.empty()) {
        // Compressed where the name says so, with BGZF, which a FASTA index can be made of.
        write_maybe_compressed(graph_out.fasta_path, graph_out.fasta_path.ends_with(".gz"),
                               [&](ostream& file) {
            out.write_fasta(file, paths, sample_name + ".vgcall");
        });
    }
    if (!graph_out.gaf_path.empty()) {
        // A read's PS is the VCF's, which names its phase set within the contig.
        vector<size_t> phase_set_of(phase_set_ids.size());
        for (const auto& [contig_and_ps, id] : phase_set_ids) {
            phase_set_of[id] = contig_and_ps.second;
        }
        counts = write_gaf(
            graph_out.reads_gaf, graph_out.gaf_path, out, paths, rebuilt_reads,
            [&](string_view name) -> optional<pair<int, size_t>> {
                optional<pair<int, size_t>> found = read_strands.read_strand_of(name);
                if (found && found->second < phase_set_of.size()) {
                    found->second = phase_set_of[found->second];
                    return found;
                }
                return std::nullopt;
            },
            graph_out.split, graph_out.check);
        cerr << "[vg call] gaf-out: " << counts.records << " records, " << counts.tagged
             << " with a strand; " << counts.moved_reads << " reads moved to a rebuilt allele as "
             << counts.moved_records << " records, " << counts.not_moved << " left as they were"
             << endl;
    }
    if (check) {
        cerr << "[vg call] graph-out check: " << paths.size() << " paths, " << compared
             << " site strands compared, " << counts.moved_records << " moved records checked; "
             << failures.size() + counts.check_failed << " FAILED" << endl;
    }
    rebuilt_reads.clear();
}

void MultiPassCaller::configure(const Settings& new_settings) {
    if (configured) {
        throw std::logic_error("MultiPassCaller::configure called twice");
    }
    configured = true;
    settings = new_settings;
    candidates.set_max_snarl_edges(settings.max_snarl_edges);
    if (settings.ploidy_regions.has_value()) {
        ploidy_regions = *settings.ploidy_regions;
    }
    if (settings.read_consensus.enabled) {
        read_consensus.set_options(settings.read_consensus);
    }
    if (settings.assembly.enabled) {
        assembly.set_options(settings.assembly);
        assembly_marks.enable();
    }
    if (settings.flatten_records && settings.off_reference_nesting) {
        index_route_fragments();
    }
    settings.emit_phasing = settings.linkage != nullptr
                            && (settings.emit_phasing || !settings.mosaic.path.empty());
    flat_records.set_emit_phasing(settings.emit_phasing);
    if (settings.linkage != nullptr) {
        set_linkage(settings.linkage, settings.gbwt, settings.sequence_to_haplotype);
        mosaic_writer.set_params(settings.mosaic);
        graph_out = settings.graph_out;
        graph_out.check = settings.check_output;
    }
    site_emitter.configure({
        .nested_calling = settings.nested_calling,
        .flatten_records = settings.flatten_records,
        .emit_phasing = settings.emit_phasing,
        .keep_unphased = graph_out.enabled(),
        .consensus_alleles = read_consensus.enabled(),
        .assembled_alleles = assembly.enabled(),
        .min_confidence = settings.linkage_min_confidence,
    });
    if (!settings.anchors_path.empty()) {
        anchor_collector.configure(settings.anchors_path, settings.anchor_params,
                                   settings.anchors_graph_name, settings.anchors_reads_source,
                                   settings.anchors_mismap_min);
        fill_anchors.configure(settings.anchor_params.fill_spacing, settings.fill_scores,
                               settings.anchor_params.min_read_score);
    }
    read_phaser.configure(settings.read_phasing, settings.read_phasing_params);
    if (settings.off_panel_reads != nullptr) {
        off_panel.configure(settings.off_panel_reads, settings.off_panel_bar);
    }
    rescorer.configure(settings.regenotype, settings.regenotype_params, settings.regenotype_passes);
    if (settings.reference_only.has_value()) {
        set_reference_only(*settings.reference_only);
    }
}

void MultiPassCaller::set_reference_only(const vector<ReferenceOnlyStretch>& stretches) {
    no_panel.emplace(stretches, graph, ref_paths);
    const NoPanelMarks* marks = &*no_panel;
    output.set_record_edit([marks](vcflib::Variant& record) { marks->mark(record); });
}

}
