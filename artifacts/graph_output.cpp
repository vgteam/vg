#include "graph_output.hpp"

#include <iostream>
#include <optional>

#include "output_file.hpp"

/** \file
 * Implements the writer of the output graph, GAF and FASTA.
 */

namespace vg::multipass {

StrandAcross GraphOutput::strand_across(const StagedSite& site) const {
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

void GraphOutput::note_rebuilt_reads(const StagedSite& site, int strand, int trav,
                                     const Traversal& walk) {
    if (!walk.empty() && trav < (int)site.alleles.realigned.size()
        && site.alleles.realigned[trav] != nullptr) {
        rebuilt_reads.push_back(RebuiltSiteReads{
            strand,
            gbwt::Node::encode(graph.get_id(walk.front()), graph.get_is_reverse(walk.front())),
            gbwt::Node::encode(graph.get_id(walk.back()), graph.get_is_reverse(walk.back())),
            site.alleles.realigned[trav]});
    }
}

void GraphOutput::write(vector<CalledPath>& paths, const ReferencePathTable& ref_paths,
                        const gbwt::GBWT& panel, const ReadStrandTable& read_strands,
                        const map<pair<string, size_t>, size_t>& phase_set_ids,
                        const string& sample_name) {
    // The mosaic runs from the first top-level site to the last; the strands are the reference
    // beyond them.
    const size_t not_extended = run_to_reference_ends(graph, ref_paths, paths);
    OutputGraph out(graph, paths, params.split);
    cerr << "[vg call] graph-out: " << paths.size() << " called paths, " << out.new_nodes()
         << " new nodes, " << out.split_nodes() << " nodes split" << endl;
    if (not_extended > 0) {
        // A strand's first or last path ends on a node the reference path does not visit once,
        // forward, or its contig has no single reference path, so it stops short of the end.
        cerr << "[vg call] graph-out: " << not_extended
             << " called path ends not run to the end of the reference path" << endl;
    }
    const bool check = params.check;
    size_t compared = 0;
    const vector<string> failures =
        check ? check_graph_out(out, paths, graph, strands_across, compared) : vector<string>();
    strands_across.clear();
    for (const string& failure : failures) {
        cerr << "[vg call] graph-out check FAILED: " << failure << endl;
    }
    GafCounts counts;
    if (!params.graph_path.empty()) {
        write_maybe_compressed(params.graph_path, params.compress, [&](ostream& file) {
            out.write_gfa(file, panel, paths, sample_name + ".vgcall");
        });
        if (params.split) {
            write_maybe_compressed(params.graph_path + ".translation", false,
                                   [&](ostream& table) { out.write_translation(table); });
        }
    }
    if (!params.fasta_path.empty()) {
        // Compressed where the name says so, with BGZF, which a FASTA index can be made of.
        write_maybe_compressed(params.fasta_path, params.fasta_path.ends_with(".gz"),
                               [&](ostream& file) {
            out.write_fasta(file, paths, sample_name + ".vgcall");
        });
    }
    if (!params.gaf_path.empty()) {
        // A read's PS is the VCF's, which names its phase set within the contig.
        vector<size_t> phase_set_of(phase_set_ids.size());
        for (const auto& [contig_and_ps, id] : phase_set_ids) {
            phase_set_of[id] = contig_and_ps.second;
        }
        counts = write_gaf(
            params.reads_gaf, params.gaf_path, out, paths, rebuilt_reads,
            [&](string_view name) -> optional<pair<int, size_t>> {
                optional<pair<int, size_t>> found = read_strands.read_strand_of(name);
                if (found && found->second < phase_set_of.size()) {
                    found->second = phase_set_of[found->second];
                    return found;
                }
                return std::nullopt;
            },
            params.split, params.check);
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

}
