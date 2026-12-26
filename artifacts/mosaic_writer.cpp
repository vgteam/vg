#include "mosaic_writer.hpp"
#include "contig_row_writer.hpp"
#include "linkage_hmm.hpp"
#include "output_file.hpp"
#include "../src/gref.hpp"
#include "../src/utility.hpp"

#include <algorithm>
#include <fstream>
#include <iostream>
#include <iterator>
#include <numeric>
#include <ostream>
#include <span>
#include <sstream>
#include <string>
#include <unordered_map>
#include <utility>
#include <vector>

namespace vg::multipass {

using namespace std;

namespace {

/// Write the mosaic's header lines, for `sample_name`, to `out`.
///
/// The header states two things the rows do not: which reference the positions are in, since a
/// graph can hold several references with the same contig names, and what each hap_index means,
/// since the index is internal to the run.
void write_header(ostream& out, const MosaicParams& params, const string& sample_name) {
    out << "#mosaic-version\t6\n";
    out << "#graph\t" << params.graph_name << "\n";
    out << "#sample\t" << sample_name << "\n";
    // gRef fragments are counted, not listed: a cover can name thousands of contigs, and each row
    // names its own.
    size_t gref_fragments = 0;
    for (const string& ref : params.reference_paths) {
        if (GrefCover::is_gref_name(ref)) {
            ++gref_fragments;
            continue;
        }
        out << "#reference\t" << ref << "\n";
    }
    if (gref_fragments > 0) {
        out << "#gref-fragments\t" << gref_fragments << "\n";
    }
    out << "#decoding\tconstrained-viterbi\n";
    out << "#patch\t" << (params.patch_gaps ? "reference" : "none") << "\n";
    out << "#nested\t" << (params.keep_nested ? "kept" : "merged") << "\n";
    out << "#unexplained\t" << (params.connect_unexplained ? "connected" : "broken") << "\n";
    out << "#note\tref_start/ref_end are advisory, in the #reference coordinate system; "
        << "start_node/end_node are the authoritative anchors and are intrinsic to the graph.\n";
    out << "#note\tsegments are maximal runs on one panel haplotype; walk the haplotype from "
        << "start_node to end_node to reconstruct it. * means the strand traverses this stretch "
        << "and the panel cannot name a haplotype for it. A site a strand does not traverse is "
        << "simply absent from that strand's rows.\n";
    out << "#note\thap_index ref marks a stretch FILLED WITH THE REFERENCE because no panel "
        << "haplotype could be carried across it. It is walkable like any other row. With sites=. "
        << "it filled a boundary between two segments and covers no called site; with a site count "
        << "it replaced a haplotype the graph does not carry across that segment. Either way the "
        << "reference is a poor proxy for the sample, so the fill is marked rather than blended in; "
        << "its span is start_node..end_node. --no-mosaic-patch-gaps leaves the gap instead.\n";
    out << "#note\tend_node is the NEXT segment's start_node, so consecutive segments of one "
        << "strand meet at a shared node and the strand is ONE WALK: concatenate them, counting "
        << "each junction once. (contig, strand, fragment) is the identity of that walk.\n";
    out << "#note\tWhich haplotype covers the stretch between two segments' sites is ARBITRARY: no "
        << "called site lies in it, so nothing distinguishes the earlier haplotype from the later "
        << "one and a recombination anywhere inside is equally consistent. Extending the earlier "
        << "one is a convention. The crossover is BRACKETED by that stretch, not located within "
        << "it, and a consumer reading the boundary as the crossover point will over-trust it.\n";
    out << "#note\thap_index is internal to this run; haplotype (sample#phase) is the portable "
        << "identifier and names a haplotype, not a single GBWT path.\n";
    for (size_t h = 0; h < params.haplotype_names.size(); ++h) {
        out << "#haplotype\t" << h << "\t" << params.haplotype_names[h] << "\n";
    }
    out << "#note\tstart_node and end_node are ORIENTED node ids, id * 2 + is_reverse. Node "
        << "identity alone does not make a walk: two segments can share a node and traverse it in "
        << "opposite directions. (start_node, gbwt_offset) is therefore the GBWT position "
        << "outright -- extract() it and follow LF() to end_node, with no locate and no "
        << "r-index.\n";
    out << "#note\ta segment never spans a GBWT fragment boundary, so one position walks the "
        << "whole of it; a haplotype in several fragments yields several segments.\n";
    out << "#note\ta fragment is a PATH: its rows join end to start, on the same oriented node, "
        << "and expand to an exact walk in the graph. A row that cannot be walked in the direction "
        << "the fragment has reached starts a new fragment instead -- an inversion boundary is the "
        << "usual reason, and X+ followed by X- is not a walk. A row with no position at all "
        << "(gbwt_offset .) is alone in its fragment, so it never sits inside a walk.\n";
    out << "#note\tan A row gives a stretch of a strand where the strand is not what its H "
        << "rows spell. start_node and end_node are oriented as in H rows. walk is the "
        << "strand's node walk from start_node to end_node, both included, written >id for a "
        << "node read forwards and <id for one read backwards. A row is for a top-level site, "
        << "with its two bound nodes as start_node and end_node, or for one node, which is "
        << "both. The strand it gives is the one the VCF's records spell there, with the "
        << "called alleles of the sites nested in the site.\n";
    out << "#note\tto apply an A row, take the walk its fragment's H rows spell, and at each "
        << "visit of start_node find the next visit of end_node. Replace the visits between "
        << "the two with the steps of walk between its first and last. Then give each step of "
        << "walk its entry of bases. No two A rows of a strand change the same visit, so "
        << "they apply in any order.\n";
    out << "#note\tbases is . where walk is a walk of the graph and every step of it has "
        << "the bases of its node. Otherwise it has one entry per step of walk, separated by "
        << "commas: the bases the strand has at that step, read along walk. Within an entry "
        << "* stands for the bases the visit already has, so * alone leaves a step as it is. "
        << "An entry can end with + and bases, or with + alone: those bases, or none, lie "
        << "after the step on no node, and the next step follows them without an edge of the "
        << "graph. A site's row leaves the bases of its two bound nodes to the rows of those "
        << "nodes.\n";
    out << "#H\tcontig\tstrand\tfragment\tref_start\tref_end\tstart_node\tend_node"
        << "\thap_index\thaplotype\tsites\tgbwt_offset\n";
    out << "#A\tcontig\tstrand\tfragment\tstart_node\tend_node\twalk\tbases\n";
}

/// Return the reference's index in the panel, for filling a gap no haplotype can cross, or
/// NO_HAPLOTYPE if the reference is not a panel haplotype.
///
/// The index follows GBWT metadata order, so it is found by name. The panel names haplotypes as
/// sample#phase (CHM13#0), so the contig is dropped from each reference path name
/// (CHM13#0#chr20) before matching.
size_t reference_haplotype(const MosaicParams& params) {
    for (const string& full : params.reference_paths) {
        // A gRef cover is stitched together from many donors, and it is not in the panel.
        if (GrefCover::is_gref_derived(full)) {
            continue;
        }
        const size_t h1 = full.find('#');
        const size_t h2 = h1 == string::npos ? string::npos : full.find('#', h1 + 1);
        const string base = h2 == string::npos ? full : full.substr(0, h2);
        for (size_t k = 0; k < params.haplotype_names.size(); ++k) {
            if (params.haplotype_names[k] == base) {
                return k;
            }
        }
    }
    return LinkageModel::NO_HAPLOTYPE;
}

/// Return the range of `phasing` that each contig's sites occupy, as [first, past-the-end)
/// pairs. The phasing is grouped by contig.
vector<pair<size_t, size_t>> contig_ranges(const vector<PhaseCall>& phasing) {
    vector<pair<size_t, size_t>> contigs;
    for (size_t i = 0; i < phasing.size();) {
        size_t j = i;
        while (j < phasing.size() && phasing[j].contig == phasing[i].contig) {
            ++j;
        }
        contigs.emplace_back(i, j);
        i = j;
    }
    return contigs;
}

/// Print the counters of the boundaries and rows the mosaic writer handled to stderr.
void report_counters(const MosaicCounters& counters) {
    cerr << "[vg call] mosaic: " << counters.extended.load()
         << " segment boundaries closed by extending right, " << counters.extended_left.load()
         << " by extending left instead, " << counters.patched.load()
         << " filled with the reference because neither haplotype could be carried across, "
         << counters.gap_left.load() << " left as a gap" << endl;
    cerr << "[vg call] mosaic: " << counters.nested_enter.load()
         << " boundaries where the walk enters a child snarl, " << counters.nested_leave.load()
         << " where it leaves one -- both stated at the CHILD's boundary node" << endl;
    cerr << "[vg call] mosaic: " << counters.direction_broken.load()
         << " rows walked against the carried direction, each standing alone (inversions)" << endl;
    cerr << "[vg call] mosaic: " << counters.unwalkable.load()
         << " segments name a haplotype the graph does not carry across them, of which "
         << counters.head_clipped.load() << " are a clipped head whose remainder is walkable; "
         << counters.row_to_ref.load() << " rewritten as a reference substitution" << endl;
    if (counters.rows_unwalked.load() != 0) {
        cerr << "[vg call] mosaic: " << counters.rows_unwalked.load()
             << " rows neither their haplotype nor the reference walks across, each starting"
             << " a new fragment that drops its steps up to the next phased site" << endl;
    }
}

/// Print the counters of the `A` rows to stderr.
void report_allele_rows(const MosaicCounters& counters, const StrandAlleles& alleles) {
    cerr << "[vg call] mosaic: " << counters.allele_rows.load() << " allele rows, of which "
         << counters.allele_rows_node.load() << " are of one node, "
         << counters.allele_rows_with_bases.load() << " give bases and "
         << counters.allele_rows_unwritten.load() << " are at sites with no VCF line; "
         << counters.strands_compared.load()
         << " strands of top-level sites compared with the walk" << endl;
    cerr << "[vg call] mosaic: no allele row could be written for "
         << counters.strands_not_crossed.load()
         << " strands of sites the strand's walk does not cross, "
         << counters.strands_backward.load() << " of sites it crosses backwards, "
         << alleles.bound_changed << " that change a bound node of their site, and "
         << counters.node_changes_unwritten.load()
         << " nodes an edit site changes inside a site or off the walk; "
         << alleles.unphased_parents << " sites with sites under them have no phase" << endl;
}

} // namespace

void MosaicWriter::write(const vector<PhaseCall>& phasing, const PanelLookup& panel,
                         const string& sample_name, const vector<PhaseCall>& genotyped,
                         const HandleGraph& graph) {
    // Without a file, the rows are made only for the called paths, and written nowhere.
    ofstream file;
    std::ostream nowhere(nullptr);
    if (!params.path.empty()) {
        file = open_output_file(params.path);
    }
    ostream& out = params.path.empty() ? nowhere : file;
    write_header(out, params, sample_name);

    const size_t reference_hap = reference_haplotype(params);
    cerr << "[vg call] mosaic: reference ";
    if (reference_hap == LinkageModel::NO_HAPLOTYPE) {
        cerr << "is NOT a panel haplotype, so gaps cannot be patched with it";
    } else {
        cerr << "is panel haplotype " << reference_hap;
    }
    cerr << endl;

    // Each contig is written by one thread into a buffer of its own, and the buffers are written
    // out in the phasing's order, so the file is as one pass writes it. Contigs are started
    // largest first, so that the longest ones do not start last.
    const vector<pair<size_t, size_t>> contigs = contig_ranges(phasing);
    vector<size_t> order(contigs.size());
    std::iota(order.begin(), order.end(), 0);
    std::ranges::stable_sort(order, [&](size_t a, size_t b) {
        return contigs[a].second - contigs[a].first > contigs[b].second - contigs[b].first;
    });
    // Each contig's genotyped sites are grouped as the phasing is.
    unordered_map<string, pair<size_t, size_t>> genotyped_of_contig;
    for (const auto& [first, past] : contig_ranges(genotyped)) {
        genotyped_of_contig.emplace(genotyped[first].contig, make_pair(first, past));
    }
    // Each strand of each contig is written by a writer of its own, since a strand's rows depend
    // only on its own sites: a contig of one strand leaves its second writer nothing to write.
    // The buffers are written out contig by contig, each contig's first strand first, as one
    // writer for both strands writes them.
    constexpr size_t STRANDS = 2;
    const size_t tasks = contigs.size() * STRANDS;
    vector<string> rows(tasks);
    vector<size_t> segments(tasks, 0);
    vector<size_t> unexplained(tasks, 0);
    vector<vector<CalledPath>> called(params.called_paths ? tasks : 0);
#pragma omp parallel for schedule(dynamic, 1)
    for (size_t k = 0; k < tasks; ++k) {
        const size_t c = order[k / STRANDS];
        const auto strand = static_cast<int>(k % STRANDS);
        const size_t task = c * STRANDS + strand;
        ostringstream contig_rows;
        ExactInputs exact;
        const auto [first, past] = genotyped_of_contig.at(phasing[contigs[c].first].contig);
        exact.genotyped = std::span<const PhaseCall>(genotyped).subspan(first, past - first);
        exact.alleles = &alleles;
        exact.graph = &graph;
        exact.called = params.called_paths ? &called[task] : nullptr;
        exact.unphased = &unphased;
        ContigRowWriter writer(
            std::span<const PhaseCall>(phasing).subspan(contigs[c].first,
                                                        contigs[c].second - contigs[c].first),
            panel, reference_hap, params, counters, contig_rows,
            exact, strand);
        writer.write();
        rows[task] = contig_rows.str();
        segments[task] = writer.rows_written();
        unexplained[task] = writer.unexplained_rows();
    }
    size_t total_segments = 0;
    size_t unexplained_segments = 0;
    for (size_t task = 0; task < tasks; ++task) {
        out << rows[task];
        total_segments += segments[task];
        unexplained_segments += unexplained[task];
        if (params.called_paths) {
            std::ranges::move(called[task], std::back_inserter(paths));
        }
    }
    if (!params.path.empty()) {
        close_output_file(file, params.path);
    }
    cerr << "[vg call] mosaic: " << total_segments << " segments over " << phasing.size()
         << " sites, written to " << params.path << endl;
    cerr << "[vg call] mosaic: " << unexplained_segments
         << " segments the panel cannot name a haplotype for" << endl;
    report_counters(counters);
    report_allele_rows(counters, alleles);
}

}
