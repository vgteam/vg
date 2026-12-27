#include <algorithm>
#include <array>
#include <limits>
#include <map>
#include <numeric>
#include <ranges>
#include <set>
#include <unordered_set>
#include <optional>
#include <stdexcept>

#include "block_records.hpp"
#include "../src/gref.hpp"
#include "../src/path.hpp"
#include "../src/utility.hpp"

namespace vg::multipass {

/// The header line of INFO/SB.
static const char* const SB_HEADER_LINE =
    "##INFO=<ID=SB,Number=2,Type=Integer,Description=\"Index and count of this "
    "flat record among the flat records of its top-level snarl, or of its run of "
    "snarls; the count can be 1. A flat record's ID is the snarl's ID with _ and the "
    "index appended. DOUBLE COUNTING: the per-sample evidence is the SNARL's, repeated "
    "on every flat record, not apportioned between them -- AD, GL, GQ, GQI, GP and QUAL "
    "are identical across the set, because the genotype likelihood was computed over "
    "whole-snarl traversals. DP, DR and BL are per-site read counts. So any consumer "
    "that sums, averages or otherwise aggregates evidence across records must group by "
    "the snarl's ID first and count each snarl once. Records without SB are site "
    "records: the only record their snarl emitted.\">";

/// The header line of INFO/FL.
static const char* const FL_HEADER_LINE =
    "##INFO=<ID=FL,Number=0,Type=Flag,Description=\"Flat record: a "
    "base-level difference between the strands and the reference over a run of neighbouring "
    "top-level sites of one chain, or over one top-level site, where each strand is spelled "
    "with the called alleles of the sites of the run, of the sites nested in them and of the "
    "edit sites between them, which have no other records. Each strand is aligned to the "
    "reference by itself. A run of mismatches is one record, and so is a gap, with the "
    "reference base before it. The differences of the strands that cover the same reference "
    "bases are one record, with GT 1|1, 1|2, 1|0 or 0|1. A strand with no difference there is "
    "0, or * where another of its records covers some of those bases. The record belongs to the innermost of those sites whose reference "
    "allele holds the bases it replaces, or those on either side of an insertion, and whose "
    "genotype gives each strand an allele; to the site they "
    "are nested in where several side by side hold it; and to the run's first site where "
    "none does. The ID is that site's ID with _ and the record's index among its records "
    "(INFO/SB) appended. QUAL and the FORMAT fields other than GT and PS are those of that "
    "site, with AD and GL taken through its allele each strand carries. AT is the walk of "
    "the reference, or of a strand with the allele, that spells exactly the allele's bases, "
    "or . where no walk of whole nodes does\">";

/// The header line of INFO/RT.
static const char* const RT_HEADER_LINE =
    "##INFO=<ID=RT,Number=A,Type=String,Description=\"Route of a parent flat record through "
    "selected gRef fragments, per ALT, or . for an ALT with none. Pieces are joined by |, in ALT "
    "order, each F:start-end@offset: the ALT has the bases start to end of contig F (1-based, "
    "inclusive, in the fragment's unclipped coordinates) from its 0-based offset. A record is "
    "a parent where its strand follows at least 50 bases of F inside it, and some strand's "
    "record differs from F on that stretch of F. It keeps the reference bases it has without "
    "routes; its ALT is the strand's bases with each such piece given F's own bases, and the "
    "records on contig F inside start-end, those of the strands that carry the ALT, give each "
    "strand's own bases there. Overlapping parents are one, so two strands that differ only "
    "inside a piece share an ALT. A parent's alleles keep their common first and last bases. Its AT "
    "is . for an ALT with a route\">";

/// A description of each `FlatRefusal`, in the order of the enum.
static constexpr auto g_flat_refuse_name = std::to_array<const char*>({
    "no genotype is written",
    "the site has no phase",
    "the strands of the phase do not carry the written genotype",
    "the resolved reference is not the site's reference allele",
    "the aligner reached its limit",
    "a gap at the first base of the site has no reference base before it",
    "a strand cannot be spelled along the run",
});
static_assert(g_flat_refuse_name.size() == (size_t)FlatRefusal::Count,
              "g_flat_refuse_name must have one entry per FlatRefusal value");

namespace {

/// What the reference and each strand spell over one flat record.
struct ClusterSpelling {
    /// The first visit of the reference traversal in the cluster.
    int vb = 0;
    /// The visit of the reference traversal after the cluster.
    int ve = 0;
    /// The sequence of the reference over the cluster.
    string ref_str;
    /// For each slot, the sequence of its allele over the cluster.
    vector<string> slot_str;
    /// For each slot, whether it holds an allele marker, which spells nothing.
    vector<bool> slot_marker;
    /// Whether the alleles keep their common first and last bases, as those of a parent do, so
    /// that its route still places the fragment's bases in its ALT.
    bool keep_ends = false;
};

/// The strands of the part of a flat run that one site writes, aligned to the run's reference.
class FlatAlignment {
public:
    /// Make the alignment of `flat`, which must outlive it.
    explicit FlatAlignment(const FlatSite& flat) : flat(flat), run(*flat.run) {}

    /// Get the number of strands.
    size_t slot_count() const { return run.strands.size(); }

    /// Get the traversal of the site that strand `s` carries.
    int traversal_of(size_t s) const { return flat.travs[s]; }

    /// Get the offset of reference offset `v` from the first base of the site.
    size_t ref_offset(int v) const { return (size_t)v - flat.origin; }

    /// Return the records the site writes.
    vector<FlatCut> difference_clusters() const {
        vector<FlatCut> cuts;
        for (const size_t cut : flat.cuts) {
            cuts.push_back(run.cuts[cut]);
        }
        return cuts;
    }

    /// Return what the reference and each strand spell for the record `cut`: its difference on
    /// the strands that have it, and the reference on the others.
    ClusterSpelling spell_cluster(const FlatCut& cut) const {
        const FlatDifference& difference = cut.difference;
        ClusterSpelling spelling;
        spelling.vb = cut.begin();
        spelling.ve = (int)difference.ref_end;
        spelling.ref_str = spell_reference(spelling.vb, spelling.ve);
        spelling.slot_marker.assign(run.strands.size(), false);
        for (size_t s = 0; s < run.strands.size(); ++s) {
            const optional<FlatDifference>& own = cut.on_strand[s];
            spelling.slot_str.push_back(
                own ? spell_reference(spelling.vb, (int)own->ref_begin) + own->alt
                    : (cut.star[s] ? "*" : spelling.ref_str));
            // A strand not on the fragment a run is cut against has no allele there.
            spelling.slot_marker[s] = s < run.absent.size() && run.absent[s];
            spelling.keep_ends = spelling.keep_ends || (own && !own->route.empty());
        }
        return spelling;
    }

    /// Return the reference bases at offsets [vb, ve).
    string spell_reference(int vb, int ve) const {
        return run.reference.substr((size_t)vb, (size_t)(ve - vb));
    }

private:
    const FlatSite& flat;
    const FlatRun& run;
};

/// The alleles of a block record, numbered as VCF numbers them, and its genotype.
struct BlockAlleles {
    /// The sequence of each allele, the reference first.
    vector<string> alleles;
    /// For each allele, the site allele it takes its evidence from: the one the same strand
    /// carries at the site.
    vector<int> site_of_block;
    /// For each slot of the genotype, its allele, or MISSING_ALLELE_MARKER.
    vector<int> block_gt;

    /// Return whether no two alleles stand for one site allele.
    bool one_to_one() const {
        return set<int>(site_of_block.begin(), site_of_block.end()).size() == site_of_block.size();
    }
};

/// Number the alleles of a block record, giving slots that spell the same sequence one allele,
/// as the site record does.
///
/// Two strands that take different routes to the same sequence are then homozygous.
/// `trav_to_allele` gives the site allele of each traversal.
BlockAlleles number_block_alleles(const ClusterSpelling& spelling, const FlatAlignment& alignment,
                                  const map<int, int>& trav_to_allele) {
    BlockAlleles block;
    map<string, int> allele_to_gt;
    allele_to_gt[spelling.ref_str] = 0;
    block.alleles.push_back(spelling.ref_str);
    block.site_of_block.push_back(0);
    block.block_gt.assign(alignment.slot_count(), MISSING_ALLELE_MARKER);
    for (size_t s = 0; s < alignment.slot_count(); ++s) {
        if (spelling.slot_marker[s] || spelling.slot_str[s] == "*") {
            continue;
        }
        if (auto found = allele_to_gt.find(spelling.slot_str[s]); found != allele_to_gt.end()) {
            block.block_gt[s] = found->second;
            continue;
        }
        auto a = (int)block.alleles.size();
        allele_to_gt[spelling.slot_str[s]] = a;
        block.alleles.push_back(spelling.slot_str[s]);
        auto sa = trav_to_allele.find(alignment.traversal_of(s));
        block.site_of_block.push_back(sa != trav_to_allele.end() ? sa->second : 0);
        block.block_gt[s] = a;
    }
    // A strand that another record changes here is "*", the last allele.
    for (size_t s = 0; s < alignment.slot_count(); ++s) {
        if (!spelling.slot_marker[s] && spelling.slot_str[s] == "*") {
            if (block.alleles.back() != "*") {
                auto sa = trav_to_allele.find(alignment.traversal_of(s));
                block.alleles.emplace_back("*");
                block.site_of_block.push_back(sa != trav_to_allele.end() ? sa->second : 0);
            }
            block.block_gt[s] = (int)block.alleles.size() - 1;
        }
    }
    return block;
}

/// Return the first GT entry of `sample_name` in `site`, or null if it has none.
const string* site_gt_text(const vcflib::Variant& site, const string& sample_name) {
    auto site_gt = site.samples.find(sample_name);
    if (site_gt == site.samples.end()) {
        return nullptr;
    }
    auto gt_field = site_gt->second.find("GT");
    if (gt_field == site_gt->second.end() || gt_field->second.empty()) {
        return nullptr;
    }
    return &gt_field->second[0];
}

/// The GT of a block record, and whether the record keeps the phase set of the site.
struct BlockGenotype {
    /// The GT text.
    string gt;
    /// Whether the GT is phased, so that PS still applies.
    bool keep_phase_set = false;
};

/// Return the GT of a block record whose slots are the strands of the site's phase, in order.
///
/// The GT is phased, and the record keeps the phase set of the site, unless the site GT
/// `site_gt` is missing or unphased.
BlockGenotype strand_block_genotype(const string* site_gt, const vector<int>& block_gt) {
    BlockGenotype result;
    result.keep_phase_set = site_gt != nullptr && site_gt->find('/') == string::npos;
    for (size_t s = 0; s < block_gt.size(); ++s) {
        result.gt += block_gt[s] == MISSING_ALLELE_MARKER ? string(".")
                                                          : std::to_string(block_gt[s]);
        if (s + 1 != block_gt.size()) {
            result.gt += result.keep_phase_set ? '|' : '/';
        }
    }
    return result;
}

/// Return the GL of a block record, taken from the GL of the site, or nothing if an entry it
/// needs is missing.
///
/// `site_allele_count` is the number of alleles of the site, and `gl_layout` the order of both
/// GLs. Only a haploid or diploid genotype has a GL.
optional<vector<string>> block_likelihoods(const vector<string>& site_gl, size_t site_allele_count,
                                           const BlockAlleles& block, GLLayout gl_layout) {
    const size_t k = block.alleles.size();
    vector<string> gl;
    if (block.block_gt.size() == 1) {
        gl.resize(k);
        for (size_t a = 0; a < k; ++a) {
            auto si = (size_t)block.site_of_block[a];
            if (si >= site_gl.size()) {
                return std::nullopt;
            }
            gl[a] = site_gl[si];
        }
        return gl;
    }
    if (block.block_gt.size() != 2) {
        return std::nullopt;
    }
    gl.resize(k * (k + 1) / 2);
    for (size_t j = 0; j < k; ++j) {
        for (size_t i = 0; i <= j; ++i) {
            auto si = (size_t)block.site_of_block[i];
            auto sj = (size_t)block.site_of_block[j];
            size_t src = gl_genotype_index(std::min(si, sj), std::max(si, sj), site_allele_count,
                                           gl_layout);
            size_t dst = gl_genotype_index(i, j, k, gl_layout);
            if (src >= site_gl.size() || dst >= gl.size()) {
                return std::nullopt;
            }
            gl[dst] = site_gl[src];
        }
    }
    return gl;
}

/// Copy AD and GL from the site onto a block record, through the site allele of each block
/// allele.
///
/// Every block of a site so reports the same evidence. INFO/SB lets a consumer count it once.
void copy_site_evidence(vcflib::Variant& b_var, const vcflib::Variant& site,
                        const string& sample_name, const BlockAlleles& block,
                        GLLayout gl_layout) {
    auto& fmt = b_var.samples[sample_name];
    auto site_fmt = site.samples.find(sample_name);
    if (site_fmt == site.samples.end()) {
        return;
    }
    if (auto site_ad = site_fmt->second.find("AD"); site_ad != site_fmt->second.end()) {
        vector<string> ad;
        for (size_t a = 0; a < block.alleles.size(); ++a) {
            auto si = (size_t)block.site_of_block[a];
            ad.push_back(si < site_ad->second.size() ? site_ad->second[si] : "0");
        }
        fmt["AD"] = ad;
    }
    auto site_gl = site_fmt->second.find("GL");
    if (site_gl == site_fmt->second.end()
        || std::ranges::any_of(block.block_gt, [](int a) { return a < 0; })) {
        return;
    }
    optional<vector<string>> gl =
        block_likelihoods(site_gl->second, site.alleles.size(), block, gl_layout);
    if (gl) {
        fmt["GL"] = *gl;
    } else {
        fmt.erase("GL");
        std::erase(b_var.format, "GL");
    }
}

/**
 * A cutter that cuts the record of a site into flat records, one for each of the site's records
 * of its run (`FlatAlignment`), which aligns the strands to the resolved reference base by base.
 *
 * Each record copies every field of the site record that it does not redefine.
 */
class BlockCutter {
public:
    /// Make a cutter for the site record `record`, aligned as `alignment`.
    ///
    /// The block records are for `sample_name`. `gl_layout` is the order of GL in the site record.
    BlockCutter(const FlatAlignment& alignment, const SiteRecord& record,
                const string& sample_name, GLLayout gl_layout)
        : alignment(alignment), record(record), sample_name(sample_name), gl_layout(gl_layout) {}

    /// Cut each of `clusters`, from `difference_clusters()` of the alignment, into a record, and
    /// add it to `built`. A cluster starts at the reference base before an indel, so no allele is
    /// empty.
    ///
    /// A cluster every strand spells as the reference gets no record. For each record, add to
    /// `one_to_one` whether no two of its alleles stand for one site allele.
    void cut(const vector<FlatCut>& clusters, vector<vcflib::Variant>& built,
             vector<bool>& one_to_one) const {
        for (const auto& cluster : clusters) {
            ClusterSpelling spelling = alignment.spell_cluster(cluster);
            const int64_t pos =
                record.unflattened_position + (int64_t)alignment.ref_offset(spelling.vb);
            BlockAlleles block = number_block_alleles(spelling, alignment, record.trav_to_allele);
            if (block.alleles.size() < 2) {
                continue;
            }
            built.push_back(block_record(spelling, block, pos, built.size()));
            one_to_one.push_back(block.one_to_one());
        }
    }

private:
    /// Build block record number `index` of the site, at `pos`, and trim its alleles.
    vcflib::Variant block_record(const ClusterSpelling& spelling, const BlockAlleles& block,
                                 int64_t pos, size_t index) const {
        // Inherit INFO, FORMAT and every field of the site record.
        vcflib::Variant b_var = record.variant;
        b_var.position = pos;
        b_var.ref = block.alleles[0];
        b_var.alt.assign(block.alleles.begin() + 1, block.alleles.end());
        b_var.alleles = block.alleles;
        // The second field, the number of records, is known once every cluster is cut.
        b_var.info["SB"] = {std::to_string(index), ""};

        const BlockGenotype genotype =
            strand_block_genotype(site_gt_text(record.variant, sample_name), block.block_gt);
        b_var.samples[sample_name]["GT"] = {genotype.gt};
        if (!genotype.keep_phase_set) {
            // PS labels a phase block, so it means nothing on an unphased genotype.
            b_var.samples[sample_name].erase("PS");
            std::erase(b_var.format, "PS");
        }

        copy_site_evidence(b_var, record.variant, sample_name, block, gl_layout);

        b_var.updateAlleleIndexes();
        if (!spelling.keep_ends) {
            vg::flatten_common_allele_ends(b_var, true, 0);
            vg::flatten_common_allele_ends(b_var, false, 0);
        }
        return b_var;
    }

    /// The alignment the clusters are cut from.
    const FlatAlignment& alignment;
    /// The finished site record.
    const SiteRecord& record;
    /// The sample the records are written for.
    const string& sample_name;
    /// The order of GL in the site record.
    GLLayout gl_layout;
};

}

void BlockRecordWriter::count_flat_run(const FlatRun& run, size_t sites) const {
    ++(run.cuts.empty() ? flat_counters.reference_runs : flat_counters.runs);
    flat_counters.sites += sites;
    flat_counters.long_runs += (size_t)(sites > 1);
}

/// Print the reasons of `refused` that occurred, with their counts, and end the line.
static void report_flat_reasons(
    const std::array<std::atomic<size_t>, (size_t)FlatRefusal::Count>& refused) {
    bool first = true;
    for (size_t i = 0; i < refused.size(); ++i) {
        if (const size_t n = refused[i].load(); n > 0) {
            cerr << (first ? ": " : "; ") << n << " " << g_flat_refuse_name[i];
            first = false;
        }
    }
    cerr << endl;
}

void BlockRecordWriter::report() const {
    size_t refused = 0;
    for (const std::atomic<size_t>& reason : flat_counters.refuse) {
        refused += reason.load();
    }
    size_t runs_refused = 0;
    for (const std::atomic<size_t>& reason : flat_counters.run_refuse) {
        runs_refused += reason.load();
    }
    if (flat_counters.runs.load() + flat_counters.reference_runs.load() + refused == 0) {
        return;
    }
    cerr << "[vg call] flatten: " << flat_counters.runs.load()
         << " runs of top-level sites written as flat records, " << flat_counters.lines.load()
         << " lines; " << flat_counters.reference_runs.load()
         << " runs whose strands spell the reference, with no line; " << flat_counters.sites.load()
         << " sites in the runs, " << flat_counters.long_runs.load()
         << " runs of two or more sites; " << flat_counters.withheld.load()
         << " nested sites and " << flat_counters.withheld_between.load()
         << " edit sites between the sites of a run left without a line because the flat records"
         << " spell them" << endl;
    cerr << "[vg call] flatten: " << runs_refused
         << " runs of two or more sites written site by site";
    report_flat_reasons(flat_counters.run_refuse);
    cerr << "[vg call] flatten: " << refused << " sites not written as flat records,"
         << " with the sites nested in them";
    report_flat_reasons(flat_counters.refuse);
    if (has_route_fragments()) {
        cerr << "[vg call] flatten routes: " << flat_counters.route_stretches.load()
             << " pieces of differences on selected gRef fragments, of " << RouteFragments::MIN_BASES
             << " bases or more; " << flat_counters.route_nested.load()
             << " of them differing from the fragment; " << flat_counters.route_parents.load()
             << " parent records; " << flat_counters.route_lines.load()
             << " records on fragments; " << flat_counters.route_refused.load() << " runs left without parents" << endl;
    }
}

/// Return the differences of a strand `sequence` from `reference` under the alignment `runs`:
/// each longest run of columns that are not matches.
static vector<FlatDifference> differences_of(const string& sequence,
                                             const vector<AlignmentRun>& runs) {
    vector<FlatDifference> differences;
    // The numbers of bases of the reference and of the strand before the run.
    size_t i = 0;
    size_t j = 0;
    bool in_difference = false;
    for (const AlignmentRun& run : runs) {
        if (run.op == AlignmentOp::Match) {
            i += run.length;
            j += run.length;
            in_difference = false;
            continue;
        }
        if (!in_difference) {
            differences.push_back(FlatDifference{i, i, string()});
            in_difference = true;
        }
        if (run.op != AlignmentOp::Insertion) {
            i += run.length;
            differences.back().ref_end = i;
        }
        if (run.op != AlignmentOp::Deletion) {
            differences.back().alt += sequence.substr(j, run.length);
            j += run.length;
        }
    }
    return differences;
}

Traversal SpelledWalk::steps_spelling(size_t begin, size_t end) const {
    const auto first = std::ranges::lower_bound(starts, begin);
    const auto last = std::ranges::lower_bound(starts, end);
    if (steps.empty() || first == starts.end() || *first != begin || last == starts.end()
        || *last != end || last <= first) {
        return Traversal();
    }
    return Traversal(steps.begin() + (first - starts.begin()), steps.begin() + (last - starts.begin()));
}

void FlatRun::cut_differences() {
    cuts.clear();
    // Each difference, in the order of its reference bases, then of its bases and then of its
    // route.
    map<tuple<size_t, size_t, string, vector<size_t>>, vector<pair<size_t, const FlatDifference*>>> strands_of;
    for (size_t s = 0; s < strands.size(); ++s) {
        for (const FlatDifference& difference : strands[s].differences) {
            vector<size_t> route;
            for (const RoutePiece& piece : difference.route) {
                route.insert(route.end(), {piece.fragment, piece.begin, piece.end, piece.alt_offset});
            }
            strands_of[{difference.ref_begin, difference.ref_end, difference.alt, route}].emplace_back(s, &difference);
        }
    }
    vector<FlatCut> each;
    for (const auto& [key, on] : strands_of) {
        each.push_back(FlatCut{*on.front().second, vector<optional<FlatDifference>>(strands.size()),
                               vector<bool>(strands.size(), false)});
        for (const auto& [s, difference] : on) {
            each.back().on_strand[s] = *difference;
        }
    }
    // A gap starts at the base before it, so it comes before a difference at its first base.
    std::ranges::stable_sort(each, {}, &FlatCut::begin);
    // Differences that cover the same bases are one record, where the first of them is.
    map<pair<int, size_t>, size_t> record_at;
    for (FlatCut& cut : each) {
        const auto [at, added] =
            record_at.try_emplace({cut.begin(), cut.difference.ref_end}, cuts.size());
        if (added) {
            cuts.push_back(std::move(cut));
            continue;
        }
        for (size_t s = 0; s < strands.size(); ++s) {
            if (cut.on_strand[s]) {
                cuts[at->second].on_strand[s] = cut.on_strand[s];
            }
        }
    }
    // The records of each strand cover bases that follow one another, so the one that ends
    // first after a record's first base is the only one that can cover its bases.
    for (size_t s = 0; s < strands.size(); ++s) {
        vector<size_t> mine;
        for (size_t c = 0; c < cuts.size(); ++c) {
            if (cuts[c].on_strand[s]) {
                mine.push_back(c);
            }
        }
        for (FlatCut& cut : cuts) {
            auto other = std::ranges::upper_bound(mine, (size_t)cut.begin(), {}, [&](size_t c) {
                return cuts[c].difference.ref_end;
            });
            cut.star[s] = !cut.on_strand[s] && other != mine.end()
                          && cuts[*other].begin() < (int)cut.difference.ref_end;
        }
    }
}

vector<pair<size_t, size_t>> flat_guide(const SpelledWalk& walk, const vector<GuideSite>& sites) {
    vector<pair<size_t, size_t>> corners;
    size_t j = 0;
    auto step_on = [&](const handle_t& node) {
        while (j < walk.steps.size() && walk.steps[j] != node) {
            ++j;
        }
        return j;
    };
    for (const GuideSite& site : sites) {
        const size_t first = step_on(site.start);
        j = std::min(first + 1, walk.steps.size());
        const size_t last = step_on(site.end);
        if (last == walk.steps.size()) {
            break;
        }
        corners.emplace_back(site.first, walk.starts[first + 1]);
        corners.emplace_back(site.last, walk.starts[last]);
    }
    return corners;
}

vector<AlignmentRun> BlockRecordWriter::align_anchored(const string& reference,
                                                       const string& sequence,
                                                       const vector<FlatAnchor>& anchors) const {
    vector<AlignmentRun> runs;
    auto add = [&](AlignmentOp op, size_t length) {
        if (length > 0 && !runs.empty() && runs.back().op == op) {
            runs.back().length += length;
        } else if (length > 0) {
            runs.push_back(AlignmentRun{op, length});
        }
    };
    // Where the bases of the reference and of the strand not yet aligned start.
    size_t from = 0;
    size_t strand_from = 0;
    auto align_to = [&](size_t to, size_t strand_to) {
        const string first = reference.substr(from, to - from);
        const string second = sequence.substr(strand_from, strand_to - strand_from);
        const optional<StringAlignment> aligned =
            first.empty() || second.empty() ? std::nullopt : align_global(first, second, flat_aligner);
        for (const AlignmentRun& run : aligned ? aligned->runs : vector<AlignmentRun>{
                 {AlignmentOp::Deletion, first.size()}, {AlignmentOp::Insertion, second.size()}}) {
            add(run.op, run.length);
        }
        from = to;
        strand_from = strand_to;
    };
    for (const FlatAnchor& anchor : anchors) {
        align_to(anchor.reference, anchor.strand);
        add(AlignmentOp::Match, anchor.length);
        from += anchor.length;
        strand_from += anchor.length;
    }
    align_to(reference.size(), sequence.size());
    return runs;
}

shared_ptr<FlatRun> BlockRecordWriter::align_flat(
    string reference, vector<string> strands, FlatRefusal& refused,
    const vector<vector<pair<size_t, size_t>>>& guides,
    const function<vector<FlatAnchor>(size_t, const string&, const string&)>& anchors,
    bool anchored) const {
    auto run = std::make_shared<FlatRun>();
    run->reference = std::move(reference);
    for (size_t s = 0; s < strands.size(); ++s) {
        FlatStrand strand{std::move(strands[s]), {}};
        if (!run->strands.empty() && run->strands.front().sequence == strand.sequence) {
            strand.differences = run->strands.front().differences;
        } else if (strand.sequence != run->reference) {
            const vector<FlatAnchor> found =
                anchors ? anchors(s, run->reference, strand.sequence) : vector<FlatAnchor>{};
            // The strand's alignment is expected to pass near the corners of its guide, and
            // through the first base of each anchor and the base after its last.
            vector<vector<pair<size_t, size_t>>> region;
            if (s < guides.size()) {
                region.push_back(guides[s]);
            }
            if (!found.empty()) {
                region.emplace_back();
                for (const FlatAnchor& anchor : found) {
                    region.back().emplace_back(anchor.reference, anchor.strand);
                    region.back().emplace_back(anchor.reference + anchor.length,
                                               anchor.strand + anchor.length);
                }
            }
            // Align the strand with `params`, inside the region its guide and its anchors give
            // where it has either.
            auto align = [&](const StringAlignerParams& params) {
                return region.empty() ? align_global(run->reference, strand.sequence, params)
                                      : align_guided(run->reference, strand.sequence, region,
                                                     FLAT_GUIDE_MARGIN, params);
            };
            optional<StringAlignment> aligned = anchored ? std::nullopt : align(flat_aligner);
            if (!aligned && !anchored && flat_wide_cells > flat_aligner.max_cells) {
                StringAlignerParams wide = flat_aligner;
                wide.max_cells = flat_wide_cells;
                // Wait for a turn, and give it back however the alignment ends.
                {
                    std::unique_lock lock(flat_wide_lock);
                    flat_wide_ended.wait(lock,
                                         [&]() { return flat_wide_running < FLAT_WIDE_AT_ONCE; });
                    ++flat_wide_running;
                }
                struct Turn {
                    const BlockRecordWriter& writer;
                    ~Turn() {
                        {
                            std::scoped_lock lock(writer.flat_wide_lock);
                            --writer.flat_wide_running;
                        }
                        writer.flat_wide_ended.notify_one();
                    }
                } turn{*this};
                aligned = align(wide);
            }
            if (!aligned && anchors) {
                aligned =
                    StringAlignment{0, align_anchored(run->reference, strand.sequence, found)};
            }
            if (!aligned) {
                refused = FlatRefusal::AlignerLimit;
                return nullptr;
            }
            left_align_gaps(run->reference, strand.sequence, aligned->runs, true);
            strand.differences = differences_of(strand.sequence, aligned->runs);
            // A gap and the gap beside it can put back the bases they take away, where the
            // alignment is not of least cost (see `align_anchored`). That changes nothing.
            std::erase_if(strand.differences, [&](const FlatDifference& difference) {
                return run->reference.compare(difference.ref_begin,
                                              difference.ref_end - difference.ref_begin,
                                              difference.alt) == 0;
            });
            if (!strand.differences.empty() && strand.differences.front().needs_anchor()
                && strand.differences.front().ref_begin == 0) {
                refused = FlatRefusal::NoAnchorBase;
                return nullptr;
            }
        }
        run->strands.push_back(std::move(strand));
    }
    run->cut_differences();
    return run;
}

namespace {

/// A stretch of a strand's walk that follows a fragment: from its step `walk_first` to its step
/// `walk_last`, on the fragment's steps `first` to `last`, spelling the strand's bases
/// [begin, end).
struct Stretch {
    size_t fragment;
    size_t first;
    size_t last;
    size_t walk_first;
    size_t walk_last;
    size_t begin;
    size_t end;
};

/// Return the stretches of the steps of `walk` that spell bases inside [first, past) that follow
/// a fragment of `fragments` over at least `RouteFragments::MIN_BASES` of its bases, and lie in
/// no longer one, in walk order. A stretch
/// on a fragment goes on while the walk visits nodes of the fragment forward, each further along
/// it than the one before, whatever other nodes it visits between them. It ends where the walk
/// visits a node of `parent`, the contig its run is cut against, or visits a node of the fragment
/// otherwise.
vector<Stretch> stretches_of(const HandleGraph& graph, const SpelledWalk& walk, size_t first, size_t past,
                             const unordered_set<nid_t>& parent, const RouteFragments& fragments) {
    vector<Stretch> stretches;
    map<size_t, Stretch> open;
    auto close = [&](size_t fragment) {
        const auto found = open.find(fragment);
        if (found == open.end()) {
            return;
        }
        const Stretch& stretch = found->second;
        const SpelledWalk& along = fragments.fragments[fragment].walk;
        if (along.starts[stretch.last + 1] - along.starts[stretch.first] >= RouteFragments::MIN_BASES) {
            stretches.push_back(stretch);
        }
        open.erase(found);
    };
    for (size_t k = 0; k < walk.steps.size(); ++k) {
        if (walk.starts[k] < first || past < walk.starts[k + 1]) {
            continue;
        }
        const nid_t id = graph.get_id(walk.steps[k]);
        if (parent.contains(id)) {
            while (!open.empty()) {
                close(open.begin()->first);
            }
            continue;
        }
        const auto found = fragments.step_of.find(id);
        if (found == fragments.step_of.end()) {
            continue;
        }
        const auto [fragment, step] = found->second;
        const auto on = open.find(fragment);
        const bool forward = fragments.fragments[fragment].walk.steps[step] == walk.steps[k];
        if (forward && on != open.end() && step > on->second.last) {
            on->second.last = step;
            on->second.walk_last = k;
            on->second.end = walk.starts[k + 1];
            continue;
        }
        close(fragment);
        if (forward) {
            open.emplace(fragment, Stretch{fragment, step, step, k, k, walk.starts[k], walk.starts[k + 1]});
        }
    }
    while (!open.empty()) {
        close(open.begin()->first);
    }
    // A stretch inside a longer one is found when that one is cut against its fragment.
    std::ranges::stable_sort(stretches, std::greater<>(), [](const Stretch& s) { return s.end - s.begin; });
    vector<Stretch> outer;
    for (const Stretch& stretch : stretches) {
        if (std::ranges::none_of(outer, [&](const Stretch& o) { return stretch.begin < o.end && o.begin < stretch.end; })) {
            outer.push_back(stretch);
        }
    }
    std::ranges::sort(outer, {}, &Stretch::begin);
    return outer;
}

/// Return the bases [first, second) of a strand's sequence that each of its differences has.
vector<pair<size_t, size_t>> strand_bases_of(const FlatStrand& strand) {
    vector<pair<size_t, size_t>> bases;
    int64_t shift = 0;
    for (const FlatDifference& difference : strand.differences) {
        const auto begin = (size_t)((int64_t)difference.ref_begin + shift);
        bases.emplace_back(begin, begin + difference.own_size());
        shift += (int64_t)difference.own_size() - (int64_t)(difference.ref_end - difference.ref_begin);
    }
    return bases;
}


}

optional<size_t> interior_offset(const SpelledWalk& walk, const string& sequence,
                                 const Traversal& site_walk, const string& interior) {
    if (site_walk.size() < 2 || walk.starts.size() != walk.steps.size() + 1) {
        return std::nullopt;
    }
    optional<size_t> found;
    for (size_t k = 0; k + site_walk.size() <= walk.steps.size(); ++k) {
        if (!std::equal(site_walk.begin(), site_walk.end(), walk.steps.begin() + (int64_t)k)) {
            continue;
        }
        const size_t from = walk.starts[k + 1];
        const size_t to = walk.starts[k + site_walk.size() - 1];
        if (to - from != interior.size() || sequence.compare(from, interior.size(), interior) != 0) {
            continue;
        }
        if (found) {
            // Two places: which one the site is cannot be told.
            return std::nullopt;
        }
        found = from;
    }
    return found;
}

vector<string> flat_fill_values(const FlatRun& run, const FlatCut& cut, size_t begin,
                                const vcflib::Variant& line, const vector<int>& alleles,
                                const StrandFill* fill) {
    vector<string> values;
    for (int a = 1; a < (int)line.alleles.size(); ++a) {
        const size_t length = line.alleles[a] == "*" ? 0 : line.alleles[a].size();
        size_t most = 0;
        bool placed = true;
        for (size_t s = 0; s < alleles.size() && length > 0; ++s) {
            if (alleles[s] != a) {
                continue;
            }
            const optional<FlatDifference>& own = s < cut.on_strand.size() ? cut.on_strand[s]
                                                                             : std::nullopt;
            if (fill == nullptr || !own || !own->route.empty() || own->ref_begin < begin
                || s >= run.strands.size()) {
                placed = false;
                break;
            }
            if (s >= fill->size()) {
                continue;
            }
            if (!(*fill)[s]) {
                placed = false;
                break;
            }
            // The strand's bases before the record match the reference's but for its earlier
            // differences, which move them by what each adds or takes away.
            int64_t moved = 0;
            for (const FlatDifference& before : run.strands[s].differences) {
                if (before.ref_begin >= own->ref_begin) {
                    break;
                }
                moved += (int64_t)before.own_size() - (int64_t)(before.ref_end - before.ref_begin);
            }
            const auto at = (size_t)((int64_t)begin + moved);
            most = std::max(most, fill_bases_in(*(*fill)[s], at, at + length));
        }
        values.push_back(placed ? std::to_string(most) : ".");
    }
    return values;
}

RouteFragments index_route_fragments(const PathHandleGraph& graph,
                                     const function<bool(const string&)>& selected,
                                     const function<int64_t(const string&)>& offset_of) {
    RouteFragments index;
    graph.for_each_path_handle([&](const path_handle_t& path) {
        const string name = graph.get_path_name(path);
        if (!GrefCover::is_gref_fragment(name) || !selected(name)) {
            return;
        }
        // The fragment is named and placed as a record on it is (see `place_record`).
        const auto [contig, subrange_offset] = record_contig(name);
        RouteFragment fragment;
        fragment.contig = contig;
        fragment.offset = offset_of(name) + subrange_offset;
        fragment.walk.starts.push_back(0);
        graph.for_each_step_in_path(path, [&](const step_handle_t& step) {
            const handle_t node = graph.get_handle_of_step(step);
            index.step_of.try_emplace(graph.get_id(node), index.fragments.size(), fragment.walk.steps.size());
            fragment.walk.steps.push_back(node);
            fragment.walk.starts.push_back(fragment.walk.starts.back() + graph.get_length(node));
        });
        index.fragments.push_back(std::move(fragment));
    });
    return index;
}

void BlockRecordWriter::route_flat(const HandleGraph& graph, FlatRun& run) const {
    if (!has_route_fragments()) {
        return;
    }
    const RouteFragments& fragments = *route_fragments;
    const size_t n = run.strands.size();
    unordered_set<nid_t> parent;
    for (const handle_t& step : run.reference_walk.steps) {
        parent.insert(graph.get_id(step));
    }
    // The pieces of each strand's bases [first, past): its stretches there, by route, a fragment
    // and its steps from first to last.
    using Route = tuple<size_t, size_t, size_t>;
    auto pieces_in = [&](size_t s, size_t first, size_t past) {
        vector<pair<Route, Stretch>> pieces;
        for (const Stretch& piece : stretches_of(graph, run.strands[s].walk, first, past, parent, fragments)) {
            pieces.emplace_back(Route{piece.fragment, piece.first, piece.last}, piece);
        }
        return pieces;
    };
    auto fragment_bases = [&](const Stretch& piece) {
        string bases;
        for (size_t i = piece.first; i <= piece.last; ++i) {
            bases += graph.get_sequence(fragments.fragments[piece.fragment].walk.steps[i]);
        }
        return bases;
    };
    // A difference is a parent where it has a piece on a route on which some strand's
    // difference differs from the fragment.
    // The pieces of each difference of each strand.
    vector<vector<vector<pair<Route, Stretch>>>> pieces_of(n);
    set<Route> nested;
    // The bases of each difference of each strand, widened to the ends of a step on a fragment
    // that they end inside, as a gap in a repeat can, over bases the strand shares with the
    // reference up to its next difference, so that the whole step is compared with the fragment.
    vector<vector<pair<size_t, size_t>>> widened(n);
    for (size_t s = 0; s < n; ++s) {
        const SpelledWalk& walk = run.strands[s].walk;
        const vector<pair<size_t, size_t>> bases = strand_bases_of(run.strands[s]);
        for (size_t d = 0; d < bases.size(); ++d) {
            auto [first, past] = bases[d];
            const size_t low = d > 0 ? bases[d - 1].second : 0;
            const size_t high = d + 1 < bases.size() ? bases[d + 1].first : run.strands[s].sequence.size();
            for (size_t k = 0; k < walk.steps.size(); ++k) {
                if (!fragments.step_of.contains(graph.get_id(walk.steps[k]))) {
                    continue;
                }
                if (walk.starts[k] < first && first < walk.starts[k + 1]) {
                    first = std::max(walk.starts[k], low);
                }
                if (walk.starts[k] < past && past < walk.starts[k + 1]) {
                    past = std::min(walk.starts[k + 1], high);
                }
            }
            widened[s].emplace_back(first, past);
        }
    }
    for (size_t s = 0; s < n; ++s) {
        for (const auto& [first, past] : widened[s]) {
            pieces_of[s].push_back(pieces_in(s, first, past));
            for (const auto& [route, piece] : pieces_of[s].back()) {
                ++flat_counters.route_stretches;
                if (run.strands[s].sequence.compare(piece.begin, piece.end - piece.begin, fragment_bases(piece)) != 0) {
                    ++flat_counters.route_nested;
                    nested.insert(route);
                }
            }
        }
    }
    // Each strand's differences, a parent in place of each that has a piece on a route on which
    // some strand differs from the fragment: its bases with each piece given the fragment's
    // bases. And the strands with each piece, by the fragment and its steps.
    vector<vector<FlatDifference>> differences(n);
    map<Route, vector<pair<size_t, Stretch>>> on_piece;
    size_t parents = 0;
    for (size_t s = 0; s < n; ++s) {
        const vector<pair<size_t, size_t>> bases = strand_bases_of(run.strands[s]);
        for (size_t d = 0; d < pieces_of[s].size(); ++d) {
            const auto [first, past] = widened[s][d];
            const FlatDifference& difference = run.strands[s].differences[d];
            const auto& pieces = pieces_of[s][d];
            if (std::ranges::none_of(pieces, [&](const auto& piece) { return nested.contains(piece.first); })) {
                differences[s].push_back(difference);
                continue;
            }
            const string& sequence = run.strands[s].sequence;
            // The bases the difference was widened over are shared with the reference.
            FlatDifference made{difference.ref_begin - (bases[d].first - first),
                                difference.ref_end + (past - bases[d].second), string(), {},
                                sequence.substr(first, past - first)};
            size_t at = first;
            for (const auto& [route, piece] : pieces) {
                const SpelledWalk& along = fragments.fragments[piece.fragment].walk;
                made.alt += sequence.substr(at, piece.begin - at);
                made.route.push_back(RoutePiece{piece.fragment, along.starts[piece.first],
                                                along.starts[piece.last + 1], made.alt.size()});
                made.alt += fragment_bases(piece);
                at = piece.end;
                on_piece[route].emplace_back(s, piece);
            }
            made.alt += sequence.substr(at, past - at);
            if (run.reference.compare(made.ref_begin, made.ref_end - made.ref_begin, made.alt) == 0) {
                // The parent would spell the reference, though the strand does not.
                ++flat_counters.route_refused;
                return;
            }
            differences[s].push_back(std::move(made));
            ++parents;
        }
    }
    if (parents == 0) {
        return;
    }
    // Each piece, cut against the fragment's bases there on the strands with it.
    vector<shared_ptr<FlatRun>> routes;
    for (const auto& [route, held] : on_piece) {
        const auto [fragment, first, last] = route;
        const SpelledWalk& along = fragments.fragments[fragment].walk;
        string reference = fragment_bases(held.front().second);
        vector<string> strands(n, reference);
        vector<bool> absent(n, true);
        for (const auto& [s, piece] : held) {
            if (!absent[s]) {
                // A strand that follows the same stretch of a fragment twice.
                ++flat_counters.route_refused;
                return;
            }
            strands[s] = run.strands[s].sequence.substr(piece.begin, piece.end - piece.begin);
            absent[s] = false;
        }
        // A strand's steps on the fragment that spell their nodes' bases.
        auto anchors = [&](size_t s, const string&, const string& sequence) {
            vector<FlatAnchor> found;
            const SpelledWalk& walk = run.strands[s].walk;
            const Stretch& piece = std::ranges::find(held, s, &pair<size_t, Stretch>::first)->second;
            for (size_t k = piece.walk_first; k <= piece.walk_last; ++k) {
                const auto on = fragments.step_of.find(graph.get_id(walk.steps[k]));
                const size_t length = walk.starts[k + 1] - walk.starts[k];
                if (on != fragments.step_of.end() && on->second.first == fragment
                    && length == graph.get_length(walk.steps[k])
                    && sequence.compare(walk.starts[k] - piece.begin, length, graph.get_sequence(walk.steps[k])) == 0) {
                    found.push_back(FlatAnchor{along.starts[on->second.second] - along.starts[first],
                                               walk.starts[k] - piece.begin, length});
                }
            }
            return found;
        };
        FlatRefusal refused{};
        shared_ptr<FlatRun> cut =
            align_flat(std::move(reference), std::move(strands), refused, {}, anchors, true);
        if (!cut) {
            ++flat_counters.route_refused;
            return;
        }
        cut->id = run.id;
        cut->phase_set = run.phase_set;
        cut->fragment = fragment;
        cut->fragment_begin = along.starts[first];
        cut->absent = std::move(absent);
        auto part = [](const SpelledWalk& walk, size_t from, size_t to) {
            SpelledWalk out;
            out.steps.assign(walk.steps.begin() + (ptrdiff_t)from, walk.steps.begin() + (ptrdiff_t)to + 1);
            for (size_t k = from; k <= to + 1; ++k) {
                out.starts.push_back(walk.starts[k] - walk.starts[from]);
            }
            return out;
        };
        cut->reference_walk = part(along, first, last);
        for (const auto& [s, piece] : held) {
            cut->strands[s].walk = part(run.strands[s].walk, piece.walk_first, piece.walk_last);
        }
        route_flat(graph, *cut);
        routes.push_back(std::move(cut));
    }
    flat_counters.route_parents += parents;
    for (size_t s = 0; s < n; ++s) {
        std::ranges::sort(differences[s], {}, [](const FlatDifference& d) { return pair(d.ref_begin, d.ref_end); });
        run.strands[s].differences = std::move(differences[s]);
    }
    run.cut_differences();
    run.routes = std::move(routes);
    // The first parent with a piece writes the piece's records.
    vector<bool> written(run.routes.size(), false);
    for (FlatCut& cut : run.cuts) {
        for (const optional<FlatDifference>& on : cut.on_strand) {
            for (size_t p = 0; on && p < on->route.size(); ++p) {
                for (size_t r = 0; r < run.routes.size(); ++r) {
                    const FlatRun& route = *run.routes[r];
                    if (!written[r] && *route.fragment == on->route[p].fragment
                        && route.fragment_begin == on->route[p].begin
                        && on->route[p].end == route.fragment_begin + route.reference.size()) {
                        written[r] = true;
                        cut.routes.push_back(r);
                    }
                }
            }
        }
    }
}

void BlockRecordWriter::cut_flat(const PathPositionHandleGraph& graph, const FlatSite& flat,
                                 const SiteRecord& bare, const string& sample_name,
                                 const NodeTranslation* translation, GLLayout gl_layout,
                                 vector<vcflib::Variant>& built, vector<size_t>& cut_of,
                                 const StrandFill* fill) const {
    const FlatRun& run = *flat.run;
    const FlatAlignment alignment(flat);
    vector<vcflib::Variant> lines;
    vector<bool> built_one_to_one;
    const BlockCutter cutter(alignment, bare, sample_name, gl_layout);
    cutter.cut(alignment.difference_clusters(), lines, built_one_to_one);
    if (lines.size() != flat.cuts.size()) {
        // Every record holds a difference, so the cutter leaves no record out.
        throw std::logic_error("a flat record of " + run.id + " has no ALT allele");
    }
    // The position of the run's first base.
    const int64_t first_position = bare.unflattened_position - (int64_t)flat.origin;
    for (size_t i = 0; i < lines.size(); ++i) {
        vcflib::Variant& line = lines[i];
        line.infoFlags["FL"] = true;
        // The strands are those of the run, so the run says whether they are ordered.
        auto& fields = line.samples[sample_name];
        if (!built_one_to_one[i]) {
            // Two of the record's alleles stand for one allele of its owner, whose evidence
            // cannot tell them apart.
            for (const string key : {"AD", "GL"}) {
                if (fields.contains(key)) {
                    fields[key] = {"."};
                }
            }
        }
        string& gt = fields["GT"].front();
        std::ranges::replace(gt, run.phase_set >= 0 ? '/' : '|', run.phase_set >= 0 ? '|' : '/');
        fields.erase("PS");
        std::erase(line.format, "PS");
        if (run.phase_set >= 0) {
            line.format.emplace_back("PS");
            fields["PS"] = {std::to_string(run.phase_set)};
        }
        // The walk that spells each allele, where whole steps do.
        const FlatCut& cut = run.cuts[flat.cuts[i]];
        const auto begin = (size_t)(line.position - first_position);
        line.info["AT"].assign(line.alleles.size(), "");
        add_allele_path_to_info(line, 0, visits_of(graph, run.reference_walk.steps_spelling(begin, begin + line.ref.size())),
                                false, translation);
        const vector<int> alleles = gt_alleles(gt);
        // The route of each ALT, where some ALT has one.
        vector<string> routes(line.alt.size(), ".");
        for (int a = 1; a < (int)line.alleles.size(); ++a) {
            // The first strand with the allele, whose bases before the record match the
            // reference's up to its difference.
            const auto s = (size_t)(std::ranges::find(alleles, a) - alleles.begin());
            const optional<FlatDifference>& own = s < cut.on_strand.size() ? cut.on_strand[s] : std::nullopt;
            Traversal spelling;
            if (own && !own->route.empty()) {
                // A parent's ALT has the fragment's bases, which no walk of the strand spells.
                string& route = routes[a - 1];
                route.clear();
                for (const RoutePiece& piece : own->route) {
                    const RouteFragment& fragment = route_fragments->fragments[piece.fragment];
                    route += (route.empty() ? "" : "|") + fragment.contig + ":"
                             + std::to_string(fragment.offset + (int64_t)piece.begin + 1) + "-"
                             + std::to_string(fragment.offset + (int64_t)piece.end) + "@"
                             + std::to_string(line.alleles[a].size() - own->alt.size() + piece.alt_offset);
                }
            } else if (own && begin <= own->ref_begin) {
                int64_t moved = 0;
                for (const FlatDifference& before : run.strands[s].differences) {
                    if (before.ref_begin >= own->ref_begin) {
                        break;
                    }
                    moved += (int64_t)before.own_size() - (int64_t)(before.ref_end - before.ref_begin);
                }
                const auto at = (size_t)((int64_t)begin + moved);
                spelling = run.strands[s].walk.steps_spelling(at, at + line.alleles[a].size());
            }
            add_allele_path_to_info(line, a, visits_of(graph, spelling), false, translation);
        }
        if (std::ranges::any_of(routes, [](const string& route) { return route != "."; })) {
            line.info["RT"] = routes;
        }
        if (line.infoFlags.contains("AS")) {
            line.info[FILL_BASES_INFO] = flat_fill_values(run, cut, begin, line, alleles, fill);
        }
        built.push_back(std::move(line));
        cut_of.push_back(run.fragment ? std::numeric_limits<size_t>::max() : flat.cuts[i]);
        // The records of the parent's routes, on their fragments.
        for (const size_t r : cut.routes) {
            const FlatRun& route = *run.routes[r];
            const RouteFragment& fragment = route_fragments->fragments[*route.fragment];
            FlatSite on_fragment{run.routes[r], 0, flat.travs, vector<size_t>(route.cuts.size())};
            std::iota(on_fragment.cuts.begin(), on_fragment.cuts.end(), 0);
            SiteRecord placed = bare;
            placed.variant.sequenceName = fragment.contig;
            placed.unflattened_position = fragment.offset + (int64_t)route.fragment_begin + 1;
            // A fragment's strands are not the run's, so no fill is placed on them.
            cut_flat(graph, on_fragment, placed, sample_name, translation, gl_layout, built, cut_of,
                     nullptr);
        }
    }
}

int BlockRecordWriter::write_flat(const PathPositionHandleGraph& graph, const FlatSite& flat,
                                  const string& sample_name, const NodeTranslation* translation,
                                  const SiteRecord& record, GLLayout gl_layout,
                                  const function<bool(vcflib::Variant&, size_t)>& add_line,
                                  const StrandFill* fill) const {
    const FlatRun& run = *flat.run;
    // Each record replaces the site's alleles, their walks in AT and vcflib's map from each ALT to
    // its index. At a large site these hold millions of bases, so the copy starts without them.
    // `BlockCutter::block_record` rebuilds the map from the record's alleles.
    SiteRecord bare = record;
    bare.variant.ref.clear();
    std::ranges::fill(bare.variant.alt, string());
    std::ranges::fill(bare.variant.alleles, string());
    bare.variant.altAlleleIndexes.clear();
    bare.variant.info.erase("AT");
    vector<vcflib::Variant> built;
    // The index in the run's records of each record, or none for a record on a fragment.
    vector<size_t> cut_of;
    cut_flat(graph, flat, bare, sample_name, translation, gl_layout, built, cut_of, fill);
    const size_t none = std::numeric_limits<size_t>::max();
    for (size_t i = 0; i < built.size(); ++i) {
        // The records are numbered among the site's.
        built[i].info["SB"] = {std::to_string(i), std::to_string(built.size())};
        built[i].id = record.variant.id + "_" + built[i].info["SB"][0];
    }
    int added = 0;
    // A record on a fragment is ordered after the run's records.
    size_t on_fragment = run.cuts.size();
    for (size_t i = 0; i < built.size(); ++i) {
        const bool routed = cut_of[i] == none;
        if (add_line(built[i], routed ? on_fragment++ : cut_of[i])) {
            ++added;
            flat_counters.route_lines += (size_t)routed;
        }
    }
    flat_counters.lines += (size_t)added;
    return added;
}

void BlockRecordWriter::add_header_lines(SortedVCFWriter& output) const {
    output.add_info_line(SB_HEADER_LINE);
    output.add_info_line(FL_HEADER_LINE);
    if (has_route_fragments()) {
        output.add_info_line(RT_HEADER_LINE);
    }
}

}
