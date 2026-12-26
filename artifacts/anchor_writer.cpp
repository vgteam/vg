#include "anchor_writer.hpp"
#include "output_file.hpp"
#include "parallel_sort.hpp"
#include "../src/version.hpp"
#include "../src/utility.hpp"

#include <algorithm>
#include <atomic>
#include <cmath>
#include <cstdint>
#include <fstream>
#include <functional>
#include <iomanip>
#include <iterator>
#include <numeric>
#include <ostream>
#include <sstream>
#include <string>
#include <string_view>
#include <thread>
#include <unordered_map>
#include <utility>
#include <vector>

#include <omp.h>

namespace vg {

using namespace std;

const char* anchor_kind_name(AnchorKind kind) {
    switch (kind) {
    case AnchorKind::het:
        return "het";
    case AnchorKind::hom:
        return "hom";
    case AnchorKind::hom_split:
        return "hom-split";
    case AnchorKind::haploid:
        return "haploid";
    case AnchorKind::fill_shared:
        return "fill-shared";
    case AnchorKind::fill_strand:
        return "fill-strand";
    case AnchorKind::fill_off_call:
        return "fill-off-call";
    }
    return "?";
}

AnchorWriter::AnchorWriter(size_t threads) : queues(max((size_t)1, threads)) {
}

void AnchorWriter::add(Anchor&& anchor) {
    auto thread = (size_t)max(0, omp_get_thread_num());
    queues[thread % queues.size()].push_back(std::move(anchor));
}

size_t AnchorWriter::anchor_count() const {
    size_t total = 0;
    for (const auto& q : queues) {
        total += q.size();
    }
    return total;
}

/**
 * Return whether anchor `a` comes before `b` in the file.
 *
 * Anchors are ordered by node ID. On one node, the anchors of sites come first, ordered by snarl
 * and slot, since two snarls can share a boundary node, and then the fill anchors, ordered by pin,
 * which the text of their IDs would not do. A site has one anchor for each slot and pin, and a node
 * one fill anchor for each pin, so no two anchors agree on all of that, and the order cannot depend
 * on how a parallel sort shares out the work, nor on which thread collected which anchor.
 */
static bool file_order_before(const AnchorWriter::Anchor& a, const AnchorWriter::Anchor& b) {
    if (a.node != b.node) {
        return a.node < b.node;
    }
    const bool a_fill = a.source == PinSource::fill;
    if (const bool b_fill = b.source == PinSource::fill; a_fill != b_fill) {
        return b_fill;
    }
    if (a_fill && a.pin != b.pin) {
        return a.pin < b.pin;
    }
    if (a.snarl != b.snarl) {
        return a.snarl < b.snarl;
    }
    if (a.slot != b.slot) {
        return a.slot < b.slot;
    }
    return a.pin < b.pin;
}

vector<AnchorWriter::Anchor> AnchorWriter::take_sorted() {
    vector<Anchor> all;
    all.reserve(anchor_count());
    for (auto& q : queues) {
        std::ranges::move(q, back_inserter(all));
        // Give back the queue's storage too, which `clear` would keep.
        vector<Anchor>().swap(q);
    }
    // Sort the reads within each anchor by read name, so that the file does not depend on thread
    // scheduling.
    const ReadNameTable& table = read_names();
#pragma omp parallel for schedule(dynamic, 1024)
    for (size_t i = 0; i < all.size(); ++i) {
        std::ranges::sort(all[i].reads, [&table](const ReadRow& x, const ReadRow& y) {
            if (x.read != y.read) {
                return table.name(x.read) < table.name(y.read);
            }
            return x.offset < y.offset;
        });
    }
    // Sort the anchors' indices and then move each anchor to its place, rather than sort the
    // anchors themselves: the library's parallel sort copies the elements it sorts, and a copy of
    // an anchor copies all its read rows.
    vector<size_t> order(all.size());
    std::iota(order.begin(), order.end(), 0);
    parallel_sort(order.begin(), order.end(), [&all](size_t a, size_t b) {
        return file_order_before(all[a], all[b]);
    });
    vector<Anchor> sorted;
    sorted.reserve(all.size());
    for (const size_t i : order) {
        sorted.push_back(std::move(all[i]));
    }
    return sorted;
}

/**
 * A point of a read alignment: the alignment, as its read index and alignment hash, and the read
 * base the point precedes.
 */
using ReadPoint = pair<uint64_t, int64_t>;

/// Return the point of a read alignment at which a read row crosses its pin.
static ReadPoint point_of(const AnchorWriter::ReadRow& r) {
    return ReadPoint(((uint64_t)r.read << 32) | r.alignment, r.direction == 0 ? r.offset + 1 : r.offset);
}

/// A hash function for read points.
struct ReadPointHash {
    size_t operator()(const ReadPoint& p) const {
        return std::hash<uint64_t>{}(p.first ^ ((uint64_t)p.second * 0x9E3779B97F4A7C15ULL));
    }
};

/// Whether each read point is held by an anchor, by the point.
using HeldPoints = unordered_map<ReadPoint, bool, ReadPointHash>;

/**
 * Remove from each anchor of `source`, in file order, the reads whose points `held` says are held,
 * and return how many were removed.
 *
 * An anchor left with at least `min_reads` reads then holds its reads' points.
 */
static size_t leave_out_held_reads(vector<AnchorWriter::Anchor>& all, PinSource source,
                                   size_t min_reads, HeldPoints& held) {
    size_t left_out = 0;
    for (AnchorWriter::Anchor& a : all) {
        if (a.source != source) {
            continue;
        }
        left_out += std::erase_if(a.reads, [&held](const AnchorWriter::ReadRow& r) {
            return held[point_of(r)];
        });
        if (a.reads.size() < min_reads) {
            continue;
        }
        for (const AnchorWriter::ReadRow& r : a.reads) {
            held[point_of(r)] = true;
        }
    }
    return left_out;
}

/**
 * Remove read rows from off-panel and fill anchors so that no point of a read alignment is in two
 * anchors, then remove the off-panel and fill anchors left with too few reads.
 *
 * A snarl's anchor keeps every read. Then, in file order, an off-panel anchor leaves out a read
 * whose point a snarl's anchor holds, or an earlier off-panel anchor kept. Last, in file order, a
 * fill anchor leaves out a read whose point a snarl's anchor or a kept off-panel anchor holds, or
 * an earlier fill anchor kept. Snarl anchors are not checked against one another. Two snarls' pins
 * face into their own snarls, so no read crosses one point at both.
 *
 * @param tally Where the read rows and anchors left out are counted.
 */
static void leave_out_held_points(vector<AnchorWriter::Anchor>& all, size_t min_reads,
                                  AnchorWriter::Tally& tally) {
    // Whether each point of an off-panel or fill anchor is held: by a snarl's anchor, or by an
    // off-panel or fill anchor that was kept.
    HeldPoints held(1024);
    for (const AnchorWriter::Anchor& a : all) {
        if (a.source == PinSource::snarl) {
            continue;
        }
        for (const AnchorWriter::ReadRow& r : a.reads) {
            held.try_emplace(point_of(r), false);
        }
    }
    for (const AnchorWriter::Anchor& a : all) {
        if (a.source != PinSource::snarl || held.empty()) {
            continue;
        }
        for (const AnchorWriter::ReadRow& r : a.reads) {
            if (auto found = held.find(point_of(r)); found != held.end()) {
                found->second = true;
            }
        }
    }
    // Leave out the held reads of the off-panel anchors, then of the fill anchors, so that a fill
    // anchor gives way to an off-panel anchor written after it.
    tally.placements_left_out = leave_out_held_reads(all, PinSource::off_panel, min_reads, held);
    tally.fill_placements_left_out = leave_out_held_reads(all, PinSource::fill, min_reads, held);
    tally.anchors_left_out = 0;
    tally.fill_anchors_left_out = 0;
    std::erase_if(all, [min_reads, &tally](const AnchorWriter::Anchor& a) {
        if (a.source == PinSource::snarl || a.reads.size() >= min_reads) {
            return false;
        }
        ++(a.source == PinSource::fill ? tally.fill_anchors_left_out : tally.anchors_left_out);
        return true;
    });
}

/**
 * The anchor file's table of read names: the distinct reads of the anchors written, sorted by
 * name.
 *
 * Each name is written once, in the table, and read rows refer to it by its row, since a read is
 * usually placed at several anchors. Rows follow sorted-name order, so that the file does not
 * depend on thread scheduling and the table can be binary-searched.
 */
struct FileReadTable {
    /// The names, in table order.
    vector<string_view> names;
    /// The row of each read in the table, by its index in read_names(). Meaningful only for
    /// reads in the table.
    vector<uint32_t> row_of;
};

/**
 * Make the table of the reads that the anchors hold.
 *
 * There are a few million names but hundreds of millions of read rows. A read's index in
 * read_names() is about as large as the number of names, so the reads that appear are marked in
 * a flat array, on several threads, and `row_of` is a flat array too.
 */
static FileReadTable build_file_read_table(const vector<AnchorWriter::Anchor>& all) {
    uint32_t max_read = 0;
#pragma omp parallel for schedule(dynamic, 1024) reduction(max : max_read)
    for (size_t i = 0; i < all.size(); ++i) {
        for (const AnchorWriter::ReadRow& r : all[i].reads) {
            max_read = max(max_read, r.read);
        }
    }
    const size_t read_slots = all.empty() ? 0 : (size_t)max_read + 1;
    vector<uint32_t> reads;
    {
        vector<std::atomic<uint8_t>> seen(read_slots);
#pragma omp parallel for schedule(dynamic, 1024)
        for (size_t i = 0; i < all.size(); ++i) {
            for (const AnchorWriter::ReadRow& r : all[i].reads) {
                seen[r.read].store(1, std::memory_order_relaxed);
            }
        }
        for (size_t read = 0; read < read_slots; ++read) {
            if (seen[read].load(std::memory_order_relaxed) != 0) {
                reads.push_back((uint32_t)read);
            }
        }
    }
    // Two reads never share a name, so the sorted order does not depend on how the parallel sort
    // shares out the work.
    const ReadNameTable& names = read_names();
    parallel_sort(reads.begin(), reads.end(), [&names](uint32_t a, uint32_t b) {
        return names.name(a) < names.name(b);
    });
    FileReadTable table;
    table.names.reserve(reads.size());
    table.row_of.resize(read_slots);
    for (size_t i = 0; i < reads.size(); ++i) {
        table.names.push_back(names.name(reads[i]));
        table.row_of[reads[i]] = (uint32_t)i;
    }
    return table;
}

/// Write the anchor file's header, which describes the run and the columns, and ends with the
/// table of read names.
static void write_header(ostream& out, const string& graph_name, const string& sample,
                         const string& reads_source, double mismap_min, const AnchorParams& params,
                         const FileReadTable& table) {
    // The format version, raised whenever the columns or their meaning change.
    out << "#anchors-version\t10\n";
    // Which vg wrote the file, since values can change between versions of vg while the format
    // version does not. Consumers skip unknown '#' lines.
    out << "#vg-version\t" << Version::get_version() << "\n";
    out << "#graph\t" << graph_name << "\n";
    out << "#sample\t" << sample << "\n";
    out << "#reads\t" << reads_source << "\n";
    out << "#mismap-min\t" << mismap_min << "\n";
    out << "#sites\t" << (params.het_only ? "het" : "het+hom")
        << (params.leaf_only ? ",leaf" : "") << "\n";
    // Name the rule that placed each read in its slot at a heterozygous site, so that files built
    // with different rules can be told apart.
    //   allele  -- the site's own allele match alone (`phase_hets` off)
    //   tilt    -- the allele match, weighted by the read's strand log-odds
    const char* het_placement = params.phase_hets ? "tilt" : "allele";
    // What was filtered out, so a consumer seeing no anchor at a site it expected one at can tell a
    // threshold from an absence. Written whether or not the defaults were changed.
    out << "#filters\tmin-reads=" << params.min_reads << " min-gqn=" << params.min_gqn
        << " min-read-score=" << params.min_read_score
        << " off-call=" << (params.keep_off_call ? "kept" : "dropped")
        << " end-pin-min-new=" << params.end_pin_min_new
        << " hom-split=" << (params.hom_split ? "on" : "off")
        << " het-placement=" << het_placement << " fill=" << params.fill_spacing << "\n";
    if (params.hom_split) {
        // The two slots of a split homozygous site look like a heterozygote's, except that their
        // `allele` column is equal, so the header says that splitting was on.
        out << "#note\thom-split is ON: a homozygous site whose reads partition confidently by "
               "cross-site phase is written as TWO slots carrying the SAME allele. Slot is then a "
               "haplotype claim inferred from other sites, not read off this one -- held out on "
               "chr20 ONT it agrees with the allele partition 94.7% of the time, so roughly one "
               "read in twenty is on the wrong strand. Equal alleles across two slots is the tell.\n";
    }
    out << "#note\tan anchor is a zero-length pin at a point between two adjacent graph bases. A "
           "snarl pins at the junctions between its boundary nodes and its interior. An off-panel "
           "site (snarl column op...) pins around the bases its alleles change: after the last "
           "unchanged base before them and before the first unchanged base after them, an indel's "
           "whole repeat tract counting as changed. An insertion with no repeat tract changes no "
           "base and has one pin. There is no anchor sequence and no length.\n";
    out << "#note\tnode is the graph's own node ID. snarl is the VCF ID, which -N or -O writes in "
           "translated segment names, so under them node is not one of the IDs in snarl.\n";
    out << "#note\tR rows name their read by an integer id into the #read table above them, which "
           "is sorted by name. The table is the file's only copy of each name.\n";
    out << "#note\toffset is the 0-based index, in the read AS SEQUENCED, of the last base before "
           "the pin read in the site's direction. strand 0: the pin follows that base. strand 1: "
           "it precedes it. For the oriented read, use (read length - 1 - offset).\n";
    out << "#note\tR rows belong to the A row above them and do not repeat its key. The file is "
           "already ordered by node; do not sort it.\n";
    out << "#note\tno read point is in two anchors. For an R row the point is gap = offset+1 on "
           "strand 0 and offset on strand 1, the point between read[gap-1] and read[gap]. Where an "
           "off-panel site and a snarl would hold one alignment's point, only the snarl's anchor "
           "does; where two off-panel sites would, only the anchor written first does. vg reports "
           "on stderr how many placements it left out. Two alignments of one read name (paired-end "
           "mates, or a long read's supplementary alignments) share a read_id, so one read_id can "
           "name one gap twice, once for each alignment.\n";
    out << "#note\tslot indexes the settled PHASED pair, so slot i is field i of that snarl's GT in "
        << "the VCF -- slot 0 the left allele, slot 1 the right. A homozygous site collapses to one "
        << "slot holding every read, and carries no haplotype information to join on. A site is "
        << "homozygous when its GT is: two called traversals that spell one sequence are one VCF "
        << "allele, and their reads are pooled. Alleles that -L merges as similar, which INFO/MAT "
        << "marks, are not pooled\n";
    out << "#note\ta nested HAPLOID site also holds one slot, but it is a haplotype: the chain is "
        << "on one strand of a diploid locus because the parent's other allele deletes it. Its slot "
        << "is the strand, matching the non-'.' field of the site's a|. or .|a GT. From v5 -- v4 "
        << "wrote 0 for both strands\n";
    out << "#note\tallele is the index into the site's candidate traversal set, which is NOT the "
        << "VCF ALT number. At a site with a line it is the traversal the slot's VCF allele is "
        << "spelled from, so a called traversal that is symbolically the reference is written as "
        << "the reference traversal. Use slot to join to GT\n";
    out << "#note\tgqn is SIGNED in [-1,1] and matches the VCF's GQN, including on the records the "
           "linkage layer moved: negative means linkage called against the reads, which is the "
           "population that carries a 37.8% false-positive rate against 8.6% overall. `.` means the "
           "site offered no gap to normalise, which is not the same as a negative value.\n";
    out << "#note\tgqn and explained are the site's, so they repeat across its slots. Anything else "
           "about the site is in the VCF, joinable on the snarl column, which is its ID.\n";
    out << "#note\tscore is the read's phred-scaled complement of the winning slot's share of its "
        << "own responsibility, the mismapping probability included in the denominator. So its "
        << "CEILING DEPENDS ON THE SITE. A site with one distinct allele -- a homozygote, split "
        << "or not, and a haploid -- gives the winner the whole (1-e) weight and caps at "
        << "phred(--mismap-min) = "
        << std::fixed << std::setprecision(2)
        << (mismap_min > 0.0 ? -10.0 * log10(mismap_min) : 99.0)
        << ". A HETEROZYGOTE splits that weight between two alleles and caps at "
        << "phred(e/(e+(1-e)/2)) = "
        << (mismap_min > 0.0
                ? -10.0 * log10(mismap_min / (mismap_min + (1.0 - mismap_min) / 2.0))
                : 99.0)
        << std::defaultfloat
        << ", measured p99 on chr20 ONT. Neither is 60 or 99. A threshold set from the "
        << "homozygous cap therefore discards EVERY heterozygous site, which is the opposite of "
        << "what a consumer filtering for phase information wants. 99 means the winner took the "
        << "whole share and no cap applied\n";
    out << "#note\treliability is the site's mean score over the reads it emitted, each read once "
        << "across both pins and both slots -- the same quantity --phase-min-q thresholds, default "
        << "9.5. It is low exactly where the reads cannot tell the site's alleles apart, which on "
        << "ONT means a 1 bp indel. Site-level, so it repeats across the site's rows. It is the "
        << "UNROUNDED mean, while the R rows it averages are written to one decimal, so "
        << "re-deriving it from them lands within about 0.05 rather than exactly. An off-panel "
        << "site's reliability counts the reads it placed before the rule above removed any. From "
        << "v6\n";
    out << "#reads-interned\t" << table.names.size() << "\n";
    out << "#note\tpin is where the anchor lies in its node: the node's bases before it, along the "
           "node's forward strand. A snarl pins at a node end; an off-panel site can pin inside a "
           "node. From v8. Off-panel changes on one node that the call bar admits, large indels "
           "aside, whose changed bases touch or overlap are written as one site where the reads "
           "spell alleles that carry each of them and they are not all indels at one anchor, with ID "
           "op<node>.<offset>.M<length>: offset is its first changed base along the node's forward "
           "strand, length the bases it replaces, and its ALTs are what the reads spell there. "
           "From v9\n";
    out << "#note\ta fill anchor, with snarl column fill<node>.<pin>, pins a point chosen from the "
           "graph alone. A unitig is a longest run of nodes joined end to end with no branch. Inside "
           "each unitig longer than the fill spacing K (fill=K in #filters, 0 for no fill anchors), "
           "ceil(L/K)-1 points divide its length L evenly, and a point that falls between two nodes "
           "moves forward into the next node. A fill anchor holds, in its one slot, the reads placed "
           "at its point: a read is placed where it visits the node once, aligns a read base to the "
           "node base before the point along the node's forward strand, and has a read base on the "
           "point's other side outside its soft clips.\n";
    out << "#note\ta fill anchor's slot and kind come from the called walks of the deciding site: "
           "the innermost site holding the point that has a called genotype, passing over a nested "
           "chain whose strand is not known. Where no site holds the point, where both of the "
           "sample's strands cross it, or where the site's genotype is homozygous or in a region of "
           "ploidy 1, the slot is 0 and the kind fill-shared. Where only one strand's called walk "
           "crosses it, the slot is that strand and the kind fill-strand. Where no called walk of "
           "the deciding site crosses it, or no site holding it has a called genotype, the slot is "
           "0 and the kind fill-off-call.\n";
    out << "#note\ta fill-strand slot is a field of the deciding site's phased GT, as a site "
           "anchor's slot is. The row does not name that site, so the slot names a haplotype only "
           "where a reader finds the site, from the snarl decomposition, and it is phased.\n";
    out << "#note\ta fill anchor leaves out a read whose point a snarl's or an off-panel anchor "
           "holds, or a fill anchor written before it, and is written only if at least min-reads "
           "reads remain.\n";
    out << "#note\ta fill anchor writes . for allele, gqn, explained and reliability, which belong "
           "to sites. Its R rows read along the node's forward strand: strand 0 means the read "
           "crosses the point in the direction of the node's forward strand. Their score is the "
           "phred-scaled mismapping probability of the read, clamped as at a site.\n";
    out << "#note\tkind is het (one strand of a genotype with two different alleles), hom (the one "
           "slot of a homozygous genotype, holding every read), hom-split (one strand of a "
           "homozygous genotype whose reads were divided by their strand log-odds), haploid (the "
           "one slot of a genotype of one allele: a nested haploid chain, or a region of ploidy 1), "
           "or one of the fill anchor kinds fill-shared, fill-strand and fill-off-call.\n";
    out << "#H\tA\tnode\tsnarl\tslot\tallele\tgqn\texplained\treliability\tpin\tkind\n";
    out << "#H\tR\tread_id\tstrand\toffset\tscore\n";
    for (size_t i = 0; i < table.names.size(); ++i) {
        out << "#read\t" << i << "\t" << table.names[i] << "\n";
    }
}

/// Write an anchor's A row and its R rows, to a stream set to fixed-point notation.
/// Append `value` to `text` in decimal, as an ostream writes a whole number.
template<typename Number>
static void append_decimal(string& text, Number value) {
    char digits[24];
    const auto written = std::to_chars(digits, digits + sizeof(digits), value);
    text.append(digits, written.ptr);
}

void append_fixed(string& text, double value, int places) {
    if (std::isfinite(value)) {
        // Enough for the digits of the largest double, its point, its places and a sign.
        char digits[400];
        const auto written = std::to_chars(digits, digits + sizeof(digits), value,
                                           std::chars_format::fixed, places);
        if (written.ec == std::errc()) {
            text.append(digits, written.ptr);
            return;
        }
    }
    ostringstream os;
    os << std::fixed << std::setprecision(places) << value;
    text += os.str();
}

static void format_anchor(string& text, const AnchorWriter::Anchor& a,
                          const vector<uint32_t>& row_of) {
    text += "A\t";
    append_decimal(text, a.node);
    text += '\t';
    text += a.snarl;
    text += '\t';
    append_decimal(text, a.slot);
    text += '\t';
    if (a.allele < 0) {
        text += '.';
    } else {
        append_decimal(text, a.allele);
    }
    text += '\t';
    if (std::isnan(a.gqn)) {
        text += '.';
    } else {
        append_fixed(text, a.gqn, 3);
    }
    text += '\t';
    if (std::isnan(a.explained)) {
        text += '.';
    } else {
        append_fixed(text, a.explained, 3);
    }
    text += '\t';
    if (a.reliability < 0.0) {
        text += '.';
    } else {
        append_fixed(text, a.reliability, 2);
    }
    text += '\t';
    append_decimal(text, a.pin);
    text += '\t';
    text += anchor_kind_name(a.kind);
    text += '\n';
    for (const AnchorWriter::ReadRow& r : a.reads) {
        text += "R\t";
        append_decimal(text, row_of[r.read]);
        text += '\t';
        append_decimal(text, (int)r.direction);
        text += '\t';
        append_decimal(text, r.offset);
        text += '\t';
        // A float is written as the double it converts to.
        append_fixed(text, (double)r.score, 1);
        text += '\n';
    }
}

/**
 * Write the anchors' rows, formatting them on several threads.
 *
 * Anchors are taken a batch at a time, and each batch is cut into pieces that threads format into
 * strings of their own. So the text held at once is one batch's rather than the whole file's,
 * since this runs when the run already uses the most memory.
 */
static void write_anchor_rows(ostream& out, const vector<AnchorWriter::Anchor>& all,
                              const vector<uint32_t>& row_of) {
    const size_t piece_anchors = 2048;
    const size_t batch_anchors = piece_anchors * (size_t)max(1, omp_get_max_threads());
    vector<string> pieces;
    for (size_t batch_start = 0; batch_start < all.size(); batch_start += batch_anchors) {
        size_t batch_end = min(all.size(), batch_start + batch_anchors);
        size_t piece_count = (batch_end - batch_start + piece_anchors - 1) / piece_anchors;
        pieces.assign(piece_count, string());
#pragma omp parallel for schedule(dynamic, 1)
        for (size_t p = 0; p < piece_count; ++p) {
            size_t from = batch_start + p * piece_anchors;
            size_t to = min(batch_end, from + piece_anchors);
            for (size_t i = from; i < to; ++i) {
                format_anchor(pieces[p], all[i], row_of);
            }
        }
        for (const string& piece : pieces) {
            out.write(piece.data(), piece.size());
        }
    }
}

void AnchorWriter::write(const string& path, const string& graph_name, const string& sample,
                         const string& reads_source, double mismap_min,
                         const AnchorParams& params) {
    vector<Anchor> all = take_sorted();
    leave_out_held_points(all, params.min_reads, written);
    written.anchors_written = all.size();
    written.placements_written = 0;
    written.written_by_kind.fill(0);
    for (const Anchor& a : all) {
        written.placements_written += a.reads.size();
        ++written.written_by_kind[(size_t)a.kind];
    }
    const FileReadTable table = build_file_read_table(all);

    ofstream out = open_output_file(path);
    write_header(out, graph_name, sample, reads_source, mismap_min, params, table);
    write_anchor_rows(out, all, table.row_of);
    close_output_file(out, path);
}

}
