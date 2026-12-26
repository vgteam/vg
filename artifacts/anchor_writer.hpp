#ifndef VG_ANCHOR_WRITER_HPP_INCLUDED
#define VG_ANCHOR_WRITER_HPP_INCLUDED

/** \file anchor_writer.hpp
 *
 * The anchors of the output, and AnchorWriter, which holds them, orders them, leaves out what
 * the options ask it to, and writes the anchor file.
 */

#include <array>
#include <cstdint>
#include <string>
#include <vector>

#include "anchor_pins.hpp"
#include "../src/handle.hpp"

namespace vg {

using namespace std;

/// Thresholds and switches for the assembly anchors.
struct AnchorParams {
    /// Whether anchors are made at all.
    bool enabled = false;
    /// Write anchors only at diploid heterozygous sites.
    ///
    /// Homozygous sites and haploid ones, nested haploid chains included, are left out, though
    /// they connect the reads that cross them.
    bool het_only = false;

    /// Write a slot's end anchor only where it holds at least this many reads that the slot's start
    /// anchor does not. 0 writes it always.
    ///
    /// Both pins of a site divide the reads the same way, so an end anchor adds only another
    /// point. If every read at it is also at the start anchor, it adds no link between reads.
    /// Which reads reach each pin depends on depth and read length, so the anchors written depend
    /// on them too.
    size_t end_pin_min_new = 0;
    /// Write anchors only at sites with no child chains.
    bool leaf_only = false;
    /// The fewest reads an anchor must hold to be written.
    size_t min_reads = 2;
    /// The smallest GQN a site must have for its anchors to be written, or 0 for no limit.
    double min_gqn = 0.0;
    /// The smallest confidence a read must have to be placed in an anchor.
    double min_read_score = 0.0;
    /// Whether to keep reads whose best-fitting allele, over all candidate alleles, was not
    /// called.
    ///
    /// Off by default, so that a read that fits neither called allele is not placed on one.
    bool keep_off_call = false;

    /// Where this run's counters live, or null to not count.
    ///
    /// Not owned. The likelihood calculator counts into the same ones.
    AnchorCounters* counters = nullptr;

    /// Whether to divide a homozygous site's reads between two slots by the sign of their strand
    /// log-odds.
    ///
    /// A homozygous site's alleles say nothing about which strand a read came from, so its reads
    /// can be divided only by the heterozygous sites they also cross. Off by default, since a
    /// wrongly divided site is worse for an assembler than an undivided one.
    bool hom_split = false;

    /// Minimum size of a read's tempered strand log-odds for it to count as confidently placed,
    /// when deciding whether a homozygous site may be split.
    ///
    /// 0.5 is a strand probability of about 62%. This decides whether the site is split, not
    /// which reads are kept. At a split site every read is placed, except one whose strand is from
    /// another phase set, and its confidence is written in its row so that a consumer can filter.
    double phase_min = 0.5;

    /// Minimum number of confidently placed reads on each strand before a homozygous site may be
    /// split.
    ///
    /// A lower value splits more sites, which joins longer runs of anchors that each name a
    /// strand. But a run that joins across a phasing error puts the sequence after it on the wrong
    /// strand. The count is of reads with a resolved pin, a superset of the reads written to the
    /// file, so it cannot be recomputed exactly from the file. It is a raw count, not scaled to
    /// depth.
    size_t phase_min_side = 10;

    /// Whether to choose a read's slot at a heterozygous site using its strand log-odds as well as
    /// its allele match. On by default.
    ///
    /// The strand log-odds, computed leaving this site out, multiply the weight of the slot they
    /// disfavour by exp(-|log-odds|), as `phase_aware_correction` does in re-genotyping. Without
    /// them each site places a read from its own alleles alone, so neighbouring sites can disagree
    /// about a read's strand. With them, the anchors agree with the phasing where the strand is
    /// confident, so they are no longer an independent check on it.
    bool phase_hets = true;

    /// The spacing, in bases, of the fill points placed inside runs of nodes with no branch, or 0
    /// for no fill anchors (see `FillAnchors`).
    size_t fill_spacing = 0;
};

/// What placed an anchor's pin. When two anchors would hold one read point, the anchor whose pin
/// source comes first in this list keeps it.
enum class PinSource : uint8_t {
    /// A snarl, which pins next to its boundary nodes.
    snarl,
    /// An off-panel site, which pins inside a node around the bases its alleles change.
    off_panel,
    /// A fill point, inside a run of nodes with no branch (see `FillAnchors`).
    fill,
};

/// The kind of an anchor, which the anchor file writes in its `kind` column.
enum class AnchorKind : uint8_t {
    /// One strand of a genotype with two different alleles.
    het,
    /// The one slot of a homozygous genotype, which holds every read.
    hom,
    /// One strand of a homozygous genotype whose reads were divided by their strand log-odds.
    hom_split,
    /// The one slot of a genotype of one allele: a nested haploid chain, or a site in a region
    /// of ploidy 1.
    haploid,
    /// A fill point that both of the sample's strands cross, or that no site holds.
    fill_shared,
    /// A fill point that only one strand's called walk crosses.
    fill_strand,
    /// A fill point that no called walk crosses.
    fill_off_call,
};

/// The number of anchor kinds.
constexpr size_t ANCHOR_KIND_COUNT = 7;

/// Return the name the anchor file writes for an anchor kind.
const char* anchor_kind_name(AnchorKind kind);

/// Append `value` to `text` with `places` digits after the point, as an ostream set to
/// `std::fixed` with that precision writes it, as `printf` does with `%.*f`.
void append_fixed(string& text, double value, int places);

/**
 * A collector of anchors, which writes them to the anchor TSV once all are in.
 *
 * Rows are ordered by node ID, each anchor row followed by its read rows. Read rows do not repeat
 * the key of their anchor, so a read row means nothing without the anchor row above it. The file
 * header says so.
 */
class AnchorWriter {
public:
    /// One read placed in an anchor, as the file writes it.
    struct ReadRow {
        /// The read, as its index in read_names().
        uint32_t read = 0;
        /// Which alignment of the read it is; see `AnchorPlacement::alignment`.
        uint32_t alignment = 0;
        /// The read base before the pin; see `AnchorPlacement::offset`.
        int64_t offset = -1;
        /// The read's confidence in its slot, phred-scaled.
        float score = 0.0f;
        /// The direction the read crosses the pin in; see `AnchorPlacement::direction`.
        uint8_t direction = 0;
    };
    /// One pin of one site, with the reads of one slot that cross it.
    struct Anchor {
        /// The node the pin lies on.
        nid_t node = 0;
        /// Where the pin lies in `node`: the number of node bases before it, along the node's
        /// forward strand.
        uint32_t pin = 0;
        /// The site's ID in the VCF.
        string snarl;
        /// Which slot of the chosen phased pair this anchor holds.
        ///
        /// Slot i is field i of the record's `GT` at the same site ID, so slot 0 is the left allele
        /// and slot 1 the right. A homozygote has one slot, 0, holding every read, unless
        /// `AnchorParams::hom_split` divides it. A nested chain at ploidy 1 also has one slot, the
        /// parent's strand that carries it, which the VCF writes as `a|.` or `.|a`, so its slot can
        /// be 1.
        int slot = 0;
        /// The candidate traversal the slot carries, as an index into the site's candidate
        /// traversals, or -1 for a fill anchor, which has none. This is not a VCF allele number.
        int allele = -1;
        /// The site's GQN, or NaN where it has none.
        double gqn = -1.0;
        /// The share of the site's reads that its genotype explains, or NaN for a fill anchor.
        double explained = 1.0;
        /// The site's reliability: the mean confidence of the reads written for it, each read
        /// counted once, or -1 where the site wrote no read.
        ///
        /// The read rows give confidences to one decimal only, so it is written here as well.
        double reliability = -1.0;
        /// What placed the anchor's pin.
        PinSource source = PinSource::snarl;
        /// The kind of the anchor, for the file's `kind` column.
        AnchorKind kind = AnchorKind::het;
        /// The reads placed in the anchor.
        vector<ReadRow> reads;
    };
    /// What `write` wrote and left out.
    struct Tally {
        /// The anchors written.
        size_t anchors_written = 0;
        /// The read rows written.
        size_t placements_written = 0;
        /// The read rows of off-panel anchors left out, because another anchor holds their point.
        size_t placements_left_out = 0;
        /// The off-panel anchors left out, because too few of their reads were left.
        size_t anchors_left_out = 0;
        /// The read rows of fill anchors left out, because another anchor holds their point.
        size_t fill_placements_left_out = 0;
        /// The fill anchors left out, because too few of their reads were left.
        size_t fill_anchors_left_out = 0;
        /// The anchors written of each kind, indexed by `AnchorKind`.
        std::array<size_t, ANCHOR_KIND_COUNT> written_by_kind{};
    };

    /// Make a writer that collects anchors from up to `threads` OpenMP threads at once.
    explicit AnchorWriter(size_t threads);

    /// Add an anchor to the queue of the calling OpenMP thread, found by `omp_get_thread_num()`.
    void add(Anchor&& anchor);

    /// Return the number of anchors collected and not yet written.
    size_t anchor_count() const;

    /**
     * Sort the collected anchors and write them to a file.
     *
     * Anchors are ordered by node. On one node, the anchors of sites come first, ordered by
     * (snarl, slot, pin), and fill anchors after them, ordered by pin.
     *
     * No point of a read alignment is written in two anchors. An off-panel anchor leaves out a
     * read whose point a snarl's anchor holds, or an earlier off-panel anchor in the file. A fill
     * anchor leaves out a read whose point a snarl's or an off-panel anchor holds, or an earlier
     * fill anchor in the file. Each off-panel and fill anchor is then left out itself if it holds
     * fewer than `params.min_reads` reads.
     *
     * Throw where the file cannot be opened or written.
     */
    void write(const string& path, const string& graph_name, const string& sample,
               const string& reads_source, double mismap_min, const AnchorParams& params);

    /// Return what the last `write` wrote and left out.
    const Tally& tally() const { return written; }

private:
    /// Remove and return every collected anchor, in the order the file writes them.
    vector<Anchor> take_sorted();

    /// The anchors collected, one queue for each OpenMP thread.
    vector<vector<Anchor>> queues;
    /// What the last `write` wrote and left out.
    Tally written;
};

}

#endif
