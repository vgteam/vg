#ifndef VG_ANCHOR_PINS_HPP_INCLUDED
#define VG_ANCHOR_PINS_HPP_INCLUDED

/** \file anchor_pins.hpp
 *
 * Assembly anchors: for each genotyped site, which reads support which of the sample's strands,
 * for pangenome-guided assembly.
 *
 * A *pin* is a point between two adjacent bases of the graph. Each site has two, both read in the
 * site's direction: the *start pin*, just after its start boundary node, and the *end pin*, just
 * before its end boundary node. A read crosses a pin where its walk passes between those two
 * bases, and the anchors record where, as an offset into the read.
 *
 * A site's reads are divided among its *slots*, one for each distinct allele of its chosen
 * genotype, in phase order. An *anchor* is one pin together with the reads of one slot that cross
 * it.
 *
 * A *fill anchor* pins a point that the graph alone chooses, inside a run of nodes with no branch,
 * so that sequence far from any site's pins is pinned too (see `FillAnchors`).
 *
 * This header holds where a read lies on the pins of a site, the table of read names, and what a
 * site keeps of each read for its anchors.
 */

#include <array>
#include <atomic>
#include <cstdint>
#include <mutex>
#include <ostream>
#include <string>
#include <string_view>
#include <unordered_map>
#include <vector>

#include "site_read_source.hpp"
#include "../src/handle.hpp"

namespace vg {

using namespace std;

/**
 * Where one read crosses one pin.
 *
 * `offset` is the 0-based index, in the read as sequenced, of the last read base before the pin,
 * reading in the site's direction. So for `direction == 0` the pin lies just after
 * `read[offset]`, and for `direction == 1` just before it.
 *
 * vg stores a reverse-strand alignment as reverse node visits, with the read as sequenced. So
 * offsets here are in the frame of the read file, as are other read offsets in vg. A consumer that
 * wants the offset in the read oriented along the site uses `len - 1 - offset`.
 */
struct AnchorPlacement {
    /// The read base before the pin, or a negative number when the read does not cross the pin.
    int64_t offset = -1;
    /// 0 when the read crosses the pin in the site's direction, 1 when against it.
    ///
    /// The anchor file writes it in its `strand` column.
    uint8_t direction = 0;
    /// A hash of where the alignment starts.
    ///
    /// It tells apart the alignments that share one read name, such as paired-end mates.
    uint32_t alignment = 0;
    /// Whether the read crosses the pin.
    bool placed() const { return offset >= 0; }
};

/// A tally of the pins resolved, by outcome. Shared across threads.
struct AnchorPinCounters {
    /// Pins resolved and checked against the graph's own base.
    atomic<size_t> verified{0};
    /// Pins whose read base did not match the graph's base. Should be zero.
    ///
    /// A mismatch means a coordinate or strand error in `resolve_anchor_pin`.
    atomic<size_t> verify_failed{0};
    /// Reads whose alignment never visits the pin's node.
    atomic<size_t> no_visit{0};
    /// Reads that visit the pin's node more than once, so that the pin's visit is ambiguous.
    atomic<size_t> repeat_visit{0};
    /// Reads with no base aligned to the node base the pin is defined against.
    ///
    /// A deletion covers that base, or the alignment stops before it.
    atomic<size_t> unaligned_base{0};
    /// Reads at an end pin with no base just before the pin's node on their own walk.
    ///
    /// The read begins at the pin's node, or deletes the node before it.
    atomic<size_t> no_neighbour{0};

    /// Write the tally to a log.
    void report(ostream& out) const;
};

/// A tally of what happened to reads and sites while anchors were made. Shared across threads.
struct AnchorCounters {
    /// How the pins were resolved.
    AnchorPinCounters pins;

    /// Reads whose two pins at one site resolved to the same read position. Such a read is kept at
    /// the start pin only.
    ///
    /// A read that crosses straight from the start boundary node to the end boundary node, carrying
    /// an allele that deletes the interior, has both pins at one position.
    atomic<size_t> coincident{0};
    /// Reads left out because their best-fitting allele was not a called one.
    atomic<size_t> off_call{0};
    /// Sites whose two pins are one point. They get a start pin only.
    ///
    /// A snarl whose two boundary nodes are the same node is one.
    atomic<size_t> degenerate_site{0};
    /// End anchors left out because too few of their reads were missing from their slot's start
    /// anchor.
    atomic<size_t> single_pin{0};
    /// Reads sharing a name with another read at the same site, as paired mates do.
    ///
    /// The file names reads through one table, so such reads share one index there.
    atomic<size_t> shared_name{0};

    /// Homozygous sites split into two slots by the strand log-odds of their reads.
    atomic<size_t> hom_split{0};
    /// Homozygous sites considered for a split and left as one slot, because too few reads were
    /// confidently placed on one of the strands.
    atomic<size_t> hom_unsplit{0};
    /// Reads at a split homozygous site whose strand log-odds name no strand of its phase set.
    ///
    /// Those whose strand is from another phase set, or from more than one, are dropped.
    atomic<size_t> hom_split_no_opinion{0};
    /// Reads at a split homozygous site that have no strand log-odds at all.
    ///
    /// Both slots spell the same allele, so such a read is placed by a coin flip derived from its
    /// name, which puts it in the same slot at every site.
    atomic<size_t> hom_split_coin{0};
    /// Read placements at a heterozygous site whose slot choice used the strand log-odds of the
    /// read.
    ///
    /// Reads with no strand log-odds, or with a strand from another phase set, are left out.
    atomic<size_t> het_phase_tilted{0};

    /// Write the tally to a log.
    void report(ostream& out) const;
};

/**
 * Resolve where one read crosses one pin, and check the result against the graph.
 *
 * The check is made here because the read sequence is available only here. The read base the pin
 * is resolved against, complemented if the read visits the node in reverse, must equal the graph's
 * base. A mismatch is counted in `counters.pins.verify_failed`, and the read is not placed.
 *
 * @param site_backward The orientation in which the site's alleles visit `node_id`. The pin reads
 * in the site's direction.
 * @param exit_pin True for the start pin, where the walk leaves the node. Its reference base is the
 * last base of the node in the site's direction. False for the end pin, where the walk enters the
 * node. Its reference base is the first base of the node.
 * @param pin For a pin inside the node, the number of node bases before the pin, along the node's
 * forward strand, or -1 for a pin at a node end. An exit pin inside the node is resolved against
 * the node base just before it in the site's direction. An entry pin inside the node is resolved
 * against the node base just after it, and its offset is the read base before that one, which can
 * be an inserted base but not a soft-clipped one.
 */
AnchorPlacement resolve_anchor_pin(const SiteRead& read, const HandleGraph& graph,
                                   nid_t node_id, bool site_backward, bool exit_pin,
                                   AnchorCounters& counters, int64_t pin = -1);

/**
 * A table of read names, which gives each distinct name a 32-bit index.
 *
 * A site's anchor evidence and the anchor rows refer to a read by its index rather than keeping a
 * copy of its name, since on a whole genome a read is placed at hundreds of sites. Names can be
 * added from several threads at once, and looked up without a lock. A name, once added, never
 * moves.
 */
class ReadNameTable {
public:
    /// Return the index of a name, adding the name if it is new.
    uint32_t intern(string_view name);

    /// Return the name at an index this table gave out.
    string_view name(uint32_t index) const;

private:
    /// The number of shards, among which names are spread by hash.
    ///
    /// Each shard has its own lock, so that threads adding names rarely wait for each other. An
    /// index is the position of the name in its shard times SHARDS, plus the shard.
    static constexpr size_t SHARDS = 64;
    /// The number of names in one chunk of a shard.
    static constexpr size_t CHUNK = 1 << 16;
    /// The number of chunks a shard can hold.
    static constexpr size_t MAX_CHUNKS = 1 << 12;
    /**
     * One lock's share of the names.
     *
     * A shard stores its names in chunks that are never moved or freed until the shard is
     * destroyed, found through a fixed array of pointers. So a lookup needs no lock while another
     * thread adds a name.
     */
    struct Shard {
        /// Held while a name is added.
        std::mutex mutex;
        /// The index of each name in the shard, keyed by views of the names in `chunks`.
        unordered_map<string_view, uint32_t> index;
        /// The chunks, each an array of CHUNK names, or null where not yet allocated. Owned.
        std::array<std::atomic<string*>, MAX_CHUNKS> chunks{};
        /// The number of names in the shard.
        size_t count = 0;
        ~Shard();
    };
    std::array<Shard, SHARDS> shards;
};

/// Return the read names of the run.
ReadNameTable& read_names();

/// One read's contribution to a site's anchors.
struct AnchorRead {
    /// The read, as its index in read_names().
    uint32_t read = 0;
    /// The MAPQ-derived mismapping probability, clamped between the `min_mismap_prob` and
    /// `max_mismap_prob` of `AlleleLikelihoodParams`.
    float mismap = 0.0f;
    /// Where the read crosses the start pin of the site.
    AnchorPlacement start_pin;
    /// Where the read crosses the end pin of the site.
    AnchorPlacement end_pin;
};

/**
 * What a site's anchors need to know about its reads, kept until the record is rendered.
 *
 * Each read's pins are resolved while its alignment is available, so no alignment is kept. Held on
 * the site's `ReadLikelihoodCallInfo`.
 */
struct AnchorSiteEvidence {
    /// The site's reads.
    vector<AnchorRead> reads;
    /// rel(r, a), row major, reads x alleles, each row normalised to sum to 1.
    vector<float> rel;
    /// The number of candidate alleles, which is the row length of `rel`.
    size_t n_alleles = 0;
    /// The full length of each candidate allele, for the allele-length weights of each read's
    /// confidence.
    ///
    /// These are full lengths rather than the unique lengths the genotype model uses, since unique
    /// lengths depend on the pair of alleles called. They are kept before the genotype is known,
    /// and the linkage model can still change the pair.
    vector<uint32_t> allele_length;
    /// The mean read length R that the site's likelihood matrix used for its length weights.
    ///
    /// See AlleleReadLikelihoods::set_length_weights.
    float mean_read_length = 0.0f;
    /// Whether the allele-length weights depend on the allele lengths, or are flat.
    bool length_weighted = true;

    /// The node the start pin lies on.
    nid_t start_node = 0;
    /// The node the end pin lies on.
    nid_t end_node = 0;
    /// Where the start pin lies in its node: the number of node bases before it, along the node's
    /// forward strand.
    ///
    /// For a snarl the start pin follows its node in the site's direction.
    uint32_t start_pin = 0;
    /// Where the end pin lies in its node: the number of node bases before it, along the node's
    /// forward strand.
    ///
    /// For a snarl the end pin precedes its node in the site's direction.
    uint32_t end_pin = 0;
    /// Whether the site lies inside nodes, as an off-panel site does. Its pins then bracket the
    /// bases its alleles change.
    bool inside_node = false;

    /// Return rel(read, allele).
    float rel_at(size_t read, size_t allele) const {
        return rel[read * n_alleles + allele];
    }
    /// Return the bytes held, for the progress line.
    size_t bytes() const;
};

}

#endif
