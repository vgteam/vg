#include "anchor_pins.hpp"
#include "../src/utility.hpp"
#include "../src/path.hpp"

#include <cctype>
#include <cstdint>
#include <functional>
#include <mutex>
#include <ostream>
#include <stdexcept>
#include <string>
#include <string_view>

namespace vg {

using namespace std;

void AnchorPinCounters::report(ostream& out) const {
    out << "[vg call] anchors: " << verified.load() << " pins verified against the graph, "
        << verify_failed.load() << " failed" << endl;
    out << "[vg call] anchor pins refused: " << no_visit.load()
        << " read does not visit the boundary node, " << repeat_visit.load()
        << " visits it more than once, " << unaligned_base.load()
        << " no read base aligned to the pin's node base, " << no_neighbour.load()
        << " nothing upstream of an entry pin" << endl;
}

void AnchorCounters::report(ostream& out) const {
    pins.report(out);
    out << "[vg call] anchor reads: " << coincident.load()
        << " with both pins at one position (kept at S, dropped at E), " << off_call.load()
        << " fitting no called allele";
    if (shared_name.load() > 0) {
        out << ", " << shared_name.load()
            << " sharing a read name with another read at the same site (paired mates do; the name "
               "then does not identify an alignment)";
    }
    if (degenerate_site.load() > 0) {
        out << ", " << degenerate_site.load() << " sites whose two pins are one point";
    }
    if (single_pin.load() > 0) {
        out << ", " << single_pin.load()
            << " sites given only their start pin because the end pin held no reads of its own";
    }
    out << endl;
    if (hom_split.load() > 0 || hom_unsplit.load() > 0) {
        out << "[vg call] anchors: " << hom_split.load() << " homozygous sites split by read phase, "
            << hom_unsplit.load()
            << " left collapsed for want of a confident partition on both strands";
        if (hom_split_no_opinion.load() > 0) {
            out << "; " << hom_split_no_opinion.load()
                << " read placements at split sites had no cross-site opinion; "
                << hom_split_coin.load() << " were assigned by the per-read coin and "
                << (hom_split_no_opinion.load() - hom_split_coin.load())
                << " dropped for having a strand only in another phase set";
        }
        out << endl;
    }
    if (het_phase_tilted.load() > 0) {
        out << "[vg call] anchors: " << het_phase_tilted.load()
            << " read placements at heterozygous sites used the read's cross-site strand" << endl;
    }
}

/**
 * The first and last read base of one mapping that consume a node base.
 *
 * Kept for each mapping rather than as one run over the read, because the entry pin must step
 * exactly one node back along the read's walk. A merged run cannot tell the last base of the
 * previous node from the last base before several deleted nodes.
 */
struct MappingExtent {
    /// The first read base aligned to a node base, or -1 when the mapping consumes no node base,
    /// as for a node the read deletes.
    int64_t first_consuming = -1;
    /// The last read base aligned to a node base, or -1 when the mapping consumes no node base.
    int64_t last_consuming = -1;
};

/// Return the extent of a mapping whose first read base is `read_start`.
static MappingExtent extent_of(const Mapping& m, size_t read_start) {
    MappingExtent out;
    size_t read_pos = read_start;
    for (int j = 0; j < m.edit_size(); ++j) {
        const Edit& e = m.edit(j);
        if (e.from_length() > 0 && e.to_length() > 0 && e.from_length() == e.to_length()) {
            if (out.first_consuming < 0) {
                out.first_consuming = (int64_t)read_pos;
            }
            out.last_consuming = (int64_t)(read_pos + (size_t)e.to_length() - 1);
        }
        read_pos += (size_t)e.to_length();
    }
    return out;
}

/// Return a hash of where an alignment starts, which tells apart alignments of one read name.
static uint32_t alignment_tag(const Path& path) {
    if (path.mapping_size() == 0) {
        return 0;
    }
    const Position& first = path.mapping(0).position();
    return (uint32_t)(((uint64_t)first.node_id() * 0x9E3779B97F4A7C15ULL) >> 32)
           ^ (uint32_t)(first.offset() * 2 + (first.is_reverse() ? 1 : 0));
}

/// A read's visits to the node a pin lies on.
struct PinNodeVisit {
    /// How many mappings of the read visit the node.
    size_t visits = 0;
    /// The index of the last mapping that visits the node, or -1 for none.
    int mapping = -1;
    /// The read base where that mapping starts.
    size_t read_start = 0;
    /// The read base where the mapping before it starts, or 0 when it is the first mapping.
    size_t before_read_start = 0;
};

/**
 * Find a read's visits to a node from the read's index of mappings near the site.
 *
 * The pin node is a boundary of the site, so every visit to it is in the index.
 */
static PinNodeVisit find_indexed_visit(const SiteRead& read, nid_t node_id) {
    const Path& path = read.aln->path();
    PinNodeVisit found;
    for (size_t k = 0; k < read.mapping_count; ++k) {
        const auto i = (int)read.mappings[k];
        if (path.mapping(i).position().node_id() != node_id) {
            continue;
        }
        ++found.visits;
        found.mapping = i;
        found.read_start = read.read_offsets[i];
    }
    if (found.mapping > 0) {
        found.before_read_start = read.read_offsets[found.mapping - 1];
    }
    return found;
}

/// Find a read's visits to a node by walking its whole alignment.
static PinNodeVisit find_walked_visit(const Path& path, nid_t node_id) {
    PinNodeVisit found;
    size_t read_pos = 0;
    for (int i = 0; i < path.mapping_size(); ++i) {
        const Mapping& m = path.mapping(i);
        if (m.position().node_id() == node_id) {
            ++found.visits;
            found.mapping = i;
            found.read_start = read_pos;
        }
        read_pos += (size_t)mapping_to_length(m);
    }
    if (found.mapping > 0) {
        found.before_read_start =
            found.read_start - (size_t)mapping_to_length(path.mapping(found.mapping - 1));
    }
    return found;
}

/**
 * Return the node base a pin is defined against, in node-forward coordinates.
 *
 * An exit (S) pin follows the last base of the node in the site's direction. An entry (E) pin
 * precedes the first base of the node in the site's direction. A pin inside the node uses the
 * node base before it in the site's direction for an exit pin, and the node base after it for an
 * entry pin.
 *
 * @returns -1 when a pin inside the node has no such base.
 */
static int64_t pin_reference_base(size_t node_len, bool site_backward, bool exit_pin, int64_t pin) {
    if (pin >= 0) {
        const int64_t inside = (exit_pin != site_backward) ? pin - 1 : pin;
        if (inside < 0 || inside >= (int64_t)node_len) {
            return -1;
        }
        return inside;
    }
    // An exit pin with the site reading the node forward, or an entry pin with the site reading it
    // backward, is defined against the last base of the node's forward strand.
    if (exit_pin != site_backward) {
        return (int64_t)node_len - 1;
    }
    return 0;
}

/// The read base aligned to one node base, as found in the mapping's edits.
struct AlignedReadBase {
    /// The read base, or -1 when no read base is aligned to the node base.
    int64_t index = -1;
    /// Whether the edit holding the base is a match.
    bool exact = false;
    /// The base the read has in a mismatch edit, or 0 when the edit records none.
    char substituted = 0;
};

/// Return the read base aligned to the node base `offset` bases into an edit of equal from and to
/// lengths, which starts at read base `read_start`.
static AlignedReadBase read_base_in_edit(const Edit& e, size_t offset, size_t read_start) {
    AlignedReadBase found;
    found.index = (int64_t)(read_start + offset);
    if (e.sequence().empty()) {
        found.exact = true;
    } else if (e.sequence().size() == (size_t)e.to_length()) {
        found.substituted = e.sequence()[offset];
    }
    return found;
}

/**
 * Find the read base aligned to node base `q_vis` of a mapping, by walking its edits.
 *
 * @param q_vis The node base, in the orientation the read visits the node in, in which the
 * mapping's offsets are measured.
 * @param read_start The read base where the mapping starts.
 */
static AlignedReadBase aligned_read_base(const Mapping& m, size_t q_vis, size_t read_start) {
    AlignedReadBase found;
    auto node_pos = (size_t)m.position().offset();
    size_t rp = read_start;
    for (int j = 0; j < m.edit_size(); ++j) {
        const Edit& e = m.edit(j);
        const auto from = (size_t)e.from_length();
        const auto to = (size_t)e.to_length();
        if (from > 0 && q_vis >= node_pos && q_vis < node_pos + from) {
            // A deleted node base (to == 0), or one inside a replacement of unequal length, has no
            // corresponding read base.
            if (from == to) {
                found = read_base_in_edit(e, q_vis - node_pos, rp);
            }
            break;
        }
        node_pos += from;
        rp += to;
    }
    return found;
}

/**
 * Check a read base against the graph, and count the outcome.
 *
 * On a match edit the read base must be the graph's base, complemented when the read visits the
 * node in reverse, which catches offset and strand errors. On a mismatch edit the read base
 * differs from the graph's, so it is compared with the edit's recorded sequence, which still
 * catches offset errors. A mismatch edit with no recorded sequence cannot be checked.
 *
 * @returns false if the check failed.
 */
static bool verify_read_base(char read_base, const AlignedReadBase& aligned, const HandleGraph& graph,
                             handle_t handle, size_t q_fwd, bool is_rev, AnchorPinCounters& counters) {
    char want = 0;
    if (aligned.exact) {
        const char node_base = graph.get_base(handle, q_fwd);
        want = (char)toupper(is_rev ? reverse_complement(node_base) : node_base);
    } else if (aligned.substituted != 0) {
        want = (char)toupper(aligned.substituted);
    } else {
        return true;
    }
    if (read_base != want) {
        ++counters.verify_failed;
        return false;
    }
    ++counters.verified;
    return true;
}

/**
 * Return the read base before an entry pin at a node end, or -1 if the read has none.
 *
 * The reference base of an entry pin is downstream of the pin, so the offset is the read base
 * just upstream. That is the adjacent base on the previous node of the read's walk. Stepping back
 * by read index instead would pass over a node the read deletes, which has no read bases, and land
 * on the pin of the neighbouring snarl. So we step one mapping along the walk, skipping insertions
 * and soft clips, which consume no node base. If that mapping consumes no node base at all, the
 * node upstream is deleted in this read and the read has no placement.
 */
static int64_t entry_pin_neighbour(const Alignment& aln, const PinNodeVisit& visit,
                                   uint8_t direction) {
    const Path& path = aln.path();
    const int neighbour = (direction == 0) ? visit.mapping - 1 : visit.mapping + 1;
    if (neighbour < 0 || neighbour >= path.mapping_size()) {
        // The read begins (or ends) here, so it does not cross the pin.
        return -1;
    }
    size_t neighbour_read_start = visit.before_read_start;
    if (direction != 0) {
        neighbour_read_start = visit.read_start + (size_t)mapping_to_length(path.mapping(visit.mapping));
    }
    const MappingExtent adjacent = extent_of(path.mapping(neighbour), neighbour_read_start);
    const int64_t candidate = (direction == 0) ? adjacent.last_consuming : adjacent.first_consuming;
    if (candidate < 0 || candidate >= (int64_t)aln.sequence().size()) {
        return -1;
    }
    return candidate;
}

AnchorPlacement resolve_anchor_pin(const SiteRead& read, const HandleGraph& graph,
                                   nid_t node_id, bool site_backward, bool exit_pin,
                                   AnchorCounters& counters, int64_t pin) {
    AnchorPlacement out;
    const Alignment& aln = *read.aln;
    const Path& path = aln.path();
    out.alignment = alignment_tag(path);

    const PinNodeVisit visit = read.indexed() ? find_indexed_visit(read, node_id)
                                              : find_walked_visit(path, node_id);
    if (visit.visits == 0) {
        // A read that starts inside the site does not visit the start boundary, and one that ends
        // inside it does not visit the end boundary.
        ++counters.pins.no_visit;
        return out;
    }
    if (visit.visits > 1) {
        ++counters.pins.repeat_visit;
        return out;
    }

    const Mapping& m = path.mapping(visit.mapping);
    const bool is_rev = m.position().is_reverse();
    handle_t handle = graph.get_handle(node_id, false);
    const size_t node_len = graph.get_length(handle);
    if (node_len == 0) {
        ++counters.pins.unaligned_base;
        return out;
    }
    const int64_t reference_base = pin_reference_base(node_len, site_backward, exit_pin, pin);
    if (reference_base < 0) {
        ++counters.pins.unaligned_base;
        return out;
    }
    const auto q_fwd = (size_t)reference_base;
    const size_t q_vis = is_rev ? (node_len - 1 - q_fwd) : q_fwd;

    const AlignedReadBase aligned = aligned_read_base(m, q_vis, visit.read_start);
    if (aligned.index < 0 || (size_t)aligned.index >= aln.sequence().size()) {
        ++counters.pins.unaligned_base;
        return out;
    }
    if (const auto read_base = (char)toupper(aln.sequence()[aligned.index]);
        !verify_read_base(read_base, aligned, graph, handle, q_fwd, is_rev, counters.pins)) {
        return out;
    }

    // `is_rev` is relative to the node, and `site_backward` is the site's orientation on it, so
    // the read crosses the pin in the site's direction when they agree.
    out.direction = (is_rev == site_backward) ? 0 : 1;

    if (exit_pin) {
        // The reference base is just upstream of the pin, which is what `offset` reports.
        out.offset = aligned.index;
        return out;
    }
    if (pin >= 0) {
        // An entry pin inside the node takes the read base just upstream of the reference base. A
        // read whose alignment begins (or ends) at the reference base, soft clipped or not, does
        // not cross the pin.
        if (const int64_t upstream = out.direction == 0 ? aligned.index - 1 : aligned.index + 1;
            upstream < softclip_start(path)
            || upstream >= (int64_t)aln.sequence().size() - softclip_end(path)) {
            ++counters.pins.no_neighbour;
        } else {
            out.offset = upstream;
        }
        return out;
    }
    const int64_t neighbour = entry_pin_neighbour(aln, visit, out.direction);
    if (neighbour < 0) {
        ++counters.pins.no_neighbour;
        return out;
    }
    out.offset = neighbour;
    return out;
}

uint32_t ReadNameTable::intern(string_view name) {
    size_t s = std::hash<string_view>{}(name) % SHARDS;
    Shard& shard = shards[s];
    std::scoped_lock guard(shard.mutex);
    if (auto found = shard.index.find(name); found != shard.index.end()) {
        return found->second;
    }
    size_t position = shard.count;
    if (position / CHUNK >= MAX_CHUNKS || position * SHARDS + s > UINT32_MAX) {
        throw runtime_error("too many distinct read names for a 32-bit index");
    }
    string* chunk = shard.chunks[position / CHUNK].load(std::memory_order_acquire);
    if (chunk == nullptr) {
        chunk = new string[CHUNK];
        shard.chunks[position / CHUNK].store(chunk, std::memory_order_release);
    }
    chunk[position % CHUNK] = name;
    ++shard.count;
    auto index = (uint32_t)(position * SHARDS + s);
    shard.index.try_emplace(string_view(chunk[position % CHUNK]), index);
    return index;
}

string_view ReadNameTable::name(uint32_t index) const {
    const Shard& shard = shards[index % SHARDS];
    size_t position = index / SHARDS;
    const string* chunk = shard.chunks[position / CHUNK].load(std::memory_order_acquire);
    return chunk[position % CHUNK];
}

ReadNameTable::Shard::~Shard() {
    for (const auto& chunk : chunks) {
        delete[] chunk.load();
    }
}

ReadNameTable& read_names() {
    // Leak the table, so that the process does not free millions of names one by one at exit.
    static auto* table = new ReadNameTable();
    return *table;
}

size_t AnchorSiteEvidence::bytes() const {
    // Names are held once, in read_names(), not per site.
    size_t total = sizeof(AnchorSiteEvidence);
    total += reads.capacity() * sizeof(AnchorRead);
    total += rel.capacity() * sizeof(float);
    total += allele_length.capacity() * sizeof(uint32_t);
    return total;
}

}
