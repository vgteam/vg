/** \file realigned_scoring.cpp
 *
 * Scores a read against each allele it was aligned to again (`CandidateAlleles::realigned`) by that
 * alignment. Methods of GraphAlignedAlleleLikelihoodCalculator.
 */

#include "allele_likelihood.hpp"

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <memory>
#include <optional>
#include <string>
#include <unordered_set>
#include <utility>
#include <vector>

namespace vg {

using namespace std;

/// Return the score, in nats, of the edits of `aln` on its read bases [`from`, `to`), with
/// `scorer`: matches and mismatches base by base, each gap the read has there as one gap, and
/// each gap where the read has bases the graph lacks with `insertion_nats` more.
static double score_read_bases(const Alignment& aln, size_t from, size_t to,
                               const EditAlignmentScorer& scorer, double insertion_nats) {
    if (to <= from) {
        return 0.0;
    }
    const string& seq = aln.sequence();
    const string& qual = aln.quality();
    int32_t score = 0;
    double nats = 0.0;
    size_t at = 0;
    for (const Mapping& mapping : aln.path().mapping()) {
        for (const Edit& edit : mapping.edit()) {
            const size_t read_bases = (size_t)edit.to_length();
            const size_t graph_bases = (size_t)edit.from_length();
            const size_t begin = std::max(at, from);
            const size_t end = std::min({at + read_bases, to, seq.size()});
            if (read_bases == graph_bases && end > begin) {
                auto first = seq.begin() + (ptrdiff_t)begin;
                auto last = seq.begin() + (ptrdiff_t)end;
                auto quality = qual.empty() ? seq.begin() : qual.begin() + (ptrdiff_t)begin;
                score += edit.sequence().empty() ? scorer.score_exact_match(first, last, quality)
                                                 : scorer.score_mismatch(first, last, quality);
            } else if (read_bases > graph_bases && end > begin) {
                score += scorer.score_gap(end - begin);
                nats += insertion_nats;
            } else if (read_bases < graph_bases && at > from && at < to) {
                score += scorer.score_gap(graph_bases - read_bases);
            }
            at += read_bases;
        }
    }
    return scorer.get_log_base() * (double)score + nats;
}

/// Return the first and past-last read bases that `aln`, an alignment to a graph of one
/// sequence cut into nodes of `RealignedReads::node_length` bases from ID 1 and read forward,
/// puts on the bases [`from`, `to`) of that sequence, or nothing where it puts none there.
static optional<pair<size_t, size_t>> read_bases_on(const Alignment& aln, size_t from,
                                                    size_t to) {
    optional<pair<size_t, size_t>> found;
    size_t at = 0;
    for (const Mapping& mapping : aln.path().mapping()) {
        size_t on = (size_t)(mapping.position().node_id() - 1) * RealignedReads::node_length
                    + (size_t)mapping.position().offset();
        for (const Edit& edit : mapping.edit()) {
            const size_t read_bases = (size_t)edit.to_length();
            const size_t graph_bases = (size_t)edit.from_length();
            size_t first = at;
            size_t last = at;
            if (read_bases == graph_bases) {
                const size_t begin = std::max(on, from);
                const size_t end = std::min(on + graph_bases, to);
                if (end > begin) {
                    first = at + (begin - on);
                    last = at + (end - on);
                }
            } else if (read_bases > 0 && on >= from && on <= to) {
                last = at + read_bases;
            }
            if (last > first) {
                found = found ? make_pair(std::min(found->first, first),
                                          std::max(found->second, last))
                              : make_pair(first, last);
            }
            at += read_bases;
            on += graph_bases;
        }
    }
    return found;
}

optional<int32_t> GraphAlignedAlleleLikelihoodCalculator::score_realigned(
    const Alignment& aln, const unordered_set<nid_t>& site_nodes, const CandidateAlleles& alleles,
    const EditAlignmentScorer& read_scorer, vector<double>& row) const {
    const size_t length = aln.sequence().size();
    // The read bases the record puts on the site.
    optional<pair<size_t, size_t>> own;
    size_t at = 0;
    for (const Mapping& mapping : aln.path().mapping()) {
        size_t bases = 0;
        for (const Edit& edit : mapping.edit()) {
            bases += (size_t)edit.to_length();
        }
        if (site_nodes.contains(mapping.position().node_id()) && bases > 0) {
            own = own ? make_pair(own->first, at + bases) : make_pair(at, at + bases);
        }
        at += bases;
    }
    if (!own) {
        return std::nullopt;
    }
    // Each allele's alignment of the read, read forward along the allele, and whether it reads
    // the read backwards, with the read bases it puts on the site.
    struct Used {
        size_t allele;
        Alignment forward;
        bool backwards;
    };
    vector<Used> used;
    pair<size_t, size_t> covered = *own;
    optional<int32_t> lowest;
    const string backwards_bases = reverse_complement(aln.sequence());
    for (size_t a = 0; a < alleles.realigned.size() && a < row.size(); ++a) {
        const shared_ptr<const RealignedReads>& reads = alleles.realigned[a];
        if (!reads) {
            continue;
        }
        const auto found = reads->by_read.find(aln.name());
        if (found == reads->by_read.end()) {
            continue;
        }
        const Alignment& record = found->second;
        if (record.path().mapping_size() == 0) {
            continue;
        }
        Alignment forward = record;
        if (record.path().mapping(0).position().is_reverse()) {
            const size_t total = reads->length;
            forward = reverse_complement_alignment(record, [&](nid_t id) {
                const size_t begin = (size_t)(id - 1) * RealignedReads::node_length;
                return (int64_t)std::min(RealignedReads::node_length,
                                         total > begin ? total - begin : 0);
            });
        }
        bool backwards = false;
        if (forward.sequence() != aln.sequence()) {
            if (forward.sequence() != backwards_bases) {
                continue;
            }
            backwards = true;
        }
        const optional<pair<size_t, size_t>> on = read_bases_on(forward, reads->site_from,
                                                                reads->site_to);
        if (!on) {
            continue;
        }
        const pair<size_t, size_t> mine = backwards ? make_pair(length - on->second,
                                                                length - on->first)
                                                    : *on;
        covered = {std::min(covered.first, mine.first), std::max(covered.second, mine.second)};
        lowest = std::min(lowest.value_or(record.mapping_quality()), record.mapping_quality());
        used.push_back(Used{a, std::move(forward), backwards});
    }
    if (used.empty()) {
        return std::nullopt;
    }
    // The other entries are scored on the bases the record leaves out by its own edits.
    const double beyond =
        score_read_bases(aln, covered.first, own->first, read_scorer, params.insertion_gap_nats)
        + score_read_bases(aln, own->second, covered.second, read_scorer,
                           params.insertion_gap_nats);
    vector<char> replaced(row.size(), 0);
    for (const Used& one : used) {
        const pair<size_t, size_t> span = one.backwards
                                              ? make_pair(length - covered.second,
                                                          length - covered.first)
                                              : covered;
        row[one.allele] = score_read_bases(one.forward, span.first, span.second, read_scorer,
                                           params.insertion_gap_nats);
        replaced[one.allele] = 1;
    }
    for (size_t a = 0; a < row.size(); ++a) {
        if (!replaced[a] && std::isfinite(row[a])) {
            row[a] += beyond;
        }
    }
    return lowest;
}

}
