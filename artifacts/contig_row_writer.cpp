#include "contig_row_writer.hpp"
#include "allele_splicer.hpp"
#include "linkage_hmm.hpp"
#include "materialized_site.hpp"

#include <algorithm>
#include <cstdint>
#include <limits>
#include <map>
#include <span>
#include <sstream>
#include <string>
#include <tuple>
#include <unordered_set>
#include <utility>
#include <vector>

namespace vg::multipass {

using namespace std;

size_t strand_haplotype(const PhaseCall& call, int strand) {
    return strand == 0 ? call.hap_first : call.hap_second;
}

StrandKind strand_kind(const PhaseCall& call, int strand) {
    if (strand_haplotype(call, strand) != LinkageModel::NO_HAPLOTYPE) {
        return StrandKind::Carried;
    }
    if (call.nested_strand >= 0 && (int)call.nested_strand != strand) {
        return StrandKind::Empty;
    }
    return StrandKind::Unexplained;
}

void ContigRowWriter::write() {
    if (strand >= strand_count()) {
        return;
    }
    collect_strand_sites();
    write_runs();
    write_allele_rows();
}

void ContigRowWriter::note_row(gbwt::edge_type position, gbwt::node_type end) {
    if (vector<gbwt::node_type> row_nodes; walk.nodes_to(position, end, row_nodes)) {
        visits.append_row(fragment, row_nodes);
    }
}

void ContigRowWriter::write_allele_rows() {
    visits.index_visits();
    const HandleGraph& graph = *exact.graph;
    unordered_set<size_t> written;
    written.reserve(sites.size() * 2);
    for (const PhaseCall& call : sites) {
        written.insert(call.record_key);
    }

    vector<AlleleRow> rows;
    vector<Put> puts;
    // Whether each visit lies inside a top-level snarl, between its two bounds.
    vector<uint8_t> inside(visits.size(), 0);
    // The changes the strand's edit sites make, by node.
    map<nid_t, vector<AlleleSplicer::StepEdit>> node_edits;
    for (const PhaseCall& call : exact.genotyped) {
        for (const StrandAlleles::NodeChange& change :
             exact.alleles->changes_of(call.record_key, strand)) {
            node_edits[change.node].push_back(AlleleSplicer::StepEdit{
                0, change.at, change.removed, change.added, call.record_key});
        }
        StrandAlleles::Allele allele;
        if (!exact.alleles->find(call.record_key, strand, allele)) {
            continue;
        }
        ++counters.strands_compared;
        const gbwt::node_type start = allele.walk.front();
        const gbwt::node_type end = allele.walk.back();
        const vector<RowVisits::Crossing> found =
            start == end ? vector<RowVisits::Crossing>() : visits.crossings(start, end);
        if (found.empty()) {
            const bool backward =
                start != end && !visits.crossings(gbwt::Node::reverse(end),
                                                  gbwt::Node::reverse(start)).empty();
            ++(backward ? counters.strands_backward : counters.strands_not_crossed);
            continue;
        }
        for (const RowVisits::Crossing& crossing : found) {
            std::fill(inside.begin() + crossing.first + 1, inside.begin() + crossing.second, 1);
            if (exact.called != nullptr) {
                puts.push_back(Put{crossing.first, crossing.second,
                                   {allele.walk.begin(), allele.walk.end()},
                                   {allele.changed.begin(), allele.changed.end()}});
            }
        }
        const size_t added = add_allele_rows(found, allele.walk, allele.changed, rows);
        if (written.count(call.record_key) == 0) {
            counters.allele_rows_unwritten += added;
        }
    }

    for (auto& [id, edits] : node_edits) {
        // The changes are made as a record makes them where it spells a strand through a node,
        // so that of two changes that take one base, the same one is made here and there.
        StepSequences bases{graph.get_sequence(graph.get_handle(id))};
        if (!AlleleSplicer::apply_step_edits(std::move(edits), bases)) {
            continue;
        }
        size_t added = 0;
        for (bool reversed : {false, true}) {
            const gbwt::node_type visited = gbwt::Node::encode(id, reversed);
            vector<RowVisits::Crossing> found = visits.crossings(visited, visited);
            std::erase_if(found, [&](const RowVisits::Crossing& at) { return inside[at.first]; });
            const StrandAlleles::StepBases changed{
                0, reversed ? reverse_complement(bases[0]) : bases[0]};
            added += add_allele_rows(found, std::span(&visited, 1), std::span(&changed, 1), rows);
            for (const RowVisits::Crossing& at : exact.called != nullptr ? found
                                                 : vector<RowVisits::Crossing>()) {
                puts.push_back(Put{at.first, at.first, {visited}, {changed}});
            }
        }
        counters.allele_rows_node += added;
        counters.node_changes_unwritten += (size_t)(added == 0);
    }

    std::ranges::sort(rows);
    for (const AlleleRow& row : rows) {
        out << row.second;
    }
    counters.allele_rows += rows.size();
    if (exact.called != nullptr) {
        add_called_paths(puts);
    }
}

void ContigRowWriter::add_called_paths(vector<Put>& puts) {
    // The strand's steps, as `mosaic_to_path.py` rebuilds them: a put's walk replaces the visits
    // between its two bounds, and each step takes its entry of bases. Of two puts that change one
    // visit, the first is kept.
    constexpr uint32_t NONE = std::numeric_limits<uint32_t>::max();
    std::ranges::sort(puts, {}, [](const Put& put) { return make_pair(put.first, put.last); });
    vector<CalledPath::Step> steps;
    vector<size_t> step_fragment;
    vector<uint32_t> step_of_visit(visits.size(), NONE);
    uint32_t at = 0;
    int64_t site_end = -1;
    int64_t node_row = -1;
    auto take = [&](uint32_t to) {
        for (; at < to; ++at) {
            step_of_visit[at] = (uint32_t)steps.size();
            steps.push_back(CalledPath::Step{.node = visits.node_at(at)});
            step_fragment.push_back(visits.fragment_of(at));
        }
    };
    for (const Put& put : puts) {
        if ((int64_t)put.first < site_end || (put.first == put.last && put.first == node_row)) {
            continue;
        }
        take(put.first + 1);
        vector<size_t> of_step{steps.size() - 1};
        if (put.first == put.last) {
            node_row = put.first;
        } else {
            for (size_t k = 1; k + 1 < put.walk.size(); ++k) {
                of_step.push_back(steps.size());
                steps.push_back(CalledPath::Step{.node = put.walk[k]});
                step_fragment.push_back(step_fragment.back());
            }
            at = put.last;
            take(put.last + 1);
            of_step.push_back(steps.size() - 1);
            site_end = put.last;
        }
        for (const StrandAlleles::StepBases& entry : put.changed) {
            CalledPath::Step& step = steps[of_step[entry.step]];
            const size_t plus = entry.entry.find('+');
            const string own = entry.entry.substr(0, plus);
            if (own != "*") {
                step.changed = true;
                step.bases = own;
            }
            if (plus != string::npos) {
                step.after = entry.entry.substr(plus + 1);
            }
        }
    }
    take((uint32_t)visits.size());

    // Where the stretches are cut: at the start bound of a top-level site whose PS differs from
    // the one before it, and around a top-level site with no phase, or, on strand 1, one copy.
    // Each is (visit of the start bound, visit of the end bound, PS or NONE to leave it out, the
    // site's position).
    vector<tuple<uint32_t, uint32_t, size_t, size_t>> cuts;
    const size_t no_phase = std::numeric_limits<size_t>::max();
    for (size_t t : strand_sites) {
        const PhaseCall& call = sites[t];
        if (call.level > 0) {
            continue;
        }
        const bool left_out = exact.unphased->contains(call.record_key)
                              || (strand == 1 && call.ploidy == 1);
        for (bool reversed : {false, true}) {
            const gbwt::node_type start = gbwt::Node::encode(reversed ? call.end_node : call.start_node, reversed);
            const gbwt::node_type end = gbwt::Node::encode(reversed ? call.start_node : call.end_node, reversed);
            for (const RowVisits::Crossing& crossing : visits.crossings(start, end)) {
                cuts.emplace_back(crossing.first, crossing.second,
                                  left_out ? no_phase : call.phase_set, call.position);
            }
        }
    }
    // A bound that the walk of another site replaced is no step of the strand.
    std::erase_if(cuts, [&](const auto& c) {
        return step_of_visit[get<0>(c)] == NONE || step_of_visit[get<1>(c)] == NONE;
    });
    std::ranges::sort(cuts);
    vector<PathCut> at_steps;
    for (const auto& [start, end, phase_set, position] : cuts) {
        at_steps.push_back(PathCut{step_of_visit[start], step_of_visit[end], phase_set, position});
    }
    for (const PathStretch& stretch : cut_into_stretches(step_fragment, at_steps)) {
        CalledPath path{sites.front().contig, strand, stretch.phase_set, stretch.phase_block,
                        vector<CalledPath::Step>(steps.begin() + (ptrdiff_t)stretch.from,
                                                 steps.begin() + (ptrdiff_t)stretch.to + 1)};
        // Bases after the last step lie between it and a step of another stretch.
        path.steps.back().after.clear();
        exact.called->push_back(std::move(path));
    }
}

size_t ContigRowWriter::add_allele_rows(const vector<RowVisits::Crossing>& found,
                                        std::span<const gbwt::node_type> walk,
                                        std::span<const StrandAlleles::StepBases> changed,
                                        vector<AlleleRow>& rows) {
    size_t added = 0;
    // A row puts its walk on every crossing of its fragment, so a fragment gets one row.
    size_t last_fragment = std::numeric_limits<size_t>::max();
    for (const RowVisits::Crossing& crossing : found) {
        const size_t row_fragment = visits.fragment_of(crossing.first);
        if (row_fragment == last_fragment || (changed.empty() && visits.spells(crossing, walk))) {
            continue;
        }
        last_fragment = row_fragment;
        ostringstream row;
        row << "A\t" << sites.front().contig << "\t" << strand << "\t" << row_fragment << "\t"
            << walk.front() << "\t" << walk.back() << "\t";
        for (const gbwt::node_type& visited : walk) {
            row << (gbwt::Node::is_reverse(visited) ? '<' : '>') << gbwt::Node::id(visited);
        }
        row << "\t";
        if (changed.empty()) {
            row << ".";
        } else {
            auto next = changed.begin();
            for (size_t step = 0; step < walk.size(); ++step) {
                row << (step > 0 ? "," : "");
                if (next != changed.end() && next->step == step) {
                    row << (next++)->entry;
                } else {
                    row << "*";
                }
            }
            ++counters.allele_rows_with_bases;
        }
        row << "\n";
        rows.emplace_back(crossing.first, row.str());
        ++added;
    }
    return added;
}

int ContigRowWriter::strand_count() const {
    // Taken over the whole contig rather than from its first site, since a diploid contig can
    // begin with a nested ploidy-1 site.
    return std::ranges::any_of(sites, [](const PhaseCall& call) { return call.ploidy != 1; })
               ? 2
               : 1;
}

void ContigRowWriter::collect_strand_sites() {
    strand_sites.clear();
    for (size_t t = 0; t < sites.size(); ++t) {
        const PhaseCall& call = sites[t];
        // A nested ploidy-1 chain is on one of its parent's strands. The other strand takes the
        // parent's other allele, which bypasses the chain, so the site is not on its walk.
        if (strand_kind(call, strand) == StrandKind::Empty) {
            continue;
        }
        // A switch of haplotype inside a nested chain is real, but it follows the parent's
        // route and a consumer counting recombinations may not want it. Dropping the nested
        // sites merges the runs across them, so the walk follows the parent's haplotype
        // through the child snarl. The header records which was done.
        if (!params.keep_nested && call.level > 0) {
            continue;
        }
        // Dropping a site with no haplotype carries the flanking haplotype through it. That
        // keeps the strand one path, but writes the haplotype's sequence across the site rather
        // than the called allele.
        if (params.connect_unexplained && strand_kind(call, strand) == StrandKind::Unexplained) {
            continue;
        }
        strand_sites.push_back(t);
    }
}

void ContigRowWriter::write_runs() {
    size_t run_start = 0;
    for (size_t t = 0; t < strand_sites.size(); ++t) {
        const size_t hap = strand_haplotype(site(t), strand);
        const StrandKind kind = strand_kind(site(t), strand);
        const bool last = t + 1 == strand_sites.size();
        const bool changes = !last
                             && (strand_haplotype(site(t + 1), strand) != hap
                                 || strand_kind(site(t + 1), strand) != kind);
        if (last || changes) {
            write_span(run_start, t, hap);
            run_start = t + 1;
        }
    }
}

void ContigRowWriter::write_span(size_t from, size_t to, size_t hap) {
    const gbwt::edge_type pos = (hap == LinkageModel::NO_HAPLOTYPE)
                                    ? gbwt::invalid_edge()
                                    : walk.gbwt_position(site(from).start_node, hap);
    if (pos == gbwt::invalid_edge() && hap != LinkageModel::NO_HAPLOTYPE && from != to) {
        write_clipped_span(from, to, hap);
        return;
    }
    if (pos == gbwt::invalid_edge() || from == to) {
        if (pos == gbwt::invalid_edge() && hap != LinkageModel::NO_HAPLOTYPE) {
            ++counters.unwalkable;
        }
        write_row(from, to, hap, pos);
        return;
    }
    // We locate the run's two ends, and search for a fragment boundary only when they are on
    // different GBWT sequences. This misses a haplotype that leaves a fragment and comes back to
    // it within one run, which fragments of one path cannot do in reference order.
    if (const gbwt::edge_type end_pos = walk.gbwt_position(site(to).start_node, hap);
        end_pos == gbwt::invalid_edge() || walk.sequence_at(pos) == walk.sequence_at(end_pos)) {
        // Same fragment at both ends, or no way to tell. One row.
        write_row(from, to, hap, pos);
        return;
    }
    const size_t last = last_site_on_sequence(from, to, hap, walk.sequence_at(pos));
    write_row(from, last, hap, pos);
    write_span(last + 1, to, hap);
}

void ContigRowWriter::write_clipped_span(size_t from, size_t to, size_t hap) {
    // We write the head the haplotype does not reach as small as it really is, rather than
    // giving up on the whole run.
    size_t first_ok = from;
    while (first_ok <= to
           && walk.gbwt_position(site(first_ok).start_node, hap) == gbwt::invalid_edge()) {
        ++first_ok;
    }
    if (first_ok > to) {
        // Clipped across the whole run.
        write_row(from, to, hap, gbwt::invalid_edge());
        ++counters.unwalkable;
        return;
    }
    if (first_ok > from) {
        write_row(from, first_ok - 1, hap, gbwt::invalid_edge());
        ++counters.unwalkable;
        ++counters.head_clipped;
    }
    write_span(first_ok, to, hap);
}

size_t ContigRowWriter::last_site_on_sequence(size_t from, size_t to, size_t hap,
                                              gbwt::size_type sequence) {
    // A site the haplotype does not reach counts as past the boundary, which keeps the search
    // monotone.
    size_t lo = from;
    size_t hi = to;
    while (hi - lo > 1) {
        const size_t mid = std::midpoint(lo, hi);
        const gbwt::edge_type p = walk.gbwt_position(site(mid).start_node, hap);
        if (p != gbwt::invalid_edge() && walk.sequence_at(p) == sequence) {
            lo = mid;
        } else {
            hi = mid;
        }
    }
    return lo;
}

void ContigRowWriter::write_row(size_t a_idx, size_t b_idx, size_t hap,
                                gbwt::edge_type position) {
    const PhaseCall& a = site(a_idx);
    const PhaseCall& b = site(b_idx);
    // A left extension planned by the previous row moves this row's start back, and its
    // position with it.
    int64_t from_node = a.start_node;
    if (pending_from_node >= 0) {
        from_node = pending_from_node;
        position = pending_from_pos;
    }
    pending_from_node = -1;

    const RowEnd end = plan_row_end(b_idx, hap, position);
    const RowWalk row = find_row_walk(hap, from_node, end.to_node);
    carry = row.walkable ? row.end : gbwt::ENDMARKER;
    // A row whose direction was broken cannot join the row before it, so it starts a new
    // fragment. The row after it can join it as usual.
    if (hap == LinkageModel::NO_HAPLOTYPE || !row.walkable || row.direction_broken) {
        ++fragment;
    }
    print_row(a, b, from_node, hap, row, b_idx - a_idx + 1);
    if (end.fill_to >= 0) {
        write_reference_fill(a, b, end);
    }
    if (end.gap_open) {
        ++fragment;
    }
    // No consumer could walk across a row with no position, so it also ends the fragment.
    if (hap == LinkageModel::NO_HAPLOTYPE || !row.walkable) {
        ++fragment;
    }
}

ContigRowWriter::RowEnd ContigRowWriter::plan_row_end(size_t b_idx, size_t hap,
                                                      gbwt::edge_type position) {
    const PhaseCall& b = site(b_idx);
    RowEnd end;
    end.to_node = b.end_node;
    if (b_idx + 1 >= strand_sites.size()) {
        return end;
    }
    const PhaseCall& next = site(b_idx + 1);
    const int64_t next_start = next.start_node;
    const size_t next_hap = strand_haplotype(next, strand);
    // A change of haplotype between a parent snarl Ps..Pe and a child snarl Cs..Ce has two
    // boundaries, both the child's, since the parent's walk is Ps -> ... -> Cs -> [child] -> Ce
    // -> ... -> Pe. Every traversal of the child visits Cs and Ce, so the two haplotypes meet
    // there.
    //
    // Sites arrive in reference order, and a parent is always recorded, so a site deeper than
    // the one before it is inside that one. Node IDs would not tell, since they need not follow
    // the walk, as in an inversion.
    const bool entering = next.level > b.level;
    const bool leaving = next.level < b.level;
    const bool right = position != gbwt::invalid_edge() && extends_right(next, hap, position);
    if (entering) {
        // The walk reaches the parent's end only after the child, so the row ends where the
        // child begins.
        end.to_node = next_start;
        ++counters.nested_enter;
    } else if (leaving) {
        // The next row starts at the child's end, so the parent's haplotype, whose called
        // allele governs the stretch from there to the parent's end, covers it.
        end.to_node = b.end_node;
        pending_from_node = b.end_node;
        pending_from_pos = next_hap == LinkageModel::NO_HAPLOTYPE
                               ? gbwt::invalid_edge()
                               : walk.gbwt_position(b.end_node, next_hap);
        ++counters.nested_leave;
    } else if (right) {
        // Nothing shows which of the two haplotypes covers the stretch between the runs, so
        // extending this one is a convention, which the header states.
        end.to_node = next_start;
        ++counters.extended;
    } else if (!extend_left(b, next_start, hap, next_hap)) {
        if (params.patch_gaps && reference_hap != LinkageModel::NO_HAPLOTYPE) {
            plan_reference_fill(b, next, end);
        }
        if (end.fill_to < 0) {
            ++counters.gap_left;
            end.gap_open = true;
        }
    }
    return end;
}

bool ContigRowWriter::extends_right(const PhaseCall& next, size_t hap,
                                    gbwt::edge_type position) {
    const gbwt::edge_type np = walk.gbwt_position(next.start_node, hap);
    // The next row's haplotype must pass the junction in the same direction as this one, not
    // only through the same node.
    const size_t next_hap = strand_haplotype(next, strand);
    const gbwt::edge_type entry = next_hap == LinkageModel::NO_HAPLOTYPE
                                      ? gbwt::invalid_edge()
                                      : walk.gbwt_position(next.start_node, next_hap);
    return np != gbwt::invalid_edge()
           && walk.sequence_at(np) == walk.sequence_at(position)
           && (entry == gbwt::invalid_edge() || entry.first == np.first);
}

bool ContigRowWriter::extend_left(const PhaseCall& b, int64_t next_start, size_t hap,
                                  size_t next_hap) {
    if (next_hap == LinkageModel::NO_HAPLOTYPE) {
        return false;
    }
    const gbwt::edge_type here = walk.gbwt_position(b.end_node, next_hap);
    const gbwt::edge_type there = walk.gbwt_position(next_start, next_hap);
    const gbwt::edge_type mine = walk.gbwt_position(b.end_node, hap);
    if (here != gbwt::invalid_edge() && there != gbwt::invalid_edge()
        && walk.sequence_at(here) == walk.sequence_at(there)
        && (mine == gbwt::invalid_edge() || mine.first == here.first)) {
        pending_from_node = b.end_node;
        pending_from_pos = here;
        ++counters.extended_left;
        return true;
    }
    return false;
}

void ContigRowWriter::plan_reference_fill(const PhaseCall& b, const PhaseCall& next,
                                          RowEnd& end) {
    const gbwt::edge_type left = walk.gbwt_position(b.end_node, reference_hap);
    const gbwt::edge_type right = walk.gbwt_position(next.start_node, reference_hap);
    if (left != gbwt::invalid_edge() && right != gbwt::invalid_edge()
        && walk.sequence_at(left) == walk.sequence_at(right)) {
        end.fill_to = next.start_node;
        end.fill_from_position = b.position;
        end.fill_to_position = next.position;
        ++counters.patched;
    }
}

ContigRowWriter::RowWalk ContigRowWriter::find_row_walk(size_t hap, int64_t from_node,
                                                        int64_t to_node) {
    RowWalk row;
    row.end = gbwt::Node::encode(to_node, false);
    // The carried direction constrains the row only where the previous row ended at its start,
    // so not on a strand's first row, nor where an extension moved the start.
    const bool carry_applies = carry != gbwt::ENDMARKER
                               && (int64_t)gbwt::Node::id(carry) == from_node;
    const bool can_use_reference = params.patch_gaps
                                   && reference_hap != LinkageModel::NO_HAPLOTYPE;
    if (hap == LinkageModel::NO_HAPLOTYPE) {
        return row;
    }
    // A row whose own haplotype does not cross it becomes a reference substitution, marked `ref`
    // like a fill but keeping its site count, since it covers called sites.
    row.walkable = start_and_walk(hap, from_node, to_node, false, row);
    if (!row.walkable && can_use_reference
        && start_and_walk(reference_hap, from_node, to_node, false, row)) {
        row.as_ref = true;
        row.walkable = true;
        ++counters.row_to_ref;
    }
    // A row about to have no position has no contiguity left to break, so a walk against the
    // carried direction is better than none.
    if (!row.walkable && start_and_walk(hap, from_node, to_node, true, row)) {
        row.walkable = true;
        check_direction(row, carry_applies);
    }
    // A panel haplotype can be clipped across a site, which the linkage model allows, so the
    // reference gets the same last resort.
    if (!row.walkable && can_use_reference
        && start_and_walk(reference_hap, from_node, to_node, true, row)) {
        row.as_ref = true;
        row.walkable = true;
        ++counters.row_to_ref;
        check_direction(row, carry_applies);
    }
    if (!row.walkable) {
        ++counters.rows_unwalked;
        row.position = gbwt::invalid_edge();
        row.end = gbwt::Node::encode(to_node, false);
    }
    return row;
}

bool ContigRowWriter::start_and_walk(size_t h, int64_t from_node, int64_t to_node,
                                     bool ignore_carry, RowWalk& row) {
    if (!ignore_carry && carry != gbwt::ENDMARKER
        && (int64_t)gbwt::Node::id(carry) == from_node) {
        // The carried direction decides. If the haplotype cannot be followed from it, the row
        // does not continue the walk, rather than taking the other orientation and breaking
        // contiguity.
        const gbwt::edge_type at = walk.position_at(carry, h);
        if (at == gbwt::invalid_edge() || !walk.follow(at, to_node, &row.end)) {
            return false;
        }
        row.position = at;
        return true;
    }
    for (int o = 0; o < 2; ++o) {
        const gbwt::edge_type at = walk.position_at(gbwt::Node::encode(from_node, o == 1), h);
        if (at != gbwt::invalid_edge() && walk.follow(at, to_node, &row.end)) {
            row.position = at;
            return true;
        }
    }
    return false;
}

void ContigRowWriter::check_direction(RowWalk& row, bool carry_applies) {
    row.direction_broken = carry_applies && row.position.first != carry;
    if (row.direction_broken) {
        ++counters.direction_broken;
    }
}

void ContigRowWriter::print_row(const PhaseCall& a, const PhaseCall& b, int64_t from_node,
                                size_t hap, const RowWalk& row, size_t site_count) {
    // Nodes are oriented, `id * 2 + is_reverse`, since two rows can share a node and pass it in
    // opposite directions. A row with no position takes the reference orientation.
    const gbwt::node_type row_start = row.position != gbwt::invalid_edge()
                                          ? row.position.first
                                          : gbwt::Node::encode(from_node, false);
    out << "H\t" << a.contig << "\t" << strand << "\t" << fragment << "\t"
        << a.position << "\t" << b.position << "\t"
        << row_start << "\t" << row.end << "\t";
    if (row.as_ref) {
        out << "ref\t" << haplotype_name(reference_hap);
    } else if (hap == LinkageModel::NO_HAPLOTYPE) {
        out << "*\t*";
        ++unexplained;
    } else {
        out << hap << "\t" << haplotype_name(hap);
    }
    out << "\t" << site_count << "\t";
    if (row.position == gbwt::invalid_edge()) {
        // "." rather than 0, which would be a valid offset.
        out << ".";
    } else {
        out << row.position.second;
    }
    out << "\n";
    ++total_rows;
    note_row(row.position, row.end);
}

void ContigRowWriter::write_reference_fill(const PhaseCall& a, const PhaseCall& b,
                                           const RowEnd& end) {
    // The fill is a walk too, starting where the row ended, so the carried direction runs
    // through it.
    gbwt::node_type fill_end = gbwt::Node::encode(end.fill_to, false);
    const gbwt::node_type start = carry != gbwt::ENDMARKER
                                      ? carry
                                      : gbwt::Node::encode(b.end_node, false);
    const gbwt::edge_type fill_pos = walk.position_at(start, reference_hap);
    if (fill_pos != gbwt::invalid_edge() && walk.follow(fill_pos, end.fill_to, &fill_end)) {
        // The fill covers no called site, so its site count is ".".
        out << "H\t" << a.contig << "\t" << strand << "\t" << fragment << "\t"
            << end.fill_from_position << "\t" << end.fill_to_position << "\t"
            << fill_pos.first << "\t" << fill_end << "\t"
            << "ref\t" << haplotype_name(reference_hap)
            << "\t.\t" << fill_pos.second << "\n";
        ++total_rows;
        note_row(fill_pos, fill_end);
        carry = fill_end;
    } else {
        ++counters.gap_left;
        --counters.patched;
        carry = gbwt::ENDMARKER;
        ++fragment;
    }
}

}
