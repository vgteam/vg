#include <algorithm>

#include "allele_splicer.hpp"

namespace vg::multipass {

AlleleSplicer::AlleleSplicer(const HandleGraph& graph, const EditSnarlDecompositionOverlay& sites,
                             const PhaseTable& phase_table) :
    graph(graph), sites(sites), phase_table(phase_table) {
    // Nothing to do
}

void AlleleSplicer::index(StagedSiteTable& staged_sites, bool phasing) {
    children.clear();
    if (!phasing || !phase_table.has_rendered()) {
        return;
    }
    auto file = [&](const StagedSite& site) {
        if (site.placement.parent_record_key != 0 && !site.dropped) {
            children[site.placement.parent_record_key].push_back(&site);
        }
    };
    for (size_t q = 0; q < staged_sites.queue_count(); ++q) {
        for (const StagedSite& site : staged_sites.queue(q)) {
            file(site);
        }
    }
    for (const StagedSite& site : staged_sites.unrendered()) {
        file(site);
    }
}

void AlleleSplicer::index_before_hand_off(StagedSiteTable& staged_sites) {
    children.clear();
    if (!phase_table.has_rendered()) {
        return;
    }
    staged_sites.for_each([&](StagedSite& site) {
        if (site.placement.parent_record_key != 0 && !site.dropped) {
            children[site.placement.parent_record_key].push_back(&site);
        }
    });
}

void AlleleSplicer::clear() {
    children.clear();
}

bool AlleleSplicer::has_children(size_t record_key) const {
    return children.count(record_key) != 0;
}

void AlleleSplicer::for_each_under(size_t record_key,
                                   const function<void(const StagedSite&)>& visit) const {
    const auto kids = children.find(record_key);
    if (kids == children.end()) {
        return;
    }
    for (const StagedSite* child : kids->second) {
        visit(*child);
        for_each_under(child->record_key, visit);
    }
}

bool AlleleSplicer::splice(const StagedSite& site, SplicedAlleles& out) const {
    if (children.empty() || !children.count(site.record_key)) {
        return false;
    }
    const LinkageCollector::PhaseCall* phase = phase_table.rendered(site.record_key);
    if (phase == nullptr) {
        return false;
    }
    bool changed = false;
    const int strands = phase->ploidy == 1 ? 1 : 2;
    int first_trav = -1;
    for (int strand = 0; strand < strands; ++strand) {
        const int trav = strand == 0 ? phase->trav_first : phase->trav_second;
        if (trav < 0 || trav >= (int)site.alleles.walks.size() || trav == site.alleles.ref_allele
            || trav == first_trav) {
            // Leave the reference allele as it is. Where both strands carry the same allele,
            // splice it from strand 0 alone.
            continue;
        }
        first_trav = trav;
        Traversal walk;
        StepSequences steps;
        if (!spliced_allele(site, trav, strand, strands == 1, false, walk, steps)) {
            continue;
        }
        if (!changed) {
            out.travs = site.alleles.walks;
            out.sequences.assign(site.alleles.walks.size(), StepSequences());
            for (size_t t = 0; t < site.alleles.walks.size(); ++t) {
                out.sequences[t] = site.alleles.step_sequences(graph, t);
            }
            changed = true;
        }
        out.travs[trav] = std::move(walk);
        out.sequences[trav] = std::move(steps);
    }
    return changed;
}

optional<int> AlleleSplicer::strand_traversal(const StagedSite& site, int strand) const {
    const LinkageCollector::PhaseCall* phase = phase_table.rendered(site.record_key);
    if (phase == nullptr || strand < 0 || strand > 1) {
        return std::nullopt;
    }
    int trav;
    if (phase->ploidy == 1) {
        // The one strand is strand 0, or the strand of the parent that carries the chain.
        if (strand != (phase->nested_strand >= 0 ? phase->nested_strand : 0)) {
            return std::nullopt;
        }
        trav = phase->trav_first;
    } else {
        trav = strand == 0 ? phase->trav_first : phase->trav_second;
    }
    if (trav < 0 || trav >= (int)site.alleles.walks.size()) {
        return std::nullopt;
    }
    return trav;
}

string AlleleSplicer::resolved_sequence(const StagedSite& site, int trav, int strand,
                                        bool haploid, bool reference) const {
    Traversal walk;
    StepSequences steps;
    if (!spliced_allele(site, trav, strand, haploid, reference, walk, steps)) {
        // No site under it changes the allele.
        return site.alleles.sequence(graph, trav);
    }
    string sequence;
    for (const string& step : steps) {
        sequence += step;
    }
    return sequence;
}

optional<string> AlleleSplicer::strand_sequence(const StagedSite& site, int strand) const {
    const optional<int> trav = strand_traversal(site, strand);
    if (!trav) {
        return std::nullopt;
    }
    return resolved_sequence(site, *trav, strand,
                             phase_table.rendered(site.record_key)->ploidy == 1, false);
}

bool AlleleSplicer::strand_walk(const StagedSite& site, int strand, Traversal& walk,
                                StepSequences& steps) const {
    const optional<int> trav = strand_traversal(site, strand);
    if (!trav) {
        return false;
    }
    if (!spliced_allele(site, *trav, strand, phase_table.rendered(site.record_key)->ploidy == 1,
                        false, walk, steps)) {
        // No site under it changes the allele.
        walk = site.alleles.walks[*trav];
        steps = site.alleles.step_sequences(graph, *trav);
    }
    return true;
}

optional<string> AlleleSplicer::sequence_along(const Traversal& along,
                                               const vector<const StagedSite*>& on_walk,
                                               int strand, bool haploid, Traversal* walk_out,
                                               vector<size_t>* step_lengths) const {
    Traversal walk;
    StepSequences steps;
    size_t skipped = 0;
    const bool changed = spliced_walk(along, nullptr, 0, on_walk, strand, haploid, false, walk,
                                      steps, &skipped);
    if (skipped > 0) {
        return std::nullopt;
    }
    if (!changed) {
        // The strand carries what `along` spells at every site.
        walk = along;
        steps.clear();
        for (const handle_t& step : along) {
            steps.push_back(graph.get_sequence(step));
        }
    }
    string sequence;
    for (const string& step : steps) {
        sequence += step;
    }
    if (step_lengths != nullptr) {
        step_lengths->clear();
        for (const string& step : steps) {
            step_lengths->push_back(step.size());
        }
    }
    if (walk_out != nullptr) {
        *walk_out = std::move(walk);
    }
    return sequence;
}

string AlleleSplicer::node_sequence(handle_t node, const vector<const StagedSite*>& on_node,
                                   int strand) const {
    const handle_t forward = graph.forward(node);
    const size_t length = graph.get_length(forward);
    // Each site's changes on the node, read forwards: those its allele on the strand makes
    // along its own walk.
    vector<StepEdit> made;
    for (const StagedSite* site : on_node) {
        if (site->alleles.walks.empty()) {
            continue;
        }
        const Traversal& own = site->alleles.walks.front();
        unordered_map<nid_t, int> first_visit;
        for (int i = (int)own.size() - 1; i >= 0; --i) {
            first_visit[graph.get_id(own[i])] = i;
        }
        Replacement rep;
        if (!chosen_replacement(*site, strand, false, false, own, first_visit, rep)) {
            continue;
        }
        for (StepEdit& change : step_edits_of({rep}, own, nullptr)) {
            const handle_t step = own[change.step];
            if (graph.get_id(step) != graph.get_id(forward)) {
                continue;
            }
            if (graph.get_is_reverse(step)) {
                if (change.at + change.removed > length) {
                    continue;
                }
                change.at = length - change.at - change.removed;
                change.added = reverse_complement(change.added);
            }
            change.step = 0;
            made.push_back(std::move(change));
        }
    }
    StepSequences bases{graph.get_sequence(forward)};
    apply_step_edits(std::move(made), bases);
    return graph.get_is_reverse(node) ? reverse_complement(bases[0]) : bases[0];
}

optional<string> AlleleSplicer::reference_sequence(const StagedSite& site) const {
    const int trav = site.alleles.ref_allele;
    if (trav < 0 || trav >= (int)site.alleles.walks.size()) {
        return std::nullopt;
    }
    return resolved_sequence(site, trav, 0, false, true);
}

/// Return the changes `changes` to the steps of `walk`, as changes to the steps of `walk` read
/// from its end to its start.
static vector<AlleleEdit> turned_changes(const HandleGraph& graph, const Traversal& walk,
                                         const vector<AlleleEdit>& changes) {
    vector<AlleleEdit> turned;
    turned.reserve(changes.size());
    for (const AlleleEdit& change : changes) {
        if (change.step >= walk.size()) {
            continue;
        }
        const size_t length = graph.get_length(walk[change.step]);
        if (change.at + change.removed > length) {
            continue;
        }
        turned.push_back(AlleleEdit{walk.size() - 1 - change.step,
                                    length - change.at - change.removed, change.removed,
                                    reverse_complement(change.added)});
    }
    return turned;
}

bool AlleleSplicer::chosen_replacement(const StagedSite& child, int strand, bool haploid,
                                       bool reference, const Traversal& parent_walk,
                                       const unordered_map<nid_t, int>& first_visit,
                                       Replacement& rep) const {
    int child_trav;
    bool child_haploid = false;
    if (reference) {
        child_trav = child.alleles.ref_allele;
    } else {
        const LinkageCollector::PhaseCall* phase = phase_table.rendered(child.record_key);
        if (phase == nullptr) {
            return false;
        }
        child_haploid = phase->ploidy == 1;
        if (child_haploid) {
            // The child has one copy, on the parent's strand that carries it.
            if (!haploid && phase->nested_strand != strand) {
                return false;
            }
            child_trav = phase->trav_first;
        } else {
            child_trav = strand == 0 ? phase->trav_first : phase->trav_second;
        }
    }
    if (child_trav < 0 || child_trav >= (int)child.alleles.walks.size()) {
        return false;
    }
    rep.inside_node = sites.is_edit(child.net);
    rep.key = child.record_key;
    if (!spliced_allele(child, child_trav, strand, child_haploid, reference, rep.walk,
                        rep.steps)) {
        rep.walk = child.alleles.walks[child_trav];
        if (!child.alleles.spelled_by_walk(child_trav)) {
            rep.steps = child.alleles.step_sequences(graph, child_trav);
            rep.changes = child.alleles.edits[child_trav];
        } else {
            rep.steps.clear();
            for (const handle_t& h : rep.walk) {
                rep.steps.push_back(graph.get_sequence(h));
            }
        }
    }
    if (rep.walk.empty()) {
        return false;
    }
    // Find where the parent's walk crosses the child, and which way.
    auto at_start = first_visit.find(graph.get_id(rep.walk.front()));
    auto at_end = first_visit.find(graph.get_id(rep.walk.back()));
    if (at_start == first_visit.end() || at_end == first_visit.end()) {
        return false;
    }
    bool turned = false;
    if (rep.inside_node) {
        // The edit is placed on the spliced walk later. Here find only which way the parent
        // reads it.
        rep.begin = at_start->second;
        rep.end = rep.begin + 1;
        turned = graph.get_is_reverse(parent_walk[rep.begin])
                 != graph.get_is_reverse(rep.walk.front());
    } else if (at_start->second <= at_end->second
               && parent_walk[at_start->second] == rep.walk.front()) {
        rep.begin = at_start->second;
        rep.end = at_end->second + 1;
    } else if (at_end->second <= at_start->second
               && parent_walk[at_end->second] == graph.flip(rep.walk.back())) {
        rep.begin = at_end->second;
        rep.end = at_start->second + 1;
        turned = true;
    } else {
        return false;
    }
    if (turned) {
        // Read the child's allele the way the parent's walk reads it.
        rep.changes = turned_changes(graph, rep.walk, rep.changes);
        std::ranges::reverse(rep.walk);
        std::ranges::reverse(rep.steps);
        for (size_t i = 0; i < rep.walk.size(); ++i) {
            rep.walk[i] = graph.flip(rep.walk[i]);
            rep.steps[i] = reverse_complement(rep.steps[i]);
        }
    }
    return true;
}

/// Count a site whose allele is left out of a spliced walk, where the caller counts them.
static void count_skipped(size_t* skipped) {
    if (skipped != nullptr) {
        ++*skipped;
    }
}

bool AlleleSplicer::splice_routes(const Traversal& parent_walk, const StepSequences* own,
                                  const vector<Replacement>& routes, Traversal& walk,
                                  StepSequences& steps, size_t* skipped) const {
    // The bases the parent's allele has at visit `at` of its walk.
    auto parent_step = [&](int at) {
        return own != nullptr ? own->at(at) : graph.get_sequence(parent_walk[at]);
    };
    bool changed = false;
    size_t r = 0;
    // The visits the last spliced route covers, or none.
    int last_begin = -1;
    int last_end = -1;
    for (int i = 0; i < (int)parent_walk.size();) {
        if (r == routes.size() || routes[r].begin > i) {
            walk.push_back(parent_walk[i]);
            steps.push_back(parent_step(i));
            ++i;
            continue;
        }
        const Replacement& rep = routes[r];
        ++r;
        // The number of visits at the start of the route that are spelled already.
        int spelled = 0;
        if (rep.begin < i) {
            // Two sites that follow each other in a chain share a bound node, so the route of
            // the second begins on the last visit of the route of the first. That visit is
            // spelled once, with the bases of whichever of the two routes changes them.
            const bool follows = rep.begin == last_end - 1 && rep.begin > last_begin
                                 && rep.end > last_end && rep.walk.front() == walk.back();
            if (!follows) {
                // Skip a route that overlaps one already spliced.
                count_skipped(skipped);
                continue;
            }
            const string shared = parent_step(rep.begin);
            if (rep.steps.front() != shared) {
                if (steps.back() != shared && steps.back() != rep.steps.front()) {
                    // The two routes change the bases of the visit in different ways.
                    count_skipped(skipped);
                    continue;
                }
                steps.back() = rep.steps.front();
            }
            spelled = 1;
        }
        // Replace the parent's route through the child with the child's allele.
        bool same = rep.end - rep.begin == (int)rep.walk.size();
        for (int k = 0; same && k < (int)rep.walk.size(); ++k) {
            same = parent_walk[rep.begin + k] == rep.walk[k]
                   && rep.steps[k] == parent_step(rep.begin + k);
        }
        changed = changed || !same;
        walk.insert(walk.end(), rep.walk.begin() + spelled, rep.walk.end());
        steps.insert(steps.end(), rep.steps.begin() + spelled, rep.steps.end());
        last_begin = rep.begin;
        last_end = rep.end;
        i = rep.end;
    }
    return changed;
}

/// Find where `child_walk` lies on `walk`, starting at the first visit to its first node.
///
/// @return The index in `walk` where it starts, or `walk.size()` if it does not lie there.
static size_t find_on_walk(const HandleGraph& graph, const Traversal& walk,
                           const Traversal& child_walk) {
    const nid_t first = graph.get_id(child_walk.front());
    size_t i = 0;
    while (i < walk.size() && graph.get_id(walk[i]) != first) {
        ++i;
    }
    if (i + child_walk.size() <= walk.size()
        && std::equal(child_walk.begin(), child_walk.end(), walk.begin() + i)) {
        return i;
    }
    return walk.size();
}

vector<AlleleSplicer::StepEdit> AlleleSplicer::step_edits_of(const vector<Replacement>& edits,
                                                             const Traversal& walk,
                                                             size_t* skipped) const {
    vector<StepEdit> step_edits;
    for (const Replacement& edit : edits) {
        // Find the child's walk on the spliced walk, read either way.
        Traversal turned_walk;
        StepSequences turned_steps;
        for (size_t k = edit.walk.size(); k-- > 0;) {
            turned_walk.push_back(graph.flip(edit.walk[k]));
            turned_steps.push_back(reverse_complement(edit.steps[k]));
        }
        const StepSequences* child_steps = &edit.steps;
        bool turned = false;
        size_t i = find_on_walk(graph, walk, edit.walk);
        if (i == walk.size()) {
            child_steps = &turned_steps;
            turned = true;
            i = find_on_walk(graph, walk, turned_walk);
        }
        if (i == walk.size()) {
            count_skipped(skipped);
            continue;
        }
        if (!edit.changes.empty()) {
            // The allele's own changes, at their own offsets. Finding them again from the step
            // sequences can move a change along a repeat, onto the bases another change removes.
            for (AlleleEdit& change : turned ? turned_changes(graph, edit.walk, edit.changes)
                                             : vector<AlleleEdit>(edit.changes)) {
                step_edits.push_back(StepEdit{i + change.step, change.at, change.removed,
                                              std::move(change.added), edit.key});
            }
            continue;
        }
        for (size_t k = 0; k < edit.walk.size(); ++k) {
            const string node_seq = graph.get_sequence(walk[i + k]);
            const string& child_seq = (*child_steps)[k];
            if (child_seq == node_seq) {
                continue;
            }
            // The child's change on this node is what is left without the longest shared prefix
            // and suffix.
            size_t prefix = 0;
            while (prefix < child_seq.size() && prefix < node_seq.size()
                   && child_seq[prefix] == node_seq[prefix]) {
                ++prefix;
            }
            size_t suffix = 0;
            while (suffix < child_seq.size() - prefix && suffix < node_seq.size() - prefix
                   && child_seq[child_seq.size() - 1 - suffix]
                          == node_seq[node_seq.size() - 1 - suffix]) {
                ++suffix;
            }
            step_edits.push_back(StepEdit{i + k, prefix, node_seq.size() - prefix - suffix,
                                          child_seq.substr(prefix,
                                                           child_seq.size() - prefix - suffix),
                                          edit.key});
        }
    }
    return step_edits;
}

bool AlleleSplicer::apply_step_edits(vector<StepEdit> step_edits, StepSequences& steps) {
    std::sort(step_edits.begin(), step_edits.end(),
              [](const StepEdit& a, const StepEdit& b) {
                  // Right to left. At one offset, put a replacement before an insertion in front
                  // of it.
                  return std::tie(a.step, b.at, b.removed, a.key)
                         < std::tie(b.step, a.at, a.removed, b.key);
              });
    bool changed = false;
    // The last edit made, which is the one to the right of the next. An edit that was skipped
    // took no base, so it is in no other edit's way.
    const StepEdit* made = nullptr;
    for (const StepEdit& edit : step_edits) {
        if (made != nullptr && made->step == edit.step && edit.at + edit.removed > made->at
            && !(edit.removed == 0 && made->removed == 0 && edit.at == made->at)) {
            continue;
        }
        string& spelled = steps[edit.step];
        if (edit.at + edit.removed > spelled.size()) {
            continue;
        }
        if (spelled.compare(edit.at, edit.removed, edit.added) != 0) {
            spelled.replace(edit.at, edit.removed, edit.added);
            changed = true;
        }
        made = &edit;
    }
    return changed;
}

bool AlleleSplicer::spliced_allele(const StagedSite& site, int trav, int strand, bool haploid,
                                   bool reference, Traversal& walk,
                                   StepSequences& steps) const {
    auto kids = children.find(site.record_key);
    if (kids == children.end()) {
        return false;
    }
    return spliced_walk(site.alleles.walks[trav], &site.alleles, trav, kids->second, strand,
                        haploid, reference, walk, steps, nullptr);
}

bool AlleleSplicer::spliced_walk(const Traversal& parent_walk, const CandidateAlleles* alleles,
                                 int trav, const vector<const StagedSite*>& kids, int strand,
                                 bool haploid, bool reference, Traversal& walk,
                                 StepSequences& steps, size_t* skipped) const {
    // Index where each node is first visited, which is where a child is entered.
    unordered_map<nid_t, int> first_visit;
    for (int i = (int)parent_walk.size() - 1; i >= 0; --i) {
        first_visit[graph.get_id(parent_walk[i])] = i;
    }
    // Split the replacements into routes and edits inside nodes. Sort each, so that the result
    // does not depend on the order the children were staged in.
    vector<Replacement> routes;
    vector<Replacement> edits;
    for (const StagedSite* child : kids) {
        Replacement rep;
        if (chosen_replacement(*child, strand, haploid, reference, parent_walk, first_visit,
                               rep)) {
            (rep.inside_node ? edits : routes).push_back(std::move(rep));
        } else {
            count_skipped(skipped);
        }
    }
    if (routes.empty() && edits.empty()) {
        return false;
    }
    std::sort(routes.begin(), routes.end(), [](const Replacement& a, const Replacement& b) {
        return std::tie(a.begin, a.end, a.key) < std::tie(b.begin, b.end, b.key);
    });
    std::sort(edits.begin(), edits.end(),
              [](const Replacement& a, const Replacement& b) { return a.key < b.key; });

    walk.clear();
    steps.clear();
    // Splice the routes in walk order, then make the edits of the children inside nodes on the
    // spliced walk.
    const StepSequences own =
        alleles != nullptr ? alleles->step_sequences(graph, trav) : StepSequences();
    const bool routes_changed =
        splice_routes(parent_walk, own.empty() ? nullptr : &own, routes, walk, steps, skipped);
    const bool edits_changed = apply_step_edits(step_edits_of(edits, walk, skipped), steps);
    if (!routes_changed && !edits_changed) {
        walk.clear();
        steps.clear();
        return false;
    }
    return true;
}

}
