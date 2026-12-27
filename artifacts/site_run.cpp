#include "site_run.hpp"

#include <algorithm>
#include <utility>

#include "materialized_site.hpp"
#include "site_values.hpp"

/** \file
 * Implements the helpers of a run of neighbouring staged sites.
 */

namespace vg::multipass {

optional<string> bases_between(const string& sequence, size_t before, size_t after) {
    if (sequence.size() < before + after) {
        return std::nullopt;
    }
    return sequence.substr(before, sequence.size() - before - after);
}

optional<string> walk_interior(const HandleGraph& graph, const Traversal& walk) {
    string spelled;
    for (const handle_t& node : walk) {
        spelled += graph.get_sequence(node);
    }
    return bases_between(spelled, graph.get_length(walk.front()), graph.get_length(walk.back()));
}

optional<Traversal> join_walks(const vector<StagedSite*>& sites, const SiteRun& run,
                               const function<optional<int>(const StagedSite&)>& pick) {
    optional<Traversal> walk(std::in_place);
    for (size_t m = 0; m < run.members.size(); ++m) {
        const StagedSite& member = *sites[run.members[m]];
        const optional<int> allele = pick(member);
        if (!allele || *allele < 0 || (size_t)*allele >= member.alleles.walks.size()) {
            walk.reset();
            return walk;
        }
        const Traversal& part = member.alleles.walks[*allele];
        if (m > 0) {
            walk->insert(walk->end(), run.junctions[m - 1].begin() + 1, run.junctions[m - 1].end());
        }
        walk->insert(walk->end(), part.begin() + (m > 0 ? 1 : 0), part.end());
    }
    return walk;
}

void place_on_walk(const HandleGraph& graph, const optional<Traversal>& walk,
                   const StringAlignerParams& aligner, AlleleProposal& allele) {
    if (!walk) {
        return;
    }
    if (walk_interior(graph, *walk) == allele.allele) {
        allele.walk = walk;
        return;
    }
    CandidateAlleles placed;
    if (add_walk_allele(graph, placed, *walk, allele.allele, aligner)) {
        allele.walk = std::move(placed.walks.back());
        allele.edits = std::move(placed.edits.back());
    }
}

bool same_phase(const PhaseTable& phases, const StagedSite& a, const StagedSite& b) {
    const LinkageCollector::PhaseCall* first = phases.rendered(a.record_key);
    const LinkageCollector::PhaseCall* second = phases.rendered(b.record_key);
    return first->contig == second->contig && first->phase_set == second->phase_set
           && first->ploidy == second->ploidy && first->nested_strand == second->nested_strand;
}

bool placed_alike(const vector<StagedSite*>& sites, const SiteRun& run) {
    const StagedSite& first = *sites[run.members.front()];
    return std::ranges::all_of(run.members, [&](size_t i) {
        const StagedSite& member = *sites[i];
        return member.reference.path_name == first.reference.path_name
               && member.reference.offset == first.reference.offset
               && member.reference.no_reference == first.reference.no_reference
               && member.placement.level == first.placement.level
               && member.placement.parent_record_key == first.placement.parent_record_key
               && member.ploidy == first.ploidy
               && (member.alleles.ref_allele >= 0 || member.reference.no_reference);
    });
}

bool edits_between(const HandleGraph& graph, const PhaseTable& phases,
                   const unordered_map<nid_t, vector<const StagedSite*>>& edits_on,
                   const SiteRun& run, vector<size_t>& found, size_t* unphased) {
    bool changed = false;
    for (const vector<handle_t>& junction : run.junctions) {
        for (const handle_t& node : junction) {
            const auto on_node = edits_on.find(graph.get_id(node));
            if (on_node == edits_on.end()) {
                continue;
            }
            for (const StagedSite* edit : on_node->second) {
                vector<int> carried = edit->genotype;
                if (const LinkageCollector::PhaseCall* phase = phases.rendered(edit->record_key)) {
                    carried = {phase->trav_first};
                    if (phase->ploidy != 1) {
                        carried.push_back(phase->trav_second);
                    }
                }
                const bool called = std::ranges::any_of(carried, [&](int allele) {
                    return allele != edit->alleles.ref_allele;
                });
                changed = changed || called;
                if (std::ranges::find(found, edit->record_key) == found.end()) {
                    found.push_back(edit->record_key);
                    if (unphased != nullptr && called
                        && phases.rendered(edit->record_key) == nullptr) {
                        ++*unphased;
                    }
                }
            }
        }
    }
    return changed;
}

void spell_called(const ProposalParts& parts, const AlleleSplicer& splicer,
                  const vector<StagedSite*>& sites, const SiteRun& run, string (&called)[2],
                  bool (&crosses)[2]) {
    const HandleGraph& graph = *parts.graph;
    const size_t count = run.members.size();
    for (size_t m = 0; m < count; ++m) {
        const StagedSite& site = *sites[run.members[m]];
        const size_t before = graph.get_length(parts.sites->get_site_start(site.net));
        const size_t after = graph.get_length(parts.sites->get_site_end(site.net));
        string junction;
        if (m > 0) {
            for (const handle_t& node : run.junctions[m - 1]) {
                junction += graph.get_sequence(node);
            }
        }
        for (int strand = 0; strand < 2; ++strand) {
            optional<string> interior;
            if (const optional<string> spelled = splicer.strand_sequence(site, strand)) {
                interior = bases_between(*spelled, before, after);
            }
            if (!interior) {
                crosses[strand] = false;
            }
            if (crosses[strand]) {
                called[strand] += junction + *interior;
            }
        }
    }
}

}
