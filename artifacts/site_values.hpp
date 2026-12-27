#ifndef VG_SITE_VALUES_HPP_INCLUDED
#define VG_SITE_VALUES_HPP_INCLUDED

/** \file
 * The types the read-likelihood caller copies a site's place in the decomposition into.
 *
 * The caller holds each site as its net handle in an `EditSnarlDecompositionOverlay`. It still
 * copies what a site's records need to know about the sites nested in it out of the overlay
 * (`SiteChildren`). An allele of a site is a `Traversal`, a walk of handles from the start bound of
 * the site to its end bound.
 *
 * Namespace vg holds how edit sites and sequence alleles are made. Namespace vg::multipass holds
 * the caller's own types, and the functions that read them from a decomposition.
 */

#include <functional>
#include <optional>
#include <utility>
#include <vector>

#include "decomposition_sites.hpp"
#include "edit_snarl_decomposition_overlay.hpp"
#include "../src/handle.hpp"
#include "materialized_site.hpp"
#include "string_aligner.hpp"
#include "../src/snarls.hpp"
#include "../src/traversal_finder.hpp"
#include <vg/vg.pb.h>

namespace vg {
using namespace std;

/**
 * A site inside nodes, whose alternate alleles change the bases of the nodes, before it is added to
 * the overlay of sites.
 *
 * All its alleles take the same walk. The site runs from its first base, inside the first node of
 * the walk, to the end of the walk's last node. A substitution lies inside one node. The walk of an
 * indel runs from the node of its anchor base to the node of the first base after its repeat
 * tract. That way the site holds every placement of the indel, and a base on each side.
 */
struct EditSite {
    /// The alleles, REF first. REF has no step sequences, because its walk spells it.
    CandidateAlleles alleles;
    /// The bases of the first node of the walk before the site's first base, read the way the
    /// walk reads the node.
    size_t start_offset = 0;
};

/**
 * Make the edit site along `steps` whose ALTs `alts` each replace the `length` bases from `at` on.
 *
 * `at` counts bases along the steps as they read their nodes. Each ALT goes in the step holding
 * the base at `at`, or, for an insertion, the base before it. The replaced bases are cut from the
 * steps holding them.
 *
 * @param offset The first base of the site, along the forward strand of its first node.
 * @pre For an insertion (`length` 0), `at` is above 0.
 */
EditSite edit_site(const HandleGraph& graph, const Traversal& steps, uint32_t offset, size_t at,
                   size_t length, const vector<string>& alts);

/**
 * Add a sequence allele to `alleles`, the alleles of a snarl: an allele that spells `interior`
 * between the snarl's two bounds, whatever the graph has there.
 *
 * The allele's walk is the snarl's two boundary nodes alone, as the walks of `alleles` begin and
 * end, and its one change puts `interior` after the last base of the first. So the allele spells
 * the first boundary node, then `interior`, then the second boundary node. Its walk visits no
 * node between the bounds, so it crosses no site nested in the snarl, and no panel haplotype
 * carries it.
 *
 * @return The index of the new allele, or nothing, with `alleles` as it was, if `alleles` has no
 * walk of two or more steps to take the bounds from, or the two bounds are on one node.
 */
optional<size_t> add_sequence_allele(const HandleGraph& graph, CandidateAlleles& alleles,
                                     const string& interior);

/// Return the bases that `walk`, of two or more steps, spells between its first step and its last,
/// and add the first base of each step in all the bases it spells to `starts`, given empty.
string spell_interior(const HandleGraph& graph, const Traversal& walk, vector<size_t>& starts);

/**
 * Get the changes to the steps of a walk that make it spell `interior` between its first step and
 * its last, where `runs` aligns the bases the walk has between them to `interior`, as in
 * `add_walk_allele`.
 *
 * @param starts The first base of each step in the bases the walk spells, and so at least two.
 */
vector<AlleleEdit> walk_edits(const vector<size_t>& starts, const string& interior,
                              const vector<AlignmentRun>& runs);

/**
 * Add an allele to `alleles`, the alleles of a snarl: `walk`, a walk across the snarl, with
 * changes to the sequences of its steps so that it spells `interior` between the snarl's two
 * bounds.
 *
 * The bases `walk` spells between the bounds are aligned to `interior` with `aligner`, and the
 * gaps moved left. Each difference becomes changes to the steps that hold its bases: a run of
 * mismatches or a deletion changes each step it covers, so a node whose bases are all deleted
 * stays in the walk with none, and an insertion goes after the base before it, or before the
 * first base between the bounds where it comes first. So the two bound nodes keep their bases,
 * unless the walk has no bases between the bounds and `interior` has some.
 *
 * @return The index of the new allele, or nothing, with `alleles` as it was, if `walk` has fewer
 * than two steps or the alignment is not found.
 */
optional<size_t> add_walk_allele(const HandleGraph& graph, CandidateAlleles& alleles,
                                 const Traversal& walk, const string& interior,
                                 const StringAlignerParams& aligner);

/**
 * Make the ID of an edit site, `op<node>.<offset>.<kind><alt>`.
 *
 * The offset and the ALT are along the forward strand of the node. A merged change has kind `M`,
 * and the number of bases it replaces in place of its ALT. The ID has no `_`, which
 * `block_site_name` cuts at, so it cannot be read as a pair of boundary visits.
 */
string edit_site_id(nid_t node, uint32_t offset, char kind, const string& alt);

namespace multipass {

/**
 * A chain of sites nested in a site, as its boundary nodes.
 *
 * Each is read the way `oriented_ends` reads the chain: `start` reads into the chain and `end`
 * out of it. A chain of one site has that site's boundary nodes. A symbolic allele names a chain
 * by their node IDs.
 */
struct ChildChain {
    handle_t start;
    handle_t end;
};

/// Get the boundary nodes of the chain `chain` of `decomposition`, as `oriented_ends` reads the
/// chain, whichever way `chain` traverses it.
ChildChain chain_ends(const SnarlDecomposition& decomposition, const HandleGraph& graph,
                      const net_handle_t& chain);

/**
 * A table of the ways into the child sites of a site, and the chains those child sites are in.
 *
 * It lets the records of a site replace the stretch of a walk inside a child chain with one
 * symbolic allele.
 */
struct SiteChildren {
    /// Whether the decomposition knows the site.
    ///
    /// For a site it does not know, the table is empty, so every walk through the site is written
    /// as its plain node list.
    bool known = false;
    /// The child chains.
    vector<ChildChain> chains;
    /// The entries, sorted by node and orientation.
    ///
    /// An entry is a node ID and orientation by which a walk enters a child site, with the index
    /// in `chains` of the chain that the child site is in.
    vector<pair<pair<nid_t, bool>, size_t>> entries;

    /// Get the chain whose child site a walk enters by reading node `id` in orientation
    /// `backward`, or null if that enters no child site.
    const ChildChain* entered_by(nid_t id, bool backward) const;
};

/// Get the IDs of the nodes holding the two bounds of the site or chain `net`, the lower first.
pair<nid_t, nid_t> boundary_ids(const SnarlDecomposition& decomposition, const HandleGraph& graph,
                                const net_handle_t& net);

/**
 * Get the nodes holding the two bounds of the site or chain `net`, the first read into `net` and
 * the second out of it. A chain is read from its end node with the lower ID to the other, and a
 * site the way its chain is, so that the sites of a chain follow one another.
 *
 * A decomposition orients each chain, and the sites in it, in one of two directions, and two
 * decompositions of one graph need not choose the same one. This reading depends on neither that
 * choice nor the way `net` traverses it, so the caller reads a site with no reference path
 * through it, which nothing else turns round, the same way from any decomposition. Where both
 * ends of a chain are on one node, as those of a looping chain are, it is read forward along
 * that node: a decomposition chooses which node of a looping chain that is, so the reading of
 * such a chain, and of the sites in it, does still depend on the decomposition.
 */
pair<handle_t, handle_t> oriented_ends(const SnarlDecomposition& decomposition,
                                       const HandleGraph& graph, const net_handle_t& net);

/**
 * Get the `SiteChildren` of the site `site` in `decomposition`.
 *
 * Every two consecutive nodes of a child chain have a site between them, which the decomposition
 * may show as a trivial snarl or leave out. Both ways into that site are entries.
 *
 * The chains come in the order of the nodes they start at, as `chain_ends` reads them, whatever
 * order the decomposition lists them in.
 *
 * @param called_start The node holding the start bound of the site, as the caller has the site:
 * read the way `oriented_ends` reads the site, or turned round.
 * @param called_end The node holding the end bound of the site, as the caller has it.
 * @param child_sites If not null, gets the child sites other than trivial snarls appended, chain
 * by chain, those of a chain in the order they come in along it from its start.
 */
SiteChildren site_children(const SnarlDecomposition& decomposition, const HandleGraph& graph,
                           const net_handle_t& site, const handle_t& called_start,
                           const handle_t& called_end,
                           vector<net_handle_t>* child_sites = nullptr);

/// Get the chain the site `site` is in.
ChildChain chain_of_site(const SnarlDecomposition& decomposition, const HandleGraph& graph,
                         const net_handle_t& site);

/// Get the chain that holds the site or edit `net` of `sites`.
///
/// An edit lies in the chain of the node that holds its start.
ChildChain chain_holding(const EditSnarlDecompositionOverlay& sites, const HandleGraph& graph,
                         const net_handle_t& net);

/// The place of a node in a decomposition: the sites that hold it and the chain it is in.
struct NodePlacement {
    /// The innermost site that holds the node, or the decomposition's root when no site does.
    net_handle_t site;
    /// The chain the node is in.
    ///
    /// For a node that bounds sites, this is the chain of those sites. For any other node, it is
    /// the trivial chain of the node.
    ChildChain chain;
};

/// Find the place of node `id` in `decomposition`.
///
/// A node that bounds a site lies in the chain of that site, and the parent of the chain holds it.
/// Any other node is a trivial chain inside the innermost site that holds it.
NodePlacement placement_of_node(const SnarlDecomposition& decomposition, const HandleGraph& graph,
                                nid_t id);

/// Make a key that tells `chain` from every other chain of the decomposition.
///
/// The key is the ID of the chain's first node. A trivial chain, of a node that bounds no site,
/// has a key like any other chain. A key is never 0, since node IDs start at 1.
size_t chain_key_of(const HandleGraph& graph, const ChildChain& chain);

/**
 * Walk from `end`, the end bound node of a site, to the start bound node of the next site of its
 * chain.
 *
 * The walk goes on from a node where every walk of the chain takes the same node next. `nodes`
 * is set to the nodes from `end` to the node the walk stops at, both included, and `bases` to
 * the bases they have. They are the one node where the two sites share a bound.
 *
 * @param max_bases The most bases the nodes may have.
 * @param starts_site Return whether a site starts at a node.
 * @return Whether the walk stopped at a node that a site starts at.
 */
bool walk_to_next_site(const HandleGraph& graph, const handle_t& end, size_t max_bases,
                       const function<bool(const handle_t&)>& starts_site,
                       vector<handle_t>& nodes, size_t& bases);

}
}

#endif
