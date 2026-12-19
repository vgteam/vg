/** \file
 * Implements EditSnarlDecompositionOverlay.
 */

#include "edit_snarl_decomposition_overlay.hpp"

#include <algorithm>
#include <stdexcept>
#include <string>

#include <handlegraph/util.hpp>

namespace vg {

using namespace std;

namespace {

/// The lowest bit of an overlay net handle, set for an edit.
constexpr uint64_t EDIT_BIT = 1;
/// The bit above it in an edit's net handle, set when the edit is read end to start.
constexpr uint64_t REVERSE_BIT = 2;
/// How far an edit's number is shifted up in its net handle.
constexpr uint64_t EDIT_NUMBER_SHIFT = 2;

/// Get the overlay's net handle for a net handle of the inner decomposition.
net_handle_t from_inner(const net_handle_t& inner_net) {
    const uint64_t value = handlegraph::as_integer(inner_net);
    if (value >> 63 != 0) {
        throw std::logic_error("EditSnarlDecompositionOverlay: an inner net handle has its top bit "
                               "set, so it cannot be shifted up");
    }
    return handlegraph::as_net_handle(value << 1);
}

/// Get the inner decomposition's net handle for an overlay net handle that is not an edit.
net_handle_t to_inner(const net_handle_t& net) {
    return handlegraph::as_net_handle(handlegraph::as_integer(net) >> 1);
}

/// Get the overlay's net handle for edit number `number`, read end to start if `reverse`.
net_handle_t edit_net(size_t number, bool reverse) {
    return handlegraph::as_net_handle(((uint64_t)number << EDIT_NUMBER_SHIFT)
                                      | (reverse ? REVERSE_BIT : 0) | EDIT_BIT);
}

/// Get the number of the edit `net`.
size_t edit_number(const net_handle_t& net) {
    return handlegraph::as_integer(net) >> EDIT_NUMBER_SHIFT;
}

/// Return true if the edit `net` is read end to start.
bool edit_is_reverse(const net_handle_t& net) {
    return (handlegraph::as_integer(net) & REVERSE_BIT) != 0;
}

}

EditSnarlDecompositionOverlay::EditSnarlDecompositionOverlay(const SnarlDecomposition& inner,
                                                             const HandleGraph& graph) :
    inner(inner), graph(graph), may_have_added(new std::atomic<uint64_t>[FILTER_BITS / 64]()) {
    // Nothing to do
}

std::pair<size_t, uint64_t>
EditSnarlDecompositionOverlay::filter_bit(const net_handle_t& element) {
    // The hash of a net handle can be its integer, so it is mixed before its top bits are used.
    const uint64_t mixed = (uint64_t)std::hash<net_handle_t>()(element) * 0x9E3779B97F4A7C15ull;
    const uint64_t bit = mixed >> (64 - 24);
    static_assert(FILTER_BITS == (size_t)1 << 24, "filter_bit takes 24 bits of the hash");
    return {(size_t)(bit / 64), (uint64_t)1 << (bit % 64)};
}

EditSnarlDecompositionOverlay::Edit
EditSnarlDecompositionOverlay::edit_of(const net_handle_t& net) const {
    const Edit& edit = edits[edit_number(net)];
    if (!edit_is_reverse(net)) {
        return edit;
    }
    return Edit{graph.flip(edit.end), graph.get_length(edit.end) - edit.end_offset,
                graph.flip(edit.start), graph.get_length(edit.start) - edit.start_offset,
                edit.parent, edit.merged};
}

////////////////////////////////////////////////////////////////////////////////////////////////////
// Edits
////////////////////////////////////////////////////////////////////////////////////////////////////

net_handle_t EditSnarlDecompositionOverlay::lowest_holder(const handle_t& a,
                                                          const handle_t& b) const {
    // The canonical inner net handles of the elements holding a node, from the node up to the root.
    auto ancestors = [&](const handle_t& node) {
        vector<net_handle_t> out;
        net_handle_t here = inner.canonical(inner.get_net(graph.forward(node), &graph));
        out.push_back(here);
        while (!inner.is_root(here)) {
            here = inner.canonical(inner.get_parent(here));
            out.push_back(here);
        }
        return out;
    };
    const vector<net_handle_t> from_a = ancestors(a);
    const vector<net_handle_t> from_b = ancestors(b);
    // The two lists end at the root. Walk back from there while they agree; the last element they
    // share is the lowest one holding both nodes.
    size_t shared = 0;
    while (shared < from_a.size() && shared < from_b.size()
           && from_a[from_a.size() - 1 - shared] == from_b[from_b.size() - 1 - shared]) {
        ++shared;
    }
    return from_inner(from_a[from_a.size() - shared]);
}

net_handle_t EditSnarlDecompositionOverlay::add_edit(const handle_t& start, size_t start_offset,
                                                     const handle_t& end, size_t end_offset) {
    if (start_offset > graph.get_length(start) || end_offset > graph.get_length(end)) {
        throw std::invalid_argument("EditSnarlDecompositionOverlay: an edit's offset is past the "
                                    "end of its node");
    }
    const size_t number =
        edits.emplace_back(Edit{start, start_offset, end, end_offset, lowest_holder(start, end),
                                false});
    // The parent's bit is set before the edit is listed, so that no thread can find the bit
    // unset once the edit is among the parent's children.
    const auto [word, bit] = filter_bit(edits[number].parent);
    may_have_added[word].fetch_or(bit);
    // Taking the lock after the edit is in place lets a thread that lists it read it.
    std::scoped_lock lock(children_mutex);
    children_of[edits[number].parent].push_back(number);
    return edit_net(number, false);
}

net_handle_t EditSnarlDecompositionOverlay::add_merged_site(const handle_t& start,
                                                            const handle_t& end) {
    const size_t number = edits.emplace_back(
        Edit{start, graph.get_length(start), end, 0, lowest_holder(start, end), true});
    // The parent's bit is set before the site is listed, as for an edit.
    const auto [word, bit] = filter_bit(edits[number].parent);
    may_have_added[word].fetch_or(bit);
    // Taking the lock after the site is in place lets a thread that lists it read it.
    std::scoped_lock lock(children_mutex);
    children_of[edits[number].parent].push_back(number);
    return edit_net(number, false);
}

void EditSnarlDecompositionOverlay::remove_merged_site(const net_handle_t& net) {
    const size_t number = edit_number(net);
    std::scoped_lock lock(children_mutex);
    const auto listed = children_of.find(edits[number].parent);
    if (listed == children_of.end()) {
        return;
    }
    std::erase(listed->second, number);
    if (listed->second.empty()) {
        children_of.erase(listed);
    }
}

bool EditSnarlDecompositionOverlay::is_added(const net_handle_t& net) const {
    return (handlegraph::as_integer(net) & EDIT_BIT) != 0;
}

bool EditSnarlDecompositionOverlay::is_edit(const net_handle_t& net) const {
    return is_added(net) && !edits[edit_number(net)].merged;
}

bool EditSnarlDecompositionOverlay::is_merged_site(const net_handle_t& net) const {
    return is_added(net) && edits[edit_number(net)].merged;
}

////////////////////////////////////////////////////////////////////////////////////////////////////
// Bounds of sites, for snarls and edits
////////////////////////////////////////////////////////////////////////////////////////////////////

handle_t EditSnarlDecompositionOverlay::get_site_start(const net_handle_t& site) const {
    if (is_added(site)) {
        return edit_of(site).start;
    }
    // get_bound() ignores the traversal, so read the bound the traversal starts from.
    const net_handle_t inner_site = to_inner(site);
    if (inner.starts_at(inner_site) == END) {
        return graph.flip(inner.get_handle(inner.get_bound(inner_site, true, false), &graph));
    }
    return inner.get_handle(inner.get_bound(inner_site, false, true), &graph);
}

handle_t EditSnarlDecompositionOverlay::get_site_end(const net_handle_t& site) const {
    if (is_added(site)) {
        return edit_of(site).end;
    }
    const net_handle_t inner_site = to_inner(site);
    if (inner.starts_at(inner_site) == END) {
        return graph.flip(inner.get_handle(inner.get_bound(inner_site, false, true), &graph));
    }
    return inner.get_handle(inner.get_bound(inner_site, true, false), &graph);
}

size_t EditSnarlDecompositionOverlay::get_site_start_offset(const net_handle_t& site) const {
    if (is_added(site)) {
        return edit_of(site).start_offset;
    }
    return graph.get_length(get_site_start(site));
}

size_t EditSnarlDecompositionOverlay::get_site_end_offset(const net_handle_t& site) const {
    if (is_added(site)) {
        return edit_of(site).end_offset;
    }
    return 0;
}

////////////////////////////////////////////////////////////////////////////////////////////////////
// SnarlDecomposition, passed through to the inner decomposition except for edits
////////////////////////////////////////////////////////////////////////////////////////////////////

net_handle_t EditSnarlDecompositionOverlay::get_root() const {
    return from_inner(inner.get_root());
}

bool EditSnarlDecompositionOverlay::is_root(const net_handle_t& net) const {
    return !is_added(net) && inner.is_root(to_inner(net));
}

bool EditSnarlDecompositionOverlay::is_snarl(const net_handle_t& net) const {
    return !is_added(net) && inner.is_snarl(to_inner(net));
}

bool EditSnarlDecompositionOverlay::is_chain(const net_handle_t& net) const {
    return !is_added(net) && inner.is_chain(to_inner(net));
}

bool EditSnarlDecompositionOverlay::is_node(const net_handle_t& net) const {
    return !is_added(net) && inner.is_node(to_inner(net));
}

bool EditSnarlDecompositionOverlay::is_sentinel(const net_handle_t& net) const {
    return !is_added(net) && inner.is_sentinel(to_inner(net));
}

net_handle_t EditSnarlDecompositionOverlay::get_net(const handle_t& handle,
                                                    const HandleGraph* node_graph) const {
    return from_inner(inner.get_net(handle, node_graph));
}

handle_t EditSnarlDecompositionOverlay::get_handle(const net_handle_t& net,
                                                   const HandleGraph* node_graph) const {
    if (is_added(net)) {
        throw std::logic_error("EditSnarlDecompositionOverlay: get_handle on an edit or a merged site");
    }
    return inner.get_handle(to_inner(net), node_graph);
}

net_handle_t EditSnarlDecompositionOverlay::get_parent(const net_handle_t& child) const {
    if (is_added(child)) {
        return edit_of(child).parent;
    }
    return from_inner(inner.get_parent(to_inner(child)));
}

net_handle_t EditSnarlDecompositionOverlay::get_bound(const net_handle_t& snarl, bool get_end,
                                                      bool face_in) const {
    if (is_added(snarl)) {
        throw std::logic_error("EditSnarlDecompositionOverlay: get_bound on an edit or a merged site");
    }
    return from_inner(inner.get_bound(to_inner(snarl), get_end, face_in));
}

net_handle_t EditSnarlDecompositionOverlay::flip(const net_handle_t& net) const {
    if (is_added(net)) {
        return edit_net(edit_number(net), !edit_is_reverse(net));
    }
    return from_inner(inner.flip(to_inner(net)));
}

net_handle_t EditSnarlDecompositionOverlay::canonical(const net_handle_t& net) const {
    if (is_added(net)) {
        return edit_net(edit_number(net), false);
    }
    return from_inner(inner.canonical(to_inner(net)));
}

SnarlDecomposition::endpoint_t
EditSnarlDecompositionOverlay::starts_at(const net_handle_t& traversal) const {
    if (is_added(traversal)) {
        return edit_is_reverse(traversal) ? END : START;
    }
    return inner.starts_at(to_inner(traversal));
}

SnarlDecomposition::endpoint_t
EditSnarlDecompositionOverlay::ends_at(const net_handle_t& traversal) const {
    if (is_added(traversal)) {
        return edit_is_reverse(traversal) ? START : END;
    }
    return inner.ends_at(to_inner(traversal));
}

net_handle_t EditSnarlDecompositionOverlay::get_parent_traversal(
    const net_handle_t& traversal_start, const net_handle_t& traversal_end) const {
    if (is_added(traversal_start) || is_added(traversal_end)) {
        throw std::logic_error("EditSnarlDecompositionOverlay: get_parent_traversal on an edit or a merged site");
    }
    return from_inner(inner.get_parent_traversal(to_inner(traversal_start), to_inner(traversal_end)));
}

bool EditSnarlDecompositionOverlay::for_each_child_impl(
    const net_handle_t& traversal, const std::function<bool(const net_handle_t&)>& iteratee) const {
    if (is_added(traversal)) {
        // Neither an edit nor a merged site has children.
        return true;
    }
    // A node has no children in the inner decomposition, which may refuse to be asked.
    if (!is_node(traversal)
        && !inner.for_each_child(to_inner(traversal), [&](const net_handle_t& child) {
               return iteratee(from_inner(child));
           })) {
        return false;
    }
    // Copy the numbers out, so that the iteratee can add edits without the lock held. An
    // element whose bit is not set has no added children to copy, and the lock is not taken.
    vector<size_t> numbers;
    const net_handle_t element = canonical(traversal);
    const auto [word, bit] = filter_bit(element);
    if ((may_have_added[word].load() & bit) != 0) {
        std::scoped_lock lock(children_mutex);
        if (auto found = children_of.find(element); found != children_of.end()) {
            numbers = found->second;
        }
    }
    return std::ranges::all_of(numbers,
                               [&](size_t number) { return iteratee(edit_net(number, false)); });
}

bool EditSnarlDecompositionOverlay::for_each_traversal_impl(
    const net_handle_t& item, const std::function<bool(const net_handle_t&)>& iteratee) const {
    if (is_added(item)) {
        return iteratee(edit_net(edit_number(item), false))
               && iteratee(edit_net(edit_number(item), true));
    }
    return inner.for_each_traversal(to_inner(item), [&](const net_handle_t& traversal) {
        return iteratee(from_inner(traversal));
    });
}

bool EditSnarlDecompositionOverlay::follow_net_edges_impl(
    const net_handle_t& here, const HandleGraph* node_graph, bool go_left,
    const std::function<bool(const net_handle_t&)>& iteratee) const {
    if (is_added(here)) {
        // Neither an edit nor a merged site is a step of a chain, so no net edges lead from it.
        return true;
    }
    return inner.follow_net_edges(to_inner(here), node_graph, go_left,
                                  [&](const net_handle_t& next) { return iteratee(from_inner(next)); });
}

}
