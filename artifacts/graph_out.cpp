#include "graph_out.hpp"

#include <algorithm>
#include <charconv>
#include <fstream>
#include <functional>
#include <streambuf>
#include <set>
#include <sstream>
#include <unordered_set>

#include <omp.h>

#include <gbwtgraph/utils.h>
#include <htslib/bgzf.h>
#include <htslib/hts.h>
#include <htslib/kstring.h>
#include <vg/io/alignment_io.hpp>

#include "output_file.hpp"
#include "../src/alignment.hpp"
#include "../src/utility.hpp"
#include "vcf_record.hpp"

namespace vg::multipass {

namespace {

/// A stream buffer that writes through htslib's BGZF.
class BgzfBuffer : public std::streambuf {
public:
    explicit BgzfBuffer(BGZF* file) : file(file) { setp(buffer, buffer + sizeof(buffer)); }
    ~BgzfBuffer() override { sync(); }

protected:
    int_type overflow(int_type c) override {
        if (sync() != 0) {
            return traits_type::eof();
        }
        if (!traits_type::eq_int_type(c, traits_type::eof())) {
            *pptr() = traits_type::to_char_type(c);
            pbump(1);
        }
        return traits_type::not_eof(c);
    }
    int sync() override {
        const std::ptrdiff_t n = pptr() - pbase();
        if (n > 0 && bgzf_write(file, pbase(), n) != n) {
            return -1;
        }
        setp(buffer, buffer + sizeof(buffer));
        return 0;
    }

private:
    BGZF* file;
    char buffer[1 << 16];
};

}

void write_maybe_compressed(const string& path, bool compress,
                            const function<void(ostream&)>& write) {
    if (!compress) {
        ofstream file = open_output_file(path);
        write(file);
        close_output_file(file, path);
        return;
    }
    BGZF* file = bgzf_open(path.c_str(), "w");
    if (file == nullptr) {
        throw_cannot_write(path);
    }
    // The blocks are compressed on threads, as the output GAF's are. The file is the same.
    bgzf_mt(file, std::max(1, omp_get_max_threads()), 256);
    bool stored = false;
    {
        BgzfBuffer buffer(file);
        ostream out(&buffer);
        write(out);
        stored = (bool)out.flush();
    }
    // A thread that fails to write does not pass its error number on.
    errno = 0;
    if (bgzf_close(file) != 0 || !stored) {
        throw_cannot_write(path);
    }
}

namespace {

/// The bases of a step of a called path, read along the step.
string step_bases(const HandleGraph& graph, const CalledPath::Step& step) {
    return step.changed ? step.bases
                        : graph.get_sequence(graph.get_handle(gbwt::Node::id(step.node),
                                                              gbwt::Node::is_reverse(step.node)));
}

/// Return the oriented nodes `ids`, read forward or backward.
void append_oriented(const vector<nid_t>& ids, bool reverse, vector<gbwt::node_type>& out) {
    if (reverse) {
        for (auto id = ids.rbegin(); id != ids.rend(); ++id) {
            out.push_back(gbwt::Node::encode(*id, true));
        }
    } else {
        for (nid_t id : ids) {
            out.push_back(gbwt::Node::encode(id, false));
        }
    }
}

}

pair<size_t, size_t> OutputGraph::changed_part(const CalledPath::Step& step) const {
    const handle_t node = graph.get_handle(gbwt::Node::id(step.node));
    const string own = graph.get_sequence(node);
    const string bases = gbwt::Node::is_reverse(step.node) ? reverse_complement(step.bases)
                                                           : step.bases;
    size_t front = 0;
    while (front < own.size() && front < bases.size() && own[front] == bases[front]) {
        ++front;
    }
    size_t back = 0;
    while (back + front < own.size() && back + front < bases.size()
           && own[own.size() - 1 - back] == bases[bases.size() - 1 - back]) {
        ++back;
    }
    return {front, back};
}

OutputGraph::OutputGraph(const HandleGraph& graph, const vector<CalledPath>& paths, bool split)
    : graph(graph) {
    nid_t next_id = graph.max_node_id() + 1;
    // A changed step whose bases are its node's changes nothing.
    auto changes = [&](const CalledPath::Step& step) {
        return step.changed && step.bases != step_bases(graph, CalledPath::Step{.node = step.node});
    };
    // Split form: cut each changed node where a change begins and ends.
    if (split) {
        map<nid_t, std::set<size_t>> cuts;
        for (const CalledPath& path : paths) {
            for (const CalledPath::Step& step : path.steps) {
                if (!changes(step) || step.bases.empty()) {
                    continue;
                }
                const nid_t id = gbwt::Node::id(step.node);
                const size_t length = graph.get_length(graph.get_handle(id));
                const auto [front, back] = changed_part(step);
                for (size_t at : {front, length - back}) {
                    if (at > 0 && at < length) {
                        cuts[id].insert(at);
                    }
                }
            }
        }
        for (const auto& [id, at] : cuts) {
            const string own = graph.get_sequence(graph.get_handle(id));
            size_t from = 0;
            for (size_t to : at) {
                added[next_id] = own.substr(from, to - from);
                pieces_of[id].push_back(next_id++);
                from = to;
            }
            added[next_id] = own.substr(from);
            pieces_of[id].push_back(next_id++);
        }
    }
    // The new nodes, keyed by the change, in the order of the input node they replace or
    // follow: (anchor node, order seen, key, forward bases).
    vector<tuple<nid_t, size_t, string, string>> wanted;
    unordered_set<string> seen;
    auto want = [&](nid_t anchor, string key, string bases) {
        if (!bases.empty() && seen.insert(key).second) {
            wanted.emplace_back(anchor, wanted.size(), std::move(key), std::move(bases));
        }
    };
    // The key and forward bases of a changed step's new nodes.
    auto change_of = [&](const CalledPath::Step& step) {
        const nid_t id = gbwt::Node::id(step.node);
        string bases = gbwt::Node::is_reverse(step.node) ? reverse_complement(step.bases)
                                                         : step.bases;
        size_t from = 0;
        size_t to = graph.get_length(graph.get_handle(id));
        if (split && !bases.empty()) {
            const auto [front, back] = changed_part(step);
            bases = bases.substr(front, bases.size() - front - back);
            from = front;
            to -= back;
        }
        return make_tuple("c" + to_string(id) + ":" + to_string(from) + "-" + to_string(to) + ":" + bases,
                          bases, from, to);
    };
    for (const CalledPath& path : paths) {
        for (const CalledPath::Step& step : path.steps) {
            if (changes(step)) {
                auto [key, bases, from, to] = change_of(step);
                want(gbwt::Node::id(step.node), key, bases);
            }
            if (!step.after.empty()) {
                want(gbwt::Node::id(step.node), "a" + to_string(step.node) + ":" + step.after,
                     step.after);
            }
        }
    }
    std::ranges::sort(wanted);
    for (const auto& [anchor, order, key, bases] : wanted) {
        vector<nid_t>& ids = made[key];
        for (size_t at = 0; at < bases.size(); at += max_node_length) {
            added[next_id] = bases.substr(at, max_node_length);
            ids.push_back(next_id++);
        }
    }
    // The walks.
    for (const CalledPath& path : paths) {
        vector<gbwt::node_type>& walk = path_walks.emplace_back();
        for (const CalledPath::Step& step : path.steps) {
            const bool reverse = gbwt::Node::is_reverse(step.node);
            if (!changes(step)) {
                translate(step.node, walk);
            } else if (!step.bases.empty()) {
                auto [key, bases, from, to] = change_of(step);
                // Along the node's forward strand: the pieces before the change, the change,
                // and the pieces after it.
                vector<nid_t> forward;
                // A node with no cut is one piece, as where bases are put at its start or end.
                const nid_t id = gbwt::Node::id(step.node);
                const auto cut = pieces_of.find(id);
                const vector<nid_t> pieces = cut != pieces_of.end() ? cut->second : vector<nid_t>{id};
                size_t at = 0;
                for (nid_t piece : pieces) {
                    if (at + length(piece) <= from) {
                        forward.push_back(piece);
                    }
                    at += length(piece);
                }
                if (!bases.empty()) {
                    const vector<nid_t>& ids = nodes_for(key);
                    forward.insert(forward.end(), ids.begin(), ids.end());
                }
                at = 0;
                for (nid_t piece : pieces) {
                    if (at >= to) {
                        forward.push_back(piece);
                    }
                    at += length(piece);
                }
                append_oriented(forward, reverse, walk);
            }
            if (!step.after.empty()) {
                append_oriented(nodes_for("a" + to_string(step.node) + ":" + step.after), false,
                                walk);
            }
        }
    }
}

void OutputGraph::translate(gbwt::node_type visit, vector<gbwt::node_type>& out) const {
    const auto pieces = pieces_of.find(gbwt::Node::id(visit));
    if (pieces == pieces_of.end()) {
        out.push_back(visit);
    } else {
        append_oriented(pieces->second, gbwt::Node::is_reverse(visit), out);
    }
}

size_t OutputGraph::length(nid_t id) const {
    const auto found = added.find(id);
    return found != added.end() ? found->second.size() : graph.get_length(graph.get_handle(id));
}

string OutputGraph::sequence(nid_t id, bool reverse) const {
    const auto found = added.find(id);
    if (found == added.end()) {
        return graph.get_sequence(graph.get_handle(id, reverse));
    }
    return reverse ? reverse_complement(found->second) : found->second;
}

namespace {

/// Append `value` to `text` in decimal, as an ostream writes it.
template<typename Number>
void append_number(string& text, Number value) {
    char digits[24];
    const auto written = std::to_chars(digits, digits + sizeof(digits), value);
    text.append(digits, written.ptr);
}

/// Write to `out`, in order, the texts `make` gives for 0 to `count` - 1, making the texts of
/// `batch` of them at a time on threads, so that at most that many are held at once.
void write_in_order(ostream& out, size_t count, size_t batch,
                    const function<void(size_t, string&)>& make) {
    batch = std::max<size_t>(batch, 1);
    vector<string> texts;
    for (size_t first = 0; first < count; first += batch) {
        const size_t last = std::min(count, first + batch);
        texts.assign(last - first, string());
#pragma omp parallel for schedule(dynamic, 1)
        for (size_t k = first; k < last; ++k) {
            make(k, texts[k - first]);
        }
        for (const string& text : texts) {
            out.write(text.data(), (std::streamsize)text.size());
        }
    }
}

/// Return, for each of `edges`, whether no edge before it is the same edge, read either way.
vector<char> first_of_each(const vector<pair<gbwt::node_type, gbwt::node_type>>& edges) {
    // An edge read backwards is the same edge, so each is known by the lesser of its readings.
    auto key_of = [&](size_t i) {
        const auto& [from, to] = edges[i];
        return std::min(make_pair(from, to),
                        make_pair(gbwt::Node::reverse(to), gbwt::Node::reverse(from)));
    };
    // The edges are split by their key into parts, keeping their order, and each part is
    // sorted by key and order on a thread of its own.
    constexpr size_t PARTS = 1024;
    vector<vector<size_t>> parts(PARTS);
    for (size_t i = 0; i < edges.size(); ++i) {
        const auto key = key_of(i);
        parts[(size_t)((key.first * 0x9E3779B97F4A7C15ULL) ^ key.second) % PARTS].push_back(i);
    }
    vector<char> first(edges.size(), 1);
#pragma omp parallel for schedule(dynamic, 1)
    for (size_t p = 0; p < PARTS; ++p) {
        vector<pair<pair<gbwt::node_type, gbwt::node_type>, size_t>> keyed;
        keyed.reserve(parts[p].size());
        for (size_t i : parts[p]) {
            keyed.emplace_back(key_of(i), i);
        }
        std::sort(keyed.begin(), keyed.end());
        for (size_t k = 1; k < keyed.size(); ++k) {
            if (keyed[k].first == keyed[k - 1].first) {
                first[keyed[k].second] = 0;
            }
        }
        vector<size_t>().swap(parts[p]);
    }
    return first;
}

/// How many nodes or edges the text of one task holds, and how many handles one task searches
/// for edges.
constexpr size_t GFA_LINES_PER_TASK = (size_t)1 << 14;

}

void OutputGraph::write_gfa(ostream& out, const gbwt::GBWT& index, const vector<CalledPath>& paths,
                            const string& sample) const {
    out << "H\tVN:Z:1.1";
    if (index.tags.contains(gbwtgraph::REFERENCE_SAMPLE_LIST_GBWT_TAG)) {
        out << "\t" << gbwtgraph::REFERENCE_SAMPLE_LIST_GFA_TAG << ":Z:"
            << index.tags.get(gbwtgraph::REFERENCE_SAMPLE_LIST_GBWT_TAG);
    }
    out << "\n";
    // Only the components of the input graph that the called paths enter are written.
    const nid_t first_id = graph.min_node_id();
    vector<bool> kept(graph.max_node_id() - first_id + 1, false);
    vector<handle_t> to_visit;
    for (const CalledPath& path : paths) {
        for (const CalledPath::Step& step : path.steps) {
            if (!kept[gbwt::Node::id(step.node) - first_id]) {
                kept[gbwt::Node::id(step.node) - first_id] = true;
                to_visit.push_back(graph.get_handle(gbwt::Node::id(step.node)));
            }
        }
    }
    while (!to_visit.empty()) {
        const handle_t here = to_visit.back();
        to_visit.pop_back();
        for (bool left : {false, true}) {
            graph.follow_edges(here, left, [&](const handle_t& next) {
                if (!kept[graph.get_id(next) - first_id]) {
                    kept[graph.get_id(next) - first_id] = true;
                    to_visit.push_back(graph.forward(next));
                }
            });
        }
    }
    auto is_kept = [&](nid_t id) { return kept[id - first_id]; };
    // The texts of the lines are made on threads, and written in the order they would be
    // written one by one.
    const size_t threads = (size_t)std::max(1, omp_get_max_threads());
    const nid_t last_id = graph.max_node_id();
    const size_t node_tasks = (size_t)(last_id - first_id) / GFA_LINES_PER_TASK + 1;
    write_in_order(out, node_tasks, 2 * threads, [&](size_t task, string& text) {
        const nid_t from = first_id + (nid_t)(task * GFA_LINES_PER_TASK);
        const nid_t to = std::min(last_id, from + (nid_t)GFA_LINES_PER_TASK - 1);
        for (nid_t id = from; id <= to; ++id) {
            if (graph.has_node(id) && is_kept(id) && !pieces_of.contains(id)) {
                text += "S\t";
                append_number(text, id);
                text += '\t';
                text += graph.get_sequence(graph.get_handle(id));
                text += '\n';
            }
        }
    });
    for (nid_t id = graph.max_node_id() + 1; added.contains(id); ++id) {
        out << "S\t" << id << "\t" << added.at(id) << "\n";
    }
    // The edges: the input graph's, between the pieces of a cut node, and those the called paths
    // take, each once. A GFA reader finds the graph's components from them.
    vector<pair<gbwt::node_type, gbwt::node_type>> edges;
    {
        // Collect the input graph's edges in the order the graph lists its nodes, each from the
        // handle of its lesser node ID; the L-lines are written in this order. To do it on
        // threads, the handles are listed first, each block of them is searched on a thread of its
        // own, and the blocks are joined in order.
        vector<handle_t> handles;
        handles.reserve(graph.get_node_count());
        graph.for_each_handle([&](const handle_t& handle) { handles.push_back(handle); });
        const size_t blocks = handles.size() / GFA_LINES_PER_TASK + 1;
        vector<vector<pair<gbwt::node_type, gbwt::node_type>>> block_edges(blocks);
#pragma omp parallel for schedule(dynamic, 1)
        for (size_t b = 0; b < blocks; ++b) {
            auto add = [this, &is_kept, &block_edges, b](const edge_t& edge) {
                if (!is_kept(graph.get_id(edge.first))) {
                    return;
                }
                vector<gbwt::node_type> from;
                vector<gbwt::node_type> to;
                translate(gbwt::Node::encode(graph.get_id(edge.first), graph.get_is_reverse(edge.first)), from);
                translate(gbwt::Node::encode(graph.get_id(edge.second), graph.get_is_reverse(edge.second)), to);
                block_edges[b].emplace_back(from.back(), to.front());
            };
            const size_t end = std::min(handles.size(), (b + 1) * GFA_LINES_PER_TASK);
            for (size_t k = b * GFA_LINES_PER_TASK; k < end; ++k) {
                const handle_t handle = handles[k];
                const nid_t id = graph.get_id(handle);
                // Take each edge once, from the node with the lesser ID, and a self-loop from one
                // side only.
                graph.follow_edges(handle, false, [this, &add, handle, id](const handle_t& next) {
                    if (id <= graph.get_id(next)) {
                        add(graph.edge_handle(handle, next));
                    }
                });
                graph.follow_edges(handle, true, [this, &add, handle, id](const handle_t& prev) {
                    if (id < graph.get_id(prev)
                        || (id == graph.get_id(prev) && graph.get_is_reverse(prev))) {
                        add(graph.edge_handle(prev, handle));
                    }
                });
            }
        }
        vector<handle_t>().swap(handles);
        // Reserve room for the edges between the pieces of cut nodes and along the called paths
        // too.
        size_t total = 0;
        for (const auto& block : block_edges) {
            total += block.size();
        }
        for (const auto& [id, pieces] : pieces_of) {
            total += pieces.empty() ? 0 : pieces.size() - 1;
        }
        for (const vector<gbwt::node_type>& walk : path_walks) {
            total += walk.empty() ? 0 : walk.size() - 1;
        }
        edges.reserve(total);
        for (auto& block : block_edges) {
            edges.insert(edges.end(), block.begin(), block.end());
            vector<pair<gbwt::node_type, gbwt::node_type>>().swap(block);
        }
    }
    for (const auto& [id, pieces] : pieces_of) {
        for (size_t k = 1; k < pieces.size(); ++k) {
            edges.emplace_back(gbwt::Node::encode(pieces[k - 1], false), gbwt::Node::encode(pieces[k], false));
        }
    }
    for (const vector<gbwt::node_type>& walk : path_walks) {
        for (size_t k = 1; k < walk.size(); ++k) {
            edges.push_back(std::min(make_pair(walk[k - 1], walk[k]),
                                     make_pair(gbwt::Node::reverse(walk[k]), gbwt::Node::reverse(walk[k - 1]))));
        }
    }
    const vector<char> first = first_of_each(edges);
    write_in_order(out, edges.size() / GFA_LINES_PER_TASK + 1, 2 * threads,
                   [&](size_t task, string& text) {
        const size_t end = std::min(edges.size(), (task + 1) * GFA_LINES_PER_TASK);
        for (size_t i = task * GFA_LINES_PER_TASK; i < end; ++i) {
            if (!first[i]) {
                continue;
            }
            const auto& [from, to] = edges[i];
            text += "L\t";
            append_number(text, gbwt::Node::id(from));
            text += gbwt::Node::is_reverse(from) ? "\t-\t" : "\t+\t";
            append_number(text, gbwt::Node::id(to));
            text += gbwt::Node::is_reverse(to) ? "\t-\t0M\n" : "\t+\t0M\n";
        }
    });
    vector<pair<gbwt::node_type, gbwt::node_type>>().swap(edges);
    auto write_walk = [&](const vector<gbwt::node_type>& walk, string& text) {
        for (gbwt::node_type step : walk) {
            text += gbwt::Node::is_reverse(step) ? '<' : '>';
            append_number(text, gbwt::Node::id(step));
        }
    };
    auto walk_length = [&](const vector<gbwt::node_type>& walk) {
        size_t bases = 0;
        for (gbwt::node_type step : walk) {
            bases += length(gbwt::Node::id(step));
        }
        return bases;
    };
    const gbwt::Metadata& metadata = index.metadata;
    const bool generic_sample = metadata.hasSampleNames()
                                && metadata.sample(gbwtgraph::GENERIC_PATH_SAMPLE_NAME)
                                       < metadata.samples();
    // A path's line can hold hundreds of megabytes, so fewer of them are made at once.
    const size_t path_batch = std::min<size_t>(threads, 16);
    write_in_order(out, metadata.paths(), path_batch, [&](size_t id, string& text) {
        const gbwt::PathName& name = metadata.path(id);
        // A path is extracted only where its first node is kept.
        const gbwt::node_type first_node = index.start(gbwt::Path::encode(id, false)).first;
        if (first_node == gbwt::ENDMARKER || !is_kept(gbwt::Node::id(first_node))) {
            return;
        }
        const gbwt::vector_type steps = index.extract(gbwt::Path::encode(id, false));
        vector<gbwt::node_type> walk;
        for (gbwt::node_type step : steps) {
            translate(step, walk);
        }
        const string contig = metadata.contig(name.contig);
        if (generic_sample && name.sample == metadata.sample(gbwtgraph::GENERIC_PATH_SAMPLE_NAME)) {
            text += "P\t";
            text += contig;
            if (name.count != 0) {
                text += '[';
                append_number(text, name.count);
                text += ']';
            }
            text += '\t';
            for (size_t k = 0; k < walk.size(); ++k) {
                if (k > 0) {
                    text += ',';
                }
                append_number(text, gbwt::Node::id(walk[k]));
                text += gbwt::Node::is_reverse(walk[k]) ? '-' : '+';
            }
            text += "\t*\n";
        } else {
            text += "W\t";
            text += metadata.sample(name.sample);
            text += '\t';
            append_number(text, name.phase);
            text += '\t';
            text += contig;
            text += '\t';
            append_number(text, name.count);
            text += '\t';
            append_number(text, name.count + walk_length(walk));
            text += '\t';
            write_walk(walk, text);
            text += '\n';
        }
    });
    write_in_order(out, paths.size(), path_batch, [&](size_t k, string& text) {
        text += "W\t";
        text += sample;
        text += '\t';
        append_number(text, paths[k].strand + 1);
        text += '\t';
        text += paths[k].contig;
        text += '\t';
        append_number(text, paths[k].phase_block);
        text += '\t';
        append_number(text, paths[k].phase_block + walk_length(path_walks[k]));
        text += '\t';
        write_walk(path_walks[k], text);
        text += '\n';
    });
}

void OutputGraph::write_fasta(ostream& out, const vector<CalledPath>& paths,
                              const string& sample) const {
    // A path's record can hold hundreds of megabytes, so only a few are made at once.
    const size_t batch = std::min<size_t>((size_t)std::max(1, omp_get_max_threads()), 4);
    write_in_order(out, paths.size(), batch, [&](size_t k, string& text) {
        const vector<gbwt::node_type>& walk = path_walks[k];
        size_t bases = 0;
        for (gbwt::node_type step : walk) {
            bases += length(gbwt::Node::id(step));
        }
        const string name = PathMetadata::create_path_name(
            PathSense::HAPLOTYPE, sample, paths[k].contig, (size_t)paths[k].strand + 1,
            paths[k].phase_block, PathMetadata::NO_SUBRANGE);
        text.reserve(name.size() + 2 + bases + bases / fasta_line_length + 1);
        text += '>';
        text += name;
        text += '\n';
        // The walk's bases, broken into lines as they are appended.
        size_t column = 0;
        for (gbwt::node_type step : walk) {
            const string node = sequence(gbwt::Node::id(step), gbwt::Node::is_reverse(step));
            for (size_t done = 0; done < node.size();) {
                const size_t take = std::min(node.size() - done, fasta_line_length - column);
                text.append(node, done, take);
                done += take;
                column += take;
                if (column == fasta_line_length) {
                    text += '\n';
                    column = 0;
                }
            }
        }
        if (column > 0) {
            text += '\n';
        }
    });
}

void OutputGraph::write_translation(ostream& out) const {
    for (const auto& [id, pieces] : pieces_of) {
        out << id << "\t";
        for (size_t k = 0; k < pieces.size(); ++k) {
            out << (k > 0 ? "," : "") << pieces[k];
        }
        out << "\n";
    }
}

bool place_on_walk(const Alignment& forward, int64_t shift, const vector<gbwt::node_type>& walk,
                   const function<string(nid_t, bool)>& sequence, Alignment& out) {
    // The bases of the walk, and where each step starts.
    vector<size_t> starts{0};
    string bases;
    for (gbwt::node_type step : walk) {
        bases += sequence(gbwt::Node::id(step), gbwt::Node::is_reverse(step));
        starts.push_back(bases.size());
    }
    out = forward;
    Path& path = *out.mutable_path();
    path.clear_mapping();
    Mapping* mapping = nullptr;
    size_t step = 0;
    size_t read_at = 0;
    // Start a mapping on the step that holds walk offset `at`, or on the one that ends there
    // where `at` is past the last base.
    auto mapping_at = [&](size_t at) -> Mapping* {
        size_t found = (size_t)(std::upper_bound(starts.begin(), starts.end(), at) - starts.begin()) - 1;
        found = std::min(found, walk.size() - 1);
        if (mapping == nullptr || found != step) {
            step = found;
            mapping = path.add_mapping();
            mapping->mutable_position()->set_node_id(gbwt::Node::id(walk[step]));
            mapping->mutable_position()->set_is_reverse(gbwt::Node::is_reverse(walk[step]));
            mapping->mutable_position()->set_offset((int64_t)(at - starts[step]));
            mapping->set_rank(path.mapping_size());
        }
        return mapping;
    };
    for (const Mapping& source : forward.path().mapping()) {
        const int64_t on = (source.position().node_id() - 1) * (int64_t)RealignedReads::node_length
                           + source.position().offset() + shift;
        int64_t at = on;
        for (const Edit& edit : source.edit()) {
            if (at < 0 || at + edit.from_length() > (int64_t)bases.size() || walk.empty()) {
                return false;
            }
            if (edit.from_length() == 0) {
                *mapping_at((size_t)at)->add_edit() = edit;
            }
            // An edit over several steps is cut at their starts.
            for (int64_t done = 0; done < edit.from_length();) {
                Mapping* into = mapping_at((size_t)(at + done));
                const int64_t take = std::min<int64_t>(edit.from_length() - done,
                                                       (int64_t)starts[step + 1] - (at + done));
                Edit* part = into->add_edit();
                part->set_from_length((int32_t)take);
                if (edit.to_length() == edit.from_length()) {
                    part->set_to_length((int32_t)take);
                    if (!edit.sequence().empty()) {
                        part->set_sequence(edit.sequence().substr((size_t)done, (size_t)take));
                        // A substitution must differ from the path's base, which then is not the
                        // allele's there.
                        for (int64_t k = 0; k < take; ++k) {
                            if (part->sequence()[(size_t)k] == bases[(size_t)(at + done + k)]) {
                                return false;
                            }
                        }
                    } else if (forward.sequence().compare(read_at + (size_t)done, (size_t)take, bases,
                                                          (size_t)(at + done), (size_t)take) != 0) {
                        return false;
                    }
                } else if (done == 0) {
                    part->set_to_length(edit.to_length());
                    part->set_sequence(edit.sequence());
                }
                done += take;
            }
            at += edit.from_length();
            read_at += (size_t)edit.to_length();
        }
    }
    return path.mapping_size() > 0;
}

GafCounts write_gaf(const string& in, const string& out, const OutputGraph& graph,
                    const vector<CalledPath>& paths, const vector<RebuiltSiteReads>& rebuilt,
                    const function<optional<pair<int, size_t>>(string_view)>& strand_of,
                    bool split, bool check) {
    GafCounts counts;
    auto output_sequence = [&](nid_t id, bool reverse) { return graph.sequence(id, reverse); };
    auto output_length = [&](nid_t id) { return graph.length(id); };
    // The alignment of each read to be moved, put on the output graph, and the read bases it
    // aligns, by read name.
    map<string, Alignment> moved;
    map<string, size_t> aligned_bases;
    for (const RebuiltSiteReads& site : rebuilt) {
        // The called path of the site's strand that crosses it, and where its start bound node
        // begins on the path.
        optional<pair<size_t, size_t>> found;
        for (size_t k = 0; k < paths.size() && !found; ++k) {
            if (paths[k].strand != site.strand) {
                continue;
            }
            size_t offset = 0;
            optional<size_t> start;
            for (const CalledPath::Step& step : paths[k].steps) {
                if (step.node == site.start && !start) {
                    start = offset;
                } else if (step.node == site.end && start) {
                    found = make_pair(k, *start);
                    break;
                }
                offset += (step.changed ? step.bases.size() : graph.length(gbwt::Node::id(step.node)))
                          + step.after.size();
            }
        }
        if (!found) {
            counts.not_moved += site.reads->by_read.size();
            continue;
        }
        const vector<gbwt::node_type>& walk = graph.walks()[found->first];
        const int64_t shift = (int64_t)found->second - (int64_t)site.reads->site_from;
        for (const auto& [name, record] : site.reads->by_read) {
            const optional<pair<int, size_t>> strand = strand_of(name);
            if (!strand || strand->first != site.strand || moved.contains(name)) {
                continue;
            }
            Alignment forward = record;
            const bool backward = record.path().mapping_size() > 0
                                  && record.path().mapping(0).position().is_reverse();
            if (backward) {
                const size_t total = site.reads->length;
                forward = reverse_complement_alignment(record, [&](nid_t id) {
                    const size_t begin = (size_t)(id - 1) * RealignedReads::node_length;
                    return (int64_t)std::min(RealignedReads::node_length,
                                             total > begin ? total - begin : 0);
                });
            }
            Alignment on_walk;
            if (!place_on_walk(forward, shift, walk, output_sequence, on_walk)) {
                ++counts.not_moved;
                continue;
            }
            moved[name] = backward ? reverse_complement_alignment(on_walk, [&](nid_t id) {
                return (int64_t)graph.length(id);
            }) : on_walk;
            aligned_bases[name] = (size_t)alignment_to_length(record);
        }
    }
    // A read is moved only where the GAF has one record of it.
    auto each_line = [&](const function<void(string&)>& visit) {
        BGZF* file = bgzf_open(in.c_str(), "r");
        if (file == nullptr) {
            throw std::runtime_error("cannot read " + in);
        }
        // A BGZF file cut short between two blocks lacks only the empty block that ends it.
        bool whole = bgzf_compression(file) != bgzf || bgzf_check_EOF(file) != 0;
        kstring_t line{0, 0, nullptr};
        int got = 0;
        while (whole && (got = bgzf_getline(file, '\n', &line)) >= 0) {
            string text(line.s, line.l);
            visit(text);
        }
        free(line.s);
        // -1 is the end of the file, and anything less an error.
        whole = whole && got == -1;
        bgzf_close(file);
        if (!whole) {
            throw std::runtime_error("cannot read " + in + " to its end: it is truncated or damaged");
        }
    };
    if (!moved.empty()) {
        map<string, size_t> records_of;
        each_line([&](const string& text) {
            const string name = text.substr(0, text.find('\t'));
            if (moved.contains(name)) {
                ++records_of[name];
            }
        });
        std::erase_if(moved, [&](const auto& read) {
            const bool keep = records_of[read.first] == 1;
            counts.not_moved += (size_t)!keep;
            return !keep;
        });
    }
    BGZF* written = bgzf_open(out.c_str(), "w");
    if (written == nullptr) {
        throw_cannot_write(out);
    }
    bgzf_mt(written, std::max(1, omp_get_max_threads()), 256);
    auto put = [&](const string& text) {
        if (bgzf_write(written, text.data(), text.size()) < 0) {
            throw std::runtime_error("cannot write " + out);
        }
    };
    unordered_set<string> done;
    each_line([&](string& text) {
        if (text.empty() || text[0] == '@') {
            put(text + "\n");
            return;
        }
        ++counts.records;
        const string name = text.substr(0, text.find('\t'));
        const optional<pair<int, size_t>> strand = strand_of(name);
        const string tags = strand ? "\tHP:i:" + to_string(strand->first + 1) + "\tPS:i:"
                                         + to_string(strand->second)
                                   : string();
        counts.tagged += (size_t)strand.has_value();
        if (const auto found = moved.find(name); found != moved.end()) {
            if (done.insert(name).second) {
                ++counts.moved_reads;
                const Alignment& aln = found->second;
                stringstream record;
                record << vg::io::alignment_to_gaf(output_length, output_sequence, aln);
                put(record.str() + tags + "\n");
                ++counts.moved_records;
                if (check) {
                    // Each mapping is on a node of the output graph, within its bases, and the
                    // record aligns as many read bases as the alignment to the allele.
                    bool fits = aln.path().mapping_size() > 0;
                    for (const Mapping& mapping : aln.path().mapping()) {
                        const nid_t id = mapping.position().node_id();
                        fits = fits && graph.has_node(id)
                               && (size_t)(mapping.position().offset() + mapping_from_length(mapping)) <= graph.length(id);
                    }
                    if (!fits || alignment_to_length(aln) != aligned_bases.at(name)) {
                        ++counts.check_failed;
                    }
                }
            }
            return;
        }
        if (split) {
            // Give the record's walk in the output nodes, dropping pieces it does not reach.
            vector<string> field = split_delims_keep_empty(text, "\t");
            if (field.size() > 8 && !field[5].empty() && (field[5][0] == '>' || field[5][0] == '<')) {
                vector<gbwt::node_type> walk;
                for (size_t at = 0; at < field[5].size();) {
                    const size_t next = field[5].find_first_of("<>", at + 1);
                    const nid_t id = std::stoll(field[5].substr(at + 1, next - at - 1));
                    graph.translate(gbwt::Node::encode(id, field[5][at] == '<'), walk);
                    at = next == string::npos ? field[5].size() : next;
                }
                size_t start = std::stoull(field[7]);
                size_t end = std::stoull(field[8]);
                size_t total = 0;
                for (gbwt::node_type step : walk) {
                    total += graph.length(gbwt::Node::id(step));
                }
                while (walk.size() > 1 && graph.length(gbwt::Node::id(walk.front())) <= start) {
                    const size_t gone = graph.length(gbwt::Node::id(walk.front()));
                    start -= gone;
                    end -= gone;
                    total -= gone;
                    walk.erase(walk.begin());
                }
                while (walk.size() > 1 && total - graph.length(gbwt::Node::id(walk.back())) >= end) {
                    total -= graph.length(gbwt::Node::id(walk.back()));
                    walk.pop_back();
                }
                field[5].clear();
                for (gbwt::node_type step : walk) {
                    field[5] += (gbwt::Node::is_reverse(step) ? "<" : ">") + to_string(gbwt::Node::id(step));
                }
                field[6] = to_string(total);
                field[7] = to_string(start);
                field[8] = to_string(end);
                text = join_delim(field, '\t');
            }
        }
        put(text + tags + "\n");
    });
    if (bgzf_close(written) != 0) {
        throw std::runtime_error("cannot write " + out);
    }
    return counts;
}

size_t run_to_reference_ends(const PathHandleGraph& graph, const ReferencePathTable& ref_paths,
                             vector<CalledPath>& paths) {
    // The reference paths of each contig, named as the records name it.
    map<string, vector<path_handle_t>> references;
    graph.for_each_path_handle([&](const path_handle_t& path) {
        const string name = graph.get_path_name(path);
        if (ref_paths.contains(name)) {
            references[record_contig(name).first].push_back(path);
        }
    });
    // The first and the last path of each strand of each contig.
    map<pair<string, int>, pair<size_t, size_t>> ends;
    for (size_t k = 0; k < paths.size(); ++k) {
        auto [found, added] = ends.try_emplace(make_pair(paths[k].contig, paths[k].strand), k, k);
        found->second.second = k;
    }
    size_t not_extended = 0;
    for (const auto& [contig_strand, first_last] : ends) {
        const auto found = references.find(contig_strand.first);
        if (found == references.end() || found->second.size() != 1) {
            // No reference path, or more than one, so no single pair of ends.
            not_extended += 2;
            continue;
        }
        const path_handle_t reference = found->second.front();
        // The step of the reference path on the node of a path's step, where the reference visits
        // the node once and the path visits it forward.
        auto reference_step = [&](const CalledPath::Step& step) -> optional<step_handle_t> {
            if (gbwt::Node::is_reverse(step.node)) {
                return std::nullopt;
            }
            optional<step_handle_t> visit;
            size_t visits = 0;
            graph.for_each_step_on_handle(graph.get_handle(gbwt::Node::id(step.node)),
                                          [&](const step_handle_t& on) {
                                              if (graph.get_path_handle_of_step(on) == reference) {
                                                  ++visits;
                                                  visit = on;
                                              }
                                          });
            if (visits != 1 || graph.get_is_reverse(graph.get_handle_of_step(*visit))) {
                return std::nullopt;
            }
            return visit;
        };
        auto as_step = [&](const step_handle_t& on) {
            const handle_t handle = graph.get_handle_of_step(on);
            return CalledPath::Step{
                .node = gbwt::Node::encode(graph.get_id(handle), graph.get_is_reverse(handle))};
        };
        CalledPath& first = paths[first_last.first];
        if (const optional<step_handle_t> at = reference_step(first.steps.front())) {
            vector<CalledPath::Step> before;
            for (step_handle_t on = graph.path_begin(reference); on != *at; on = graph.get_next_step(on)) {
                before.push_back(as_step(on));
            }
            first.steps.insert(first.steps.begin(), before.begin(), before.end());
        } else {
            ++not_extended;
        }
        CalledPath& last = paths[first_last.second];
        if (const optional<step_handle_t> at = reference_step(last.steps.back())) {
            for (step_handle_t on = graph.get_next_step(*at); on != graph.path_end(reference);
                 on = graph.get_next_step(on)) {
                last.steps.push_back(as_step(on));
            }
        } else {
            ++not_extended;
        }
    }
    return not_extended;
}

string bases_between_bounds(const vector<string>& steps, const string& start_node,
                            const string& end_node) {
    string bases;
    if (steps.size() < 2) {
        return bases;
    }
    if (steps.front().compare(0, start_node.size(), start_node) == 0) {
        bases += steps.front().substr(std::min(start_node.size(), steps.front().size()));
    }
    for (size_t k = 1; k + 1 < steps.size(); ++k) {
        bases += steps[k];
    }
    const string& last = steps.back();
    if (last.size() >= end_node.size()
        && last.compare(last.size() - end_node.size(), end_node.size(), end_node) == 0) {
        bases += last.substr(0, last.size() - end_node.size());
    }
    return bases;
}

vector<string> check_graph_out(const OutputGraph& graph, const vector<CalledPath>& paths,
                               const HandleGraph& input, const vector<StrandAcross>& across,
                               size_t& compared) {
    vector<string> failures;
    compared = 0;
    for (size_t k = 0; k < paths.size(); ++k) {
        const CalledPath& path = paths[k];
        // The output graph's bases along the path, and where each step of the path starts and
        // ends in them.
        string spelled;
        for (gbwt::node_type step : graph.walks()[k]) {
            spelled += graph.sequence(gbwt::Node::id(step), gbwt::Node::is_reverse(step));
        }
        vector<size_t> begin;
        vector<size_t> end;
        unordered_map<gbwt::node_type, size_t> first_step;
        size_t at = 0;
        for (size_t i = 0; i < path.steps.size(); ++i) {
            begin.push_back(at);
            at += step_bases(input, path.steps[i]).size();
            end.push_back(at);
            at += path.steps[i].after.size();
            first_step.try_emplace(path.steps[i].node, i);
        }
        for (const StrandAcross& site : across) {
            const optional<string>& strand = site.strands[path.strand];
            if (!strand) {
                continue;
            }
            for (const bool backward : {false, true}) {
                const gbwt::node_type from = backward ? gbwt::Node::reverse(site.end) : site.start;
                const gbwt::node_type to = backward ? gbwt::Node::reverse(site.start) : site.end;
                const auto found = first_step.find(from);
                if (found == first_step.end()) {
                    continue;
                }
                size_t j = found->second + 1;
                while (j < path.steps.size() && path.steps[j].node != to) {
                    ++j;
                }
                if (j == path.steps.size()) {
                    continue;
                }
                ++compared;
                const size_t i = found->second;
                if (spelled.compare(end[i], begin[j] - end[i], backward ? reverse_complement(*strand) : *strand) != 0) {
                    failures.push_back(path.contig + " strand " + to_string(path.strand) + " PS "
                                       + to_string(path.phase_set) + ": the path does not spell the strand between "
                                       + to_string(gbwt::Node::id(site.start)) + " and "
                                       + to_string(gbwt::Node::id(site.end)));
                }
                break;
            }
        }
    }
    return failures;
}

}
