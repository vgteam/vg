#include "gfa.hpp"
#include "utility.hpp"
#include "path.hpp"
#include "../artifacts/ordered_parallel_output.hpp"
#include <sstream>

#include <gbwtgraph/utils.h>

namespace vg {

using namespace std;

/// The parts of the GFA W line for a path that depend on that path alone. The
/// start and end offsets of the line are left out, because they can depend on
/// the W lines written before it.
struct GFAWalk {
    /// The walk field: each visit as `>id` or `<id`.
    string visits;
    /// The length of the sequence in bp.
    size_t length = 0;
};

/// Determine if a path should be written as a GFA W line or a GFA P line.
static bool should_write_as_w_line(const PathHandleGraph* graph, path_handle_t path_handle);

/// Return the walk field of the W line for a path, and the length of the path.
static GFAWalk build_walk(const PathHandleGraph* graph, path_handle_t path_handle);

/// Write the W line for a path, given its walk field.
///
/// GFA has no field for the phase block. A path with a phase block and no
/// subrange starts at the larger of its phase block number and the end of the
/// previous such path on its sample, haplotype and contig. fake_subrange_end
/// holds those ends, so the offsets depend on the order of the calls. Exit if
/// a path with a subrange follows such a path.
static void write_w_line(
    const PathHandleGraph* graph, ostream& out, path_handle_t path_handle, const GFAWalk& walk,
    unordered_map<tuple<string, int64_t, string>, size_t>& fake_subrange_end
);

void graph_to_gfa(
    const PathHandleGraph* graph, ostream& out,
    const set<string>& rgfa_paths, bool include_rgfa_paths,
    bool use_w_lines, size_t threads
) {
    // TODO: Support sorting nodes, paths, and/or edges for canonical output
    // TODO: Use a NamedNodeBackTranslation (or forward translation?) to properly round-trip GFA that has had to be chopped.

    write_gfa_header(graph, out, rgfa_paths, include_rgfa_paths);
    write_gfa_nodes(graph, out, rgfa_paths);
    write_gfa_edges(graph, out);
    write_gfa_paths(graph, out, rgfa_paths, include_rgfa_paths, use_w_lines, threads);
}

/// Return the samples of the reference paths that will be written as P or W
/// lines. A reference path named in rgfa_paths is written only as rGFA tags,
/// unless include_rgfa_paths is set.
static gbwtgraph::sample_name_set reference_samples_for_gfa(
    const PathHandleGraph* graph,
    const set<string>& rgfa_paths, bool include_rgfa_paths
) {
    gbwtgraph::sample_name_set reference_samples;
    graph->for_each_path_matching({PathSense::REFERENCE}, {}, {}, [&](const path_handle_t& h) {
            if (!rgfa_paths.count(graph->get_path_name(h)) || include_rgfa_paths) {
                reference_samples.insert(graph->get_sample_name(h));
            }
        });
    return reference_samples;
}

void write_gfa_header(const PathHandleGraph* graph, ostream& out, const set<string>& rgfa_paths, bool include_rgfa_paths) {
    gbwtgraph::sample_name_set reference_samples = reference_samples_for_gfa(graph, rgfa_paths, include_rgfa_paths);
    
    // Start with the header for a GFA version 1.1 file
    out << "H\tVN:Z:1.1";
    if (!reference_samples.empty()) {
        // Include a reference sample name tag if we have reference paths.
        out << "\t" << gbwtgraph::REFERENCE_SAMPLE_LIST_GFA_TAG << ":Z:" << gbwtgraph::compose_reference_samples_tag(reference_samples);
    }
    out << "\n";
}

/// Map each node that a path named in rgfa_paths visits to that path and the
/// offset of the node on it. If several of the paths visit a node, the first
/// path in name order wins.
/// Throws std::runtime_error if one of the paths visits a node in reverse
/// orientation, because rGFA tags describe only forward visits.
static unordered_map<nid_t, pair<path_handle_t, size_t>> rgfa_node_offsets(
    const PathHandleGraph* graph, const set<string>& rgfa_paths
) {
    // TODO: Support non-zero ranks.
    unordered_map<nid_t, pair<path_handle_t, size_t>> node_offsets;
    for (const string& path_name : rgfa_paths) {
        path_handle_t path_handle = graph->get_path_handle(path_name);
        size_t offset = 0;
        graph->for_each_step_in_path(path_handle, [&](step_handle_t step_handle) {
                handle_t handle = graph->get_handle_of_step(step_handle);
                nid_t node_id = graph->get_id(handle);
                if (graph->get_is_reverse(handle)) {
                    stringstream ss;
                    ss << "error [gfa]: unable to write rGFA tags for path " << path_name << " because node "
                       << node_id << " is traversed on its reverse strand.  rGFA only supports the forward strand." << endl;
                    throw runtime_error(ss.str());
                }
                if (node_offsets.count(node_id)) {
                    cerr << "warning [gfa]: multiple selected rgfa paths found on node " << node_id << ": keeping tags for "
                         << graph->get_path_name(node_offsets[node_id].first) << " and ignoring those for " << path_name << endl;
                } else {
                    node_offsets[node_id] = make_pair(path_handle, offset);
                }
                offset += graph->get_length(handle);
            });
    }
    return node_offsets;
}

void write_gfa_nodes(const PathHandleGraph* graph, ostream& out, const set<string>& rgfa_paths) {
    unordered_map<nid_t, pair<path_handle_t, size_t>> node_offsets = rgfa_node_offsets(graph, rgfa_paths);
  
    graph->for_each_handle([&](const handle_t& h) {
        out << "S\t";
        nid_t node_id = graph->get_id(h);
        out << node_id << "\t";
        out << graph->get_sequence(h);
        auto it = node_offsets.find(node_id);
        if (it != node_offsets.end()) {
            // add rGFA tags
            out << "\t" << "SN:Z:" << graph->get_path_name(it->second.first)
                << "\t" << "SO:i:" << it->second.second
                << "\t" << "SR:i:0"; // todo: support non-zero ranks?
        }
        out << "\n"; // Writing `std::endl` would flush the buffer.
        return true;
    });
}

void write_gfa_edges(const HandleGraph* graph, ostream& out) {
    graph->for_each_edge([&](const edge_t& h) {
        
        nid_t from_id = graph->get_id(h.first);
        bool from_is_reverse = graph->get_is_reverse(h.first);
        nid_t to_id = graph->get_id(h.second);
        bool to_is_reverse = graph->get_is_reverse(h.second);
    
        if (from_is_reverse && (to_is_reverse || to_id < from_id)) {
            // Canonicalize edges to be + orientation first if possible, and
            // then low-ID to high-ID if possible, for testability. This edge
            // needs to flip.
            
            // Swap the nodes
            std::swap(from_id, to_id);
            // Swap the orientations
            std::swap(from_is_reverse, to_is_reverse);
            // Reverse the orientations
            from_is_reverse = !from_is_reverse;
            to_is_reverse = !to_is_reverse;
        }
        
        out << "L\t" << from_id << "\t" << (from_is_reverse ? '-' : '+')
            << "\t" << to_id << "\t" << (to_is_reverse ? '-' : '+') << "\t0M\n"; // Writing `std::endl` would flush the buffer.
        return true;
    }, false);
}

/// Return all paths in the graph, sorted by name. Paths whose names differ
/// only in the subrange are sorted by the subrange, compared as numbers.
static vector<path_handle_t> paths_sorted_by_name(const PathHandleGraph* graph) {
    vector<path_handle_t> path_handles;
    graph->for_each_path_matching(nullptr, nullptr, nullptr, [&](const path_handle_t& h) {
            path_handles.push_back(h);
        });
    std::sort(path_handles.begin(), path_handles.end(), [&](const path_handle_t& p1, const path_handle_t& p2) {
            string n1 = graph->get_path_name(p1);
            string n2 = graph->get_path_name(p2);
            subrange_t subrange1;
            subrange_t subrange2;
            n1 = Paths::strip_subrange(n1, &subrange1);
            n2 = Paths::strip_subrange(n2, &subrange2);
            if (n1 < n2) {
                return true;
            } else if (n1 == n2) {
                return subrange1 < subrange2;
            }
            return false;
        });
    return path_handles;
}

/// Build the P line for a path.
static string build_p_line(const PathHandleGraph* graph, path_handle_t path_handle) {
    string line = "P\t";
    line += graph->get_path_name(path_handle);
    line += '\t';

    bool first = true;
    graph->for_each_step_in_path(path_handle, [&](const step_handle_t& ph) {
        handle_t step_handle = graph->get_handle_of_step(ph);

        if (!first) {
            line += ',';
        }
        line += std::to_string(graph->get_id(step_handle));
        line += (graph->get_is_reverse(step_handle) ? '-' : '+');
        first = false;
        return true;
    });

    line += "\t*\n";
    return line;
}

/// The batch cost limit per thread for build_and_write_in_order(), in path
/// steps. The lines of 10 million steps take about 100 to 200 MB.
constexpr size_t PATH_STEPS_PER_THREAD_IN_BATCH = 10 * 1000 * 1000;

/// Build an Item for each path with build(path), and pass the items to
/// write(path, item) in the order of the paths. An Item is a GFA line or a
/// part of one.
template<class Item, class Build, class Write>
static void build_and_write_paths_in_order(
    const PathHandleGraph* graph, const vector<path_handle_t>& paths, size_t threads,
    const Build& build, const Write& write
) {
    // The cost of a path is its steps plus one, so that empty paths count too.
    build_and_write_in_order<Item>(
        paths.size(), threads, PATH_STEPS_PER_THREAD_IN_BATCH,
        [&](size_t i) {
            return graph->get_step_count(paths[i]) + 1;
        },
        [&](size_t i) {
            return build(paths[i]);
        },
        [&](size_t i, const Item& item) {
            write(paths[i], item);
        }
    );
}

void write_gfa_paths(
    const PathHandleGraph* graph, ostream& out,
    const set<string>& rgfa_paths, bool include_rgfa_paths,
    bool use_w_lines, size_t threads
) {
    gbwtgraph::sample_name_set reference_samples = reference_samples_for_gfa(graph, rgfa_paths, include_rgfa_paths);
    vector<path_handle_t> path_handles = paths_sorted_by_name(graph);

    vector<path_handle_t> p_line_paths;
    vector<path_handle_t> w_line_paths;
    for (const path_handle_t& h : path_handles) {
        auto path_name = graph->get_path_name(h);
        if (include_rgfa_paths || !rgfa_paths.count(path_name)) {
            if (graph->get_sense(h) != PathSense::REFERENCE && reference_samples.count(graph->get_sample_name(h))) {
                // We have a mix of reference and non-reference paths on the same sample which GFA can't handle.
                cerr << "warning [gfa]: path " << path_name << " will be interpreted as reference sense "
                     << "because reference paths exist on its sample" << endl;
            }

            if (use_w_lines && should_write_as_w_line(graph, h)) {
                w_line_paths.push_back(h);
            } else {
                p_line_paths.push_back(h);
            }
        }
    }

    // Paths as P-lines
    build_and_write_paths_in_order<string>(
        graph, p_line_paths, threads,
        [&](path_handle_t h) {
            return build_p_line(graph, h);
        },
        [&](path_handle_t, const string& line) {
            out << line;
        }
    );

    // Paths as W-lines
    {
        unordered_map<tuple<string, int64_t, string>, size_t> fake_subrange_end;
        build_and_write_paths_in_order<GFAWalk>(
            graph, w_line_paths, threads,
            [&](path_handle_t h) {
                return build_walk(graph, h);
            },
            [&](path_handle_t h, const GFAWalk& walk) {
                write_w_line(graph, out, h, walk, fake_subrange_end);
            }
        );
    }
}

bool should_write_as_w_line(const PathHandleGraph* graph, path_handle_t path_handle) {
    if (graph->get_sense(path_handle) == PathSense::GENERIC) {
        // Generic paths can't be W lines.
        return false;
    }

    auto phase_block = graph->get_phase_block(path_handle);
    if (phase_block != 0 && phase_block != PathMetadata::NO_PHASE_BLOCK) {
        // We can't represent nonzero phase blocks in W lines in a way that round-trips, so make them P lines.
        return false;
    }
    
    return true;
}

GFAWalk build_walk(const PathHandleGraph* graph, path_handle_t path_handle) {
    GFAWalk walk;
    graph->for_each_step_in_path(path_handle, [&](step_handle_t step_handle) {
            handle_t handle = graph->get_handle_of_step(step_handle);
            walk.visits += (graph->get_is_reverse(handle) ? '<' : '>');
            walk.visits += std::to_string(graph->get_id(handle));
            walk.length += graph->get_length(handle);
        });
    return walk;
}

void write_w_line(
    const PathHandleGraph* graph, ostream& out, path_handle_t path_handle, const GFAWalk& walk,
    unordered_map<tuple<string, int64_t, string>, size_t>& fake_subrange_end
) {
    // Extract the path metadata
    string sample = graph->get_sample_name(path_handle);
    string contig = graph->get_locus_name(path_handle);
    int64_t hap_index = graph->get_haplotype(path_handle);
    int64_t phase_block = graph->get_phase_block(path_handle);
    auto subrange = graph->get_subrange(path_handle);
    size_t start_offset = 0;
    size_t end_offset = 0;
    if (subrange != PathMetadata::NO_SUBRANGE) {
        start_offset = subrange.first;
        if (subrange.second != PathMetadata::NO_END_POSITION) {
            end_offset = subrange.second;
        }
    }
    
    if (sample == PathMetadata::NO_SAMPLE_NAME) {
        // Represent an elided sample name with "*";
        sample = "*";
    }
    
    if (hap_index == PathMetadata::NO_HAPLOTYPE) {
        // No haplotype is actually assigned here.
        // We probably won't have paths with it assigned and not assigned but
        // the same sample and contig, so assign it 0 and make the sample
        // haploid.
        // TODO: check for collisions somehow?
        hap_index = 0;
    }
     
    size_t path_length = walk.length;

    if (end_offset != 0 && start_offset + path_length != end_offset) {
        cerr << "[gfa] warning: incorrect end offset (" << end_offset << ") extracted from from path name " << graph->get_path_name(path_handle)
             << ", using " << (start_offset + path_length) << " instead" << endl;
    }

    auto key = std::tuple<string, int64_t, string>(sample, hap_index, contig);
    auto found = fake_subrange_end.find(key);
    if (found != fake_subrange_end.end() && subrange != PathMetadata::NO_SUBRANGE) {
        // TODO: Work out a way to support phase blocks and subranges at the same time.
        cerr << "[gfa] error: cannot write multiple phase blocks on a sample, haplotyope, and contig in GFA format"
             << " when paths already have subranges. Fix path " << graph->get_path_name(path_handle) << endl;
        exit(1);
    }

    if (subrange == PathMetadata::NO_SUBRANGE && phase_block != PathMetadata::NO_PHASE_BLOCK) {
        // If phase blocks are big numbers that came from coordinates, and we
        // can, we want to just pass them through in the GFA offset position.
        start_offset = phase_block;

        if (found != fake_subrange_end.end()) {
            // But also we might need to come after an existing allocation of space in the fake path coordinates
            // Budge us to after the last thing and budge the cursor to after us.
            // TODO: GBWTGraph algorithm just uses phase block number as start
            // position so it can round trip. Settle on a way to round trip the
            // small phase block numbers somehow?
            // TODO: Are we sure we'll always visit the paths in order?
            start_offset = std::max(start_offset, found->second);
        }
        
    }

    out << "W\t" << sample << "\t" << hap_index << "\t" << contig << "\t" << start_offset << "\t" << (start_offset + path_length) << "\t";
    out << walk.visits << "\n";

    if (subrange == PathMetadata::NO_SUBRANGE && phase_block != PathMetadata::NO_PHASE_BLOCK) {
        // Record back the space used in the fake coordinates
        if (found == fake_subrange_end.end()) {
            fake_subrange_end.emplace_hint(found, key, start_offset + path_length);
        } else {
            found->second = start_offset + path_length;
        }
    }
}

}
