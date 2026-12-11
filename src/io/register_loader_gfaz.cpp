/**
 * \file register_loader_gfaz.cpp
 */

#include "register_loader_gfaz.hpp"

#include <GFAz/core/codec/serialization.hpp>
#include <GFAz/handlegraph_adapter/gfaz_handle_graph.hpp>
#include <vg/io/registry.hpp>

#include "../algorithms/gfaz_to_handle.hpp"
#include "../gfa.hpp"
#include "../handle.hpp"
#include "../log.hpp"

#include "save_handle_graph.hpp"

#include <cstdlib>
#include <iostream>

namespace vg {
namespace io {

using namespace std;
using namespace vg::io;

/// Report a GFAz input that cannot be loaded, and exit.
static void fail_to_load(const string& filename, const std::exception& e) {
    string source = (!filename.empty() && filename != "-") ? "file " + filename : "stream";
    logging::error("register_loader_gfaz") << "GFAZ " << source
                                           << " cannot be loaded: " << e.what() << endl;
}

/// Open a GFAz container as a GfazHandleGraph, GFAz's own read-only handle
/// graph, which answers graph queries from the compressed file contents and
/// is never converted to another graph type.
static void* file_backed_loader(istream& input, const string& filename) {
    try {
        gfaz::GfazHandleGraphOptions options;
        // Use vg's thread count instead of GFAz's own default.
        options.num_threads = -1;
        if (!filename.empty() && filename != "-") {
            // Loading by name also picks up a saved path index.
            return (void*) gfaz::GfazHandleGraph::load(filename, options).release();
        }
        return (void*) new gfaz::GfazHandleGraph(gfaz::deserialize_compressed_data(input), options);
    } catch (std::exception& e) {
        fail_to_load(filename, e);
    }
    // Not reached: fail_to_load() exits.
    return nullptr;
}

/// Decode a GFAz container into a GFAHandleGraph, which can be modified.
static void* convert_loader(istream& input, const string& filename) {
    GFAHandleGraph* gfa_graph = new GFAHandleGraph();
    try {
        algorithms::GFAzParser parser;
        algorithms::attach_parser(parser, &gfa_graph->gfa_id_space);
        algorithms::attach_parser(parser, gfa_graph);
        parser.parse(input);
        gfa_graph->gfa_id_space.invert_translation();
    } catch (std::exception& e) {
        fail_to_load(filename, e);
    }
    return (void*) gfa_graph;
}

void register_loader_gfaz() {

    std::uint32_t magic_number = gfaz::GFAZ_MAGIC;
    std::string magic_string(reinterpret_cast<char*>(&magic_number), sizeof(magic_number));

    // VG_GFAZ_CONVERT=1 is a debugging switch: every graph that is loaded
    // then comes from the converting loader, to tell whether a problem comes
    // from the file-backed graph or from the file. It is an environment
    // variable because loaders are registered before any options are parsed.
    const char* convert_env = getenv("VG_GFAZ_CONVERT");
    bool always_convert = convert_env != nullptr && string(convert_env) != "0";

    if (always_convert) {
        Registry::register_bare_loader_with_magic_and_filename<GFAHandleGraph, MutablePathDeletableHandleGraph, MutablePathMutableHandleGraph, MutableHandleGraph, PathHandleGraph, HandleGraph>("GFAZ", magic_string, convert_loader);
    } else {
        // Graph types that are only read get the file-backed graph.
        Registry::register_bare_loader_with_magic_and_filename<gfaz::GfazHandleGraph, PathPositionHandleGraph, PathHandleGraph, HandleGraph>("GFAZView", magic_string, file_backed_loader);
        // Graph types that can be modified need a graph that is converted.
        Registry::register_bare_loader_with_magic_and_filename<GFAHandleGraph, MutablePathDeletableHandleGraph, MutablePathMutableHandleGraph, MutableHandleGraph>("GFAZ", magic_string, convert_loader);
    }
}

}
}
