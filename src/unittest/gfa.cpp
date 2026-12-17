#include "catch.hpp"
#include "../vg.hpp"
#include "../xg.hpp"
#include "../gfa.hpp"
#include "../algorithms/gfa_to_handle.hpp"

#include <bdsg/hash_graph.hpp>

#include <sstream>
#include <string>
#include <vector>

namespace vg {
namespace unittest {

using namespace std;

TEST_CASE("Can import a simple graph from GFA", "[gfa]") {
    const string graph_gfa = R"(H	VN:Z:1.0
S	1	G
L	1	+	2	+	0M
L	1	+	4	+	0M
S	2	T
L	2	+	3	+	0M
S	3	G
S	4	C
L	4	+	5	+	0M
S	5	C
L	5	+	2	+	0M
L	5	+	6	+	0M
S	6	T
L	6	+	3	+	0M
P	ref	1+,2+,3+	1M,1M,1M
P	path1	1+,4+,5+,2+	1M,1M,1M,1M
P	path2	1+,4+,5+,6+,3+	1M,1M,1M,1M,1M)";
        
    VG vg;
    stringstream in(graph_gfa);
    algorithms::gfa_to_path_handle_graph(in, &vg);
    REQUIRE(vg.is_valid());
    REQUIRE(vg.length() == 6);
}

TEST_CASE("Can import a simple graph from GFA with out of order lines and elided fields", "[gfa]") {
    const string graph_gfa = R"(H	VN:Z:1.0
S	1	G
L	5	+	6	+	0M
L	1	+	2	+	0M
P	path1	1+,4+,5+,2+	1M,1M,1M,1M
L	1	+	4	+	0M
L	2	+	3	+	0M
S	3	G
S	4	C
L	4	+	5	+	*
S	5	C
L	5	+	2	+	0M
S	6	T
L	6	+	3	+	0M
P	ref	1+,2+,3+	*
S	2	T
P	path2	1+,4+,5+,6+,3+	1M,1M,1M,1M,1M)";
        
    VG vg;
    stringstream in(graph_gfa);
    algorithms::gfa_to_path_handle_graph(in, &vg);
    REQUIRE(vg.is_valid());
    REQUIRE(vg.length() == 6);
}
   
TEST_CASE("Can import a slightly larger graph from GFA", "[gfa]") {
    const string graph_gfa = R"(H	VN:Z:0.1
S	1	A
L	1	+	2	+	0M
S	2	A
L	2	+	3	+	0M
L	2	+	11	+	0M
S	3	A
S	4	G
L	4	+	2	+	0M
L	4	+	8	+	0M
S	5	T
L	5	+	4	+	0M
L	5	+	7	+	0M
S	6	G
L	6	+	5	+	0M
S	7	A
L	7	+	8	+	0M
S	8	C
S	9	G
L	9	+	4	+	0M
S	10	C
L	10	+	5	+	0M
L	10	+	9	+	0M
S	11	A
L	11	+	12	+	0M
L	11	+	15	+	0M
S	12	G
L	12	+	13	+	0M
L	12	+	14	+	0M
S	13	A
S	14	A
S	15	A
L	15	+	14	+	0M
S	17	C
L	17	+	12	+	0M
S	16	G
L	16	+	11	+	0M
L	16	+	17	+	0M
P	ref	1+,2+,3+	1M,1M,1M
P	path1	6+,5+,4+,2+	1M,1M,1M,1M
P	path2	6+,5+,4+,2+,3+	1M,1M,1M,1M,1M
P	path3	2+,11+,12+,13+	1M,1M,1M,1M)";
        
    VG vg;
    stringstream in(graph_gfa);
    algorithms::gfa_to_path_handle_graph(in, &vg);
    REQUIRE(vg.is_valid());
    REQUIRE(vg.length() == 17);
}

TEST_CASE("Can import an even larger graph from GFA", "[gfa]") {
    const string graph_gfa = R"(H	VN:Z:0.1
S	1	A
L	1	+	2	+	0M
S	2	T
L	2	+	3	+	0M
L	2	+	20	+	0M
S	3	T
S	4	C
L	4	+	2	+	0M
L	4	+	13	+	0M
S	5	A
L	5	+	4	+	0M
S	6	C
L	6	+	7	+	0M
S	7	C
L	7	+	8	+	0M
L	7	+	9	+	0M
S	8	C
L	8	+	4	+	0M
L	8	+	10	+	0M
S	9	G
L	9	+	10	+	0M
S	10	G
S	11	A
L	11	+	8	+	0M
S	12	T
L	12	+	7	+	0M
L	12	+	11	+	0M
S	13	T
L	13	+	14	+	0M
L	13	+	16	+	0M
S	14	T
L	14	+	15	+	0M
L	14	+	17	+	0M
S	15	A
S	17	C
S	16	G
L	16	+	17	+	0M
S	19	T
L	19	+	13	+	0M
L	19	+	18	+	0M
S	18	C
L	18	+	14	+	0M
S	21	A
S	20	T
L	20	+	21	+	0M
L	20	+	29	+	0M
S	23	C
L	23	+	24	+	0M
L	23	+	25	+	0M
S	22	A
L	22	+	23	+	0M
S	25	G
L	25	+	26	+	0M
S	24	A
L	24	+	20	+	0M
L	24	+	26	+	0M
S	27	A
L	27	+	24	+	0M
S	26	A
S	29	T
L	29	+	30	+	0M
L	29	+	32	+	0M
S	28	G
L	28	+	23	+	0M
L	28	+	27	+	0M
S	31	A
S	30	C
L	30	+	31	+	0M
L	30	+	33	+	0M
S	34	G
L	34	+	30	+	0M
S	35	G
L	35	+	29	+	0M
L	35	+	34	+	0M
S	32	T
L	32	+	33	+	0M
S	33	G
P	ref	1+,2+,3+	1M,1M,1M)";
        
    VG vg;
    stringstream in(graph_gfa);
    algorithms::gfa_to_path_handle_graph(in, &vg);
    REQUIRE(vg.is_valid());
    REQUIRE(vg.length() == 35);
}


TEST_CASE("Can import paths in GFA 1.0 but rejects GFA 0.1 multiline paths", "[gfa]") {

    // Both these GFA files say the same thing.

    SECTION("Single-line paths work") {

    const string graph_gfa = R"(H	VN:Z:1.0
S	1	CAAATAAG
S	2	A
S	3	G
P	x	1+,3+	8M,1M
L	1	+	2	+	0M
L	1	+	3	+	0M)";


        VG vg;
        stringstream in(graph_gfa);
        algorithms::gfa_to_path_handle_graph(in, &vg);

        REQUIRE(vg.is_valid());

        REQUIRE(vg.node_count() == 3);
        REQUIRE(vg.edge_count() == 2);

        REQUIRE(vg.paths.has_path("x"));
        auto path = vg.paths.path("x");
        REQUIRE(path.mapping_size() == 2);

        REQUIRE(mapping_from_length(path.mapping(0)) == 8);
        REQUIRE(mapping_is_match(path.mapping(0)));
        REQUIRE(path.mapping(0).position().is_reverse() == false);

        REQUIRE(mapping_from_length(path.mapping(1)) == 1);
        REQUIRE(mapping_is_match(path.mapping(1)));
        REQUIRE(path.mapping(1).position().is_reverse() == false);

    }

    SECTION("Multi-line paths are rejected") {

    const string graph_gfa = R"(H	VN:Z:0.1
S	1	CAAATAAG
S	2	A
S	3	G
P	1	x	1	+	8M
P	3	x	2	+	1M
L	1	+	2	+	0M
L	1	+	3	+	0M)";

        bdsg::HashGraph graph;
        stringstream in(graph_gfa);
        REQUIRE_THROWS_AS(algorithms::gfa_to_path_handle_graph(in, &graph), algorithms::GFAFormatError);
    }
   
}

TEST_CASE("Can reject graphs that are missing nodes", "[gfa]") {

    const string graph_gfa = R"(H	VN:Z:1.0
S	1	CAAATAAG
S	3	G
L	1	+	2	+	0M
L	1	+	3	+	0M)";

    bdsg::HashGraph graph;
    stringstream in(graph_gfa);
    REQUIRE_THROWS_AS(algorithms::gfa_to_path_handle_graph(in, &graph), algorithms::GFAFormatError);

}

TEST_CASE("Can reject graphs that have duplicate nodes", "[gfa]") {

    const string graph_gfa = R"(H	VN:Z:1.0
S	1	CAAATAAG
S	2	A
S	3	G
L	1	+	2	+	0M
L	1	+	3	+	0M
S	1	GATTACA)";

    bdsg::HashGraph graph;
    stringstream in(graph_gfa);
    REQUIRE_THROWS_AS(algorithms::gfa_to_path_handle_graph(in, &graph), algorithms::GFAFormatError);

}

TEST_CASE("Can accept graphs that have duplicate paths by default", "[gfa]") {

    const string graph_gfa = R"(H	VN:Z:1.0
P	x	1+,3+	8M,1M
S	1	CAAATAAG
S	2	A
S	3	G
P	x	1+,3+	8M,1M
L	1	+	2	+	0M
L	1	+	3	+	0M)";

    bdsg::HashGraph graph;
    stringstream in(graph_gfa);
    algorithms::gfa_to_path_handle_graph(in, &graph);
    REQUIRE(graph.has_path("x"));
    // TODO: Expose the flag to require no duplicate paths
}

TEST_CASE("Can reject graphs that have conflicting paths and walks", "[gfa]") {

    const string graph_gfa = R"(H	VN:Z:1.0
S	1	CAAATAAG
S	2	A
S	3	G
P	sample1#0#x	1+,3+	8M,1M
W	sample1	0	x	*	* >1>3
L	1	+	2	+	0M
L	1	+	3	+	0M)";

    bdsg::HashGraph graph;
    stringstream in(graph_gfa);
    REQUIRE_THROWS_AS(algorithms::gfa_to_path_handle_graph(in, &graph), algorithms::GFAFormatError);

}

TEST_CASE("Can tolerate interesting GFA node IDs", "[gfa]") {

    SECTION("An inoffensive graph is accepted") {

        const string graph_gfa = R"(H	VN:Z:1.0
S	1	GATT
S	2	ACA
L	1	+	2	+	0M)";
        
        bdsg::HashGraph graph;
        stringstream in(graph_gfa);
        algorithms::gfa_to_path_handle_graph(in, &graph);
        
        REQUIRE(graph.get_node_count() == 2);
        // We assume IDs are assigned in file order
        handle_t h1 = graph.get_handle(1);
        handle_t h2 = graph.get_handle(2);
        REQUIRE(graph.get_sequence(h1) == "GATT");
        REQUIRE(graph.get_sequence(h2) == "ACA");
        REQUIRE(graph.has_edge(h1, h2));
    }

    SECTION("A graph that merges the ends of two nodes is rejected with GFAFormatError") {

        const string graph_gfa = R"(H	VN:Z:1.0
S	1	GATTAC
S	2	ATTACA
L	1	+	2	+	5M)";
        
        bdsg::HashGraph graph;
        stringstream in(graph_gfa);
        REQUIRE_THROWS_AS(algorithms::gfa_to_path_handle_graph(in, &graph), algorithms::GFAFormatError);
    }
    
    SECTION("A graph that uses a non-numerical identifier is OK") {

        const string graph_gfa = R"(H	VN:Z:1.0
S	1	GATT
S	Chana	ACA
L	1	+	Chana	+	0M)";
        
        bdsg::HashGraph graph;
        stringstream in(graph_gfa);
        algorithms::gfa_to_path_handle_graph(in, &graph);
        REQUIRE(graph.get_node_count() == 2);
        // We assume IDs are assigned in file order
        handle_t h1 = graph.get_handle(1);
        handle_t h2 = graph.get_handle(2);
        REQUIRE(graph.get_sequence(h1) == "GATT");
        REQUIRE(graph.get_sequence(h2) == "ACA");
        REQUIRE(graph.has_edge(h1, h2));
    }
    
    SECTION("A graph that uses a negative identifier is OK") {

        const string graph_gfa = R"(H	VN:Z:1.0
S	1	GATT
S	-2	ACA
L	1	+	-2	+	0M)";
        
        bdsg::HashGraph graph;
        stringstream in(graph_gfa);
        algorithms::gfa_to_path_handle_graph(in, &graph);
        REQUIRE(graph.get_node_count() == 2);
        // We assume IDs are assigned in file order
        handle_t h1 = graph.get_handle(1);
        handle_t h2 = graph.get_handle(2);
        REQUIRE(graph.get_sequence(h1) == "GATT");
        REQUIRE(graph.get_sequence(h2) == "ACA");
        REQUIRE(graph.has_edge(h1, h2));
    }
    
    SECTION("A graph that uses a zero identifier is OK") {

        const string graph_gfa = R"(H	VN:Z:1.0
S	1	GATT
S	0	ACA
L	1	+	0	+	0M)";
        
        bdsg::HashGraph graph;
        stringstream in(graph_gfa);
        algorithms::gfa_to_path_handle_graph(in, &graph);
        REQUIRE(graph.get_node_count() == 2);
        // We assume IDs are assigned in file order
        handle_t h1 = graph.get_handle(1);
        handle_t h2 = graph.get_handle(2);
        REQUIRE(graph.get_sequence(h1) == "GATT");
        REQUIRE(graph.get_sequence(h2) == "ACA");
        REQUIRE(graph.has_edge(h1, h2));
    }

}

TEST_CASE("Can import W lines from a GFA", "[gfa]") {

    const string graph_gfa = R"(H	VN:Z:1.0
W	GRCh38	0	chr2	*	*	>3<2<1
S	1	CAAATAAG
S	2	ATTACA
S	3	G
L	1	+	2	+	0M
L	1	+	3	-	0M
W	GRCh38	0	chr1	*	*	>1>2<3
W	GRCh38	0	chr3	0	6	>1>2<3
W	GRCh38	0	chr4	5	6	>3
W	GRCh38	0	chr5	99	*	>1>2<3
W	NA19239	1	chr1	0	8	>1
W	NA19239	1	chr1	14	15	<3
W	NA19239	2	chr1	*	*	>1>2<3
)";

    bdsg::HashGraph graph;
    stringstream in(graph_gfa);
    algorithms::gfa_to_path_handle_graph(in, &graph);
	
	// It should currently interpret all of these as haplotypes, and apply a
	// subrange if it is interesting.
    REQUIRE(graph.has_path("GRCh38#0#chr1#0"));
	REQUIRE(graph.has_path("GRCh38#0#chr2#0"));
	REQUIRE(graph.has_path("GRCh38#0#chr3#0"));
	REQUIRE(graph.has_path("GRCh38#0#chr4#0[5-6]"));
	REQUIRE(graph.has_path("GRCh38#0#chr5#0[99]"));
	REQUIRE(graph.has_path("NA19239#1#chr1#0"));
	REQUIRE(graph.has_path("NA19239#1#chr1#0[14-15]"));
	REQUIRE(graph.has_path("NA19239#2#chr1#0"));
}

TEST_CASE("Can import W lines from a GFA as haplotype, reference, or generic paths", "[gfa]") {

    const string graph_gfa = R"(H	VN:Z:1.0	RS:Z:GRCh38
S	1	CAAATAAG
S	2	ATTACA
S	3	G
L	1	+	2	+	0M
L	1	+	3	-	0M
W	GRCh37	0	chr1	*	*	>1>2<3
W	GRCh38	0	chr1	*	*	>1>2<3
W	*	0	chr1	*	*	>1>2<3
)";

    bdsg::HashGraph graph;
    stringstream in(graph_gfa);
    algorithms::gfa_to_path_handle_graph(in, &graph);
	
	REQUIRE(graph.has_path("GRCh37#0#chr1#0"));
	REQUIRE(graph.get_sense(graph.get_path_handle("GRCh37#0#chr1#0")) == PathSense::HAPLOTYPE);
    REQUIRE(graph.has_path("GRCh38#0#chr1"));
	REQUIRE(graph.get_sense(graph.get_path_handle("GRCh38#0#chr1")) == PathSense::REFERENCE);
	REQUIRE(graph.has_path("chr1"));
	REQUIRE(graph.get_sense(graph.get_path_handle("chr1")) == PathSense::GENERIC);
}

TEST_CASE("Can import PanSN P lines as haplotype, reference, or generic paths", "[gfa]") {

    const string graph_gfa = R"(H	VN:Z:1.0	RS:Z:GRCh38
S	1	CAAATAAG
S	2	ATTACA
S	3	G
L	1	+	2	+	0M
L	1	+	3	-	0M
P	GRCh37#0#chr1	1+,3+	8M,1M
P	GRCh38#0#chr1	1+,3+	8M,1M
P	chr1	1+,3+	8M,1M
)";

    bdsg::HashGraph graph;
    stringstream in(graph_gfa);
    algorithms::gfa_to_path_handle_graph(in, &graph);
	
	REQUIRE(graph.has_path("GRCh37#0#chr1#0"));
	REQUIRE(graph.get_sense(graph.get_path_handle("GRCh37#0#chr1#0")) == PathSense::HAPLOTYPE);
    REQUIRE(graph.has_path("GRCh38#0#chr1"));
	REQUIRE(graph.get_sense(graph.get_path_handle("GRCh38#0#chr1")) == PathSense::REFERENCE);
	REQUIRE(graph.has_path("chr1"));
	REQUIRE(graph.get_sense(graph.get_path_handle("chr1")) == PathSense::GENERIC);
}

/// Make a graph of nodes in a row, each joined to the next, with paths that
/// become P lines and paths that become W lines.
static bdsg::HashGraph make_graph_with_paths() {
    bdsg::HashGraph graph;
    vector<handle_t> nodes;
    for (size_t i = 0; i < 10; i++) {
        nodes.push_back(graph.create_handle(string(1 + i % 3, "ACGT"[i % 4])));
        if (i > 0) {
            graph.create_edge(nodes[i - 1], nodes[i]);
        }
    }

    // P lines: generic paths with 0 to 9 steps.
    for (size_t i = 0; i < 10; i++) {
        path_handle_t path = graph.create_path(PathSense::GENERIC, PathMetadata::NO_SAMPLE_NAME,
            "gene" + to_string(i), PathMetadata::NO_HAPLOTYPE, PathMetadata::NO_PHASE_BLOCK,
            PathMetadata::NO_SUBRANGE);
        for (size_t j = 0; j < i; j++) {
            graph.append_step(path, nodes[j]);
        }
    }

    // W line: a reference path over all nodes.
    path_handle_t reference = graph.create_path(PathSense::REFERENCE, "GRCh38", "chr1",
        PathMetadata::NO_HAPLOTYPE, PathMetadata::NO_PHASE_BLOCK, PathMetadata::NO_SUBRANGE);
    for (handle_t node : nodes) {
        graph.append_step(reference, node);
    }

    for (const string& sample : {"HG002", "HG003"}) {
        for (size_t haplotype = 1; haplotype <= 2; haplotype++) {
            // W line: a haplotype path over all nodes in reverse.
            path_handle_t walk = graph.create_path(PathSense::HAPLOTYPE, sample, "chr1",
                haplotype, 0, PathMetadata::NO_SUBRANGE);
            for (size_t j = nodes.size(); j > 0; j--) {
                graph.append_step(walk, graph.flip(nodes[j - 1]));
            }
            // P line: a haplotype path in a nonzero phase block.
            path_handle_t phased = graph.create_path(PathSense::HAPLOTYPE, sample, "chr2",
                haplotype, 1, PathMetadata::NO_SUBRANGE);
            for (size_t j = haplotype; j < haplotype + 4; j++) {
                graph.append_step(phased, nodes[j]);
            }
        }
    }

    return graph;
}

/// Write the paths of the graph as GFA lines and return them.
static string paths_as_gfa(const PathHandleGraph& graph, size_t threads, bool use_w_lines) {
    stringstream out;
    write_gfa_paths(&graph, out, {}, false, use_w_lines, threads);
    return out.str();
}

/// Return the number of lines of the given type, such as 'P' or 'W'.
static size_t count_lines(const string& gfa, char type) {
    size_t count = 0;
    stringstream in(gfa);
    string line;
    while (getline(in, line)) {
        if (!line.empty() && line[0] == type) {
            count++;
        }
    }
    return count;
}

TEST_CASE("Writing GFA paths with several threads gives the same lines as one thread", "[gfa][gfa_path_threads]") {
    bdsg::HashGraph graph = make_graph_with_paths();

    SECTION("With W lines") {
        string single = paths_as_gfa(graph, 1, true);
        // 10 generic and 4 phased paths, and the reference and 4 haplotypes.
        REQUIRE(count_lines(single, 'P') == 14);
        REQUIRE(count_lines(single, 'W') == 5);
        for (size_t threads : {2, 4}) {
            REQUIRE(paths_as_gfa(graph, threads, true) == single);
        }
    }

    SECTION("With P lines only") {
        string single = paths_as_gfa(graph, 1, false);
        REQUIRE(count_lines(single, 'P') == 19);
        for (size_t threads : {2, 4}) {
            REQUIRE(paths_as_gfa(graph, threads, false) == single);
        }
    }
}

}
}
