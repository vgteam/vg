/// \file minimizer_mapper.cpp
///  
/// unit tests for the minimizer mapper

#include <iostream>
#include "../io/json2graph.hpp"
#include <bdsg/hash_graph.hpp>
#include <vg/vg.pb.h>
#include "../minimizer_mapper.hpp"
#include "../build_index.hpp"
#include "../integrated_snarl_finder.hpp"
#include "../gbwt_extender.hpp"
#include "../gbwt_helper.hpp"
#include "xg.hpp"
#include "vg.hpp"
#include "catch.hpp"

namespace vg {
namespace unittest {

// We define a child class to expose protected stuff for testing
class TestMinimizerMapper : public MinimizerMapper {
public:
    TestMinimizerMapper(
        gbwtgraph::GBWTGraph gbwt_graph,
        gbwtgraph::DefaultMinimizerIndex minimizer_index,
        SnarlDistanceIndex* distance_index,
        PathPositionHandleGraph* handle_graph) 
        : MinimizerMapper(gbwt_graph, minimizer_index, distance_index, nullptr, handle_graph){};
    using MinimizerMapper::MinimizerMapper;
    using MinimizerMapper::Minimizer;
    using MinimizerMapper::fragment_length_distr;
    using MinimizerMapper::faster_cap;
    using MinimizerMapper::with_dagified_local_graph;
    using MinimizerMapper::longest_detectable_gap_in_range;
    using MinimizerMapper::align_sequence_between;
    using MinimizerMapper::align_sequence_between_consistently;
    using MinimizerMapper::connect_consistently;
    using MinimizerMapper::to_anchor;
    using MinimizerMapper::fix_dozeu_end_deletions;
    using MinimizerMapper::add_supplementary_chains;
    using MinimizerMapper::cumulative_cigar_scores;
    using MinimizerMapper::find_optimal_overlap_trim;
};

TEST_CASE("Fragment length distribution gets reasonable value", "[giraffe][mapping]") {

        vector<int64_t> distances { 27, 69, 76, 88, 107, 114, 119, 121, 124, 124, 125, 125, 125, 125, 126, 126, 126, 127, 127, 127, 127, 127, 127, 
            134, 134, 134, 134, 135, 135, 136, 136, 136, 136, 136, 136, 136, 136, 137, 137, 137, 138, 139, 139, 139, 140, 140, 140, 140, 140, 140, 
            144, 144, 144, 145, 145, 145, 145, 145, 145, 145, 145, 145, 146, 146, 146, 146, 146, 147, 147, 147, 147, 147, 148, 148, 148, 148, 148, 
            154, 154, 154, 154, 155, 155, 155, 155, 155, 155, 155, 155, 155, 155, 155, 155, 155, 155, 155, 156, 156, 156, 156, 156, 156, 156, 156, 
            160, 160, 160, 160, 160, 161, 161, 161, 161, 161, 161, 161, 161, 161, 161, 161, 161, 161, 161, 161, 162, 162, 162, 162, 163, 163, 163, 
            167, 167, 167, 167, 167, 167, 167, 168, 168, 168, 168, 169, 169, 169, 169, 169, 170, 170, 170, 170, 170, 170, 170, 170, 170, 170, 171, 
            174, 174, 174, 174, 174, 175, 175, 175, 175, 175, 175, 176, 176, 176, 176, 176, 176, 176, 177, 178, 178, 178, 178, 178, 178, 178, 178,
            182, 182, 182, 182, 182, 182, 182, 182, 183, 183, 183, 183, 183, 183, 183, 183, 183, 184, 184, 184, 184, 184, 185, 185, 185, 185, 185,
            189, 189, 189, 189, 189, 189, 189, 189, 189, 189, 189, 190, 190, 190, 190, 190, 190, 190, 190, 190, 190, 190, 190, 190, 191, 191, 191, 
            195, 195, 195, 195, 196, 196, 196, 196, 196, 197, 197, 197, 197, 197, 197, 197, 197, 197, 197, 198, 198, 198, 198, 198, 198, 198, 
            202, 202, 202, 202, 202, 202, 202, 202, 202, 203, 203, 203, 203, 203, 203, 203, 203, 204, 204, 204, 204, 204, 204, 204, 204, 204, 
            207, 207, 208, 208, 208, 208, 208, 208, 208, 208, 208, 209, 209, 209, 209, 209, 209, 210, 210, 210, 210, 210, 210, 210, 211, 211, 
            214, 214, 215, 215, 215, 215, 215, 215, 215, 215, 215, 215, 215, 216, 216, 216, 216, 216, 216, 216, 216, 216, 217, 217, 217, 217, 
            220, 220, 220, 220, 220, 220, 220, 220, 220, 221, 221, 221, 221, 221, 221, 221, 221, 221, 221, 221, 221, 222, 222, 222, 222, 222, 
            226, 226, 226, 226, 226, 226, 226, 227, 227, 227, 227, 227, 227, 227, 227, 227, 227, 227, 227, 228, 228, 228, 229, 229, 229, 229, 
            233, 233, 233, 233, 233, 233, 233, 233, 234, 234, 234, 234, 234, 234, 234, 234, 234, 234, 234, 235, 235, 235, 235, 235, 236, 236, 
            238, 238, 239, 239, 239, 239, 239, 239, 239, 239, 239, 239, 239, 239, 239, 239, 239, 240, 240, 240, 240, 240, 240, 240, 241, 241, 
            244, 245, 245, 245, 245, 245, 245, 245, 245, 245, 245, 245, 246, 246, 246, 246, 246, 246, 246, 246, 246, 246, 246, 247, 247, 247, 
            249, 250, 250, 250, 250, 250, 250, 250, 250, 251, 251, 251, 251, 251, 251, 251, 252, 252, 252, 252, 252, 252, 252, 252, 252, 252, 
            255, 255, 255, 255, 255, 255, 256, 256, 256, 256, 256, 256, 256, 256, 256, 256, 256, 256, 257, 257, 257, 257, 257, 257, 257, 257, 
            261, 261, 261, 261, 261, 262, 262, 262, 262, 262, 262, 262, 262, 262, 262, 262, 263, 263, 263, 263, 264, 264, 264, 264, 264, 264, 
            268, 268, 268, 268, 268, 269, 269, 269, 269, 269, 269, 269, 269, 269, 269, 270, 270, 270, 270, 270, 270, 270, 270, 270, 270, 270, 
            274, 275, 275, 275, 276, 276, 276, 276, 276, 276, 276, 277, 277, 277, 277, 277, 277, 277, 277, 277, 277, 277, 278, 278, 278, 278, 
            281, 281, 281, 281, 281, 281, 281, 282, 282, 282, 282, 282, 282, 282, 282, 283, 283, 283, 283, 283, 283, 283, 283, 284, 284, 284, 
            288, 288, 288, 288, 288, 289, 289, 289, 289, 289, 289, 289, 290, 290, 290, 291, 291, 291, 291, 291, 291, 291, 291, 291, 292, 292, 
            295, 296, 296, 296, 296, 296, 296, 296, 296, 297, 297, 297, 297, 297, 297, 297, 298, 298, 298, 298, 298, 298, 298, 298, 298, 299,
            302, 302, 302, 302, 302, 303, 303, 303, 303, 303, 303, 303, 303, 304, 304, 304, 304, 304, 304, 304, 305, 305, 305, 305, 306, 306,
            312, 312, 312, 312, 312, 313, 313, 313, 313, 313, 314, 314, 314, 314, 314, 315, 315, 315, 315, 315, 315, 316, 316, 316, 316, 316,
            320, 320, 321, 321, 321, 321, 321, 321, 321, 322, 322, 322, 322, 322, 322, 323, 323, 323, 323, 323, 324, 324, 324, 324, 325, 325,
            332, 333, 333, 333, 333, 333, 333, 333, 333, 333, 334, 334, 334, 334, 335, 335, 335, 335, 335, 336, 336, 336, 336, 336, 337, 337,
            342, 343, 344, 344, 344, 344, 344, 344, 345, 345, 346, 346, 346, 346, 346, 347, 347, 347, 347, 348, 348, 348, 348, 348, 348, 348,
            356, 356, 357, 357, 358, 358, 359, 359, 359, 359, 361, 361, 361, 361, 362, 362, 362, 363, 363, 363, 363, 364, 364, 364, 364, 365,
            374, 374, 374, 375, 376, 376, 376, 377, 377, 377, 378, 378, 379, 379, 379, 379, 380, 380, 380, 380, 381, 381, 382, 382, 383, 384,
            397, 398, 398, 398, 399, 399, 399, 399, 399, 399, 400, 400, 402, 402, 402, 403, 403, 403, 403, 404, 404, 404, 404, 406, 407, 407,
            463, 465, 466, 466, 467, 470, 471, 473, 474, 479, 479, 480, 481, 482, 483, 485, 491, 493, 493, 495, 496, 497, 498, 501, 507, 511,
            512, 512, 515, 519, 521, 521, 521, 523, 524, 527, 531, 535, 537, 541, 542, 550, 556, 557, 557, 559, 561, 569, 572, 573, 575, 579,
            580, 585, 589, 622, 627, 647, 667, 715, 757, 780, 1302, 4224, 10520, 16912, 17605, 17773, 18141, 18234, 19908, 22806, 26071, 
            33167, 39460, 39642, 55666, 59773, 63297, 74729, 82293, 84261, 103051, 125968, 126638, 133620, 134000, 156120, 156834, 158566, 159945,
            163617, 168131, 170576, 186151, 187063, 196981, 199264, 205006, 211618, 214498, 232698, 241394, 242280, 253799, 254397, 257196, 261598,
            316979, 329457, 654834,
            332, 333, 333, 333, 333, 333, 333, 333, 333, 333, 334, 334, 334, 334, 335, 335, 335, 335, 335, 336, 336, 336, 336, 336, 337, 337,
            342, 343, 344, 344, 344, 344, 344, 344, 345, 345, 346, 346, 346, 346, 346, 347, 347, 347, 347, 348, 348, 348, 348, 348, 348, 348,
            356, 356, 357, 357, 358, 358, 359, 359, 359, 359, 361, 361, 361, 361, 362, 362, 362, 363, 363, 363, 363, 364, 364, 364, 364, 365,
            274, 275, 275, 275, 276, 276, 276, 276, 276, 276, 276, 277, 277, 277, 277, 277, 277, 277, 277, 277, 277, 277, 278, 278, 278, 278 };


        //Make an empty minimizer mapper just to get the fragment length distr
        gbwtgraph::GBWTGraph gbwt_graph;
        gbwt::GBWT gbwt;
        gbwt_graph.set_gbwt(gbwt);
        gbwtgraph::DefaultMinimizerIndex minimizer_index(2);
        SnarlDistanceIndex distance_index;
        PathPositionHandleGraph* handle_graph;
        TestMinimizerMapper test_mapper (gbwt_graph, minimizer_index, &distance_index, handle_graph);
        for (int64_t dist : distances) {
            if (dist <= test_mapper.max_fragment_length) {
                test_mapper.fragment_length_distr.register_fragment_length(dist);
            }
        }

        SECTION("Make sure we have a reasonable distribution") {
            //Distribution should ignore outliers
            REQUIRE(test_mapper.fragment_length_distr.std_dev() <= 400);
        }
}

/// Cover a sequence of all Gs in minimizers.
static void cover_in_minimizers(const std::string sequence, int core_width, int flank_width, int stride, std::vector<TestMinimizerMapper::Minimizer>& minimizers, std::vector<size_t>& minimizers_explored) {

    string min_seq;
    for (int i = 0; i < core_width; i++) {
        min_seq.push_back('G');
    }
    auto encoded = gbwtgraph::DefaultMinimizerIndex::key_type::encode(min_seq);
    
    for (int core_start = 0; core_start + core_width < sequence.size(); core_start += stride) {
        minimizers_explored.push_back(minimizers.size());
        minimizers.emplace_back();
        TestMinimizerMapper::Minimizer& m = minimizers.back();
        
        if (core_start <= flank_width) {
            // Partial left flank
            m.agglomeration_start = 0;
            m.agglomeration_length = core_width + flank_width + core_start;
        } else if (sequence.size() - core_start - core_width <= flank_width) {
            // Partial right flank
            m.agglomeration_start = core_start - flank_width;
            m.agglomeration_length = sequence.size() - m.agglomeration_start - 1;
        } else {
            // Full flanks
            m.agglomeration_start = core_start - flank_width;
            m.agglomeration_length = core_width + flank_width * 2;
        }
        
        // We need to set the key and its hash
        m.value.key = encoded;
        m.value.hash = m.value.key.hash();
        m.value.offset = core_start;
        m.value.is_reverse = false;
        m.length = core_width;
        
        // We know the occurrences won't be used.
        m.occs.first = nullptr;
        m.occs.second = 1;
        m.score = 1;
    }

}

TEST_CASE("Mapping quality cap cannot be confused by excessive Gs", "[giraffe][mapping]") {
    string sequence;
    string quality;
    for (size_t i = 0; i < 150; i++) {
        sequence.push_back('G');
        quality.push_back((char)0x1E);
    }
    
    // Cover the read in 25bp cores with 10bp flanks on each side
    int core_width = 25;
    int flank_width = 10;
    vector<TestMinimizerMapper::Minimizer> minimizers;
    // They are all going to be explored
    vector<size_t> minimizers_explored;
    
    cover_in_minimizers(sequence, core_width, flank_width, 1, minimizers, minimizers_explored);
    
    // Compute the MAPQ cap
    double cap = TestMinimizerMapper::faster_cap(minimizers, minimizers_explored, sequence, quality);
    
    // The MAPQ cap should not be infinite.
    REQUIRE(!isinf(cap));
}

TEST_CASE("Mapping quality cap cannot be confused by fuzzing with high base qualities", "[giraffe][mapping]") {
    string sequence;
    string quality;
    for (size_t i = 0; i < 100; i++) {
        sequence.push_back('G');
        quality.push_back((char)(unsigned char)60);
    }
    
    TestMinimizerMapper::Minimizer minimizer_template;
    minimizer_template.value.is_reverse = false;
    
    minimizer_template.occs.second = 229;
    // We know the occurrences won't be used.
    minimizer_template.occs.first = nullptr;
    minimizer_template.score = 1;
    
    for (size_t try_number = 0; try_number < 100000; try_number++) {
    
        vector<TestMinimizerMapper::Minimizer> minimizers;
        // They are all going to be explored
        vector<size_t> minimizers_explored;
        
        size_t minimizer_count = rand() % 100 + 5;
        
        for (size_t i = 0; i < minimizer_count; i++) {
            // Generate a random and not very realistic agglomeration
            size_t core_width = rand() % std::min(sequence.size()/2 - 1, (size_t)32 - 1) + 1;
            size_t run_length = rand() % std::min(sequence.size() - core_width, (size_t)32 - core_width);
            size_t flank_width = rand() % 10;
            size_t core_start = rand() % (sequence.size() - core_width - run_length);
                
            string min_seq;
            for (int i = 0; i < core_width; i++) {
                min_seq.push_back('G');
            }
            auto encoded = gbwtgraph::DefaultMinimizerIndex::key_type::encode(min_seq);
        
            minimizers_explored.push_back(minimizers.size());
            minimizers.emplace_back();
            TestMinimizerMapper::Minimizer& m = minimizers.back();
            m = minimizer_template;
            
            // Now clip the agglomeration to the read.
            m.agglomeration_start = core_start;
            m.agglomeration_length = core_width + run_length + flank_width * 2;
            if (flank_width > m.agglomeration_start) {
                m.agglomeration_length -= (flank_width - m.agglomeration_start);
                m.agglomeration_start = 0;
            } else {
                m.agglomeration_start -= flank_width;
            }
            if (m.agglomeration_start + m.agglomeration_length > sequence.size()) {
                m.agglomeration_length = sequence.size() - m.agglomeration_start;
            }
           
            // We need to set the key and its hash
            m.value.key = encoded;
            m.value.hash = m.value.key.hash();
            m.value.offset = core_start;
            m.value.is_reverse = false;
            m.length = core_width;
            
            m.occs.second = 229;
            // We know the occurrences won't be used.
            m.occs.first = nullptr;
            m.score = 1;
        }
        
        // Compute the MAPQ cap
        double cap = TestMinimizerMapper::faster_cap(minimizers, minimizers_explored, sequence, quality);
        
        // The MAPQ cap should not be infinite.
        REQUIRE(!isinf(cap));
    }
}

TEST_CASE("MinimizerMapper can map against subgraphs between points", "[giraffe][mapping]") {

        Aligner aligner;
        HashGraph graph;
        
        // We have a real path with a mismatch
        auto h1 = graph.create_handle("AAAAGAT");
        auto h2 = graph.create_handle("TG");
        graph.create_edge(h1, h2);
        // This node is backward
        auto h3 = graph.create_handle("AAAAAAAAATG");
        graph.create_edge(h2, graph.flip(h3));
        // And we have a dangling tip that is a better matchn
        auto h4 = graph.create_handle("TA");
        graph.create_edge(h2, h4);
        auto h5 = graph.create_handle("CA");
        graph.create_edge(h4, h5);
        
        
        Alignment aln;
        aln.set_sequence("GATTACA");
        
        // Left anchor should be on start
        pos_t left_anchor {graph.get_id(h1), false, 4};
        // Right anchor should be past end
        pos_t right_anchor {graph.get_id(h3), true, 2};
        
        TestMinimizerMapper::align_sequence_between(left_anchor, right_anchor, 100, 20, &graph, &aligner, aln);
        
        // Make sure we get the right alignment
        REQUIRE(aln.path().mapping_size() == 3);
        REQUIRE(aln.path().mapping(0).position().node_id() == graph.get_id(h1));
        REQUIRE(aln.path().mapping(0).position().is_reverse() == graph.get_is_reverse(h1));
        REQUIRE(aln.path().mapping(0).position().offset() == offset(left_anchor));
        REQUIRE(aln.path().mapping(1).position().node_id() == graph.get_id(h2));
        REQUIRE(aln.path().mapping(1).position().is_reverse() == graph.get_is_reverse(h2));
        REQUIRE(aln.path().mapping(1).position().offset() == 0);
        REQUIRE(aln.path().mapping(2).position().node_id() == graph.get_id(h3));
        REQUIRE(aln.path().mapping(2).position().is_reverse() == !graph.get_is_reverse(h3));
        REQUIRE(aln.path().mapping(2).position().offset() == 0);
}

TEST_CASE("MinimizerMapper can map against subgraphs between abutting points", "[giraffe][mapping]") {

        Aligner aligner;
        HashGraph graph;
        
        // We have a big node
        auto h1 = graph.create_handle("AAAAGAT");
        auto h2 = graph.create_handle("TG");
        graph.create_edge(h1, h2);
        
        Alignment aln;
        aln.set_sequence("A");
        
        SECTION("Abutting points on same node") {
            // Left anchor should be on start
            pos_t left_anchor {graph.get_id(h1), false, 3};
            // Right anchor should be past end
            pos_t right_anchor {graph.get_id(h1), false, 3};
            
            TestMinimizerMapper::align_sequence_between(left_anchor, right_anchor, 100, 20, &graph, &aligner, aln);
            
            // Make sure we get the right alignment
            REQUIRE(aln.path().mapping_size() == 1);
            REQUIRE(aln.path().mapping(0).position().node_id() == graph.get_id(h1));
            REQUIRE(aln.path().mapping(0).position().is_reverse() == graph.get_is_reverse(h1));
            REQUIRE(aln.path().mapping(0).position().offset() == offset(left_anchor));
            REQUIRE(aln.path().mapping(0).edit_size() == 1);
            REQUIRE(aln.path().mapping(0).edit(0).from_length() == 0);
            REQUIRE(aln.path().mapping(0).edit(0).to_length() == 1);
            REQUIRE(aln.path().mapping(0).edit(0).sequence() == "A");
        }
        
        SECTION("Abutting points on different nodes") {
            // Left anchor should be on start
            pos_t left_anchor {graph.get_id(h1), false, 7};
            // Right anchor should be past end
            pos_t right_anchor {graph.get_id(h2), false, 0};
            
            TestMinimizerMapper::align_sequence_between(left_anchor, right_anchor, 100, 20, &graph, &aligner, aln);

            std::cerr << pb2json(aln) << std::endl;
            
            // Make sure we get the right alignment
            REQUIRE(aln.path().mapping_size() == 1);
            REQUIRE(aln.path().mapping(0).position().node_id() == graph.get_id(h1));
            REQUIRE(aln.path().mapping(0).position().is_reverse() == graph.get_is_reverse(h1));
            REQUIRE(aln.path().mapping(0).position().offset() == offset(left_anchor));
            REQUIRE(aln.path().mapping(0).edit_size() == 1);
            REQUIRE(aln.path().mapping(0).edit(0).from_length() == 0);
            REQUIRE(aln.path().mapping(0).edit(0).to_length() == 1);
            REQUIRE(aln.path().mapping(0).edit(0).sequence() == "A");
        }
}


TEST_CASE("MinimizerMapper can map against subgraphs within a node", "[giraffe][mapping]") {

    Aligner aligner;
    HashGraph graph;
    
    // We have a big node
    auto h1 = graph.create_handle("AAAAGATTG");
    
    Alignment aln;
    aln.set_sequence("AGAT");
    
    // Left anchor should be on start
    pos_t left_anchor {graph.get_id(h1), false, 3};
    // Right anchor should be past end
    pos_t right_anchor {graph.get_id(h1), false, 7};
    
    TestMinimizerMapper::align_sequence_between(left_anchor, right_anchor, 100, 20, &graph, &aligner, aln);

    // Make sure we get the right alignment
    REQUIRE(aln.path().mapping_size() == 1);
    REQUIRE(aln.path().mapping(0).position().node_id() == graph.get_id(h1));
    REQUIRE(aln.path().mapping(0).position().is_reverse() == graph.get_is_reverse(h1));
    REQUIRE(aln.path().mapping(0).position().offset() == offset(left_anchor));
    REQUIRE(aln.path().mapping(0).edit_size() == 1);
    REQUIRE(aln.path().mapping(0).edit(0).from_length() == 4);
    REQUIRE(aln.path().mapping(0).edit(0).to_length() == 4);
    REQUIRE(aln.path().mapping(0).edit(0).sequence() == "");

}

TEST_CASE("MinimizerMapper can find mappings where the alignment turns around from the right", "[giraffe][mapping]") {

    Aligner aligner;
    HashGraph graph;
    
    auto h1 = graph.create_handle("AAAAGAT");
    auto h_in = graph.create_handle("G");
    graph.create_edge(h_in, h1);
    graph.create_edge(graph.flip(h_in), h1);
    
    Alignment aln;
    aln.set_sequence("TTTTGAAAAGA");
    
    // Left anchor is empty
    pos_t left_anchor;
    // Right anchor is at past-end
    pos_t right_anchor {graph.get_id(h1), false, 6};
    
    TestMinimizerMapper::align_sequence_between(left_anchor, right_anchor, 100, 20, &graph, &aligner, aln);

    // Make sure we get the right alignment
    REQUIRE(aln.path().mapping_size() == 3);
    REQUIRE(aln.path().mapping(0).position().node_id() == graph.get_id(h1));
    REQUIRE(aln.path().mapping(0).position().is_reverse() == !graph.get_is_reverse(h1));
    REQUIRE(aln.path().mapping(0).position().offset() == 3);
    REQUIRE(aln.path().mapping(0).edit_size() == 1);
    REQUIRE(aln.path().mapping(0).edit(0).from_length() == 4);
    REQUIRE(aln.path().mapping(0).edit(0).to_length() == 4);
    REQUIRE(aln.path().mapping(0).edit(0).sequence() == "");
    REQUIRE(aln.path().mapping(1).position().node_id() == graph.get_id(h_in));
    REQUIRE(aln.path().mapping(1).position().is_reverse() == graph.get_is_reverse(h_in));
    REQUIRE(aln.path().mapping(1).position().offset() == 0);
    REQUIRE(aln.path().mapping(1).edit_size() == 1);
    REQUIRE(aln.path().mapping(1).edit(0).from_length() == 1);
    REQUIRE(aln.path().mapping(1).edit(0).to_length() == 1);
    REQUIRE(aln.path().mapping(1).edit(0).sequence() == "");
    REQUIRE(aln.path().mapping(2).position().node_id() == graph.get_id(h1));
    REQUIRE(aln.path().mapping(2).position().is_reverse() == graph.get_is_reverse(h1));
    REQUIRE(aln.path().mapping(2).position().offset() == 0);
    REQUIRE(aln.path().mapping(2).edit_size() == 1);
    REQUIRE(aln.path().mapping(2).edit(0).from_length() == 6);
    REQUIRE(aln.path().mapping(2).edit(0).to_length() == 6);
    REQUIRE(aln.path().mapping(2).edit(0).sequence() == "");

    // TODO: We can't find the same alignment from the left because we'd need
    // to see more of the anchor node than we anchored on.
    
    // TODO: We can't handle a hairpin directly inside the anchor node.
}

TEST_CASE("MinimizerMapper can map an empty string between odd points", "[giraffe][mapping]") {

        Aligner aligner;
        
        string graph_json = R"({
            "edge": [
                {"from": "55511923", "to": "55511925"},
                {"from": "55511923", "to": "55511924"},
                {"from": "55511921", "to": "55511924"},
                {"from": "55511921", "to": "55511922"},
                {"from": "55511922", "to": "55511923"},
                {"from": "55511922", "to": "55511924"},
                {"from": "55511924", "to": "55511925"}
            ],
            "node": [
                {"id": "55511923", "sequence": "T"},
                {"id": "55511921", "sequence": "TTCCTT"},
                {"id": "55511922", "sequence": "CC"},
                {"id": "55511924", "sequence": "TC"},
                {"id": "55511925", "sequence": "CTTCCTTCC"}
            ]
        })";

        bdsg::HashGraph graph;
        vg::io::json2graph(graph_json, &graph);

        Alignment aln;
        aln.set_sequence("");

        pos_t left_anchor {55511921, false, 5}; // This is on the final base of the node
        pos_t right_anchor {55511925, false, 6};
        
        TestMinimizerMapper::align_sequence_between(left_anchor, right_anchor, 100, 20, &graph, &aligner, aln);
        
        // Make sure we get the right alignment. We should see the last base of '21 and go '21 to '24 to '25 and delete everything
        REQUIRE(aln.path().mapping_size() == 3);
        REQUIRE(aln.path().mapping(0).position().node_id() == 55511921);
        REQUIRE(aln.path().mapping(0).position().is_reverse() == false);
        REQUIRE(aln.path().mapping(0).position().offset() == 5);
        REQUIRE(aln.path().mapping(1).position().node_id() == 55511924);
        REQUIRE(aln.path().mapping(1).position().is_reverse() == false);
        REQUIRE(aln.path().mapping(1).position().offset() == 0);
        REQUIRE(aln.path().mapping(2).position().node_id() == 55511925);
        REQUIRE(aln.path().mapping(2).position().is_reverse() == false);
        REQUIRE(aln.path().mapping(2).position().offset() == 0);
}

TEST_CASE("MinimizerMapper can map with an initial deletion", "[giraffe][mapping][right_tail]") {

        Aligner aligner;

        string graph_json = R"({
            "edge": [
                {"from": "1", "to": "2"},
                {"from": "1", "to": "3"}
            ],
            "node": [
                {"id": "1", "sequence": "T"},
                {"id": "2", "sequence": "GATTACA"},
                {"id": "3", "sequence": "CATTAG"}
            ]
        })";

        bdsg::HashGraph graph;
        vg::io::json2graph(graph_json, &graph);

        Alignment aln;
        aln.set_sequence("CATTAG");
        
        pos_t left_anchor {1, false, 0}; // This includes the base on node 1
        pos_t right_anchor = empty_pos_t();
        
        TestMinimizerMapper::align_sequence_between(left_anchor, right_anchor, 100, 20, &graph, &aligner, aln);

        // Make sure we get the right alignment. We should have a 1bp deletion and then the matching node.
        REQUIRE(aln.path().mapping_size() == 2);
        REQUIRE(aln.path().mapping(0).position().node_id() == 1);
        REQUIRE(aln.path().mapping(0).position().is_reverse() == false);
        REQUIRE(aln.path().mapping(0).position().offset() == 0);
        REQUIRE(aln.path().mapping(0).edit_size() == 1);
        REQUIRE(aln.path().mapping(0).edit(0).from_length() == 1);
        REQUIRE(aln.path().mapping(0).edit(0).to_length() == 0);
        REQUIRE(aln.path().mapping(0).edit(0).sequence().empty());
        REQUIRE(aln.path().mapping(1).position().node_id() == 3);
        REQUIRE(aln.path().mapping(1).position().is_reverse() == false);
        REQUIRE(aln.path().mapping(1).position().offset() == 0);
        REQUIRE(aln.path().mapping(1).edit_size() == 1);
        REQUIRE(aln.path().mapping(1).edit(0).from_length() == 6);
        REQUIRE(aln.path().mapping(1).edit(0).to_length() == 6);
        REQUIRE(aln.path().mapping(1).edit(0).sequence().empty());
}

TEST_CASE("MinimizerMapper can map with an initial deletion on a multi-base node", "[giraffe][mapping][right_tail]") {

        Aligner aligner;

        string graph_json = R"({
            "edge": [
                {"from": "1", "to": "2"},
                {"from": "1", "to": "3"}
            ],
            "node": [
                {"id": "1", "sequence": "TATA"},
                {"id": "2", "sequence": "GATTACA"},
                {"id": "3", "sequence": "CATTAG"}
            ]
        })";

        bdsg::HashGraph graph;
        vg::io::json2graph(graph_json, &graph);

        Alignment aln;
        aln.set_sequence("CATTAG");
        
        pos_t left_anchor {1, false, 3}; // This includes the last base on node 1
        pos_t right_anchor = empty_pos_t();
        
        TestMinimizerMapper::align_sequence_between(left_anchor, right_anchor, 100, 20, &graph, &aligner, aln);

        // Make sure we get the right alignment. We should have a 1bp deletion and then the matching node.
        REQUIRE(aln.path().mapping_size() == 2);
        REQUIRE(aln.path().mapping(0).position().node_id() == 1);
        REQUIRE(aln.path().mapping(0).position().is_reverse() == false);
        REQUIRE(aln.path().mapping(0).position().offset() == 3);
        REQUIRE(aln.path().mapping(0).edit_size() == 1);
        REQUIRE(aln.path().mapping(0).edit(0).from_length() == 1);
        REQUIRE(aln.path().mapping(0).edit(0).to_length() == 0);
        REQUIRE(aln.path().mapping(0).edit(0).sequence().empty());
        REQUIRE(aln.path().mapping(1).position().node_id() == 3);
        REQUIRE(aln.path().mapping(1).position().is_reverse() == false);
        REQUIRE(aln.path().mapping(1).position().offset() == 0);
        REQUIRE(aln.path().mapping(1).edit_size() == 1);
        REQUIRE(aln.path().mapping(1).edit(0).from_length() == 6);
        REQUIRE(aln.path().mapping(1).edit(0).to_length() == 6);
        REQUIRE(aln.path().mapping(1).edit(0).sequence().empty());
}

TEST_CASE("MinimizerMapper can map right off the past-the-end base", "[giraffe][mapping][right_tail]") {

        Aligner aligner;

        string graph_json = R"({
            "edge": [
                {"from": "1", "to": "2"},
                {"from": "1", "to": "3"}
            ],
            "node": [
                {"id": "1", "sequence": "T"},
                {"id": "2", "sequence": "GATTACA"},
                {"id": "3", "sequence": "CATTAG"}
            ]
        })";

        bdsg::HashGraph graph;
        vg::io::json2graph(graph_json, &graph);

        Alignment aln;
        aln.set_sequence("CATTAG");

        pos_t left_anchor {1, false, 1}; // This is the past-end position
        pos_t right_anchor = empty_pos_t();
        
        TestMinimizerMapper::align_sequence_between(left_anchor, right_anchor, 100, 20, &graph, &aligner, aln);

        // Make sure we get the right alignment. We should pick the matching node and use it. 
        REQUIRE(aln.path().mapping_size() == 1);
        REQUIRE(aln.path().mapping(0).position().node_id() == 3);
        REQUIRE(aln.path().mapping(0).position().is_reverse() == false);
        REQUIRE(aln.path().mapping(0).position().offset() == 0);
        REQUIRE(aln.path().mapping(0).edit_size() == 1);
        REQUIRE(aln.path().mapping(0).edit(0).from_length() == 6);
        REQUIRE(aln.path().mapping(0).edit(0).to_length() == 6);
        REQUIRE(aln.path().mapping(0).edit(0).sequence().empty());
}

TEST_CASE("MinimizerMapper can compute longest detectable gap in range", "[giraffe][mapping]") {
    Alignment aln;
    aln.set_sequence("GATTACACATTAGGATTACACATTAG");
    Aligner aligner;

    size_t whole_sequence_gap = TestMinimizerMapper::longest_detectable_gap_in_range(aln, aln.sequence().begin(), aln.sequence().end(), &aligner);
    size_t first_base_gap = TestMinimizerMapper::longest_detectable_gap_in_range(aln, aln.sequence().begin(), aln.sequence().begin() + 1, &aligner);
    size_t last_base_gap = TestMinimizerMapper::longest_detectable_gap_in_range(aln, aln.sequence().end() - 1, aln.sequence().end(), &aligner);
    size_t left_subrange_gap = TestMinimizerMapper::longest_detectable_gap_in_range(aln, aln.sequence().begin() + 4,aln.sequence().begin() + 7, &aligner);
    size_t right_subrange_gap = TestMinimizerMapper::longest_detectable_gap_in_range(aln, aln.sequence().end() - 7, aln.sequence().end() - 4, &aligner);

    // Having the whole sequence should give you the longest gap
    REQUIRE(whole_sequence_gap > left_subrange_gap);
    // Subranges equal distances from the ends should have equal gaps
    REQUIRE(left_subrange_gap == right_subrange_gap);
    // Being right at the end should have the smallest gap
    REQUIRE(left_subrange_gap > first_base_gap);
    // The end bases as subranges should have equal gaps
    REQUIRE(first_base_gap == last_base_gap);
}

TEST_CASE("MinimizerMapper can find a significant indel instead of a tempting softclip", "[giraffe][mapping][left_tail]") {

        Aligner aligner;

        string graph_json = R"({
            "edge": [{"from": "30788083", "to": "30788088"}, {"from": "30788083", "to": "30788084"}, {"from": "30788074", "to": "30788075"}, {"from": "30788074", "to": "30788076"}, {"from": "30788079", "to": "30788080"}, {"from": "30788079", "to": "30788081"}, {"from": "30788086", "to": "30788088"}, {"from": "30788086", "to": "30788087", "to_end": true}, {"from": "30788075", "to": "30788077"}, {"from": "30788073", "to": "30788074"}, {"from": "30788078", "to": "30788079"}, {"from": "30788077", "to": "30788078"}, {"from": "30788084", "to": "30788088"}, {"from": "30788084", "to": "30788085"}, {"from": "30788076", "to": "30788077"}, {"from": "30788087", "from_start": true, "to": "30788088"}, {"from": "30788081", "to": "30788082"}, {"from": "30788080", "to": "30788082"}, {"from": "30788082", "to": "30788088"}, {"from": "30788082", "to": "30788083"}, {"from": "30788085", "to": "30788086"}], "node": [{"id": "30788083", "sequence": "AAA"}, {"id": "30788074", "sequence": "AAAAAAAATACAAAAAATTAGC"}, {"id": "30788079", "sequence": "CGCCACTGCACTCCAGCCTGGGC"}, {"id": "30788086", "sequence": "AAAAAAA"}, {"id": "30788075", "sequence": "T"}, {"id": "30788073", "sequence": "GAAAGAGAGTTGTTTAAATTCCATAGTTAGGGCCGGGCGCGGTGGCTCACGCCTGTAATCCCAGCACTTTGGGAGGCCGAGGCGGGCGGATCACGAGGTCAGGAGATCGAGACCATCCTGGCTAACACGGTGAAACCCCGTCTCTACTA"}, {"id": "30788078", "sequence": "G"}, {"id": "30788077", "sequence": "GGGCGTGGTAGCGGGCGCCTGTAGTCCCAGCTACTCGGGAGGCTGAGGCAGGAGAATGGCGTGAACCCGGGAGGCGGAGCTTGCAGTGAGCCGAGATC"}, {"id": "30788084", "sequence": "A"}, {"id": "30788088", "sequence": "AATTCCATAGTTAGAAAAATAAGACATATCAGGTTTTCAAAAAGTGTAGCCATTTTCTGTTTCTAAAAGGGACACTTAAAGTGAAA"}, {"id": "30788076", "sequence": "C"}, {"id": "30788087", "sequence": "T"}, {"id": "30788081", "sequence": "A"}, {"id": "30788080", "sequence": "G"}, {"id": "30788082", "sequence": "ACAGAGCGAGACTCCGTCTCAAAAAAAAAAAAAA"}, {"id": "30788085", "sequence": "AA"}]
        })";

        bdsg::HashGraph graph;
        vg::io::json2graph(graph_json, &graph);
        
        Alignment aln;
        aln.set_sequence("TTGAAAACCTGATATGTCTTATTTTTCTAACTATGGAATTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTGAGACGGAGTCTCGCTCTGTCGCCCAGGCTGGAGTGCAGTGGCGCGATCTCGGCTCACTGCAAGCTCCGCCTCCCGGGTTCACGCCATTCTCCTGCCTCAGCCTCCCGAGTAGCTGGGACTACAGGCGCCCGCTACCACGCCCGGCTAATTTTTTGTATTTTTTTT");
        
        pos_t left_anchor = empty_pos_t();
        pos_t right_anchor = {30788073, true, 0};
        
        // The case that prompted this unit test was caused by
        // misunderestimating the longest detectable gap length when the tail
        // is nearly all of the read. So do the max gap length estimation.
        size_t max_gap_length = TestMinimizerMapper::longest_detectable_gap_in_range(aln, aln.sequence().begin(), aln.sequence().end(), &aligner);
        TestMinimizerMapper::align_sequence_between(left_anchor, right_anchor, aln.sequence().size() + max_gap_length, max_gap_length, &graph, &aligner, aln);

        // First edit shouldn't be a softclip
        REQUIRE(aln.path().mapping_size() > 0);
        REQUIRE(aln.path().mapping(0).edit_size() > 0);
        REQUIRE(aln.path().mapping(0).edit(0).sequence().empty());
}

TEST_CASE("MinimizerMapper can align a reverse strand string to the middle of a node", "[giraffe][mapping]") {

        Aligner aligner;
        
        string graph_json = R"({
            "node": [
                {"id": "48732576", "sequence": "GACAGCTTGTGGCCTTCGTTGGAAACGGGATTTCTTCATACTATGCTAGACAGAAGAATACTCAGTAACTTCCTTGTGTTGTGTGTATTCAACTCACAGAGTTGAACGATGGTTTACACAGAGCAGATTTGAAACACTCTTTTTGTGGAATTAGCAAGTGGAGATTTCAGCCGCTTTGAGGTCAATGGTAGAAAAGGAAATATCTTCGTATAAAAACTAGACAGAATGATTCTCAGAAACTCCTTTGTGATGTGTGCGTTCAACTCACAGAGTTTAACCTTTCTTTTCATAGAGCAGTTAGGAAACACTCTGTTTGTAAAGTCTGCAAGTGGATATTCAGACCTCTTTGAGGCCTTCGTTGGAAACGGGTTTTTTTCATATAAGGCTAGACAGAAGAATTCCTAGTAATTTCCTTGTGTTGTGTGTGTTCAACTCACAGAGTTGAACTTTCATTTACACAGAGCAGATTTGAAACACTCTTTTTGTGGAATTTGCAAGTGGAGATTTCAAGCGCTTTGAGACCAAAGGCAGAAAAGGATATATCTTCGTATAAAAACTAGACAGAATCATTCTCAGAAAATGCTCTGCGATGTGTGCGTTCAACTCTCAGAGTTTAACTTTTCTTTTCATTCAGCAGTTTGGAAACAATCTGTTTGTAAAGTCTGCACGTGGATAATTTGACCACTTAGAGGCCTTCGTTGGAAACGGGTTTTTTTCATGTAAGGCTAGACACAATTCTCAGTAACTTCCTTGTGTTGTGTGTATTCAACTCACAGAGTTGAACGATCCTTTACACAGAGCATACTTGGAACACTCTTTTTGTGGAAGTTGCAAGTGGAGATTTCAGCCGCTTTGAAGTCAAAGGTAGAAAAGGAAATATCTTCCTATAAAAACTAGACAGAATGATTCTCAGAAACTCCTTTGTGATGTGTGCATTCAACTCACAGAGTTTAACCTTTCTTTTCATAGAGCAGTTAGGAAACACTCTGTTTGTAAAGTCTGCAAGTGGATATTCAGACCTCTT"}
            ]
        })";
        
        vg::VG graph;
        vg::io::json2graph(graph_json, &graph);
        
        Alignment aln;
        aln.set_sequence("CAAATTCCACAAAAAGAGTGTTACAAGTCTGCTCTGTGTAAAGGATCGTTCAACTCTGGGAGTTGAATACACACAACACGCGGAAGTTACTGAGAATTCTTCTGTCTAGCCTTACATGAAAAAAACCCGTTTCCAACGAAGGCCTCAAAGAGGTCAAAATATCCACTTGCAGACTTTACAAACAGAGTGTTTCCTAACTACTCTATGAATAGAAAGGTTAAACTCTGTGAGATGAACACACACATCACAAAGGAGTTTCTGAGAATCATTCTGTCTAGTTTTTATAGGAAGATATTTCCTTTTCTACCATTGACCTCAAAGCGGCTGAAATCTCCACTTGCAAATTCCTCAAAAAGAGTGTTTCAAGTCTGCTCTGTGTAAAGGATCGTCAACTCTGTGAGTTGAATACACACAACACGCGGAAGTTACTGAGAATTCTTCTGTCTAGCATAGTATGAAGAAATCCCGTTTCCAACGAAGGCCTCAAAGAGGTCTGAATATCCACTTGCAGAGTTTACAAACAGAGTGTTTCCTAACTGCTCTATGAAAAGAAAGGTTAAACTCTGTGAGTTGAACGCACACATCACAAAGAAGTTTCTGAGAATCATCTGTCTAGTTTTTATACGAAGATATTTCCTTTTCTACCATTGACCTCAAAGCGGCTGAAATCTCCACTTGCAAATTCCACAAAAAGAGTGTTT");


        pos_t left_anchor {48732576, true, 193};
        pos_t right_anchor {48732576, true, 893};
        
        TestMinimizerMapper::align_sequence_between(left_anchor, right_anchor, 800, 50, &graph, &aligner, aln);

        // We demand a positive-score alignment
        REQUIRE(aln.score() > 0);
}

TEST_CASE("MinimizerMapper can align a long tail", "[giraffe][mapping]") {

        Aligner aligner;
        
        string graph_json = R"(
            {"edge": [{"from": "28131", "to": "28132"}, {"from": "28132", "to": "28133"}, {"from": "28130", "to": "28131"}, {"from": "28129", "to": "28130"}, {"from": "28128", "to": "28129"}], "node": [{"id": "28131", "sequence": "GAATTATGATCAAATGGAATCGAATGTAATCATCATCAAATGGAATCAAAAATAACCATCATCAATTGGTATTGAATGGAATTGTCATCAAATGGAATTCAAAGGAATCATCATCAAATGGAACCGAATGGAATCCTCATTGAATGGAAATGAAAGGGGTCATCATCTAATGGAATCGCATGGAATCATCATCAAATGGAATCGAATGGAATCATCATCAAATGGAATCTAATGGAATCATTGAACAGAATTGAATGGAATCGTCATCGAATGAATTGAATGCAATCATCGAATGGTCTCGAATGGAATCATCTTCTAATGGAAAGGAATGGAATCATCGCATAGAATCGAATGGAATTATCATCGAATGGAATCGAATGGTATCAACACCAAACGGAAAAAAACGGAATTATCGAATGGAATCGAAGAGAATCTTCGAACGGACCCGAATGGAATCATCTAATGGAATGGAATGGAATAATCCATGGACTCGAATGCAATCATCATCGAATGGAATCGAATGGAATCATCGAATGGACTCGAATGGAATAATCATTGAACGGAATCGAATGGAATCATCATCGGATGGAAACGAATGGAATCATCATCGAATGGAAATGAAAGGAGTCATCATCTAATGGAATTGCATGGAATCATCATAAAATGGAATCGAATGGAATCAACATCAAATGGAATCAAATGGAATCATTGAACGGAATTGAATGGAATCGTCATCGAATGAATTGACTGCAATCATCGAATGGTCTCGAATGGAATCATCTTCAAATGGAATGGAATGGAATCATCGCATAGAATCGAATGGAATTATCATCGAATGGAATCGAATGGAATCAACATCAAACGGAAAAAAACAGAATTATCGTATGGAATCGAAGAGAATCATCGAGTGGACCCGAATGGAATCATCTAATGGAATGGAATGGAATAATCCATGGACTCGAATGCAATCATCATCGAATGGAATCGAATGGAATCATCGAATGGACTCGAATGGAATAATCAT"}, {"id": "28132", "sequence": "TGAACGGAATCGAATGGAATCATCATCGGATGGAAATGAATGGAATCATCATCGAATGGAATCGAATAGAATTATGGAATGAAATCCAGTGTGATCATCATCGAATGGACCCGAATGGAATCATCATCCAACGGAAGCTAATGGAATCAACATCGAATGAATCGAATGGAAACACCATCGAATTGAAACGAATGGAATTATCATGAAATTGAAATGGATGGACTCATCATCGAATGGATTCGAATGGAATCATCGAATAAAATTGATTGAAATCATCATCCAATGGAATCGAATGGTATCATTGAATGGAATCGAATGGAATCATCATCAGATGGAAATGAATGGAATCGTCATAGAATGGAATCGAATGGATTCATTGAATGGAATCAGATGGAATCATCGAATGGACTGGAATGGAATCATTGAATGGACTCGAAAGGGATCATGATTGAATGGAATTGAATGGAATCATCGAATGGTCTCGATTGGAATCATTATCAAATGGAATCGAATGGAATCATCGAATAGAATCGAATGGAACAATCATCGAATGTACTCAAATGGAATTATCCTCAAATGGAATCGAATGGAATTATCGAATGCAATCGAATGGAATTATCGAATGCAATCGAATAGAATCATCGAATGGACTCGAATGGAATCATCGAATGGAATGGAATGGAACAGTCAATGAACACGAATGGAATCATCATTGAATGGAATCTAATGGAATCATCGAGTGGAATCGAATGGAATTATGATCAAATGGAATCGAATGTAATCATCATCAAATGGAATCAAAAATAACCATCATCAATTGCTATTGAATGGAATTGTCATCAAATGGAATTCAAAGGAATCATCATCAAATGGAACCGAATGGAATCCTCATTGAATGGAAATGAAAGGGGTCATCATCTAATGGAATCGCATGGAATCATCATCAAATGGAATCGAATGGAATCATCATCAAATGGAATCTAATGGAATCATTGAACAGAATTGAATGGAATCGTCATCGAAT"}, {"id": "28133", "sequence": "GAATTGAATGCAATCATCGAATGGTCTCGAATGGAATCATCTTCTAATGGAAAGGAATGGAATCATCGCATAGAATCGAATGGAATTATCATCGAATGGAATCGAATGGTATCAACACCAAACGGAAAAAAACGGAATTATCGAATGGAATCGAAGAGAATCTTCGAACGGACCCGAATGGAATCATCTAATGGAATGGAATGGAATAATCCATGGACTCGAATGCAATCATCATCGAATGGAATCGAATGGAATCATCGAATGGACTCGAATGGAATAATCATTGAACGGAATCGAATGGAATCATCATCGGATGGAAACGAATGGAATCATCATCGAATGGAAATGAAAGGAGTCATCATCTAATGCAATTGCATGGAATCATCATCAAATAGAATCGAATGGAATCAACATCAAATGGAATCTAATGGAATCATTGAACAGAATTGAATGGAATCGTCATCGAATGAATTGACTGCAATCATCGAATGGTCTCGAATGGAATCATCTTCAAATGGAATGGAATGGAATCATCGCATAGAATCGAATGGAATTATCATCGAATGGAATCGAATGGAATCAACAACAAACGGAAAAAAACGGAATTATCGAATGGAATCGAAGAGAATCATCGAATGGACCCGAATGGAATCATCTAATGGAATGGAATGGAATAATCCATGGACTCGAATGCAATCATCATCGAATGGAATCGAATGGAATCATCGAATGGACTCGAATGGAATAATCATTGAACGGAATCGAATGGAATCATCATCGGATGGAAATGAATGGAATCATCATCGAATGGAATCGAATAGAATTATGGAATGAAATCCAGTGTGGTCATCATCGAATGGACCCGAATGGAATCATCATCCAACGGAAGCTAATGGAATCAACATCGAATGAATCAAATGGAAACACCATCGAATTGAAACGAATGGAATTATCATGAAATTGAAACGGATGGACTCATCATCGAATGGATTCGAATGGAATCATCGAATAAAATTGATTGAAA"}, {"id": "28130", "sequence": "ATCATCGAATGGTCTCGAATGGAATCATCTTCTAATGGAAAGGAATGGAATCATCGCATAGAATCGAATGGAATTATCATCGAATGGAATCGAATGGTATCAACACCAAACGGAAAAAAACGGAATTATCGAAAGGAATCGAAGAGAATCTTCGAACGGACCCGAATGGAATCATCTAATGGAATGGAATGGAATAATCCATGGACTCGAATGCAATCATCATCGAATGGAATCGAATGGAATCATCGAATGGACTCGAATGGAATAATCATTGAACGGAATCGAATGGAATCATCATCGGATGGAAATGAATGGAATCATCATCGAATGGAATCGAATAGAATTATGGAATGAAATCCAGTGTGATCATCATCGAATGGACCCGAATGGAATCATCATCCAACAGAAGCTAATGGAATCAACATCGAATGAATCGAATGGAAACACCATCGAATTCAAACGAATGGAATTACCATGAAATTGAAATGGATGGACTCATCATCGAATGGATTCGGATGGAATCATCGAATAAAATTGATTGAAATCATCATCGAATGGAATCGAATGGTATCATTGAATGGAATCGAATGGAATCATCATCAGATGGAAATGAATGGAATCGTCATAGAATGGAATCGAATGGATTCATTGAATGGAATCAGATGGAATCATCGAATGGACTGGAATGGAATCATTGAATGGACTCGAAAGGGATCATGATTGAATGGAATTGAATGGAATCATCGAATGGTCTCGATTGGAATCATTATGAAATGGAATCGAATGGAATCACCGAATAGAATCGAATGGAACAATCATCGAATGGACTCAAATGGAATTATCCTCAAATGGAATCGAATGGAATTATCAAATGCAATCGAATGGAATTATCGAATGCAATCGAATAGAATCATCGAATGGACTCGAATGGAATCATCGAATGGAATGGAATGGAACAGTCAATGAACTCGAATGGAATCATCATTGAATGGAATCGAATGTAATCATCCAGTGGAATCGAATG"}, {"id": "28129", "sequence": "CTCGATTGGAATCATTATCAAATGGAATCGAATGGAATCACCGAATAGAATCGAATGGAACAATCATCGAATGGACTCAAATGGAATTATCCTCAAATGGAATCGAATGGAATTATCGAATGCAATCGAATGGAATTATCGAATGCAATCGAATAGAATCATCGAATGGACTCGAATGGAATCATCGAATGGAATGGAATGGAACAGTCAATGAACACGAATGGAATCATCATTGAATGGAATCGAATGGAATCATCGAGTGGAATCGAATGGAATTATGATCAAATGGAATCGAATGTAATCATCATCAAATGGAATCAAAAATAACCATCATCAATTGGTATTGAATGGAATTGTCATCAAATGGAATTCAAAGGAATCATCATCAAATGGAACCGAATGGAATCCTCATTGAATGGAAATGAAAGGGGTCATCATCTAATGGAATCGCATGGAATCATCACCAAATGGAATCGAATGGAATCATCATCAAATGGAATCTAATGGAATCATTGAACAGAATTGAATGGAATCGTCATCGAATGAATTGAATGCAATCATCGAATGGTCTCGAATGGAATCATCTTCTAATGGAAAGGAATGGAATCATCGCATAGAATCGAATGGAATTATCATCGAATGGAATCGAATGGTATCAACACCAAACGGAAAAAAACGGAATTATCGAATGGAATCGAAGAGAATCTTCGAACGGACCCGAATGGAATCATCTAATGGAATGGAATGGAATAATCCATGGACTCGAATGCAATCATCATCGAATGGAATCGAATGGAATCATCGAATGGACTCGAATGGAATAATCATTGAACGGAATCGAATGGAATCATCATCGGATGGAAACGAATGGAATCATCATCGAATGGAAATGAAAGGAGTCATCATCTAATGCAATTGCATGGAATCATCATCAAATGGAATCGAATGGAATCAACATCAAATGGAATCTAATGGAATCATTGAACAGAATTGAATGGAATCGTCATCGAATGAATTGACTGCA"}, {"id": "28128", "sequence": "ATCCATGGACTCGAATGCAATCATCATCGAATGGAATCGAATGGAATCATCAAATGGACTCGAATGGAATAATCATTGAACGGAATCGAATGGAATCATCATCGGATGGAAACGAATGGAATCATCATCGAATGGAAATGAAAGGAGTCATCATCTAATGGAATTGCATGGAATCATCATAAAATGGAATCGAATGGAATCAATATCAAATGGAATCAAATGGAATCATTGAACGGAATTGAATGGAATCGTCATCGAATGAATTGACTGCAATCATCGAATGGTCTCGAATGGAATCATCTTCAAATGGAATGGAATGGAATCATCGCATAGAATCGAATGGAATTATCATCGAATGGAATCGAATGGAATCAACATCAAACGGAAAAAAACGGAATTATCGAATGGAATCGAAGAGAATCATCGAATGGACCCGAATGGAATCATCTAATGGAATGGAATGGAATAATCCATGGACTCGAATGCAATCATCATCGAATGGAATCGAATGGAATCATCGAATGGACTCGAATGGAATAATCATTGAACGGAATCGAATGGAATCATCATCGGATGGAAATGAATGGAATCATCATCGAATGGAATCGAATAGAATTATGGAATGAAATCCAGTGTGATCATCATCGAATGGACCCGAATGGAATCATCATCCAACGGAAGCTAATGGAATCAACATCGAATGAATCGAATGGAAACACCATCGAATTGAAACGAATGGAATTATCATGAAATTGAAATGGATGGACTCATCATCGAATGGATTCGAATGGAATCATCGAATAAAATTGATTGAAATCATCATCGAATGGAATCGAATGGTATCATTGAATGGAATCGAATGGAATCATCATCAGATGGAAATGAATGGAATCGTCATAGAATGGAATCGAATGGATTCATTGAATGGAATCAGATGGAATCATCGAATGGACTGGAATGGAATCATTGAATGGACTCGAAAGGGATCATGATTGAATGGAATTGAATGGAATCATCGAATGGT"}]}
        )";
        
        vg::VG graph;
        vg::io::json2graph(graph_json, &graph);
        
        Alignment aln;
        aln.set_sequence("TGGATGATGATTCCATTTGGGTCCATTCGATGATGATCACACTGGATTTCATTCCATAATTCTATTCGATTCCATTCGATGATGATTCCATACATTTCCATCCGATGATGATTCCATTCGATTCCGTTCAATGATTATTCCATTCGAGTCCATTCGATGATTCCATTCGATTCCATTCGATGATGATTGCATTCGAGTCCATGGATTATTCCATTCCATTCCATTAGGTGATTCCATTCGGGTCCGTTCGAAGATTCTCTTCGATTCCATTCGATAATTCCGTTTTTTTCCGTTTGATGTTGATTCCATTCGACTCCATTCGATGATAATTCCACTCGATTCTATGCGATGATTCCATTCCATTCCATTTGAAGATGATTCCATTCGAGACCATTCGATGATTGCATTCAATTCATTCGATGACGATTCCATTCAATTCCGTTCAATGATTCCATTTGATTCCATTTGATGTTGATTCCATTCGATTCCATTTTATGATGATTCCATGCAATTCCATTAGATGATGACTCCTTTCATTTCCATTCGATGATGATTCCATTCGGTTCCATTTGATGATGATTCCTTTGAATTCCGTTTGATGACAATTCCATTCAATACCAATTGATGATGGTTATTTTTGATTCCATTTGATGAGGATTACATTCGATTCCATTGGATCATAATTCCATTCGATTCCACTCGATGATTCCATTCGATTCCATTCAATGATGATTCCATTCGAGTTCATTGACTGTTCCATTCCATTCCATTCGATGATTCCATTCGAGTCCATTCGATGATTCTATTCGATTGCATTCGATAATTCCATTCGATTGCATTCGATAATTCCCTTCGATTCCATTTGAGGATAATTCCATTTGAGTCCATTCGATGATTGTTCCATTCGATTCTATTCGGTGATTCCATTCGATTCCATTTGATAATGATTCCAATCGAGACCATTCGATGATTCCATTCAATTCCATTCAACAATGATTCCATTCGAGTCCATTCAATGATTCCATTCCAGTCCATTCGATGATTCCATCTGACTCCATTCAATGAATCCATTCGATTCCATTCTATGACGATTCCATTCATTTCCATCTGATGATGATTCCATTCGATCCCATCCAATGACACCATTCGATTCCATTCGATGATGATTTCAATCAATTTTATTCGATGATTCCATTCGAATCCATTCGATGATGGGTCCATCCATTTCAATTTCATGATAATTCCATTCGTTTCAATTCGATGGTTTTTCCATTCGATTCATTCGATGTTGATTCCATTAGCTTCCGTTGGATGATGATTCCATTCGGGTCCATTCGATGATGATCACACTGGATTTCATTCCATAATTCTATTCGATTCCATTCGATGATGATTCCATTCATTTCCATCCGATGATGATTCCATTCGATTCCGTTCAATGATTATTCCATTCGAGTCCATTCGATGATTCCATTCGATTCCATTCGATGATGATTGCATTCGAGTCCATGGATTATTCCATTCCATTCCATTAGATGATTCCATTCGGGTCCGTTCGAAGATTCTCTTCGATTCCATTCGATAATCCCGTTTTTTTCCGTTTGATATTGATACCATTCGATTCCATTCAATGATAATTCCATTCGATTCTATGCGATGATTCCATTCCATTCCATTGGAAGATGATTCCATTCGAGACCATTCGATGATTGCATTCAATTCATTCGATGACGATTCCATTCAATTCCGTTCAATGATTCCATTTGATTCCATTTGATGTTGATTCCATTCGATTCCATTTGATGATGATTCCATGCAATTCCATTAGATGATGACTCCTTTCATTTCCATTCGATGATGATTCCATTCGTTTCCATCCGAAGATGATTCCATTCGATTCCGTTCAATGATTATTCCATTCGAGTCCATTCGATGATTCCATTCGATTCTATACGATGATGATTGCATTCGAGTCCGTGGATCATTCCATTCAATTCCATTAGATTATTCCATTCGAGTCCATTCGATGATTCTCTTCGATTACATTCGACGATGATTGCATTCGAGTCCATGGATTATTCCATTCCATTCCATTAGATGATTCCATTCGGGTCCATTCGATGATTCTCTTCGATTCCATTCGATAATTCCGTTTTTTTCCGTTTGATGTTGATTCCATTCGATTCCATTCGATGATAATTCCATTCGATTCTATGCGATGATTCCATTCCATTCCATTTGAAGATGATTCCATTCGAGACCATTCGATGATTGCATTCAATTCATTCGATGACGATTCCATTCAATTCCGTTCAATGATTCCATTTGATTCCATTTGATGTTGATTCCATTCGATTCCATTTTATGATGATTCAATGCAATTCCATTAGATGATGACTCCTTTCATTTACATTCGATGATGATTCCATTCGTTTCCATCCGATGATGATTCCATTCGATTCTCTTCAATGCTTATTCCATTCGAGTCCATTCGATGATTCCATTCGATTCCATTCGATGATGATTGCATTCGAGTCCATGGATTATTCCATTCAATTCCATTAGATGATTCCATTCGGGTCCGTTCGAAGATTCTCTTCGATTCCATTCGATAATTCCGTTTTTCTCCGTTTGGTGTTGATACCATTCGATTCCATTCGATGATAATTCCTTTCGATTCTATGCGATGATTCCATTCCTTTCCATTAGAAGACGATTCCATTCGAGACCATTCGATGATTGCATTCAATTCATTCGATGACGATTCCATTCAATTCTGTTCAATGATTCCATCAGATTCCATTTGATGATGATTCCATTCGATTCCATTTGATGATGATTCCATGCGATTCCATTAGATGATGACCCCTTTCATTTCCATTCAATGAGGATTCCATTCGGTTCCATTTCATGATGTTTCCTTTGAATTCCATTTGATGACAATTCCATTCAATACCAATTGATGATGGTTATTTTTGATTCCATTTGATGATGATTACATTCGATTCCATTTGATCATAATTCCATTCGATTCCACTCGATGATTCCATTCGATTCCATTCAATGATGATTCCATTCGAGTTCATTGACTGTTCCATTCCATTCCATTCGATGATTCCATTCGAGTCCATTCGATGATTCTATTCGATTGCATTCGATAATTCCATTCGATTGCATTCGATAATTCCATTCGATTCCATTGGAGGATAATTCCATTTGAGTCCATTCGATGATTGTTCCATTCGATTCTATTCGGTGATTCCATTCGATTCCATTTGATAATGATTCCAATCGAGACCATTCGATGATTCCATTCAATTCCATTCAATAATGATCCCTTTCGAGTCCATTCAATGATTCCATTCCAGTCCATTCGATGATTCCATCTGATTCCATTCAATGAATCCATTCGATTCCATTCTATGACGATTCCATTCATTTCCATCTGATGATGATTACATTCGATCCCATTCAATGACACCATTAGATTCCATTCGATGATGATTTCAATCAATTTTATTCGATGATTCCATTCGAATCCATTCGATGATGGGTCCATCCATTTCAATTTCATGATAATTCCATTCGTTTCAATTCGATGGTGTTTCCATTCGATTCATTCGATGTTGATTCCATTAGCTTCCGTTGGATGATGATTCCATTCGGGTACATTCGATGATGATCACACTGGATTTCATTCCATAATTCTATTCGATTCCATTCGATGATGATTCCATTCATTTCCATCCGATGATGATTCCATTCGATTCCGTTCAATGATTATTCCATTCGAGTCCATTCGATGATTCCATTCGATTCCATTCGATGATGATTGCATTCGAGTCCATGGATTATTCCATTCCATTCCATTAGATGATTCCATTCGGGTCCGTTCGAAGATTCTCTTCGATTCCATTCGATAATTCCGTTTTTTTCCGTTTGATGTTGATACCATTCGATTCCATTCGATGATAATTC");


        pos_t left_anchor {28132, true, 892};
        
        TestMinimizerMapper::align_sequence_between(left_anchor, empty_pos_t(), 5000, 500, &graph, &aligner, aln);

        // We demand a positive-score alignment
        REQUIRE(aln.score() > 0);
        // We demand not having a very long softclip at the end
        REQUIRE(aln.path().mapping_size() > 0);
        auto& last_mapping = aln.path().mapping(aln.path().mapping_size() - 1);
        REQUIRE(last_mapping.edit_size() > 0);
        auto& last_edit = last_mapping.edit(last_mapping.edit_size() - 1);
        REQUIRE(last_edit.to_length() <= std::max(10, last_edit.from_length()));
}

/// REQUIRE that two Alignments are equal
static void require_alignments_equal(const Alignment& flipped_aln, const Alignment& aln) {
    REQUIRE(flipped_aln.path().mapping_size() == aln.path().mapping_size());
    for (size_t i = 0; i < aln.path().mapping_size(); i++) {
        const Mapping& flipped_mapping = flipped_aln.path().mapping(i);
        const Mapping& mapping = aln.path().mapping(i);
        REQUIRE(flipped_mapping.position().node_id() == mapping.position().node_id());
        REQUIRE(flipped_mapping.position().offset() == mapping.position().offset());
        REQUIRE(flipped_mapping.edit_size() == mapping.edit_size());
        for (size_t j = 0; j < mapping.edit_size(); j++) {
            const Edit& flipped_edit = flipped_mapping.edit(j);
            const Edit& edit = mapping.edit(j);
            REQUIRE(flipped_edit.from_length() == edit.from_length());
            REQUIRE(flipped_edit.to_length() == edit.to_length());
            REQUIRE(flipped_edit.sequence() == edit.sequence());
        }
    }
}

TEST_CASE("MinimizerMapper can produce connecting alignments that are consistent independent of sequence orientation", "[giraffe][mapping]") {

    Aligner aligner;
    HashGraph graph;
    
    // Make the graph
    auto h1 = graph.create_handle("GAT");
    auto h2 = graph.create_handle("TTTTTTTTT");
    auto h3 = graph.create_handle("TACA");
    graph.create_edge(h1, h2);
    graph.create_edge(h2, h3);

    // Left anchor should be on start
    pos_t left_anchor {graph.get_id(h1), false, 1};
    // Right anchor should be past end
    pos_t right_anchor {graph.get_id(h3), false, 3};
    
    // Make the reverse strand versions of these
    pos_t rev_left_anchor {graph.get_id(h3), true, 1};
    pos_t rev_right_anchor {graph.get_id(h1), true, 2};

    // Make the GBWT
    std::vector<gbwt::vector_type> paths;
    paths.emplace_back();
    paths.back().push_back(gbwt::Node::encode(graph.get_id(h1), false));
    paths.back().push_back(gbwt::Node::encode(graph.get_id(h2), false));
    paths.back().push_back(gbwt::Node::encode(graph.get_id(h3), false));
    gbwt::GBWT index = get_gbwt(paths);

    // And the GBWTGraph
    gbwtgraph::NaiveGraph source;
    graph.for_each_handle([&](const handle_t& h) {
        source.create_node(graph.get_id(h), graph.get_sequence(h));    
    });
    gbwtgraph::GBWTGraph gbwt_graph = gbwtgraph::GBWTGraph(index, source);

    // And the extender against it
    WFAExtender extender(gbwt_graph, aligner);

    std::vector<std::string> test_seqs {"ATTTTTTTTCTTTAC", "ATTTTTTTTTTTTAC", "ATTTTTTTTCTTTTAC", "ATTTTTTTTTTTTTAC", "ATTTTTTCTTAC"};

    SECTION("align_sequence_between_consistently is consistent") {
        for (const std::string& test_seq : test_seqs) {

            Alignment aln;
            aln.set_sequence(test_seq);

            Alignment rev_aln;
            rev_aln.set_sequence(reverse_complement(aln.sequence()));
        
            TestMinimizerMapper::align_sequence_between_consistently(left_anchor, right_anchor, 100, 20, &graph, &aligner, aln);
            TestMinimizerMapper::align_sequence_between_consistently(rev_left_anchor, rev_right_anchor, 100, 20, &graph, &aligner, rev_aln);

            // When we flip the reverse-complement alignment forward
            Alignment flipped_aln = reverse_complement_alignment(rev_aln, [&](id_t node_id) -> int64_t {
                return graph.get_length(graph.get_handle(node_id));
            });

            // It should be the same alignment
            require_alignments_equal(flipped_aln, aln);
        }
    }

    SECTION("connect_consistently is consistent") {
        for (const std::string& test_seq : test_seqs) {

            Alignment aln;
            aln.set_sequence(test_seq);

            Alignment rev_aln;
            rev_aln.set_sequence(reverse_complement(aln.sequence()));

            // WFA needs a left anchor that starts 1 base earlier
            pos_t wfa_left_anchor = left_anchor;
            get_offset(wfa_left_anchor)--;
            pos_t wfa_rev_left_anchor = rev_left_anchor;
            get_offset(wfa_rev_left_anchor)--;

            WFAAlignment wfa_aln = TestMinimizerMapper::connect_consistently(aln.sequence(), wfa_left_anchor, right_anchor, extender);
            *aln.mutable_path() = wfa_aln.to_path(gbwt_graph, aln.sequence());
            WFAAlignment rev_wfa_aln = TestMinimizerMapper::connect_consistently(rev_aln.sequence(), wfa_rev_left_anchor, rev_right_anchor, extender);
            *rev_aln.mutable_path() = rev_wfa_aln.to_path(gbwt_graph, rev_aln.sequence());

            // When we flip the reverse-complement alignment forward
            Alignment flipped_aln = reverse_complement_alignment(rev_aln, [&](id_t node_id) -> int64_t {
                return graph.get_length(graph.get_handle(node_id));
            });

            // It should be the same alignment
            require_alignments_equal(flipped_aln, aln);
        }
    }
}

TEST_CASE("MinimizerMapper can extract a strand-split dagified local graph without extraneous tips", "[giraffe][mapping]") {
    // Make the graph that was causing trouble (it's just a stick)
    std::string graph_json = R"(
        {
            "edge": [{"from": "60245280", "to": "60245281"},
                     {"from": "60245283", "to": "60245284"},
                     {"from": "60245282", "to": "60245283"},
                     {"from": "60245277", "to": "60245278"},
                     {"from": "60245279", "to": "60245280"},
                     {"from": "60245284", "to": "60245285"},
                     {"from": "60245281", "to": "60245282"},
                     {"from": "60245278", "to": "60245279"}],
            "node": [{"id": "60245280", "sequence": "GATTACAGATTACA"},
                     {"id": "60245283", "sequence": "GATTACAGATTACA"},
                     {"id": "60245282", "sequence": "GATTACAGATTACA"},
                     {"id": "60245277", "sequence": "GATTACAGATTACA"},
                     {"id": "60245285", "sequence": "GATTACAGATTACA"},
                     {"id": "60245279", "sequence": "GATTACAGATTACA"},
                     {"id": "60245284", "sequence": "GATTACAGATTACA"},
                     {"id": "60245281", "sequence": "GATTACAGATTACA"},
                     {"id": "60245278", "sequence": "GATTACAGATTACA"}]
        }
    )";
    bdsg::HashGraph graph;
    vg::io::json2graph(graph_json, &graph);
    
    TestMinimizerMapper::with_dagified_local_graph(make_pos_t(60245283, false, 10), empty_pos_t(), 50, graph, [&](DeletableHandleGraph& dagified_graph, const handle_t& left_anchor_handle, const handle_t& right_anchor_handle, const std::function<std::pair<nid_t, bool>(const handle_t&)>& dagified_handle_to_base) {
        // The graph started as a stick
        // We strand-split it to two disconnected sticks, and then dagify from the one start node in the one orientation, so it should go back to being one stick, with 2 tips.
        auto tip_handles = handlegraph::algorithms::find_tips(&dagified_graph);
        std::unordered_set<handle_t> tip_handle_set;
        for (auto& h : tip_handles) {
            tip_handle_set.insert(h);
        }
#ifdef debug
        for (auto& h : tip_handles) {
            // Dump all the tips for debugging
            auto original = dagified_handle_to_base(h);
            std::cerr << "Found tip handle " << dagified_graph.get_id(h) << (dagified_graph.get_is_reverse(h) ? "-" : "+") << " representing " << original.first << (original.second ? "-" : "+") << std::endl;
        }
#endif
        for (auto& h : tip_handles) {
            auto original = dagified_handle_to_base(h);
            if (!dagified_graph.get_is_reverse(h)) {
                // Any head must correspond to the anchoring node
                REQUIRE(original.first == 60245283);
                REQUIRE(original.second == false);
            }
        }
        // There should be that head and also some tail where we ran out of search bases.
        REQUIRE(tip_handles.size() == 2);

        // We should have been passed a head handle for the 4-base remainder of the left anchor node.
        REQUIRE(tip_handle_set.count(left_anchor_handle));
        REQUIRE(dagified_graph.get_length(left_anchor_handle) == 4);
    });
}

TEST_CASE("MinimizerMapper can make correct anchors from minimizers and their zip codes", "[giraffe][mapping]") {
    Alignment aln;
    aln.set_sequence("AAAAAAAAAA"); // 10 bp

    // I only need a linear graph to test translation (ignoring running off the ends).
    // TODO: Test trimmign back from node ends.
    VG graph;

    Node* n1 = graph.create_node("AAAAAAAAAA");

    IntegratedSnarlFinder snarl_finder(graph);
    SnarlDistanceIndex distance_index;
    fill_in_distance_index(&distance_index, &graph, &snarl_finder);

    for (bool graph_reverse_strand : {false, true}) {
        // Try the read running both forward and backward along the graph.
        
        for (bool anchor_a_reverse : {false, true}) {
            for (bool anchor_b_reverse : {false, true}) {
                // Try all combinations of first and second hit minimizer
                // orientations relative to the read.
        
                // These are graph positions for each minimizer hit. They are first read
                // bases for forward-read-strand minimizers, and last read bases for
                // reverse-read-strand minimizers, and they always point in the read's
                // forward direction.
                std::vector<pos_t> graph_positions;

                // These are read positions for each minimizer hit, in the form of an
                // anchoring base on the read's forward strand, and an orientation from
                // that anchoring base for the minimizer sequence's orientation/where the
                // rest of the minimizer sequence falls in the read. 
                //
                // False is read forward (minimizer occurrence is here and to the right),
                // true is read reverse (minimizer occurrence is here and to the left,
                // minimal sequence is from the read's reverse strand).
                std::vector<std::pair<size_t, bool>> read_positions;

                // These are the minimizer lengths
                std::vector<size_t> lengths;

                if (anchor_a_reverse) {
                    // Have a 3bp hit at the start of the read and graph. It is anchored at its
                    // final location in the read.
                    graph_positions.emplace_back(1, graph_reverse_strand, 2);
                    read_positions.emplace_back(2, true);
                    lengths.emplace_back(3);
                } else {
                    // Have a 3bp hit at the start of the read and graph. It is anchored at its
                    // start location in the read.
                    graph_positions.emplace_back(1, graph_reverse_strand, 0);
                    read_positions.emplace_back(0, false);
                    lengths.emplace_back(3);
                }
                
                if (anchor_b_reverse) {
                    // Have another 3bp hit at the end, with the graph and read still going in
                    // the same direction, but with the minimizer on the other strand of the
                    // read.
                    //
                    // It is anchored at its final location in the read, but the position is
                    // still on the forward strand of the graph, since the read is still going
                    // forward along the graph node. 
                    graph_positions.emplace_back(1, graph_reverse_strand, 9);
                    read_positions.emplace_back(9, true);
                    lengths.emplace_back(3);
                } else {
                    // Have another 3bp hit at the end, anchored at its start location in the read.
                    graph_positions.emplace_back(1, graph_reverse_strand, 7);
                    read_positions.emplace_back(7, false);
                    lengths.emplace_back(3);
                }

                // Add a middle anchor overlapping the left one
                graph_positions.emplace_back(1, graph_reverse_strand, 1);
                read_positions.emplace_back(1, false);
                lengths.emplace_back(3);

                // Add a middle anchor actually in the middle, abutting the left one, and shorter
                graph_positions.emplace_back(1, graph_reverse_strand, 3);
                read_positions.emplace_back(3, false);
                lengths.emplace_back(2);


                vector<MinimizerMapper::Minimizer> minimizers;
                vector<SnarlDistanceIndexClusterer::Seed> seeds;
                for (size_t i = 0; i < read_positions.size(); i++) {
                    // Make a minimizer
                    minimizers.emplace_back();
                    minimizers.back().length = lengths.at(i);
                    minimizers.back().value.offset = read_positions.at(i).first;
                    minimizers.back().value.is_reverse = read_positions.at(i).second;

                    // Make a zipcode for its graph position
                    ZipCode zipcode;
                    zipcode.fill_in_zipcode_from_pos(distance_index, graph_positions.at(i));

                    // Make a seed attaching that graph position to its minimizer.
                    seeds.push_back({ graph_positions.at(i), i, zipcode});
                }

                // Make and check the zip code tree
                ZipCodeForest zip_forest;
                zip_forest.fill_in_forest(seeds, distance_index, 10);
                REQUIRE(zip_forest.trees.size() == 1);

                // Make an aligner for scoring
                Aligner aligner;

                // Make the anchors
                std::vector<algorithms::Anchor> anchors;
                for (size_t i = 0; i < seeds.size(); i++) {
#ifdef debug
                    std::cerr << "Anchor " << i << ":" << std::endl;
#endif
                    anchors.push_back(TestMinimizerMapper::to_anchor(aln, minimizers, seeds, i, graph, &aligner));

                    // Make sure the anchor is right.
                    // It needs to start at the right place in the read.
                    REQUIRE(anchors.back().read_start() == minimizers.at(seeds.at(i).source).forward_offset());
                    // Since the minimizers are all within single nodes here, the anchor should be as long as the minimizer.
                    REQUIRE(anchors.back().length() == minimizers.at(seeds.at(i).source).length);
                }

                // For each from anchor and to anchor, remember the indel distances.
                std::unordered_map<std::pair<size_t, size_t>, size_t> all_transitions;

                // Set up to get all the transitions between anchors in the zip code tree
                auto transition_iterator = algorithms::zip_tree_transition_iterator(seeds, zip_forest.trees.at(0), std::numeric_limits<size_t>::max(), std::numeric_limits<size_t>::max(), false);
                // And get them
                transition_iterator(anchors, std::numeric_limits<size_t>::max(), [&](const vg::algorithms::transition_info& transition) {
                    // And for each of them, remember them
#ifdef debug
                    std::cerr << "From anchor " << transition.from_anchor << " to anchor " << transition.to_anchor
                              << " we cross " << transition.read_distance << " bp of read and " << transition.graph_distance << " bp of graph" << std::endl;
#endif
                    all_transitions.emplace(std::make_pair(transition.from_anchor, transition.to_anchor), 
                                            transition.indel_size);
                });

                // Make sure we got the right transitions for these anchors
                // AAAAAAAAAA
                // XXX----YYY
                //   01234
                REQUIRE(all_transitions.at(std::make_pair(0, 1)) == 0);

                // AAAAAAAAAA
                // -XXX---YYY
                //    0123
                REQUIRE(all_transitions.at(std::make_pair(2, 1)) == 0);

                // AAAAAAAAAA
                // ---XX--YYY
                //     012
                REQUIRE(all_transitions.at(std::make_pair(3, 1)) == 0);

                // AAAAAAAAAA
                // XXXYY-----
                //   0
                REQUIRE(all_transitions.at(std::make_pair(0, 3)) == 0);

                // We shouldn't see any extra transitions.
                // Note that "allow_seed_overlap" here is default of false,
                REQUIRE(all_transitions.size() == 4);
            }
        }
    }
}

TEST_CASE("MinimizerMapper scores anchors the same regardless of node structure", "[giraffe][mapping]") {

    std::string stick_sequence = "GATTACACATTAG";

    // Make an aligner for scoring
    Aligner aligner;

    for (int node_size : {1, 2, 10}) {
#ifdef debug
        std::cerr << "Node size: " << node_size << std::endl;
#endif

        bdsg::HashGraph graph;

        // This has the pos_t of every position along the forward strand of the graph.
        std::vector<pos_t> graph_forward_strand;
        graph_forward_strand.reserve(stick_sequence.size());

        handle_t last;
        for (size_t node_start = 0; node_start < stick_sequence.size(); node_start += node_size) {
            // Build a stick of this size of node
            std::string node_seq = stick_sequence.substr(node_start, node_size);

            handle_t here = graph.create_handle(node_seq);
            if (node_start != 0) {
                graph.create_edge(last, here);
            }

            for (size_t i = 0; i < node_seq.size(); i++) {
                // Record the positions
                graph_forward_strand.emplace_back(graph.get_id(here), false, i);
            }

            last = here;
        }

        IntegratedSnarlFinder snarl_finder(graph);
        SnarlDistanceIndex distance_index;
        fill_in_distance_index(&distance_index, &graph, &snarl_finder);

        Alignment aln;
        aln.set_sequence(stick_sequence);
        
        // Try 5 base minimizers
        size_t min_length = 5;

        for (size_t min_start = 0; min_start + min_length < stick_sequence.size(); min_start++) {
#ifdef debug
            std::cerr << "Minimizer start: " << min_start << std::endl;
#endif
            for (bool min_reverse : {false, true}) {
                // Consider just one minimizer and one seed at a time, in its own collection.
                vector<MinimizerMapper::Minimizer> minimizers;
                vector<SnarlDistanceIndexClusterer::Seed> seeds;

                // Start a minimizer at this start position, on this read strand.
                minimizers.emplace_back();
                minimizers.back().length = min_length;
                minimizers.back().value.offset = min_reverse ? min_start + min_length - 1 : min_start;
                minimizers.back().value.is_reverse = min_reverse;

                // Find the anchor point in the graph
                pos_t graph_pos = graph_forward_strand.at(min_reverse ? min_start + min_length - 1 : min_start);

                // Give it a seed, but ignore zipcodes.
                seeds.push_back({ graph_pos, minimizers.size() - 1, {}});
                
                // Make an anchor
                algorithms::Anchor anchor = TestMinimizerMapper::to_anchor(aln, minimizers, seeds, seeds.size() - 1, graph, &aligner);

#ifdef debug
                std::cerr << "Made minimizer at read " << minimizers.back().value.offset << " orientation " << minimizers.back().value.is_reverse << " at graph position " << graph_pos << " and anchor " << anchor << " score " << anchor.score() << std::endl;
#endif

                REQUIRE(anchor.score() == min_length);
            }
        }
    }
}

TEST_CASE("MinimizerMapper can fix up alignments with deletions on the ends", "[giraffe][mapping]") {
    
    gbwtgraph::GBWTGraph gbwt_graph;
    gbwt::GBWT gbwt;
    gbwt_graph.set_gbwt(gbwt);
    gbwtgraph::DefaultMinimizerIndex minimizer_index(2);
    SnarlDistanceIndex distance_index;
    PathPositionHandleGraph* handle_graph;
    TestMinimizerMapper test_mapper (gbwt_graph, minimizer_index, &distance_index, handle_graph);

    Alignment aln;
    auto m1 = aln.mutable_path()->add_mapping();
    auto p1 = m1->mutable_position();
    p1->set_node_id(1);
    p1->set_offset(3);
    auto e1 = m1->add_edit();
    e1->set_from_length(2);
    e1->set_to_length(0);
    
    auto m2 = aln.mutable_path()->add_mapping();
    auto p2 = m2->mutable_position();
    p2->set_node_id(2);
    p2->set_offset(0);
    auto e2 = m2->add_edit();
    e2->set_from_length(2);
    e2->set_to_length(0);
    auto e3 = m2->add_edit();
    e3->set_from_length(1);
    e3->set_to_length(1);
    auto e4 = m2->add_edit();
    e4->set_from_length(1);
    e4->set_to_length(0);
    
    auto m3 = aln.mutable_path()->add_mapping();
    auto p3 = m3->mutable_position();
    p3->set_node_id(3);
    p3->set_offset(0);
    auto e5 = m3->add_edit();
    e5->set_from_length(1);
    e5->set_to_length(0);
    
    test_mapper.fix_dozeu_end_deletions(aln);
    
    REQUIRE(aln.path().mapping_size() == 1);
    REQUIRE(aln.path().mapping(0).position().node_id() == 2);
    REQUIRE(aln.path().mapping(0).position().offset() == 2);
    REQUIRE(aln.path().mapping(0).position().is_reverse() == false);
    REQUIRE(aln.path().mapping(0).edit_size() == 1);
    REQUIRE(aln.path().mapping(0).edit(0).from_length() == 1);
    REQUIRE(aln.path().mapping(0).edit(0).to_length() == 1);
    REQUIRE(aln.path().mapping(0).edit(0).sequence() == "");
}

/// Add a chain to the end of "chains", for testing purposes
void add_chain(vector<algorithms::SparseAnchorChain>& chains, vector<size_t> anchors, size_t start, size_t end,
               size_t score, size_t rec_count, size_t multiplicity) {
    chains.emplace_back();
    chains.back().anchors = anchors;
    chains.back().read_sections = {make_pair(start, end)};
    chains.back().chain_score = score;
    chains.back().rec_count = rec_count;
    chains.back().multiplicity = multiplicity;
}

TEST_CASE("MinimizerMapper doesn't string together supplementary chains when it has <=2", "[add_supplementary_chains]") {
    gbwtgraph::GBWTGraph gbwt_graph;
    gbwt::GBWT gbwt;
    gbwt_graph.set_gbwt(gbwt);
    gbwtgraph::DefaultMinimizerIndex minimizer_index(2);
    SnarlDistanceIndex distance_index;
    PathPositionHandleGraph* handle_graph;
    TestMinimizerMapper test_mapper (gbwt_graph, minimizer_index, &distance_index, handle_graph);
    test_mapper.target_alignment_attempts = 4;
    test_mapper.supplementary_transition_penalty = 1;

    SECTION("No chains") {
        vector<algorithms::SparseAnchorChain> chains;
        test_mapper.add_supplementary_chains(chains);
        REQUIRE(chains.empty());
    }

    SECTION("One chain") {
        vector<algorithms::SparseAnchorChain> chains;
        chains.emplace_back();
        test_mapper.add_supplementary_chains(chains);
        REQUIRE(chains.size() == 1);
    }
}

TEST_CASE("MinimizerMapper doesn't string together chains when they overlap", "[add_supplementary_chains]") {
    gbwtgraph::GBWTGraph gbwt_graph;
    gbwt::GBWT gbwt;
    gbwt_graph.set_gbwt(gbwt);
    gbwtgraph::DefaultMinimizerIndex minimizer_index(2);
    SnarlDistanceIndex distance_index;
    PathPositionHandleGraph* handle_graph;
    TestMinimizerMapper test_mapper (gbwt_graph, minimizer_index, &distance_index, handle_graph);
    test_mapper.target_alignment_attempts = 4;
    test_mapper.supplementary_transition_penalty = 1;

    SECTION("Identical chains") {
        vector<algorithms::SparseAnchorChain> chains;
        add_chain(chains, vector<size_t>(), 1, 10, 5, 0, 0);
        add_chain(chains, vector<size_t>(), 1, 10, 5, 0, 0);
        test_mapper.add_supplementary_chains(chains);
        REQUIRE(chains.size() == 2);
    }

    SECTION("First overlaps second") {
        vector<algorithms::SparseAnchorChain> chains;
        add_chain(chains, vector<size_t>(), 1, 5, 5, 0, 0);
        add_chain(chains, vector<size_t>(), 5, 10, 5, 0, 0);
        test_mapper.add_supplementary_chains(chains);
        REQUIRE(chains.size() == 2);
    }

    SECTION("Second overlaps first") {
        vector<algorithms::SparseAnchorChain> chains;
        add_chain(chains, vector<size_t>(), 5, 10, 5, 0, 0);
        add_chain(chains, vector<size_t>(), 1, 5, 5, 0, 0);
        test_mapper.add_supplementary_chains(chains);
        REQUIRE(chains.size() == 2);
    }
}

TEST_CASE("MinimizerMapper strings together things in lines", "[add_supplementary_chains]") {
    gbwtgraph::GBWTGraph gbwt_graph;
    gbwt::GBWT gbwt;
    gbwt_graph.set_gbwt(gbwt);
    gbwtgraph::DefaultMinimizerIndex minimizer_index(2);
    SnarlDistanceIndex distance_index;
    PathPositionHandleGraph* handle_graph;
    TestMinimizerMapper test_mapper (gbwt_graph, minimizer_index, &distance_index, handle_graph);
    test_mapper.target_alignment_attempts = 4;
    test_mapper.supplementary_transition_penalty = 1;

    SECTION("Clean case") {
        vector<algorithms::SparseAnchorChain> chains;
        add_chain(chains, {0}, 1, 3, 5, 0, 0);
        add_chain(chains, {1}, 7, 10, 5, 0, 0);
        test_mapper.add_supplementary_chains(chains);
        REQUIRE(chains.size() == 3);
        REQUIRE(chains.back().anchors == vector<size_t>{0, 1});
        REQUIRE(chains.back().read_sections == vector<pair<size_t, size_t>>{make_pair(1, 3), make_pair(7, 10)});
        REQUIRE(chains.back().chain_score == 9); 
        REQUIRE(chains.back().rec_count == 0);
        REQUIRE(chains.back().multiplicity == 0);
        REQUIRE(chains.back().source_tree == std::numeric_limits<size_t>::max());
    }

    SECTION("Handle rec_count/multiplicity") {
        vector<algorithms::SparseAnchorChain> chains;
        add_chain(chains, {0}, 1, 3, 5, 1, 0);
        add_chain(chains, {1}, 7, 10, 5, 0, 2);
        test_mapper.add_supplementary_chains(chains);
        REQUIRE(chains.size() == 3);
        REQUIRE(chains.back().anchors == vector<size_t>{0, 1});
        REQUIRE(chains.back().read_sections == vector<pair<size_t, size_t>>{make_pair(1, 3), make_pair(7, 10)});
        REQUIRE(chains.back().chain_score == 9); 
        REQUIRE(chains.back().rec_count == 1);
        REQUIRE(chains.back().multiplicity == 0);
        REQUIRE(chains.back().source_tree == std::numeric_limits<size_t>::max());
    }

    SECTION("Just adjacent") {
        vector<algorithms::SparseAnchorChain> chains;
        add_chain(chains, {0}, 1, 5, 5, 0, 0);
        add_chain(chains, {1}, 6, 10, 5, 0, 0);
        test_mapper.add_supplementary_chains(chains);
        REQUIRE(chains.size() == 3);
        REQUIRE(chains.back().anchors == vector<size_t>{0, 1});
        REQUIRE(chains.back().read_sections == vector<pair<size_t, size_t>>{make_pair(1, 5), make_pair(6, 10)});
        REQUIRE(chains.back().chain_score == 9); 
        REQUIRE(chains.back().rec_count == 0);
        REQUIRE(chains.back().multiplicity == 0);
        REQUIRE(chains.back().source_tree == std::numeric_limits<size_t>::max());
    }

    SECTION("Clean case, backwards") {
        vector<algorithms::SparseAnchorChain> chains;
        add_chain(chains, {0}, 1, 3, 5, 0, 0);
        add_chain(chains, {0}, 2, 8, 5, 0, 0);
        add_chain(chains, {1}, 7, 10, 5, 0, 0);
        test_mapper.add_supplementary_chains(chains);
        REQUIRE(chains.size() == 4);
        REQUIRE(chains.back().anchors == vector<size_t>{0, 1});
        REQUIRE(chains.back().read_sections == vector<pair<size_t, size_t>>{make_pair(1, 3), make_pair(7, 10)});
        REQUIRE(chains.back().chain_score == 9); 
        REQUIRE(chains.back().rec_count == 0);
        REQUIRE(chains.back().multiplicity == 0);
        REQUIRE(chains.back().source_tree == std::numeric_limits<size_t>::max());
    }

    SECTION("Ignore one with overlap") {
        vector<algorithms::SparseAnchorChain> chains;
        add_chain(chains, {1}, 7, 10, 5, 0, 0);
        add_chain(chains, {0}, 1, 3, 5, 0, 0);
        test_mapper.add_supplementary_chains(chains);
        REQUIRE(chains.size() == 3);
        REQUIRE(chains.back().anchors == vector<size_t>{0, 1});
        REQUIRE(chains.back().read_sections == vector<pair<size_t, size_t>>{make_pair(1, 3), make_pair(7, 10)});
        REQUIRE(chains.back().chain_score == 9); 
        REQUIRE(chains.back().rec_count == 0);
        REQUIRE(chains.back().multiplicity == 0);
        REQUIRE(chains.back().source_tree == std::numeric_limits<size_t>::max());
    }

    SECTION("Three in a row") {
        vector<algorithms::SparseAnchorChain> chains;
        add_chain(chains, {0}, 1, 3, 5, 0, 0);
        add_chain(chains, {1}, 7, 10, 5, 0, 0);
        add_chain(chains, {2}, 21, 30, 5, 0, 0);
        test_mapper.add_supplementary_chains(chains);
        REQUIRE(chains.size() == 7);
        REQUIRE(chains[3].anchors == vector<size_t>{0, 1, 2});
        REQUIRE(chains[3].read_sections == vector<pair<size_t, size_t>>{make_pair(1, 3), make_pair(7, 10), make_pair(21, 30)});
        REQUIRE(chains[3].chain_score == 13); 
        REQUIRE(chains[3].rec_count == 0);
        REQUIRE(chains[3].multiplicity == 0);
        REQUIRE(chains[3].source_tree == std::numeric_limits<size_t>::max());
    }
}

TEST_CASE("MinimizerMapper can calculate tail scores from CIGARs in an all-matches case", "[cumulative_cigar_scores]") {

    gbwtgraph::GBWTGraph gbwt_graph;
    gbwt::GBWT gbwt;
    gbwt_graph.set_gbwt(gbwt);
    gbwtgraph::DefaultMinimizerIndex minimizer_index(2);
    SnarlDistanceIndex distance_index;
    PathPositionHandleGraph* handle_graph;
    TestMinimizerMapper test_mapper (gbwt_graph, minimizer_index, &distance_index, handle_graph);

    SECTION("Empty CIGAR") {
        vector<pair<int, char>> cigar;
        vector<int64_t> cumulative = test_mapper.cumulative_cigar_scores(cigar, 0, false, 1, 4, 6, 1);
        REQUIRE(cumulative.size() == 1);
        REQUIRE(cumulative.front() == 0);
    }

    SECTION("All-matching CIGAR but use no length") {
        vector<pair<int, char>> cigar = {make_pair(10, 'M')};
        vector<int64_t> cumulative = test_mapper.cumulative_cigar_scores(cigar, 0, false, 1, 4, 6, 1);
        REQUIRE(cumulative.size() == 1);
        REQUIRE(cumulative.front() == 0);
    }

    SECTION("All-matching CIGAR but use partial length") {
        vector<pair<int, char>> cigar = {make_pair(10, 'M')};
        vector<int64_t> cumulative = test_mapper.cumulative_cigar_scores(cigar, 5, false, 1, 4, 6, 1);
        REQUIRE(cumulative == (vector<int64_t>){0, 1, 2, 3, 4, 5});

        // Reverse
        cumulative = test_mapper.cumulative_cigar_scores(cigar, 5, true, 1, 4, 6, 1);
        REQUIRE(cumulative == (vector<int64_t>){0, 1, 2, 3, 4, 5});
    }

    SECTION("All-matching CIGAR for full length") {
        vector<pair<int, char>> cigar = {make_pair(10, 'M')};
        vector<int64_t> cumulative = test_mapper.cumulative_cigar_scores(cigar, 10, false, 1, 4, 6, 1);
        REQUIRE(cumulative == (vector<int64_t>){0, 1, 2, 3, 4, 5, 6, 7, 8, 9, 10});

        // Reverse
        cumulative = test_mapper.cumulative_cigar_scores(cigar, 10, true, 1, 4, 6, 1);
        REQUIRE(cumulative == (vector<int64_t>){0, 1, 2, 3, 4, 5, 6, 7, 8, 9, 10});
    }
}

TEST_CASE("MinimizerMapper can calculate tail scores from CIGARs for simple mismatch cases", "[cumulative_cigar_scores]") {

    gbwtgraph::GBWTGraph gbwt_graph;
    gbwt::GBWT gbwt;
    gbwt_graph.set_gbwt(gbwt);
    gbwtgraph::DefaultMinimizerIndex minimizer_index(2);
    SnarlDistanceIndex distance_index;
    PathPositionHandleGraph* handle_graph;
    TestMinimizerMapper test_mapper (gbwt_graph, minimizer_index, &distance_index, handle_graph);

    SECTION("One mismatch") {
        vector<pair<int, char>> cigar = {make_pair(8, 'M'), make_pair(1, 'X'), make_pair(1, 'M')};
        vector<int64_t> cumulative = test_mapper.cumulative_cigar_scores(cigar, 5, false, 1, 4, 6, 1);
        REQUIRE(cumulative == (vector<int64_t>){0, 1, 2, 3, 4, 5});

        // Reverse
        cumulative = test_mapper.cumulative_cigar_scores(cigar, 5, true, 1, 4, 6, 1);
        REQUIRE(cumulative == (vector<int64_t>){0, 1, -3, -2, -1, 0});
    }

    SECTION("Two mismatches") {
        vector<pair<int, char>> cigar = {make_pair(1, 'X'), make_pair(7, 'M'), make_pair(1, 'X'), make_pair(1, 'M')};
        vector<int64_t> cumulative = test_mapper.cumulative_cigar_scores(cigar, 10, false, 1, 4, 6, 1);
        REQUIRE(cumulative == (vector<int64_t>){0, -4, -3, -2, -1, 0, 1, 2, 3, -1, 0});

        // Reverse
        cumulative = test_mapper.cumulative_cigar_scores(cigar, 10, true, 1, 4, 6, 1);
        REQUIRE(cumulative == (vector<int64_t>){0, 1, -3, -2, -1, 0, 1, 2, 3, 4, 0});
    }
}

TEST_CASE("MinimizerMapper can calculate tail scores from CIGARs for simple insertion cases", "[cumulative_cigar_scores]") {

    gbwtgraph::GBWTGraph gbwt_graph;
    gbwt::GBWT gbwt;
    gbwt_graph.set_gbwt(gbwt);
    gbwtgraph::DefaultMinimizerIndex minimizer_index(2);
    SnarlDistanceIndex distance_index;
    PathPositionHandleGraph* handle_graph;
    TestMinimizerMapper test_mapper (gbwt_graph, minimizer_index, &distance_index, handle_graph);

    SECTION("One-bp insertion") {
        vector<pair<int, char>> cigar = {make_pair(8, 'M'), make_pair(1, 'I'), make_pair(1, 'M')};
        vector<int64_t> cumulative = test_mapper.cumulative_cigar_scores(cigar, 9, false, 1, 4, 6, 1);
        REQUIRE(cumulative == (vector<int64_t>){0, 1, 2, 3, 4, 5, 6, 7, 8, 2});

        // Reverse
        cumulative = test_mapper.cumulative_cigar_scores(cigar, 9, true, 1, 4, 6, 1);
        REQUIRE(cumulative == (vector<int64_t>){0, 1, -5, -4, -3, -2, -1, 0, 1, 2});
    }

    SECTION("Softclips") {
        vector<pair<int, char>> cigar = {make_pair(1, 'I'), make_pair(8, 'M')};
        vector<int64_t> cumulative = test_mapper.cumulative_cigar_scores(cigar, 9, false, 1, 4, 6, 1);
        REQUIRE(cumulative == (vector<int64_t>){0, 0, 1, 2, 3, 4, 5, 6, 7, 8});

        // Reverse
        cigar = {make_pair(8, 'M'), make_pair(1, 'I')};
        cumulative = test_mapper.cumulative_cigar_scores(cigar, 9, true, 1, 4, 6, 1);
        REQUIRE(cumulative == (vector<int64_t>){0, 0, 1, 2, 3, 4, 5, 6, 7, 8});
    }

    SECTION("Two-bp insertion") {
        vector<pair<int, char>> cigar = {make_pair(7, 'M'), make_pair(2, 'I'), make_pair(1, 'M')};
        vector<int64_t> cumulative = test_mapper.cumulative_cigar_scores(cigar, 10, false, 1, 4, 6, 1);
        REQUIRE(cumulative == (vector<int64_t>){0, 1, 2, 3, 4, 5, 6, 7, 1, 0, 1});

        // Reverse
        cumulative = test_mapper.cumulative_cigar_scores(cigar, 10, true, 1, 4, 6, 1);
        REQUIRE(cumulative == (vector<int64_t>){0, 1, -5, -6, -5, -4, -3, -2, -1, 0, 1});
    }

    SECTION("Stopping right before insertion") {
        vector<pair<int, char>> cigar = {make_pair(7, 'M'), make_pair(2, 'I'), make_pair(1, 'M')};
        vector<int64_t> cumulative = test_mapper.cumulative_cigar_scores(cigar, 7, false, 1, 4, 6, 1);
        REQUIRE(cumulative == (vector<int64_t>){0, 1, 2, 3, 4, 5, 6, 7});

        // Reverse
        cumulative = test_mapper.cumulative_cigar_scores(cigar, 1, true, 1, 4, 6, 1);
        REQUIRE(cumulative == (vector<int64_t>){0, 1});
    }
}

TEST_CASE("MinimizerMapper can calculate tail scores from CIGARs for simple deletion cases", "[cumulative_cigar_scores]") {

    gbwtgraph::GBWTGraph gbwt_graph;
    gbwt::GBWT gbwt;
    gbwt_graph.set_gbwt(gbwt);
    gbwtgraph::DefaultMinimizerIndex minimizer_index(2);
    SnarlDistanceIndex distance_index;
    PathPositionHandleGraph* handle_graph;
    TestMinimizerMapper test_mapper (gbwt_graph, minimizer_index, &distance_index, handle_graph);

    SECTION("One-bp deletion") {
        vector<pair<int, char>> cigar = {make_pair(8, 'M'), make_pair(1, 'D'), make_pair(1, 'M')};
        vector<int64_t> cumulative = test_mapper.cumulative_cigar_scores(cigar, 9, false, 1, 4, 6, 1);
        REQUIRE(cumulative == (vector<int64_t>){0, 1, 2, 3, 4, 5, 6, 7, 8, 3});

        // Reverse
        cumulative = test_mapper.cumulative_cigar_scores(cigar, 9, true, 1, 4, 6, 1);
        REQUIRE(cumulative == (vector<int64_t>){0, 1, -4, -3, -2, -1, 0, 1, 2, 3});
    }

    SECTION("Two-bp deletion") {
        vector<pair<int, char>> cigar = {make_pair(7, 'M'), make_pair(2, 'D'), make_pair(1, 'M')};
        vector<int64_t> cumulative = test_mapper.cumulative_cigar_scores(cigar, 8, false, 1, 4, 6, 1);
        REQUIRE(cumulative == (vector<int64_t>){0, 1, 2, 3, 4, 5, 6, 7, 1});

        // Reverse
        cumulative = test_mapper.cumulative_cigar_scores(cigar, 8, true, 1, 4, 6, 1);
        REQUIRE(cumulative == (vector<int64_t>){0, 1, -5, -4, -3, -2, -1, 0, 1});
    }

    SECTION("Stopping right before deletion") {
        vector<pair<int, char>> cigar = {make_pair(7, 'M'), make_pair(2, 'D'), make_pair(1, 'M')};
        vector<int64_t> cumulative = test_mapper.cumulative_cigar_scores(cigar, 7, false, 1, 4, 6, 1);
        REQUIRE(cumulative == (vector<int64_t>){0, 1, 2, 3, 4, 5, 6, 7});

        // Reverse
        cumulative = test_mapper.cumulative_cigar_scores(cigar, 1, true, 1, 4, 6, 1);
        REQUIRE(cumulative == (vector<int64_t>){0, 1});
    }
}

TEST_CASE("MinimizerMapper can calculate tail scores from CIGARs for complex cases", "[cumulative_cigar_scores]") {

    gbwtgraph::GBWTGraph gbwt_graph;
    gbwt::GBWT gbwt;
    gbwt_graph.set_gbwt(gbwt);
    gbwtgraph::DefaultMinimizerIndex minimizer_index(2);
    SnarlDistanceIndex distance_index;
    PathPositionHandleGraph* handle_graph;
    TestMinimizerMapper test_mapper (gbwt_graph, minimizer_index, &distance_index, handle_graph);

    SECTION("Neighboring insertions/deletions") {
        vector<pair<int, char>> cigar = {make_pair(2, 'I'), make_pair(1, 'D'), make_pair(8, 'M')};
        // This has a softclip!
        vector<int64_t> cumulative = test_mapper.cumulative_cigar_scores(cigar, 10, false, 1, 4, 6, 1);
        REQUIRE(cumulative == (vector<int64_t>){0, 0, 0, -5, -4, -3, -2, -1, 0, 1, 2});

        // Reverse
        cumulative = test_mapper.cumulative_cigar_scores(cigar, 10, true, 1, 4, 6, 1);
        REQUIRE(cumulative == (vector<int64_t>){0, 1, 2, 3, 4, 5, 6, 7, 8, -4, -5});
    }

    SECTION("Mismatches around indels") {
        vector<pair<int, char>> cigar = {make_pair(4, 'M'), make_pair(1, 'I'), make_pair(2, 'X'), make_pair(2, 'D'), make_pair(1, 'M')};
        vector<int64_t> cumulative = test_mapper.cumulative_cigar_scores(cigar, 8, false, 1, 4, 6, 1);
        REQUIRE(cumulative == (vector<int64_t>){0, 1, 2, 3, 4, -2, -6, -10, -16});

        // Reverse
        cumulative = test_mapper.cumulative_cigar_scores(cigar, 8, true, 1, 4, 6, 1);
        REQUIRE(cumulative == (vector<int64_t>){0, 1, -10, -14, -20, -19, -18, -17, -16});
    }
}

TEST_CASE("MinimizerMapper can find correct tail trimming for simple cases", "[find_optimal_overlap_trim]") {

    gbwtgraph::GBWTGraph gbwt_graph;
    gbwt::GBWT gbwt;
    gbwt_graph.set_gbwt(gbwt);
    gbwtgraph::DefaultMinimizerIndex minimizer_index(2);
    SnarlDistanceIndex distance_index;
    PathPositionHandleGraph* handle_graph;
    TestMinimizerMapper test_mapper (gbwt_graph, minimizer_index, &distance_index, handle_graph);

    SECTION("Onee best spot") {
        vector<pair<int, char>> left_cigar = {make_pair(5, 'M'), make_pair(1, 'X'), make_pair(4, 'M')};
        vector<pair<int, char>> right_cigar = {make_pair(4, 'M'), make_pair(1, 'X'), make_pair(5, 'M')};
        REQUIRE(test_mapper.find_optimal_overlap_trim(left_cigar, right_cigar, 10, 1, 4, 6, 1) == 5);
    }

    SECTION("Default to not trimming left") {
        vector<pair<int, char>> left_cigar = {make_pair(10, 'M')};
        vector<pair<int, char>> right_cigar = {make_pair(10, 'M')};
        REQUIRE(test_mapper.find_optimal_overlap_trim(left_cigar, right_cigar, 10, 1, 4, 6, 1) == 0);
    }
}

}

}

