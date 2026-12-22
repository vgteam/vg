/** \file
 *
 * Unit tests for zstdutil.cpp, which implements wrappers for Zstandard compression.
 */

#include "../zstdutil.hpp"
#include "../utility.hpp"

#include <random>
#include <sstream>

#include "catch.hpp"

namespace vg {

namespace unittest {

//------------------------------------------------------------------------------

namespace {

std::vector<std::string> words {
    "GATTACA", "CAT", "GATTA", "GAGA", "TAG", "GATT"
};

std::string generate_data(size_t num_words, size_t seed) {
    std::string data;
    std::mt19937 rng(num_words ^ seed);
    for (size_t i = 0; i < num_words; i++) {
        size_t index = rng() % words.size();
        data.insert(data.end(), words[index].begin(), words[index].end());
    }
    return data;
}

std::string compress_to_string(const std::string& data) {
    std::stringstream compressed_stream;
    zstd_compress_buf buffer(compressed_stream.rdbuf());
    buffer.sputn(const_cast<char*>(data.data()), data.size());
    buffer.pubsync();
    return compressed_stream.str();
}

void compress_to_file(const std::string& data, const std::string& filename) {
    zstd_ofstream out(filename);
    out.write(data.data(), data.size());
}

std::string decompress_string(const std::string& compressed, size_t expected_size) {
    std::string decompressed;
    decompressed.resize(expected_size);
    std::stringstream compressed_stream(compressed);
    zstd_decompress_buf buffer(compressed_stream.rdbuf());
    size_t n = buffer.sgetn(const_cast<char*>(decompressed.data()), decompressed.size());
    REQUIRE(n == expected_size);
    REQUIRE(buffer.sgetc() == std::char_traits<char>::eof());
    return decompressed;
}

std::string decompress_file(const std::string& filename, size_t expected_size) {
    std::string decompressed;
    decompressed.resize(expected_size);
    zstd_ifstream in(filename);
    in.read(&decompressed[0], decompressed.size());
    REQUIRE(in);
    REQUIRE(in.peek() == std::char_traits<char>::eof());
    return decompressed;
}

} // anonymous namespace

//------------------------------------------------------------------------------

TEST_CASE("Compression with stream buffers", "[zstdutil]") {
    SECTION("empty string") {
        std::string compressed = compress_to_string("");
        std::string decompressed = decompress_string(compressed, 0);
        REQUIRE(decompressed.empty());
    }

    SECTION("random words") {
        for (size_t i = 0; i < 10; i++) {
            std::string data = generate_data(1000, i);
            std::string compressed = compress_to_string(data);
            std::string decompressed = decompress_string(compressed, data.size());
            REQUIRE(decompressed == data);
        }
    }

    SECTION("large instance") {
        for (size_t i = 0; i < 3; i++) {
            std::string data = generate_data(1000000, i);
            std::string compressed = compress_to_string(data);
            std::string decompressed = decompress_string(compressed, data.size());
            REQUIRE(decompressed == data);
        }
    }
}

TEST_CASE("Compression to files", "[zstdutil]") {
    SECTION("empty string") {
        std::string filename = temp_file::create("zstdutil");
        compress_to_file("", filename);
        std::string decompressed = decompress_file(filename, 0);
        REQUIRE(decompressed.empty());
        temp_file::remove(filename);
    }

    SECTION("random words") {
        for (size_t i = 0; i < 10; i++) {
            std::string data = generate_data(1020, i);
            std::string filename = temp_file::create("zstdutil");
            compress_to_file(data, filename);
            std::string decompressed = decompress_file(filename, data.size());
            REQUIRE(decompressed == data);
            temp_file::remove(filename);
        }
    }

    SECTION("large instance") {
        for (size_t i = 0; i < 3; i++) {
            std::string data = generate_data(1000020, i);
            std::string filename = temp_file::create("zstdutil");
            compress_to_file(data, filename);
            std::string decompressed = decompress_file(filename, data.size());
            REQUIRE(decompressed == data);
            temp_file::remove(filename);
        }
    }
}

TEST_CASE("DecompressThroughDelimiter stops after the requested delimiter", "[zstdutil]") {
    std::string text = "a\tbb\tccc\tdddd\teeeee\tfff";
    std::string compressed;
    REQUIRE(zstdutil::CompressString(text, compressed) == 0);
    ZSTD_DCtx* context = ZSTD_createDCtx();
    std::string decompressed;

    // Chunks from 1 byte, so that a delimiter falls at each place in a chunk, up to the whole text
    for (size_t chunk_size = 1; chunk_size <= text.size() + 1; chunk_size++) {
        CAPTURE(chunk_size);
        REQUIRE(zstdutil::DecompressThroughDelimiter(context, compressed, decompressed, '\t', 5, chunk_size) == 0);
        REQUIRE(decompressed == "a\tbb\tccc\tdddd\teeeee\t");
        REQUIRE(zstdutil::DecompressThroughDelimiter(context, compressed, decompressed, '\t', 1, chunk_size) == 0);
        REQUIRE(decompressed == "a\t");
        // fewer delimiters than asked for gives the whole text
        REQUIRE(zstdutil::DecompressThroughDelimiter(context, compressed, decompressed, '\t', 9, chunk_size) == 0);
        REQUIRE(decompressed == text);
    }

    SECTION("empty text") {
        std::string empty_compressed;
        REQUIRE(zstdutil::CompressString("", empty_compressed) == 0);
        decompressed = "left over";
        REQUIRE(zstdutil::DecompressThroughDelimiter(context, empty_compressed, decompressed, '\t', 5) == 0);
        REQUIRE(decompressed.empty());
    }

    SECTION("a frame cut short is an error") {
        std::string cut = compressed.substr(0, compressed.size() - 2);
        for (size_t chunk_size : {(size_t)1, (size_t)1 << 16}) {
            CAPTURE(chunk_size);
            REQUIRE(zstdutil::DecompressThroughDelimiter(context, cut, decompressed, '\t', 9, chunk_size) != 0);
            REQUIRE(decompressed.empty());
        }
    }

    ZSTD_freeDCtx(context);
}

//------------------------------------------------------------------------------

} // namespace unittest

} // namespace vg
