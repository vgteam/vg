#include "gbwtgraph_helper.hpp"
#include "gbwt_helper.hpp"
#include "gbzgraph.hpp"
#include "gref.hpp"

#include <gbwtgraph/index.h>

#include <algorithm>
#include <limits>
#include <memory>
#include <mutex>

#include <omp.h>
#include <vg/io/alignment_io.hpp>

namespace vg {

//------------------------------------------------------------------------------

// Numerical class constants.

constexpr size_t MinimizerIndexParameters::DEFAULT_THRESHOLD;
constexpr size_t MinimizerIndexParameters::DEFAULT_ITERATIONS;
constexpr size_t MinimizerIndexParameters::MAX_ITERATIONS;
constexpr size_t MinimizerIndexParameters::HASH_TABLE_MIN_WIDTH;
constexpr size_t MinimizerIndexParameters::HASH_TABLE_MAX_WIDTH;
constexpr size_t MinimizerIndexParameters::ZIPCODE_PAYLOAD_SIZE;

// Other static members.
const std::string MinimizerIndexParameters::PAYLOAD_KEY = "payload";

//------------------------------------------------------------------------------

gbwtgraph::GFAParsingParameters get_best_gbwtgraph_gfa_parsing_parameters() {
    gbwtgraph::GFAParsingParameters parameters;
    // Configure GBWTGraph GFA parsing to be as close to the vg GFA parser as we can get.
    // TODO: Make it closer.
    parameters.path_name_formats.clear();

    // Parse panSN with a fragment after it (e.g. HG002#1#chr3#1).
    parameters.path_name_formats.emplace_back(
        gbwtgraph::GFAParsingParameters::PAN_SN_REGEX + "#([0-9][0-9]*)",
        gbwtgraph::GFAParsingParameters::PAN_SN_FIELDS + "F",
        gbwtgraph::GFAParsingParameters::PAN_SN_SENSE
    );

    // Parse panSN with a range after it as a normal but with a fragment based
    // on start position (e.g. HG002#1#chr3[1566235] or HG002#1#chr3[1566235-2397571]).
    parameters.path_name_formats.emplace_back(
        gbwtgraph::GFAParsingParameters::PAN_SN_REGEX + "\\[([0-9][0-9]*)(-[0-9]*)?\\]",
        gbwtgraph::GFAParsingParameters::PAN_SN_FIELDS + "F",
        gbwtgraph::GFAParsingParameters::PAN_SN_SENSE
    );

    // Parse standard panSN as what we think that is (e.g. HG002#1#chr3).
    parameters.path_name_formats.emplace_back(
        gbwtgraph::GFAParsingParameters::PAN_SN_REGEX,
        gbwtgraph::GFAParsingParameters::PAN_SN_FIELDS,
        gbwtgraph::GFAParsingParameters::PAN_SN_SENSE
    );

    // Parse path names with a sample and a contig (e.g. GRCh38#chr3).
    parameters.path_name_formats.emplace_back(
        "(.*)#(.*)",
        "XSC",
        PathSense::HAPLOTYPE
    );

    // Parse paths with just a name and a range as generic paths with a contig
    // and a fragment. Sample for generic paths gets provided automatically.
    parameters.path_name_formats.emplace_back(
        "(.*)\\[([0-9][0-9]*)(-[0-9]*)?\\]",
        "XCF",
        PathSense::GENERIC
    );

    // Parse paths with nothing to distinguish them the default way (as generic named paths)
    parameters.path_name_formats.emplace_back(
        gbwtgraph::GFAParsingParameters::DEFAULT_REGEX,
        gbwtgraph::GFAParsingParameters::DEFAULT_FIELDS,
        gbwtgraph::GFAParsingParameters::DEFAULT_SENSE
    );

    return parameters;
}

void load_gbwtgraph(gbwtgraph::GBWTGraph& graph, gbwt::GBWT& index, const std::string& filename, bool show_progress) {
    if (show_progress) {
        std::cerr << "Loading GBWTGraph from " << filename << std::endl;
    }

    // This mimics Simple-SDS serialization.
    try {
        std::ifstream in(filename, std::ios_base::binary);
        if (!in) {
            throw sdsl::simple_sds::CannotOpenFile(filename, false);
        }
        in.exceptions(std::ifstream::badbit | std::ifstream::failbit | std::ifstream::eofbit);
        graph.simple_sds_load(in, index);
        in.close();
    } catch (const std::runtime_error& e) {
        std::cerr << "error: [load_gbwtgraph()] cannot load GBWTGraph " << filename << ": " << e.what() << std::endl;
        std::exit(EXIT_FAILURE);
    }
}

void load_gbz(gbwtgraph::GBZ& gbz, const std::string& filename, bool show_progress) {
    if (show_progress) {
        std::cerr << "Loading GBZ from " << filename << std::endl;
    }
    try {
        sdsl::simple_sds::load_from(gbz, filename);
    } catch (const std::runtime_error& e) {
        std::cerr << "error: [load_gbz()] cannot load GBZ " << filename << ": " << e.what() << std::endl;
        std::exit(EXIT_FAILURE);
    }
}

void load_gbz(gbwt::GBWT& index, gbwtgraph::GBWTGraph& graph, const std::string& filename, bool show_progress) {
    if (show_progress) {
        std::cerr << "Loading GBWT and GBWTGraph from " << filename << std::endl;
    }
    gbwtgraph::GBZ loaded;
    try {
        sdsl::simple_sds::load_from(loaded, filename);
    } catch (const std::runtime_error& e) {
        std::cerr << "error: [load_gbz()] cannot load GBZ " << filename << ": " << e.what() << std::endl;
        std::exit(EXIT_FAILURE);
    }
    index = std::move(loaded.index);
    graph = std::move(loaded.graph);
    graph.set_gbwt_address(index); // We moved the GBWT out from the GBZ, so we have to update the pointer.
}

void load_gbz(gbwtgraph::GBZ& gbz, const std::string& gbwt_name, const std::string& graph_name, bool show_progress) {
    gbz = gbwtgraph::GBZ();
    load_gbwt(gbz.index, gbwt_name, show_progress);
    load_gbwtgraph(gbz.graph, gbz.index, graph_name, show_progress);
}

void load_minimizer(gbwtgraph::DefaultMinimizerIndex& index, const std::string& filename, bool show_progress) {
    if (show_progress) {
        std::cerr << "Loading MinimizerIndex from " << filename << std::endl;
    }

    // This mimics Simple-SDS serialization.
    try {
        std::ifstream in(filename, std::ios_base::binary);
        if (!in) {
            throw sdsl::simple_sds::CannotOpenFile(filename, false);
        }
        in.exceptions(std::ifstream::badbit | std::ifstream::failbit | std::ifstream::eofbit);
        index.deserialize(in);
        in.close();
    } catch (const std::runtime_error& e) {
        std::cerr << "error: [load_minimizer()] cannot load MinimizerIndex " << filename << ": " << e.what() << std::endl;
        std::exit(EXIT_FAILURE);
    }
}

void save_gbwtgraph(const gbwtgraph::GBWTGraph& graph, const std::string& filename, bool show_progress) {
    if (show_progress) {
        std::cerr << "Saving GBWTGraph to " << filename << std::endl;
    }
    try {
        sdsl::simple_sds::serialize_to(graph, filename);
    } catch (const std::runtime_error& e) {
        std::cerr << "error: [save_gbwtgraph()] cannot save GBWTGraph to " << filename << ": " << e.what() << std::endl;
        std::exit(EXIT_FAILURE);
    }
}

void save_gbz(const gbwtgraph::GBZ& gbz, const std::string& filename, bool show_progress) {
    if (show_progress) {
        std::cerr << "Saving GBZ to " << filename << std::endl;
    }
    try {
        sdsl::simple_sds::serialize_to(gbz, filename);
    } catch (const std::runtime_error& e) {
        std::cerr << "error: [save_gbz()] cannot save GBZ to " << filename << ": " << e.what() << std::endl;
        std::exit(EXIT_FAILURE);
    }
}

void save_gbz_version(const gbwtgraph::GBZ& gbz, const std::string& filename, std::uint32_t version, bool show_progress) {
    if (show_progress) {
        std::cerr << "Saving GBZ (version " << version << ") to " << filename << std::endl;
    }
    try {
        std::ofstream out(filename, std::ios_base::binary);
        if (!out) {
            throw sdsl::simple_sds::CannotOpenFile(filename, true);
        }
        out.exceptions(std::ofstream::badbit | std::ofstream::failbit);
        gbz.simple_sds_serialize_version(out, version);
        out.close();
    } catch (const std::runtime_error& e) {
        std::cerr << "error: [save_gbz_version()] cannot save GBZ (version " << version << ") to " << filename << ": " << e.what() << std::endl;
        std::exit(EXIT_FAILURE);
    }
}

void save_gbz(const gbwt::GBWT& index, gbwtgraph::GBWTGraph& graph, const std::string& filename, bool show_progress) {
    if (show_progress) {
        std::cerr << "Saving GBWT and GBWTGraph to " << filename << std::endl;
    }

    // This mimics Simple-SDS serialization.
    try {
        std::ofstream out(filename, std::ios_base::binary);
        if (!out) {
            throw sdsl::simple_sds::CannotOpenFile(filename, true);
        }
        out.exceptions(std::ofstream::badbit | std::ofstream::failbit);
        gbwtgraph::GBZ::simple_sds_serialize(index, graph, out);
        out.close();
    } catch (const std::runtime_error& e) {
        std::cerr << "error: [save_gbz()] cannot save GBWT and GBWTGraph to " << filename << ": " << e.what() << std::endl;
        std::exit(EXIT_FAILURE);
    }
}

void save_gbz(const gbwtgraph::GBZ& gbz, const std::string& gbwt_name, const std::string& graph_name, bool show_progress) {
    save_gbwt(gbz.index, gbwt_name, show_progress);
    save_gbwtgraph(gbz.graph, graph_name, show_progress);
}

void save_minimizer(const gbwtgraph::DefaultMinimizerIndex& index, const std::string& filename, bool show_progress) {
    if (show_progress) {
        std::cerr << "Saving MinimizerIndex to " << filename << std::endl;
    }

    try {
        std::ofstream out(filename, std::ios_base::binary);
        if (!out) {
            throw sdsl::simple_sds::CannotOpenFile(filename, true);
        }
        out.exceptions(std::ofstream::badbit | std::ofstream::failbit);
        index.serialize(out);
        out.close();
    } catch (const std::runtime_error& e) {
        std::cerr << "error: [save_minimizer()] cannot save MinimizerIndex to " << filename << ": " << e.what() << std::endl;
        std::exit(EXIT_FAILURE);
    }
}

//------------------------------------------------------------------------------

GraphCompatibilityFlags operator|(GraphCompatibilityFlags a, GraphCompatibilityFlags b) {
    return static_cast<GraphCompatibilityFlags>(static_cast<int>(a) | static_cast<int>(b));
}

GraphCompatibilityFlags& operator|=(GraphCompatibilityFlags& a, GraphCompatibilityFlags b) {
    a = a | b;
    return a;
}

void require_compatible_graphs_impl(
    const gbwtgraph::GraphName& first_name, const std::string& first_decription,
    const gbwtgraph::GraphName& second_name, const std::string& second_description,
    GraphCompatibilityFlags flags
) {
    if (!(flags & GRAPH_COMPATIBILITY_STRICT)) {
        if (!first_name.has_name() || !second_name.has_name()) {
            return;
        }
    }

    if (first_name.same(second_name)) {
        return;
    }
    if (flags & GRAPH_COMPATIBILITY_SUBGRAPH) {
        if (first_name.subgraph_of(second_name)) {
            return;
        }
    }

    std::cerr << "error: \"" << first_decription << "\" and \"" << second_description << "\" are not compatible" << std::endl;
    std::string relationship = first_name.describe_relationship(second_name, first_decription, second_description);
    std::cerr << relationship << std::endl;
    std::exit(EXIT_FAILURE);
}

void require_compatible_reference(
    const std::string& gaf_filename,
    const HandleGraph* handle_graph, const gbwtgraph::GBZ* gbz,
    bool strict
) {
    if (handle_graph == nullptr && gbz == nullptr) {
        return;
    }

    gbwtgraph::GraphName graph_name;
    if (gbz != nullptr) {
        graph_name = gbz->graph_name();
    } else {
        // GBZGraph is the only HandleGraph implementation that currently supports graph names.
        const GBZGraph* gbz_graph = dynamic_cast<const GBZGraph*>(handle_graph);
        if (gbz_graph == nullptr) {
            return;
        }
        graph_name = gbz_graph->gbz.graph_name();
    }

    // This will exit if the file does not exist and do nothing if the file is stdin ("-").
    std::vector<std::string> gaf_header_lines = vg::io::read_gaf_header_lines(gaf_filename);
    gbwtgraph::GraphName gaf_name(gaf_header_lines);

    GraphCompatibilityFlags flags = GRAPH_COMPATIBILITY_SUBGRAPH;
    if (strict) {
        flags |= GRAPH_COMPATIBILITY_STRICT;
    }
    require_compatible_graphs_impl(gaf_name, "GAF file", graph_name, "reference graph", flags);
}

//------------------------------------------------------------------------------

size_t MinimizerIndexParameters::estimate_keys(size_t sequence_length) const {
    if (this->expected_keys > 0) {
        return this->expected_keys;
    }
    // Expected density of minimizers / closed syncmers in random sequence.
    double density = (this->use_syncmers ? 2.0 / (this->k - this->w_or_s + 1) : 2.0 / (this->w_or_s + 1));
    return sequence_length * density * KEY_ESTIMATE_FACTOR;
}

std::string MinimizerIndexParameters::validate() const {
    if (this->k < 1 || this->k > gbwtgraph::DefaultMinimizerIndex::key_type::KMER_MAX_LENGTH) {
        return "k-mer length must be between 1 and " + std::to_string(gbwtgraph::DefaultMinimizerIndex::key_type::KMER_MAX_LENGTH);
    }

    if (this->use_syncmers) {
        if (this->w_or_s < 1 || this->w_or_s > this->k) {
            return "s-mer length must be between 1 and k-mer length when using syncmers";
        }
        if (this->use_weighted_minimizers) {
            return "weighted minimizers cannot be used with syncmers";
        }
    } else {
        if (this->w_or_s < 1) {
            return "window length must be at least 1 when using minimizers";
        }
    }

    if (this->use_weighted_minimizers) {
        if (this->iterations > MAX_ITERATIONS) {
            return "number of iterations must be at most " + std::to_string(MAX_ITERATIONS) + " when using weighted minimizers";
        }
        if (this->hash_table_width != 0 &&
            (this->hash_table_width < HASH_TABLE_MIN_WIDTH || this->hash_table_width > HASH_TABLE_MAX_WIDTH)) {
            return "hash table width must be between " + std::to_string(HASH_TABLE_MIN_WIDTH) +
                   " and " + std::to_string(HASH_TABLE_MAX_WIDTH) + " when using weighted minimizers";
        }
    }

    return "";
}

std::string MinimizerIndexParameters::payload_str(PayloadType type) {
    switch (type) {
        case PAYLOAD_NONE:
            return "none";
        case PAYLOAD_ZIPCODES:
            return "zipcodes";
        case PAYLOAD_ZIPCODES_WITH_PATHS:
            return "zipcodes with paths";
        default:
            return "unknown";
    }
}

size_t trailing_zeros(size_t value) {
    size_t result = 0;
    if (value == 0) {
        return result;
    }
    while ((value & 1) == 0) {
        value >>= 1;
        result++;
    }
    return result;
}

size_t estimate_hash_table_size(const gbwtgraph::GBZ& gbz, bool progress) {
    if (progress) {
        std::cerr << "Estimating genome size" << std::endl;
    }
    size_t genome_size = 0;

    // Collect all reference and non-alt generic paths by sample.
    vg::hash_map<gbwt::size_type, std::vector<path_handle_t>> paths_by_ref_sample;
    std::vector<path_handle_t> generic_paths;
    for (const gbwtgraph::NamedPath& named_path : gbz.graph.named_paths) {
        if (named_path.sense == PathSense::REFERENCE) {
            path_handle_t path_handle = gbz.graph.path_to_handle(named_path.id);
            std::string path_name = gbz.graph.get_path_name(path_handle);
            if (!GrefCover::is_gref_fragment(path_name)) {
                // If this is a gref sample, only consider the primary reference and ignore the fragments.
                gbwt::PathName gbwt_name = gbz.index.metadata.path(named_path.id);
                paths_by_ref_sample[gbwt_name.sample].push_back(path_handle);
            }
        } else if (named_path.sense == PathSense::GENERIC) {
            path_handle_t path_handle = gbz.graph.path_to_handle(named_path.id);
            std::string path_name = gbz.graph.get_path_name(path_handle);
            if (!Paths::is_alt(path_name)) {
                generic_paths.push_back(path_handle);
            }
        }
    }

    // First attempt: Genome size is the maximum over reference paths.
    for (const auto& sample_and_paths : paths_by_ref_sample) {
        size_t sample_size = 0;
        for (path_handle_t path_handle : sample_and_paths.second) {
            gbz.graph.for_each_step_in_path(path_handle, [&](const step_handle_t& step_handle) {
                handle_t handle = gbz.graph.get_handle_of_step(step_handle);
                sample_size += gbz.graph.get_length(handle);
            });
        }
        if (progress && sample_size > 0) {
            std::string sample_name = gbz.index.metadata.sample(sample_and_paths.first);
            std::cerr << "Estimated size based on reference sample " << sample_name << ": " << sample_size << std::endl;
        }
        genome_size = std::max(genome_size, sample_size);
    }
    if (progress && genome_size > 0) {
        std::cerr << "Estimated size based on reference paths: " << genome_size << std::endl;
    }

    // Second attempt: Genome size is the total length of generic paths.
    if (genome_size == 0) {
        for (path_handle_t path_handle : generic_paths) {
            gbz.graph.for_each_step_in_path(path_handle, [&](const step_handle_t& step_handle) {
                handle_t handle = gbz.graph.get_handle_of_step(step_handle);
                genome_size += gbz.graph.get_length(handle);
            });
        }
        if (progress && genome_size > 0) {
            std::cerr << "Estimated size based on generic paths: " << genome_size << std::endl;
        }
    }

    // Third attempt: Genome size is the total sequence length in the graph.
    if (genome_size == 0) {
        gbz.graph.for_each_handle([&](const handle_t& handle) {
            genome_size += gbz.graph.get_length(handle);
        });
        if (progress) {
            std::cerr << "Estimated size based on total sequence length: " << genome_size << std::endl;
        }
    }

    // Genome size / 2 should be a reasonably tight upper bound for the number of kmers
    // with any specific base in the middle position.
    size_t hash_table_size = gbwtgraph::KmerIndex<gbwtgraph::Key64>::minimum_size(genome_size / 2);
    if (progress) {
        std::cerr << "Estimated hash table size: 2^" << trailing_zeros(hash_table_size) << std::endl; 
    }

    return hash_table_size;
}

using key_type = gbwtgraph::DefaultMinimizerIndex::key_type;
using code_type = gbwtgraph::KmerEncoding::code_type;
using payload_t = ZipCode::payload_type;

// The space-efficient algorithm of gbwtgraph::frequent_kmers(), with each pass's hash table split
// into shards that threads fill at the same time.
//
// Returns the kmers with more than `threshold` hits (distinct graph positions) in the haplotypes,
// treating a kmer and its reverse complement as the same kmer, in sorted order. Like the library
// function, this makes four passes over the haplotypes, one for each middle base, and counts each
// pass in `hash_table_size` cells. The library inserts every kmer into one table inside a critical
// section, so threads mostly wait for each other. Here the cells are split into shards chosen by
// the high bits of the kmer hash, each with its own lock. A kmer always goes to the same shard, so
// the shards hold what the single table would, and the result is the same. The one difference is
// that a kmer's hits are no longer added once it has more than `threshold` of them: it is frequent
// by then whatever follows. Memory use is the same, less the hits not kept.
static std::vector<key_type> sharded_frequent_kmers(const gbwtgraph::GBWTGraph& graph, size_t k,
                                                    size_t threshold, size_t hash_table_size,
                                                    bool progress) {
    using index_type = gbwtgraph::KmerIndex<key_type>;
    using kmer_type = gbwtgraph::Kmer<key_type>;
    using value_type = gbwtgraph::KmerEncoding::value_type;
    using multi_value_type = gbwtgraph::KmerEncoding::multi_value_type;

    // 2^10 shards, so that dozens of threads rarely want the same shard at the same time, unless
    // that would make a shard smaller than the smallest hash table.
    size_t shard_bits = 10;
    while (shard_bits > 0 && (hash_table_size >> shard_bits) < index_type::INITIAL_CAPACITY) {
        shard_bits--;
    }
    const size_t shard_count = size_t(1) << shard_bits;
    const size_t shard_cells = hash_table_size >> shard_bits;
    // A hash table finds a cell from the low bits of the hash, so the shard comes from the high bits.
    auto shard_of = [shard_bits](size_t hash) -> size_t {
        return (shard_bits == 0 ? 0 : hash >> (std::numeric_limits<size_t>::digits - shard_bits));
    };

    struct alignas(gbwtgraph::CACHE_LINE_SIZE) Shard {
        std::mutex mutex;
        index_type index;
        explicit Shard(size_t cells) : index(cells, 0) {}
    };

    // A kmer occurrence waiting in a thread's cache. Sorting by hash first groups them by shard.
    struct Occurrence {
        key_type key;
        size_t hash;
        gbwtgraph::Position pos;

        bool operator<(const Occurrence& another) const {
            if (this->hash != another.hash) {
                return this->hash < another.hash;
            }
            if (this->key != another.key) {
                return this->key < another.key;
            }
            return this->pos < another.pos;
        }
        bool operator==(const Occurrence& another) const {
            return this->key == another.key && this->pos == another.pos;
        }
    };
    struct alignas(gbwtgraph::CACHE_LINE_SIZE) Cache {
        std::vector<Occurrence> data;
    };
    // Flush a thread's cache when it holds about 32 kmers per shard, so that taking a lock pays off.
    const size_t cache_size = std::max(size_t(1024), 32 * shard_count);
    const int threads = omp_get_max_threads();

    std::vector<key_type> result;
    for (char base : { 'A', 'C', 'G', 'T' }) {
        double pass_start = gbwt::readTimer();

        // Creating a hash table writes all of its cells, so create the shards in parallel.
        std::vector<std::unique_ptr<Shard>> shards(shard_count);
        #pragma omp parallel for schedule(dynamic, 1)
        for (size_t i = 0; i < shard_count; i++) {
            shards[i].reset(new Shard(shard_cells));
        }

        std::vector<Cache> cache(threads);
        auto flush_cache = [&](int thread_id) {
            std::vector<Occurrence>& data = cache[thread_id].data;
            std::sort(data.begin(), data.end());
            data.erase(std::unique(data.begin(), data.end()), data.end());
            for (size_t start = 0, end = 0; start < data.size(); start = end) {
                size_t shard = shard_of(data[start].hash);
                end = start + 1;
                while (end < data.size() && shard_of(data[end].hash) == shard) {
                    end++;
                }
                std::lock_guard<std::mutex> lock(shards[shard]->mutex);
                index_type& index = shards[shard]->index;
                for (size_t i = start; i < end; i++) {
                    // A kmer with more than `threshold` hits is frequent already. Skipping its
                    // further hits keeps the most repeated kmers from holding up their shard.
                    if (index.count(data[i].key, data[i].hash) > threshold) {
                        continue;
                    }
                    index.insert(data[i].key, value_type(data[i].pos, nullptr), data[i].hash);
                }
            }
            data.clear();
        };

        // The same kmers at the same positions as gbwtgraph::build_kmer_index() with this middle base.
        auto find_kmers = [&](const std::vector<handle_t>& traversal, const std::string& seq) {
            std::vector<kmer_type> kmers = gbwtgraph::canonical_kmers<key_type>(seq, k);
            auto iter = traversal.begin();
            size_t node_start = 0;
            int thread_id = omp_get_thread_num();
            std::vector<Occurrence>& data = cache[thread_id].data;
            for (const kmer_type& kmer : kmers) {
                if (kmer.empty() || kmer.key.access(k, k / 2) != base) {
                    continue;
                }
                // Find the node covering the kmer starting position.
                size_t node_length = graph.get_length(*iter);
                while (node_start + node_length <= kmer.offset) {
                    node_start += node_length;
                    ++iter;
                    node_length = graph.get_length(*iter);
                }
                gbwtgraph::pos_t pos { graph.get_id(*iter), graph.get_is_reverse(*iter), kmer.offset - node_start };
                if (kmer.is_reverse) {
                    pos = gbwtgraph::reverse_base_pos(pos, node_length);
                }
                data.push_back({ kmer.key, kmer.hash, gbwtgraph::Position(pos) });
            }
            if (data.size() >= cache_size) {
                flush_cache(thread_id);
            }
        };
        gbwtgraph::for_each_haplotype_window(graph, k, find_kmers, threads > 1);
        #pragma omp parallel for schedule(dynamic, 1)
        for (int thread_id = 0; thread_id < threads; thread_id++) {
            flush_cache(thread_id);
        }

        // Select the frequent kmers, freeing each shard after it.
        std::vector<std::vector<key_type>> selected(shard_count);
        #pragma omp parallel for schedule(dynamic, 1)
        for (size_t i = 0; i < shard_count; i++) {
            shards[i]->index.for_each_kmer([&](key_type key, multi_value_type values) {
                if (threshold == 0 || values.second > threshold) {
                    selected[i].push_back(key);
                    selected[i].back().clear_pointer();
                }
            });
            shards[i].reset();
        }
        size_t found = 0;
        for (const std::vector<key_type>& keys : selected) {
            result.insert(result.end(), keys.begin(), keys.end());
            found += keys.size();
        }
        if (progress) {
            std::cerr << "Middle base " << base << ": " << found << " kmers with more than " << threshold
                      << " hits in " << (gbwt::readTimer() - pass_start) << " seconds" << std::endl;
        }
    }

    gbwt::parallelQuickSort(result.begin(), result.end());
    return result;
}

std::vector<key_type> find_frequent_kmers(const gbwtgraph::GBZ& gbz, const MinimizerIndexParameters& params) {
    std::vector<key_type> frequent_kmers;
    if (!params.use_weighted_minimizers) {
        return frequent_kmers;
    }

    double start = gbwt::readTimer();
    if (params.progress) {
        std::string algorithm = (params.space_efficient_counting ? "space-efficient" : "fast");
        std::cerr << "Finding frequent kmers using the " << algorithm << " algorithm" << std::endl;
    }
    size_t hash_table_size = 0;
    if (params.hash_table_width == 0) {
        hash_table_size = estimate_hash_table_size(gbz, params.progress);
    } else {
        hash_table_size = size_t(1) << params.hash_table_width;
    }
    if (params.space_efficient_counting) {
        frequent_kmers = sharded_frequent_kmers(gbz.graph, params.k, params.threshold, hash_table_size, params.progress);
    } else {
        frequent_kmers = gbwtgraph::frequent_kmers<gbwtgraph::Key64>(
            gbz.graph, params.k, params.threshold, false, hash_table_size
        );
    }
    if (params.progress) {
        double seconds = gbwt::readTimer() - start;
        std::cerr << "Found " << frequent_kmers.size() << " kmers with more than " << params.threshold << " hits in " << seconds << " seconds" << std::endl;
    }

    return frequent_kmers;
}

// Fills `payload_by_offset` with the zipcode payload for every node.
// The vector is dense-indexed by `(node_id - min_node_id)`, not by the node id
// itself; it must be pre-sized so that the largest offset fits, and slots for
// node ids that do not exist in the graph stay at `MIPayload::NO_CODE`.
// Oversized zipcodes are appended to `oversized_zipcodes` if non-null, and the 
// payload stores their offset inside that collection. 
// Filling runs in parallel: every node writes to a
// disjoint slot, and access to `oversized_zipcodes` is serialised.
void cache_payloads(
    const gbwtgraph::GBZ& gbz,
    const SnarlDistanceIndex& distance_index,
    std::vector<payload_t>& payload_by_offset,
    nid_t min_node_id,
    ZipCodeCollection* oversized_zipcodes,
    bool progress
) {
    double start = gbwt::readTimer();
    if (progress) {
        std::cerr << "Caching payloads" << std::endl;
    }

    const handlegraph::HandleGraph* graph_ptr = (const handlegraph::HandleGraph*) &gbz.graph;

    double total_zipcode_time = 0.0, total_decoder_time = 0.0;
    std::atomic<uint64_t> node_count = 0;
    gbz.graph.for_each_handle([&](const handle_t& handle) {
        nid_t node_id = gbz.graph.get_id(handle);
        pos_t pos = make_pos_t(node_id, false, 0);
        ZipCode zipcode;
        zipcode.fill_in_zipcode_from_pos(distance_index, pos, false, graph_ptr);
        zipcode.fill_in_full_decoder();
        if (++node_count % 10000 == 0 && progress) {
            double telapsed = gbwt::readTimer() - start;
            #pragma omp critical (cerr)
            std::cerr << "  Cached " << node_count << " nodes in " << telapsed << "s" << std::endl;
        }

        payload_t payload = zipcode.get_payload_from_zip();
        if (payload == MIPayload::NO_CODE && oversized_zipcodes != nullptr) {
            // The zipcode is too large for the payload field.
            // Add it to the oversized zipcode list.
            zipcode.fill_in_full_decoder();
            size_t offset;
            #pragma omp critical (oversized_zipcodes)
            {
                offset = oversized_zipcodes->size();
                oversized_zipcodes->emplace_back(zipcode);
            }
            payload = { 0, offset };
        }
        payload_by_offset[node_id - min_node_id] = payload;
    }, true);

    if (progress) {
        double seconds = gbwt::readTimer() - start;
        std::cerr << "Cached payloads in " << seconds << " seconds" << std::endl;
    }
}

gbwtgraph::DefaultMinimizerIndex build_minimizer_index(
    const gbwtgraph::GBZ& gbz,
    const SnarlDistanceIndex* distance_index,
    ZipCodeCollection* oversized_zipcodes,
    const MinimizerIndexParameters& params,
    bool require_path_payloads
) {
    double start = gbwt::readTimer();

    Logger logger("build_minimizer_index");

    // Minimal validation to avoid inconsistent parameters that would
    // otherwise require manual handling.
    std::string err = params.validate();
    if (!err.empty()) {
        logger.error() << err << std::endl;
    }

    // Count the distinct samples that we might use for the payload.
    // TODO: We're counting the magic generic samples here.
    size_t sample_count = gbz.graph.index->metadata.sample_names.size();

    // Consider reasons we can't index paths.
    // Don't put the paths in if we think they won't fit.
    bool too_many_samples = sample_count > gbwtgraph::MAX_PATH_IDS;
    // Don't put the paths in if they would fit but were generated as a path
    // cover.
    bool has_path_cover = false;
    if (!too_many_samples) {
        // Check if any samples in the GBZ are path cover samples
        for (size_t i = 0; i < sample_count; i++) {
            // Look at the name of each sample
            std::string sample_name = gbz.graph.index->metadata.sample(i);
            // See if it starts with the path cover prefix.
            // TODO: Use C++20 starts_with when available
            // See <https://stackoverflow.com/a/40441240>
            if (sample_name.rfind(gbwtgraph::COVER_PATH_SAMPLE_PREFIX, 0) == 0) {
                has_path_cover = true;
                break;
            }
        }
    }

    // Determine payload size and type code.
    size_t payload_size = 0;
    MinimizerIndexParameters::PayloadType payload_type = MinimizerIndexParameters::PAYLOAD_NONE;
    if (distance_index != nullptr) {
        payload_size = MinimizerIndexParameters::ZIPCODE_PAYLOAD_SIZE;
        if (!too_many_samples && !has_path_cover) {
            // We can track the paths for recombination-aware mapping
            payload_size++;
            payload_type = MinimizerIndexParameters::PAYLOAD_ZIPCODES_WITH_PATHS;
        } else {
            payload_type = MinimizerIndexParameters::PAYLOAD_ZIPCODES;
        }
    }
    if (require_path_payloads && payload_type != MinimizerIndexParameters::PAYLOAD_ZIPCODES_WITH_PATHS) {
        // We want to bail out before doing all the indexing if we aren't going to have path info.
        std::stringstream ss;
        ss << "Cannot build minimizer index supporting recombination-aware mapping";
        if (too_many_samples) {
            ss << " because GBZ contains " << sample_count << " samples, more than the limit of " << gbwtgraph::MAX_PATH_IDS;
        } else if (has_path_cover) {
            ss << " because GBZ contains path cover samples starting with \""
                << gbwtgraph::COVER_PATH_SAMPLE_PREFIX << "\"";
        }
        ss << std::endl;
        logger.error() << ss.str();
    }
    std::string payload_str = MinimizerIndexParameters::payload_str(payload_type);

    // Create an empty minimizer index with a pre-sized hash table.
    std::vector<key_type> frequent_kmers = find_frequent_kmers(gbz, params);
    gbwtgraph::DefaultMinimizerIndex index(params.k, params.w_or_s, payload_size, params.use_syncmers);
    std::vector<size_t> length_by_thread(omp_get_max_threads(), 0);
    gbz.graph.for_each_handle([&](const handle_t& handle) {
        length_by_thread[omp_get_thread_num()] += gbz.graph.get_length(handle);
    }, true);
    size_t sequence_length = 0;
    for (size_t length : length_by_thread) {
        sequence_length += length;
    }
    size_t expected_keys = params.estimate_keys(sequence_length);
    index.reserve(expected_keys);
    if (params.progress) {
        logger.info() << "Expecting " << expected_keys << " keys in " << sequence_length << " bp of sequence; "
                      << "initial hash table size " << index.cell_count() << std::endl;
    }
    if (params.use_weighted_minimizers && !frequent_kmers.empty()) {
        index.add_frequent_kmers(frequent_kmers, params.iterations);
    }
    index.set_tag(MinimizerIndexParameters::PAYLOAD_KEY, payload_str);

    // Build the index.
    if (params.progress) {
        auto s = logger.info() << "Building MinimizerIndex with k = " << index.k();
        if (index.uses_syncmers()) {
            s << ", s = " << index.s();
        } else {
            s << ", w = " << index.w();
        }
        s << ", payload = " << payload_str << std::endl;
    }

    if (distance_index == nullptr) {
        gbwtgraph::index_haplotypes(gbz, index, [](const pos_t&) { return nullptr; });
    } else {
        // Cache payloads before building the index.
        // A zipcode only depends on the node id. The cache is a dense vector indexed
        // by (node_id - min_node_id), not by the node id itself: this lets us
        // fill it in parallel without synchronisation, since every node writes
        // to a disjoint slot.
        nid_t min_node_id = gbz.graph.min_node_id();
        nid_t max_node_id = gbz.graph.max_node_id();
        std::vector<payload_t> payload_by_offset(max_node_id - min_node_id + 1, MIPayload::NO_CODE);
        cache_payloads(gbz, *distance_index, payload_by_offset, min_node_id, oversized_zipcodes, params.progress);

        auto get_payload = [&](const pos_t& pos) -> const code_type* {
            nid_t nid = id(pos);
            if (nid < min_node_id || nid - min_node_id >= payload_by_offset.size()) {
                return reinterpret_cast<const code_type*>(&MIPayload::NO_CODE);
            }
            return reinterpret_cast<const code_type*>(&payload_by_offset[nid - min_node_id]);
        };
        if (payload_type == MinimizerIndexParameters::PAYLOAD_ZIPCODES_WITH_PATHS) {
            gbwtgraph::index_haplotypes_with_paths(gbz, index, get_payload);
        } else {
            gbwtgraph::index_haplotypes(gbz, index, get_payload);
        }
    }

    // Index statistics.
    if (params.progress) {
        logger.info() << index.size() << " keys (" << index.unique_keys() << " unique)" << std::endl;
        logger.info() << "Minimizer occurrences: " << index.number_of_values() << std::endl;
        logger.info() << "Load factor: " << index.load_factor() << std::endl;
        double seconds = gbwt::readTimer() - start;
        logger.info() << "Construction time: " << seconds << " seconds" << std::endl;
    }

    return index;
}

void require_payload(const gbwtgraph::DefaultMinimizerIndex& index, MinimizerIndexParameters::PayloadType expected_payload) {
    std::string found = index.get_tag(MinimizerIndexParameters::PAYLOAD_KEY);
    std::string expected_str = MinimizerIndexParameters::payload_str(expected_payload);
    if (found != expected_str) {
        std::cerr << "error: expected a minimizer index with payload type \""
            << expected_str << "\" but found \"" << found << "\"" << std::endl;
        std::exit(EXIT_FAILURE);
    }
}

void require_payload(
    const gbwtgraph::DefaultMinimizerIndex& index,
    const std::vector<MinimizerIndexParameters::PayloadType>& expected_payloads
) {
    std::string found = index.get_tag(MinimizerIndexParameters::PAYLOAD_KEY);
    for (MinimizerIndexParameters::PayloadType type : expected_payloads) {
        std::string expected_str = MinimizerIndexParameters::payload_str(type);
        if (found == expected_str) {
            return;
        }
    }
    std::cerr << "error: expected a minimizer index with one of payload types {";
    for (size_t i = 0; i < expected_payloads.size(); ++i) {
        std::cerr << " \"" << MinimizerIndexParameters::payload_str(expected_payloads[i]) << "\"";
        if (i + 1 < expected_payloads.size()) {
            std::cerr << ",";
        }
    }
    std::cerr << " } but found \"" << found << "\"" << std::endl;
    std::exit(EXIT_FAILURE);
}

// TODO: I couldn't figure out a way to factor out a checker/stringifier
// function and share code between require_payload() and has_payload() without
// some cost for the abstraction.

bool has_payload(const gbwtgraph::DefaultMinimizerIndex& index, MinimizerIndexParameters::PayloadType payload) {
    std::string found = index.get_tag(MinimizerIndexParameters::PAYLOAD_KEY);
    std::string expected_str = MinimizerIndexParameters::payload_str(payload);
    return found == expected_str;
}

bool has_payload(
    const gbwtgraph::DefaultMinimizerIndex& index,
    const std::vector<MinimizerIndexParameters::PayloadType>& payloads
) {
    std::string found = index.get_tag(MinimizerIndexParameters::PAYLOAD_KEY);
    for (MinimizerIndexParameters::PayloadType type : payloads) {
        std::string expected_str = MinimizerIndexParameters::payload_str(type);
        if (found == expected_str) {
            return true;
        }
    }
    return false;
}

//------------------------------------------------------------------------------

/// Return a mapping of the original segment ids to a list of chopped node ids
/// (mimicking logic and interface from function of same name in gbwt_helper.cpp)
unordered_map<string, vector<nid_t>> load_translation_map(const gbwtgraph::GBWTGraph& graph) {
    unordered_map<string, vector<nid_t>> translation_map;
    graph.for_each_segment([&](const std::string& segment_id, std::pair<nid_t, nid_t> nodes) -> bool {
            vector<nid_t>& val = translation_map[segment_id];
            val.reserve(nodes.second - nodes.first);
            for (nid_t node_id = nodes.first; node_id < nodes.second; ++node_id) {
                val.push_back(node_id);
            }
            return true;
        });
    return translation_map;
}

/// Return a backwards mapping of chopped node to original segment position (id,offset pair)
/// (mimicking logic and interface from function of same name in gbwt_helper.cpp)
unordered_map<nid_t, pair<string, size_t>> load_translation_back_map(const gbwtgraph::GBWTGraph& graph) {
    unordered_map<nid_t, pair<string, size_t>> translation_back_map;
    graph.for_each_segment([&](const std::string& segment_id, std::pair<nid_t, nid_t> nodes) -> bool {
            size_t offset = 0;
            for (nid_t node_id = nodes.first; node_id < nodes.second; ++node_id) {
                translation_back_map[node_id] = make_pair(segment_id, offset);
                offset += graph.get_length(graph.get_handle(node_id));
            }
            return true;
        });
                
    return translation_back_map;
}

//------------------------------------------------------------------------------

std::string to_string_gbwtgraph(handle_t handle) {
    return to_string_gbwtgraph(gbwtgraph::GBWTGraph::handle_to_node(handle));
}

std::string to_string_gbwtgraph(gbwt::node_type node) {
    return std::string("(") + std::to_string(gbwt::Node::id(node)) + std::string(", ") + std::to_string(gbwt::Node::is_reverse(node)) + std::string(")");
}

//------------------------------------------------------------------------------

} // namespace vg
