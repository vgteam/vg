/**
 * \file lift_main.cpp: lift features on a cover or on paths to the graph, the gref and the paths
 */

#include <getopt.h>
#include <omp.h>

#include <algorithm>
#include <fstream>
#include <iostream>
#include <limits>
#include <sstream>
#include <unordered_set>

#include <htslib/hts.h>
#include <htslib/kstring.h>

#include "subcommand.hpp"
#include "../feature_lift.hpp"
#include "../gbwtgraph_helper.hpp"
#include "../gref.hpp"
#include "../nested_variants.hpp"
#include "../utility.hpp"
#include "../vcf_alleles.hpp"

using namespace std;
using namespace vg;
using namespace vg::subcommand;

void help_lift(char** argv) {
    cerr << "usage: " << argv[0] << " lift [options] graph.gbz features.bed > features.gaf" << endl
         << "       " << argv[0] << " lift [options] graph.gbz variants.vcf > variants.lifted.vcf" << endl
         << "Lift features to the graph, the gref and the paths that visit them." << endl
         << endl
         << "BED features on gref paths, tigs of vg unitigs, or other paths of the GBZ (named" << endl
         << "without subrange or phase block, in coordinates of the full path) are written as" << endl
         << "GAF, each feature once, with an ID (f1, f2, ...) as its query name and the tags:" << endl
         << "  sp:i  visits of the whole walk of the feature by paths other than gref paths" << endl
         << "  gr:Z  gref placement, as in vg unitigs" << endl
         << "  pc:Z  path coordinate: PATH:START-END:STRAND (1-based, inclusive) on the first" << endl
         << "        path, in priority order, that carries the whole feature; gref paths come" << endl
         << "        first" << endl
         << "  an:Z  BED name" << endl
         << endl
         << "The ALT alleles of a VCF, with walks in INFO/AT or in PanGenie variant IDs, are" << endl
         << "written back as VCF with INFO/GR (gref placement) and INFO/PC (path" << endl
         << "coordinate). The variants that alleles carry along gref alt contigs follow as" << endl
         << "records on those contigs. The VCF must be a regular file, plain, gzip or bgzip." << endl
         << endl
         << "options:" << endl
         << "  -u, --tigs FILE         GAF of the tigs that BED features are on, from" << endl
         << "                          vg unitigs -g" << endl
         << "  -P, --priority PREFIX   for path coordinates off the gref, take paths whose" << endl
         << "                          name starts with PREFIX first (may repeat); then come" << endl
         << "                          reference paths, then the rest by name" << endl
         << "  -c, --canonical FILE    write each feature once to FILE as BED, at its path" << endl
         << "                          coordinate, with the columns of -a" << endl
         << "  -a, --assemblies FILE   write each place where a path visits a feature to FILE" << endl
         << "                          as BED on the full path, with the BED columns of the" << endl
         << "                          feature and then its ID" << endl
         << "  -Q, --paths-by PREFIX   with -a, only write places on paths whose name starts" << endl
         << "                          with PREFIX (may repeat)" << endl
         << "  -m, --min-match F       with -a, write a place wherever a path visits at least" << endl
         << "                          F of the bases of the feature in order, and end each" << endl
         << "                          row with the fraction visited [the whole walk]" << endl
         << "  -b, --blocks            with -a, write places as BED12, with a block for each" << endl
         << "                          stretch that holds feature bases" << endl
         << "      --gref-segs FILE    with a VCF, add INFO/PS (the top-level snarl of the" << endl
         << "                          contig) to the records on alt contigs, from the table" << endl
         << "                          of vg paths --gref-segs" << endl
         << "  -t, --threads N         number of threads to use [all available]" << endl
         << "  -p, --progress          show progress" << endl
         << "  -h, --help              print this help message to stderr and exit" << endl;
}

/// The options and arguments of vg lift.
struct LiftConfig {
    string graph_file;
    /// The BED or VCF of features.
    string input_file;
    /// True if the features are the ALT alleles of a VCF.
    bool vcf_input = false;
    string tigs_file;
    string canonical_file;
    vector<string> priority_prefixes;
    string assemblies_file;
    vector<string> path_prefixes;
    double min_match = 0;
    bool blocks = false;
    bool progress = false;
    string gref_segs_file;

    /**
     * Read the command line.
     *
     * Print the help and exit on -h or an unknown option. Report an error on
     * options that do not go together, and on missing or extra arguments.
     */
    LiftConfig(int argc, char** argv, const Logger& logger);

private:
    /// Read the options, leaving optind at the first argument.
    void read_options(int argc, char** argv, const Logger& logger);
};

LiftConfig::LiftConfig(int argc, char** argv, const Logger& logger) {
    read_options(argc, argv, logger);
    if (assemblies_file.empty() && (!path_prefixes.empty() || min_match > 0 || blocks)) {
        logger.error() << "-Q, -m and -b need -a" << endl;
    }
    if (optind + 2 != argc) {
        logger.error() << "expected a GBZ file and a BED or VCF file" << endl;
    }
    graph_file = require_exists(logger, argv[optind]);
    input_file = argv[optind + 1];
    vcf_input = input_file != "-" && is_variant_file(input_file);
    if (!vcf_input && !gref_segs_file.empty()) {
        logger.error() << "--gref-segs needs a VCF" << endl;
    }
    if (vcf_input && !tigs_file.empty()) {
        logger.error() << "-u needs BED features, and " << input_file << " is a VCF" << endl;
    }
}

void LiftConfig::read_options(int argc, char** argv, const Logger& logger) {
    constexpr int OPT_GREF_SEGS = 1001;

    optind = 2; // force optind past command positional argument
    while (true) {
        static struct option long_options[] = {
            {"gref-segs", required_argument, nullptr, OPT_GREF_SEGS},
            {"tigs", required_argument, nullptr, 'u'},
            {"canonical", required_argument, nullptr, 'c'},
            {"priority", required_argument, nullptr, 'P'},
            {"assemblies", required_argument, nullptr, 'a'},
            {"min-match", required_argument, nullptr, 'm'},
            {"blocks", no_argument, nullptr, 'b'},
            {"paths-by", required_argument, nullptr, 'Q'},
            {"threads", required_argument, nullptr, 't'},
            {"progress", no_argument, nullptr, 'p'},
            {"help", no_argument, nullptr, 'h'},
            {0, 0, 0, 0}
        };
        int option_index = 0;
        int c = getopt_long(argc, argv, "u:c:P:a:m:bQ:t:ph?", long_options, &option_index);
        if (c == -1) {
            break;
        }
        switch (c) {
        case 'u':
            tigs_file = require_exists(logger, optarg);
            break;
        case 'c':
            canonical_file = ensure_writable(logger, optarg);
            break;
        case 'P':
            priority_prefixes.emplace_back(optarg);
            break;
        case 'a':
            assemblies_file = ensure_writable(logger, optarg);
            break;
        case 'm':
            min_match = parse<double>(optarg);
            if (min_match <= 0 || min_match > 1) {
                logger.error() << "-m/--min-match must be in (0, 1]" << endl;
            }
            break;
        case 'b':
            blocks = true;
            break;
        case 'Q':
            path_prefixes.emplace_back(optarg);
            break;
        case 't':
            set_thread_count(logger, optarg);
            break;
        case 'p':
            progress = true;
            break;
        case OPT_GREF_SEGS:
            gref_segs_file = require_exists(logger, optarg);
            break;
        case 'h':
        case '?':
        default:
            help_lift(argv);
            std::exit(EXIT_FAILURE);
        }
    }
}

//------------------------------------------------------------------------------

/// Return true if the name starts with one of the prefixes.
static bool starts_with_any(string_view name, const vector<string>& prefixes) {
    return std::any_of(prefixes.begin(), prefixes.end(), [&](const string& prefix) {
        return name.starts_with(prefix);
    });
}

/// Return the number of features without a path coordinate.
static size_t count_unnamed(const vector<GraphFeature>& features) {
    return std::count_if(features.begin(), features.end(), [](const GraphFeature& feature) {
        return !feature.coordinate.has_value();
    });
}

/// Return the ID of the feature with the given index.
static string feature_id(size_t i) {
    return "f" + to_string(i + 1);
}

/**
 * Return the contents of a text file, plain or compressed, as a stream.
 *
 * @throws std::runtime_error if the file cannot be read, with a message that
 * does not name the file.
 */
static istringstream read_text_file(const string& path) {
    htsFile* file = hts_open(path.c_str(), "r");
    if (file == nullptr) {
        throw runtime_error("cannot open it");
    }
    // htslib reads lines of plain, gzip and bgzip files only, and aborts on
    // the others, such as xz.
    if (enum htsCompression compression = hts_get_format(file)->compression;
        compression != no_compression && compression != gzip && compression != bgzf) {
        hts_close(file);
        throw runtime_error("compressed in a way that vg cannot read; use bgzip or gzip");
    }
    string text;
    kstring_t line = KS_INITIALIZE;
    int status;
    while ((status = hts_getline(file, '\n', &line)) >= 0) {
        text.append(line.s, line.l).push_back('\n');
    }
    ks_free(&line);
    hts_close(file);
    if (status < -1) {
        throw runtime_error("cannot read it");
    }
    return istringstream(text);
}

//------------------------------------------------------------------------------

/// Read the features of a BED file, and warn that BED12 blocks are not lifted.
static vector<BedFeature> read_bed_file(const string& features_file, const Logger& logger, bool progress) {
    vector<BedFeature> bed_features;
    get_input_file(features_file, [&](istream& in) {
        try {
            bed_features = read_bed_features(in);
        } catch (const runtime_error& e) {
            logger.error() << e.what() << endl;
        }
    });
    if (progress) {
        cerr << "[vg lift] " << bed_features.size() << " features" << endl;
    }
    if (std::any_of(bed_features.begin(), bed_features.end(), [](const BedFeature& feature) {
            return feature.fields.size() >= 9;
        })) {
        logger.warn() << "BED12 blocks are not lifted; columns from the 7th on are copied as they are" << endl;
    }
    return bed_features;
}

/// Report an error for a feature that ends past the end of its sequence, or
/// that is on a sequence that is not in the cover or the path directory.
static void check_sequences(const vector<BedFeature>& bed_features, const Cover& cover, const PathDirectory& paths,
                            const LiftConfig& config, const Logger& logger) {
    for (const BedFeature& feature : bed_features) {
        optional<size_t> length = cover.sequence_length(feature.sequence);
        if (length.has_value() && feature.end > *length) {
            logger.error() << "feature " << feature.sequence << ":" << feature.start << "-" << feature.end
                           << " ends past the end of the sequence (" << *length << " bp)" << endl;
        }
        if (!length.has_value() && !paths.has_path(feature.sequence)) {
            logger.error() << "feature on " << feature.sequence << ", which is not a gref path or a path in "
                           << config.graph_file << ", or a tig"
                           << (config.tigs_file.empty() ? " (use -u)" : " in " + config.tigs_file) << endl;
        }
    }
}

/**
 * Lift each feature to the graph, from its sequence in the cover or its path
 * in the directory, in order.
 *
 * A feature on a path lifts only if one fragment of the path holds it. Leave
 * out the features that no fragment holds, and count them in skipped.
 */
static vector<GraphFeature> lift_to_graph(vector<BedFeature> bed_features, const Cover& cover,
                                          const PathDirectory& paths, const gbwtgraph::GBWTGraph& graph,
                                          const GrefIndex* gref, size_t& skipped) {
    vector<GraphFeature> features(bed_features.size());
    // For each feature, 1 if it lifts. Each flag is a byte of its own, so
    // threads can write the flags of different features at once.
    vector<uint8_t> lifted(bed_features.size(), 1);
    #pragma omp parallel for schedule(dynamic, 1024)
    for (size_t i = 0; i < bed_features.size(); i++) {
        BedFeature& feature = bed_features[i];
        optional<WalkInterval> interval;
        if (cover.sequence_length(feature.sequence).has_value()) {
            interval = cover.interval(feature.sequence, feature.start, feature.end);
        } else {
            interval = paths.interval(feature.sequence, feature.start, feature.end);
        }
        if (interval.has_value()) {
            features[i] = make_graph_feature(graph, gref, std::move(*interval), std::move(feature.fields));
        } else {
            lifted[i] = 0;
        }
    }
    skipped = 0;
    for (size_t i = 0; i < features.size(); i++) {
        if (!lifted[i]) {
            skipped++;
        } else if (skipped > 0) {
            features[i - skipped] = std::move(features[i]);
        }
    }
    features.resize(features.size() - skipped);
    return features;
}

/**
 * Read the BED features and lift each to the graph, keeping each feature once.
 *
 * A feature is on a gref path, on a tig in the tigs file, or on a path in the
 * GBZ. Features on a path outside its fragments in the graph are skipped.
 */
static vector<GraphFeature> lift_bed_features(const LiftConfig& config, const gbwtgraph::GBZ& gbz,
                                              const GrefIndex* gref_pointer, const Logger& logger) {
    Cover cover(gbz.graph, gref_pointer);
    vector<BedFeature> bed_features = read_bed_file(config.input_file, logger, config.progress);

    // Find the sequence of each feature: a gref path, a tig, or a path in the
    // GBZ. Load only the tigs and paths that features are on.
    unordered_set<string> wanted;
    for (const BedFeature& feature : bed_features) {
        if (!cover.is_gref_path(feature.sequence)) {
            wanted.insert(feature.sequence);
        }
    }
    if (!wanted.empty() && !config.tigs_file.empty()) {
        get_input_file(config.tigs_file, [&](istream& in) {
            try {
                cover.add_tigs(in, [&](const string& name) { return wanted.contains(name); });
            } catch (const runtime_error& e) {
                logger.error() << e.what() << endl;
            }
        });
    }
    PathDirectory paths(gbz, [&](const string& name) {
        return wanted.contains(name) && !cover.sequence_length(name).has_value();
    });
    check_sequences(bed_features, cover, paths, config, logger);

    size_t skipped = 0;
    vector<GraphFeature> features = lift_to_graph(std::move(bed_features), cover, paths, gbz.graph, gref_pointer,
                                                  skipped);
    if (skipped > 0) {
        logger.warn() << skipped << " features on paths are not within one fragment of the path in "
                      << config.graph_file << " and were skipped" << endl;
    }
    sort_and_merge_features(features);
    if (config.progress) {
        cerr << "[vg lift] " << features.size() << " distinct features in the graph" << endl;
    }
    return features;
}

//------------------------------------------------------------------------------

/// The feature index of an ALT allele without a feature. The VCF gives no walk
/// for it, or its walk has no nodes besides the first and last.
constexpr size_t NO_FEATURE = numeric_limits<size_t>::max();

/// Return the INFO/GR and INFO/PC values of a feature, "." where it has none.
static pair<string, string> lifted_values(const GraphFeature& feature) {
    pair<string, string> values(".", ".");
    if (!feature.placement.text.empty()) {
        // Commas separate the values of the alleles.
        values.first = feature.placement.text;
        std::replace(values.first.begin(), values.first.end(), ',', '|');
    }
    if (feature.coordinate) {
        values.second = feature.coordinate->text();
    }
    return values;
}

/**
 * A VCF of graph variants whose ALT alleles are features to lift.
 *
 * It adds a feature for each ALT allele with bases to place. It also adds one
 * for each variant that the alleles carry along gref alt contigs, unless the
 * VCF already has records on the contigs. It writes the VCF back with the gref
 * placement and path coordinate of each allele, followed by the records of
 * those nested variants.
 */
class LiftedVcf {
public:
    /// Read the VCF, and add the features of its ALT alleles and of their
    /// nested variants to the features.
    LiftedVcf(const string& vcf_file, const gbwtgraph::GBWTGraph& graph, const GrefIndex& gref,
              vector<GraphFeature>& features, const Logger& logger, bool progress);

    /**
     * Write the VCF to standard output with the tags of its ALT alleles,
     * followed by the records of the nested variants.
     *
     * @param features The features, named and placed.
     * @param top_level_snarls The top-level snarl of each alt contig, by its
     * name in the VCF, for the PS of the nested records.
     */
    void write(const vector<GraphFeature>& features, const unordered_map<string, string>& top_level_snarls,
               const Logger& logger) const;

private:
    /**
     * Add a feature for each ALT allele whose walk has nodes besides the
     * first and last, in file order.
     *
     * Each feature is stranded and reads along its allele, so that its
     * placement and path coordinate say which way the allele reads its paths.
     *
     * @returns For each ALT allele, the index of its feature, or NO_FEATURE.
     */
    vector<size_t> add_allele_features(vector<GraphFeature>& features, const GrefIndex* gref, const Logger& logger,
                                       bool progress);
    /// Return true if a record is on a gref alt contig. Such a VCF already
    /// has its nested variants, as vg deconstruct or vg lift wrote them.
    bool has_contig_records(const ContigDecomposer& decomposer, const GrefIndex& gref) const;
    /**
     * Add a feature for the ALT allele of each nested variant, its walk
     * without the first and last nodes, if that has any nodes.
     *
     * @returns For each variant, the index of its feature, or NO_FEATURE.
     */
    vector<size_t> add_nested_features(vector<GraphFeature>& features, const GrefIndex* gref) const;
    /// Return INFO/GR, the gref placement, and INFO/PC, the path coordinate,
    /// for each ALT allele.
    vector<VcfAlleleInfo> lifted_tags(const vector<GraphFeature>& features) const;
    /// Return the INFO/GR and INFO/PC entries of the record of each nested
    /// variant, each starting with ";", or empty if the variant has neither.
    vector<string> nested_tags(const vector<GraphFeature>& features) const;

    string vcf_file;
    const gbwtgraph::GBWTGraph& graph;
    VcfCalls calls;
    /// The variants that the ALT alleles carry along gref alt contigs.
    optional<NestedVariantCatalog> catalog;
    /// The index of the feature of each ALT allele, or NO_FEATURE.
    vector<size_t> allele_features;
    /// The index of the feature of each nested variant, or NO_FEATURE.
    vector<size_t> nested_features;
};

LiftedVcf::LiftedVcf(const string& vcf_file, const gbwtgraph::GBWTGraph& graph, const GrefIndex& gref,
                     vector<GraphFeature>& features, const Logger& logger, bool progress) :
    vcf_file(vcf_file), graph(graph) {
    try {
        calls = read_vcf_calls(vcf_file, graph, vg::get_thread_count());
    } catch (const runtime_error& e) {
        logger.error() << e.what() << endl;
    }
    const GrefIndex* gref_pointer = gref.path_count() > 0 ? &gref : nullptr;
    allele_features = add_allele_features(features, gref_pointer, logger, progress);
    ContigDecomposer decomposer(graph, gref);
    if (has_contig_records(decomposer, gref)) {
        logger.warn() << vcf_file << " already has records on gref alt contigs, so no nested variants "
                      << "are added" << endl;
        return;
    }
    if (gref_pointer == nullptr) {
        return;
    }
    catalog.emplace(calls, decomposer, gref, graph);
    nested_features = add_nested_features(features, gref_pointer);
    if (progress) {
        const auto& contigs = catalog->contigs();
        size_t contigs_with_variants = count_if(contigs.begin(), contigs.end(),
                                                [](const NestedVariantCatalog::Contig& contig) {
                                                    return !contig.variants.empty();
                                                });
        cerr << "[vg lift] " << catalog->variants().size() << " nested variants on " << contigs_with_variants
             << " gref alt contigs, of " << contigs.size() << " that ALT alleles read" << endl;
    }
}

vector<size_t> LiftedVcf::add_allele_features(vector<GraphFeature>& features, const GrefIndex* gref,
                                              const Logger& logger, bool progress) {
    vector<VcfAllele>& alleles = calls.alleles;
    vector result(alleles.size(), NO_FEATURE);
    size_t first_feature = features.size();
    size_t without_walk = 0;
    size_t foreign = 0;
    string foreign_example;
    for (size_t i = 0; i < alleles.size(); i++) {
        if (alleles[i].walk.empty()) {
            without_walk++;
        }
        if (!alleles[i].holds_alt) {
            if (foreign == 0) {
                foreign_example = alleles[i].name;
            }
            foreign++;
        }
        if (alleles[i].interval) {
            result[i] = features.size();
            features.emplace_back();
        }
    }
    #pragma omp parallel for schedule(dynamic, 1024)
    for (size_t i = 0; i < alleles.size(); i++) {
        if (result[i] != NO_FEATURE) {
            features[result[i]] = make_graph_feature(graph, gref, std::move(*alleles[i].interval),
                                                     { alleles[i].name, "0", "+" },
                                                     alleles[i].walk.front(), alleles[i].walk.back());
        }
    }
    if (progress) {
        cerr << "[vg lift] " << alleles.size() << " ALT alleles, " << (features.size() - first_feature)
             << " with bases to place" << endl;
    }
    // The alleles of records with several ALT alleles and a PanGenie variant
    // ID get a warning of their own, which says why their ID gives them no
    // walk. Leave them out of the general count.
    without_walk -= calls.multi_alt_pangenie_alleles;
    if (without_walk > 0) {
        logger.warn() << without_walk << " ALT alleles have no walk in INFO/AT or in a PanGenie variant ID" << endl;
    }
    if (calls.multi_alt_pangenie_alleles > 0) {
        logger.warn() << calls.multi_alt_pangenie_alleles << " ALT alleles have no walk because their records have "
                      << "several ALT alleles and no INFO/AT, and a PanGenie variant ID holds only one walk" << endl;
    }
    if (foreign > 0) {
        logger.warn() << foreign << " ALT alleles, such as " << foreign_example
                      << ", are not in the sequences of their walks; is the VCF from this graph?" << endl;
    }
    return result;
}

bool LiftedVcf::has_contig_records(const ContigDecomposer& decomposer, const GrefIndex& gref) const {
    unordered_set<string> contig_names;
    for (uint32_t path = 0; path < gref.path_count(); path++) {
        if (decomposer.is_contig(path)) {
            contig_names.insert(PathMetadata::parse_locus_name(gref.path_name(path)));
        }
    }
    return std::any_of(calls.sites.begin(), calls.sites.end(), [&](const VcfSite& site) {
        return contig_names.contains(site.chrom);
    });
}

vector<size_t> LiftedVcf::add_nested_features(vector<GraphFeature>& features, const GrefIndex* gref) const {
    const vector<NestedVariant>& variants = catalog->variants();
    vector result(variants.size(), NO_FEATURE);
    for (size_t i = 0; i < variants.size(); i++) {
        if (variants[i].alt_walk.size() > 2) {
            result[i] = features.size();
            features.emplace_back();
        }
    }
    #pragma omp parallel for schedule(dynamic, 1024)
    for (size_t i = 0; i < variants.size(); i++) {
        if (result[i] != NO_FEATURE) {
            const vector<handle_t>& walk = variants[i].alt_walk;
            WalkInterval interval;
            interval.walk.assign(walk.begin() + 1, walk.end() - 1);
            interval.length = interval.walk_length(graph);
            features[result[i]] = make_graph_feature(graph, gref, std::move(interval), { catalog->id(i), "0", "+" },
                                                     walk.front(), walk.back());
        }
    }
    return result;
}

vector<VcfAlleleInfo> LiftedVcf::lifted_tags(const vector<GraphFeature>& features) const {
    VcfAlleleInfo placements { "GR",
        "##INFO=<ID=GR,Number=A,Type=String,Description=\"Gref placement of the ALT allele, its walk without the "
        "first and last nodes: PATH:START-END:STRAND:CIGAR segments, 1-based and inclusive, separated by |, or *:NI "
        "if none of its N bases is on the gref (vg lift)\">",
        vector<string>(allele_features.size(), ".") };
    VcfAlleleInfo coordinates { "PC",
        "##INFO=<ID=PC,Number=A,Type=String,Description=\"Path coordinate of the ALT allele, its walk without the "
        "first and last nodes: PATH:START-END:STRAND, 1-based and inclusive, on the first path in priority order "
        "that carries it whole (vg lift)\">",
        vector<string>(allele_features.size(), ".") };
    for (size_t i = 0; i < allele_features.size(); i++) {
        if (allele_features[i] != NO_FEATURE) {
            tie(placements.values[i], coordinates.values[i]) = lifted_values(features[allele_features[i]]);
        }
    }
    return { placements, coordinates };
}

vector<string> LiftedVcf::nested_tags(const vector<GraphFeature>& features) const {
    vector<string> tags(catalog->variants().size());
    for (size_t i = 0; i < tags.size(); i++) {
        if (nested_features[i] != NO_FEATURE) {
            auto [placement, coordinate] = lifted_values(features[nested_features[i]]);
            tags[i] = (placement == "." ? "" : ";GR=" + placement) + (coordinate == "." ? "" : ";PC=" + coordinate);
        }
    }
    return tags;
}

void LiftedVcf::write(const vector<GraphFeature>& features, const unordered_map<string, string>& top_level_snarls,
                      const Logger& logger) const {
    // The genotyper writes the nested records to a temporary file as it goes,
    // and they follow the calls.
    string nested_file = temp_file::create("vg-lift-nested");
    ofstream nested_out(nested_file);
    optional<NestedGenotyper> genotyper;
    vector<string> nested_header;
    if (catalog.has_value() && !catalog->variants().empty()) {
        genotyper.emplace(*catalog, calls, nested_tags(features), top_level_snarls, graph, nested_out);
        nested_header = genotyper->header_lines();
    }
    try {
        write_vcf_with_allele_info(vcf_file, cout, lifted_tags(features), nested_header,
                                   [&](size_t record, const VcfCursor& cursor) {
            if (genotyper) {
                genotyper->add_call(record, cursor);
            }
        }, vg::get_thread_count());
    } catch (const runtime_error& e) {
        logger.error() << e.what() << endl;
    }
    nested_out.close();
    ifstream nested_in(nested_file);
    if (nested_in.peek() != ifstream::traits_type::eof()) {
        cout << nested_in.rdbuf();
    }
    nested_in.close();
    temp_file::remove(nested_file);
    if (genotyper && genotyper->alleles_past_end() > 0) {
        logger.warn() << genotyper->alleles_past_end() << " GT alleles name an ALT allele their record does "
                      << "not have, and are read as the reference in the nested records" << endl;
    }
    if (genotyper && genotyper->conflicts() > 0) {
        logger.warn() << genotyper->conflicts() << " nested genotypes are missing because the sample carries more "
                      << "walks there than it has haplotypes" << endl;
    }
}

/**
 * Return the top-level snarl of each alt contig, by its name in the VCF, from
 * a table of gref fragments, or none without a table.
 */
static unordered_map<string, string> read_contig_snarls(const string& gref_segs_file, const Logger& logger) {
    unordered_map<string, string> top_level_snarls;
    if (gref_segs_file.empty()) {
        return top_level_snarls;
    }
    try {
        istringstream segs = read_text_file(gref_segs_file);
        for (auto& [contig, snarl] : GrefCover::read_top_level_snarls(segs)) {
            top_level_snarls.try_emplace(PathMetadata::parse_locus_name(contig), std::move(snarl));
        }
    } catch (const runtime_error& e) {
        logger.error() << gref_segs_file << ": " << e.what() << endl;
    }
    return top_level_snarls;
}

//------------------------------------------------------------------------------

/**
 * Write BED columns 4 to 6 (name, score and strand) for a place of the
 * feature, each after a tab. The place reads the feature in reverse if
 * is_reverse is set.
 */
static void write_name_score_strand(ostream& out, const GraphFeature& feature, bool is_reverse) {
    const vector<string>& fields = feature.fields;
    out << '\t' << (!fields.empty() ? fields[0] : ".") << '\t' << (fields.size() > 1 ? fields[1] : "0") << '\t';
    if (feature.is_stranded()) {
        out << (is_reverse ? '-' : '+');
    } else {
        out << '.';
    }
}

/// Write the BED columns of the feature from the 7th on, then the ID of the
/// feature, which has index i, each after a tab.
static void write_rest(ostream& out, const GraphFeature& feature, size_t i) {
    const vector<string>& fields = feature.fields;
    for (size_t j = BED_STRAND_FIELD + 1; j < fields.size(); j++) {
        out << '\t' << fields[j];
    }
    out << '\t' << feature_id(i);
}

/// Write BED columns 7 to 12 for a place, each after a tab. The thick part is
/// the whole place, the color is 0, and there is a block for each stretch that
/// holds feature bases.
static void write_blocks(ostream& out, const PathOccurrence& place) {
    out << '\t' << place.start << '\t' << place.end << "\t0\t" << place.blocks.size() << '\t';
    for (const auto& [block_start, block_end] : place.blocks) {
        out << (block_end - block_start) << ',';
    }
    out << '\t';
    for (const auto& [block_start, block_end] : place.blocks) {
        out << (block_start - place.start) << ',';
    }
}

/**
 * Write the BED row of a place on the named path, as -a writes it.
 *
 * With blocks, the row is BED12. With a min_match, it ends with the fraction
 * of the feature's bases that the place holds.
 */
static void write_place(ostream& out, const string& path, const PathOccurrence& place, const GraphFeature& feature,
                        bool blocks, double min_match) {
    out << path << '\t' << place.start << '\t' << place.end;
    write_name_score_strand(out, feature, place.is_reverse);
    if (blocks) {
        write_blocks(out, place);
    }
    write_rest(out, feature, place.feature);
    if (min_match > 0) {
        out << '\t' << static_cast<double>(place.matched) / static_cast<double>(feature.interval.length);
    }
    out << '\n';
}

/// Name the feature on the path at a place, if the place holds the whole
/// feature in one block and the path comes before the feature's naming path,
/// if any, in the priority order.
static void name_by_place(GraphFeature& feature, const string& path, size_t rank, const PathOccurrence& place) {
    // A place that holds the whole feature in one block is a path that carries it.
    if (size_t length = feature.interval.length;
        place.matched != length || place.blocks.size() != 1 || place.end - place.start != length) {
        return;
    }
    PathCoordinate here { path, rank, place.start, place.end, place.is_reverse };
    if (!feature.coordinate || here < *feature.coordinate) {
        feature.coordinate = std::move(here);
    }
}

/**
 * Name the features off the gref by the paths that carry them, and write the
 * places of the features on the paths chosen with -Q for -a.
 *
 * One pass over the paths other than gref paths does both. Naming uses every
 * path, whatever -Q says.
 */
static void name_and_place_features(const gbwtgraph::GBZ& gbz, vector<GraphFeature>& features,
                                    const LiftConfig& config, size_t gref_path_count, const Logger& logger) {
    PathPriority priority(gbz, config.priority_prefixes, GrefCover::gref_prefix, gref_path_count);
    ofstream out;
    if (!config.assemblies_file.empty()) {
        out.open(config.assemblies_file);
        if (!out) {
            logger.error() << "could not open " << config.assemblies_file << " for writing" << endl;
        }
    }
    size_t written = 0;
    auto visit = [&](const string& name, const vector<PathOccurrence>& places) {
        bool write = out.is_open() && (config.path_prefixes.empty() || starts_with_any(name, config.path_prefixes));
        size_t rank = priority.rank(name);
        for (const PathOccurrence& place : places) {
            name_by_place(features[place.feature], name, rank, place);
            if (write) {
                write_place(out, name, place, features[place.feature], config.blocks, config.min_match);
                written++;
            }
        }
    };
    auto not_gref = [&](string_view name) {
        return !name.starts_with(GrefCover::gref_prefix);
    };
    if (config.min_match > 0) {
        for_each_path_liftover(gbz, features, config.min_match, not_gref, visit);
    } else {
        for_each_path_occurrences(gbz, features, not_gref, visit);
    }
    if (config.progress && out.is_open()) {
        cerr << "[vg lift] " << written << " places on paths" << endl;
    }
}

/// Write a GAF record for each feature to standard output, with its tags.
static void write_feature_gaf(const vector<GraphFeature>& features, const gbwtgraph::GBWTGraph& graph) {
    for (size_t i = 0; i < features.size(); i++) {
        const GraphFeature& feature = features[i];
        write_gaf_columns(cout, graph, feature_id(i), feature.interval);
        cout << "\tsp:i:" << feature.support;
        if (!feature.placement.text.empty()) {
            cout << "\tgr:Z:" << feature.placement.text;
        }
        if (feature.coordinate) {
            cout << "\tpc:Z:" << feature.coordinate->text();
        }
        if (!feature.fields.empty()) {
            cout << "\tan:Z:" << feature.fields.front();
        }
        cout << '\n';
    }
}

/// Write each feature with a path coordinate once, as a BED row at that
/// coordinate, in priority order.
static void write_canonical(const vector<GraphFeature>& features, const string& canonical_file,
                            const Logger& logger) {
    ofstream out(canonical_file);
    if (!out) {
        logger.error() << "could not open " << canonical_file << " for writing" << endl;
    }
    vector<size_t> order;
    for (size_t i = 0; i < features.size(); i++) {
        if (features[i].coordinate) {
            order.push_back(i);
        }
    }
    std::stable_sort(order.begin(), order.end(), [&](size_t a, size_t b) {
        return *features[a].coordinate < *features[b].coordinate;
    });
    for (size_t i : order) {
        const PathCoordinate& place = *features[i].coordinate;
        out << place.path << '\t' << place.start << '\t' << place.end;
        write_name_score_strand(out, features[i], place.is_reverse);
        write_rest(out, features[i], i);
        out << '\n';
    }
}

//------------------------------------------------------------------------------

int main_lift(int argc, char** argv) {
    Logger logger("vg lift");
    if (argc == 2) {
        help_lift(argv);
        return 1;
    }
    LiftConfig config(argc, argv, logger);
    unordered_map<string, string> top_level_snarls = read_contig_snarls(config.gref_segs_file, logger);

    gbwtgraph::GBZ gbz;
    load_gbz(gbz, config.graph_file, config.progress);
    const gbwtgraph::GBWTGraph& graph = gbz.graph;
    if (!config.tigs_file.empty()) {
        // Tigs from another graph would name the wrong walks.
        require_compatible_reference(config.tigs_file, nullptr, &gbz, false);
    }
    GrefIndex gref(gbz, GrefCover::gref_prefix);
    const GrefIndex* gref_pointer = gref.path_count() > 0 ? &gref : nullptr;
    if (config.progress) {
        cerr << "[vg lift] gref: " << gref.path_count() << " paths, " << gref.total_length() << " bp" << endl;
    }

    vector<GraphFeature> features;
    optional<LiftedVcf> lifted_vcf;
    if (config.vcf_input) {
        lifted_vcf.emplace(config.input_file, graph, gref, features, logger, config.progress);
    } else {
        features = lift_bed_features(config, gbz, gref_pointer, logger);
    }
    if (count_unnamed(features) > 0 || !config.assemblies_file.empty()) {
        name_and_place_features(gbz, features, config, gref.path_count(), logger);
    }
    if (lifted_vcf.has_value()) {
        lifted_vcf->write(features, top_level_snarls, logger);
    } else {
        write_feature_gaf(features, graph);
    }
    cout.flush();

    if (!config.canonical_file.empty()) {
        write_canonical(features, config.canonical_file, logger);
    }
    if (size_t nameless = count_unnamed(features); nameless > 0) {
        logger.warn() << nameless << " features are not carried whole by any path, so they have no path coordinate"
                      << endl;
    }
    return 0;
}

// Register subcommand
static Subcommand vg_lift("lift", "lift features on a cover or on paths to the graph, gref and assemblies", WIDGET, main_lift);
