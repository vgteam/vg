/** \file call_options.cpp
 * The table of read-likelihood options, and what is derived from it.
 */

#include "call_options.hpp"

#include <cmath>
#include <iomanip>
#include <map>
#include <sstream>
#include <type_traits>

#include "../utility.hpp"
#include "../../artifacts/coverage_estimate.hpp"
#include "../../artifacts/plegma_consensus.hpp"

namespace vg {
namespace subcommand {

/// The largest gain a read consensus needs, and the most reads it takes, where plegma builds it.
static constexpr double PLEGMA_MIN_GAIN = 5.0;
static constexpr size_t PLEGMA_MAX_READS = 64;

string join_with_commas(const vector<string>& items) {
    stringstream joined;
    for (size_t i = 0; i < items.size(); ++i) {
        joined << (i ? ", " : "") << items[i];
    }
    return joined.str();
}

[[noreturn]] void refuse(const string& message) {
    cerr << "error [vg call]: " << message << endl;
    exit(EXIT_FAILURE);
}

bool CallOptions::is_explicit(const string& name) const {
    return given.contains(name) || given.contains("no-" + name);
}

// How an option takes its value.

/// Return the values as the help prints them, separated by commas.
template<typename First, typename... Rest>
static string printed(const First& first, const Rest&... rest) {
    stringstream out;
    out << first;
    ((out << "," << rest), ...);
    return out.str();
}

/// How an option sets its field of the CallOptions, and what the field holds.
struct OptionValue {
    /// Set the field from the option's argument, or null for a switch. `name` is the option's
    /// name with "--", for the error on an argument it cannot take, which exits.
    using Setter = function<void(CallOptions&, const char* argument, const string& name,
                                 const Logger&)>;
    /// Return what the field holds, as the help prints a default.
    using Printer = function<string(CallOptions&)>;

    bool takes_argument;
    Setter set;
    Printer print;

    /// Return this with its number printed with `digits` decimals.
    OptionValue decimals(int digits) const {
        return {takes_argument, set, [print = print, digits](CallOptions& opts) {
            stringstream out;
            out << std::fixed << std::setprecision(digits) << std::stod(print(opts));
            return out.str();
        }};
    }
};

/// The accessor of one field of the CallOptions, for the functions below.
#define FIELD(path) [](CallOptions& opts) -> auto& { return opts.path; }

/// A switch, which sets its field to `value`.
template<typename Field>
static OptionValue flag(Field field, bool value = true) {
    return {false, [=](CallOptions& opts, const char*, const string&, const Logger&) {
        field(opts) = value;
    }, [=](CallOptions& opts) { return string(field(opts) ? "on" : "off"); }};
}

/// An option that sets its field to its argument.
template<typename Field>
static OptionValue text(Field field) {
    return {true, [=](CallOptions& opts, const char* argument, const string&, const Logger&) {
        field(opts) = argument;
    }, [=](CallOptions& opts) { return field(opts); }};
}

/// An option that names a file, which must exist.
template<typename Field>
static OptionValue file(Field field) {
    return {true, [=](CallOptions& opts, const char* argument, const string&,
                      const Logger& logger) {
        field(opts) = require_exists(logger, argument);
    }, [=](CallOptions& opts) { return field(opts); }};
}

/// Return a test of whether a number is below `least`.
static function<bool(double)> below(double least) {
    return [=](double x) { return x < least; };
}

/// Return a test of whether a number is outside `least` to `most`.
static function<bool(double)> outside(double least, double most) {
    return [=](double x) { return x < least || x > most; };
}

/// An option that takes a number, parsed as a `Parsed`, or as its field's type if that is void. A
/// number that is `bad` is refused with the option's name and `rule`.
template<typename Parsed = void, typename Field>
static OptionValue number(Field field, const function<bool(double)>& bad = nullptr,
                          const string& rule = "") {
    using FieldType = std::remove_reference_t<std::invoke_result_t<Field, CallOptions&>>;
    using Number = std::conditional_t<std::is_void_v<Parsed>, FieldType, Parsed>;
    return {true, [=](CallOptions& opts, const char* argument, const string& name,
                      const Logger& logger) {
        const Number value = parse<Number>(argument);
        if (bad && bad((double)value)) {
            logger.error() << name << " " << rule << endl;
        }
        field(opts) = (FieldType)value;
    }, [=](CallOptions& opts) {
        if constexpr (std::is_arithmetic_v<FieldType>) {
            return printed(field(opts));
        } else {
            return string();
        }
    }};
}

/// An option with an argument that `set` reads.
static OptionValue custom(const OptionValue::Setter& set,
                          const OptionValue::Printer& print = nullptr) {
    return {true, set, print};
}

static OptionValue off_panel_bar_value() {
    return custom([](CallOptions& o, const char* argument, const string& name, const Logger& logger) {
        vector<string> parts = split_delims(argument, ",");
        if (parts.size() != 3 && parts.size() != 4) {
            logger.error() << name << " takes K,F,G[,D]" << endl;
        }
        o.off_panel_bar.min_alt_fragments = parse<size_t>(parts[0]);
        o.off_panel_bar.min_fraction = parse<double>(parts[1]);
        o.off_panel_bar.min_gq = parse<double>(parts[2]);
        if (parts.size() == 4) {
            o.off_panel_bar.max_depth_ratio = parse<double>(parts[3]);
        }
    }, [](CallOptions& o) {
        const EditCallBar& bar = o.off_panel_bar;
        return printed(bar.min_alt_fragments, bar.min_fraction, bar.min_gq, bar.max_depth_ratio);
    });
}

static OptionValue off_panel_indels_value() {
    return custom([](CallOptions& o, const char* argument, const string& name, const Logger& logger) {
        vector<string> parts = split_delims(argument, ",");
        if (parts.size() != 3) {
            logger.error() << name << " takes K,F,H" << endl;
        }
        o.off_panel_bar.indel_min_alt_fragments = parse<size_t>(parts[0]);
        o.off_panel_bar.indel_min_fraction = parse<double>(parts[1]);
        o.off_panel_bar.indel_max_homopolymer = parse<uint32_t>(parts[2]);
    }, [](CallOptions& o) {
        const EditCallBar& bar = o.off_panel_bar;
        return printed(bar.indel_min_alt_fragments, bar.indel_min_fraction,
                       bar.indel_max_homopolymer);
    });
}

static OptionValue consensus_method_value() {
    return custom([](CallOptions& o, const char* argument, const string& name, const Logger& logger) {
        if (string(argument) == "vote") {
            o.read_consensus.consensus.method = ConsensusMethod::vote;
        } else if (string(argument) == "plegma") {
            o.read_consensus.consensus.method = ConsensusMethod::plegma;
        } else {
            logger.error() << name << " must be vote or plegma" << endl;
        }
    });
}

static OptionValue consensus_hp_min_run_value() {
    return custom([](CallOptions& o, const char* argument, const string& name, const Logger& logger) {
        const int64_t min_run = parse<int64_t>(argument);
        if (min_run < 0) {
            logger.error() << name << " must be 0 or more" << endl;
        }
        o.read_consensus.consensus.homopolymer_min_run = (size_t)min_run;
        o.read_consensus.consensus.keep_homopolymer_lengths = min_run > 0;
    }, [](CallOptions& o) {
        return printed(o.read_consensus.consensus.homopolymer_min_run);
    });
}

static OptionValue assemble_pool_value() {
    return custom([](CallOptions& o, const char* argument, const string&, const Logger&) {
        // Units named as their first site's id made safe for a file name, as in the kept
        // directory, separated by commas.
        vector<string> named;
        std::stringstream listed(argument);
        for (string name; std::getline(listed, name, ',');) {
            if (!name.empty()) {
                named.push_back(name);
            }
        }
        o.assembly.pools.push_back(std::move(named));
    });
}

// The table.

/// The part of the help an option is in.
enum class Tier { calling, advanced, debug };

/// The heading of each part of the help.
static const vector<pair<Tier, const char*>> TIER_HEADINGS = {
    {Tier::calling, "read-likelihood calling options (the path reads, or --read-likelihood, choose):"},
    {Tier::advanced, "advanced options (the presets set some of these, and the defaults are fitted):"},
    {Tier::debug, "debug and test options (for measurement and testing; not needed for calling):"},
};

/// The options about one subject, which have a section in each part of the help with a heading
/// here.
struct Section {
    const char* calling;
    const char* advanced;
    const char* debug;

    const char* heading(Tier tier) const {
        return tier == Tier::calling ? calling : tier == Tier::advanced ? advanced : debug;
    }
};

static const Section TOP{nullptr, nullptr, nullptr};
static const Section READ_INPUT{
    "read input (give one of --gam, --gaf-reads or --gaf-base; for many reads,\n"
    "  such as a whole genome, --gaf-reads with --gaf-index is recommended):",
    "read input:",
    "read input:"};
static const Section NESTED_SNARLS{
    "nested snarls:",
    "nested snarls:",
    "nested snarls: --atomize-blocks is an alias of --nested, and\n"
    "  the option --no-atomize-blocks an alias of --no-nested"};
static const Section READ_CONSENSUS_HELP{
    "read consensus:",
    "read consensus:",
    nullptr};
static const Section ALLELE_ASSEMBLY{
    "allele assembly:",
    "allele assembly:",
    "allele assembly:"};
static const Section READ_SCORING{
    "read scoring:",
    "read scoring:",
    "read scoring:"};
static const Section LINKAGE{
    "linkage between sites:",
    "linkage between sites:",
    nullptr};
static const Section OFF_PANEL_VARIANTS{
    "off-panel variants:",
    "off-panel variants:",
    nullptr};
static const Section READ_PHASING{
    "read-based phasing (reliable heterozygous sites are joined into a phase\n"
    "  chain by the reads they share; other sites are phased from the chain):",
    "read-based phasing:",
    "read-based phasing:"};
static const Section REGENOTYPING{
    "re-genotyping (a read's strand log-odds, in nats, say which haplotype its\n"
    "  other heterozygous sites place it on):",
    "re-genotyping:",
    nullptr};
static const Section ANCHORS{
    "anchors:",
    "anchors:",
    nullptr};
static const Section MOSAIC{
    "mosaic:",
    "mosaic:",
    "mosaic:"};
static const Section OUTPUT{
    "output graph, GAF and FASTA:",
    nullptr,
    "output:"};
static const Section MARKS{
    "marks:",
    nullptr,
    nullptr};
static const Section QUALITY{
    "quality reporting (does not change genotypes):",
    "quality reporting (does not change genotypes):",
    "quality reporting (does not change genotypes):"};

/// A part of the read-likelihood path that an option turns on. The options that configure a
/// subsystem that is off would have no effect, so we refuse them.
struct Subsystem {
    const char* name;
    /// The option that turns the subsystem on.
    const char* switch_option;
    /// The subsystem that contains this one, or null. A subsystem can only be on when the one
    /// containing it is.
    const Subsystem* within;
    /// Whether the subsystem is on, given the options once they are parsed.
    bool (*on)(const CallOptions&);
};

static const Subsystem READ_LIKELIHOOD{
    "the read-likelihood genotyper", "--read-likelihood", nullptr,
    [](const CallOptions& opts) { return opts.read_likelihood; }};
static const Subsystem GAF_BASE{
    "the GAF-Base read source", "--gaf-base", &READ_LIKELIHOOD,
    [](const CallOptions& opts) { return !opts.reads.gaf_base.empty(); }};
static const Subsystem OFF_PANEL{
    "off-panel variant calling", "--off-panel", &READ_LIKELIHOOD,
    [](const CallOptions& opts) { return opts.off_panel; }};
static const Subsystem ANCHOR_FILE{
    "the anchor file", "--anchors-out", &READ_LIKELIHOOD,
    [](const CallOptions& opts) { return !opts.anchors_out.empty(); }};
static const Subsystem MOSAIC_FILE{
    "the mosaic", "--mosaic-out", &READ_LIKELIHOOD,
    [](const CallOptions& opts) { return !opts.mosaic.path.empty(); }};
static const Subsystem GRAPH_AND_GAF{
    "the output graph and GAF", "--graph-out or --gaf-out", &READ_LIKELIHOOD,
    [](const CallOptions& opts) { return !opts.graph_out.graph_path.empty() || !opts.graph_out.gaf_path.empty(); }};
static const Subsystem READ_CONSENSUS{
    "read consensus", "--read-consensus", &READ_LIKELIHOOD,
    [](const CallOptions& opts) { return opts.read_consensus.enabled; }};
static const Subsystem ONT_PRESET{
    "the ONT preset", "--preset ont", &READ_LIKELIHOOD,
    [](const CallOptions& opts) { return opts.preset == "ont"; }};
static const Subsystem ASSEMBLY{
    "allele assembly", "--assemble-alleles", &ONT_PRESET,
    [](const CallOptions& opts) { return opts.assembly.enabled; }};
/// Re-genotyping needs read phasing, so it is off without it, even where a preset turned it on.
static const Subsystem REGENO{
    "re-genotyping", "--regenotype", &READ_LIKELIHOOD,
    [](const CallOptions& opts) { return opts.regenotype && opts.read_phasing; }};

/// The presets, in the order the help lists them. The values for `ont` were fitted to Oxford
/// Nanopore reads, those for `hifi` to PacBio HiFi reads, and those for `illumina` to Illumina
/// short reads.
static const vector<string> PRESETS = {"ont", "hifi", "illumina"};

/// The place of a preset's value that the help of --preset leaves out, since the option's own help
/// gives it.
static constexpr int NOT_LISTED = 0;

/// The value a preset gives an option that the command line does not give.
struct PresetValue {
    /// The preset's name.
    const char* preset;
    /// The option's argument, or null for a switch.
    const char* value;
    /// Where the help of --preset lists the option among those the preset sets, or NOT_LISTED.
    int place;
    /// Whether the preset sets the option, given the other options, or null for always.
    bool (*applies)(const CallOptions&) = nullptr;
};

/// Whether plegma builds the read consensus.
static bool with_plegma(const CallOptions& opts) {
    return opts.read_consensus.consensus.method == ConsensusMethod::plegma;
}

/// A check of the options once all are parsed, for a message that the option's own parsing cannot
/// give.
struct ParsedCheck {
    bool (*bad)(const CallOptions&) = nullptr;
    const char* message = nullptr;
};

/// One option of the read-likelihood path.
struct ReadLikelihoodOption {
    /// The option as the help shows it, without the "--": its name, and the name of its argument
    /// after a space or "=".
    const char* usage;
    Tier tier;
    const Section& section;
    /// The subsystem the option configures, or null for one that is never refused.
    const Subsystem* subsystem;
    OptionValue value;
    /// The help. `{}` stands for the default, `{NAME}` for the value under the preset NAME, and
    /// `{presets}` for the list of what each preset sets.
    string help;
    vector<PresetValue> presets = {};
    /// Another name for the option, or null.
    const char* alias = nullptr;
    ParsedCheck check = {};

    /// The option's name, without the "--".
    string name() const { return string(usage).substr(0, string(usage).find_first_of(" =")); }
};

/// Return the default --read-window for reads given by the option that sets `input`.
static string default_window(string ReadInputOptions::*input) {
    ReadInputOptions reads;
    reads.*input = "reads";
    return printed(default_read_window(reads));
}

/**
 * Return the options of the read-likelihood path, by subject.
 *
 * To add an option, add a row here, and its field to CallOptions. Its getopt entry, option number,
 * help, default in the help, range check, refusal and preset values all come from the row. The
 * help lists the options of a section in the order they have here.
 */
static const vector<ReadLikelihoodOption>& read_likelihood_options() {
    static const vector<ReadLikelihoodOption> options = {
        // The path, and what applies to all of it.
        {"read-likelihood", Tier::calling, TOP, nullptr,
         flag(FIELD(read_likelihood)),
         "genotype from the likelihood of the reads under\n"
         "each genotype, instead of from pack support; the\n"
         "default when reads are given"},
        {"preset NAME", Tier::calling, TOP, &READ_LIKELIHOOD,
         text(FIELD(preset)),
         "set options to values suited to a read type;\n"
         "options given explicitly keep their values:\n"
         "{presets}"},
        {"enumerate-support", Tier::calling, TOP, &READ_LIKELIHOOD,
         flag(FIELD(enumerate_support)),
         "take candidate alleles from read support, which\n"
         "needs -k, rather than from the GBZ haplotypes"},
        {"dist-name FILE", Tier::calling, TOP, &READ_LIKELIHOOD,
         file(FIELD(dist_filename)),
         "take the snarls from this distance index and find\n"
         "none, which takes less memory. Make it from the\n"
         "same graph with vg index -j, with the ends of the\n"
         "reference paths weighted (-P naming their sample,\n"
         "or -w their nodes); the index made for mapping\n"
         "has no such weights. Not with -r, -k, -v or\n"
         "--legacy"},
        // Read input.
        {"gam FILE", Tier::calling, READ_INPUT, &READ_LIKELIHOOD,
         file(FIELD(reads.gam)),
         "read alignments in GAM format"},
        {"gaf-reads FILE", Tier::calling, READ_INPUT, &READ_LIKELIHOOD,
         file(FIELD(reads.gaf)),
         "read alignments in GAF format, all loaded into\n"
         "memory unless --gaf-index is given"},
        {"gam-index FILE", Tier::calling, READ_INPUT, &READ_LIKELIHOOD,
         file(FIELD(reads.gam_index)),
         "index of --gam (from vg gamsort -i), to fetch\n"
         "reads as sites need them instead of loading them\n"
         "all"},
        {"gaf-index FILE", Tier::calling, READ_INPUT, &READ_LIKELIHOOD,
         file(FIELD(reads.gaf_index)),
         "tabix index of --gaf-reads, to fetch reads from the\n"
         "GAF file itself as sites need them, with no\n"
         "GAF-Base database. --gaf-reads must be sorted\n"
         "(vg gamsort -G), compressed with bgzip and\n"
         "indexed with tabix -p gaf"},
        {"gaf-base FILE", Tier::calling, READ_INPUT, &READ_LIKELIHOOD,
         file(FIELD(reads.gaf_base)),
         "GAF-Base database of read alignments (gaf-base\n"
         "construct, from a sorted GAF), queried as sites\n"
         "need them through gaf-base batch, which must be\n"
         "on the PATH"},
        {"gaf-base-binary P", Tier::calling, READ_INPUT, &READ_LIKELIHOOD,
         text(FIELD(reads.gaf_base_binary)),
         "gaf-base executable to run [{}]"},
        {"read-min-mapq N", Tier::calling, READ_INPUT, &READ_LIKELIHOOD,
         number(FIELD(read_min_mapq)),
         "ignore reads with MAPQ below N [{}]",
         {{"ont", "5", 6}, {"hifi", "5", 6}}},
        {"read-window N", Tier::advanced, READ_INPUT, &READ_LIKELIHOOD,
         number(FIELD(reads.window_size)),
         string()
         + "node-ID window for indexed read fetches\n"
         "[" + default_window(&ReadInputOptions::gaf_base) + " for --gaf-base and --gaf-index, "
         + default_window(&ReadInputOptions::gam_index) + " for\n"
         "--gam-index]"},
        {"gaf-base-args ARGS", Tier::advanced, READ_INPUT, &GAF_BASE,
         text(FIELD(reads.gaf_base_args)),
         "extra arguments for each gaf-base batch process,\n"
         "separated by spaces, given as one quoted argument"},
        {"gaf-base-locking", Tier::advanced, READ_INPUT, &GAF_BASE,
         flag(FIELD(reads.gaf_base_locking)),
         "let SQLite lock the --gaf-base database file while\n"
         "reading it, instead of opening it as immutable"},
        {"gaf-base-progress-dir=DIR", Tier::debug, READ_INPUT, &GAF_BASE,
         file(FIELD(reads.gaf_base_progress_dir)),
         "keep each gaf-base process's stderr, with its\n"
         "progress lines, in DIR, which must exist"},
        {"gaf-base-query-log=FILE", Tier::debug, READ_INPUT, &GAF_BASE,
         text(FIELD(reads.gaf_base_query_log)),
         "write a TSV of the queries sent to gaf-base, with\n"
         "the size and time of each answer, to FILE"},
        // Nested snarls.
        {"nested", Tier::calling, NESTED_SNARLS, &READ_LIKELIHOOD,
         flag(FIELD(nested_calling)),
         "genotype nested snarls through their parents, and\n"
         "write their variation in the flat records of the\n"
         "top-level snarls; needs --phased and the linkage\n"
         "model: -z or -g, reads, and 2 or more haplotypes\n"
         "[{}]",
         {}, "atomize-blocks"},
        {"no-nested", Tier::calling, NESTED_SNARLS, &READ_LIKELIHOOD,
         flag(FIELD(nested_calling), false),
         "report variation inside nested snarls as part of\n"
         "the enclosing snarl's alleles",
         {}, "no-atomize-blocks"},
        {"group-candidates", Tier::advanced, NESTED_SNARLS, &READ_LIKELIHOOD,
         flag(FIELD(group_candidates)),
         "choose a snarl's genotype over groups of its\n"
         "alleles that differ only inside nested snarls,\n"
         "then the alleles within the chosen groups [{}]"},
        {"no-group-candidates", Tier::advanced, NESTED_SNARLS, &READ_LIKELIHOOD,
         flag(FIELD(group_candidates), false),
         "choose a snarl's genotype over its alleles alone"},
        {"off-ref-nesting", Tier::advanced, NESTED_SNARLS, &READ_LIKELIHOOD,
         flag(FIELD(off_ref_nesting)),
         "genotype nested chains that the reference paths do\n"
         "not pass through [on with --anchors-out or a gref\n"
         "fragment as a reference path]"},
        {"no-off-ref-nesting", Tier::advanced, NESTED_SNARLS, &ANCHOR_FILE,
         flag(FIELD(off_ref_nesting), false),
         "do not genotype chains off the reference just to\n"
         "write their anchors"},
        // Read consensus.
        {"read-consensus", Tier::calling, READ_CONSENSUS_HELP, &READ_LIKELIHOOD,
         flag(FIELD(read_consensus.enabled)),
         "add to a snarl, or to a run of neighbouring\n"
         "snarls of a chain, the consensus of the reads of\n"
         "a called haplotype that span it, where they gain\n"
         "by it over what is called on it, and genotype\n"
         "the snarls again; needs --phased",
         {{"ont", nullptr, 14}}},
        {"no-read-consensus", Tier::calling, READ_CONSENSUS_HELP, &READ_LIKELIHOOD,
         flag(FIELD(read_consensus.enabled), false),
         "do not add read consensus alleles (default)"},
        {"consensus-method=NAME", Tier::calling, READ_CONSENSUS_HELP, &READ_CONSENSUS,
         consensus_method_value(),
         "build a consensus as NAME does: vote, the vote of\n"
         "the reads aligned to what is called, or plegma,\n"
         "plegma's partial order alignment of the reads,\n"
         "in a vg built with plegma\n"
         "[plegma if built with plegma, else vote]"},
        {"consensus-hp-model=FILE", Tier::calling, READ_CONSENSUS_HELP, &READ_CONSENSUS,
         text(FIELD(read_consensus.consensus.hp_model_path)),
         "shasta2 CSV homopolymer model for plegma consensus\n"
         "(needs --consensus-method plegma)"},
        {"consensus-min-gain=N", Tier::advanced, READ_CONSENSUS_HELP, &READ_CONSENSUS,
         number(FIELD(read_consensus.min_gain)),
         string()
         + "add a consensus by which the reads of a\n"
         "haplotype gain N nats or more over what is\n"
         "called, each read counting at most the say\n"
         "that --mismap-min leaves one read; test a snarl\n"
         "where its spanning reads lose N nats in all under\n"
         "the call, counted the same way\n"
         "[{}; " + printed(PLEGMA_MIN_GAIN) + " with plegma, {hifi} on hifi]",
         {{"hifi", "4", NOT_LISTED, with_plegma}}},
        {"consensus-run-min-gain=N", Tier::advanced, READ_CONSENSUS_HELP, &READ_CONSENSUS,
         number(FIELD(read_consensus.run_min_gain)),
         "minimum nats to seed a primary multi-snarl run,\n"
         "floored at --consensus-min-gain [{}]"},
        {"consensus-hp-min-run=N", Tier::advanced, READ_CONSENSUS_HELP, &READ_CONSENSUS,
         consensus_hp_min_run_value(),
         "keep the called length of homopolymer runs of at\n"
         "least N bases; 0 disables the rule [{}; {hifi} on hifi]",
         {{"hifi", "0", NOT_LISTED}}},
        {"consensus-max-reads=N", Tier::advanced, READ_CONSENSUS_HELP, &READ_CONSENSUS,
         number<int64_t>(FIELD(read_consensus.consensus.max_reads), below(1), "must be 1 or more"),
         string()
         + "at most N reads used per strand consensus\n"
         "[{}; " + printed(PLEGMA_MAX_READS) + " with plegma]"},
        {"consensus-flank=N", Tier::advanced, READ_CONSENSUS_HELP, &READ_CONSENSUS,
         number<int64_t>(FIELD(read_consensus.consensus.plegma_flank), below(0), "must be 0 or more"),
         "minimum flanking bases passed to plegma [{}]"},
        {"consensus-no-backbone", Tier::advanced, READ_CONSENSUS_HELP, &READ_CONSENSUS,
         flag(FIELD(read_consensus.consensus.plegma_include_backbone), false),
         "do not include the called backbone in plegma\n"
         "(default on --preset hifi)",
         {{"hifi", nullptr, NOT_LISTED}}},
        // Allele assembly.
        {"assemble-alleles", Tier::calling, ALLELE_ASSEMBLY, &ONT_PRESET,
         flag(FIELD(assembly.enabled)),
         "at a top-level snarl read consensus cannot take,\n"
         "where a called haplotype's reads show a large\n"
         "indel, assemble the reads around it with hifiasm\n"
         "(found on PATH), build each haplotype's allele\n"
         "from the contigs laid along it, and offer it;\n"
         "needs --phased and --preset ont"},
        {"base-coverage X", Tier::calling, ALLELE_ASSEMBLY, &READ_LIKELIHOOD,
         number<double>(FIELD(assembly.coverage), [](double x) { return !std::isfinite(x) || x < 0; },
                        "must be a number >= 0 (0 gives no genome size)"),
         string()
         + "the sample's read coverage of a diploid region,\n"
         "both copies together (44 for 22x per haplotype,\n"
         "or about a human sample's read bases over\n"
         "3.1 Gbp): hifiasm is given a genome size of each\n"
         "assembly's read bases over X; an assembly of one\n"
         "copy's reads (a haploid region, or one haplotype's\n"
         "reads under --assemble-per-strand) gets none, as\n"
         "hifiasm would then drop the k-mers of its repeats;\n"
         "0 gives no genome size; give X where a call is\n"
         "short or all in one repeat; X > 0 also lowers the\n"
         "K of both off-panel bars to the larger of "
         + printed(EditCountParams().min_fragments) + " (the\n"
         "candidate floor) and F x X rounded up, where that\n"
         "is below K [the median coverage of evenly spaced\n"
         "diploid reference positions with reads; where\n"
         "fewer than "
         + printed(multipass::COVERAGE_MIN_SAMPLES) + ", or under half, of them have\n"
         "reads, K is unchanged, and assembly takes the\n"
         "median read depth (DP) of the top-level snarls\n"
         "called at two copies, if at least "
         + printed(multipass::AssemblyOptions().min_depth_sites) + " are]"},
        {"assemble-keep DIR", Tier::advanced, ALLELE_ASSEMBLY, &ASSEMBLY,
         text(FIELD(assembly.keep_directory)),
         "debug: keep each assembly unit's hifiasm directory\n"
         "in DIR/UNIT, with its site strands' bases, their\n"
         "alleles and its reads' strands, instead of\n"
         "removing it"},
        {"assemble-chain-predecessors", Tier::advanced, ALLELE_ASSEMBLY, &ASSEMBLY,
         number(FIELD(assembly.chain_predecessors)),
         "N: pass --max-chain-predecessors N to the giraffe\n"
         "runs that align reads to assembled alleles;\n"
         "0 for no cap [{}]"},
        {"assemble-pool-link-fraction=F", Tier::advanced, ALLELE_ASSEMBLY, &ASSEMBLY,
         number(FIELD(assembly.pool_link_fraction)),
         "assemble two units together where each has reads\n"
         "with secondary alignments on the other, at least F\n"
         "times as many as the smaller unit has reads [{}]"},
        {"assemble-pool-distance=N", Tier::advanced, ALLELE_ASSEMBLY, &ASSEMBLY,
         number(FIELD(assembly.pool_distance)),
         "assemble units together only within N bp of each\n"
         "other on one reference path [{}]"},
        {"assemble-per-strand", Tier::debug, ALLELE_ASSEMBLY, &ASSEMBLY,
         flag(FIELD(assembly.per_strand)),
         "assemble each called haplotype's reads apart, the\n"
         "reads the read strand table puts on it, instead\n"
         "of all of a unit's reads together; reads with no\n"
         "strand, which include all reads below the mapping\n"
         "quality floor, go to both; a unit whose sites are\n"
         "not all in one phase set is assembled together"},
        {"assemble-no-realign", Tier::debug, ALLELE_ASSEMBLY, &ASSEMBLY,
         flag(FIELD(assembly.no_realign)),
         "do not align reads to assembled alleles (no\n"
         "giraffe runs): each strand of an assembled site\n"
         "is called as its assembled allele, or as before\n"
         "where it keeps none, and AD, GQ, GQI, GQN, GP\n"
         "and GL are left missing there; not with\n"
         "--gaf-out"},
        {"assemble-walk-reads", Tier::debug, ALLELE_ASSEMBLY, &ASSEMBLY,
         flag(FIELD(assembly.walk_reads)),
         "give an assembly unit only the reads on the called\n"
         "walks of its strands, and on the reference path\n"
         "between and beside its sites, not the reads on\n"
         "every node of its sites"},
        {"assemble-no-partition", Tier::debug, ALLELE_ASSEMBLY, &ASSEMBLY,
         flag(FIELD(assembly.partition), false),
         "let a contig be placed at a site without landing in\n"
         "the site's flanks, and at more than one site of its\n"
         "unit"},
        {"assemble-pool=U1,U2..", Tier::debug, ALLELE_ASSEMBLY, &ASSEMBLY,
         assemble_pool_value(),
         "assemble the reads of these units together, each\n"
         "unit named as its directory under --assemble-keep\n"
         "is (may repeat)"},
        {"assemble-no-auto-pool", Tier::debug, ALLELE_ASSEMBLY, &ASSEMBLY,
         flag(FIELD(assembly.auto_pool), false),
         "do not assemble units together where the reads'\n"
         "secondary alignments link them"},
        // Read scoring.
        {"mismap-max P", Tier::calling, READ_SCORING, &READ_LIKELIHOOD,
         number(FIELD(likelihood.max_mismap_prob)),
         "cap on the mismapping probability derived from a\n"
         "read's MAPQ [{}]"},
        {"mismap-min P", Tier::calling, READ_SCORING, &READ_LIKELIHOOD,
         number(FIELD(likelihood.min_mismap_prob)),
         "floor on any read's mismapping probability [{}]",
         {{"ont", "0.05", 5}, {"hifi", "0.05", 5}}},
        {"gap-open N", Tier::advanced, READ_SCORING, &READ_LIKELIHOOD,
         number(FIELD(gap_open), outside(1, 127), "must be between 1 and 127"),
         "gap-open penalty for scoring reads [{}]",
         {{"ont", "1", 3}, {"hifi", "1", 3}}},
        {"gap-extend N", Tier::advanced, READ_SCORING, &READ_LIKELIHOOD,
         number(FIELD(gap_extend), outside(1, 127), "must be between 1 and 127"),
         "gap-extension penalty for scoring reads [{}]",
         {{"ont", "1", 4}, {"hifi", "1", 4}}},
        {"insertion-nats X", Tier::advanced, READ_SCORING, &READ_LIKELIHOOD,
         number(FIELD(likelihood.insertion_gap_nats)),
         "add X nats to a read's log-likelihood for each gap\n"
         "where the read has bases the allele lacks [{}]",
         {{"ont", "0.9", 7}, {"hifi", "-1.8", 7}}},
        {"optimal-pairing", Tier::advanced, READ_SCORING, &READ_LIKELIHOOD,
         flag(FIELD(likelihood.optimal_pairing)),
         "pair a read's node visits with an allele's\n"
         "optimally, rather than greedily"},
        {"depth-term W", Tier::advanced, READ_SCORING, &READ_LIKELIHOOD,
         number(FIELD(likelihood.depth_weight)),
         "weight of the term ln P(read count | genotype) in\n"
         "the likelihood; 0 disables it [{}]"},
        {"no-mismap-term", Tier::debug, READ_SCORING, &READ_LIKELIHOOD,
         flag(FIELD(likelihood.use_mismap_term), false),
         "do not model the chance that a read is mismapped"},
        {"flat-mixture", Tier::debug, READ_SCORING, &READ_LIKELIHOOD,
         flag(FIELD(likelihood.length_weighted_mixture), false),
         "weight a genotype's haplotypes equally, instead of\n"
         "by the reads each is expected to produce"},
        {"depth-count-raw", Tier::debug, READ_SCORING, &READ_LIKELIHOOD,
         flag(FIELD(likelihood.depth_effective_reads), false),
         "count each read as one in the read-count term,\n"
         "instead of as its chance of being correctly mapped"},
        // Linkage.
        {"linkage-weight W", Tier::calling, LINKAGE, &READ_LIKELIHOOD,
         number(FIELD(linkage.weight)),
         "weight of the linkage model, which favours runs of\n"
         "genotypes that the -z/-g haplotypes carry; 0\n"
         "disables it [{}]",
         {{"hifi", "1", 9}}},
        {"linkage-scale N", Tier::advanced, LINKAGE, &READ_LIKELIHOOD,
         number(FIELD(linkage.scale)),
         "distance scale of linkage decay, in bp [{}]"},
        {"linkage-prior F", Tier::advanced, LINKAGE, &READ_LIKELIHOOD,
         number(FIELD(linkage.freq_prior)),
         "exponent on the haplotypes' allele-frequency prior\n"
         "[{}]",
         {{"illumina", "2", 10}}},
        {"linkage-mutation P", Tier::advanced, LINKAGE, &READ_LIKELIHOOD,
         number(FIELD(linkage.mutation)),
         "chance that a strand carries another allele than the\n"
         "haplotype it copies, so that an allele no haplotype\n"
         "carries is a mutation on one [{}]",
         {}, nullptr,
         {[](const CallOptions& o) { return !(o.linkage.mutation > 0.0 && o.linkage.mutation <= 0.5); },
          "--linkage-mutation takes a probability above 0 and at most 0.5"}},
        {"linkage-haps N", Tier::calling, LINKAGE, &READ_LIKELIHOOD,
         number<int>(FIELD(linkage.haplotypes)),
         "panel haplotypes the linkage model keeps at each\n"
         "site by rank, plus a carrier of each plausible\n"
         "allele and any pinned or window-edge haplotypes;\n"
         "0 keeps all [{}]",
         {}, nullptr,
         {[](const CallOptions& o) { return (int)o.linkage.haplotypes < 0; },
          "--linkage-haps takes a count >= 0"}},
        {"hp-prior F", Tier::advanced, LINKAGE, &READ_LIKELIHOOD,
         number(FIELD(linkage.hp_prior)),
         "exponent used instead of --linkage-prior where an\n"
         "allele differs from the reference only in the\n"
         "length of a homopolymer run; 0 disables it [{}]",
         {{"ont", "20", 8}, {"hifi", "0", 8}}},
        {"hp-prior-run N", Tier::advanced, LINKAGE, &READ_LIKELIHOOD,
         number<int>(FIELD(linkage.hp_prior_run)),
         "shortest homopolymer run for --hp-prior [{}]",
         {}, nullptr,
         {[](const CallOptions& o) { return o.linkage.hp_prior < 0.0 || (int)o.linkage.hp_prior_run < 1; },
          "--hp-prior takes a value >= 0, and --hp-prior-run a run of at least 1"}},
        {"sv-prior F", Tier::advanced, LINKAGE, &READ_LIKELIHOOD,
         number(FIELD(linkage.sv_prior)),
         string()
         + "exponent used instead of --linkage-prior, and of\n"
         "--hp-prior, where the longest and shortest\n"
         "candidate alleles differ in length by "
         + printed(LinkageModel::SV_PRIOR_MIN_SPREAD) + " bp or\n"
         "more; 0 disables it [{}]",
         {{"illumina", "4", 11}}, nullptr,
         {[](const CallOptions& o) { return o.linkage.sv_prior < 0.0; },
          "--sv-prior takes a value >= 0"}},
        {"no-phased", Tier::calling, LINKAGE, &READ_LIKELIHOOD,
         flag(FIELD(phased_output), false),
         "write unphased genotypes, without FORMAT/PS"},
        {"phased", Tier::calling, LINKAGE, &READ_LIKELIHOOD,
         flag(FIELD(phased_output)),
         "write phased genotypes, failing if the linkage\n"
         "model cannot run [on when the linkage model runs]"},
        // Off panel variants.
        {"off-panel", Tier::calling, OFF_PANEL_VARIANTS, &READ_LIKELIHOOD,
         flag(FIELD(off_panel)),
         "also call SNVs and indels of 1-49 bp that no graph\n"
         "walk spells, found as edits recurring in the reads\n"
         "[{}]"},
        {"no-off-panel", Tier::calling, OFF_PANEL_VARIANTS, &READ_LIKELIHOOD,
         flag(FIELD(off_panel), false),
         "do not call off-panel variants"},
        {"off-panel-bar B", Tier::advanced, OFF_PANEL_VARIANTS, &OFF_PANEL,
         off_panel_bar_value(),
         "call a candidate whose ALT is on >= K fragments\n"
         "and a fraction >= F of them, at GQ >= G and a\n"
         "depth ratio (DR) <= D (D 0: no limit), with B\n"
         "given as K,F,G[,D]; a base coverage can lower K\n"
         "[{}]"},
        {"off-panel-indels B", Tier::advanced, OFF_PANEL_VARIANTS, &OFF_PANEL,
         off_panel_indels_value(),
         "call an indel candidate whose ALT is on >= K\n"
         "fragments and a fraction >= F of them, unless its\n"
         "tract starts with a run of >= H of one base (H 0:\n"
         "no limit; 1: no indels), with B given as K,F,H;\n"
         "a base coverage can lower K [{}]",
         {{"ont", "7,0.25,5", 12}, {"hifi", "7,0.25,5", 12}}},
        // Read phasing.
        {"read-phasing", Tier::calling, READ_PHASING, &READ_LIKELIHOOD,
         flag(FIELD(read_phasing)),
         "phase heterozygous sites with the reads that span\n"
         "them, not only with the haplotypes",
         {{"ont", nullptr, 1}, {"hifi", nullptr, 1}, {"illumina", nullptr, 1}}},
        {"no-read-phasing", Tier::calling, READ_PHASING, &READ_LIKELIHOOD,
         flag(FIELD(read_phasing), false),
         "phase with the haplotypes only (default)"},
        {"phase-min-q N", Tier::advanced, READ_PHASING, &READ_LIKELIHOOD,
         number(FIELD(read_phasing_params.reliability)),
         string()
         + "minimum mean read confidence (phred) for a site to\n"
         "join the phase chain\n"
         "[{}, or " + printed(OPTIMAL_PAIRING_PHASE_MIN_Q) + " under --optimal-pairing]"},
        {"phase-break N", Tier::advanced, READ_PHASING, &READ_LIKELIHOOD,
         number(FIELD(read_phasing_params.break_threshold)),
         "break the phase chain where the reads linking two\n"
         "neighbouring sites give under N log10 units of\n"
         "evidence [{}]"},
        {"phase-relink N", Tier::advanced, READ_PHASING, &READ_LIKELIHOOD,
         number(FIELD(read_phasing_params.relink)),
         "sites of the chain used on each side of a break to\n"
         "decide how to rejoin it [{}]"},
        {"phase-hang N", Tier::advanced, READ_PHASING, &READ_LIKELIHOOD,
         number(FIELD(read_phasing_params.hang)),
         "sites of the chain used to phase a site outside\n"
         "it: the nearest N/2+1 on each side [{}]"},
        {"phase-prior N", Tier::advanced, READ_PHASING, &READ_LIKELIHOOD,
         number(FIELD(read_phasing_params.panel_weight)),
         "weight, in log10 units, of the haplotypes' phase\n"
         "when phasing a site that is not in the chain, where\n"
         "too few sites measure how often it is wrong [{}]"},
        {"phase-coherence F", Tier::advanced, READ_PHASING, &READ_LIKELIHOOD,
         number(FIELD(read_phasing_params.coherence_min), outside(0, 1), "is a fraction in [0,1]").decimals(2),
         "minimum fraction of a site's reads that agree with\n"
         "their phase at other sites, for the site to stay\n"
         "in the phase chain; 0 disables the check [{}]"},
        {"phase-coh-rounds N", Tier::advanced, READ_PHASING, &READ_LIKELIHOOD,
         number(FIELD(read_phasing_params.coherence_rounds), below(1), "must be >= 1"),
         "maximum rounds of removing incoherent sites from\n"
         "the phase chain [{}]"},
        {"phase-cap N", Tier::debug, READ_PHASING, &READ_LIKELIHOOD,
         number(FIELD(read_phasing_params.cap)),
         "maximum evidence, in log10 units, from the reads\n"
         "linking two sites, or phasing a site outside the\n"
         "chain against one read-linked stretch of it; 0 for\n"
         "no maximum [{}]"},
        // Regenotyping.
        {"regenotype", Tier::calling, REGENOTYPING, &READ_LIKELIHOOD,
         flag(FIELD(regenotype)),
         "re-genotype sites after phasing, weighting each\n"
         "read toward the haplotype its other sites put it\n"
         "on (needs --read-phasing)",
         {{"ont", nullptr, 2}, {"hifi", nullptr, 2}, {"illumina", nullptr, 2}}},
        {"no-regenotype", Tier::calling, REGENOTYPING, &READ_LIKELIHOOD,
         flag(FIELD(regenotype), false),
         "do not re-genotype sites (default)"},
        {"no-regeno-haploid", Tier::calling, REGENOTYPING, &REGENO,
         flag(FIELD(regenotype_params.haploid_include), false),
         "at a nested site that only one haplotype carries,\n"
         "do not down-weight reads whose strand log-odds\n"
         "place them on the other haplotype"},
        {"regeno-temper N", Tier::advanced, REGENOTYPING, &REGENO,
         number(FIELD(regenotype_params.temper), below(0), "must be >= 0 (0 leaves the genotypes unchanged)"),
         "scale on each read's strand log-odds; 0 leaves the\n"
         "genotypes unchanged [fitted to the data]"},
        {"regeno-passes N", Tier::advanced, REGENOTYPING, &REGENO,
         number(FIELD(regenotype_passes), outside(1, 20), "must be between 1 and 20"),
         "rounds to run, each with one linkage pass,\n"
         "counting the first, which comes before any\n"
         "re-genotyping; stops early if genotypes stop\n"
         "changing. 1 only reports what re-genotyping\n"
         "would change [{}]"},
        {"regeno-ceiling N", Tier::advanced, REGENOTYPING, &REGENO,
         number(FIELD(regenotype_params.ceiling), [](double x) { return x <= 0.0 || x > 1.0; },
                "must be in (0, 1]; 1 means no limit"),
         "scale on how far a read's haplotype probability\n"
         "may move from 1/2; 1 means no limit [{}]"},
        // Anchors.
        {"anchors-out FILE", Tier::calling, ANCHORS, &READ_LIKELIHOOD,
         custom([](CallOptions& o, const char* argument, const string&, const Logger&) {
             o.anchors_out = argument;
             o.anchor_params.enabled = true;
         }),
         "write assembly anchors to FILE: the reads at each\n"
         "genotyped snarl's boundaries, grouped by the\n"
         "called allele they fit, and at points spaced\n"
         "along unbranched node runs"},
        {"anchors-het-only", Tier::calling, ANCHORS, &ANCHOR_FILE,
         flag(FIELD(anchor_params.het_only)),
         "write anchors only at heterozygous sites"},
        {"anchors-min-gqn F", Tier::calling, ANCHORS, &ANCHOR_FILE,
         number(FIELD(anchor_params.min_gqn)),
         "minimum site GQN for a site's anchors [{}]"},
        {"anchors-min-q F", Tier::calling, ANCHORS, &ANCHOR_FILE,
         number(FIELD(anchor_params.min_read_score)),
         "minimum confidence (phred) of a read's placement\n"
         "[{}]"},
        {"anchors-fill N", Tier::calling, ANCHORS, &ANCHOR_FILE,
         number<int64_t>(FIELD(anchor_params.fill_spacing), below(0), "must be at least 0"),
         "also pin points every N bp inside unbranched node\n"
         "runs longer than N bp; 0 turns this off [{}]"},
        {"anchors-hom-split", Tier::calling, ANCHORS, &ANCHOR_FILE,
         flag(FIELD(anchor_params.hom_split)),
         "with --read-phasing, split the reads at a\n"
         "homozygous site into two haplotypes by their\n"
         "strand log-odds"},
        {"no-anchors-phase-hets", Tier::calling, ANCHORS, &ANCHOR_FILE,
         flag(FIELD(anchor_params.phase_hets), false),
         "place reads at a heterozygous site by allele\n"
         "match alone, not also by strand log-odds"},
        {"anchors-leaf-only", Tier::advanced, ANCHORS, &ANCHOR_FILE,
         flag(FIELD(anchor_params.leaf_only)),
         "write anchors only at leaf snarls"},
        {"anchors-reads N", Tier::advanced, ANCHORS, &ANCHOR_FILE,
         number(FIELD(anchor_params.min_reads)),
         "minimum reads per anchor [{}]"},
        {"anchors-keep-off-call", Tier::advanced, ANCHORS, &ANCHOR_FILE,
         flag(FIELD(anchor_params.keep_off_call)),
         "keep reads whose best-fitting allele was not\n"
         "called"},
        {"anchors-end-new N", Tier::advanced, ANCHORS, &ANCHOR_FILE,
         number(FIELD(anchor_params.end_pin_min_new)),
         "write a snarl's end anchor only if it has at least\n"
         "N reads that its start anchor lacks [{}]"},
        {"split-min-q N", Tier::advanced, ANCHORS, &ANCHOR_FILE,
         number(FIELD(anchor_params.phase_min), below(0), "must be at least 0"),
         "minimum |strand log-odds|, tempered, for a read\n"
         "to count as confidently placed when splitting [{}]"},
        {"split-min-side N", Tier::advanced, ANCHORS, &ANCHOR_FILE,
         number(FIELD(anchor_params.phase_min_side), below(1), "must be at least 1"),
         "confidently placed reads needed on each haplotype\n"
         "to split a homozygous site [{}]"},
        // Mosaic.
        {"mosaic-out FILE", Tier::calling, MOSAIC, &READ_LIKELIHOOD,
         text(FIELD(mosaic.path)),
         "write the genome as a mosaic of the -z/-g\n"
         "haplotypes to FILE (implies --phased)"},
        {"mosaic-break-unexplained", Tier::advanced, MOSAIC, &MOSAIC_FILE,
         flag(FIELD(mosaic.connect_unexplained), false),
         "end a mosaic segment where no haplotype explains\n"
         "a stretch, instead of continuing the flanking one"},
        {"no-mosaic-patch-gaps", Tier::advanced, MOSAIC, &MOSAIC_FILE,
         flag(FIELD(mosaic.patch_gaps), false),
         "leave a gap where no haplotype can be followed,\n"
         "instead of filling it with the reference"},
        {"no-mosaic-nested", Tier::debug, MOSAIC, &MOSAIC_FILE,
         flag(FIELD(mosaic.keep_nested), false),
         "ignore nested sites, following each enclosing\n"
         "site's haplotype through its nested snarls"},
        // Output.
        {"graph-out FILE", Tier::calling, OUTPUT, &READ_LIKELIHOOD,
         text(FIELD(graph_out.graph_path)),
         "write the input graph with the called strands as\n"
         "paths of sample <sample>.vgcall to FILE, as GFA\n"
         "compressed with BGZF (gzip -dc FILE > g.gfa first\n"
         "if a tool needs plain GFA)"},
        {"gaf-out FILE", Tier::calling, OUTPUT, &READ_LIKELIHOOD,
         text(FIELD(graph_out.gaf_path)),
         "write the --gaf-reads records to FILE (BGZF), with\n"
         "each read's strand, and the reads of a rebuilt\n"
         "allele aligned to it"},
        {"fasta-out FILE", Tier::calling, OUTPUT, &READ_LIKELIHOOD,
         text(FIELD(graph_out.fasta_path)),
         "write the called strands to FILE as FASTA: the\n"
         "bases of each --graph-out path of <sample>.vgcall,\n"
         "under the path's name (BGZF if FILE ends in .gz)"},
        {"graph-out-split", Tier::calling, OUTPUT, &GRAPH_AND_GAF,
         flag(FIELD(graph_out.split)),
         "split input nodes where a called change begins or\n"
         "ends, writing FILE.translation"},
        {"graph-out-uncompressed", Tier::calling, OUTPUT, &GRAPH_AND_GAF,
         flag(FIELD(graph_out.compress), false),
         "write the --graph-out GFA as plain text"},
        {"check-output", Tier::debug, OUTPUT, &READ_LIKELIHOOD,
         flag(FIELD(check_output)),
         "debug: check the records against the called\n"
         "strands, and the --graph-out graph and --gaf-out\n"
         "GAF, and report on stderr"},
        // Marks.
        {"marks-out FILE", Tier::calling, MARKS, &READ_LIKELIHOOD,
         text(FIELD(marks_out)),
         "write a TSV of marked reference stretches to FILE:\n"
         "path, start (0-based), end, kind and detail;\n"
         "kinds: nopanel (the graph's reference_only tag\n"
         "lists it), fill (one row per haplotype whose\n"
         "assembled allele keeps called bases where no\n"
         "contig is placed), assembly-dropped (a site whose\n"
         "assembly is not used, with why)"},
        // Quality.
        {"min-confidence X", Tier::calling, QUALITY, &READ_LIKELIHOOD,
         number(FIELD(min_confidence)),
         "set FILTER to lowconf on records with GQN below X;\n"
         "0 disables it [{}]"},
        {"no-share-quality", Tier::advanced, QUALITY, &READ_LIKELIHOOD,
         flag(FIELD(no_share_quality)),
         "do not scale GQ by the fraction of reads the\n"
         "called genotype explains (GQI is never scaled)"},
        {"depth-quality A", Tier::debug, QUALITY, &READ_LIKELIHOOD,
         number(FIELD(depth_quality)),
         "scale GQ by exp(-A * |ln DR|) at records whose\n"
         "alleles differ in length by 50 bp or more [{}]"},
    };
    return options;
}

#undef FIELD

// What is derived from the table.

/// The option number of the first option of the table. It is above those of the other options of
/// vg call, and the others follow in order.
static constexpr int FIRST_NUMBER = 2000;

void add_read_likelihood_options(vector<struct option>& long_options) {
    // getopt keeps pointers to the names, so they must outlive this call.
    static const vector<string> names = [] {
        vector<string> all;
        for (const ReadLikelihoodOption& row : read_likelihood_options()) {
            all.push_back(row.name());
        }
        return all;
    }();
    for (size_t i = 0; i < names.size(); ++i) {
        const ReadLikelihoodOption& row = read_likelihood_options()[i];
        const int argument = row.value.takes_argument ? required_argument : no_argument;
        long_options.push_back({names[i].c_str(), argument, nullptr, FIRST_NUMBER + (int)i});
        if (row.alias != nullptr) {
            long_options.push_back({row.alias, argument, nullptr, FIRST_NUMBER + (int)i});
        }
    }
}

bool apply_read_likelihood_option(CallOptions& opts, int number, const char* argument,
                                  const Logger& logger) {
    const vector<ReadLikelihoodOption>& options = read_likelihood_options();
    if (number < FIRST_NUMBER || number >= FIRST_NUMBER + (int)options.size()) {
        return false;
    }
    const ReadLikelihoodOption& row = options[number - FIRST_NUMBER];
    row.value.set(opts, argument, "--" + row.name(), logger);
    opts.given.insert(row.name());
    return true;
}

/// Apply the --preset, if any, to the options the command line did not give: to the option `only`,
/// or to all of them where it is empty. An unknown preset is a user error, which exits.
static void apply_preset(CallOptions& opts, const Logger& logger, const string& only = "") {
    if (opts.preset.empty()) {
        return;
    }
    if (std::ranges::find(PRESETS, opts.preset) == PRESETS.end()) {
        logger.error() << "unknown --preset '" << opts.preset << "'; known presets: "
                       << join_with_commas(PRESETS) << endl;
    }
    for (const ReadLikelihoodOption& row : read_likelihood_options()) {
        if (!only.empty() && row.name() != only) {
            continue;
        }
        for (const PresetValue& setting : row.presets) {
            if (setting.preset == opts.preset && !opts.is_explicit(row.name())
                && (setting.applies == nullptr || setting.applies(opts))) {
                row.value.set(opts, setting.value, "--" + row.name(), logger);
            }
        }
    }
}

void settle_read_likelihood_options(CallOptions& opts, const Logger& logger) {
    // Reads choose the read-likelihood path, as --read-likelihood does; a pack alone chooses the
    // pack-based path.
    if (!opts.reads.gam.empty() || !opts.reads.gaf.empty() || !opts.reads.gaf_base.empty()) {
        opts.read_likelihood = true;
    }
    // A preset can turn read consensus on, and the defaults below follow from whether it is on.
    apply_preset(opts, logger, "read-consensus");
    // Plegma builds the read consensus where vg has it, with defaults of its own.
    if (opts.read_consensus.enabled) {
        if (!opts.is_explicit("consensus-method") && have_plegma()) {
            opts.read_consensus.consensus.method = ConsensusMethod::plegma;
        }
        if (with_plegma(opts)) {
            if (!opts.is_explicit("consensus-max-reads")) {
                opts.read_consensus.consensus.max_reads = PLEGMA_MAX_READS;
            }
            if (!opts.is_explicit("consensus-min-gain")) {
                opts.read_consensus.min_gain = PLEGMA_MIN_GAIN;
            }
        }
    }
    apply_preset(opts, logger);
}

/**
 * Refuse the options given for a subsystem that is off, and exit.
 *
 * An option is refused with the outermost subsystem that contains it and is off, since that is
 * the one to turn on first.
 */
static void refuse_inactive_options(const CallOptions& opts, const Logger& logger) {
    // The options to refuse, by the name of the subsystem they are refused with.
    map<string, pair<const Subsystem*, vector<string>>> refused;
    for (const ReadLikelihoodOption& row : read_likelihood_options()) {
        if (!opts.given.contains(row.name())) {
            continue;
        }
        const Subsystem* outermost_off = nullptr;
        for (const Subsystem* s = row.subsystem; s != nullptr; s = s->within) {
            if (!s->on(opts)) {
                outermost_off = s;
            }
        }
        if (outermost_off != nullptr) {
            auto& [subsystem, names] = refused[outermost_off->name];
            subsystem = outermost_off;
            names.push_back("--" + row.name());
        }
    }
    // Only the first subsystem is reported, since logger.error() exits.
    for (auto& [name, options] : refused) {
        auto& [subsystem, names] = options;
        std::ranges::sort(names);
        logger.error() << join_with_commas(names)
                       << (names.size() == 1 ? " only applies to " : " only apply to ") << name
                       << ", which " << subsystem->switch_option << " turns on" << endl;
    }
}

// The help.

/// The column where the description of an option starts, and the width of a line.
static constexpr size_t HELP_COLUMN = 28;
static constexpr size_t HELP_WIDTH = 80;

/// Return what each preset sets, wrapped to the description column, with no indent.
static string preset_help() {
    const size_t width = HELP_WIDTH - HELP_COLUMN;
    vector<string> lines;
    for (const string& preset : PRESETS) {
        map<int, string> items;
        for (const ReadLikelihoodOption& row : read_likelihood_options()) {
            for (const PresetValue& setting : row.presets) {
                if (setting.preset == preset && setting.place != NOT_LISTED) {
                    items[setting.place] = "--" + row.name()
                        + (setting.value != nullptr ? string(" ") + setting.value : "");
                }
            }
        }
        string line = preset + ":";
        for (const auto& [place, item] : items) {
            if (line.size() + 1 + item.size() > width) {
                lines.push_back(line);
                line = item;
            } else {
                line += " " + item;
            }
        }
        lines.push_back(line);
    }
    string all = lines.front();
    for (size_t i = 1; i < lines.size(); ++i) {
        all += "\n" + lines[i];
    }
    return all;
}

/// Return the help of an option, with what stands in braces filled in.
static string filled_help(const ReadLikelihoodOption& row) {
    static CallOptions defaults;
    string help = row.help;
    auto fill = [&](const string& name, const function<string()>& text) {
        const size_t at = help.find("{" + name + "}");
        if (at != string::npos) {
            help.replace(at, name.size() + 2, text());
        }
    };
    fill("", [&]() { return row.value.print(defaults); });
    fill("presets", preset_help);
    for (const PresetValue& setting : row.presets) {
        fill(setting.preset, [&]() { return string(setting.value); });
    }
    return help;
}

void print_read_likelihood_help(ostream& out) {
    const string indent(HELP_COLUMN, ' ');
    for (const auto& [tier, tier_heading] : TIER_HEADINGS) {
        out << tier_heading << endl;
        const Section* section = nullptr;
        for (const ReadLikelihoodOption& row : read_likelihood_options()) {
            if (&row.section != section) {
                section = &row.section;
                if (const char* heading = section->heading(tier)) {
                    out << "  " << heading << endl;
                }
            }
            if (row.tier != tier) {
                continue;
            }
            string line = string("      --") + row.usage;
            if (line.size() + 2 > HELP_COLUMN) {
                // The description starts on the next line.
                out << line << endl;
                line.clear();
            }
            line.resize(HELP_COLUMN, ' ');
            stringstream help(filled_help(row));
            for (string text; std::getline(help, text);) {
                out << line << text << endl;
                line = indent;
            }
        }
    }
}

// The checks.

string read_path(const CallOptions& opts) {
    return opts.is_explicit("read-likelihood") ? "--read-likelihood"
           : !opts.reads.gam.empty()           ? "--gam"
           : !opts.reads.gaf.empty()           ? "--gaf-reads"
                                               : "--gaf-base";
}

void check_call_options(const CallOptions& opts, const Logger& logger) {
    if (!opts.read_likelihood && opts.pack_filename.empty()) {
        logger.error() << "nothing to call from: give reads (--gaf-reads, --gam or --gaf-base) "
                       << "for the read-likelihood path, or a pack (-k) for the pack-based path"
                       << endl;
    }
    if (opts.trav_padding > 0 && opts.traversals_only == false) {
        logger.error() << "-M option can only be used in conjunction with -T" << endl;
    }
    for (const ReadLikelihoodOption& row : read_likelihood_options()) {
        if (row.check.bad != nullptr && row.check.bad(opts)) {
            refuse(row.check.message);
        }
    }

    if (!opts.vcf_filename.empty() && opts.genotype_snarls) {
        logger.error() << "-v and -a options cannot be used together" << endl;
    }

    if ((opts.min_allele_len > 0 || opts.max_allele_len < numeric_limits<size_t>::max())
        && (opts.legacy || !opts.vcf_filename.empty() || opts.bottom_up)) {
        logger.error() << "-c/-C not supported with -v, --legacy, or --bottom-up" << endl;
    }
    if (!opts.ref_paths.empty() && !opts.ref_sample.empty()) {
        logger.error() << "-S cannot be used with -p" << endl;
    }
    if (!opts.ref_path_prefixes.empty() && !opts.ref_sample.empty()) {
        logger.error() << "-S cannot be used with -P" << endl;
    }
    if (!opts.ref_path_prefixes.empty() && !opts.ref_paths.empty()) {
        logger.error() << "-P cannot be used with -p" << endl;
    }
    if (!opts.ploidy_bed_filename.empty() && opts.ploidy_preset.has_value()) {
        logger.error() << "--ploidy-bed cannot be used with --ploidy-preset" << endl;
    }
    // Only the read-likelihood caller reads its sites through the interface a distance index
    // has. The pack support finders, the VCF genotyper and the legacy caller need the snarls
    // themselves.
    if (!opts.dist_filename.empty()
        && (!opts.snarl_filename.empty() || !opts.pack_filename.empty()
            || !opts.vcf_filename.empty() || opts.legacy)) {
        logger.error() << "--dist-name cannot be used with -r, -k, -v or --legacy" << endl;
    }
}

void refuse_phase_dependents(CallOptions& opts, const string& why, const Logger& logger) {
    vector<string> offenders;
    if (opts.read_phasing && opts.is_explicit("read-phasing")) {
        offenders.emplace_back("--read-phasing");
    }
    if (opts.regenotype && opts.is_explicit("regenotype")) {
        offenders.emplace_back("--regenotype");
    }
    if (opts.anchor_params.hom_split) {
        offenders.emplace_back("--anchors-hom-split");
    }
    if (!offenders.empty()) {
        logger.error() << join_with_commas(offenders) << (offenders.size() == 1 ? " starts" : " start")
                       << " from the phase the linkage model gives each site, " << why
                       << endl;
    }
    opts.read_phasing = false;
    opts.regenotype = false;
}

void check_read_likelihood_options(CallOptions& opts, const Logger& logger) {
    // An index is useless without the reads it indexes, whatever else is given.
    if (!opts.reads.gam_index.empty() && opts.reads.gam.empty()) {
        logger.error() << "--gam-index requires --gam" << endl;
    }
    if (!opts.reads.gaf_index.empty() && opts.reads.gaf.empty()) {
        logger.error() << "--gaf-index requires --gaf-reads" << endl;
    }

    // Refuse options for a subsystem that is off.
    refuse_inactive_options(opts, logger);

    if (opts.is_explicit("phased") && !opts.phased_output) {
        refuse_phase_dependents(opts, "which --no-phased turns off", logger);
    }

    // --read-likelihood needs exactly one read source, and cannot be combined with the ratio
    // support caller or with the calling modes the read-likelihood caller does not have.
    if (opts.read_likelihood) {
        int read_source_count = (opts.reads.gam.empty() ? 0 : 1) + (opts.reads.gaf.empty() ? 0 : 1) +
                                (opts.reads.gaf_base.empty() ? 0 : 1);
        if (read_source_count == 0) {
            logger.error() << "--read-likelihood requires reads: pass --gam, --gaf-reads, "
                           << "or --gaf-base" << endl;
        }
        if (read_source_count > 1) {
            logger.error() << "--gam, --gaf-reads, and --gaf-base are mutually exclusive" << endl;
        }
        if (opts.ratio_caller) {
            logger.error() << read_path(opts) << " and -B/--bias-mode are mutually exclusive" << endl;
        }
        vector<string> modes;
        if (opts.legacy) {
            modes.emplace_back("--legacy");
        }
        if (opts.bottom_up) {
            modes.emplace_back("--bottom-up");
        }
        if (opts.top_down) {
            modes.emplace_back("--top-down");
        }
        if (opts.star_allele) {
            modes.emplace_back("-Y/--star-allele");
        }
        if (opts.call_chains) {
            modes.emplace_back("-I/--chains");
        }
        if (opts.gaf_output && !opts.traversals_only) {
            modes.emplace_back("-G/--gaf");
        }
        if (opts.traversals_only) {
            modes.emplace_back("-T/--traversals");
        }
        if (!opts.vcf_filename.empty()) {
            modes.emplace_back("-v/--vcf");
        }
        if (!modes.empty()) {
            logger.error() << read_path(opts) << " cannot be used with " << join_with_commas(modes) << endl;
        }
    }
}

void check_read_scores(CallOptions& opts, const Logger& logger) {
    if (opts.likelihood.max_mismap_prob <= 0.0 || opts.likelihood.max_mismap_prob >= 1.0) {
        logger.error() << "--mismap-max must be in (0, 1)" << endl;
    }
    if (opts.likelihood.min_mismap_prob <= 0.0 || opts.likelihood.min_mismap_prob > opts.likelihood.max_mismap_prob) {
        logger.error() << "--mismap-min must be in (0, --mismap-max]" << endl;
    }
    // --optimal-pairing also finds good pairings for the alleles a read did not come from, which
    // lowers reads' confidence at heterozygous sites, so --phase-min-q has a lower default with it.
    if (opts.likelihood.optimal_pairing && !opts.is_explicit("phase-min-q")) {
        opts.read_phasing_params.reliability = OPTIMAL_PAIRING_PHASE_MIN_Q;
    }
    // Under read phasing, refuse a --phase-min-q above the heterozygous score ceiling. The ceiling
    // is the confidence of a read that fits one of two equal-length alleles perfectly and the other
    // not at all, phred(e / (e + (1 - e) / 2)) for e = --mismap-min. Sites whose alleles are of
    // similar length cannot reach it, so read phasing would do almost nothing.
    if (opts.read_phasing) {
        const double het_ceiling =
            -10.0 * log10(opts.likelihood.min_mismap_prob / (opts.likelihood.min_mismap_prob + (1.0 - opts.likelihood.min_mismap_prob) / 2.0));
        if (opts.read_phasing_params.reliability > het_ceiling) {
            logger.error() << "--phase-min-q " << opts.read_phasing_params.reliability
                           << " is above the heterozygous score ceiling of " << het_ceiling
                           << " implied by --mismap-min " << opts.likelihood.min_mismap_prob
                           << "; no site could be reliable" << endl;
        }
    }
}

}
}
