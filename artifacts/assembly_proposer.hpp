#ifndef VG_ASSEMBLY_PROPOSER_HPP_INCLUDED
#define VG_ASSEMBLY_PROPOSER_HPP_INCLUDED

/** \file assembly_proposer.hpp
 *
 * The proposer that assembles the reads of each strand of a top-level site that read consensus
 * cannot take and whose reads disagree with the call.
 */

#include <array>
#include <atomic>
#include <cstdint>
#include <functional>
#include <map>
#include <memory>
#include <optional>
#include <ostream>
#include <string>
#include <unordered_map>
#include <unordered_set>
#include <utility>
#include <vector>

#include "assembly_report.hpp"
#include "allele_placement.hpp"
#include "allele_proposal.hpp"
#include "allele_realign.hpp"
#include "allele_splicer.hpp"
#include "assembly_job_dispatcher.hpp"
#include "assembly_selection.hpp"
#include "contig_scaffold.hpp"
#include "proposal_parts.hpp"
#include "read_assembler.hpp"
#include "staged_site.hpp"

namespace vg::multipass {

using namespace std;

/**
 * Return the nodes a unit's reads are taken on: `window`, which holds the nodes of its strands'
 * windows, and every node of each site whose bounds are in `site_bounds`, each a site's start
 * bound read into it and its end bound read out of it.
 *
 * A site's nodes are all the nodes reached from its bounds without crossing them, by edges either
 * way (`site_contents`): the nodes of its nested sites, of branches that no called walk or
 * reference path takes, and of tips, such as a haplotype that starts inside it, are all in it. So
 * a read placed anywhere in a site is the site's, whichever walks are called there.
 */
unordered_set<nid_t> unit_read_nodes(const HandleGraph& graph,
                                     const vector<pair<handle_t, handle_t>>& site_bounds,
                                     unordered_set<nid_t> window);

/// The settings of the assembly proposer.
struct AssemblyOptions {
    /// Whether the proposer runs.
    bool enabled = false;
    /// Whether the proposer reports its work on stderr: the coverage it measured, its jobs, and
    /// each unit's reads, contigs and cuts.
    bool report = false;
    /// Where each unit's assembler directory is kept, with its site strands' bases and its reads'
    /// strands, instead of being removed; empty to remove it.
    string keep_directory;
    /// Whether each strand's reads are assembled apart, instead of all of a unit's reads
    /// together.
    bool per_strand = false;
    /// The `--max-chain-predecessors` of giraffe when it aligns reads to assembled alleles, or 0
    /// for no cap. Megabase satellite alleles give a seed thousands of predecessors in reach;
    /// 300 keeps the chains that decide a call.
    size_t chain_predecessors = 300;
    /// Whether the reads are not aligned to the assembled alleles. Each strand of an assembled
    /// site is then called as its kept allele, or as what it was called as where it keeps none,
    /// rather than by its reads' scores.
    bool no_realign = false;
    /// Whether a unit's reads are only those on its strands' windows: the nodes each strand's
    /// called walk takes across its sites, and the reference path's between and beside them. By
    /// default a unit also takes the reads on every node of its sites (`unit_read_nodes`),
    /// whatever walk is called there. Kept for comparing the two; not for use.
    bool walk_reads = false;
    /// Whether the scaffolder takes a contig at a site only where it lands in the site's flanks,
    /// and gives each contig to one site of its unit (`ScaffoldOptions::flank_partition`). Off
    /// only for comparing the two; not for use.
    bool partition = true;
    /// Units to be made one, each named as its first site's id made safe for a file name (the
    /// name of its kept directory): their reads are assembled once, and each of their sites is
    /// scaffolded apart from those contigs. Test scaffolding for pooling; not for use.
    vector<vector<string>> pools;
    /// Whether units are pooled where the reads' secondary records link them (`pool_units`):
    /// each sends at least `pool_link_fraction` of the smaller unit's reads to the other as
    /// secondaries, and they are within `pool_distance` bases on one reference path. A GAF with
    /// no secondary records (`tp:A:S`) pools nothing.
    bool auto_pool = true;
    double pool_link_fraction = 0.05;
    int64_t pool_distance = 5'000'000;
    /// The assembler of each unit's reads.
    shared_ptr<const ReadAssembler> assembler = make_shared<HifiasmAssembler>();
    /// How many times the sample's reads cover the two copies of a diploid region, together. Each
    /// assembly's genome size, given to the assembler, is computed from it
    /// (`assembly_genome_size`). Where it is empty, `propose()` measures it
    /// (`two_copy_read_depth`): the median read count of the call's top-level sites called at two
    /// copies, edit sites left out. A read depth measured at fewer than `min_depth_sites` sites
    /// gives no genome size. 0 gives no genome size: the assembler finds the coverage from its
    /// reads, which repeats can mislead.
    optional<double> coverage;
    /// The fewest sites whose read depth is taken as the coverage, where it is measured. A call of
    /// a short region has too few sites for their median to stand for the sample's coverage. Sites
    /// above the floor can still all lie in one repeat, whose depth they then give.
    size_t min_depth_sites = 1000;
};

/// Return which strands of a site a read counts on when the site is selected: the strand the
/// read strand table puts it on (`ReadStrandTable::read_strand_of`, `strand`), where that is in
/// the site's phase set `phase_set`, and otherwise both. A strand the site has no window for
/// (`has`) counts no read.
array<bool, 2> read_sets_of(const optional<pair<int, size_t>>& strand, size_t phase_set,
                            const array<bool, 2>& has);

/// Return whether each strand's reads of a unit are assembled apart, where that is asked for
/// (`per_strand`): where the unit, with the phase set `phase_set` and the strands `has`, does
/// not have both strands with no phase set, in which case its reads cannot be told apart.
bool assembled_apart(bool per_strand, size_t phase_set, const array<bool, 2>& has);

/// The bases a site's alleles take from a contig, and the stretches of the contig as given that
/// they take.
struct ContigUse {
    size_t bases = 0;
    vector<pair<int64_t, int64_t>> pieces;
};

/// Return the use `result`'s alleles make of each contig, by the contig's name, given the
/// contigs' `lengths` by name.
map<string, ContigUse> contig_uses(const ScaffoldResult& result,
                                   const unordered_map<string, size_t>& lengths);

/// Given the use each of a unit's sites makes of each contig (`contig_uses`), return for each
/// site the contigs, in the order of their names, it must give up: where two sites take stretches
/// of a contig that overlap by `SCAFFOLD_KMER + SCAFFOLD_MIN_ANCHORS - 1` bases or more, the one
/// that takes fewer of its bases, the later one on a tie.
vector<vector<string>> contigs_given_elsewhere(const vector<map<string, ContigUse>>& uses);

/// Return whether `placed` changes the walk by an insertion or deletion of
/// `LARGE_INDEL_MIN_LENGTH` bases or more.
bool has_large_change(const Placement& placed);

/// Return which strands of a site, each with its allele's placement on its called walk where it has
/// one, and whether the allele `differs` from the bases the strand is called as, get their allele
/// proposed: where either placement has a large indel, each strand whose allele differs; otherwise
/// neither. Read consensus does not take a site that is made again with an assembled allele, so
/// this is where the other strand gets its own.
array<bool, 2> strands_to_propose(const array<optional<Placement>, 2>& placed,
                                  const array<bool, 2>& differs);

/**
 * The proposer that builds a new allele for each strand of a top-level site by assembling the
 * strand's reads.
 *
 * It is given the top-level sites that read consensus cannot take: too few reads span them, or
 * a strand is called as more bases than the scorer aligns of a read.
 *
 * ## Which sites
 *
 * A read counts on the strands `read_sets_of` gives. A site is selected
 * where, on either strand, enough of the strand's reads have a large indel or
 * an unaligned end inside the site in one stretch of its called walk (`local_share`,
 * `min_share`). The selected sites whose read windows (below) share a node are
 * one unit, assembled once.
 *
 * ## A unit of several sites
 *
 * A unit of several sites is one site across its run (`chain_run`): the top-level sites from its
 * first site to its last along their chain, with every one between, where they can be one site
 * (`placed_alike`, `same_phase`) and each strand that crosses one of its sites crosses them all.
 * A strand's window across the run is its walk from the first site's start bound to the last
 * site's end bound, with its bases along the reference path and its walk across each site, the
 * changes called at edit sites among them, the first site's window before it and the last's
 * after it. The unit's reads are also those on that walk. The run is scaffolded, placed, kept and
 * aligned to as one site, and is made, as a run, by the caller's `build`. Where the run cannot be
 * formed, keeps no allele, or is not made, each site of the unit is proposed on its own, from the
 * same contigs.
 *
 * ## The reads of a strand
 *
 * The window of a strand at a site is the nodes its walk takes from `flank` bases
 * before the site's start bound ends to `flank` bases after its end bound starts, counted along
 * that walk: along the reference path between top-level sites, and along the strand's walk
 * across each. A unit's window is its sites' windows together.
 *
 * A read is taken where its one record has `min_window_bases` bases or more on the nodes of the
 * unit's window and of its sites (`unit_read_nodes`), each node counted once with all its bases,
 * whatever its strand. The reads the read source drops for their mapping quality alone
 * (`SiteReadSource::for_each_read_below_floor`) are taken the same way where no record of theirs
 * passes; they are assembled and scored nowhere. A read is written whole, with the bases its
 * alignment leaves unaligned at either end.
 *
 * ## The allele
 *
 * The unit's reads are assembled once, by `AssemblyOptions::assembler`, hifiasm unless the options
 * give another (`HifiasmAssembler`). An assembly of both copies' reads is given a genome size, its
 * read bases over the sample's coverage (`assembly_genome_size`), where that coverage is above 0:
 * `propose()` takes it from the options, or measures it from the read counts of the call's sites
 * (`chosen_coverage`). The assembly's haplotype contigs, both haplotypes' together, are laid along
 * each site's two strands by `scaffold_alleles`, which gives each contig a strand and builds each
 * strand's allele between the site's bounds from the contigs of that strand, with the strand's
 * called bases filling where no contig reaches. Each strand's guide is its bases over the read
 * window, as far as its called walk goes. The scaffolder may move a bound to one of the places
 * `bound_candidates` gives, up to the bounds of the other selected sites; the site or run then
 * grows to the sites the moved bounds are at, and is made one site across the grown run, as a
 * unit's run is (`grow`). Where that cannot be done, it is scaffolded again with its bounds where
 * they are. Where each strand's reads are assembled apart (`AssemblyOptions::per_strand`), a
 * strand's reads are those `read_sets_of` puts on it, with the unit's phase set, and the primary
 * contigs of each strand's assembly serve that strand. A read with no strand in that phase set goes
 * to both strands' assemblies, and so does every read below the mapping quality floor. A unit with
 * both strands whose sites do not all share one phase set cannot have its reads told apart. It is
 * assembled once, and the scaffolder gives its contigs their strands. A site strand is refused
 * where the assembler fails, where no contig gives its allele a base, or where the allele cannot be
 * placed on the strand's called walk. Where either strand's allele changes its walk by a large
 * indel (`has_large_change`), each strand's allele that differs from the bases the strand is called
 * as (its steps' bases) is kept; where neither does, none is. A site that is not made again with a
 * kept allele is left to read consensus as if it had not been given to the proposer.
 *
 * ## The region's reads
 *
 * The reads with a record on the site's nodes, which are the reads scored there, are aligned,
 * each with its records on the nodes either strand's walk takes within
 * `realign_flank` bases of the site, with giraffe, as another run of
 * this program, to each kept allele with that many bases of the strand on either side
 * (`realign_reads`), so that each read can be scored against a new allele by an alignment to it
 * (`AlleleProposal::realigned`). Where that fails, the site keeps no new allele.
 *
 * ## How the work runs
 *
 * Writing each unit's reads, the units' assemblies, and each unit's finish (its alleles built,
 * placed and kept, and its region's reads realigned) run as jobs, as many at once as the threads
 * allow: a unit is assembled as soon as its reads are written, and finished as soon as its own
 * assemblies end, while other units are written, assembled or finished. `AssemblyJobDispatcher`
 * says which job starts next and on how many threads, planning the assembler's runs by its
 * datasheet (`ReadAssembler::datasheet`), and a crew of worker threads runs the jobs. A finish
 * hands its reads' realignment out as runs of giraffe that free threads take. A finish then makes
 * its sites, with the caller's `build`, while other units run; read consensus makes its sites on
 * many threads at once in the same way. The assembler makes the same contigs on any number of
 * threads, and giraffe the same alignments, a site is genotyped from its own reads whenever it is
 * made, and the proposals are taken in the order of the sites, so what is proposed does not depend
 * on how the jobs ran.
 */
class AssemblyProposer {
public:
    using Parts = ProposalParts;

    /// Set the proposer's settings.
    void set_options(const AssemblyOptions& new_options) { options = new_options; }

    /// Return whether the proposer runs.
    bool enabled() const { return options.enabled; }

    /// Get whether the reads are aligned to the assembled alleles.
    bool realigns() const { return !options.no_realign; }

    /// Get what the proposer did.
    const AssemblyCounts& counts() const { return counted; }

    /// What a selection holds.
    struct Selected;
    /// The sites selected and their units, from `select` to `propose`.
    class Selection {
    public:
        Selection();
        Selection(Selection&&) noexcept;
        Selection& operator=(Selection&&) noexcept;
        ~Selection();

    private:
        friend class AssemblyProposer;
        unique_ptr<Selected> held;
    };

    /**
     * Select among `sites` those whose reads show a large indel, and group them into units. Find
     * the run of each unit of several sites.
     *
     * @param top_level The top-level sites with a phase and a call, whose strand walks make up
     * the strands' whole walks. `sites` are among them, in their order.
     */
    Selection select(const Parts& parts, const AlleleSplicer& splicer,
                     const vector<StagedSite*>& top_level, const vector<StagedSite*>& sites);

    /**
     * Assemble the units of `selection`, made by `select` from `sites`, and propose the alleles
     * kept. A unit with a run is proposed as one site across it; where the run keeps no allele or
     * is not made, its sites are proposed one by one. `build` makes each proposal's site, as its
     * unit is finished, and is called on several threads at once. Where
     * `AssemblyOptions::coverage` is empty and there is a unit to assemble, the coverage is
     * measured (`chosen_coverage`). It is measured at all the call's staged top-level sites called
     * at two copies (`two_copy_read_depth`), not only at `sites`.
     *
     * @return The proposals of each run that keeps any and is made, and of each site that keeps
     * any and is made, its members as indices in the `top_level` given to `select`.
     */
    vector<SiteProposals> propose(const Parts& parts, const vector<StagedSite*>& sites,
                                  Selection&& selection,
                                  const function<void(SiteProposals&)>& build);

private:
    /// The strands' walks across the top-level sites of a contig.
    struct StrandWalks;
    /// One strand's walk through and around a site.
    struct Window;
    /// The selected sites whose read windows share a node, from their reads to their alleles.
    struct Unit;
    /// An assembly of a unit's reads.
    struct Assembly;
    /// The run of a unit of several sites, made one site.
    struct Span;
    /// A site or run given to the scaffolder, and what it made of it.
    struct Scaffolding;

    /// Return the nodes a unit with the sites `members`, their `windows` and the run `span`, if
    /// any, takes its reads on, the bound nodes of its windows in `bounds`, and how many of the
    /// nodes are its windows' in `window_nodes` (see `prepare`).
    unordered_set<nid_t> read_nodes(const Parts& parts, const vector<StagedSite*>& sites,
                                    const vector<size_t>& members,
                                    const vector<const array<optional<Window>, 2>*>& windows,
                                    const Span* span, unordered_set<nid_t>& bounds,
                                    size_t& window_nodes) const;

    /// Return the units to pool, each as the indices in `selected` of its sites' first sites,
    /// where `root` gives each selected site's unit: those the reads' secondary records link
    /// (`pool_units`). A read links unit A to unit B where it is one of B's reads and has a
    /// secondary record with `min_window_bases` bases or more on A's nodes. Each pair with links
    /// gets a report line.
    vector<vector<size_t>> link_units(const Parts& parts, const vector<StagedSite*>& sites,
                                      const vector<size_t>& selected,
                                      const vector<array<optional<Window>, 2>>& windows,
                                      const function<size_t(size_t)>& root) const;

    /// Join the units that are to be pooled, with `join`, where `root` gives each selected
    /// site's unit. These are the units the reads' secondary records link (`link_units`), under
    /// `AssemblyOptions::auto_pool`, and the units `AssemblyOptions::pools` names. Return the
    /// sites, as indices in `selected`, whose units were pooled.
    vector<size_t> pool_together(const Parts& parts, const vector<StagedSite*>& sites,
                                 const vector<size_t>& selected,
                                 const vector<array<optional<Window>, 2>>& windows,
                                 const function<size_t(size_t)>& root,
                                 const function<void(size_t, size_t)>& join) const;
    /// The crew of worker threads that runs the jobs of one call of `propose()`.
    class Crew;

    /// Keep in `selected` the top-level sites `top_level`, their bounds, the sites with no phase
    /// or call, the edit sites, and the bounds of the sites of its units.
    void index_chains(const Parts& parts, const vector<StagedSite*>& top_level,
                      Selected& selected) const;

    /// Give each unit of several sites of `selected` its span where it has one, and count why
    /// where it has none.
    void find_spans(const Parts& parts, const AlleleSplicer& splicer, Selected& selected);

    /// Return the span across `run`, of the top-level sites of `selected`, from the windows of its
    /// first site `head_windows` and of its last `tail_windows`, holding the nodes of `windows`,
    /// or nothing where a strand that crosses one of `windows` does not cross them all, or its
    /// walk across the run is not the walk its sites and the junctions between them make.
    unique_ptr<Span> make_span(const Parts& parts, const AlleleSplicer& splicer,
                               const Selected& selected, const SiteRun& run,
                               const array<optional<Window>, 2>& head_windows,
                               const array<optional<Window>, 2>& tail_windows,
                               const vector<const array<optional<Window>, 2>*>& windows) const;

    /// Scaffold `contigs` along the guides of `windows`, those of the site or run `label` of the
    /// top-level sites `members` of `selected`, with the bound pairs `bound_candidates` gives,
    /// stopping at the bounds of the other sites selected.
    Scaffolding scaffold(const Parts& parts, const Selected& selected,
                         const vector<ScaffoldContig>& contigs, const string& label,
                         const vector<size_t>& members,
                         const array<optional<Window>, 2>& windows) const;

    /**
     * Scaffold each site of `unit` again, as often as needed, without the contigs that another
     * of its sites takes more bases of, and return the contigs each site is scaffolded from.
     *
     * This is `AssemblyOptions::partition` for a unit of several sites. Each stretch of a contig
     * serves one site, the one the contig gives the most bases at (`contigs_given_elsewhere`). A
     * contig across two sites, each taking its own stretch, serves both. Each round scaffolds
     * again every site that took a stretch another site also took, and replaces its entry in
     * `done`. The rounds stop when no site has to give a contig up, or after one round per site.
     */
    vector<vector<ScaffoldContig>> rescaffold_apart(const Parts& parts, const Selected& selected,
                                                    const vector<StagedSite*>& sites,
                                                    const Unit& unit,
                                                    const vector<ScaffoldContig>& contigs,
                                                    vector<Scaffolding>& done,
                                                    AssemblyCounts& counts) const;

    /// Propose the alleles `built` scaffolded for `span`, of `unit`, as one site across its run,
    /// made by `build`, and add its proposals to `proposed`, what it did to `counts` and its
    /// report lines to `report`. Return nothing where it is made, and otherwise why it is not,
    /// its strands left uncounted.
    optional<SpanRefusal> file_run(const Parts& parts, Unit& unit, const Span& span,
                                   const ScaffoldResult& built,
                                   vector<SiteProposals>& proposed,
                                   const function<void(SiteProposals&)>& build,
                                   AssemblyCounts& counts, ostream& report,
                                   const RealignRunner& run_tasks) const;

    /// Where the scaffolder moved a bound of `done`, a site or run of `unit` whose first and last
    /// sites have the windows `head_windows` and `tail_windows` and whose sites have `windows`,
    /// make one site across the run grown to the sites the moved bounds are at (`run_of`,
    /// `make_span`, `file_run`), add its proposals to `proposed` and return its span. Where a
    /// bound moved and that cannot be done, count why and scaffold `done` again with its bounds
    /// where they are. Return nothing unless the grown site is made. What it did goes to
    /// `counts`, and its report lines to `report`.
    unique_ptr<Span> grow(const Parts& parts, Unit& unit, const Selected& selected,
                          const vector<ScaffoldContig>& contigs, Scaffolding& done,
                          const array<optional<Window>, 2>& head_windows,
                          const array<optional<Window>, 2>& tail_windows,
                          const vector<const array<optional<Window>, 2>*>& windows,
                          vector<SiteProposals>& proposed,
                          const function<void(SiteProposals&)>& build, AssemblyCounts& counts,
                          ostream& report,
                          const RealignRunner& run_tasks) const;

    /// Return the window of strand `strand` at `site`, or nothing where the strand does not
    /// cross the site.
    optional<Window> window_of(const Parts& parts, const AlleleSplicer& splicer,
                               const StrandWalks& walks, const StagedSite& site,
                               int strand) const;

    /// Return the larger of the two strands' `local_share` at `site`, from the reads on it.
    double share_at(const Parts& parts, const AlleleSplicer& splicer, const StagedSite& site) const;

    /// Return the footprint on the reference of `unit`'s windows, whose sites are on the reference
    /// path of `site`, its first, with the repeat content of the stretch of that path the windows
    /// span. It changes nothing, so the units' footprints can be found at once.
    WindowFootprint footprint(const Parts& parts, const StagedSite& site, const Unit& unit) const;

    /// Write the reads of `unit` to a directory of its own. It changes nothing but `unit`, so the
    /// units can be prepared at once.
    void prepare(const Parts& parts, const vector<StagedSite*>& sites, Unit& unit) const;

    /// Return the coverage that the genome sizes of the assemblies of a call are computed from:
    /// the one the options give, or else the median read depth measured at the staged sites of
    /// `parts`, or 0 where it comes from fewer than `AssemblyOptions::min_depth_sites` sites
    /// (`assembly_coverage`). Report a measured depth where the options say to.
    AssemblyCoverage chosen_coverage(const Parts& parts) const;

    /// Assemble the reads of `assembly`, one of a unit's, in `directory`, on `threads` threads,
    /// and return its contigs. Give the assembler a genome size computed from `coverage`
    /// (`assembly_genome_size`). Where `stop` is set, the assembler ends as soon as it becomes
    /// true.
    ReadAssembler::Contigs assemble(const Assembly& assembly, const string& directory, int threads,
                                    double coverage, const std::atomic<bool>* stop) const;

    /// Build each site strand's allele of `unit` from its assembly, place it, keep it where it
    /// has a large indel, and align the region's reads to the site's kept alleles, with
    /// `run_tasks` running the runs of giraffe. Make the unit's run one site with `build` where
    /// its strands keep an allele, and otherwise each site's proposals one site of its own. Add
    /// those made to `proposed`, what it did to `counts`, and its report lines to `report`.
    /// Units can be finished at once: `build` may be called on several threads at once, and
    /// nothing else shared is changed.
    void finish(const Parts& parts, const vector<StagedSite*>& sites, Unit& unit,
                const Selected& selected, vector<SiteProposals>& proposed,
                const function<void(SiteProposals&)>& build, AssemblyCounts& counts,
                ostream& report,
                const RealignRunner& run_tasks) const;

    /// Place each strand's allele of `built` on its called walk in `both`, from `start` to `end`,
    /// keep those `strands_to_propose` keeps, align the reads scored at `scored` to them in runs of
    /// giraffe that `run_tasks` runs, and return them as proposals for `record_key`. `label` names
    /// the site in `report`; what it did goes to `counts`, and each allele offered for proposal to
    /// `offered`. Where none is returned and `why_none` is given, it is set to why, as
    /// `AssemblyCounts::unused` names it.
    vector<AlleleProposal> propose_strands(const Parts& parts, const string& unit_name,
                                           const string& label,
                                           const vector<const StagedSite*>& scored,
                                           const handle_t& start, const handle_t& end,
                                           const array<optional<Window>, 2>& both,
                                           const array<optional<ScaffoldedAllele>, 2>& built,
                                           AssemblyCounts& counts,
                                           vector<ScaffoldedAllele>& offered, ostream& report,
                                           const RealignRunner& run_tasks,
                                           string* why_none = nullptr) const;

    /// Add to `counts.unused` the mark of `site`, whose assembly is not used, for `reason`.
    void mark_unused(const Parts& parts, const StagedSite& site, const string& reason,
                     AssemblyCounts& counts) const;

    /// Return the records of the reads that can be scored at the sites `scored`, made one site,
    /// against an allele aligned to with flanks from `windows`: every record on the nodes either
    /// strand's walk takes within `realign_flank` bases of the site, of each read with a record
    /// on the nodes of the sites' walks or the strands' walks across them.
    vector<Alignment> region_of(const Parts& parts, const vector<const StagedSite*>& scored,
                                const array<optional<Window>, 2>& windows) const;

    /// Align `region`, the records of the reads of a site's region, to each of its proposals in
    /// `proposals` with flanks from `windows`, in runs of giraffe that `run_tasks` runs, and set
    /// their `realigned`. Remove the proposals where that fails, counting it in `counts` and
    /// writing why to `report`, where the site or run is named `name`.
    void realign(const Parts& parts, const string& name,
                 const array<optional<Window>, 2>& windows,
                 const vector<Alignment>& region, vector<AlleleProposal>& proposals,
                 AssemblyCounts& counts, ostream& report,
                 const RealignRunner& run_tasks) const;

    AssemblyOptions options;
    AssemblyCounts counted;
};

}

#endif
