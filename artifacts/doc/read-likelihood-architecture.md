# Read-likelihood caller: a guide to the source

This page is for someone who maintains `vg call --read-likelihood`. It says where the code is, how
its parts depend on each other, in what order they run, and how to add to them and test them. The
method, and the words of the method used here (site, allele, direct call, linkage model, strand,
phase set, round, level), are described in
[read-likelihood-genotyping.md](read-likelihood-genotyping.md). Read its overview first.

A **module** is a header and the `.cpp` files that implement it. The library's modules are in
`artifacts/`, and are named here by header. The command's own code is in `src/subcommand/`:

| File | What it holds |
|---|---|
| `call_main.cpp` | `main_call`, the options of the pack-based callers, and those of both paths |
| `call_options.hpp` | `CallOptions`, the settings of a run, and in its `.cpp` the table of the read-likelihood options |
| `call_read_likelihood.hpp` | the functions that build the caller and its inputs from `CallOptions`, and run it |

## The shape of a run

`main_call` parses the options, loads the graph and finds its snarls. For a read-likelihood run it
then makes the parts of a `ReadLikelihoodCaller`, a struct that owns them:

- a read source (`SiteReadSource`), which gives the reads of a site;
- a genotyper (`ReadLikelihoodSnarlCaller`), which scores a site's genotypes from those reads, with
  a likelihood calculator (`GraphAlignedAlleleLikelihoodCalculator`);
- the linkage model's collector (`LinkageCollector`), if the linkage model runs;
- the output (`SortedVCFWriter`, in `src/`), which buffers the records;
- the caller itself, `MultiPassCaller`, which is given the others.

`MultiPassCaller::call` runs every pass. It adds records to the output's buffer, and writes the
other files. `main_call` then sorts the records and writes the VCF, with
`SortedVCFWriter::write_variants`.

## The passes, in order

`MultiPassCaller` holds the tables the passes share, and one object for each pass. Each object is
given references to the tables it uses, and none refers back to `MultiPassCaller`.

1. **Direct pass.** `SiteWalker` visits the sites, many at a time. For each top-level site,
   `TreeGenotyper` finds the candidate alleles, genotypes the site from its reads, and does the
   same for the sites nested in it. It keeps each result as a `StagedSite` in the
   `StagedSiteTable`, and files it with the linkage model through `GenotypeLinker::file`.
   With off-panel detection, the edit sites are genotyped here too: those inside or beside a site
   with it, and the rest at the end of the pass.
2. **Linkage pass.** `GenotypeLinker::link` has the linkage model choose the genotypes one level at
   a time, parents before children. After each level it sets the ploidy of the next level's sites
   from their parents' genotypes. It fills the `PhaseTable`.
3. **Read phasing.** `ReadPhaser::phase` swaps strands in the `PhaseTable`, and records in the
   `ReadStrandTable` what each read says at each site.
4. **New alleles**, with `--read-consensus` or `--assemble-alleles`. `ProposalStep::run` has the
   proposers build alleles from the reads, and replaces the sites that gain one. If any did, steps 2
   and 3 run again. The proposers fetch reads for this.
5. **Re-genotyping rounds**, with `--regenotype`. In each, `GenotypeRescorer::rescore` corrects the
   likelihoods from the phase, `GenotypeLinker::resync` hands them to the linkage model, and steps 2
   and 3 run again. `RoundHistory` says when to stop.
6. **Render.** The phase is copied for the render (`PhaseTable::freeze_for_render`), and
   `FlatRecordPlanner::plan` decides which sites are written as flat records. `RecordRenderer` then
   goes through the staged sites once. For each, it has `StagedSiteEmitter` write the records, and
   `AnchorCollector` collect the anchors.
7. **Files and reports.** The anchor file, the mosaic, the output graph with its GAF and FASTA, and
   the table of marks are written, in that order.

A mode is this sequence with parts left out. Without the linkage model there is nothing to do in
steps 2 to 5. With `--no-phased` the `PhaseTable` stays empty, and steps 3 to 5 do nothing.

With fill anchors on, `FillAnchors` works beside the passes. It places its points before the direct
pass, takes the reads that cross them as the read source fetches each window, and makes its anchors
after the render. Between the direct pass and the first linkage pass, `resolve_reads` fetches the
reads at points in fetch windows that the direct pass never fetched whole.

## State the passes share

| State | Filled by | Then changed by | Read by |
|---|---|---|---|
| `StagedSiteTable` | the direct pass | the linkage pass (ploidy, genotype and score of nested sites), re-genotyping (likelihoods), `ProposalStep` (whole sites) | every later pass |
| `LinkageCollector`'s entries | the direct pass | the linkage pass, `resync`, `ProposalStep` | the linkage pass, the render |
| `PhaseTable` | each linkage pass, afresh | read phasing | re-genotyping, the render, the mosaic, the output graph |
| `ReadStrandTable` | read phasing | `build_lambda`, which sums each read's evidence over its sites | re-genotyping, `ProposalStep`, the anchors, the output GAF |
| `EditSnarlDecompositionOverlay` | the snarl decomposition | the direct pass (edit sites), `ProposalStep` (merged sites) | every pass |

A site is found in these tables by its **record key**, a hash of its ID.

## Where each output is written

| Output | Written by | From |
|---|---|---|
| VCF records | `StagedSiteEmitter`, `BlockRecordWriter`; `NoPanelMarks` for the block records of `FILTER=nopanel` | the render, into the buffer of `SortedVCFWriter` |
| VCF header lines | `ReadLikelihoodSnarlCaller::add_header_lines`, `MultiPassCaller::add_header_lines` | before the first pass |
| Anchor file | `AnchorWriter` | `AnchorCollector::write`, after the render |
| Mosaic file | `MosaicWriter`, `ContigRowWriter` | the end of `call` |
| Output graph, GAF, FASTA | `GraphOutput` | the end of `call`, after the mosaic |
| Marks file | `AssemblyMarks::write` | the end of `call` |
| Counts of the limits that fired | `report_limits` | the end of `main_call` |

## How the read backends differ

`open_site_read_source` opens one of four sources, by the read options given.

| Source | Options | How it gets reads |
|---|---|---|
| `InMemorySiteReadSource` | `--gam` or `--gaf-reads` alone | loads every read before calling, indexed by node |
| `IndexedGamSiteReadSource` | `--gam` with `--gam-index` | fetches from the sorted GAM |
| `TabixGafSiteReadSource` | `--gaf-reads` with `--gaf-index` | fetches from the sorted, compressed GAF |
| `GafBaseSiteReadSource` | `--gaf-base` | asks child processes of the `gaf-base` program |

The last three are subclasses of `WindowedSiteReadSource`. It fetches reads by **fetch windows**,
ranges of node IDs (`--read-window`), keeps recent ones in a cache all threads share, and counts
off-panel candidates in each fetch window as it is first used. A subclass supplies only the fetch.
The rest of the caller asks a source what it does (`fetches_by_window`, `examined`,
`finish_fetching`) rather than which class it is.

Two differences reach the results. The in-memory source drops secondary alignments and reads below
`--read-min-mapq` as it loads, so it has none to give allele assembly, which asks for both. And the
two GAF sources take two records with the same read name and start as one.

## Layers

Each module belongs to one of eight layers. A module may include modules of its own layer and of
lower ones, and never of a higher one. This holds for the `.cpp` files as well as the headers. Any
layer may include headers of `src/`.

The last column of the tables below names the unit test file in `artifacts/unittest/`, without its
`.cpp`. A dash means that no unit test names the module; the command-line tests and byte gates below
are then all that cover it. A header whose name ends in `_internal.hpp` is for the `.cpp` files of the
module it is named after.


### 1. Foundations

General tools, and views of the graph and its sites. They know nothing of reads or genotypes.

| Module | What it holds | Unit test |
|---|---|---|
| `output_file.hpp` | opening an output file, and reporting a failed write | — |
| `parallel_sort.hpp` | a sort that uses several threads where the standard library can | — |
| `grow_only_array.hpp` | an array that threads add to and read from without locks | `grow_only_array` |
| `external_program.hpp` | running another program and capturing its output | `external_program` |
| `limit_counts.hpp` | the hard-coded limits whose firing is counted and reported | `limit_counts` |
| `string_aligner.hpp` | global alignment of two strings, and left-aligning its gaps | `string_aligner` |
| `repeat_content.hpp` | how much of a sequence repeats within it | `repeat_content` |
| `read_consensus.hpp` | the consensus of reads over a stretch of sequence that they span | `read_consensus` |
| `plegma_consensus.hpp` | the same through the plegma library, where vg is built with it | `read_consensus` |
| `walk_alignment.hpp` | a read laid along one walk, and its indels against the walk | `off_panel_indels` |
| `walk_alignment_internal.hpp` | the cursor over a read's walk | — |
| `vcf_record.hpp` | helpers that build a VCF record from traversals | `vcf_record` |
| `vcf_genotype_likelihoods.hpp` | the order of genotypes in `GL`, and folding it onto fewer alleles | `vcf_genotype_likelihoods` |
| `reference_path_table.hpp` | the paths records are placed on, with offsets and ploidies | `candidate_finder` |
| `ploidy_regions.hpp` | ploidy by region, from a BED or a built-in preset | `ploidy_regions` |
| `region_marks.hpp` | the table of marked reference stretches | `region_marks` |
| `decomposition_sites.hpp` | walking the sites of a snarl decomposition | `decomposition_sites` |
| `edit_snarl_decomposition_overlay.hpp` | the snarl decomposition with edit sites and merged sites laid over it | `edit_snarl_decomposition_overlay` |
| `materialized_site.hpp` | a site's alleles, as walks with changes to the bases of their steps | `allele_sequences` |
| `site_values.hpp` | what a site's records need to know of the sites nested in it | `allele_sequences` |
| `site_scheduler.hpp` | the order in which sites are called, and on which threads | `site_scheduler` |
| `candidate_finder.hpp` | a site's reference path and candidate alleles | `candidate_finder` |
| `crossing_set.hpp` | the walks of a parent that cross one child chain | `child_crossing_finder` |
| `child_crossing_finder.hpp` | where a walk crosses a site's children | `child_crossing_finder` |
| `symbolic_allele.hpp` | walks with each child chain replaced by a symbol | `symbolic_allele` |
| `descent_policy.hpp` | which child chains of a site are genotyped, and at what ploidy | `descent_policy` |
| `phase_call.hpp` | the phase of one site | `phase_table` |

### 2. Reads

Where reads come from, and what can be counted as they are fetched.

| Module | What it holds | Unit test |
|---|---|---|
| `site_read_source.hpp` | the interface of a read source, and a read as a site sees it | `site_read_source` |
| `in_memory_read_source.hpp` | the source that holds every read | `site_read_source` |
| `windowed_read_source.hpp` | the base of the sources that fetch by window | `site_read_source` |
| `windowed_read_source_internal.hpp` | what it shares with its subclasses only | — |
| `indexed_gam_read_source.hpp` | the source over an indexed GAM | `site_read_source` |
| `tabix_gaf_read_source.hpp` | the source over an indexed GAF | `site_read_source` |
| `gaf_base_read_source.hpp` | the source over a GAF-base database | `site_read_source` |
| `gaf_base_process.hpp` | one `gaf-base` child process | — |
| `gaf_fetch.hpp` | scanning and parsing GAF records, for both GAF sources | — |
| `open_read_source.hpp` | choosing and opening a source from the options | — |
| `off_panel.hpp` | finding changes that recur in the reads and that no walk spells | `off_panel_indels` |
| `off_panel_ledger.hpp` | what became of each such change, for the report | `off_panel_ledger` |
| `coverage_estimate.hpp` | the sample's read coverage, estimated before calling | `coverage_estimate` |

### 3. Models

The statistics. They work on one site, or on tables of numbers, and do not know the passes.

| Module | What it holds | Unit test |
|---|---|---|
| `allele_read_likelihoods.hpp` | one site's matrix of reads by alleles, and the likelihood of a genotype | `allele_likelihood` |
| `allele_likelihood.hpp` | building that matrix from the reads' alignments | `allele_likelihood_scoring` |
| `allele_likelihood_internal.hpp` | the pairing of node visits, shared by its `.cpp` files | — |
| `read_likelihood_caller.hpp` | one site's direct call, its quality fields, and their VCF header lines | `read_likelihood_caller` |
| `anchor_pins.hpp` | anchor pins, and the evidence each read gives at a site's pins | `anchor` |
| `read_phasing.hpp` | ordering heterozygous sites from the reads they share | `read_phasing` |
| `linkage_hmm.hpp` | the hidden Markov model over the panel | `linkage_model` |
| `linkage_hmm_internal.hpp` | helpers shared by the linkage `.cpp` files | — |
| `linkage_entries.hpp` | the packed store of the model's sites | `linkage_model` |
| `linkage_collector.hpp` | running the model over chains of sites, one level at a time | `linkage_model` |
| `panel_lookup.hpp` | which allele of a site each panel haplotype carries | `allele_sequences` |

Two of these headers have more than one `.cpp` file. `allele_likelihood.hpp` is also implemented by:

- `read_pairing.cpp`: pairing a read's node visits with an allele's.
- `walk_changes.cpp`: the substitutions and indels of an allele against the walk a read was aligned
  to.
- `sequence_allele_scoring.cpp`: aligning a read's bases between a site's bounds to each allele.
- `realigned_scoring.cpp`: scoring a read by its alignment to an assembled allele.
- `shift_equivalence.cpp`: the alleles a read cannot tell apart.
- `read_rate_windows.cpp`: how many reads start near a site.

`linkage_hmm.hpp` is also implemented by `linkage_hmm_haploid.cpp`, for ploidy 1.

### 4. Shared tables

The state the passes share, and what is derived from it.

| Module | What it holds | Unit test |
|---|---|---|
| `staged_site.hpp` | a site's result from the direct pass, and the table of them | `staged_site` |
| `phase_table.hpp` | the phase of every phased site | `phase_table` |
| `read_strands.hpp` | which strand each read came from, and how far that is believed | `read_strands` |
| `genotype_linker.hpp` | filing sites with the linkage model and applying its choices | `genotype_linker` |
| `allele_splicer.hpp` | a site's alleles with the alleles chosen for the sites nested in it | `allele_splicer` |
| `block_records.hpp` | aligning strands to the reference and cutting flat records | `flat_records` |

### 5. Genotyping passes

The passes that choose genotypes and phases.

| Module | What it holds | Unit test |
|---|---|---|
| `site_walker.hpp` | the walk over the top-level sites | `site_walker` |
| `edit_site_placer.hpp` | placing off-panel changes among the sites | `edit_site_placer` |
| `tree_genotyper.hpp` | the direct pass over one top-level site and those below it | `tree_genotyper` |
| `read_phaser.hpp` | read phasing over the staged sites | `read_phaser` |
| `regenotype.hpp` | correcting likelihoods from the phase, and the history of the rounds | `regenotype` |

### 6. New alleles

Alleles built from the reads. Two proposers make them, and `proposal_step` enters them.

| Module | What it holds | Unit test |
|---|---|---|
| `allele_proposal.hpp` | a proposed allele, and the consensus run it is for | — |
| `proposal_parts.hpp` | the objects a proposer reads | `proposal_step` |
| `proposal_step.hpp` | choosing each proposer's sites, and entering what they propose | `proposal_step` |
| `site_run.hpp` | what a consensus run spells, and whether it can be one site | `assembly_proposer` |
| `allele_placement.hpp` | writing an allele as changes to a strand's walk | `allele_placement` |
| `read_consensus_step.hpp` | the proposer that takes the consensus of spanning reads | `read_consensus_step` |
| `assembly_proposer.hpp` | the proposer that assembles reads | `assembly_proposer` |
| `assembly_proposer_internal.hpp` | its nested types and constants | — |
| `assembly_selection.hpp` | which sites are assembled | `assembly_proposer` |
| `strand_window.hpp` | the called strands around a site | `assembly_proposer` |
| `unit_pooling.hpp` | which groups of sites are assembled together | `assembly_proposer` |
| `read_assembler.hpp` | the interface of an assembler, and hifiasm behind it | `assembly_proposer` |
| `assembly_job_dispatcher.hpp` | which assembly job starts next, on how many threads | `assembly_job_dispatcher` |
| `assembly_crew.hpp` | the threads that run the jobs | — |
| `assembly_report.hpp` | the counts of what assembly did | `assembly_proposer` |
| `contig_scaffold.hpp` | building a strand's allele from contigs | `contig_scaffold` |
| `unique_kmer_chain.hpp` | chains of k-mers unique in two sequences | — |
| `allele_realign.hpp` | aligning reads to new alleles with giraffe | `allele_realign` |

### 7. Output

Records and files.

| Module | What it holds | Unit test |
|---|---|---|
| `record_renderer.hpp` | the render: each site's records once, and its anchors | — |
| `staged_site_emitter.hpp` | the records of one staged site | — |
| `flat_record_planner.hpp` | which sites are flat records, and in which flattened runs | — |
| `no_panel.hpp` | `FILTER=nopanel` and its block records | `multipass_caller` |
| `assembly_marks.hpp` | `INFO/FB`, and the marks of assembled sites | — |
| `nested_record_check.hpp` | `--check-output`: whether the records spell the strands | `nested_record_check` |
| `site_anchors.hpp` | dividing a site's reads among its anchor slots | `anchor` |
| `anchor_collector.hpp` | the anchors of the whole run | `fill_pins` |
| `anchor_writer.hpp` | ordering, filtering and writing anchors | `anchor` |
| `fill_pins.hpp` | anchors at points spaced along unbranched sequence | `fill_pins` |
| `called_paths.hpp` | the called strands as paths of the graph | `graph_out` |
| `panel_walker.hpp` | following a panel haplotype between two sites | — |
| `contig_row_writer.hpp` | the mosaic rows of one contig | — |
| `mosaic_writer.hpp` | the mosaic file | — |
| `graph_out.hpp` | writing the output graph, GAF and FASTA | `graph_out` |
| `graph_output.hpp` | gathering what `graph_out` needs during the render | — |
| `pass_reports.hpp` | the reports of the passes on standard error | — |

### 8. Driver

| Module | What it holds | Unit test |
|---|---|---|
| `multipass_caller.hpp` | `MultiPassCaller`: the settings, the shared tables and the order of the passes | `multipass_caller` |

### Unit tests of more than one module

These test files are not named in the tables above. All are in `artifacts/unittest/`.

| Test file | What it tests |
|---|---|
| `allele_likelihood_realigned` | scoring a read by its alignment to a new allele |
| `sequence_allele` | an allele given as bases between a site's bounds: its spelling, its scores and the linkage model |
| `off_panel_merge` | merging off-panel changes whose bases touch |
| `gref_routes` | flat records that are parents of records on gRef fragments |
| `called_site_records` | building a called site's record with `SiteEmitter`, in `src/` |
| `multipass_parts` | sorting records, nesting tags, and phasing reads and nested sites |
| `split_delims` | the string helpers of `src/utility.cpp` |

### Dependencies that surprise

- `allele_likelihood.hpp` includes `anchor_pins.hpp` and `read_phasing.hpp`. The calculator is the
  only place that has each read's alignment in hand, so it also keeps the evidence that the anchors
  and read phasing need later.
- `--anchors-out` changes more than the output. It turns on the genotyping of off-reference chains,
  which adds sites to read phasing, so the written phase can change. `--no-off-ref-nesting` prevents
  that. A gRef fragment as a reference path also turns off-reference chains on, and then the option
  has no effect.

## Words the headers use

- **Traversal.** An allele, as a walk from a site's start boundary node to its end boundary node.
- **Record key.** A hash of a site's ID, by which the shared tables find the site.
- **Group.** The sites of one child chain, at one ploidy, under one parent: a linkage chain below
  the top level. (`--group-candidates` groups alleles, which is another matter.)
- **Chosen pair.** A site's genotype as the linkage model chose it, in strand order.
- **Crossing set.** The candidate walks of a parent that cross one child chain.
- **Retained only.** Said of a nested site that no allele of its parent's direct call crosses. It is
  staged, in case a linkage pass gives the parent an allele that does.
- **Moved.** Said of a site whose chosen genotype is not its direct call. Its quality fields are
  computed again.
- **Run.** Four things, which the documents name apart. In `read_consensus_step.hpp` and
  `site_run.hpp`, a consensus run: neighbouring sites tested or merged as one. In
  `flat_record_planner.hpp`, a flattened run: neighbouring sites written as flat records together.
  In `read_phasing.hpp` and `read_strands.hpp`, a phase run: sites whose phases the reads fix
  relative to each other. In `linkage_hmm.hpp`, the repeats of one base in a homopolymer.
- **Window.** In the read sources, a fetch window: a range of node IDs. In the likelihoods, a rate
  window: the stretch of reference whose read starts give a site's expected depth. In
  `linkage_hmm.hpp`, a decoding window: the sites decoded together. In the assembly headers, the
  sequence around a unit's sites.
- **Nested calling.** Genotyping the sites of child chains through their parents. `set_nested` of
  `SortedVCFWriter` is something else: it writes the nesting INFO tags.

## Reading order

1. `multipass_caller.hpp`, the class comment, then `MultiPassCaller::call` in its `.cpp`.
2. `site_read_source.hpp`, `allele_read_likelihoods.hpp`, `allele_likelihood.hpp` and
   `read_likelihood_caller.hpp`: from reads to a direct call.
3. `site_walker.hpp`, `descent_policy.hpp`, `tree_genotyper.hpp` and `staged_site.hpp`: the direct
   pass and what it keeps.
4. `linkage_hmm.hpp`, `linkage_collector.hpp`, `genotype_linker.hpp` and `phase_table.hpp`.
5. `read_phasing.hpp`, `read_strands.hpp`, `read_phaser.hpp` and `regenotype.hpp`.
6. `record_renderer.hpp`, `staged_site_emitter.hpp`, `flat_record_planner.hpp` and
   `block_records.hpp`.
7. `proposal_step.hpp` and the two proposers, and the writers of the other files, as needed.

## How to add an option

1. Add a row to `read_likelihood_options()` in `src/subcommand/call_options.cpp`, in the section of
   its subject. The row holds the name, the help, the field the value goes to, any range check, the
   subsystem the option needs, and the value each preset gives it. The parsing, the printed default
   and the error messages follow from the row.
2. Give the value a field. If a struct in `CallOptions` already holds the settings of the module
   (`likelihood`, `linkage`, `read_consensus`, `assembly` and others), add it there, with its default.
   Otherwise add it to `CallOptions`.
3. A setting of `MultiPassCaller` itself also needs a field in `MultiPassCaller::Settings`, and a
   line in `configure_multipass_caller` that copies it.
4. Add the option to the table under
   [Options](read-likelihood-genotyping.md#options), and a case to a `.t` file.

## How to add an output field or column

For a VCF field:

1. Add its header line in the `add_header_lines` of the class that will write it, listed under
   [Where each output is written](#where-each-output-is-written). `StagedSiteEmitter` and
   `NoPanelMarks` have one too.
2. Fill it. A field from a site's reads is filled in `ReadLikelihoodSnarlCaller::write_vcf_fields`,
   from `ReadLikelihoodCallInfo`. If it depends on the genotype, also rewrite it in
   `rewrite_quality_for_chosen_genotype`, which runs where the linkage model moved the site. A flag
   for a kind of record is set by `StagedSiteEmitter`.
3. A flat record starts as a copy of its owner's site record. If the field depends on the record's
   alleles, set it again in `block_records.cpp`.

For a column of another file, change its writer: `anchor_writer.cpp`, `contig_row_writer.cpp` (the
mosaic) or `region_marks.cpp`. Then change the file's header lines, and raise `#anchors-version` or
`#mosaic-version`. The version is raised whenever the columns or their meaning change.

In both cases, add the field to its table in
[read-likelihood-genotyping.md](read-likelihood-genotyping.md), and a case to a `.t` file.

## How to add a module

1. Put `name.hpp` and `name.cpp` in `artifacts/`, with a file comment that says what the module
   does. The Makefile finds them. The name must not be that of a file in `src/`.
2. Decide its layer, and include only that layer and lower ones. Use `src/` headers as
   `"../src/name.hpp"`.
3. Put its unit tests in `artifacts/unittest/name.cpp`, tagged `[name]`. The file name must not be
   that of a file in `src/unittest/`, since the test programs of both go to one folder.
4. Add a row to the table of its layer above.
5. If a pass uses it, give it references to the tables it reads, rather than to `MultiPassCaller`.

## How to test a change

- **Lint:** `make lint`. It checks comments as well as code.
- **Build:** `make -j8` builds `bin/vg`, with the unit tests in it.
- **Unit tests:** `bin/vg test "[tag]"` runs the cases of one tag. In most cases the tag is the name
  of the test file; `grep TEST_CASE` in the file shows it where it is not. `bin/vg test` runs them
  all. To build and run the tests of one file alone, `make bin/unittest/read_phasing` and then
  `bin/unittest/read_phasing`.
- **Command-line tests:** from `test/`, `prove -v t/18_vg_call.t` and
  `prove -v ../artifacts/test/vg_call_read_likelihood.t`. The first runs under `make test`. The
  second does not, so run it by hand; most of the read-likelihood cases are in it. Its cases compare
  messages on standard error as well as files, so a change to a message can fail one.
- **Byte gate:** build the program before and after the change, call the same reads with both, and
  compare the VCF and every other output byte for byte. A fixed region of one chromosome is enough:
  a graph and reads cut down to it. The fixture used so far is the maintainer's own and is not in
  the repository, so make one from your own data. Cover short and long reads, `--no-phased`, and
  `--read-consensus`. A change meant to alter no call must alter no byte. Unit tests alone do not
  show that. A change to a VCF header description alters only `##` lines, so compare the records.
- **Threads:** the output must not depend on the number of threads. Some `.t` cases compare one
  thread with four. Results gathered by several threads are put in a fixed order before they are
  written or summed.
