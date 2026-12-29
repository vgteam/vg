# Read-likelihood genotyping (`vg call --read-likelihood`)

`vg call --read-likelihood` genotypes one sample from its reads aligned to a pangenome graph.
`vg call` takes this path whenever it is given reads (`--gam`, `--gaf-reads` or `--gaf-base`). Given
a pack (`-k`) and no reads, it takes the pack-based path instead, which this page does not describe.

This page describes the method as a whole. The [overview](#overview) can be read alone. The sections
after it define the vocabulary, give each step in turn, and define the output. Three other pages
give the statistics of one step each: [direct genotyping](read-likelihood-direct-genotyping.md), the
[linkage model](read-likelihood-linkage-model.md) and [read
phasing](read-likelihood-read-phasing.md). The [guide to the
source](read-likelihood-architecture.md) says where the code of each step is.

`vg call --help` gives the default of every option, and lists what each preset sets.

## Overview

A pangenome graph holds the sequences of many people as walks through shared nodes. Where the walks
part and meet again is a **site**, and each distinct walk through it is an **allele**. The people's
haplotypes stored in the graph are the **panel**. The caller decides which alleles the sample
carries at each site, and which alleles lie together on each of its two chromosome copies.

### What it needs

- A graph in
  [GBZ](https://github.com/vgteam/vg/wiki/Extra-details-on-vg-file-formats#gbz-gbwtgraph--gbz)
  format, which holds the panel, or another graph with the panel in a separate file (`--gbwt`).
- Reads aligned to that graph by `vg giraffe`. For a genome's reads, give them as GAF sorted with
  `vg gamsort -G`, compressed with `bgzip` and indexed with `tabix -p gaf`. Each site's reads are
  then fetched as it needs them. A small set of reads can be given unindexed, as GAF or GAM.
- A preset for the read type: `ont`, `hifi` or `illumina`.

```
vg call graph.gbz --gaf-reads reads.gaf.gz --gaf-index reads.gaf.gz.tbi --preset ont > calls.vcf
```

### What it does

1. **Direct genotyping.** At each site, vg takes the alleles that panel haplotypes carry as
   candidates, and compares each read of the site with each of them. This gives every possible
   genotype a **site likelihood**: how well it explains the reads. The genotype with the highest is
   the site's **direct call**.
2. **Off-panel detection.** A small change that recurs in the reads, and that no walk of the graph
   spells, becomes a site of its own, and is genotyped the same way.
3. **Linkage model.** A person's chromosome resembles a patchwork of panel haplotypes, so an allele
   at one site is evidence about the alleles beside it. The linkage model chooses the genotypes of
   neighbouring sites together, from their site likelihoods and the panel. It also gives each
   genotype its first **phase**: which allele is on which chromosome copy.
4. **Read phasing.** Reads that cover several sites show which alleles lie on one molecule. Where
   they do, they decide the phase.
5. **Re-genotyping.** Once the phase is known, reads tell which copy they came from. This corrects
   the site likelihoods, and steps 3 and 4 run again.
6. **Output.** vg writes each site's last genotype, its **settled genotype**.

Sites can lie inside alleles of other sites. These **nested** sites are genotyped too, and what they
add is written in the records of the site around them.

Two optional steps build alleles that the panel lacks from the reads: `--read-consensus`, for short
runs of sites, which `--preset ont` turns on, and `--assemble-alleles`, for large insertions and
deletions.

### What it writes

- The calls, in VCF on standard output (see [Records](#records) and [VCF fields](#vcf-fields)).
- With `--mosaic-out`, the panel haplotype each of the sample's two copies follows, contig by contig
  (see [Mosaic](#mosaic---mosaic-out)).
- With `--graph-out`, `--gaf-out` and `--fasta-out`, the sample's two sequences as paths of a graph,
  the reads against that graph, and the sequences themselves (see [Output
  graph](#output-graph-gaf-and-fasta)).
- With `--anchors-out`, the reads at places where each read's chromosome copy is known, for an
  assembler (see [Assembly anchors](#assembly-anchors---anchors-out)).

### What each step needs

The linkage model needs a panel of at least two haplotypes. Phasing, nested calling and flat records
need the linkage model. Without it, each top-level site has one unphased record with its direct
call. Read phasing, re-genotyping, nested calling and off-panel detection can each be turned off
with a `--no-` option.

## Vocabulary

### Graph

- **Node, walk.** A node holds a DNA sequence, and can be visited forward or as its reverse
  complement. A walk is a sequence of node visits along the graph's edges.
- **Site.** vg finds sites as [snarls](https://github.com/vgteam/vg/wiki/Snarls-and-chains#snarls).
  A snarl is a part of the graph cut off from the rest by two **boundary nodes**, its start and its
  end. Its other nodes, including those of snarls nested in it, are its **interior**.
- **Chain.** A series of snarls joined end to end. A snarl can contain chains of smaller snarls, its
  **child chains**. Their sites are **nested** in it, and it is their **parent**. A site with no
  parent is a **top-level** site.
- **Allele.** A walk through a site from its start boundary node to its end boundary node. The code
  calls it a *traversal*.
- **Reference.** The **reference paths** are the paths of the graph on which positions are reported:
  those its metadata marks as reference or generic paths, or those chosen with `--ref-path`,
  `--path-prefix` or `--ref-sample`. A site's **reference allele** is the walk a reference path
  takes through it. It is allele 0 in the VCF.
- **gRef cover.** Paths that `vg paths --compute-gref` adds to a graph. A **gRef copy** repeats a
  reference path under a name starting with `gref_`. A **gRef fragment**, named
  `gref_<reference>_<N>_alt`, runs through sequence the reference does not cover. Chosen as
  reference paths, the fragments give such sequence a place in the VCF. The panel leaves out the
  fragments, and leaves out each copy whose original is in the GBWT.

### Sample and reads

- **Panel.** The haplotypes in the GBZ file's
  [GBWT](https://github.com/vgteam/vg/wiki/Extra-details-on-vg-file-formats#gbwt-gbwt) index, or in
  the file given with `--gbwt`. A panel haplotype can be stored as several paths that each cover
  part of a chromosome, so it need not pass through every site.
- **Ploidy.** A site's ploidy, $P$, is the number of the sample's haplotypes that pass through it: 1
  or 2 where it is genotyped (see [Ploidy](#ploidy)).
- **Genotype.** The $P$ alleles that the sample's haplotypes carry at a site, in no order, such as
  $\lbrace 0, 1 \rbrace$.
- **Strand.** One of the sample's haplotypes, not a strand of DNA. At ploidy 2 the strands are
  numbered 0 and 1. A genotype's **phase** says which strand carries which allele.
- **Phase set.** A set of sites whose phases are given relative to one another (see
  [Phasing](#phasing)).
- **Flat record.** A VCF record that gives how the strands differ from the reference at one place,
  rather than the alleles of a whole site (see [Flat records](#flat-records)).
- **Read placement.** The walk a read's alignment takes, with the matches, mismatches, insertions
  and deletions inside each node and its mapping quality (MAPQ).
- **Reads of a site.** The reads that visit an interior node of the site, or both of its boundary
  nodes. A read on both boundary nodes and nothing between supports an allele that skips the
  interior. A read on one boundary node alone fits every allele equally, and is not used.

### How snarls are found

`vg call` finds the snarls itself, unless they are given in a file from `vg snarls` (`--snarls`) or
in a distance index of the same graph from `vg index -j` (`--dist-name`). A distance index takes
less memory.

For the two to give the same sites, `vg index` must be told which nodes end the reference paths,
since `vg call` weights those nodes to make them bound sites. `vg index -P` with the reference
sample's name does so, if the reference paths have reference or generic sense in the graph;
otherwise name the nodes with `-w`. Do not name the ends of gRef fragments, which `vg call` does not
weight. `vg call` refuses an index whose nodes are not those of the graph, and warns where a
reference path ends inside a site. Two differences can remain. A distance index leaves out a snarl
that holds no node, and it may bound a looping chain at another node.

## Passes and rounds

vg goes over the sites in **passes**. It reads most of the reads once, in the first pass, and keeps
what the later steps need.

```
direct pass                       every site: its likelihoods and direct call, from its reads
round 1
    linkage pass                  choose genotypes and a first phase, parents before children
    read phasing                  decide the phase again from the reads
    new alleles                   with --assemble-alleles or --read-consensus: add alleles, then
                                  a linkage pass and read phasing again
round 2, 3, ...                   with --regenotype
    likelihood correction         correct the likelihoods from the phase
    linkage pass
    read phasing
render                            build each site's records from its settled genotype
write                             the VCF and the other files
```

The order follows from what each step needs. The linkage model chooses a genotype from the
likelihoods of the neighbouring sites, so direct genotyping runs on every site first. A nested
site's ploidy depends on its parent's genotype, so a linkage pass reaches a site after its parent.
It goes by **level**: top-level sites are level 0, the sites of their child chains are level 1, and
so on.

### The direct pass

At each top-level site, vg fetches the site's reads and computes its likelihoods and direct call. It
then does the same for the nested sites. A nested site gets a **provisional ploidy**: the number of
alleles of its parent's direct call that cross it. Where a nested site has more than one candidate
allele, vg genotypes it at both ploidy 1 and ploidy 2, since a linkage pass may give it either. With
the linkage model on, vg also genotypes nested sites that no allele of the parent's direct call
crosses, since a linkage pass may choose another genotype for the parent.

Each site is then **staged**: its alleles, likelihoods and direct call are kept, and its records are
built from them in the render.

### The linkage pass

At each level, the linkage model chooses a genotype for every site, and phases each chain of sites
from the panel. Each site of the next level then takes its ploidy from its parent's chosen genotype,
with the likelihoods and direct call computed at that ploidy. A site that no allele of the chosen
genotype crosses is dropped, with everything nested in it. Each pass decides every ploidy again, so
a site dropped by one pass can return in the next.

Where a parent has no chosen genotype that can be read, or a nested site was not genotyped at its
new ploidy, the site keeps the ploidy it has.

### Rounds

The chosen genotypes of one round give a phase, and the phase corrects the likelihoods for the next.
The correction always starts from the likelihoods of the direct pass, not from those of the round
before. `--regeno-passes` caps the number of rounds. They stop earlier if a correction changes no
site's direct call, if a linkage pass changes no chosen genotype, or if the chosen genotypes return
to those of an earlier round. With `--regeno-passes 1` the correction is computed and reported, but
not applied.

A site's **settled genotype** is the one chosen in the last round. The likelihoods reported in `GL`
are those it was chosen from.

## Candidate alleles

- **From the panel.** When the graph is a GBZ with at least two panel haplotypes, or with `--gbz` or
  `--gbwt`, the candidates are the distinct walks that panel haplotypes take through the site
  (**haplotype enumeration**).
- **From read support.** Otherwise, or with `--enumerate-support`, the candidates are the walks with
  the most read support (**support enumeration**), found by a k-shortest-paths search over the
  coverage in a file from [`vg pack`](https://github.com/vgteam/vg/wiki/vg-manpage#pack), given with
  `--pack`. The linkage model does not run on these.
- **The reference allele** is always a candidate.

So under haplotype enumeration an allele that no panel haplotype carries cannot be called, unless it
is the reference allele or one of the three steps below makes it a candidate:

| Step | Finds | On by default |
|---|---|---|
| [Off-panel detection](#off-panel-detection) | SNVs and short indels | yes |
| [Read consensus](#read-consensus---read-consensus) | the sequence of a short stretch of sites | with `--preset ont` |
| [Allele assembly](#allele-assembly---assemble-alleles) | large insertions and deletions | no |

`--max-snarl-edges` limits the size of a site, counted in edges with those of its nested sites. vg
skips a larger site and genotypes the sites of its child chains as top-level sites. A skipped site
has no record. Under haplotype enumeration there is no limit by default. Support enumeration has
one, since its search is slow on large sites.

### Off-panel detection

Reads can agree on a change that no walk of the graph spells: a base that differs from the node it
is aligned to, or an insertion or deletion inside a node or across a few. Off-panel detection finds
the SNVs and the indels of 1 to 49 bases among these. It is on by default, and `--no-off-panel`
turns it off.

1. **Counting.** As reads are fetched, vg counts, for each change, the fragments that carry it and
   those that cover the place without it. The two mates of a read pair are one fragment. An indel is
   placed as far left along the walk as it stays the same change, so that an indel aligned at
   different places in a repeat is counted as one. Reads of low mapping quality and bases of low
   quality are left out.
2. **The bar.** `--off-panel-bar` sets how many fragments, and what fraction of them, must carry a
   change for it to become a candidate. `--off-panel-indels` sets the same for indels, and can
   refuse indels in long homopolymers, which are repeats of one base. At low coverage, a
   heterozygous change cannot reach a fixed number of fragments, so vg lowers the number to the
   required fraction of the sample's coverage, though never below a small floor. The coverage is
   estimated from the reads before calling starts, unless `--base-coverage` gives it.
3. **Merging.** Candidates on one node whose changed bases touch are merged into one, whose alleles
   are what the reads spell there. Elsewhere, one candidate is kept per base: the one most fragments
   carry.
4. **Edit sites.** Each candidate becomes an **edit site**, whose alleles are the walk as the graph
   has it and the walk with the change. It is nested in the smallest site that holds its nodes, or
   is a top-level site where no site holds them.

An edit site is genotyped, phased and written like any other site, with one difference: it is kept
only if its direct call has the changed allele, with at least the `GQ` and at most the depth ratio
(`DR`) that `--off-panel-bar` gives. A high depth ratio is a sign that reads of several copies of a
repeat are piled on one walk, where the differences between the copies look like variants. No panel
haplotype carries the changed allele, so the linkage model treats it as it treats any allele absent
from the panel.

A read source with an index fetches the reads of the sites and what lies around them. After the
direct pass, vg fetches the rest of the called reference paths too, so that changes far from any
site are found.

The records of a site whose called genotype has a changed allele carry `INFO/OP`, and their ID
starts with `op`.

### Read consensus (`--read-consensus`)

A longer sequence that no walk spells, for instance in a tandem repeat, is not one small change.
`--read-consensus` builds the consensus of the reads that span a site, and offers it as an allele.
It needs `--phased`. It runs once, in round 1 after read phasing. `--preset ont` turns it on where
the genotypes are phased, and `--no-read-consensus` turns it off.

Three terms are used here. A read **spans** a site when it covers it from bound to bound. A strand's
**called sequence** is its allele at the site, with the alleles chosen for the sites nested in it
spliced in. **One read's say** is the most by which the genotyper lets one read favour an allele,
which follows from [`--mismap-min`](read-likelihood-direct-genotyping.md#mismapping-probability). No
read counts for more than its say below, so one or two reads cannot carry an allele.

At each site and each strand:

1. The strand's reads are the spanning reads that read phasing puts on it. Where fewer than half of
   the spanning reads have a strand, as in a long homozygous stretch, all are taken together.
2. The consensus of those reads is built (`--consensus-method`), starting from the called sequence.
   With `vote`, the reads are aligned to the called sequence and vote on each base. With `plegma`,
   in a vg built with the [plegma](https://github.com/kokyriakidis/plegma) library, it is that of a
   partial order alignment. A change that only alters the length of a long homopolymer is undone,
   since sequencers often misread those (`--consensus-hp-min-run`).
3. The consensus becomes an allele if, together, the reads score at least `--consensus-min-gain`
   better against it than against the called sequence, and no allele of the site spells it already.

The consensus allele is the strand's walk with changes to the bases of its steps. The site is then
made again, as a [merged site](#merged-sites), and genotyped from its reads. The direct pass keeps,
for each site, how much its spanning reads lose against its alleles, so vg fetches reads again only
where that loss is large enough to reach the threshold.

#### Consensus runs

In a repeat, a mapper can place one difference in any of several neighbouring sites, and not in the
same one for every read. No single site then holds it in enough reads. So vg also tests **consensus
runs**, series of neighbouring sites of one chain, each as if it were one site, and tests them
first.

A consensus run starts and ends at a site whose reads show enough disagreement with its alleles, or
have a gap next to the neighbour that is large enough. Such a site is a **seed**. Two seeds belong
to one consensus run if the sequence between them is short, one phase set covers both, and the whole
of it is no longer than the scorer aligns. Seeds are first chosen at `--consensus-run-min-gain`. If
`--consensus-min-gain` is lower, sites outside those consensus runs are then considered at the lower
threshold, so that lowering it does not stretch the first ones. A site in no accepted consensus run
is tested alone.

#### Merged sites

An accepted consensus run becomes one **merged site** in place of its members, and so does a single
site that gains an allele. Its bounds are the start of the first member and the end of the last, and
no sites are nested in it. Its alleles are the reference across the consensus run, what each strand
is called as across it, and the new alleles. It takes the first member's place in the linkage model.
A linkage pass and read phasing then run again.

A consensus run cannot be merged where its members lie differently on the reference, or where an
off-panel change is called between two of them, since no strand's called sequence has that change.

Very long sequences and very large numbers of alignments are not attempted. vg reports on standard
error how many sites and consensus runs were tested, merged and left out for such a limit. Records
whose called genotype has a consensus allele carry `INFO/CR`.

### Allele assembly (`--assemble-alleles`)

Read consensus needs reads that span a site. Where a large insertion or deletion makes that
impossible, `--assemble-alleles` assembles the reads around a top-level site with `hifiasm`, and
builds each strand's allele from the contigs. It needs `--phased`, `--read-phasing` and
`--preset ont`, and `hifiasm` on the `PATH`. It runs just before read consensus.

1. **Selection.** A site is selected where read consensus cannot take it, and enough of one strand's
   reads have a large indel, or an unaligned end, within a short stretch of the strand's walk.
2. **Assembly.** Selected sites that lie close together are assembled as one **unit**, and so are
   those whose reads also align to each other, as in a repeat with several copies. The unit's reads
   are those on its sites and beside them. They include reads below `--read-min-mapq`, although no
   site scores these.
3. **New alleles.** Each contig is given to the strand it matches better, and each strand's allele
   is read along its contigs. Where no contig reaches, the bases the strand was called as fill in;
   these stretches are the allele's **fill**. The new alleles of a site are kept only if one of them
   changes its strand by a large indel.
4. **Scoring.** The site's reads are aligned to the kept alleles with giraffe, so that each can be
   scored against them. The site, or the series of sites the allele crosses, becomes a [merged
   site](#merged-sites) and is genotyped.

A site that keeps no allele is given to read consensus as if it had not been selected. The class
comment of `AssemblyProposer` and the comment of `scaffold_alleles` in `contig_scaffold.hpp` give
the algorithm in full, and `unit_pooling.hpp` says which sites are assembled together.

Records whose called genotype has an assembled allele carry `INFO/AS`, and `INFO/FB` says how much
of each allele is fill. vg also reports on standard error what each step did, the contigs that no
allele used, and, for each heterozygous site with assembled alleles, how many reads link it to its
neighbours on either side.

If hifiasm or giraffe fails, the sites it was run for keep the calls they had. vg writes its output,
reports where the failed program's files are, and exits with an error. `--assemble-keep DIR` keeps
the files of every unit: its reads, its contigs, and the alleles built from them.

## Settling genotypes

### The direct call

Direct genotyping computes the site likelihood $\mathcal{L}(G)$ of every genotype $G$ that can be
made from the site's candidate alleles, as
[read-likelihood-direct-genotyping.md](read-likelihood-direct-genotyping.md) describes. The genotype
with the highest is the direct call. A tie goes to the homozygous reference genotype if it is one of
the tied genotypes, and otherwise to the first in the order in which VCF lists `GL` entries, taken
over the candidate alleles in the order they were found.

It also keeps two values for each read $r$ of the site, which phasing, re-genotyping and the anchor
file use. The read's **mismapping probability** $e_r$ is the probability that the mapper put it in
the wrong place, computed from its MAPQ. Its **relative likelihood** $p_{ra}$ under candidate allele
$a$ is 1 for the allele that fits the read best, and smaller for alleles that fit it worse.

### The linkage model's choice

The linkage model treats each strand as a mosaic of panel haplotypes, a Li–Stephens copying model as
in PanGenie (Ebler et al., Nature Genetics 2022).
[read-likelihood-linkage-model.md](read-likelihood-linkage-model.md) describes it.

It runs along **linkage chains**, sequences of sites in order of position. A top-level linkage chain
holds the top-level sites of one contig, split wherever the ploidy changes. Below the top level, a
linkage chain holds the sites of one child chain that have the same ploidy and, at ploidy 1, lie on
the same strand of the parent. From the site likelihoods and the alleles the panel haplotypes carry,
the model computes each genotype's **posterior probability** at each site, and chooses the genotype
with the highest.

Every site's settled genotype is its direct call where the linkage model does not run: under support
enumeration, with `--linkage-weight 0`, or with fewer than two panel haplotypes.

### Sites with no reads

A site with no reads has no genotype, and the linkage model leaves it out. It gets a record only
with `--genotype-snarls`, with a missing `GT` and `FILTER` `noreads`. The sites nested in it have no
reads either, and are not genotyped.

## Ploidy

A top-level site takes its ploidy from the first of these that gives one for its position:

1. A ploidy BED of `CHROM START END PLOIDY` lines, given with `--ploidy-bed` or built in and named
   with `--ploidy-preset`. Intervals are 0-based and half-open, and must not overlap. `CHROM` is
   spelled as in the output VCF.
2. `--ploidy-regex`, a comma-separated list of `REGEX:PLOIDY` rules. The first whose expression
   matches the reference path's name applies.
3. `--ploidy`.

A ploidy is 1 or 2. An interval of a ploidy BED can also have ploidy 0, for a region the sample has
no copy of; sites there get no record. A site at ploidy 1 has a single allele as its `GT`.

The presets are named by reference assembly and sex chromosomes, such as `chm13v2.XY`, and are in
`artifacts/ploidy_regions.cpp`. An `XY` preset makes chrX haploid outside its pseudoautosomal
regions, and chrY haploid. An `XX` preset gives chrY ploidy 0. Both make the mitochondrion haploid.
For another assembly or karyotype, copy the nearest one into a BED file and edit it.

A nested site takes its ploidy from its parent's genotype instead, as described next.

## Nested sites

**Nested calling** genotypes the sites of each site's child chains, and writes their variation in
the records of the top-level site (see [Flat records](#flat-records)). It is on by default. With
`--no-nested`, each top-level site is genotyped against its full walks, and variation inside nested
sites is reported in its alleles.

vg may be unable to genotype a top-level site: it can have no reference walk or no candidate allele,
or be skipped by `--max-snarl-edges` or by the allele length limits (`--min-length`,
`--max-length`). The sites of its child chains are then genotyped as top-level sites, with or
without nested calling.

`--all-snarls` turns nested calling off, and genotypes each snarl by itself, whether or not it is
nested in another. Variation inside a nested snarl can then be in the records of both. An explicit
`--nested` with it is an error.

### Which child chains are genotyped

A strand has a copy of a nested site when the strand's allele at the parent crosses the site. So a
nested site's ploidy is the number of the parent's strands whose allele crosses it. An allele that
crosses it twice counts once. Two sites of one child chain can have different ploidies.

- **0**: the site gets no record, and nor do the sites nested in it.
- **1**: the site is genotyped at ploidy 1. In phased output its `GT` is `a|.` or `.|a`, and the
  place of the allele says which strand has the site.
- **2**: the site is genotyped at ploidy 2.

A child chain that its parent's reference allele does not cross is an **off-reference chain**. Its
sites have no position on the parent's reference path. vg skips off-reference chains, except in
these cases:

- With `--anchors-out`, their sites are genotyped and get anchors, but no records. They also take
  part in read phasing, so they can change the phase, and through it the genotypes, of other sites.
  `--no-off-ref-nesting` keeps them out, unless the next case holds.
- When the reference paths include a [gRef fragment](#graph) that the chain lies on. The variation
  is then written in records on the fragment. A fragment among the reference paths always turns the
  genotyping of off-reference chains on, whatever `--no-off-ref-nesting` says.
- With `--off-ref-nesting`, which turns their genotyping on by itself.

### Choosing among alleles that differ inside child chains

Several candidate alleles can take one route through a site and differ only inside a child chain.
The reads of that route are then split among them, and a genotype made of other routes can seem to
fit better. `--group-candidates`, on by default, groups the alleles whose **symbolic alleles** are
equal. A symbolic allele is a walk with each child chain it crosses replaced by a symbol for that
chain. The groups choose the site's genotype first, and then the alleles within the chosen groups,
by the [grouped likelihood](read-likelihood-direct-genotyping.md#groups-of-alleles)
$\tilde{\mathcal{L}}(G)$. It takes the place of $\mathcal{L}(G)$ everywhere on this page. Grouping
does not depend on nested calling.

## Phasing

At ploidy 2, a site's phase is an order of the two alleles of its chosen genotype. The first is on
strand 0 and is written left of the `|` in `GT`. The second is on strand 1. A site is **phaseable**
when the two alleles differ. They may differ only inside a child chain, and then the site can look
homozygous in the VCF.

Sites at ploidy 1 inside a diploid site form **nested haploid chains**. All the sites of such a
chain lie on one strand, that of the parent's allele that crosses them.

Phases are decided in two steps:

1. **From the panel.** The linkage model finds the panel haplotypes that the two strands most
   probably copy along each linkage chain, given the chosen genotypes, and orders each site's
   alleles to match (see [Phasing from the
   panel](read-likelihood-linkage-model.md#phasing-from-the-panel)).
2. **From the reads,** with `--read-phasing`, which every preset turns on. A read that covers two
   phaseable sites shows which of their alleles lie together (see
   [read-likelihood-read-phasing.md](read-likelihood-read-phasing.md)). Read phasing changes phases
   and no genotypes.

A record's `PS` names its **phase set**: the sites phased relative to one another. A phase set is
the position of the first site of a top-level linkage chain, and nested sites take their parent's.
So a phase set covers a contig, or the part of one between two changes of ploidy. It does not mark
where the phase is reliable. At some sites the panel does not order the two alleles, since both
strands' haplotypes carry the same one or neither carries either. These are still written with `|`,
and read phasing can order them. No field marks them.

`--phased` makes the run fail where phasing cannot run. `--no-phased` turns it off, with nested
calling, read phasing, re-genotyping and everything else that starts from the phase. Asking for one
of these by name together with `--no-phased` is an error.

### Re-genotyping from the phase

With `--regenotype`, which every preset turns on, a read's evidence at its other sites says which
strand it came from. That changes how likely each genotype makes the read, so the site likelihoods
are corrected at the start of each round after the first. It needs `--read-phasing`: asking for it
by name without that is an error, and a preset's is turned off by `--no-read-phasing`. Off-reference
chains keep the likelihoods of the direct pass. The correction is described under [Re-genotyping
from the phase](read-likelihood-read-phasing.md#re-genotyping-from-the-phase).

## Records

With nested calling, vg writes [flat records](#flat-records), which give each strand's differences
from the reference over a stretch of sites. Without it, each site has one **site record**, whose
alleles are whole walks through the site.

A called allele whose symbolic allele equals the reference allele's is written as the reference
allele, since it differs only inside child chains, whose differences the flat records give. A site
whose called alleles are all written as the reference allele has no record, unless
`--genotype-snarls` is given. That option asks for one site record per snarl, and turns nested
calling off.

### Flat records

1. **Flattened runs.** vg takes neighbouring top-level sites of one chain together, as a **flattened
   run**, where they lie close together, are in one phase set with one ploidy, are phased where
   heterozygous, and follow each other on the reference path. An off-panel site between two of them
   is part of it.
2. **Strand sequences.** Each strand's sequence over the flattened run is spelled from the alleles
   it carries: at each site, at every site nested in it, and in the nodes between.
3. **Alignment.** Each strand's sequence is aligned end to end to the reference's, with the scores
   minimap2 uses for two assemblies of one species. Each gap is then moved as far left as it goes.
4. **Cutting.** Each maximal stretch of the alignment without a match is one difference. A gap's
   record starts with the reference base before it. Differences of the two strands at the same
   reference bases are one record. A strand with no difference there has `0` in the `GT`, or `*` if
   another of its records covers one of those bases.

The `GT` lists the strands in the order of the phase, and the record's `PS` is that of the flattened
run's first site.

Each record has an **owner**: the innermost genotyped site that holds the difference, or the
flattened run's first site where none does. The likelihoods belong to a whole site, so a flat record
takes its quality fields (`QUAL`, `FILTER`, `DP`, `DR`, `BL`, `GQ`, `GQI`, `GQN`, `GP`) from its
owner, and its `AD` and `GL` through the owner's alleles that the strands carry. Its ID is the
owner's ID, `_`, and its index among the owner's records. Several flat records can therefore repeat
one site's evidence.

A site whose strands cannot be spelled or aligned is written as a site record, and so are the sites
nested in it. vg reports on standard error, in lines that start with `[vg call] flatten:`, how many
sites were flattened, and why others were not. The comments of `flat_record_planner.hpp` and
`block_records.hpp` give the rules in full.

### Records on gRef fragments

When gRef fragments are among the reference paths, an inserted sequence that follows a fragment can
be described on the fragment. The record on the main contig is then a **parent**. Its ALT holds the
fragment's own bases where the strand follows the fragment, and `INFO/RT` says which bases of which
fragment these are. The strand's differences from the fragment are written as records with the
fragment as their contig, where a strand that does not follow the fragment has `.`.

`artifacts/scripts/expand_routes.py` puts the differences back into the parents and leaves out the
records on fragments, for tools that read only the main contigs.

### Checking the records

With `--check-output`, a debug option, vg checks that the records written on each contig, applied to
the reference, spell each strand, and reports any that do not.

## VCF fields

This section defines every INFO, FORMAT and FILTER field that `vg call --read-likelihood` writes.

### Genotype and read evidence

| Field | Meaning |
|---|---|
| `GT` | the settled genotype, with `\|` where it is phased |
| `FORMAT/PS` | the [phase set](#phasing) |
| `GL` | $\log_{10} \mathcal{L}(G)$ for every genotype of the record's alleles, in the order VCF specifies. With re-genotyping, from the corrected likelihoods. Left out where an allele of the record was not scored |
| `DP` | the number of reads of the site |
| `AD` | for each allele of the record, the number of reads that fit it best, rounded; a read tied between alleles counts a fraction to each. Only the record's alleles have an entry, so `AD` need not sum to `DP` |
| `DR` | the depth ratio: the site's reads over the number the written genotype predicts (see [Depth term inputs](read-likelihood-direct-genotyping.md#depth-term-inputs)). Near 1 where they agree |
| `BL` | the mean over reads of each read's best log-likelihood score at the site, in nats: whether the reads fit any allele |

### Quality

A site's qualities start from one number, the **margin**: the difference in $\ln \mathcal{L}$
between the direct call and the **runner-up**, the genotype with the second-highest likelihood. Two
more quantities scale it:

- The **explained share** is the fraction of reads whose best allele is in the direct call. A read
  that fits neither the direct call nor the runner-up changes both about equally, so the margin does
  not show it, and the explained share does.
- The **achievable gap** is the margin the site would have if every read fitted the direct call's
  alleles perfectly and no other.

| Field | Meaning |
|---|---|
| `GQI` | the margin, in phred units, cut to a whole number no larger than 256 |
| `GQ` | the margin in phred units, times the explained share (unless `--no-share-quality`), and times the `--depth-quality` factor where that applies; cut in the same way |
| `GQN` | the margin over the achievable gap, held at 1 or less, times the explained share. `.` where there is no margin |
| `GP` | one value: the natural log of the posterior probability of the direct call under a uniform prior over genotypes. The VCF specification's `GP` is instead a value per genotype |
| `QUAL` | the phred-scaled posterior probability, under the same prior, of the genotype with only reference alleles; 0 when `GT` is all reference |
| `FILTER=lowconf` | `GQN` is below `--min-confidence`, when that is above 0 |

The margin grows with the number of reads, and is larger at ploidy 1, where the runner-up is a
wholly different allele. So one `GQ` threshold does not suit samples of different depth, or contigs
of different ploidy. `GQN` removes both effects. All the likelihood fields are over-confident at
high depth, because reads are treated as independent.

`--depth-quality` multiplies `GQ` by $e^{-D_q \vert \ln \mathrm{DR} \vert}$, where $D_q$ is its
value, at records whose called alleles change length by a structural variant's length.

A record is **moved** when its settled genotype is not its direct call. Its quality is computed
again for the settled genotype:

- `GQ` is the phred-scaled posterior probability that the linkage model gives the genotype, times
  the direct call's factors, and is held at `GQI` or less.
- `GQN` is the margin of the settled genotype's `GL` entry over the largest other entry of the
  record, over the direct call's achievable gap, times the direct call's explained share, and held
  within $[-1, 1]$. It is negative where the reads favour another genotype. `lowconf` is decided
  again from it.
- `GP` still describes the direct call.

A moved site written as several flat records has a `GQN` worked out for each of them, over that
record's own alleles. No field marks a moved record.

Under `--assemble-no-realign`, a site can take its genotype from the assembly instead of from its
reads. `AD`, `GQ`, `GQI`, `GQN` and `GP` are then `.`.

With re-genotyping, `GL` and `QUAL` come from the corrected likelihoods, and `GQ` does where the
correction changed the direct call. `GQI`, `GQN` and `GP` stay as they were before it, except at a
moved record.

### Where an allele comes from

| Field | Meaning |
|---|---|
| `INFO/AT` | each allele's walk, or `.` where it starts or ends inside a node |
| `INFO/OP` | an ALT is a change found by [off-panel detection](#off-panel-detection) |
| `INFO/CR` | the called genotype has an allele from [read consensus](#read-consensus---read-consensus) |
| `INFO/AS` | the called genotype has an allele from [allele assembly](#allele-assembly---assemble-alleles) |
| `INFO/FB` | with `INFO/AS`, for each ALT, how many of its bases are [fill](#allele-assembly---assemble-alleles): bases kept from the earlier call where no contig is placed. The largest over the strands that carry the ALT, and `.` where they cannot be placed |
| `INFO/MAT` | with `--cluster`, the alleles that were merged |

On a flat record, `CR` and `AS` are set where the record's owner, or a site nested in the owner, has
such an allele.

`--cluster` merges called ALT alleles of a site whose walks are at least as similar as its value, at
sites of at least `--cluster-min-len` bases. `GT`, `AD` and `GL` are rewritten for the merged
alleles.

### Kinds of record

| Field | Meaning |
|---|---|
| `INFO/FL` | the record is a [flat record](#flat-records) |
| `INFO/SB` | on a flat record, its index among its owner's records, from 0, and the number of these. It does not measure strand bias |
| `INFO/RT` | for each ALT of a [parent](#records-on-gref-fragments), its stretches on gRef fragments, `F:start-end@offset`, joined by `\|`, or `.`: the ALT holds bases `start` to `end` of `F` (1-based) from its 0-based `offset` |
| `FILTER=noreads` | the site had no reads, so its genotype is missing. Written only with `--genotype-snarls` |
| `FILTER=nopanel` | the record overlaps a stretch where the graph has only reference sequence and no panel haplotype has it. Calls there rest on the reads alone |
| `INFO/END`, `ALT=<*>` | on a block record, which marks a whole `nopanel` stretch with a missing genotype: its last base, and the symbol that stands for any allele |

The `nopanel` stretches are those that the graph's GBWT lists in its tag `reference_only`, as
`path:start-end`, 0-based and half-open, separated by commas. Without the tag there are no such
records, filters or header lines.

### Nesting tags

With `--all-snarls`, or where off-reference chains are genotyped, records also say how they nest:

| Field | Meaning |
|---|---|
| `INFO/LV` | the number of enclosing sites with records on the same contig |
| `INFO/CH` | the number of changes of contig on the way up through the enclosing records, or the gRef level of the record's contig if larger |
| `INFO/PS` | the ID of the nearest enclosing site with a record. It is unrelated to `FORMAT/PS` |
| `INFO/RC`, `INFO/RS`, `INFO/RD` | the contig, start and end of the outermost enclosing site, where the record can be looked up |

## Mapping without the reference

The mosaic and the anchors depend on where the mapper placed each read. A graph made by
`vg haplotypes` for one sample holds haplotypes chosen to resemble the sample's, and, with
`--include-reference`, the reference paths too, which were not chosen that way. A read can then be
placed on sequence that only the reference has, and so away from the sample's alleles.

To prevent this, map the reads to a copy of the graph without the reference paths, and call on the
graph that has them. The copy keeps the node IDs, so the placements hold in both. For a reference
sample `CHM13` and nanopore reads:

```
vg gbwt -Z graph.gbz -o graph.gbwt
vg gbwt -x graph.gbz -R CHM13 -g graph.noref.gbz graph.gbwt
vg autoindex -w lr-giraffe -G graph.noref.gbz -p map
vg giraffe -b r10 -Z graph.noref.gbz -d map.dist -m map.longread.withzip.min \
    -z map.longread.zipcodes -f reads.fq.gz -o gaf > reads.gaf
vg call graph.gbz --preset ont --gaf-reads reads.gaf \
    --mosaic-out mosaic.tsv --anchors-out anchors.tsv > calls.vcf
```

Give `-R` once for each sample whose paths are marked `REFERENCE` in `vg paths -M -x graph.gbz`.
Where there are several, choose the one to report positions on with `--ref-sample`.

## Mosaic (`--mosaic-out`)

The mosaic file describes each strand as a walk through the graph, and says which panel haplotype
the strand copies along each part of it. It needs the phase.

The file is tab-separated. The `H` rows give the haplotypes, and the `A` rows the places where the
strand's own allele differs from the haplotype's. Header lines start with `#`, and a reader should
skip those it does not know:

| Key | Meaning |
|---|---|
| `#mosaic-version` | the format version |
| `#graph`, `#sample` | the input graph and the sample name |
| `#reference` | a reference path, other than a gRef fragment; one line for each |
| `#gref-fragments` | the number of gRef fragments among the reference paths, if any |
| `#decoding` | how the strands were chosen: `constrained-viterbi`, as in [Phasing from the panel](read-likelihood-linkage-model.md#phasing-from-the-panel) |
| `#patch`, `#nested`, `#unexplained` | how the options below were set |
| `#haplotype` | a panel haplotype's index and name, one line for each |
| `#note` | text about the columns |
| `#H`, `#A` | the column names of `H` rows and `A` rows |

### Haplotype rows

A **segment** is a longest stretch of consecutive sites over which a strand copies one panel
haplotype. Segments that join end to end form one walk, a **mosaic fragment**. A strand has more
than one where the walk has a gap that is not filled, where its direction reverses, as at an
inversion, or beside a row that names no haplotype.

| `H` column | Meaning |
|---|---|
| `contig` | the reference contig |
| `strand` | `0` or `1`; strand 0 carries the allele left of the `\|` in `GT` |
| `fragment` | the mosaic fragment's number within the contig and strand |
| `ref_start`, `ref_end` | the reference positions of the row's first and last sites. Approximate; the nodes define the row |
| `start_node`, `end_node` | the node IDs where the row starts and ends, times 2, plus 1 where the node is reversed. Each row starts on the node the one before it ends on |
| `hap_index` | the panel haplotype's index in the `#haplotype` lines; `ref` on a row that follows the reference in place of a haplotype; `*` where no haplotype is named |
| `haplotype` | the haplotype's name, which can be compared across files; the reference's name on a `ref` row |
| `sites` | the number of called sites the row covers, or `.` on a `ref` row that fills a gap |
| `gbwt_offset` | with `start_node`, the position in the graph's GBWT from which to follow the haplotype, or `.` |

Only sites with a record count, or that would have one if they were not written as flat records.
Between two segments the walk follows whichever of the two haplotypes covers the stretch, or else
the reference, as a `ref` row, where it is in the panel. Three options change this:

- `--no-mosaic-patch-gaps` never uses the reference, so a gap starts a new mosaic fragment.
- `--no-mosaic-nested` leaves nested sites out.
- `--mosaic-break-unexplained` writes a `*` row at sites where the linkage model names no haplotype
  for the strand. By default the walk passes over them.

### Allele rows

| `A` column | Meaning |
|---|---|
| `contig`, `strand`, `fragment` | the mosaic fragment whose walk the row changes |
| `start_node`, `end_node` | the two boundary nodes of a top-level site, in the order the strand passes them; or one node of the top-level chain, twice, for off-panel changes in it |
| `walk` | the strand's own walk from `start_node` to `end_node`: `>` or `<`, for a node read forwards or backwards, and the node ID |
| `bases` | `.` where every step of `walk` has the bases of its node. Otherwise one entry per step, separated by commas |

An entry of `bases` gives the bases the strand has at its step. In it, `*` stands for the bases the
step already has. A `+` and the bases after it, if any, lie between this step and the next, on no
node, and the two steps need no edge between them. So `*` leaves a step as it is, and `*+ACG` puts
`ACG` after it.

To rebuild a strand, expand each mosaic fragment's `H` rows into one walk. Then, for each `A` row,
replace the part of the walk from `start_node` to `end_node` with `walk`, and give its steps their
`bases`. No two `A` rows of a strand change the same node visit, so their order does not matter.

A strand's site has no `A` row where the haplotype's walk already gives the strand's allele, and
also where the site has no phase or lies outside the walk of the `H` rows. vg reports the number of
the latter two.

`artifacts/scripts/mosaic_to_path.py` rebuilds the strands and checks the rows against the graph
(`--gfa`) and the records (`--vcf`).

## Output graph, GAF and FASTA

These files hold the sample's two called sequences. They need the phase, and `--graph-out` and
`--gaf-out` need a GBZ as the input graph.

**The graph** (`--graph-out`) is GFA, compressed with BGZF unless `--graph-out-uncompressed` is
given. It has the parts of the input graph that the called paths enter, with their paths, and the
called sequences as paths of a new sample, `SAMPLE.vgcall`. Haplotype 1 is strand 0, and haplotype 2
is strand 1. A called sequence whose bases are not a node's gets new nodes, with IDs above the
largest input ID. By default a new node repeats the unchanged bases of the node it replaces. With
`--graph-out-split`, the input node is cut instead, so that a new node holds only what changed, and
`FILE.translation` lists each cut node with its pieces.

A called path is cut into **stretches** wherever the phase breaks: where the phase set changes,
around a site with no phase, and at a gap in the walk. A stretch is named
`SAMPLE.vgcall#HAPLOTYPE#CONTIG#BLOCK`, where `BLOCK` is the position of its first phased site, not
an offset in the contig. Before a contig's first top-level site and after its last, the paths follow
the reference.

To make a GBZ of it: `gzip -dc FILE > graph.gfa`, then
`vg gbwt -G graph.gfa --max-node 0 --gbz-format -g graph.gbz`.

**The FASTA** (`--fasta-out`) has the sequence of each called path under the same name. It is
compressed where the file name ends in `.gz`.

**The GAF** (`--gaf-out`) has the records of `--gaf-reads`, in order. A read that read phasing puts
on a strand gets `HP:i:` (1 for strand 0, 2 for strand 1) and `PS:i:`, the phase set as in the VCF.
A read that was aligned to an [assembled allele](#allele-assembly---assemble-alleles) of its strand
gets that alignment in place of its record. It stays at the same place in the file, so such a file
must be sorted again before it is indexed. With `--graph-out-split`, walks are given in the cut
nodes.

With `--check-output`, vg also checks the called paths and the replaced records.

## Marked stretches (`--marks-out`)

This tab-separated file lists stretches of the reference that need care. Its columns are named in
its first line, which starts with `#`:

| Column | Meaning |
|---|---|
| `path` | the contig, as in the VCF |
| `start`, `end` | the stretch, 0-based and half-open |
| `kind`, `detail` | why it is marked, as below |

- `nopanel`: a stretch that `FILTER=nopanel` marks. The detail is `.`.
- `fill`: the site of an assembled allele that holds [fill](#allele-assembly---assemble-alleles),
  once for each haplotype that has it. The detail is
  `haplotype=H;length=L;fill=F;stretches=A-B,...`: the haplotype (0 or 1), the allele's length, its
  fill bases, and where in the allele they are, 0-based and half-open. `INFO/FB` is counted from
  these.
- `assembly-dropped`: a site that was assembled, but whose assembled alleles are not used. The
  detail is `reason=R`: `refused` (no allele could be placed on its strand), `dropped` (none was
  kept), `realign_failed` (the reads could not be aligned to them), `not_made` (the site could not
  be made with them) or `not_called` (no strand is written with one).

## Assembly anchors (`--anchors-out`)

The anchor file says, at many points of the graph, which reads cross the point on which of the
sample's strands. An assembler can use it to keep the two chromosome copies apart.

A **pin** is a point between two adjacent bases of the graph. It has no sequence. A **slot** is a
strand at a site. An **anchor** is one pin with the reads of one slot that cross it.

`--anchors-out` also turns on the genotyping of [off-reference
chains](#which-child-chains-are-genotyped), which can change the phase in the VCF.
`--no-off-ref-nesting` turns that off. For a graph with reference paths in it, see [Mapping without
the reference](#mapping-without-the-reference).

### Pins and slots

A site has two pins: just after its start boundary node, and just before its end boundary node. The
pins of an off-panel site are instead on either side of the bases its alleles change, with an
indel's whole repeat counted as changed. An insertion outside a repeat has one pin.

A site's slots are:

- 0 and 1, the two strands, where the genotype has two different alleles. These are the fields of
  the phased `GT`.
- 0 alone at a homozygous site, which holds the reads of both strands; or 0 and 1 where
  `--anchors-hom-split` divides them.
- 0 alone at a site in a region of ploidy 1.
- The strand that has the site, at a site of a nested haploid chain.

Two called walks that the VCF writes as one allele count as one allele here.

No point of a read is in two anchors. Where two would hold it, a snarl's anchor keeps the read
before an off-panel site's, that before a fill anchor, and otherwise the anchor written first.

### Placing reads in slots

A read goes to the slot of the called allele that explains it best. For each distinct called allele
$a$, let $x_{ra} = (1 - e_r) v_a p_{ra}$, where $v_a$ is the allele's length weight (see [What each
read says](read-likelihood-read-phasing.md#what-each-read-says)), and 1 at a site that is not
phaseable. The read's **anchor confidence** in the slot of allele $a$ is

$$-10 \log_{10}\left(1 - \frac{x_{ra}}{\sum_b x_{rb} + e_r}\right)$$

With read phasing on, a read's other sites also say which strand it is on. By default, at a
phaseable site, the slot is chosen from both: $v_a$ is replaced by the read's own strand weights, as
in [Likelihood correction](read-likelihood-read-phasing.md#likelihood-correction). The confidence is
still computed from the $x_{ra}$ above. `--no-anchors-phase-hets` uses the site alone.

At a homozygous site the site itself says nothing about the strand. `--anchors-hom-split` divides
the reads by their strand log-odds from their other sites, where enough reads on each side are
certain enough (`--split-min-side`, `--split-min-q`). A read with no evidence is placed by a coin
flip that depends only on its name. A read whose evidence comes from another phase set is left out.

A site's **anchor reliability** is the mean anchor confidence of the reads written for it.

### Fill anchors

Long stretches of the graph can have no site. **Fill anchors** put pins there too. A **unitig** is a
longest series of nodes joined with no branch. In each unitig longer than `--anchors-fill`, pins are
placed at equal distances so that none are further apart than that. They depend only on the graph,
so every call on one graph has the same ones.

A read is placed at a fill anchor where it visits the node once, is aligned at the base before the
pin, and continues past the pin. A fill anchor has one slot, and its kind and slot come from its
**deciding site**, the innermost genotyped site that holds the node:

- `fill-shared`, slot 0: both strands cross the pin, or no site holds it, or the site is homozygous
  or in a region of ploidy 1.
- `fill-strand`, with the strand as its slot: only that strand's called walk crosses it. The file
  does not name the deciding site, so a reader must find it to join the slot to a `GT`.
- `fill-off-call`, slot 0: no called walk crosses it, or no site that holds it was genotyped.

A site anchor leaves out reads whose best allele was not called, which removes some reads placed on
the wrong copy of a repeat. A fill anchor has no such test, so in large repeats it holds misplaced
reads more often.

### Rows

The file is tab-separated. Each anchor is an `A` row, followed by an `R` row for each of its reads.
Header lines start with `#`. `#anchors-version` gives the format version, which changes when the
columns or their meaning do. `#filters` gives the thresholds the file was written with, `#read`
lines number the read names, `#H` lines name the columns, and `#note` lines describe them.

| `A` column | Meaning |
|---|---|
| `node` | the graph's ID of the node the pin lies on |
| `snarl` | the site's ID, as in the VCF. `fill<node>.<pin>` for a fill anchor |
| `slot` | the slot |
| `allele` | the slot's allele, as its index among the site's candidate alleles, not a VCF allele number; it serves to compare a site's slots. `.` for a fill anchor |
| `gqn` | the site's normalised quality: the settled genotype's `GQN`, worked out once over all the alleles the site is written with. `.` where there is none, and for a fill anchor |
| `explained` | the site's explained share; `.` for a fill anchor |
| `reliability` | the site's anchor reliability; `.` for a fill anchor |
| `pin` | the number of the node's bases before the pin, along its forward strand |
| `kind` | `het`, `hom`, `hom-split` (a slot of a homozygous site whose reads were divided), `haploid`, or a kind of fill anchor |

A site's `gqn` and the VCF's `GQN` are equal where the settled genotype is the direct call. At a
moved site that is written as flat records they can differ, since each record's `GQN` is worked out
over its own alleles.

| `R` column | Meaning |
|---|---|
| `read_id` | the read's index in the `#read` lines. Paired mates share one |
| `strand` | the direction in which the read crosses the pin: 0 in the site's direction, or along the node's forward strand for a fill anchor, and 1 against it. It is not one of the sample's strands |
| `offset` | the 0-based index, in the read as sequenced, of the last base before the pin in the site's direction. The pin follows that base in the read where `strand` is 0, and precedes it where it is 1 |
| `score` | the read's anchor confidence. At a fill anchor, $-10 \log_{10} e_r$ |

### Choosing what is written

| Option | Effect |
|---|---|
| `--anchors-het-only` | only phaseable sites |
| `--anchors-leaf-only` | only sites with no child chains |
| `--anchors-min-gqn` | no sites whose `gqn` is lower or missing |
| `--anchors-min-q` | no reads whose anchor confidence is lower |
| `--anchors-reads` | no anchors with fewer reads |
| `--anchors-keep-off-call` | keep reads whose best allele was not called |
| `--anchors-end-new` | no end anchor unless this many of its reads do not cross the start pin |
| `--anchors-fill` | the distance between fill anchors; 0 for none |

The first three choose sites, and so do not apply to fill anchors.

## Options

A preset sets several options to values suited to a read type. An option given on the command line
overrides the preset. Of an option and its `--no-` form, the last one given wins. An option that
configures something that is off is refused, with a message that says what turns it on.

The options below are those of the read-likelihood path, and the general options that this page
mentions. The path cannot be combined with `--bottom-up`, `--top-down`, `--star-allele`, `--chains`,
`--gaf`, `--traversals`, `--vcf` or `--legacy`.

| Part | Options |
|---|---|
| [Reads](read-likelihood-direct-genotyping.md#read-input) | `--gam`, `--gam-index`, `--gaf-reads`, `--gaf-index`, `--gaf-base`, `--gaf-base-binary`, `--gaf-base-args`, `--gaf-base-locking`, `--read-window`, `--read-min-mapq` |
| [Sites](#how-snarls-are-found) | `--snarls`, `--dist-name`, `--ref-path`, `--path-prefix`, `--ref-sample`, `--all-snarls` |
| [Candidate alleles](#candidate-alleles) | `--enumerate-support`, `--pack`, `--gbwt`, `--gbz`, `--max-snarl-edges`, `--min-length`, `--max-length` |
| [Off-panel detection](#off-panel-detection) | `--off-panel`, `--no-off-panel`, `--off-panel-bar`, `--off-panel-indels` |
| [Read consensus](#read-consensus---read-consensus) | `--read-consensus`, `--consensus-method`, `--consensus-hp-model`, `--consensus-hp-min-run`, `--consensus-min-gain`, `--consensus-run-min-gain`, `--consensus-max-reads`, `--consensus-flank`, `--consensus-no-backbone` |
| [Allele assembly](#allele-assembly---assemble-alleles) | `--assemble-alleles`, `--assemble-keep`, `--assemble-chain-predecessors`, `--assemble-pool-link-fraction`, `--assemble-pool-distance` |
| Coverage, for off-panel detection and allele assembly | `--base-coverage` |
| [Read scoring](read-likelihood-direct-genotyping.md#relative-likelihood) | `--gap-open`, `--gap-extend`, `--insertion-nats`, `--optimal-pairing`, `--mismap-min`, `--mismap-max`, `--depth-term` |
| [Linkage model](read-likelihood-linkage-model.md) | `--linkage-weight`, `--linkage-scale`, `--linkage-prior`, `--linkage-mutation`, `--linkage-haps`, `--hp-prior`, `--hp-prior-run`, `--sv-prior` |
| [Ploidy](#ploidy) | `--ploidy`, `--ploidy-regex`, `--ploidy-bed`, `--ploidy-preset` |
| [Nested sites](#nested-sites) | `--nested`, `--no-nested` (also `--atomize-blocks`, `--no-atomize-blocks`), `--group-candidates`, `--no-group-candidates`, `--off-ref-nesting`, `--no-off-ref-nesting` |
| [Phasing](#phasing) | `--phased`, `--no-phased`, `--read-phasing`, `--no-read-phasing`, `--phase-min-q`, `--phase-coherence`, `--phase-coh-rounds`, `--phase-break`, `--phase-relink`, `--phase-hang`, `--phase-prior` |
| [Re-genotyping](#re-genotyping-from-the-phase) | `--regenotype`, `--no-regenotype`, `--regeno-passes`, `--regeno-temper`, `--regeno-ceiling`, `--no-regeno-haploid` |
| [Quality fields](#quality) | `--min-confidence`, `--no-share-quality` |
| [Allele merging](#where-an-allele-comes-from) | `--cluster`, `--cluster-min-len` |
| [Mosaic](#mosaic---mosaic-out) | `--mosaic-out`, `--no-mosaic-patch-gaps`, `--mosaic-break-unexplained` |
| [Output graph](#output-graph-gaf-and-fasta) | `--graph-out`, `--gaf-out`, `--fasta-out`, `--graph-out-split`, `--graph-out-uncompressed` |
| [Marks](#marked-stretches---marks-out) | `--marks-out` |
| [Anchors](#choosing-what-is-written) | `--anchors-out`, `--anchors-fill`, `--anchors-het-only`, `--anchors-leaf-only`, `--anchors-min-gqn`, `--anchors-min-q`, `--anchors-reads`, `--anchors-keep-off-call`, `--anchors-end-new`, `--no-anchors-phase-hets`, `--anchors-hom-split`, `--split-min-q`, `--split-min-side` |
| All | `--preset`, `--sample`, `--genotype-snarls` |

Some options exist to compare the method with a part of it left out, or to debug it:
`--no-mismap-term`, `--flat-mixture` and `--depth-count-raw` for read scoring; `--phase-cap`;
`--depth-quality`; `--no-mosaic-nested`; `--check-output`; `--gaf-base-progress-dir` and
`--gaf-base-query-log`; and `--assemble-per-strand`, `--assemble-no-realign`,
`--assemble-walk-reads`, `--assemble-no-partition`, `--assemble-pool` and `--assemble-no-auto-pool`.
