# Documents of the read-likelihood caller

`vg call --read-likelihood` genotypes one sample from its reads aligned to a pangenome graph. These
pages describe it. A coding agent wrote them, and no person has cleared them yet (see
[artifacts/README.md](../README.md)).

## For a user

[read-likelihood-genotyping.md](read-likelihood-genotyping.md) is the page to read. Its overview is
enough to run the caller. In short:

- **What it does.** `vg call` takes this path whenever it is given reads. At each site of the graph
  it chooses the sample's genotype from the reads and the haplotypes stored in the graph, and phases
  it. See the [overview](read-likelihood-genotyping.md#overview).
- **What it needs.** A graph with haplotypes, as a GBZ, and reads aligned to that graph, as GAF or
  GAM. See [Read input](read-likelihood-direct-genotyping.md#read-input).
- **Presets.** `--preset ont`, `hifi` or `illumina` sets options for the read type. `vg call --help`
  lists what each sets, and every default.

| Output | Option | Where each field or column is defined |
|---|---|---|
| Calls (VCF) | standard output | [VCF fields](read-likelihood-genotyping.md#vcf-fields); what a record stands for is under [Records](read-likelihood-genotyping.md#records) |
| Anchors, for an assembler | `--anchors-out` | [Rows](read-likelihood-genotyping.md#rows) |
| Mosaic of panel haplotypes | `--mosaic-out` | [Mosaic](read-likelihood-genotyping.md#mosaic---mosaic-out) |
| Graph, reads and sequences of the called haplotypes | `--graph-out`, `--gaf-out`, `--fasta-out` | [Output graph, GAF and FASTA](read-likelihood-genotyping.md#output-graph-gaf-and-fasta) |
| Marked stretches | `--marks-out` | [Marked stretches](read-likelihood-genotyping.md#marked-stretches---marks-out) |

## For a maintainer

Read in this order:

1. [read-likelihood-genotyping.md](read-likelihood-genotyping.md): the overview, the vocabulary, and
   passes and rounds. The rest can wait until it is needed.
2. [read-likelihood-architecture.md](read-likelihood-architecture.md): where the code is, its
   layers, the order of the passes in the code, how to add an option, an output field or a module,
   and how to build and test a change.
3. The statistics, one page for each step, before changing that step:
   - [read-likelihood-direct-genotyping.md](read-likelihood-direct-genotyping.md): the likelihood of
     a genotype from a site's reads.
   - [read-likelihood-linkage-model.md](read-likelihood-linkage-model.md): choosing and phasing
     genotypes with the panel haplotypes.
   - [read-likelihood-read-phasing.md](read-likelihood-read-phasing.md): phasing from the reads, and
     correcting the likelihoods from the phase.

## Writing these documents

A document describes a method as a user needs it: the model, how each part is computed, the options
that control it, and what the outputs mean. Each field, column and term is defined in one place, and
other places link to it. Default values are given by the code and the command's `--help`. What
matters only to someone who edits one module is in that module's header. Tutorials and worked
examples belong in the [wiki](https://github.com/vgteam/vg/wiki), which should link here.
