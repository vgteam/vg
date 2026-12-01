# SAFARI: mapping ancient DNA with `vg safari`

`vg safari` maps ancient DNA reads to a pangenome graph. It is `vg giraffe` with one more way of
finding seeds, made for reads that deamination has damaged. It was first written as a fork of vg
1.44 (<https://github.com/grenaud/SAFARI>) and is now part of vg.

Please cite:

> Joshua Rubin, Jan van Waaij, Louis Kraft, Jouni Sirén, Peter Wad Sackett, Gabriel Renaud.
> SAFARI: pangenome alignment of ancient DNA using purine/pyrimidine encodings.
> *NAR Genomics and Bioinformatics*, Volume 7, Issue 4, December 2025, lqaf170.
> <https://doi.org/10.1093/nargab/lqaf170>

```bibtex
@article{rubin2025safari,
  title   = {{SAFARI}: pangenome alignment of ancient {DNA} using purine/pyrimidine encodings},
  author  = {Rubin, Joshua and van Waaij, Jan and Kraft, Louis and Sir{\'e}n, Jouni and
             Sackett, Peter Wad and Renaud, Gabriel},
  journal = {NAR Genomics and Bioinformatics},
  volume  = {7},
  number  = {4},
  pages   = {lqaf170},
  year    = {2025},
  month   = dec,
  doi     = {10.1093/nargab/lqaf170},
  url     = {https://academic.oup.com/nargab/article/7/4/lqaf170/8376687}
}
```

## The problem

Giraffe seeds a read with its minimizers: k-mers of the read that it looks up exactly in a
minimizer index of the graph. In ancient DNA, cytosine deaminates, so a C in the molecule reads as
T, and on the other strand a G reads as A. The damage is heaviest near the ends of the fragment,
and ancient fragments are short, so a damaged base often falls inside every minimizer of a read,
and the read gets no seed at its true place.

## RYmers

An RYmer is a k-mer written with R for a purine (A or G) and Y for a pyrimidine (C or T). C to T
and G to A each keep a base in its class, so deamination never changes an RYmer.

`vg rymer` builds the RYmer index from a GBZ graph. It chooses minimizers from the DNA of the
haplotypes exactly as `vg minimizer` would with the same k and w, then stores each under its RYmer,
with its graph position and its DNA k-mer. Looking up an RYmer therefore gives every graph k-mer
that a read k-mer with that RYmer could be a damaged copy of.

## Seed finding

For each read, `vg safari`:

1. finds the read's minimizers as Giraffe does;
2. finds the read's minimizers under the RYmer index's k and w, and looks up each one's RYmer;
3. for each graph k-mer found, computes the posterior probability that the read k-mer is that
   graph k-mer with damage, rather than an unrelated k-mer with the same RYmer (below);
4. takes the first graph k-mer of each read minimizer whose posterior is above
   `--posterior-threshold` as a *stand-in k-mer* at the read k-mer's position;
5. looks each stand-in k-mer up in the ordinary minimizer index as if the read had it there, and
   adds it to the read's minimizers unless the read already has that minimizer at that position.

A stand-in k-mer is the minimizer of every window of the read that contains it, so its minimizer
hit, with its region of windows, is made directly. The original SAFARI found it by scanning a
read-length string of Ns holding only the stand-in k-mer; the result is the same, and a unit test
checks that it is. This needs the RYmer index and the minimizer index to have the same k.

Everything after the minimizers are found (clustering, extension, alignment, mapping quality) is
Giraffe's, for single reads and for read pairs.

### The posterior

Two models explain a read k-mer given a graph k-mer with the same RYmer:

- **Damage.** Each read base comes from the graph base at the same offset, with the probability the
  deamination profiles give. At a position, for each true base, the profile of the end (5' or 3')
  more likely to change that base is used. As in the original SAFARI, the position used for every
  base of the k-mer is that of its first base.
- **Spurious.** The k-mer comes from elsewhere. For k-mers shorter than 22 bases the number of
  mismatches is binomial with rate 1.0014 · k^−0.6628; longer k-mers have likelihood 0.01.

With `--spurious-prior` as the prior of the second model, the posterior of the first is reported.
Equal k-mers have posterior 1.

## Deamination profiles

`--deam-5p` and `--deam-3p` take `.prof` tables: a header, then
one row per position from that end, outermost first, with tab-separated rates for
`A>C A>G A>T C>A C>G C>T G>A G>C G>T T>A T>C T>G`. Positions past the last row use the last row.
The files may be gzip-compressed. The original SAFARI repository has example profiles in `profs/`.

## Usage

```bash
vg autoindex --workflow giraffe -r ref.fa -v variants.vcf.gz -p graph   # or any Giraffe indexes
vg safari -Z graph.giraffe.gbz --deam-5p sample_5p.prof --deam-3p sample_3p.prof \
    -f merged_reads.fq.gz > out.gam
```

`vg safari` is its own command. It takes the options of `vg giraffe` as well as its own, and like
`vg giraffe` it finds or builds the indexes it is not given, including the RYmer index
(`graph.ry`). `vg rymer -k 29 -w 11 -o graph.ry graph.giraffe.gbz` builds that index by itself;
give it to `vg safari` with `-q`. `vg giraffe` itself has no SAFARI options.

Unless another parameter preset is chosen with `-b`, `vg safari` uses its `safari` preset, which
sets the hard hit cap to 50000, the original SAFARI default.

`scripts/deaminate_reads.py` adds damage drawn from a pair of profiles to the reads of a FASTQ
file, for testing.

## Differences from the original SAFARI

- Mapping quality is Giraffe's. The original SAFARI set every mapped read's MAPQ to 60 before
  Giraffe's caps were applied.
- Read pairs get stand-in k-mers too. The original SAFARI added them to single reads only.
- A stand-in k-mer whose minimizer the read already has at the same position is dropped, so an
  undamaged k-mer is not counted twice.
- The read k-mer's position is the minimizer's own; the original searched the read for the first
  occurrence of its RYmer, which is the same position unless the RYmer repeats earlier in the read.
- Damage rates are looked up without a precomputed table, so reads longer than 1000 bases work.
- Everything else in vg is current, not vg 1.44, and `vg giraffe` is unchanged.
