#!/usr/bin/env python3
"""
deaminate_reads.py: add ancient DNA damage to the reads of a FASTQ file.

Each base of each read is replaced by a base drawn from the substitution rates
of a pair of deamination profiles, the `.prof` tables that `vg safari` reads.
A profile has a header line, then one line per distance from one end of the
fragment, the outermost first, with tab-separated rates for
A>C A>G A>T C>A C>G C>T G>A G>C G>T T>A T>C T>G. Distances past the last line
use the last line.

At each read position, each true base uses the rates of the end, 5' or 3',
that changes it more often there, the same rule `vg safari` uses to score
damage. Bases other than A, C, G and T are left alone.

Usage:

    deaminate_reads.py --deam-5p 5p.prof --deam-3p 3p.prof [--seed N] reads.fq > damaged.fq

The input may be gzipped. Use - to read standard input.
"""

import argparse
import gzip
import random
import sys

BASES = "ACGT"


def parse_profile(filename):
    """
    Read a .prof table into a list of substitution matrices, the outermost
    position first. Matrix[true][read] is the probability of reading base
    index `read` where the fragment has base index `true`.
    """
    matrices = []
    with open(filename) as stream:
        lines = [line.rstrip("\r\n") for line in stream if line.strip()]
    for line in lines[1:]:
        fields = [float(field) for field in line.split("\t")]
        if len(fields) != 12:
            raise ValueError(f"{filename}: line does not have 12 rates: {line}")
        matrix = []
        column = 0
        for true_base in range(4):
            row = [0.0] * 4
            for read_base in range(4):
                if read_base != true_base:
                    row[read_base] = fields[column]
                    column += 1
            row[true_base] = 1.0 - sum(row)
            if row[true_base] < 0:
                raise ValueError(f"{filename}: rates for one base sum to more than 1: {line}")
            matrix.append(row)
        matrices.append(matrix)
    if not matrices:
        raise ValueError(f"{filename}: no rows of rates")
    return matrices


def damage(sequence, five_prime, three_prime, rng):
    """
    Return the sequence with substitutions drawn from the profiles.
    """
    result = []
    length = len(sequence)
    for position, base in enumerate(sequence):
        true_base = BASES.find(base.upper())
        if true_base == -1:
            result.append(base)
            continue
        five = five_prime[min(position, len(five_prime) - 1)][true_base]
        three = three_prime[min(length - 1 - position, len(three_prime) - 1)][true_base]
        # Use the end more likely to change this base here.
        rates = five if five[true_base] <= three[true_base] else three
        result.append(rng.choices(BASES, weights=rates)[0])
    return "".join(result)


def open_input(filename):
    if filename == "-":
        return sys.stdin
    if filename.endswith(".gz"):
        return gzip.open(filename, "rt")
    return open(filename)


def main():
    parser = argparse.ArgumentParser(description="Add ancient DNA damage to FASTQ reads.")
    parser.add_argument("reads", help="FASTQ file of reads, possibly gzipped, or - for standard input")
    parser.add_argument("--deam-5p", required=True, help="deamination profile of the 5' end")
    parser.add_argument("--deam-3p", required=True, help="deamination profile of the 3' end")
    parser.add_argument("--seed", type=int, default=0, help="seed for the random draws [0]")
    args = parser.parse_args()

    five_prime = parse_profile(args.deam_5p)
    three_prime = parse_profile(args.deam_3p)
    rng = random.Random(args.seed)

    with open_input(args.reads) as reads:
        while True:
            header = reads.readline()
            if not header:
                break
            sequence = reads.readline().rstrip("\r\n")
            plus = reads.readline()
            quality = reads.readline()
            if not quality:
                raise ValueError("FASTQ input ends in the middle of a record")
            sys.stdout.write(header)
            sys.stdout.write(damage(sequence, five_prime, three_prime, rng) + "\n")
            sys.stdout.write(plus)
            sys.stdout.write(quality)


if __name__ == "__main__":
    main()
