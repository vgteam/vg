#!/usr/bin/env python3
"""Put the parents of a vg call VCF back as literal records on the reference.

A parent is a record with INFO/RT: for each ALT, `.` or the pieces of its route through gRef
fragments, joined by `|`, each `F:start-end@offset`. The ALT has the bases start to end of
contig F (1-based, inclusive) from its 0-based offset. A strand with that ALT has, in place of
those bases, what the records on contig F inside start-end that give the strand an allele spell
there, themselves put back where they are parents.

Each parent is written with the ALT each strand then has, and without RT and AT, with the bases
all its alleles share at their ends trimmed as vg trims a record that is not a parent (last bases
first, keeping one base of the shortest allele). AD and GL are written as `.` where the number of
ALTs changes. The records a parent applies are left out; every
other record is written as it is. Reads a VCF (plain or gzipped) and writes one to stdout.

usage: expand_routes.py IN.vcf[.gz] > OUT.vcf
"""
import gzip
import re
import sys
from collections import defaultdict

GT_SPLIT = re.compile(r'[|/]')


def info_value(info, key):
    for field in info.split(';'):
        if field.startswith(key + '='):
            return field[len(key) + 1:]
    return None


def gt_of(fields):
    """The GT entries of the first sample, or None."""
    if len(fields) < 10 or not fields[8].startswith('GT'):
        return None
    return fields[9].split(':')[0]


def entries(gt):
    return [None if e == '.' else int(e) for e in GT_SPLIT.split(gt)]


class Expander:
    def __init__(self, records):
        self.records = records
        self.on_contig = defaultdict(list)
        for i, f in enumerate(records):
            self.on_contig[f[0]].append(i)
        for at in self.on_contig.values():
            at.sort(key=lambda i: int(records[i][1]))
        self.applied = set()

    def allele(self, i, a, strand):
        """Allele a of record i as strand `strand` has it, routes put back."""
        f = self.records[i]
        alleles = [f[3]] + f[4].split(',')
        bases = alleles[a]
        rt = info_value(f[7], 'RT')
        route = rt.split(',')[a - 1] if rt else '.'
        if route == '.':
            return bases
        pieces = []
        for piece in route.split('|'):
            contig, rest = piece.rsplit(':', 1)
            span, offset = rest.split('@')
            start, end = (int(x) for x in span.split('-'))
            pieces.append((int(offset), contig, start, end))
        for offset, contig, start, end in sorted(pieces, reverse=True):
            fragment = bases[offset:offset + end - start + 1]
            spelled, nxt = [], 0
            for j in self.on_contig.get(contig, []):
                g = self.records[j]
                pos = int(g[1])
                gt = gt_of(g)
                if pos < start or pos > end or gt is None:
                    continue
                mine = entries(gt)
                mine = mine[strand] if strand < len(mine) else None
                galleles = [g[3]] + g[4].split(',')
                if not mine or galleles[mine] == '*':
                    continue
                at = pos - start
                if at < nxt or fragment[at:at + len(g[3])] != g[3]:
                    sys.exit(f"expand_routes: {g[0]}:{pos} does not apply to {f[0]}:{f[1]} {piece}")
                spelled.append(fragment[nxt:at])
                spelled.append(self.allele(j, mine, strand))
                nxt = at + len(g[3])
                self.applied.add(j)
            spelled.append(fragment[nxt:])
            bases = bases[:offset] + ''.join(spelled) + bases[offset + end - start + 1:]
        return bases


def trim_ends(f, alleles):
    """Trim the bases all alleles share at their ends, as vg's flatten_common_allele_ends does."""
    for backward in (True, False):
        shortest = min(len(a) for a in alleles)
        if shortest == 0:
            return alleles
        shared = 0
        while shared < shortest - 1 and len({(a[-1 - shared] if backward else a[shared]).upper() for a in alleles}) == 1:
            shared += 1
        if backward:
            alleles = [a[:len(a) - shared] for a in alleles]
        else:
            alleles = [a[shared:] for a in alleles]
            f[1] = str(int(f[1]) + shared)
    return alleles


def expand(f, expander, i):
    """Record f (index i) with each strand's ALT put back."""
    gt = gt_of(f)
    old = entries(gt)
    alleles = [f[3]] + f[4].split(',')
    # Each strand's bases, numbered in strand order as vg numbers them, with * last.
    bases = [None if a is None or a == 0 else alleles[a] if alleles[a] == '*' else expander.allele(i, a, strand)
             for strand, a in enumerate(old)]
    new_alleles = [f[3]]
    for b in sorted((b for b in bases if b not in (None, f[3])), key=lambda b: b == '*'):
        if b not in new_alleles:
            new_alleles.append(b)
    new_gt = [None if a is None else 0 if b in (None, f[3]) else new_alleles.index(b) for a, b in zip(old, bases)]
    sep = '/' if '/' in gt else '|'
    f = list(f)
    if len(new_alleles) > 1:
        new_alleles = trim_ends(f, new_alleles)
    f[3] = new_alleles[0]
    f[4] = ','.join(new_alleles[1:]) if len(new_alleles) > 1 else '.'
    f[7] = ';'.join(x for x in f[7].split(';') if not x.startswith(('RT=', 'AT='))) or '.'
    keys = f[8].split(':')
    values = f[9].split(':')
    values[0] = sep.join('.' if a is None else str(a) for a in new_gt)
    if len(new_alleles) != len(alleles):
        for k in ('AD', 'GL'):
            if k in keys:
                values[keys.index(k)] = '.'
    f[9] = ':'.join(values)
    return f


def main():
    path = sys.argv[1]
    opener = gzip.open if path.endswith('.gz') else open
    header, records = [], []
    with opener(path, 'rt') as vcf:
        for line in vcf:
            if line.startswith('#'):
                if not line.startswith('##INFO=<ID=RT,'):
                    header.append(line)
            else:
                records.append(line.rstrip('\n').split('\t'))
    expander = Expander(records)
    out = []
    parents = 0
    for i, f in enumerate(records):
        if info_value(f[7], 'RT') is not None:
            out.append((i, expand(f, expander, i)))
            parents += 1
        else:
            out.append((i, f))
    sys.stdout.writelines(header)
    for i, f in out:
        if i not in expander.applied:
            sys.stdout.write('\t'.join(f) + '\n')
    print(f"expand_routes: {parents} parents put back, {len(expander.applied)} records on fragments applied",
          file=sys.stderr)


if __name__ == '__main__':
    main()
