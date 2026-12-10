#!/usr/bin/env python
"""Simulated PAR-CLIP reads with ground truth for the aligner comparison (Phase 3.3 / 4).

    simulate_reads.py --genome genome.fa --gtf annotation.gtf --n 200000 --out reads.fa [--seed 1]

Reads are sense-strand fragments of exons (protein-coding and lncRNA, one exon per read - no splice
junctions, so all aligners are comparable). Lengths follow the collapsed ZFP36 PAR-CLIP reads
(15-33 nt, plus untrimmed 36 nt). Each read gets a balanced number of T>C conversions (0-4, in RNA /
read orientation, on T positions) and of other mismatches (0-1, never T>C). Read names carry the truth:

    s<i>_L<len>_m<mismatches>_c<conversions>_<chrom>_<start0>_<strand>
"""

import argparse
import gzip
import random
import re

LENGTHS = {15: 84, 16: 123, 17: 154, 18: 170, 19: 174, 20: 163, 21: 153, 22: 138, 23: 122, 24: 105, 25: 87,
           26: 71, 27: 54, 28: 41, 29: 33, 30: 23, 31: 17, 32: 12, 33: 9, 36: 60}
GENE_TYPES = ("protein_coding", "lncRNA")
COMP = str.maketrans("ACGTN", "TGCAN")


def rc(s):
    return s.translate(COMP)[::-1]


def exons(gtf):
    out = []
    opener = gzip.open if gtf.endswith(".gz") else open
    with opener(gtf, "rt") as fh:
        for line in fh:
            if line.startswith("#"):
                continue
            f = line.split("\t", 8)
            if len(f) < 9 or f[2] != "exon":
                continue
            m = re.search(r'gene_type "([^"]+)"', f[8])
            if m and m.group(1) in GENE_TYPES and int(f[4]) - int(f[3]) >= 40:
                out.append((f[0], int(f[3]) - 1, int(f[4]), f[6]))
    return sorted(set(out))


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--genome", required=True)
    ap.add_argument("--gtf", required=True)
    ap.add_argument("--n", type=int, default=200000)
    ap.add_argument("--out", required=True)
    ap.add_argument("--seed", type=int, default=1)
    args = ap.parse_args()

    import pysam

    rnd = random.Random(args.seed)
    fa = pysam.FastaFile(args.genome)
    ex = exons(args.gtf)
    import itertools

    cum = list(itertools.accumulate(e[2] - e[1] for e in ex))  # precomputed: choices() is O(n) otherwise
    lens, lw = zip(*LENGTHS.items())
    n = 0
    with open(args.out, "w") as out:
        while n < args.n:
            chrom, s, e, strand = rnd.choices(ex, cum_weights=cum)[0]
            L = rnd.choices(lens, lw)[0]
            if e - s < L:
                continue
            p = rnd.randrange(s, e - L + 1)
            g = fa.fetch(chrom, p, p + L).upper()
            if "N" in g:
                continue
            seq = list(g if strand == "+" else rc(g))  # RNA = read orientation
            nconv, nmm = n % 5, (n // 5) % 2
            tpos = [i for i, b in enumerate(seq) if b == "T"]
            if len(tpos) < nconv:
                continue
            conv = rnd.sample(tpos, nconv)
            for i in conv:
                seq[i] = "C"
            others = [i for i in range(L) if i not in conv]
            for i in rnd.sample(others, nmm):
                seq[i] = rnd.choice([b for b in "ACGT" if b != seq[i] and not (seq[i] == "T" and b == "C")])
            out.write(f">s{n}_L{L}_m{nmm}_c{nconv}_{chrom}_{p}_{strand}\n{''.join(seq)}\n")
            n += 1


if __name__ == "__main__":
    main()
