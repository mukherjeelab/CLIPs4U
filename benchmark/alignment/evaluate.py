#!/usr/bin/env python
"""Evaluate aligned simulated reads against the truth in the read names.

    evaluate.py --genome genome.fa --reads reads.fa --sam out/bowtie.sam [...] --out summary.tsv

Per read: correct (true locus and strand), equivalent (another locus with the identical reference
sequence - unresolvable), wrong (elsewhere), not aligned (unaligned / suppressed / rejected).
Summary per approach and per (mismatches, conversions) class, and for read lengths 15-19 / 20-25 / >25.
"""

import argparse
import collections
import os
import re

import pysam

NAME = re.compile(r"s\d+_L(\d+)_m(\d)_c(\d)_(.+)_(\d+)_([+-])$")


def lbin(L):
    return "15-19" if L < 20 else "20-25" if L <= 25 else ">25"


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--genome", required=True)
    ap.add_argument("--reads", required=True)
    ap.add_argument("--sam", nargs="+", required=True)
    ap.add_argument("--out", required=True)
    args = ap.parse_args()
    fa = pysam.FastaFile(args.genome)
    truth = {}
    for line in open(args.reads):
        if line[0] == ">":
            n = line[1:].strip()
            m = NAME.match(n)
            truth[n] = (int(m[1]), int(m[2]), int(m[3]), m[4], int(m[5]), m[6])
    rows = []
    for sam in args.sam:
        name = os.path.basename(sam).replace(".sam", "")
        res = collections.Counter()
        for r in pysam.AlignmentFile(sam):
            if r.is_unmapped or r.is_secondary or r.is_supplementary or r.query_name not in truth:
                continue
            L, mm, c, chrom, pos, strand = truth[r.query_name]
            if r.reference_name == chrom and r.reference_start == pos and r.is_reverse == (strand == "-"):
                k = "correct"
            else:
                true_seq = fa.fetch(chrom, pos, pos + L).upper()
                got = fa.fetch(r.reference_name, r.reference_start, r.reference_start + L).upper()
                same_strand = r.is_reverse == (strand == "-")
                k = "equivalent" if (got == true_seq if same_strand else got == true_seq[::-1].translate(
                    str.maketrans("ACGT", "TGCA"))) else "wrong"
            for cls in ("all", f"m{mm}c{c}", f"L{lbin(L)}", f"c{c}", f"L{lbin(L)}_m{mm}c{c}"):
                res[(cls, k)] += 1
        tot = collections.Counter()
        for L, mm, c, *_ in truth.values():
            for cls in ("all", f"m{mm}c{c}", f"L{lbin(L)}", f"c{c}", f"L{lbin(L)}_m{mm}c{c}"):
                tot[cls] += 1
        for cls in sorted(tot):
            n = tot[cls]
            cor, eq, wr = res[(cls, "correct")], res[(cls, "equivalent")], res[(cls, "wrong")]
            rows.append((name, cls, n, cor, eq, wr, n - cor - eq - wr))
    with open(args.out, "w") as out:
        out.write("approach\tclass\treads\tcorrect\tequivalent\twrong\tnot_aligned\n")
        for r in rows:
            out.write("\t".join(map(str, r)) + "\n")
    print(f"{'approach':<14}{'correct':>9}{'equiv':>8}{'wrong':>8}{'not al.':>9}   correct% by conversions 0..4 (m0 | m1)")
    by = {(r[0], r[1]): r for r in rows}
    for sam in args.sam:
        name = os.path.basename(sam).replace(".sam", "")
        a = by[(name, "all")]
        pct = lambda cls: f"{100 * by[(name, cls)][3] / max(1, by[(name, cls)][2]):3.0f}"
        m0 = " ".join(pct(f"m0c{c}") for c in range(5))
        m1 = " ".join(pct(f"m1c{c}") for c in range(5))
        print(f"{name:<14}{a[3]:>9}{a[4]:>8}{a[5]:>8}{a[6]:>9}   {m0} | {m1}")


if __name__ == "__main__":
    main()
