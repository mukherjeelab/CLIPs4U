#!/usr/bin/env python
"""Evaluate aligned simulated small-RNA reads (``simulate_smallrna.py``) against the truth in their names.

    evaluate_smallrna.py --ext-dir resources/GRCh38_gencode_50/ext_all_none \
        --contigs-dir resources/GRCh38_gencode_50/extra_contigs_all --reads reads.fa \
        --sam run1/bowtie.sam run2/bowtie_prefer.sam ... --out summary.tsv

Outcome per read (the first that applies):

* contig-derived reads (mature tRNA, rRNA, ncRNA): ``contig`` (source contig), ``copy`` (a genomic copy
  of the source contig: body / intron of one of its members), ``other_contig`` (another contig),
  ``equivalent`` (identical reference sequence elsewhere), ``wrong``;
* genome-derived reads (pre-tRNA, mRNA): ``correct`` (true locus and strand), ``contig`` (any contig),
  ``equivalent``, ``wrong``;
* ``not_aligned`` (unaligned, suppressed or rejected).

Run names are ``<parent dir>/<sam name>`` so that one approach on several references can be compared.
"""

import argparse
import collections
import os

import pysam

COMP = str.maketrans("ACGT", "TGCA")
OUTCOMES = ("contig", "copy", "correct", "other_contig", "equivalent", "wrong", "not_aligned")


def lbin(L):
    return "15-19" if L < 20 else "20-25" if L <= 25 else ">25"


def copies(path):
    out = collections.defaultdict(list)
    with open(path) as fh:
        for line in fh:
            chrom, s, e, contig, part, strand = line.rstrip("\n").split("\t")[:6]
            if part in ("body", "intron"):
                out[contig].append((chrom, int(s), int(e), strand))
    return out


def classify(r, t, cps, fa):
    label, L, src, pos, strand = t["label"], t["L"], t["src"], t["pos"], t["strand"]
    rname, rstart, rrev = r.reference_name, r.reference_start, r.is_reverse
    same_strand = rrev == (strand == "-")
    if src.startswith("ext_"):
        if rname == src and not rrev:
            return "contig"
        rs = "-" if rrev else "+"
        for chrom, s, e, st in cps.get(src, ()):
            if chrom == rname and st == rs and rstart < e and rstart + L > s:
                return "copy"
        if rname.startswith("ext_"):
            return "other_contig"
    else:
        if rname == src and rstart == pos and same_strand:
            return "correct"
        if rname.startswith("ext_"):
            return "contig"
    truth = fa.fetch(src, pos, pos + L).upper()
    got = fa.fetch(rname, rstart, rstart + L).upper()
    return "equivalent" if (got == truth if same_strand else got == truth[::-1].translate(COMP)) else "wrong"


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--ext-dir", required=True, help="unmasked extended reference (sequence lookup)")
    ap.add_argument("--contigs-dir", required=True)
    ap.add_argument("--reads", required=True)
    ap.add_argument("--sam", nargs="+", required=True)
    ap.add_argument("--out", required=True)
    args = ap.parse_args()
    fa = pysam.FastaFile(os.path.join(args.ext_dir, "genome.fa"))
    cps = copies(os.path.join(args.contigs_dir, "genomic_copies.bed"))
    truth = {}
    for line in open(args.reads):
        if line[0] == ">":
            name = line[1:].strip()
            f = name.split("|")
            truth[name] = {"label": f[1], "L": int(f[2][1:]), "m": int(f[3][1:]), "c": int(f[4][1:]),
                           "x": int(f[5][1:]), "src": f[6], "pos": int(f[7]), "strand": f[8]}

    def groups(t):
        lab = t["label"]
        return ("all_" + ("contig_derived" if t["src"].startswith("ext_") else "genome_derived"), lab,
                f"{lab}|L{lbin(t['L'])}", f"{lab}|c{t['c']}", f"{lab}|m{t['m']}", f"{lab}|x{t['x']}")

    tot = collections.Counter()
    for t in truth.values():
        for g in groups(t):
            tot[g] += 1
    rows = []
    for sam in args.sam:
        run = os.path.join(os.path.basename(os.path.dirname(os.path.abspath(sam))),
                           os.path.basename(sam).replace(".sam", ""))
        res = collections.Counter()
        for r in pysam.AlignmentFile(sam):
            if r.is_unmapped or r.is_secondary or r.is_supplementary or r.query_name not in truth:
                continue
            t = truth[r.query_name]
            k = classify(r, t, cps, fa)
            for g in groups(t):
                res[(g, k)] += 1
        for g in sorted(tot):
            n = tot[g]
            counts = [res[(g, k)] for k in OUTCOMES[:-1]]
            rows.append([run, g, n] + counts + [n - sum(counts)])
    with open(args.out, "w") as out:
        out.write("run\tgroup\treads\t" + "\t".join(OUTCOMES) + "\n")
        for r in rows:
            out.write("\t".join(map(str, r)) + "\n")
    # compact view: % per class; contig-derived: contig / copy / other / wrong(+equiv) / not aligned,
    # genome-derived: correct / contig / wrong(+equiv) / not aligned
    by = {(r[0], r[1]): r for r in rows}
    labels = sorted({t["label"] for t in truth.values()})
    for lab in labels:
        print(f"\n{lab}")
        print(f"  {'run':<40}{'contig':>8}{'copy':>7}{'correct':>8}{'oth.ctg':>8}{'equiv':>7}{'wrong':>7}{'not al.':>8}")
        for sam in args.sam:
            run = os.path.join(os.path.basename(os.path.dirname(os.path.abspath(sam))),
                               os.path.basename(sam).replace(".sam", ""))
            r = by[(run, lab)]
            pct = [f"{100 * v / max(1, r[2]):.1f}" for v in r[3:]]
            print(f"  {run:<40}" + "".join(f"{p:>{w}}" for p, w in zip(pct, (8, 7, 8, 8, 7, 7, 8))))


if __name__ == "__main__":
    main()
