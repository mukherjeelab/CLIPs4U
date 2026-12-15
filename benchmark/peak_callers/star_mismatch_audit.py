#!/usr/bin/env python
"""Audit the STAR alignments behind upstream PCLIPtools calls by call category (Phase 6, short reads).

    python star_mismatch_audit.py --dataset-dir <bench>/<dataset> --sample <GSM> [--annot-dir ...]

Calls (FDR <= 0.05) are classified by midpoint (same strand): canonical-transcript region (genic) or, for
intergenic ones, small-RNA genomic copy > non-canonical GENCODE gene (sense) > repeat (sense) > antisense to
a gene > repeat (antisense only) > unannotated. For the reads of each call (primary alignments of the kept
STAR BAM overlapping the call, same strand) it reports read length, NM, NH, MAPQ, T>C and other mismatches
(read sense; from MD), and where CLIPs4U placed the same read sequence (--clips4u-bam, the CLIPs4U alignment
set, primary alignments: same locus +-50 nt / elsewhere / not aligned by CLIPs4U).
"""
import argparse
import collections
import gzip
import os
import re
import statistics
import subprocess
import sys

import pysam

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."))
import evaluate_calls as ev  # noqa: E402

RES = "/DATA/CLIPs4U/resources/GRCh38_gencode_50"
COMP = str.maketrans("ACGTN", "TGCAN")
CATS = ["genic (canonical)", "small-RNA genomic copy", "non-canonical gene (sense)", "repeat (sense)",
        "antisense to gene", "repeat (antisense only)", "unannotated"]


def ensure_beds(d):
    os.makedirs(d, exist_ok=True)
    genes, rmsk, copies = (os.path.join(d, f) for f in ("genes.bed", "rmsk.bed", "copies.bed"))
    if not os.path.exists(genes):
        subprocess.run(f"""awk -F'\\t' -v OFS='\\t' '$3=="gene"{{match($9,/gene_type "[^"]+"/); t=substr($9,RSTART+11,RLENGTH-12); print $1,$4-1,$5,t,0,$7}}' {RES}/annotation.gtf | sort -k1,1 -k2,2n > {genes}""", shell=True, check=True)
    if not os.path.exists(rmsk):
        subprocess.run(f"""zcat {RES}/repeats_annotation.tsv.gz | awk -F'\\t' -v OFS='\\t' 'NR>1{{print $1,$2-1,$3,$8,0,$4}}' | sort -k1,1 -k2,2n > {rmsk}""", shell=True, check=True)
    if not os.path.exists(copies):
        subprocess.run(f"""awk -v OFS='\\t' '{{print $1,$2,$3,$5,0,$6}}' {RES}/extra_contigs_all/genomic_copies.bed | sort -k1,1 -k2,2n > {copies}""", shell=True, check=True)
    return genes, rmsk, copies


def hit_ids(mids, bed, opt):
    p = subprocess.run(f"bedtools intersect {opt} -u -a {mids} -b {bed} | cut -f4", shell=True, capture_output=True,
                       text=True, check=True)
    return set(map(int, p.stdout.split()))


def mismatches(r):
    """(T>C, other) in read-sense orientation from MD / read sequence."""
    tc = other = 0
    rev = r.is_reverse
    for qpos, rpos, ref in r.get_aligned_pairs(matches_only=True, with_seq=True):
        if ref.islower():
            q = r.query_sequence[qpos]
            rb, qb = ref.upper(), q
            if rev:
                rb, qb = rb.translate(COMP), qb.translate(COMP)
            if rb == "T" and qb == "C":
                tc += 1
            else:
                other += 1
    return tc, other


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--dataset-dir", required=True)
    ap.add_argument("--sample", required=True)
    ap.add_argument("--variant", default="full")
    ap.add_argument("--annot-dir", default="/DATA/CLIPs4U_runs/bench/_annot")
    ap.add_argument("--clips4u-bam", help="CLIPs4U alignment set (pcliptools/<sample>.input.bam); default: the "
                    "PARalyzer utilized BAM")
    a = ap.parse_args()
    v = os.path.join(a.dataset_dir, a.variant)
    up = os.path.join(v, "pcliptools_upstream", a.sample)
    star = pysam.AlignmentFile(os.path.join(up, f"{a.sample}.bam"))
    util = a.clips4u_bam or os.path.join(v, "clips4u", "PARalyzer", f"{a.sample}_PARalyzer_Utilized.bam")
    genes, rmsk, copies = ensure_beds(a.annot_dir)
    regions = os.path.join(a.annot_dir, "regions_gencode50_canonical_tx.bed.gz")
    bed = os.path.join(v, "calls", "pcliptools_upstream", f"{a.sample}.bed")
    if os.path.exists(bed):
        calls = ev.read_bed(bed)
    else:  # dataset still running: FDR <= 0.05 groups of the upstream readgroup-stat table
        calls = []
        with open(os.path.join(up, f"{a.sample}.readgroup-stat.tsv")) as fh:
            hdr = fh.readline().lstrip("#").rstrip("\n").split("\t")
            for ln in fh:
                r = dict(zip(hdr, ln.rstrip("\n").split("\t")))
                if float(r["FDR"]) <= 0.05:
                    calls.append((r["chr"], int(r["start"]), int(r["end"]), r["group_name"], float(r["FDR"]), r["strand"]))
    asg = ev.assign(calls, regions, os.path.join(v, ".audit_mid.tmp"))
    mids = os.path.join(v, ".audit_mid.bed")
    with open(mids, "w") as fh:
        for i, (c, s, e, *_x, st) in enumerate(calls):
            m = (s + e) // 2
            fh.write(f"{c}\t{m}\t{m + 1}\t{i}\t0\t{st}\n")
    cp, gs, rp, ga, ra = (hit_ids(mids, b, o) for b, o in ((copies, "-s"), (genes, "-s"), (rmsk, "-s"),
                                                            (genes, "-S"), (rmsk, "-S")))
    os.remove(mids)
    cat = []
    for i, (reg, _t, _b) in enumerate(asg):
        if reg != "intergenic":
            cat.append("genic (canonical)")
        else:
            cat.append(next((k for k, sset in zip(CATS[1:], (cp, gs, rp, ga, ra)) if i in sset), "unannotated"))
    # CLIPs4U placement of read sequences (sense sequence -> loci)
    c4u = collections.defaultdict(list)
    if os.path.exists(util):
        for r in pysam.AlignmentFile(util):
            if r.is_unmapped or r.is_secondary:
                continue
            seq = r.query_sequence if not r.is_reverse else r.query_sequence.translate(COMP)[::-1]
            c4u[seq].append((r.reference_name, r.reference_start, "-" if r.is_reverse else "+"))
    stats = {k: collections.defaultdict(list) for k in CATS}
    place = {k: collections.Counter() for k in CATS}
    ncalls = collections.Counter(cat)
    for (c, s, e, _n, _sc, st), k in zip(calls, cat):
        for r in star.fetch(c, s, e):
            if r.is_secondary or r.is_supplementary or r.is_unmapped or ("-" if r.is_reverse else "+") != st:
                continue
            tc, oth = mismatches(r)
            d = stats[k]
            d["len"].append(r.query_length)
            d["NM"].append(r.get_tag("NM"))
            d["NH"].append(r.get_tag("NH"))
            d["mapq"].append(r.mapping_quality)
            d["tc"].append(tc)
            d["other"].append(oth)
            seq = r.query_sequence if not r.is_reverse else r.query_sequence.translate(COMP)[::-1]
            loci = c4u.get(seq)
            if not loci:
                place[k]["not used by CLIPs4U"] += 1
            elif any(lc == c and ls_ == st and abs(lp - s) < 50 for lc, lp, ls_ in loci):
                place[k]["same locus"] += 1
            else:
                place[k]["elsewhere"] += 1
    med = lambda x: statistics.median(x) if x else float("nan")
    pct = lambda x, f: 100 * sum(map(f, x)) / len(x) if x else float("nan")
    print(f"{'category':28s} {'calls':>6s} {'reads':>7s} {'len':>4s} {'NM':>4s} {'%NM>=2':>7s} {'%NM>=3':>7s} "
          f"{'%other>=2':>9s} {'%NH>1':>6s} {'%MAPQ<55':>8s} {'T>C/read':>8s} {'oth/read':>8s}  CLIPs4U: same / elsewhere / not used")
    for k in CATS:
        d = stats[k]
        if not d["len"]:
            continue
        pl = place[k]
        n = sum(pl.values())
        print(f"{k:28s} {ncalls[k]:6d} {len(d['len']):7d} {med(d['len']):4.0f} {med(d['NM']):4.0f} "
              f"{pct(d['NM'], lambda x: x >= 2):7.1f} {pct(d['NM'], lambda x: x >= 3):7.1f} "
              f"{pct(d['other'], lambda x: x >= 2):9.1f} {pct(d['NH'], lambda x: x > 1):6.1f} "
              f"{pct(d['mapq'], lambda x: x < 55):8.1f} {statistics.mean(d['tc']):8.2f} {statistics.mean(d['other']):8.2f}  "
              f"{100 * pl['same locus'] / n:5.1f} / {100 * pl['elsewhere'] / n:5.1f} / {100 * pl['not used by CLIPs4U'] / n:5.1f}")


if __name__ == "__main__":
    main()
