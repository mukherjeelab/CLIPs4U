#!/usr/bin/env python
"""Phase 6 evaluation of the standardised call sets of one benchmark dataset (env: clips4u-bench).

    python benchmark/evaluate_calls.py <bench_dir>/<dataset> [--variant full] [--top 1000]

Reads <dataset>/<variant>/calls/<caller>/<sample>.bed (written by run_benchmark.py) and writes
<dataset>/<variant>/evaluation.tsv and evaluation_overlap.tsv:
  * calls, median width
  * region of the call midpoint (strand-specific; priority small-RNA contig > CDS > 3'UTR > 5'UTR >
    ncRNA exon > intron > intergenic) on Ensembl-canonical GENCODE v50 transcripts
  * known motif (benchmark/datasets/known_motifs.tsv): share of calls with the motif in the call window
    (call widened to >= --window nt around its centre, sense strand) vs the same windows shifted
    +-200 nt (local background); enrichment = share / background share. For callers with a usable
    score also on the top --top calls.
  * pairwise overlap: share of caller A's calls overlapped by caller B's (same strand)
"""
import argparse
import collections
import csv
import gzip
import os
import re
import statistics
import subprocess
import sys

import pysam

REPO = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
RES = os.path.join(REPO, "resources", "GRCh38_gencode_50")
FASTA = os.path.join(RES, "ext_all_none", "genome.fa")
GTF = os.path.join(RES, "annotation.gtf")
PRIORITY = ["small_RNA_contig", "CDS", "3UTR", "5UTR", "ncRNA_exon", "intron", "intergenic"]
# score direction per caller (None: no usable score)
SCORE = {"clips4u_paralyzer": "high", "clips4u_pcliptools": "high", "clips4u_consensus": None,
         "pcliptools_upstream": "low", "wavclusterr": None, "clipper": "low"}
COMP = str.maketrans("ACGTN", "TGCAN")


def build_regions(gtf, out):
    """BED6 of canonical-transcript regions: name = region|gene_type|gene_name."""
    tx = {}
    attr = re.compile(r'(\S+) "([^"]*)"')
    with open(gtf) as fh:
        for ln in fh:
            if ln.startswith("#") or "Ensembl_canonical" not in ln:
                continue
            f = ln.rstrip("\n").split("\t")
            if f[2] not in ("exon", "CDS"):
                continue
            a = dict(attr.findall(f[8]))
            t = tx.setdefault(a["transcript_id"], {"chrom": f[0], "strand": f[6], "gtype": a.get("gene_type", "."),
                                                    "name": a.get("gene_name", "."), "exon": [], "CDS": []})
            t[f[2]].append((int(f[3]) - 1, int(f[4])))
    rows = []
    for t in tx.values():
        ex = sorted(t["exon"])
        lab = f"{t['gtype']}|{t['name']}"
        for (s1, e1), (s2, _) in zip(ex, ex[1:]):
            if s2 > e1:
                rows.append((t["chrom"], e1, s2, "intron|" + lab, t["strand"]))
        if t["CDS"]:
            cs, ce = min(c[0] for c in t["CDS"]), max(c[1] for c in t["CDS"])
            for s, e in t["CDS"]:
                rows.append((t["chrom"], s, e, "CDS|" + lab, t["strand"]))
            for s, e in ex:
                left, right = (s, min(e, cs)), (max(s, ce), e)
                up, down = ("5UTR", "3UTR") if t["strand"] == "+" else ("3UTR", "5UTR")
                if left[1] > left[0]:
                    rows.append((t["chrom"], left[0], left[1], f"{up}|" + lab, t["strand"]))
                if right[1] > right[0]:
                    rows.append((t["chrom"], right[0], right[1], f"{down}|" + lab, t["strand"]))
        else:
            for s, e in ex:
                rows.append((t["chrom"], s, e, "ncRNA_exon|" + lab, t["strand"]))
    rows.sort()
    with gzip.open(out, "wt") as fh:
        for c, s, e, n, st in rows:
            fh.write(f"{c}\t{s}\t{e}\t{n}\t0\t{st}\n")


def read_bed(path):
    out = []
    with open(path) as fh:
        for ln in fh:
            f = ln.rstrip("\n").split("\t")
            if len(f) >= 6:
                score = float(f[4]) if f[4] not in ("", ".") else 0.0
                out.append((f[0], int(f[1]), int(f[2]), f[3], score, f[5]))
    return out


def regions_of(calls, regions_bed, tmp):
    with open(tmp, "w") as fh:
        for i, (c, s, e, _, _, st) in enumerate(calls):
            m = (s + e) // 2
            fh.write(f"{c}\t{m}\t{m + 1}\t{i}\t0\t{st}\n")
    res = ["intergenic"] * len(calls)
    for i, (c, *_r) in enumerate(calls):
        if c.startswith("ext_"):
            res[i] = "small_RNA_contig"
    p = subprocess.run(f"bedtools intersect -s -wa -wb -a {tmp} -b {regions_bed}", shell=True,
                       capture_output=True, text=True, check=True)
    rank = {r: k for k, r in enumerate(PRIORITY)}
    for ln in p.stdout.splitlines():
        f = ln.split("\t")
        i, reg = int(f[3]), f[9].split("|")[0]
        if rank[reg] < rank[res[i]]:
            res[i] = reg
    os.remove(tmp)
    return res


def window_seq(fa, lens, c, s, e, st, width, shift=0):
    mid = (s + e) // 2
    half = max(width, e - s) // 2
    a, b = mid - half + shift, mid + half + shift
    if c not in lens or a < 0 or b > lens[c]:
        return None
    seq = fa.fetch(c, a, b).upper()
    return seq.translate(COMP)[::-1] if st == "-" else seq


def motif_stats(calls, fa, lens, rx, width):
    hit = bg = nbg = n = 0
    for c, s, e, _, _, st in calls:
        w = window_seq(fa, lens, c, s, e, st, width)
        if w is None:
            continue
        n += 1
        hit += bool(rx.search(w))
        for sh in (-200, 200):
            b = window_seq(fa, lens, c, s, e, st, width, sh)
            if b is not None:
                nbg += 1
                bg += bool(rx.search(b))
    fr = hit / n if n else float("nan")
    fb = bg / nbg if nbg else float("nan")
    return fr, fb, (fr / fb if fb else float("nan"))


def top(calls, direction, n):
    if direction is None:
        return None
    return sorted(calls, key=lambda r: r[4], reverse=(direction == "high"))[:n]


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("dataset_dir")
    ap.add_argument("--variant", default="full")
    ap.add_argument("--top", type=int, default=1000)
    ap.add_argument("--window", type=int, default=30)
    ap.add_argument("--annot-dir", default="/DATA/CLIPs4U_runs/bench/_annot")
    a = ap.parse_args()
    os.makedirs(a.annot_dir, exist_ok=True)
    regions = os.path.join(a.annot_dir, "regions_gencode50_canonical.bed.gz")
    if not os.path.exists(regions):
        print("building region annotation ...", file=sys.stderr)
        build_regions(GTF, regions)
    ds = os.path.basename(os.path.normpath(a.dataset_dir))
    vdir = os.path.join(a.dataset_dir, a.variant)
    samples = {r["sample"]: r for r in csv.DictReader(open(os.path.join(a.dataset_dir, "samples.tsv")), delimiter="\t")}
    motifs = {r["rbp"]: r for r in csv.DictReader(open(os.path.join(REPO, "benchmark", "datasets", "known_motifs.tsv")),
                                                    delimiter="\t")}
    fa = pysam.FastaFile(FASTA)
    lens = dict(zip(fa.references, fa.lengths))
    callers = sorted(os.listdir(os.path.join(vdir, "calls")))
    rows, overlap = [], []
    for s, info in samples.items():
        m = motifs.get(info["rbp"])
        rx = re.compile(m["motif_regex"]) if m else None
        sets = {}
        for caller in callers:
            bed = os.path.join(vdir, "calls", caller, f"{s}.bed")
            if not os.path.exists(bed):
                continue
            calls = read_bed(bed)
            sets[caller] = bed
            reg = collections.Counter(regions_of(calls, regions, os.path.join(vdir, f".mid_{caller}_{s}.bed")))
            row = {"dataset": ds, "variant": a.variant, "sample": s, "rbp": info["rbp"], "role": info["role"],
                   "caller": caller, "calls": len(calls),
                   "median_width": statistics.median(e - b for _, b, e, *_x in calls) if calls else 0}
            for r in PRIORITY:
                row[f"pct_{r}"] = round(100 * reg[r] / len(calls), 1) if calls else 0
            row["motif"] = m["motif_name"] if m else ""
            for tag, sub in (("all", calls), (f"top{a.top}", top(calls, SCORE.get(caller), a.top))):
                if rx and sub:
                    fr, fb, enr = motif_stats(sub, fa, lens, rx, a.window)
                    row.update({f"motif_{tag}": round(100 * fr, 1), f"motif_bg_{tag}": round(100 * fb, 1),
                                f"motif_enr_{tag}": round(enr, 2)})
                else:
                    row.update({f"motif_{tag}": "", f"motif_bg_{tag}": "", f"motif_enr_{tag}": ""})
            rows.append(row)
        for x in sets:
            nx = len(read_bed(sets[x]))
            for y in sets:
                if x == y or not nx:
                    continue
                k = int(subprocess.run(f"bedtools intersect -s -u -a {sets[x]} -b {sets[y]} | wc -l", shell=True,
                                       capture_output=True, text=True).stdout)
                overlap.append({"sample": s, "caller": x, "overlapped_by": y, "calls": nx, "pct": round(100 * k / nx, 1)})
    for name, data in (("evaluation.tsv", rows), ("evaluation_overlap.tsv", overlap)):
        if data:
            with open(os.path.join(vdir, name), "w") as fh:
                w = csv.DictWriter(fh, fieldnames=list(data[0]), delimiter="\t")
                w.writeheader()
                w.writerows(data)
    cols = ["sample", "caller", "calls", "median_width", "pct_3UTR", "pct_CDS", "pct_intron", "pct_ncRNA_exon",
            "pct_small_RNA_contig", "motif_all", "motif_bg_all", "motif_enr_all", f"motif_top{a.top}",
            f"motif_enr_top{a.top}"]
    print("\t".join(cols))
    for r in rows:
        print("\t".join(str(r.get(c, "")) for c in cols))


if __name__ == "__main__":
    main()
