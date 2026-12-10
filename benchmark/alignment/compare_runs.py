#!/usr/bin/env python
"""Compare finished workflow runs of one sample (alignment variants) against a reference run.

    compare_runs.py --sample ZFP36 --ref run_dir_a run_dir_b ...

Per run: aligned / suppressed reads, clusters (all, conversion specificity > cutoff), protein-coding
genes and 3'UTR clusters (overlap with the reference run: shared / new / lost), T>C events, top MEME motifs.
"""
import argparse
import csv
import os
import re


def read_stats(d, sample):
    """(kept, suppressed as multimappers); bowtie -m suppression is read from the bowtie log."""
    sel = os.path.join(d, "logs", "align_select", f"{sample}.tsv")
    log = os.path.join(d, "logs", "bowtie_ali", f"{sample}.err")
    bowtie_supp = 0
    if os.path.exists(log):
        err = open(log).read()
        num = lambda pat: int(re.search(pat + r"[^:]*: (\d+)", err).group(1)) if re.search(pat, err) else 0
        bowtie_supp = num("suppressed")
        if not os.path.exists(sel):  # legacy bowtie: "at least one alignment" includes -m suppressed reads
            return num("at least one alignment") - bowtie_supp, bowtie_supp
    st = dict(line.rstrip("\n").split("\t") for line in open(sel))
    return int(st.get("aligned", 0)), int(st.get("suppressed_multimapper", 0)) + bowtie_supp


def clusters(d, sample, cutoff):
    rows = list(csv.DictReader(open(os.path.join(d, "annot", f"{sample}_clusters_annotated.tsv")), delimiter="\t"))
    filt = [r for r in rows if float(r["conversion_specificity"] or 0) > cutoff]
    pc = {r["gene_name"] for r in filt if r["gene_type"] == "protein_coding"}
    utr = {(r["chromosome"], r["strand"], int(r["start"]) // 50) for r in filt if r["mRNA_region"] == "threeUTRs"}
    return rows, filt, pc, utr


def events(d, sample):
    rows = csv.DictReader(open(os.path.join(d, "stats", f"{sample}_clusters_conv_stats.tsv")), delimiter="\t")
    return sum(int(r["ConversionEventCount"]) for r in rows)


def motifs(d, sample, n=3):
    p = os.path.join(d, "motif_enrichment", f"{sample}_motif_enr", "meme.txt")
    if not os.path.exists(p):
        return ""
    out = []
    for line in open(p):
        if line.startswith("MOTIF"):
            f = line.split()
            out.append(f"{f[1]} ({f[-1]})")
    return "; ".join(out[:n])


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--sample", required=True)
    ap.add_argument("--ref", required=True)
    ap.add_argument("--cutoff", type=float, default=0.6)
    ap.add_argument("runs", nargs="+")
    a = ap.parse_args()
    _, _, ref_pc, ref_utr = clusters(a.ref, a.sample, a.cutoff)
    print("run\taligned\tsuppressed\tclusters\tfiltered\tpc_genes(shared/new/lost)\tutr_clusters(shared/new/lost)\tTC_events\tmotifs")
    norm = lambda x: os.path.normpath(os.path.abspath(x))
    for d in [a.ref] + [r for r in a.runs if norm(r) != norm(a.ref)]:
        try:
            al, sup = read_stats(d, a.sample)
            rows, filt, pc, utr = clusters(d, a.sample, a.cutoff)
        except FileNotFoundError as e:
            print(f"{os.path.basename(d)}\tnot finished ({e.filename})")
            continue
        print("\t".join(map(str, [os.path.basename(d.rstrip('/')), al, sup, len(rows), len(filt),
                                  f"{len(pc)} ({len(pc & ref_pc)}/{len(pc - ref_pc)}/{len(ref_pc - pc)})",
                                  f"{len(utr)} ({len(utr & ref_utr)}/{len(utr - ref_utr)}/{len(ref_utr - utr)})",
                                  events(d, a.sample), motifs(d, a.sample)])))


if __name__ == "__main__":
    main()
