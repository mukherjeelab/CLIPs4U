#!/usr/bin/env python
"""Compare PARalyzer and PCLIPtools clusters of a ``peak_caller: both`` run (Phase 5.5).

Per caller: clusters, protein-coding genes, 3'UTR clusters, gene-type mix, cluster width, and the
fraction of clusters (extended by ``--flank`` nt) containing a k-mer (e.g. the ARE ``TATTTAT`` for ZFP36,
``TTTT`` 3' ends for La/SSB), plus the consensus overlap (``called_by``).
"""

from __future__ import annotations

import argparse
import csv
import json
import os
from collections import Counter

import pysam

COMP = str.maketrans("ACGTN", "TGCAN")


def read_tsv(path):
    with open(path, newline="") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def seq_of(fasta, r, flank, shift=0):
    start = max(0, int(r["start"]) - 1 - flank + shift)
    end = max(start, int(r["end"]) + flank + shift)
    s = fasta.fetch(r["chromosome"], start, end).upper()
    return s.translate(COMP)[::-1] if r["strand"] == "-" else s


def summarize(rows, fasta, kmers, flank):
    pc = [r for r in rows if r["gene_type"] == "protein_coding"]
    widths = sorted(int(r["end"]) - int(r["start"]) + 1 for r in rows)
    out = {
        "clusters": len(rows),
        "pc_genes": len({r["gene_name"] for r in pc}),
        "pc_clusters": len(pc),
        "utr3_clusters": sum(r.get("mRNA_region") == "threeUTRs" for r in pc),
        "median_width": widths[len(widths) // 2] if widths else 0,
        "gene_types": dict(Counter(r["gene_type"] or "unannotated" for r in rows).most_common(8)),
    }
    for k in kmers:
        hits = sum(k in seq_of(fasta, r, flank) for r in rows)
        out[f"with_{k}"] = round(hits / len(rows), 3) if rows else 0.0
        # local background: same windows 300 nt downstream in transcript orientation
        bg = sum(k in seq_of(fasta, r, flank, 300 if r["strand"] == "+" else -300) for r in rows)
        out[f"with_{k}_shifted300"] = round(bg / len(rows), 3) if rows else 0.0
    return out


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--work", required=True)
    ap.add_argument("--sample", required=True)
    ap.add_argument("--kmers", default="TATTTAT,ATTTA")
    ap.add_argument("--flank", type=int, default=10)
    a = ap.parse_args(argv)
    cfg = json.load(open(os.path.join(a.work, "final_config.json")))
    fasta = pysam.FastaFile(cfg["resources"]["ref_fasta"])
    kmers = a.kmers.split(",")
    annot = os.path.join(a.work, "annot")
    par = read_tsv(os.path.join(annot, f"{a.sample}_clusters_annotated.tsv"))
    pcl = read_tsv(os.path.join(annot, f"{a.sample}_pcliptools_clusters_annotated.tsv"))
    cons = read_tsv(os.path.join(annot, f"{a.sample}_consensus_clusters.tsv"))
    res = {"paralyzer": summarize(par, fasta, kmers, a.flank), "pcliptools": summarize(pcl, fasta, kmers, a.flank)}
    for called in ("both", "paralyzer", "pcliptools"):
        sub = [r for r in cons if r["called_by"] == called]
        res[f"consensus_{called}"] = summarize(sub, fasta, kmers, a.flank)
    pg = {k: {r["gene_name"] for r in rows if r["gene_type"] == "protein_coding"} for k, rows in (("p", par), ("c", pcl))}
    res["pc_genes_shared_paralyzer_only_pcliptools_only"] = [len(pg["p"] & pg["c"]), len(pg["p"] - pg["c"]),
                                                             len(pg["c"] - pg["p"])]
    summary = json.load(open(os.path.join(a.work, "pcliptools", f"{a.sample}.summary.json")))
    res["pcliptools_error_rate"] = {k: summary[k] for k in ("error_rate_nonT2C_genome", "error_rate_T2C",
                                                             "error_rate_used", "error_rate_source",
                                                             "read_groups_tested", "clusters")}
    print(json.dumps(res, indent=2))


if __name__ == "__main__":
    main()
