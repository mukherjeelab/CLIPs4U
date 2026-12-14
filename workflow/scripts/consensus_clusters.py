#!/usr/bin/env python
"""Consensus of PARalyzer and PCLIPtools clusters (``peak_caller: both``).

Clusters of both callers on the same chromosome and strand that overlap by at least one nucleotide
(directly or through a chain of overlapping clusters) form one consensus cluster. Each consensus
cluster is tagged ``both``, ``paralyzer`` or ``pcliptools`` and carries both callers' statistics:
PARalyzer read count and conversion specificity, PCLIPtools T>C / non-T>C counts, Poisson p-value and
FDR (best member). Annotation is taken from the PARalyzer member with most reads, otherwise from the
PCLIPtools member with the lowest FDR.

Output: a table (1-based inclusive coordinates, as the annotated cluster tables) and a BED6 of the
``both`` clusters (score: number of member clusters).
"""

from __future__ import annotations

import argparse
import csv
import sys
from collections import defaultdict

ANNOT_COLUMNS = ["gene_id", "gene_type", "gene_name", "mRNA_region", "repeat_type"]
COLUMNS = (["chromosome", "start", "end", "strand", "consensus_id", "called_by", "n_paralyzer", "n_pcliptools"]
           + ANNOT_COLUMNS
           + ["paralyzer_ids", "paralyzer_read_count", "paralyzer_conversion_specificity",
              "pcliptools_ids", "pcliptools_read_count", "pcliptools_count_T2C", "pcliptools_count_nonT2C",
              "pcliptools_total_coverage", "pcliptools_p_value", "pcliptools_FDR",
              "pcliptools_conversion_specificity"])


def read_tsv(path):
    with open(path, newline="") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def _float(x, default=float("nan")):
    try:
        return float(x)
    except (TypeError, ValueError):
        return default


def components(intervals):
    """Group ``(start, end, payload)`` intervals (1-based inclusive) of one chromosome / strand into
    chains of overlapping intervals."""
    out = []
    for start, end, payload in sorted(intervals, key=lambda t: (t[0], t[1])):
        if out and start <= out[-1][1]:
            out[-1][1] = max(out[-1][1], end)
            out[-1][2].append(payload)
        else:
            out.append([start, end, [payload]])
    return out


def consensus(paralyzer_rows, pcliptools_rows, pcliptools_stats):
    stats = {r["group_name"]: r for r in pcliptools_stats}
    by_key = defaultdict(list)
    for r in paralyzer_rows:
        by_key[(r["chromosome"], r["strand"])].append((int(r["start"]), int(r["end"]), ("paralyzer", r)))
    for r in pcliptools_rows:
        by_key[(r["chromosome"], r["strand"])].append((int(r["start"]), int(r["end"]), ("pcliptools", r)))
    rows = []
    for (chrom, strand), intervals in by_key.items():
        for start, end, members in components(intervals):
            par = [r for kind, r in members if kind == "paralyzer"]
            pcl = [r for kind, r in members if kind == "pcliptools"]
            pst = [stats.get(r["ClusterID"], {}) for r in pcl]
            called = "both" if par and pcl else ("paralyzer" if par else "pcliptools")
            if par:
                ann = max(par, key=lambda r: _float(r["ReadCount"], 0))
            else:
                ann = pcl[min(range(len(pcl)), key=lambda i: _float(pst[i].get("FDR"), 1.0))]
            best = min(range(len(pcl)), key=lambda i: _float(pst[i].get("FDR"), 1.0)) if pcl else None
            row = {
                "chromosome": chrom, "start": start, "end": end, "strand": strand, "called_by": called,
                "n_paralyzer": len(par), "n_pcliptools": len(pcl),
                **{c: ann.get(c, "") for c in ANNOT_COLUMNS},
                "paralyzer_ids": ",".join(r["ClusterID"] for r in par),
                "paralyzer_read_count": sum(int(_float(r["ReadCount"], 0)) for r in par) if par else "",
                "paralyzer_conversion_specificity": (max(_float(r["conversion_specificity"]) for r in par)
                                                     if par else ""),
                "pcliptools_ids": ",".join(r["ClusterID"] for r in pcl),
                "pcliptools_read_count": sum(int(_float(r["ReadCount"], 0)) for r in pcl) if pcl else "",
                "pcliptools_count_T2C": sum(int(_float(s.get("count_T2C"), 0)) for s in pst) if pcl else "",
                "pcliptools_count_nonT2C": sum(int(_float(s.get("count_nonT2C"), 0)) for s in pst) if pcl else "",
                "pcliptools_total_coverage": (sum(int(_float(s.get("total_coverage"), 0)) for s in pst)
                                              if pcl else ""),
                "pcliptools_p_value": pst[best].get("pois_test", "") if pcl else "",
                "pcliptools_FDR": pst[best].get("FDR", "") if pcl else "",
                "pcliptools_conversion_specificity": (max(_float(r["conversion_specificity"]) for r in pcl)
                                                      if pcl else ""),
            }
            rows.append(row)
    rows.sort(key=lambda r: (r["chromosome"], r["start"], r["strand"]))
    for i, r in enumerate(rows, 1):
        r["consensus_id"] = f"C{i}"
    return rows


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--paralyzer", required=True, help="annot/<sample>_clusters_annotated.tsv")
    ap.add_argument("--pcliptools", required=True, help="annot/<sample>_pcliptools_clusters_annotated.tsv")
    ap.add_argument("--pcliptools-stats", required=True, help="pcliptools/<sample>.resulting-metrics.tsv")
    ap.add_argument("--out", required=True)
    ap.add_argument("--bed", required=True, help="BED6 of the clusters called by both")
    a = ap.parse_args(argv)
    rows = consensus(read_tsv(a.paralyzer), read_tsv(a.pcliptools), read_tsv(a.pcliptools_stats))
    with open(a.out, "w", newline="") as fh:
        out = csv.DictWriter(fh, fieldnames=COLUMNS, delimiter="\t", lineterminator="\n")
        out.writeheader()
        out.writerows(rows)
    with open(a.bed, "w") as fh:
        for r in rows:
            if r["called_by"] == "both":
                fh.write(f"{r['chromosome']}\t{r['start'] - 1}\t{r['end']}\t{r['consensus_id']}\t"
                         f"{r['n_paralyzer'] + r['n_pcliptools']}\t{r['strand']}\n")
    counts = defaultdict(int)
    for r in rows:
        counts[r["called_by"]] += 1
    print("consensus clusters:", dict(counts), file=sys.stderr)


if __name__ == "__main__":
    main()
