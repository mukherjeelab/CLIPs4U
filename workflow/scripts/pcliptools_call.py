#!/usr/bin/env python
"""Call PAR-CLIP clusters with the PCLIPtools method (see ``clips4u.pcliptools``).

Writes ``<prefix>.resulting-metrics.tsv`` (every tested read group with the upstream columns),
PARalyzer-compatible ``<prefix>.groups`` (all tested read groups) and ``<prefix>.clusters``
(FDR <= --fdr), and ``<prefix>.summary.json``.
"""

from __future__ import annotations

import argparse
import csv
import json
import os
import sys

import pysam

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "lib"))

from clips4u import pcliptools as pc  # noqa: E402


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--bam", required=True, help="coordinate-sorted, indexed BAM")
    ap.add_argument("--fasta", required=True, help="indexed genome FASTA")
    ap.add_argument("--out-prefix", required=True)
    ap.add_argument("--min-depth", type=int, default=3)
    ap.add_argument("--min-width", type=int, default=11)
    ap.add_argument("--max-width", type=int, default=50)
    ap.add_argument("--min-mapq", type=int, default=55)
    ap.add_argument("--min-baseq", type=int, default=20)
    ap.add_argument("--conversion", default="T>C")
    ap.add_argument("--fdr", type=float, default=0.05)
    a = ap.parse_args(argv)
    params = pc.Params(min_depth=a.min_depth, min_width=a.min_width, max_width=a.max_width,
                       min_mapq=a.min_mapq, min_baseq=a.min_baseq, conversion=a.conversion, fdr=a.fdr)

    with pysam.AlignmentFile(a.bam, "rb") as bam, pysam.FastaFile(a.fasta) as fasta:
        windows, result, rate = pc.call(bam, fasta, params)
    windows.sort(key=lambda w: (w.chrom, w.start, w.strand))
    clusters = [w for w in windows if w.fdr <= params.fdr]

    with open(a.out_prefix + ".resulting-metrics.tsv", "w", newline="") as fh:
        out = csv.writer(fh, delimiter="\t", lineterminator="\n")
        out.writerow(pc.STAT_COLUMNS)
        out.writerows(pc.stat_row(w) for w in windows)
    with open(a.out_prefix + ".groups", "w", newline="") as fh:
        out = csv.writer(fh, lineterminator="\n")
        out.writerow(pc.GROUP_COLUMNS)
        out.writerows(pc.group_row(w) for w in windows)
    with open(a.out_prefix + ".clusters", "w", newline="") as fh:
        out = csv.writer(fh, lineterminator="\n")
        out.writerow(pc.CLUSTER_COLUMNS)
        out.writerows(pc.cluster_row(w) for w in clusters)
    _, source = pc.error_rate(result)
    summary = {
        "params": vars(params),
        "total_depth": result.total_depth,
        "total_conversion": result.total_conversion,
        "total_others": result.total_others,
        "error_rate_nonT2C_genome": result.genome_error_rate,
        "error_rate_T2C": result.total_conversion / result.total_depth if result.total_depth else 0.0,
        "error_rate_used": rate,
        "error_rate_source": source,
        "read_groups_tested": len(windows),
        "clusters": len(clusters),
    }
    with open(a.out_prefix + ".summary.json", "w") as fh:
        json.dump(summary, fh, indent=2)
    print(json.dumps(summary, indent=2))


if __name__ == "__main__":
    main()
