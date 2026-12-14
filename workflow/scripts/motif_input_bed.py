#!/usr/bin/env python
"""Clusters given to the motif search (Phase 2.6).

    motif_input_bed.py --bed S_clusters_filtered.bed --clusters annot/S_clusters_annotated.tsv \
        [--exclude-small-rna] [--max-clusters N] --output motif_input.bed

With ``--exclude-small-rna`` clusters annotated as tRNA / rRNA (genes, mature contigs,
45S regions, RepeatMasker rRNA copies) are left out: their sequences are fixed by the RNA
identity, would dominate the motif search and are not informative about the RBP.
With ``--max-clusters N`` (> 0) only the N clusters with most reads are kept (Phase 6: MEME
run time grows steeply with the input; ties keep the BED order).
"""

from __future__ import annotations

import argparse
import csv
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))

from small_rna_summary import is_small_rna  # noqa: E402


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--bed", required=True)
    ap.add_argument("--clusters", required=True)
    ap.add_argument("--exclude-small-rna", action="store_true")
    ap.add_argument("--max-clusters", type=int, default=0, help="keep the N clusters with most reads (0: all)")
    ap.add_argument("--output", required=True)
    args = ap.parse_args(argv)

    small = set()
    reads = {}
    with open(args.clusters) as handle:
        for r in csv.DictReader(handle, delimiter="\t"):
            if args.exclude_small_rna and is_small_rna(r):
                small.add(r["ClusterID"])
            try:
                reads[r["ClusterID"]] = float(r.get("ReadCount") or 0)
            except ValueError:
                reads[r["ClusterID"]] = 0.0
    kept, dropped = [], 0
    with open(args.bed) as fin:
        for line in fin:
            f = line.rstrip("\n").split("\t")
            if len(f) > 3 and f[3] in small:
                dropped += 1
                continue
            kept.append((f[3] if len(f) > 3 else "", line))
    capped = 0
    if args.max_clusters > 0 and len(kept) > args.max_clusters:
        order = sorted(range(len(kept)), key=lambda i: -reads.get(kept[i][0], 0.0))
        top = set(order[:args.max_clusters])
        capped = len(kept) - args.max_clusters
        kept = [k for i, k in enumerate(kept) if i in top]
    with open(args.output, "w") as out:
        out.writelines(line for _, line in kept)
    print(f"{len(kept)} clusters for motif search, {dropped} tRNA/rRNA clusters left out, "
          f"{capped} beyond --max-clusters left out", file=sys.stderr)
    return 0


if __name__ == "__main__":
    sys.exit(main())
