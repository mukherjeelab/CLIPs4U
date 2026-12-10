#!/usr/bin/env python
"""Clusters given to the motif search (Phase 2.6).

    motif_input_bed.py --bed S_clusters_filtered.bed --clusters annot/S_clusters_annotated.tsv \
        [--exclude-small-rna] --output motif_input.bed

With ``--exclude-small-rna`` clusters annotated as tRNA / rRNA (genes, mature contigs,
45S regions, RepeatMasker rRNA copies) are left out: their sequences are fixed by the RNA
identity, would dominate the motif search and are not informative about the RBP.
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
    ap.add_argument("--output", required=True)
    args = ap.parse_args(argv)

    small = set()
    if args.exclude_small_rna:
        with open(args.clusters) as handle:
            small = {r["ClusterID"] for r in csv.DictReader(handle, delimiter="\t") if is_small_rna(r)}
    kept = dropped = 0
    with open(args.bed) as fin, open(args.output, "w") as out:
        for line in fin:
            f = line.rstrip("\n").split("\t")
            if len(f) > 3 and f[3] in small:
                dropped += 1
                continue
            out.write(line)
            kept += 1
    print(f"{kept} clusters for motif search, {dropped} tRNA/rRNA clusters left out", file=sys.stderr)
    return 0


if __name__ == "__main__":
    sys.exit(main())
