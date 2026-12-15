#!/usr/bin/env python
"""Expand a CLIPs4U alignment of collapsed reads into one alignment per original read (Phase 6 benchmark).

CLIPs4U aligns collapsed reads named ``Read<rank>-<count>``. PARalyzer and the PCLIPtools port use the
count; callers that count alignments (wavClusteR, CLIPper) need every copy. Input is the alignment set
PARalyzer gets (``pcliptools/<sample>.input.bam``: soft clipping already rejected / hard-clipped, MD
recomputed). Only primary mapped alignments are kept (one per read, as PARalyzer), so the expanded BAM has
exactly the reads PARalyzer clustered. Coordinate order is preserved.

    python expand_collapsed_bam.py <in.bam> <out.bam> [--min-mapq 0]
"""
import argparse
import re

import pysam

COUNT = re.compile(r"-(\d+)$")


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("bam")
    ap.add_argument("out")
    ap.add_argument("--min-mapq", type=int, default=0)
    a = ap.parse_args()
    n_in = n_out = 0
    with pysam.AlignmentFile(a.bam) as fin, pysam.AlignmentFile(a.out, "wb", template=fin) as fout:
        for r in fin:
            if r.is_unmapped or r.is_secondary or r.is_supplementary or r.mapping_quality < a.min_mapq:
                continue
            m = COUNT.search(r.query_name)
            n = int(m.group(1)) if m else 1
            name = r.query_name
            n_in += 1
            for i in range(n):
                r.query_name = f"{name}_{i}"
                fout.write(r)
            n_out += n
    pysam.index(a.out)
    print(f"expand_collapsed_bam: {n_in} alignments -> {n_out} reads")


if __name__ == "__main__":
    main()
