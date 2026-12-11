#!/usr/bin/env python
"""Reduce aligner output to one alignment per read for PARalyzer (Phase 3).

    bowtie2 -k 21 ... | select_alignments.py --max-mismatches 1 --max-multimappers 10 \
        --report-limit 21 --stats logs/align_select/S.tsv > selected.sam

Reads SAM from ``--input`` (default stdin; all records of a read must be consecutive, as written by
the aligners) and writes SAM with only the kept, mapped alignments. See ``clips4u.alnselect`` for
the rules (soft clips, gaps, mismatch limit, conversion-aware counting, best stratum, multimappers).
"""

from __future__ import annotations

import argparse
import os
import sys
from collections import Counter

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "lib"))

from clips4u.alnselect import (SOFT_CLIP_POLICIES, Policy, grouped, parse_length_budget, select,  # noqa: E402
                               write_stats)


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--input", default="-")
    ap.add_argument("--output", default="-")
    ap.add_argument("--stats", required=True)
    ap.add_argument("--max-mismatches", type=int, default=1,
                    help="mismatches (conversion-aware: non-conversion mismatches) per alignment")
    ap.add_argument("--max-multimappers", type=int, default=10)
    ap.add_argument("--report-limit", type=int, default=0,
                    help="alignments per read requested from the aligner (-k); reads that reach it are suppressed")
    ap.add_argument("--soft-clips", choices=SOFT_CLIP_POLICIES, default="reject")
    ap.add_argument("--allow-indels", action="store_true")
    ap.add_argument("--min-aligned-length", type=int, default=15)
    ap.add_argument("--conversion", help="conversion-aware mode, e.g. T>C")
    ap.add_argument("--max-conversions", type=int, default=0)
    ap.add_argument("--length-budget", default="",
                    help="min_length:max_mismatches pairs, e.g. 15:0,20:2,26:3 (mismatches incl. conversions)")
    ap.add_argument("--best-first", action="store_true",
                    help="the aligner lists hits best-first by total mismatches (bowtie --best)")
    ap.add_argument("--prefer-prefix", default=None,
                    help="among the best alignments keep only those on references with this name prefix, if any "
                         "(extended-reference contigs: ext_)")
    args = ap.parse_args(argv)

    import pysam

    policy = Policy(max_mismatches=args.max_mismatches, max_multimappers=args.max_multimappers,
                    soft_clips=args.soft_clips, allow_indels=args.allow_indels,
                    min_aligned_length=args.min_aligned_length, conversion=args.conversion,
                    max_conversions=args.max_conversions, report_limit=args.report_limit,
                    best_first=args.best_first, length_budget=parse_length_budget(args.length_budget),
                    prefer_prefix=args.prefer_prefix)
    stats = Counter()
    with pysam.AlignmentFile(args.input, "r") as inp, \
            pysam.AlignmentFile(args.output, "wh", template=inp) as out:
        for group in grouped(inp):
            keep = select(group, policy, stats)
            if keep is not None:
                out.write(keep)
    write_stats(stats, args.stats)
    print(f"{stats['reads']} reads: {stats['aligned']} aligned, {stats['unaligned']} unaligned, "
          f"{stats['suppressed_multimapper']} suppressed (multimappers), {stats['rejected']} rejected",
          file=sys.stderr)
    return 0


if __name__ == "__main__":
    sys.exit(main())
