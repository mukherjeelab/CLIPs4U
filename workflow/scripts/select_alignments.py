#!/usr/bin/env python
"""Reduce aligner output to one alignment per read for PARalyzer (Phase 3).

    bowtie2 -k 21 ... | select_alignments.py --max-mismatches 1 --max-multimappers 10 \
        --report-limit 21 --stats logs/align_select/S.tsv > selected.sam

Reads SAM text from ``--input`` (default stdin; all records of a read must be consecutive, as written by
the aligners; ``--threads N`` spreads batches of reads over N processes, output order is kept) and writes SAM with only the kept, mapped alignments. See ``clips4u.alnselect`` for
the rules (soft clips, gaps, mismatch limit, conversion-aware counting, best stratum, multimappers).
"""

from __future__ import annotations

import argparse
import itertools
import os
import sys
from collections import Counter

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "lib"))

from clips4u.alnselect import (SOFT_CLIP_POLICIES, Policy, TextRecord, parse_length_budget, select,  # noqa: E402
                               write_stats)


_WORKER = {}


def _init_worker(header_text, policy):
    import pysam
    _WORKER["header"] = pysam.AlignmentHeader.from_text(header_text)
    _WORKER["policy"] = policy


def _process(batch):
    """Select from a batch of reads (lists of SAM lines); returns (output lines, stats)."""
    import pysam
    header, policy = _WORKER["header"], _WORKER["policy"]
    stats = Counter()
    out = []
    for lines in batch:
        recs = [TextRecord.parse(line) or pysam.AlignedSegment.fromstring(line, header) for line in lines]
        group = [r for r in recs if not r.is_supplementary]
        if not group:
            continue
        keep = select(group, policy, stats)
        if keep is not None:
            if isinstance(keep, TextRecord):
                keep = keep.to_segment(header)
            out.append(keep.to_string())
    return out, stats


def _batches(lines, size):
    """Consecutive lines grouped by read name, in batches of ``size`` reads."""
    batch, group, name = [], [], None
    for line in lines:
        qname = line.split("\t", 1)[0]
        if qname != name and group:
            batch.append(group)
            group = []
            if len(batch) >= size:
                yield batch
                batch = []
        name = qname
        group.append(line.rstrip("\n"))
    if group:
        batch.append(group)
    if batch:
        yield batch


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--input", default="-")
    ap.add_argument("--output", default="-")
    ap.add_argument("--stats", required=True)
    ap.add_argument("--threads", type=int, default=1, help="worker processes")
    ap.add_argument("--batch-size", type=int, default=2000, help="reads per work unit")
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
    ap.add_argument("--prefer-slack", type=int, default=0,
                    help="with --prefer-prefix: a preferred hit with up to this many more mismatches than the best "
                         "hits still wins")
    args = ap.parse_args(argv)

    policy = Policy(max_mismatches=args.max_mismatches, max_multimappers=args.max_multimappers,
                    soft_clips=args.soft_clips, allow_indels=args.allow_indels,
                    min_aligned_length=args.min_aligned_length, conversion=args.conversion,
                    max_conversions=args.max_conversions, report_limit=args.report_limit,
                    best_first=args.best_first, length_budget=parse_length_budget(args.length_budget),
                    prefer_prefix=args.prefer_prefix, prefer_slack=args.prefer_slack)
    inp = sys.stdin if args.input == "-" else open(args.input)
    out = sys.stdout if args.output == "-" else open(args.output, "w")
    header = []
    first = None
    for line in inp:
        if line.startswith("@"):
            header.append(line)
        else:
            first = line
            break
    header_text = "".join(header)
    out.write(header_text)
    lines = itertools.chain([first], inp) if first is not None else iter(())
    stats = Counter()
    batches = _batches(lines, args.batch_size)
    if args.threads > 1:
        import multiprocessing as mp
        with mp.get_context("fork").Pool(args.threads, _init_worker, (header_text, policy)) as pool:
            for kept, st in pool.imap(_process, batches, chunksize=1):
                if kept:
                    out.write("\n".join(kept) + "\n")
                stats.update(st)
    else:
        _init_worker(header_text, policy)
        for batch in batches:
            kept, st = _process(batch)
            if kept:
                out.write("\n".join(kept) + "\n")
            stats.update(st)
    out.flush()
    write_stats(stats, args.stats)
    print(f"{stats['reads']} reads: {stats['aligned']} aligned, {stats['unaligned']} unaligned, "
          f"{stats['suppressed_multimapper']} suppressed (multimappers), {stats['rejected']} rejected",
          file=sys.stderr)
    return 0


if __name__ == "__main__":
    sys.exit(main())
