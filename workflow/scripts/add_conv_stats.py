#!/usr/bin/env python
"""Add mismatch / conversion statistics to PARalyzer groups and clusters.

For every PARalyzer group the script reports, in transcript orientation, how
often each reference base (A, C, G, T) is read as each base or as a deletion.
For every cluster it reports the number of non-conversion mismatches and the
conversion specificity::

    conversion_specificity = log2(ConversionEventCount / max(NonConversionMismatches, 1))

Re-implementation of the previous pysamstats based script with identical
counting rules (reads that are unmapped, secondary, QC-failed or duplicates
are ignored, no base-quality filter, reference bases are upper-cased) but:

* the BAM/FASTA files are opened once per worker instead of once per line,
* there is no hidden 8000x depth cap (pysamstats' default ``max_depth``),
* columns are addressed by name instead of position,
* output paths are explicit arguments,
* no dependency on the unmaintained ``pysamstats`` package.

PARalyzer reports 1-based, inclusive coordinates (``ClusterSequence`` equals
the genome at ``[start, end]``, 1-based). The previous script treated them as
0-based half-open, which shifted every window one base upstream (one base
outside the cluster was counted, the last cluster base was missed). This is
fixed via :func:`paralyzer_interval`; the counting functions themselves take
0-based half-open coordinates.
"""

from __future__ import annotations

import argparse
import csv
import math
import sys
from concurrent.futures import ProcessPoolExecutor

import pysam

BASES = "ACGT"
COMPLEMENT = {"A": "T", "C": "G", "G": "C", "T": "A", "N": "N"}
SKIP_FLAGS = 0x4 | 0x100 | 0x200 | 0x400  # unmapped, secondary, qcfail, duplicate
MAX_DEPTH = 100_000_000

GROUP_STAT_COLUMNS = [
    f"{ref}_{obs}"
    for ref in BASES
    for obs in ["match"] + [b for b in BASES if b != ref] + ["del"]
]

_bam = None
_fasta = None


def _init_worker(bam_path: str, fasta_path: str) -> None:
    global _bam, _fasta
    _bam = pysam.AlignmentFile(bam_path, "rb")
    _fasta = pysam.FastaFile(fasta_path)


def iter_columns(bam, fasta, chrom: str, start: int, end: int, strand: str):
    """Yield ``(ref_base, observed_bases)`` per position, in transcript orientation.

    ``observed_bases`` is a list of single letters (``A``, ``C``, ``G``, ``T``,
    ``N``) or ``"del"`` for reads on the same strand as the feature.
    """
    want_reverse = strand == "-"
    ref_seq = fasta.fetch(chrom, start, end).upper()
    for column in bam.pileup(
        chrom, start, end,
        truncate=True,
        stepper="nofilter",
        min_base_quality=0,
        ignore_overlaps=False,
        ignore_orphans=False,
        compute_baq=False,
        max_depth=MAX_DEPTH,
    ):
        pos = column.reference_pos
        ref = ref_seq[pos - start]
        observed = []
        for read in column.pileups:
            aln = read.alignment
            if aln.flag & SKIP_FLAGS or aln.is_reverse != want_reverse:
                continue
            if read.is_del:
                if not read.is_refskip:
                    observed.append("del")
                continue
            observed.append(aln.query_sequence[read.query_position].upper())
        if want_reverse:
            ref = COMPLEMENT.get(ref, "N")
            observed = [o if o == "del" else COMPLEMENT.get(o, "N") for o in observed]
        yield ref, observed


def group_stats(bam, fasta, chrom: str, start: int, end: int, strand: str) -> dict:
    counts = dict.fromkeys(GROUP_STAT_COLUMNS, 0)
    for ref, observed in iter_columns(bam, fasta, chrom, start, end, strand):
        if ref not in BASES:
            continue
        for obs in observed:
            if obs == ref:
                counts[f"{ref}_match"] += 1
            elif obs == "del":
                counts[f"{ref}_del"] += 1
            elif obs in BASES:
                counts[f"{ref}_{obs}"] += 1
    return counts


def non_conversion_mismatches(bam, fasta, chrom: str, start: int, end: int, strand: str, conversion: str) -> int:
    """Count mismatches that are not the expected conversion (deletions excluded, N included)."""
    conv_ref, conv_obs = conversion.split(">")
    total = 0
    for ref, observed in iter_columns(bam, fasta, chrom, start, end, strand):
        for obs in observed:
            if obs == "del" or obs == ref:
                continue
            if ref == conv_ref and obs == conv_obs:
                continue
            total += 1
    return total


def conversion_specificity(conversion_events: int, non_conversion: int) -> float:
    return math.log2(int(conversion_events) / max(int(non_conversion), 1))


def paralyzer_interval(start, end) -> tuple[int, int]:
    """Convert PARalyzer 1-based inclusive coordinates to 0-based half-open."""
    return int(start) - 1, int(end)


def _process_group(row: dict) -> dict:
    start, end = paralyzer_interval(row["GroupStart"], row["GroupEnd"])
    return group_stats(_bam, _fasta, row["Chromosome"], start, end, row["Strand"])


def _process_cluster(args) -> int:
    row, conversion = args
    start, end = paralyzer_interval(row["ClusterStart"], row["ClusterEnd"])
    return non_conversion_mismatches(_bam, _fasta, row["Chromosome"], start, end, row["Strand"], conversion)


def _read_csv(path: str) -> tuple[list[str], list[dict]]:
    with open(path, newline="") as handle:
        reader = csv.DictReader(handle)
        rows = list(reader)
        return list(reader.fieldnames or []), rows


def _map(func, items, bam: str, genome: str, threads: int):
    if threads <= 1:
        _init_worker(bam, genome)
        return [func(item) for item in items]
    with ProcessPoolExecutor(max_workers=threads, initializer=_init_worker, initargs=(bam, genome)) as pool:
        return list(pool.map(func, items, chunksize=max(1, len(items) // (threads * 4) or 1)))


def process_groups(groups: str, out: str, bam: str, genome: str, threads: int) -> None:
    fields, rows = _read_csv(groups)
    if not fields:
        fields = ["Chromosome", "Strand", "GroupStart", "GroupEnd", "GroupID", "GroupSequence", "ReadCount"]
    keep = fields[:7]
    stats = _map(_process_group, rows, bam, genome, threads)
    with open(out, "w") as handle:
        handle.write("\t".join(keep + GROUP_STAT_COLUMNS) + "\n")
        for row, st in zip(rows, stats):
            values = [row[k] for k in keep] + [str(st[c]) for c in GROUP_STAT_COLUMNS]
            handle.write("\t".join(values) + "\n")


def process_clusters(clusters: str, out: str, bam: str, genome: str, threads: int, conversion: str) -> None:
    fields, rows = _read_csv(clusters)
    if not fields:
        fields = ["Chromosome", "Strand", "ClusterStart", "ClusterEnd", "ClusterID", "ClusterSequence",
                  "ReadCount", "ModeLocation", "ModeScore", "ConversionLocationCount",
                  "ConversionEventCount", "NonConversionEventCount"]
    non_conv_col = "NonT2CConversionCount" if conversion == "T>C" else "NonG2AConversionCount"
    counts = _map(_process_cluster, [(row, conversion) for row in rows], bam, genome, threads)
    with open(out, "w") as handle:
        handle.write("\t".join(fields + [non_conv_col, "conversion_specificity"]) + "\n")
        for row, non_conv in zip(rows, counts):
            spec = conversion_specificity(row["ConversionEventCount"], non_conv)
            values = [row[k] for k in fields] + [str(max(non_conv, 1)), str(spec)]
            handle.write("\t".join(values) + "\n")


def main(argv=None) -> int:
    parser = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    parser.add_argument("--bamfile", required=True, help="PARalyzer utilized BAM (sorted, indexed)")
    parser.add_argument("--groups", required=True, help="PARalyzer .groups file")
    parser.add_argument("--clusters", required=True, help="PARalyzer .clusters file")
    parser.add_argument("--genome", required=True, help="Genome FASTA (with .fai)")
    parser.add_argument("--out-groups", required=True)
    parser.add_argument("--out-clusters", required=True)
    parser.add_argument("--threads", type=int, default=1)
    parser.add_argument("--conv", choices=["T>C", "G>A"], default="T>C",
                        help="Expected conversion: T>C for 4SU, G>A for 6SG")
    args = parser.parse_args(argv)
    process_groups(args.groups, args.out_groups, args.bamfile, args.genome, args.threads)
    print("Conversion stats added to groups", file=sys.stderr)
    process_clusters(args.clusters, args.out_clusters, args.bamfile, args.genome, args.threads, args.conv)
    print("Conversion stats added to clusters", file=sys.stderr)
    return 0


if __name__ == "__main__":
    sys.exit(main())
