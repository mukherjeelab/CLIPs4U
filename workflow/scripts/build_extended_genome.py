#!/usr/bin/env python
"""Genome (optionally with the contigs' genomic copies set to N) + extra contigs.

    build_extended_genome.py --genome genome.fa --contigs contigs.fa --copies genomic_copies.bed \
        --mode none|partial|full --output genome_ext.fa --masked-bed masked_regions.bed
"""

from __future__ import annotations

import argparse
import os
import shutil
import sys

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "lib"))

from clips4u import extref  # noqa: E402


def _last_byte(path):
    with open(path, "rb") as handle:
        handle.seek(-1, os.SEEK_END)
        return handle.read(1)


def read_copies(path):
    contigs: dict = {}
    with open(path) as handle:
        for line in handle:
            chrom, s, e, contig, kind, strand, gene = line.rstrip("\n").split("\t")[:7]
            contigs.setdefault(contig, {"contig": contig, "copies": []})["copies"].append(
                (chrom, int(s), int(e), strand, kind, gene))
    return list(contigs.values())


def main(argv=None) -> int:
    p = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    p.add_argument("--genome", required=True)
    p.add_argument("--contigs", required=True)
    p.add_argument("--copies", required=True)
    p.add_argument("--mode", choices=extref.MASKING_MODES, default="none")
    p.add_argument("--output", required=True)
    p.add_argument("--masked-bed", required=True)
    args = p.parse_args(argv)

    intervals = extref.mask_intervals(read_copies(args.copies), args.mode)
    merged = extref.merge_intervals(intervals)
    with open(args.masked_bed, "w") as out:
        for chrom, s, e, contig in intervals:
            out.write(f"{chrom}\t{s}\t{e}\t{contig}\n")

    with open(args.output, "w") as out:
        if not merged:
            with open(args.genome) as src:
                shutil.copyfileobj(src, out, 1 << 24)
            if os.path.getsize(args.genome) and _last_byte(args.genome) != b"\n":
                out.write("\n")
        else:
            import pysam

            genome = pysam.FastaFile(args.genome)
            for chrom in genome.references:
                seq = extref.apply_mask(genome.fetch(chrom), merged.get(chrom, []))
                out.write(f">{chrom}\n")
                for i in range(0, len(seq), 60):
                    out.write(seq[i:i + 60] + "\n")
        with open(args.contigs) as src:
            shutil.copyfileobj(src, out)
    masked_bp = sum(e - s for lst in merged.values() for s, e in lst)
    print(f"mode {args.mode}: {masked_bp} bp in {sum(map(len, merged.values()))} regions set to N", file=sys.stderr)
    return 0


if __name__ == "__main__":
    sys.exit(main())
