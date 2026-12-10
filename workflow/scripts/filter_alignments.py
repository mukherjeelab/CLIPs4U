#!/usr/bin/env python
"""Prepare the alignments given to PARalyzer (Phases 2.5 / 2.6).

    filter_alignments.py --sam in.sam --output out.sam --stats stats.tsv --conversion "T>C" \
        [--mask snp_sites.bed.gz ...] [--modifications modification_sites.bed] [--vcf user.vcf ...] \
        [--fai genome.fa.fai --alias chromAlias.txt] [--discard-regions small_rna_regions.bed]

* conversion mask: a read base showing the conversion (C at a reference T for + strand reads,
  G at a reference A for - strand reads) at a masked position is set back to the reference
  base and MD/NM are recomputed. PARalyzer takes conversions from MD, so masked conversions no
  longer contribute to groups, clusters or statistics;
* ``--discard-regions``: alignments overlapping a region on the same strand (tRNA / rRNA genes
  and contigs, ``discard_small_rna``) are dropped.
"""

from __future__ import annotations

import argparse
import os
import sys
from collections import Counter

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "lib"))

from clips4u.convmask import (  # noqa: E402
    CONVERSION_PARENT,
    Mask,
    Regions,
    open_text,
    revert_conversions,
    vcf_conversion_sites,
)


def category(label: str) -> str:
    return label.split(":")[0] + (":" + label.split(":")[1] if label.startswith("snp:") else "")


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--sam", required=True)
    ap.add_argument("--output", required=True)
    ap.add_argument("--stats", required=True)
    ap.add_argument("--conversion", default="T>C")
    ap.add_argument("--mask", nargs="*", default=[], help="BED files (gz ok); unstranded rows mask both strands")
    ap.add_argument("--modifications", nargs="*", default=[], help="modification BED (parent base in column 7)")
    ap.add_argument("--vcf", nargs="*", default=[])
    ap.add_argument("--fai")
    ap.add_argument("--alias")
    ap.add_argument("--discard-regions", help="BED6: drop alignments overlapping a region on the same strand")
    args = ap.parse_args(argv)

    import pysam

    mask = Mask()
    parent = CONVERSION_PARENT[args.conversion]
    for path in args.modifications:
        mask.add_bed(path, parent=parent)
    for path in args.mask:
        mask.add_bed(path)
    if args.vcf:
        from clips4u.annotation import chrom_name_map, read_fai_names

        name_map = chrom_name_map(args.alias, read_fai_names(args.fai)) if args.fai else None
        for path in args.vcf:
            with open_text(path) as handle:
                mask.add_rows((c, p, p + 1, lab, s) for c, p, s, lab in
                              vcf_conversion_sites(handle, args.conversion, name_map, "snp:user_vcf"))
    print(f"mask: {len(mask)} positions", file=sys.stderr)
    discard = None
    if args.discard_regions:
        discard = Regions.from_bed(args.discard_regions)
        print(f"discard regions: {len(discard)}", file=sys.stderr)

    reads = changed = dropped = 0
    reverted: Counter = Counter()
    with pysam.AlignmentFile(args.sam, "r") as sam, pysam.AlignmentFile(args.output, "w", template=sam) as out:
        for read in sam:
            reads += 1
            if discard is not None and not read.is_unmapped and discard.overlaps(
                    read.reference_name, "-" if read.is_reverse else "+", read.reference_start, read.reference_end):
                dropped += 1
                continue
            labels = revert_conversions(read, mask, args.conversion) if len(mask) else []
            if labels:
                changed += 1
                reverted.update(category(lab) for lab in labels)
            out.write(read)
    with open(args.stats, "w") as out:
        out.write(f"alignments\t{reads}\nalignments_discarded_small_rna\t{dropped}\n"
                  f"alignments_changed\t{changed}\nmask_positions\t{len(mask)}\n")
        out.write(f"conversions_reverted\t{sum(reverted.values())}\n")
        for cat, n in sorted(reverted.items()):
            out.write(f"reverted:{cat}\t{n}\n")
    print(f"{dropped} of {reads} alignments discarded, {changed} changed, "
          f"{sum(reverted.values())} conversions reverted", file=sys.stderr)
    return 0


if __name__ == "__main__":
    sys.exit(main())
