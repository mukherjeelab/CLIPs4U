#!/usr/bin/env python
"""tRNA / rRNA regions of the mapping reference (``discard_small_rna``, Phase 2.6).

    build_small_rna_regions.py --gtf annotation.gtf --trna-table trna_annotation.tsv.gz \
        --repeats-table repeats_annotation.tsv.gz [--manifest contigs.tsv] --output small_rna_regions.bed

Regions (BED6, stranded): high-confidence tRNA genes (GtRNAdb), GTF genes of type Mt_tRNA,
rRNA, Mt_rRNA, rRNA_pseudogene, RepeatMasker rRNA copies (5S, LSU, SSU) and - with the
extended reference - the whole tRNA, mt-tRNA and 45S contigs.
"""

from __future__ import annotations

import argparse
import os
import sys

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "lib"))

from clips4u.extref import read_manifest, read_table  # noqa: E402
from clips4u.replib import gtf_transcripts  # noqa: E402

GTF_TYPES = ("Mt_tRNA", "rRNA", "Mt_rRNA", "rRNA_pseudogene")
CONTIG_CLASSES = ("trna", "mt_trna", "rrna45s")


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--gtf")
    ap.add_argument("--trna-table")
    ap.add_argument("--repeats-table")
    ap.add_argument("--manifest")
    ap.add_argument("--output", required=True)
    args = ap.parse_args(argv)

    rows, counts = [], {}

    def add(chrom, start0, end, name, strand, kind):
        rows.append((chrom, start0, end, name, strand))
        counts[kind] = counts.get(kind, 0) + 1

    if args.trna_table:
        for r in read_table(args.trna_table):
            if r["gene_type"] == "tRNA":
                add(r["seqnames"], int(r["start"]) - 1, int(r["end"]), r["gene_name"], r["strand"], "tRNA genes")
    if args.repeats_table:
        for r in read_table(args.repeats_table):
            if r["transcript_type"] == "rRNA":
                add(r["seqnames"], int(r["start"]) - 1, int(r["end"]), r["gene_name"], r["strand"], "rRNA repeats")
    if args.gtf:
        for tid, rec in gtf_transcripts(args.gtf, GTF_TYPES).items():
            s = min(a for a, _ in rec["exons"]) - 1
            e = max(b for _, b in rec["exons"])
            add(rec["chrom"], s, e, rec["gene_name"] or tid, rec["strand"], rec["gene_type"] + " genes")
    if args.manifest:
        for m in read_manifest(args.manifest):
            if m["class"] in CONTIG_CLASSES:
                add(m["contig"], 0, int(m["length"]), m["contig"], "+", f"{m['class']} contigs")
    with open(args.output, "w") as out:
        for chrom, s, e, name, strand in sorted(set(rows)):
            out.write(f"{chrom}\t{s}\t{e}\t{name}\t0\t{strand}\n")
    for kind, n in sorted(counts.items()):
        print(f"{kind}: {n}", file=sys.stderr)
    return 0


if __name__ == "__main__":
    sys.exit(main())
