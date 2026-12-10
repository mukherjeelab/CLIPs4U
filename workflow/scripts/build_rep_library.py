#!/usr/bin/env python
"""Assemble the repeat / abundant-RNA filter library for the ``rem_rep`` step.

    build_rep_library.py --dfam dfam.fa --rrna45s 45S.fa --gtf annotation.gtf \
        --genome genome.fa --output rep_library.fa --summary rep_library.tsv --star-params params.txt

Any component may be omitted. ``--star-params`` receives the STAR
``--genomeSAindexNbases`` / ``--genomeChrBinNbits`` values for the library size.
"""

from __future__ import annotations

import argparse
import os
import sys
from collections import Counter

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "lib"))

from clips4u.replib import (  # noqa: E402
    CONTIG_RNA_FAMILY,
    GTF_FILTER_TYPES,
    gtf_transcripts,
    read_fasta,
    star_index_params,
    transcript_sequence,
    write_fasta,
)


def gtf_records(gtf: str, genome: str, gene_types, counts: Counter):
    import pysam

    fasta = pysam.FastaFile(genome)
    available = set(fasta.references)
    for tid, rec in sorted(gtf_transcripts(gtf, gene_types).items()):
        if rec["chrom"] not in available:
            continue
        counts[rec["gene_type"]] += 1
        name = f"{tid}_{rec['gene_name']}" if rec["gene_name"] else tid
        yield name, transcript_sequence(fasta.fetch, rec)


def main(argv=None) -> int:
    parser = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    parser.add_argument("--dfam")
    parser.add_argument("--rrna45s")
    parser.add_argument("--gtf")
    parser.add_argument("--genome")
    parser.add_argument("--gene-types", default=",".join(GTF_FILTER_TYPES))
    parser.add_argument("--output", required=True)
    parser.add_argument("--summary", required=True)
    parser.add_argument("--star-params", required=True)
    parser.add_argument("--exclude-contig-rnas", action="store_true",
                        help="leave out Dfam families of tRNAs / rRNA / 5S / 7SL / 7SK / Y RNAs / U1-U7")
    args = parser.parse_args(argv)

    components = []  # (label, records)
    gtf_counts: Counter = Counter()
    if args.dfam:
        dfam = list(read_fasta(args.dfam))
        if args.exclude_contig_rnas:
            left_out = [n for n, _ in dfam if CONTIG_RNA_FAMILY.match(n)]
            dfam = [(n, q) for n, q in dfam if not CONTIG_RNA_FAMILY.match(n)]
            print(f"{len(left_out)} Dfam small-RNA families left out (extended reference contigs)", file=sys.stderr)
        components.append(("Dfam consensus", dfam))
    if args.rrna45s:
        components.append(("45S pre-rRNA", list(read_fasta(args.rrna45s))))
    if args.gtf and args.genome:
        types = [t for t in args.gene_types.split(",") if t]
        components.append(("GTF " + "/".join(types), list(gtf_records(args.gtf, args.genome, types, gtf_counts))))

    records = [r for _, recs in components for r in recs]
    if not records:
        print("ERROR: the repeat library is empty (no source configured)", file=sys.stderr)
        return 1
    summary = write_fasta(records, args.output)
    params = star_index_params(len(seq) for _, seq in records)

    with open(args.summary, "w") as out:
        out.write("component\tsequences\tbases\n")
        for label, recs in components:
            out.write(f"{label}\t{len(recs)}\t{sum(len(s) for _, s in recs)}\n")
        for gene_type, n in sorted(gtf_counts.items()):
            out.write(f"  {gene_type}\t{n}\t\n")
        out.write(f"total\t{summary['sequences']}\t{summary['bases']}\n")
    with open(args.star_params, "w") as out:
        out.write(" ".join(f"--{k} {v}" for k, v in params.items()) + "\n")
    print(f"repeat library: {summary['sequences']} sequences, {summary['bases']} bp; STAR {params}", file=sys.stderr)
    return 0


if __name__ == "__main__":
    sys.exit(main())
