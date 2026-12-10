#!/usr/bin/env python
"""Build the mature small-RNA contigs of the extended reference (Phase 2.3).

    build_extra_contigs.py --classes trna,mt_trna,rrna45s,ncrna --organism hs \
        --genome genome.fa --gtf annotation.gtf --trna-table trna_annotation.tsv.gz \
        --repeats-table repeats_annotation.tsv.gz --rrna45s 45S.gb [--user-fasta extra.fa] \
        --flank 50 --fasta contigs.fa --manifest contigs.tsv --copies genomic_copies.bed --gtf-out contigs.gtf

Outputs: contig FASTA (names ``ext_*``), a manifest (one line per contig), a
BED6+ of the genomic copies each contig represents (column 5 = kind:
body / intron / flank; column 7 = source gene) and GTF records of the contigs.
"""

from __future__ import annotations

import argparse
import os
import sys

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "lib"))

from clips4u import extref  # noqa: E402
from clips4u.replib import gtf_transcripts, write_fasta  # noqa: E402


def main(argv=None) -> int:
    p = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    p.add_argument("--classes", default="all")
    p.add_argument("--organism", default="hs")
    p.add_argument("--genome", required=True)
    p.add_argument("--gtf")
    p.add_argument("--trna-table")
    p.add_argument("--repeats-table")
    p.add_argument("--rrna45s")
    p.add_argument("--user-fasta")
    p.add_argument("--flank", type=int, default=50)
    p.add_argument("--fasta", required=True)
    p.add_argument("--manifest", required=True)
    p.add_argument("--copies", required=True)
    p.add_argument("--gtf-out")
    args = p.parse_args(argv)

    import pysam

    genome = pysam.FastaFile(args.genome)
    names = set(genome.references)

    def fetch(chrom, start, end):
        return genome.fetch(chrom, start, end).upper()

    classes = extref.parse_classes(args.classes)
    contigs, notes = [], []
    gtf_types = set()
    if "mt_trna" in classes:
        gtf_types.add("Mt_tRNA")
    if "ncrna" in classes:
        gtf_types |= set(extref.NCRNA_COPY_TYPES) | set(extref.NCRNA_LOOKUP_TYPES)
    if "rrna45s" in classes:
        gtf_types |= {"rRNA", "rRNA_pseudogene"}
    gtf = {}
    if gtf_types and args.gtf:
        gtf = {t: r for t, r in gtf_transcripts(args.gtf, gtf_types).items() if r["chrom"] in names}

    if "trna" in classes:
        if args.trna_table:
            trna = extref.trna_contigs([r for r in extref.read_table(args.trna_table) if r["seqnames"] in names],
                                       fetch, args.flank)
            contigs += trna
            if not trna:
                notes.append("trna: tRNA table has no high-confidence tRNAs")
        else:
            notes.append("trna: no tRNA table (trna_source) - skipped")
    if "mt_trna" in classes:
        mt = extref.mt_trna_contigs(gtf, fetch)
        contigs += mt
        if not mt:
            notes.append("mt_trna: no Mt_tRNA genes in the GTF")
    if "rrna45s" in classes:
        if args.rrna45s:
            repeats = list(extref.read_table(args.repeats_table)) if args.repeats_table else []
            contigs.append(extref.rrna45s_contig(args.rrna45s, [r for r in repeats if r["seqnames"] in names], gtf))
        else:
            notes.append("rrna45s: no 45S source (rrna45s_source) - skipped")
    if "ncrna" in classes:
        nc, missing = extref.ncrna_contigs(gtf, fetch, extref.CANONICAL_NCRNA.get(args.organism, []))
        contigs += nc
        if missing:
            notes.append("ncrna: not in the GTF: " + ",".join(missing))
    if args.user_fasta:
        contigs += extref.user_contigs(args.user_fasta)

    if not contigs:
        print("ERROR: no extra contigs could be built", file=sys.stderr)
        return 1
    extref.finalize(contigs, names)
    write_fasta(((c["contig"], c["seq"]) for c in contigs), args.fasta)

    with open(args.manifest, "w") as out:
        out.write("contig\tclass\tlength\tn_members\tn_genomic_copies\tmembers\tfeatures\n")
        for c in contigs:
            # source loci: one per gene for tRNAs (introns split the body), else one per body interval
            bodies = [(ch, s, gene) for ch, s, _, _, kind, gene in c["copies"] if kind == "body"]
            n_copies = len({gene for _, _, gene in bodies}) if c["cls"] == "trna" else len(set(bodies))
            feats = ";".join(f"{s}-{e}:{label}" for s, e, _, label in c.get("features", []))
            out.write(f"{c['contig']}\t{c['cls']}\t{len(c['seq'])}\t{len(c['members'])}\t{n_copies}\t"
                      f"{','.join(c['members'])}\t{feats}\n")
    with open(args.copies, "w") as out:
        for c in contigs:
            for chrom, s, e, strand, kind, gene in sorted(c["copies"]):
                if e > s:
                    out.write(f"{chrom}\t{s}\t{e}\t{c['contig']}\t{kind}\t{strand}\t{gene}\n")

    if args.gtf_out:
        with open(args.gtf_out, "w") as out:
            out.write(extref.contig_gtf(contigs))

    by_class: dict = {}
    for c in contigs:
        by_class.setdefault(c["cls"], []).append(c)
    for cls, items in by_class.items():
        print(f"{cls}: {len(items)} contigs, {sum(len(c['members']) for c in items)} genes, "
              f"{sum(len(c['seq']) for c in items)} bp", file=sys.stderr)
    for note in notes:
        print("WARNING: " + note, file=sys.stderr)
    return 0


if __name__ == "__main__":
    sys.exit(main())
