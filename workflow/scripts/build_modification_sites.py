#!/usr/bin/env python
"""Modified nucleotides of the mature tRNA / 45S contigs from MODOMICS (Phase 2.5).

    build_modification_sites.py --modifications mods.json --trna hs_trna.json [mm_trna.json] \
        --rrna hs_rrna.json --contigs contigs.fa --copies genomic_copies.bed \
        --output modification_sites.bed --summary modification_sites.tsv

Output BED (0-based): chrom, start, end, mod:<name>:<observed|inferred>, 0, strand, parent base.
tRNA positions are written on the contig and on every genomic gene the contig represents.
"""

from __future__ import annotations

import argparse
import json
import os
import sys
from collections import Counter

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "lib"))

from clips4u import convmask  # noqa: E402
from clips4u.replib import read_fasta  # noqa: E402


def read_blocks(path):
    """genomic_copies.bed -> {(contig, gene): (chrom, strand, [(start, end), ...])} (body blocks)."""
    out: dict = {}
    with open(path) as handle:
        for line in handle:
            chrom, s, e, contig, kind, strand, gene = line.rstrip("\n").split("\t")[:7]
            if kind == "body":
                rec = out.setdefault((contig, gene), (chrom, strand, []))
                rec[2].append((int(s), int(e)))
    return out


def load(paths):
    recs = []
    for p in paths or []:
        with open(p) as handle:
            recs += convmask._records(json.load(handle))
    return recs


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--modifications", required=True)
    ap.add_argument("--trna", nargs="*", default=[])
    ap.add_argument("--rrna", nargs="*", default=[])
    ap.add_argument("--contigs", required=True)
    ap.add_argument("--copies", required=True)
    ap.add_argument("--output", required=True)
    ap.add_argument("--summary", required=True)
    args = ap.parse_args(argv)

    with open(args.modifications) as handle:
        codes = convmask.modification_codes(json.load(handle))
    seqs = dict(read_fasta(args.contigs))
    trna = []
    for contig, seq in seqs.items():
        if contig.startswith("ext_tRNA-"):
            parts = contig[len("ext_"):].split("-")
            if len(parts) >= 3:
                trna.append((contig, parts[1], parts[2], seq))
    rows, stats = [], Counter()
    sites = list(convmask.trna_modification_sites(trna, load(args.trna), codes)) if trna else []
    if "ext_rRNA45S" in seqs and args.rrna:
        sites += list(convmask.rrna_modification_sites("ext_rRNA45S", seqs["ext_rRNA45S"], load(args.rrna), codes))
    blocks = read_blocks(args.copies)
    genes_of: dict = {}
    for (contig, gene) in blocks:
        genes_of.setdefault(contig, []).append(gene)
    for contig, pos, parent, mod, status, _src in sites:
        label = f"mod:{mod}:{status}"
        rows.append((contig, pos, pos + 1, label, "+", parent))
        cls = "rRNA" if contig == "ext_rRNA45S" else "tRNA"
        stats[(cls, status, parent)] += 1
        if cls == "tRNA":
            for gene in genes_of.get(contig, []):
                chrom, strand, blks = blocks[(contig, gene)]
                g = convmask.mature_to_genomic(pos, gene, blks, strand, len(seqs[contig]))
                if g is not None:
                    rows.append((chrom, g, g + 1, label, strand, parent))
                    stats[("tRNA genomic copies", status, parent)] += 1
    with open(args.output, "w") as out:
        for r in sorted(set(rows)):
            out.write("\t".join(map(str, (r[0], r[1], r[2], r[3], 0, r[4], r[5]))) + "\n")
    with open(args.summary, "w") as out:
        out.write("target\tstatus\tparent\tsites\n")
        for (cls, status, parent), n in sorted(stats.items()):
            out.write(f"{cls}\t{status}\t{parent}\t{n}\n")
        covered = len({s[0] for s in sites if s[0] != "ext_rRNA45S"})
        out.write(f"# tRNA contigs with MODOMICS sites: {covered} of {len(trna)}\n")
    print(f"{len(sites)} modified positions on contigs; tRNA contigs covered: {covered}/{len(trna)}", file=sys.stderr)
    return 0


if __name__ == "__main__":
    sys.exit(main())
