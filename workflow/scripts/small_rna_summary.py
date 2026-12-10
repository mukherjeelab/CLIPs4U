#!/usr/bin/env python
"""tRNA / rRNA summary of one sample for the report (Phase 2.6).

    small_rna_summary.py --clusters annot/S_clusters_annotated.tsv --stats stats/S_clusters_conv_stats.tsv \
        --bam PARalyzer/S_PARalyzer_Utilized.bam --conversion "T>C" --outdir small_rna --sample S

Outputs (``<outdir>/<sample>_*.tsv``):
  trna_isotypes  clusters / reads / conversion events per tRNA isotype and anticodon
                 (mature tRNA contigs and genomic tRNA genes separately)
  rrna_regions   the same per rRNA region (45S contig: 5'ETS, 18S, ITS1, 5.8S, ITS2, 28S, 3'ETS;
                 genomic 5S / 5.8S genes and RepeatMasker LSU / SSU rRNA copies)
  rrna45s_profile  per-position read coverage and conversions along the 45S contig
  trna_profile   coverage and conversions along mature tRNAs (100 bins, summed over contigs)
"""

from __future__ import annotations

import argparse
import csv
import os
import re
import sys
from collections import defaultdict

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "lib"))

from clips4u.convmask import CONVERSION_BASES  # noqa: E402

TRNA_TYPES = {"tRNA", "tRNA_mature", "Mt_tRNA", "Mt_tRNA_mature"}
RRNA_TYPES = {"rRNA", "rRNA_45S", "Mt_rRNA"}
#: gene types excluded from motif analysis by default
SMALL_RNA_TYPES = TRNA_TYPES | RRNA_TYPES


def is_small_rna(row) -> bool:
    """tRNA / rRNA cluster (incl. RepeatMasker rRNA copies)."""
    return row.get("gene_type") in SMALL_RNA_TYPES or (
        row.get("gene_type") == "repeat" and row.get("repeat_type") == "rRNA")


def trna_key(row):
    name = row["gene_name"]
    m = re.match(r"^(?:nmt-)?tRNA-([A-Za-z]+)-([ACGTN]{3})", name)
    origin = "contig" if row["chromosome"].startswith("ext_") else "genome"
    if row["gene_type"].startswith("Mt_"):
        return ("mt", name.replace("MT-T", ""), "", origin)
    if m:
        return ("nuclear", m.group(1), m.group(2), origin)
    return ("nuclear", name, "", origin)


def rrna_key(row):
    name = row["gene_name"]
    origin = "contig" if row["chromosome"].startswith("ext_") else "genome"
    if row["gene_type"] == "rRNA_45S":
        return (name.replace("45S_", ""), origin)
    if row["gene_type"] == "repeat":
        return ({"LSU": "LSU (28S/5.8S) copy", "SSU": "SSU (18S) copy"}.get(name[:3], name), origin)
    if re.match(r"^(RNA5S|Rn5s|5S)", name):
        return ("5S", origin)
    if re.match(r"^(RNA5-8S|5_8S|Rn5-8s)", name):
        return ("5.8S", origin)
    return (row["gene_type"] if row["gene_type"] != "rRNA" else name, origin)


def summarise(rows, stats, key_fn, header, path):
    agg = defaultdict(lambda: [0, 0, 0])
    for r in rows:
        k = key_fn(r)
        s = stats.get(r["ClusterID"], {})
        agg[k][0] += 1
        agg[k][1] += int(r.get("ReadCount") or 0)
        agg[k][2] += int(s.get("ConversionEventCount") or 0)
    with open(path, "w") as out:
        out.write("\t".join(header + ["clusters", "reads", "conversion_events"]) + "\n")
        for k, (n, reads, conv) in sorted(agg.items(), key=lambda kv: -kv[1][1]):
            out.write("\t".join(list(k) + [str(n), str(reads), str(conv)]) + "\n")
    return len(agg)


def profiles(bam_path, conversion, outdir, sample, fasta=None):
    """Coverage / conversions per contig position (sense reads); reference bases from ``fasta``
    (falls back to the MD tag when no FASTA is given)."""
    import pysam

    bam = pysam.AlignmentFile(bam_path)
    ref_fa = pysam.FastaFile(fasta) if fasta else None
    refs = dict(zip(bam.references, bam.lengths))
    plus_ref, plus_read = CONVERSION_BASES[conversion]["+"]
    bins = 100
    trna_cov, trna_conv = [0] * bins, [0] * bins
    r45 = {}
    for contig, length in refs.items():
        is_trna = contig.startswith("ext_tRNA-") or contig.startswith("ext_MT-T")
        if not (is_trna or contig == "ext_rRNA45S"):
            continue
        cov, conv = [0] * length, [0] * length
        ref_seq = ref_fa.fetch(contig).upper() if ref_fa else None
        for read in bam.fetch(contig):
            if read.is_unmapped or read.is_reverse:  # contigs are + strand: antisense reads ignored
                continue
            if ref_seq is not None:
                pairs = ((q, p, ref_seq[p]) for q, p in read.get_aligned_pairs(matches_only=True))
            else:
                pairs = read.get_aligned_pairs(matches_only=True, with_seq=True)
            for q, p, rb in pairs:
                cov[p] += 1
                if rb.upper() == plus_ref and read.query_sequence[q] == plus_read:
                    conv[p] += 1
        if contig == "ext_rRNA45S":
            r45 = {"cov": cov, "conv": conv}
        else:
            for p in range(length):
                b = min(bins - 1, p * bins // length)
                trna_cov[b] += cov[p]
                trna_conv[b] += conv[p]
    with open(os.path.join(outdir, f"{sample}_rrna45s_profile.tsv"), "w") as out:
        out.write("position\tcoverage\tconversions\n")
        for i, (c, v) in enumerate(zip(r45.get("cov", []), r45.get("conv", [])), start=1):
            if c:
                out.write(f"{i}\t{c}\t{v}\n")
    with open(os.path.join(outdir, f"{sample}_trna_profile.tsv"), "w") as out:
        out.write("bin\tcoverage\tconversions\n")
        for i in range(bins):
            out.write(f"{i}\t{trna_cov[i]}\t{trna_conv[i]}\n")


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--clusters", required=True)
    ap.add_argument("--stats", required=True)
    ap.add_argument("--bam")
    ap.add_argument("--fasta", help="mapping reference (reference bases for the profiles)")
    ap.add_argument("--conversion", default="T>C")
    ap.add_argument("--outdir", required=True)
    ap.add_argument("--sample", required=True)
    args = ap.parse_args(argv)

    os.makedirs(args.outdir, exist_ok=True)
    rows = list(csv.DictReader(open(args.clusters), delimiter="\t"))
    stats = {r["ClusterID"]: r for r in csv.DictReader(open(args.stats), delimiter="\t")}
    trna = [r for r in rows if r["gene_type"] in TRNA_TYPES]
    rrna = [r for r in rows if is_small_rna(r) and r not in trna]
    pre = os.path.join(args.outdir, args.sample)
    n1 = summarise(trna, stats, trna_key, ["compartment", "isotype", "anticodon", "origin"], pre + "_trna_isotypes.tsv")
    n2 = summarise(rrna, stats, rrna_key, ["region", "origin"], pre + "_rrna_regions.tsv")
    if args.bam:
        profiles(args.bam, args.conversion, args.outdir, args.sample, args.fasta)
    print(f"{len(trna)} tRNA clusters ({n1} groups), {len(rrna)} rRNA clusters ({n2} regions) "
          f"of {len(rows)}", file=sys.stderr)
    return 0


if __name__ == "__main__":
    sys.exit(main())
