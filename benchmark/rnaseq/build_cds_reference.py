#!/usr/bin/env python
"""CDS reference for Ribo-seq / RNA-seq translation-efficiency counting (Phase 6; env clips4u-bench).

    python benchmark/rnaseq/build_cds_reference.py [--out /DATA/CLIPs4U_runs/bench/_rnaseq/te_ref]

One transcript per protein-coding gene: the Ensembl-canonical GENCODE v50 transcript with an annotated CDS
(the transcript set of evaluate_calls.py / knockdown_validation.py, so targets and counts refer to the same
transcript). Writes <out>/cds_tx.fa (transcript sequences, name = transcript id), <out>/cds_tx.tsv (tid, gene id,
gene name, length, cds_start, cds_end; transcript coordinates, 0-based half-open) and <out>/contam.fa (the
extended-reference small-RNA contigs: rRNA 45S / 5S, mature tRNAs, snRNAs, 7SL, 7SK, Y RNAs ... ; Ribo-seq and
RNA-seq reads matching these are removed first), then bowtie2 indexes of both.
"""
import argparse
import gzip
import os
import subprocess
import sys

import pysam

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
import evaluate_calls as ev  # noqa: E402

BT2 = os.path.expanduser("~/miniconda3/envs/clips4u-full/bin/bowtie2-build")


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--out", default="/DATA/CLIPs4U_runs/bench/_rnaseq/te_ref")
    ap.add_argument("--annot-dir", default="/DATA/CLIPs4U_runs/bench/_annot")
    ap.add_argument("--tx2gene", default="/DATA/CLIPs4U_runs/bench/_rnaseq/tx2gene.tsv")
    ap.add_argument("--threads", type=int, default=6)
    a = ap.parse_args()
    os.makedirs(a.out, exist_ok=True)
    t2g = {}
    for ln in open(a.tx2gene):
        f = ln.rstrip("\n").split("\t")
        t2g[f[0]] = (f[1], f[2])
    fa = pysam.FastaFile(ev.FASTA)
    n = 0
    with gzip.open(os.path.join(a.annot_dir, "transcripts_gencode50_canonical.tsv.gz"), "rt") as fh, \
            open(os.path.join(a.out, "cds_tx.fa"), "w") as fo, open(os.path.join(a.out, "cds_tx.tsv"), "w") as ft:
        ft.write("tid\tgene\tname\tlength\tcds_start\tcds_end\n")
        for ln in fh:
            f = ln.rstrip("\n").split("\t")
            if f[7] != "protein_coding" or int(f[5]) < 0 or f[0] not in t2g:
                continue
            t = ev.Transcript(f)
            a5, b5 = t.segment("CDS")
            if b5 - a5 < 90:
                continue
            seq = t.seq(fa)
            fo.write(f">{f[0]}\n{seq}\n")
            ft.write(f"{f[0]}\t{t2g[f[0]][0]}\t{t2g[f[0]][1]}\t{t.length}\t{a5}\t{b5}\n")
            n += 1
    with open(os.path.join(a.out, "contam.fa"), "w") as fo:
        k = 0
        for name in fa.references:
            if name.startswith("ext_"):
                fo.write(f">{name}\n{fa.fetch(name).upper()}\n")
                k += 1
    print(f"{n} CDS transcripts, {k} contaminant contigs", file=sys.stderr)
    for base in ("cds_tx", "contam"):
        subprocess.run(f"{BT2} --threads {a.threads} -q {a.out}/{base}.fa {a.out}/{base}", shell=True, check=True)


if __name__ == "__main__":
    main()
