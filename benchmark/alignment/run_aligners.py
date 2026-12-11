#!/usr/bin/env python
"""Align simulated reads with every Phase 3 approach, using the workflow's own option builders.

    run_aligners.py --reads reads.fa --ref-dir resources/GRCh38_gencode_50 --outdir out --threads 12 \
        [--approaches bowtie,bowtie2,bowtie_conv,bowtie2_conv,ngm,hisat3n]

Writes <outdir>/<approach>.sam (one alignment per read, as given to PARalyzer), <approach>.stats.tsv
(selection step) and <approach>.time (wall clock / peak memory of the aligner).
"""

import argparse
import os
import shlex
import subprocess
import sys

REPO = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", ".."))
sys.path.insert(0, os.path.join(REPO, "workflow", "lib"))

from clips4u import aligners as al  # noqa: E402
from clips4u.config import load_yaml, merge_config, normalize_config  # noqa: E402

APPROACHES = {
    "bowtie": {"aligner": "bowtie"},
    "bowtie2": {"aligner": "bowtie2"},
    "bowtie_conv": {"aligner": "bowtie", "conversion_aware": True},
    "bowtie2_conv": {"aligner": "bowtie2", "conversion_aware": True},
    "ngm": {"aligner": "ngm"},
    "hisat3n": {"aligner": "hisat3n"},
    # Phase 4 (extended reference: run with --ref-dir .../ext_all_<mode>)
    "bowtie_v2": {"aligner": "bowtie", "max_mismatches": 2},
    "bowtie_prefer": {"aligner": "bowtie", "extended_reference": True, "multimapper_assignment": "prefer_contigs"},
    "bowtie_v2_prefer": {"aligner": "bowtie", "max_mismatches": 2, "extended_reference": True,
                         "multimapper_assignment": "prefer_contigs"},
    "bowtie_conv_budget": {"aligner": "bowtie", "conversion_aware": True, "mismatch_length_budget": "15:0,20:2,26:3"},
    "bowtie2_prefer": {"aligner": "bowtie2", "extended_reference": True, "multimapper_assignment": "prefer_contigs"},
    "hisat3n_budget": {"aligner": "hisat3n", "mismatch_length_budget": "15:0,20:2,26:3"},
    "hisat3n_prefer": {"aligner": "hisat3n", "extended_reference": True, "multimapper_assignment": "prefer_contigs"},
    "hisat3n_budget_prefer": {"aligner": "hisat3n", "mismatch_length_budget": "15:0,20:2,26:3",
                              "extended_reference": True, "multimapper_assignment": "prefer_contigs"},
    "star": {"aligner": "star", "max_mismatches": 1, "max_multimappers": 10, "allow_indels": False},
    "star_v2": {"aligner": "star", "max_mismatches": 2, "max_multimappers": 10, "allow_indels": False},
    "bowtie_conv_budget_prefer": {"aligner": "bowtie", "conversion_aware": True,
                                  "mismatch_length_budget": "15:0,20:2,26:3", "extended_reference": True,
                                  "multimapper_assignment": "prefer_contigs"},
    "bowtie_prefer_slack1": {"aligner": "bowtie", "extended_reference": True, "multimapper_assignment": "prefer_contigs",
                             "contig_mismatch_slack": 1},
    "bowtie_conv_budget_prefer_slack1": {"aligner": "bowtie", "conversion_aware": True,
                                         "mismatch_length_budget": "15:0,20:2,26:3", "extended_reference": True,
                                         "multimapper_assignment": "prefer_contigs", "contig_mismatch_slack": 1},
}
SELECT = os.path.join(REPO, "workflow", "scripts", "select_alignments.py")


def command(name, cfg, reads, ref_dir, outdir, threads):
    out = os.path.join(outdir, name)
    sel = (f"python {SELECT} {al.select_args(cfg)} --threads {max(1, threads // 2)} --stats {out}.stats.tsv "
           f"> {out}.sam 2> {out}.select.log")
    timed = f"/usr/bin/time -v -o {out}.time"
    a = cfg["aligner"]
    fasta = os.path.join(ref_dir, "genome.fa")
    if a == "bowtie":
        idx = os.path.join(ref_dir, "bowtie_index", "bwt")
        aln = f"{timed} bowtie {al.bowtie_params(cfg)} -p {threads} -x {idx} -f {reads} 2> {out}.err"
        if al.uses_selection(cfg):
            return f"{aln} | {sel}"
        return f"{aln} | samtools view -h -F 4 - > {out}.sam"
    if a == "bowtie2":
        idx = os.path.join(ref_dir, "bowtie2_index", "bt2")
        return f"{timed} bowtie2 {al.bowtie2_params(cfg)} -p {threads} -x {idx} -U {reads} 2> {out}.err | {sel}"
    if a == "hisat3n":
        idx = os.path.join(ref_dir, al.hisat3n_index_name(cfg), "h3n")
        return f"{timed} hisat-3n {al.hisat3n_params(cfg)} -p {threads} -x {idx} -U {reads} 2> {out}.err | {sel}"
    if a == "ngm":
        raw = f"{out}.raw.sam"
        sel = sel.replace(f"{SELECT} ", f"{SELECT} --input {raw} ")
        return (f"{timed} ngm {al.ngm_params(cfg)} -t {threads} --no-progress -r {fasta} -q {reads} -o {raw} "
                f"> {out}.err 2>&1 && {sel} && rm -f {raw}")
    if a == "star":
        idx = os.path.join(ref_dir, "star_index")
        prefix = f"{out}.star."
        return (f"{timed} STAR {al.star_params(cfg)} --runThreadN {threads} --genomeDir {idx} "
                f"--outFileNamePrefix {prefix} --readFilesIn {reads} > {out}.err 2>&1 && "
                f"samtools view -h {prefix}Aligned.out.bam | {sel} && rm -f {prefix}Aligned.out.bam")
    raise ValueError(a)


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--reads", required=True)
    ap.add_argument("--ref-dir", required=True)
    ap.add_argument("--outdir", required=True)
    ap.add_argument("--threads", type=int, default=8)
    ap.add_argument("--approaches", default=",".join(APPROACHES))
    ap.add_argument("--dry-run", action="store_true")
    args = ap.parse_args()
    os.makedirs(args.outdir, exist_ok=True)
    defaults = load_yaml(os.path.join(REPO, "config", "default_config.yaml"))
    for name in args.approaches.split(","):
        cfg = normalize_config(merge_config(defaults, {"three_prime_adapter": "A", **APPROACHES[name]}), REPO)
        cmd = command(name, cfg, os.path.abspath(args.reads), args.ref_dir, os.path.abspath(args.outdir),
                      args.threads)
        print(f"[{name}] {cmd}", flush=True)
        if not args.dry_run:
            res = subprocess.run(["bash", "-o", "pipefail", "-c", cmd])
            print(f"[{name}] exit {res.returncode}", flush=True)


if __name__ == "__main__":
    main()
