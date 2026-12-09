"""Snakemake script: write the PARalyzer ini file for one sample."""

import os
import sys

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "lib"))

from clips4u.paralyzer import render_ini  # noqa: E402

smk = snakemake  # noqa: F821 - injected by Snakemake

text = render_ini(
    smk.params.cfg,
    sam=os.path.abspath(smk.input.sam),
    genome_2bit=os.path.abspath(smk.input.genome_2bit),
    out_prefix=os.path.abspath(smk.params.out_prefix),
)
with open(smk.output.ini, "w") as handle:
    handle.write(text)
