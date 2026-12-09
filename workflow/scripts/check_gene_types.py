"""Snakemake script: report GTF gene types that have no rank in annot_categories.txt."""

import os
import sys

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "lib"))

from clips4u.annotation import gtf_gene_types, unranked_gene_types  # noqa: E402

smk = snakemake  # noqa: F821 - injected by Snakemake

counts = gtf_gene_types(smk.input.gtf)
missing = unranked_gene_types(smk.input.gtf, smk.input.ranks)

with open(smk.output[0], "w") as out:
    out.write(f"GTF: {smk.input.gtf}\nrank file: {smk.input.ranks}\n")
    out.write(f"gene types in GTF: {len(counts)}, genes: {sum(counts.values())}\n")
    if missing:
        out.write("UNRANKED gene types (their overlaps are ignored by the annotation step):\n")
        for gene_type, n in missing.items():
            out.write(f"  {gene_type}\t{n}\n")
    else:
        out.write("all gene types are ranked\n")

if missing:
    print(
        "WARNING: gene types without a rank in " + smk.input.ranks + ": "
        + ", ".join(f"{t} ({n})" for t, n in missing.items())
        + ". Add them to the rank file (see " + smk.output[0] + ").",
        file=sys.stderr,
    )
