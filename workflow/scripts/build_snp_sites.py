#!/usr/bin/env python
"""SNVs that mimic the PAR-CLIP conversion (Phase 2.5).

    build_snp_sites.py --vcf variants.vcf.gz --conversion "T>C" --fai genome.fa.fai \
        [--alias chromAlias.txt] --label snp:dbSNP --output snp_sites.bed.gz

T>C: REF T / ALT C -> + strand, REF A / ALT G -> - strand (G>A analogously).
Chromosome names are translated to the genome's names (UCSC chromAlias), so
Ensembl-style VCFs (1, X, MT) work with GENCODE genomes (chr1, chrX, chrM).
Output: bgzip-compressed, tabix-indexed BED6.
"""

from __future__ import annotations

import argparse
import os
import sys

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "lib"))

from clips4u.annotation import chrom_name_map, read_fai_names  # noqa: E402
from clips4u.convmask import open_text, vcf_conversion_sites  # noqa: E402


def write_bed_gz(rows, output: str) -> int:
    """Sort (external ``sort``, low memory), de-duplicate, bgzip and tabix-index BED6 rows
    (chrom, start0, end, label, strand)."""
    import subprocess

    import pysam

    raw = output + ".unsorted"
    tmp = output[:-3] if output.endswith(".gz") else output + ".tmp"
    with open(raw, "w") as out:
        for chrom, start, end, label, strand in rows:
            out.write(f"{chrom}\t{start}\t{end}\t{label}\t0\t{strand}\n")
    env = dict(os.environ, LC_ALL="C")
    subprocess.run(["sort", "-k1,1", "-k2,2n", "-k6,6", "-u", "-S", "1G", "-T", os.path.dirname(os.path.abspath(output)),
                    "-o", tmp, raw], check=True, env=env)
    os.remove(raw)
    with open(tmp) as handle:
        n = sum(1 for _ in handle)
    pysam.tabix_compress(tmp, output, force=True)
    os.remove(tmp)
    pysam.tabix_index(output, preset="bed", force=True)
    return n


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--vcf", nargs="+", required=True)
    ap.add_argument("--conversion", default="T>C")
    ap.add_argument("--fai", required=True)
    ap.add_argument("--alias")
    ap.add_argument("--label", default="snp")
    ap.add_argument("--output", required=True)
    args = ap.parse_args(argv)

    name_map = chrom_name_map(args.alias, read_fai_names(args.fai))
    def rows():
        for vcf in args.vcf:
            with open_text(vcf) as handle:
                for c, p, s, lab in vcf_conversion_sites(handle, args.conversion, name_map, args.label):
                    yield c, p, p + 1, lab, s

    n = write_bed_gz(rows(), args.output)
    print(f"{n} conversion-like SNV positions ({args.conversion}) written to {args.output}", file=sys.stderr)
    return 0


if __name__ == "__main__":
    sys.exit(main())
