#!/usr/bin/env python
"""Download the ZFP36 PAR-CLIP test dataset (Mukherjee et al. 2014, Genome Biology).

GEO GSE53185 / GSM1286117 / SRA SRR1046759, 6,361,864 single-end 36 nt reads
(Illumina Genome Analyzer II), fetched from ENA and checked against ENA's MD5.

    python test_data/download_test_data.py            # -> test_data/ZFP36.fq.gz

Replaces the git-lfs copy of the file, which cannot be downloaded because Git
LFS is disabled for the GitHub repository.
"""

import argparse
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "workflow", "scripts"))

from download_reference import download_and_verify  # noqa: E402

DATASETS = {
    "ZFP36": {
        "url": "https://ftp.sra.ebi.ac.uk/vol1/fastq/SRR104/009/SRR1046759/SRR1046759.fastq.gz",
        "md5": "994a564cc8d1043912dc9b2a43f481bb",
        "filename": "ZFP36.fq.gz",
    },
}


def main(argv=None) -> int:
    parser = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    parser.add_argument("--dataset", default="ZFP36", choices=sorted(DATASETS))
    parser.add_argument("--outdir", default=HERE)
    args = parser.parse_args(argv)

    info = DATASETS[args.dataset]
    output = os.path.join(args.outdir, info["filename"])
    if os.path.exists(output) and os.path.getsize(output) > 1000:
        print(f"{output} already exists", file=sys.stderr)
        return 0
    if os.path.exists(output):
        os.remove(output)  # e.g. a leftover git-lfs pointer file

    # MD5 checked via a temporary MD5SUMS-style file understood by download_reference
    md5_file = output + ".md5"
    with open(md5_file, "w") as handle:
        handle.write(f"{info['md5']}  {info['url'].rsplit('/', 1)[-1]}\n")
    try:
        # output ends in .gz -> kept compressed
        download_and_verify(info["url"], md5_file, output)
    finally:
        os.remove(md5_file)
    print(f"downloaded {output}", file=sys.stderr)
    return 0


if __name__ == "__main__":
    sys.exit(main())
