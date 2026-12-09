"""Generate a tiny synthetic PAR-CLIP project (genome, GTF, FASTQ, config).

Binding sites are placed on both strands; reads covering them carry T>C
conversions (in transcript orientation) at two crosslink positions, reads
elsewhere are background without conversions. The 3' adapter is appended to
every insert. Can be used from tests or on the command line::

    python tests/make_synthetic_project.py OUTDIR
"""

from __future__ import annotations

import gzip
import os
import random
import sys

import yaml

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from synthetic import revcomp, write_fasta  # noqa: E402

ADAPTER3 = "TGGAATTCTCGGGTGCCAAGG"
READ_LEN = 50


def make_project(outdir: str, seed: int = 7, n_sites: int = 6, reads_per_site: int = 150,
                 background: int = 400, samples=("siteA", "siteB")) -> dict:
    rng = random.Random(seed)
    os.makedirs(outdir, exist_ok=True)
    data = os.path.join(outdir, "data")
    work = os.path.join(outdir, "work")
    os.makedirs(data, exist_ok=True)
    os.makedirs(work, exist_ok=True)

    chroms = {"chr1": "".join(rng.choice("ACGT") for _ in range(20000)),
              "chr2": "".join(rng.choice("ACGT") for _ in range(15000))}
    genome = write_fasta(os.path.join(data, "genome.fa"), chroms)

    # binding sites: (chrom, centre, strand)
    sites = []
    for i in range(n_sites):
        chrom = "chr1" if i % 2 == 0 else "chr2"
        centre = 1000 + i * 2000 + rng.randint(0, 300)
        strand = "+" if i % 3 else "-"
        sites.append((chrom, centre, strand))

    gtf_lines = []
    for i, (chrom, centre, strand) in enumerate(sites):
        start, end = centre - 400, centre + 400
        attrs = f'gene_id "G{i}"; transcript_id "T{i}"; gene_type "protein_coding"; gene_name "GENE{i}";'
        gtf_lines.append(f"{chrom}\tsynthetic\tgene\t{start}\t{end}\t.\t{strand}\t.\t{attrs}")
        gtf_lines.append(f"{chrom}\tsynthetic\ttranscript\t{start}\t{end}\t.\t{strand}\t.\t{attrs}")
        gtf_lines.append(f"{chrom}\tsynthetic\texon\t{start}\t{end}\t.\t{strand}\t.\t{attrs}")
    gtf = os.path.join(data, "genes.gtf")
    with open(gtf, "w") as handle:
        handle.write("\n".join(gtf_lines) + "\n")

    def tx_seq(chrom, start, length, strand):
        seq = chroms[chrom][start:start + length]
        return seq if strand == "+" else revcomp(seq)

    fastqs = {}
    for s_idx, sample in enumerate(samples):
        records = []
        n = 0
        for chrom, centre, strand in sites:
            # two crosslink positions near the centre = first T's in transcript orientation
            for _ in range(reads_per_site):
                length = rng.randint(20, 32)
                start = centre - rng.randint(5, length - 5)
                insert = list(tx_seq(chrom, start, length, strand))
                t_positions = [j for j, b in enumerate(insert) if b == "T"]
                if t_positions and rng.random() < 0.7:
                    j = rng.choice(t_positions[:3]) if rng.random() < 0.8 else rng.choice(t_positions)
                    insert[j] = "C"
                records.append("".join(insert))
                n += 1
        for _ in range(background):
            chrom = rng.choice(list(chroms))
            length = rng.randint(20, 32)
            start = rng.randint(0, len(chroms[chrom]) - length - 1)
            records.append(tx_seq(chrom, start, length, rng.choice("+-")))
        rng.shuffle(records)
        path = os.path.join(work, f"{sample}.fq.gz")
        with gzip.open(path, "wt") as handle:
            for i, insert in enumerate(records):
                read = (insert + ADAPTER3 + "A" * READ_LEN)[:READ_LEN]
                handle.write(f"@{sample}_{i}\n{read}\n+\n{'I' * len(read)}\n")
        fastqs[sample] = path

    config = {
        "three_prime_adapter": ADAPTER3,
        "genome_fasta": genome,
        "gtf": gtf,
        "resources_dir": os.path.join(outdir, "resources"),
        "threads": 2,
        "paralyzer_memory": "1G",
        "cutadapt_params1": "-m 18 -M 40",
    }
    config_path = os.path.join(outdir, "config.yaml")
    with open(config_path, "w") as handle:
        yaml.safe_dump(config, handle)
    return {"work": work, "config": config_path, "genome": genome, "gtf": gtf, "sites": sites,
            "fastqs": fastqs, "chroms": chroms}


if __name__ == "__main__":
    info = make_project(sys.argv[1])
    print(f"work dir: {info['work']}\nconfig:   {info['config']}")
