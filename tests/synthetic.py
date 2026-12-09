"""Helpers that build small synthetic genomes / BAM files for tests."""

from __future__ import annotations

import random

import pysam

COMP = str.maketrans("ACGTN", "TGCAN")


def revcomp(seq: str) -> str:
    return seq.translate(COMP)[::-1]


def write_fasta(path, chroms: dict) -> str:
    with open(path, "w") as handle:
        for name, seq in chroms.items():
            handle.write(f">{name}\n")
            for i in range(0, len(seq), 60):
                handle.write(seq[i:i + 60] + "\n")
    pysam.faidx(str(path))
    return str(path)


def write_bam(path, chroms: dict, reads: list) -> str:
    """``reads``: dicts with name, chrom, pos (0-based), seq, cigar (tuples), flag, qual (optional)."""
    header = {"HD": {"VN": "1.6", "SO": "unsorted"},
              "SQ": [{"SN": n, "LN": len(s)} for n, s in chroms.items()]}
    tmp = str(path) + ".unsorted.bam"
    with pysam.AlignmentFile(tmp, "wb", header=header) as out:
        for r in reads:
            a = pysam.AlignedSegment(out.header)
            a.query_name = r["name"]
            a.reference_id = out.get_tid(r["chrom"])
            a.reference_start = r["pos"]
            a.query_sequence = r["seq"]
            a.flag = r.get("flag", 0)
            a.mapping_quality = r.get("mapq", 255)
            a.cigartuples = r.get("cigar", [(0, len(r["seq"]))])
            a.query_qualities = pysam.qualitystring_to_array(r.get("qual", "I" * len(r["seq"])))
            out.write(a)
    pysam.sort("-o", str(path), tmp)
    pysam.index(str(path))
    return str(path)


def random_genome(rng: random.Random, n_chrom=2, length=3000) -> dict:
    return {f"chr{i + 1}": "".join(rng.choice("ACGT") for _ in range(length)) for i in range(n_chrom)}


def random_reads(rng: random.Random, chroms: dict, n=800, conv=("T", "C")) -> list:
    """Reads with T>C-biased mismatches, random deletions, Ns, strands, flags and qualities."""
    reads = []
    names = list(chroms)
    for i in range(n):
        chrom = rng.choice(names)
        ref = chroms[chrom]
        length = rng.randint(18, 40)
        pos = rng.randint(0, len(ref) - length - 5)
        reverse = rng.random() < 0.5
        segment = list(ref[pos:pos + length])
        # mismatches in transcript orientation: conversions are frequent
        tx = segment if not reverse else list(revcomp("".join(segment)))
        for j, base in enumerate(tx):
            r = rng.random()
            if base == conv[0] and r < 0.3:
                tx[j] = conv[1]
            elif r < 0.03:
                tx[j] = rng.choice([b for b in "ACGT" if b != base])
            elif r < 0.035:
                tx[j] = "N"
        seq = "".join(tx) if not reverse else revcomp("".join(tx))
        cigar = [(0, length)]
        if rng.random() < 0.15 and length > 10:
            # deletion of 1-2 reference bases in the middle of the read
            k = rng.randint(3, length - 4)
            d = rng.randint(1, 2)
            cigar = [(0, k), (2, d), (0, length - k)]
        flag = 16 if reverse else 0
        x = rng.random()
        if x < 0.03:
            flag |= 0x400  # duplicate -> ignored
        elif x < 0.06:
            flag |= 0x100  # secondary -> ignored
        qual = "".join(chr(33 + rng.randint(2, 40)) for _ in range(length))
        reads.append({"name": f"Read{i}-1", "chrom": chrom, "pos": pos, "seq": seq,
                      "cigar": cigar, "flag": flag, "qual": qual})
    return reads
