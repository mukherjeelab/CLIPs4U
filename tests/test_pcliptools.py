"""PCLIPtools reimplementation (Phase 5.1).

The upstream comparison runs ``pcliptools-cluster`` v0.7.3 on the same synthetic BAM and requires
``PCLIPTOOLS_UPSTREAM`` (path to the upstream ``bin/`` directory) plus samtools, bedtools, gawk and R
with dplyr; it is skipped otherwise.
"""

from __future__ import annotations

import csv
import math
import os
import random
import shutil
import subprocess

import pysam
import pytest

from clips4u import pcliptools as pc

COMP = str.maketrans("ACGT", "TGCA")


def _write_fasta(path, seqs):
    with open(path, "w") as fh:
        for name, seq in seqs.items():
            fh.write(f">{name}\n")
            for i in range(0, len(seq), 60):
                fh.write(seq[i:i + 60] + "\n")
    pysam.faidx(str(path))


def make_dataset(tmp_path, seed=7, chroms=("chr1", "chr2"), n_sites=60):
    """Synthetic genome + BAM: crosslink sites on both strands, T>C at the site, background mismatches,
    low base qualities, deletions, multimappers (MAPQ 1), secondary alignments, long covered regions."""
    rng = random.Random(seed)
    seqs = {c: "".join(rng.choice("ACGT") for _ in range(6000)) for c in chroms}
    fasta = tmp_path / "genome.fa"
    _write_fasta(fasta, seqs)
    records = []
    rid = 0
    for _ in range(n_sites):
        chrom = rng.choice(chroms)
        strand = rng.choice("+-")
        seq = seqs[chrom]
        site = rng.randrange(200, 5700)
        width = rng.choice([30, 40, 70, 120])  # >50 nt regions are split into windows
        n_reads = rng.choice([2, 3, 5, 10, 25])
        tc_rate = rng.choice([0.0, 0.2, 0.6])
        for _ in range(n_reads):
            length = rng.randint(18, 35)
            start = site + rng.randint(-width // 2, width // 2)
            ref = seq[start:start + length]
            read = list(ref)
            for i, b in enumerate(ref):
                u = rng.random()
                if strand == "+" and b == "T" and u < tc_rate * 0.3:
                    read[i] = "C"
                elif strand == "-" and b == "A" and u < tc_rate * 0.3:
                    read[i] = "G"
                elif u > 0.985:
                    read[i] = rng.choice([x for x in "ACGT" if x != b])
            quals = [40] * length
            if rng.random() < 0.2:
                quals[rng.randrange(length)] = 10
            cigar = f"{length}M"
            if rng.random() < 0.05 and length > 24:  # deletion of 2 nt after 10 aligned bases
                del read[10:12]
                del quals[10:12]
                cigar = f"10M2D{length - 12}M"
            rid += 1
            mapq = 1 if rng.random() < 0.1 else 255
            records.append((chrom, start, strand, "".join(read), quals, cigar, mapq, False, rid))
            if rng.random() < 0.05:  # secondary alignment elsewhere
                records.append((chrom, rng.randrange(100, 5800), strand, "".join(read), quals, cigar,
                                mapq, True, rid))
    header = {"HD": {"VN": "1.6", "SO": "coordinate"},
              "SQ": [{"SN": c, "LN": len(seqs[c])} for c in chroms]}
    unsorted = tmp_path / "unsorted.bam"
    with pysam.AlignmentFile(str(unsorted), "wb", header=header) as out:
        for chrom, start, strand, read, quals, cigar, mapq, secondary, rid in records:
            a = pysam.AlignedSegment(out.header)
            a.query_name = f"Read{rid}-{1 + rid % 3}"
            a.reference_id = out.get_tid(chrom)
            a.reference_start = start
            a.flag = (16 if strand == "-" else 0) | (256 if secondary else 0)
            a.mapping_quality = mapq
            a.cigarstring = cigar
            a.query_sequence = read
            a.query_qualities = pysam.qualitystring_to_array("".join(chr(q + 33) for q in quals))
            out.write(a)
    bam = tmp_path / "reads.bam"
    pysam.sort("-o", str(bam), str(unsorted))
    pysam.index(str(bam))
    return bam, fasta, seqs


# ----------------------------------------------------------------------------- unit tests
def test_cut_windows():
    p = pc.Params()
    assert pc.cut_windows(0, 120, p) == [(0, 50), (50, 100), (100, 120)]
    assert pc.cut_windows(0, 109, p) == [(0, 50), (50, 100)]  # 9 nt remainder dropped
    assert pc.cut_windows(5, 15, p) == []


def test_runs():
    import numpy as np
    assert pc.runs(np.array([0, 1, 1, 0, 1], dtype=bool)) == [(1, 3), (4, 5)]
    assert pc.runs(np.zeros(3, dtype=bool)) == []


def test_poisson_and_bh_match_r():
    # R: poisson.test(5, 100, 0.01, alternative = "greater")$p.value = 0.003659847
    assert pc.poisson_upper(5, 1.0) == pytest.approx(0.003659847, rel=1e-6)
    # large counts: 1 - ppois(149, 120) = 0.004811...
    exact = 1 - sum(math.exp(k * math.log(120) - 120 - math.lgamma(k + 1)) for k in range(150))
    assert pc.poisson_upper(150, 120.0) == pytest.approx(exact, rel=1e-9)
    assert pc.poisson_upper(0, 3.0) == 1.0
    assert pc.poisson_upper(2, 0.0) == 0.0
    # R: p.adjust(c(0.01, 0.04, 0.03, 0.2), "BH") = 0.04000000 0.05333333 0.05333333 0.20000000
    assert pc.bh_adjust([0.01, 0.04, 0.03, 0.2]) == pytest.approx([0.04, 0.16 / 3, 0.16 / 3, 0.2])
    assert pc.dpois(2, 1.0) == pytest.approx(math.exp(-1) / 2)


def test_copies():
    assert pc.copies("Read12-7") == 7
    assert pc.copies("SRR1.5") == 1


def _scan(bam, fasta, **kw):
    with pysam.AlignmentFile(str(bam)) as b, pysam.FastaFile(str(fasta)) as f:
        return pc.call(b, f, pc.Params(**kw))


def test_single_window_counts(tmp_path):
    """Hand-checked window: 3 plus-strand reads, two T>C at one position, one other mismatch,
    one low-quality base, one MAPQ-1 read that counts for coverage but not for mismatches."""
    seq = "G" * 20 + "ACGTTACGTACGTTAGCATG" + "G" * 20
    _write_fasta(tmp_path / "g.fa", {"chrA": seq})
    header = {"HD": {"VN": "1.6", "SO": "coordinate"}, "SQ": [{"SN": "chrA", "LN": len(seq)}]}
    ref = seq[20:40]
    reads = [
        (ref[:3] + "C" + ref[4:], 255, [40] * 20),   # T>C at 23
        (ref[:3] + "C" + ref[4:], 255, [40] * 20),   # T>C at 23
        (ref[:7] + "A" + ref[8:], 255, [40] * 7 + [5] + [40] * 12),  # G>A at 27 but low quality
        (ref[:9] + "T" + ref[10:], 255, [40] * 20),  # C>T at 29 (other)
        (ref[:3] + "C" + ref[4:], 1, [40] * 20),     # multimapper: coverage only
    ]
    with pysam.AlignmentFile(str(tmp_path / "r.bam"), "wb", header=header) as out:
        for i, (s, mapq, q) in enumerate(reads):
            a = pysam.AlignedSegment(out.header)
            a.query_name, a.reference_id, a.reference_start = f"Read{i}-2", 0, 20
            a.flag, a.mapping_quality, a.cigarstring = 0, mapq, "20M"
            a.query_sequence, a.query_qualities = s, pysam.qualitystring_to_array("".join(chr(x + 33) for x in q))
            out.write(a)
    pysam.index(str(tmp_path / "r.bam"))
    windows, result, rate = _scan(tmp_path / "r.bam", tmp_path / "g.fa", min_depth=3, min_width=11)
    assert len(windows) == 1
    w = windows[0]
    assert (w.start, w.end, w.strand, w.name) == (20, 40, "+", "forward_rg_1")
    assert w.total_coverage == 4 * 20 - 1  # 4 MAPQ-passing reads, one base below BQ 20
    assert w.read_depth == 4
    assert (w.count_t2c, w.count_non_t2c, w.loc_t2c) == (2, 1, 1)
    assert w.mode_pos == 23 and w.mode_score == pytest.approx(0.5)
    assert w.read_count == 8  # 4 MAPQ-passing reads x 2 copies
    assert result.genome_error_rate == pytest.approx(1 / 79 / 11)
    assert rate == pytest.approx(1 / 79 / 11)  # windows rate (1/79) is larger
    assert w.p_value == round(pc.poisson_upper(2, 79 * rate), 3)


def test_reverse_strand_and_odd_names(tmp_path):
    """Minus-strand conversions are A>G in the genome; chromosome names with A/C/G/T letters work
    (upstream's ``tr`` complements them)."""
    bam, fasta, seqs = make_dataset(tmp_path, chroms=("ext_tRNA-Ala-AGC-1", "chrUn_GL000220v1"))
    windows, result, _ = _scan(bam, fasta)
    assert {w.chrom for w in windows} == {"ext_tRNA-Ala-AGC-1", "chrUn_GL000220v1"}
    minus = [w for w in windows if w.strand == "-"]
    assert minus and all(w.count_t2c >= 1 for w in minus)
    for w in minus:
        genome = seqs[w.chrom][w.start:w.end]
        assert w.sequence == genome.translate(COMP)[::-1]
        assert seqs[w.chrom][w.mode_pos] == "A"


def test_script_outputs(tmp_path):
    bam, fasta, _ = make_dataset(tmp_path)
    script = os.path.join(os.path.dirname(__file__), "..", "workflow", "scripts", "pcliptools_call.py")
    subprocess.run(["python", script, "--bam", str(bam), "--fasta", str(fasta), "--out-prefix",
                    str(tmp_path / "s")], check=True, capture_output=True)
    with open(tmp_path / "s.groups") as fh:
        groups = list(csv.DictReader(fh))
    with open(tmp_path / "s.clusters") as fh:
        clusters = list(csv.DictReader(fh))
    with open(tmp_path / "s.resulting-metrics.tsv") as fh:
        stats = list(csv.DictReader(fh, delimiter="\t"))
    assert len(groups) == len(stats) > len(clusters) > 0
    assert set(clusters[0]) == set(pc.CLUSTER_COLUMNS)
    fdr = {r["group_name"]: float(r["FDR"]) for r in stats}
    assert all(fdr[c["ClusterID"]] <= 0.05 for c in clusters)
    c = clusters[0]
    assert int(c["ClusterEnd"]) - int(c["ClusterStart"]) + 1 == len(c["ClusterSequence"])


# ----------------------------------------------------------------------------- upstream comparison
UPSTREAM = os.environ.get("PCLIPTOOLS_UPSTREAM", "")


def _upstream_ready():
    tools = ["samtools", "bedtools", "Rscript", "gawk"]
    return UPSTREAM and os.path.exists(os.path.join(UPSTREAM, "pcliptools-cluster")) and all(
        shutil.which(t) for t in tools)


@pytest.mark.integration
@pytest.mark.skipif(not _upstream_ready(), reason="PCLIPTOOLS_UPSTREAM / samtools / bedtools / R not available")
@pytest.mark.parametrize("seed", [7, 11])
def test_matches_upstream(tmp_path, seed):
    bam, fasta, seqs = make_dataset(tmp_path, seed=seed, n_sites=120)
    gtf = tmp_path / "genes.gtf"
    with open(gtf, "w") as fh:  # minimal Ensembl-style GTF (upstream refuses to run without one)
        for c in seqs:
            fh.write(f'{c.replace("chr", "")}\tx\texon\t1\t6000\t.\t+\t.\tgene_id "G{c}"; '
                     f'gene_name "G{c}"; gene_biotype "lncRNA";\n')
    subprocess.run(["bash", os.path.join(UPSTREAM, "pcliptools-cluster"), "-b", str(bam), "-n", "up",
                    "-g", str(gtf), "-f", str(fasta), "-t", "2"], cwd=tmp_path, check=True,
                   capture_output=True)
    with open(tmp_path / "up.readgroup-stat.tsv") as fh:
        up = {(r["chr"], int(r["start"]), int(r["end"]), r["strand"]): r
              for r in csv.DictReader(fh, delimiter="\t", fieldnames=pc.STAT_COLUMNS) if r["chr"] != "#chr"}
    windows, _, _ = _scan(bam, fasta)
    ours = {(w.chrom, w.start, w.end, w.strand): w for w in windows}
    assert len(up) > 20
    assert set(ours) == set(up)
    for key, w in ours.items():
        u = up[key]
        assert w.name == u["group_name"]
        assert w.read_depth == pytest.approx(float(u["read_depth"]))
        assert (w.total_coverage, w.count_t2c, w.count_non_t2c) == (
            int(u["total_coverage"]), int(u["count_T2C"]), int(u["count_nonT2C"])), key
        assert w.loc_t2c == int(u["loc_T2C"])
        for ours_v, col in ((w.pois_prob_t2c, "pois_prob_T2C"), (w.pois_prob_non_t2c, "pois_prob_nonT2C"),
                            (w.p_value, "pois_test"), (w.fdr, "FDR")):
            assert ours_v == pytest.approx(float(u[col]), abs=1e-3 + 1e-9), (key, col)
