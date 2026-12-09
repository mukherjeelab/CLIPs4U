import csv
import importlib.util
import math
import random

import pysam
import pytest

import add_conv_stats as acs
from synthetic import random_genome, random_reads, write_bam, write_fasta

CHROMS = {"chr1": "ACGTACGTAC" + "T" * 10 + "A" * 10 + "ACGTACGTAC" * 3}


@pytest.fixture
def toy(tmp_path):
    reads = [
        # '+' strand feature over chr1:[10,20) (all T)
        {"name": "r1", "chrom": "chr1", "pos": 10, "seq": "TTCTTTTTTT"},                # T>C conversion
        {"name": "r2", "chrom": "chr1", "pos": 10, "seq": "TTTTTATTTT"},                # T>A mismatch
        {"name": "r3", "chrom": "chr1", "pos": 10, "seq": "CCCCCCCCCC", "flag": 16},    # other strand
        {"name": "r4", "chrom": "chr1", "pos": 10, "seq": "GGGGGGGGGG", "flag": 0x400}, # duplicate
        {"name": "r5", "chrom": "chr1", "pos": 10, "seq": "TTTTTTTTT",                  # deletion at 14
         "cigar": [(0, 4), (2, 1), (0, 5)]},
        # '-' strand feature over chr1:[20,30) (genome A = transcript U)
        {"name": "r6", "chrom": "chr1", "pos": 20, "seq": "AAGAAAAAAA", "flag": 16},    # A>G = T>C on '-'
        {"name": "r7", "chrom": "chr1", "pos": 20, "seq": "AAAAACAAAA", "flag": 16},    # A>C = T>G on '-'
        {"name": "r8", "chrom": "chr1", "pos": 20, "seq": "AAAAAAAAAA", "flag": 16 | 0x100},  # secondary
    ]
    fasta = write_fasta(tmp_path / "genome.fa", CHROMS)
    bam = write_bam(tmp_path / "reads.bam", CHROMS, reads)
    return pysam.AlignmentFile(bam), pysam.FastaFile(fasta), bam, fasta


def test_group_stats_plus(toy):
    bam, fasta, *_ = toy
    st = acs.group_stats(bam, fasta, "chr1", 10, 20, "+")
    assert st["T_match"] == 27
    assert st["T_C"] == 1
    assert st["T_A"] == 1
    assert st["T_del"] == 1
    assert sum(v for k, v in st.items() if not k.startswith("T_")) == 0


def test_group_stats_minus_is_reported_in_transcript_orientation(toy):
    bam, fasta, *_ = toy
    st = acs.group_stats(bam, fasta, "chr1", 20, 30, "-")
    assert st["T_match"] == 18
    assert st["T_C"] == 1
    assert st["T_G"] == 1
    assert st["A_match"] == 0


def test_non_conversion_mismatches(toy):
    bam, fasta, *_ = toy
    assert acs.non_conversion_mismatches(bam, fasta, "chr1", 10, 20, "+", "T>C") == 1
    assert acs.non_conversion_mismatches(bam, fasta, "chr1", 20, 30, "-", "T>C") == 1
    # with G>A as the expected conversion, the T>C event becomes a mismatch too
    assert acs.non_conversion_mismatches(bam, fasta, "chr1", 10, 20, "+", "G>A") == 2


def test_paralyzer_interval():
    # PARalyzer: 1-based inclusive -> pysam: 0-based half-open
    assert acs.paralyzer_interval("11", "20") == (10, 20)


def test_paralyzer_coordinates_are_one_based(toy, tmp_path):
    """A window one base too far upstream (old behaviour) would see the A at 0-based 9."""
    bam, fasta, *_ = toy
    start, end = acs.paralyzer_interval(11, 20)
    assert fasta.fetch("chr1", start, end) == "T" * 10
    st = acs.group_stats(bam, fasta, "chr1", start, end, "+")
    assert st["C_match"] == 0  # 0-based 9 is a 'C' in ACGTACGTAC


def test_conversion_specificity():
    assert acs.conversion_specificity(4, 1) == 2.0
    assert acs.conversion_specificity(4, 0) == 2.0  # zero is clamped to 1
    assert acs.conversion_specificity(1, 4) == -2.0


def _write_paralyzer_files(tmp_path):
    groups = tmp_path / "s.groups"
    groups.write_text(
        "Chromosome,Strand,GroupStart,GroupEnd,GroupID,GroupSequence,ReadCount,ConversionLocationCount,ConversionEventCount,NonConversionEventCount\n"
        "chr1,+,11,20,G1,TTTTTTTTTT,3,1,1,1\n"
        "chr1,-,21,30,G2,TTTTTTTTTT,2,1,1,1\n"
    )
    clusters = tmp_path / "s.clusters"
    clusters.write_text(
        "Chromosome,Strand,ClusterStart,ClusterEnd,ClusterID,ClusterSequence,ReadCount,ModeLocation,ModeScore,ConversionLocationCount,ConversionEventCount,NonConversionEventCount\n"
        "chr1,+,11,20,G1-1,TTTTTTTTTT,3,12,0.5,1,4,1\n"
        "chr1,-,21,30,G2-1,TTTTTTTTTT,2,22,0.5,1,1,1\n"
    )
    return str(groups), str(clusters)


@pytest.mark.parametrize("threads", [1, 2])
def test_cli_outputs(toy, tmp_path, threads):
    _, _, bam, fasta = toy
    groups, clusters = _write_paralyzer_files(tmp_path)
    og, oc = tmp_path / "g.tsv", tmp_path / "c.tsv"
    acs.main(["--bamfile", bam, "--groups", groups, "--clusters", clusters, "--genome", fasta,
              "--out-groups", str(og), "--out-clusters", str(oc), "--threads", str(threads), "--conv", "T>C"])
    g = list(csv.DictReader(og.open(), delimiter="\t"))
    assert list(g[0])[:7] == ["Chromosome", "Strand", "GroupStart", "GroupEnd", "GroupID", "GroupSequence", "ReadCount"]
    assert len(g[0]) == 7 + 20
    assert g[0]["T_C"] == "1" and g[0]["T_del"] == "1"
    c = list(csv.DictReader(oc.open(), delimiter="\t"))
    assert list(c[0])[-2:] == ["NonT2CConversionCount", "conversion_specificity"]
    assert c[0]["NonT2CConversionCount"] == "1"
    assert float(c[0]["conversion_specificity"]) == 2.0
    assert float(c[1]["conversion_specificity"]) == 0.0


def test_cli_ga_column_name(toy, tmp_path):
    _, _, bam, fasta = toy
    groups, clusters = _write_paralyzer_files(tmp_path)
    oc = tmp_path / "c.tsv"
    acs.main(["--bamfile", bam, "--groups", groups, "--clusters", clusters, "--genome", fasta,
              "--out-groups", str(tmp_path / "g.tsv"), "--out-clusters", str(oc), "--conv", "G>A"])
    assert "NonG2AConversionCount" in oc.read_text().splitlines()[0]


def test_empty_paralyzer_output(toy, tmp_path):
    _, _, bam, fasta = toy
    (tmp_path / "e.groups").write_text("")
    (tmp_path / "e.clusters").write_text("")
    og, oc = tmp_path / "g.tsv", tmp_path / "c.tsv"
    acs.main(["--bamfile", bam, "--groups", str(tmp_path / "e.groups"), "--clusters", str(tmp_path / "e.clusters"),
              "--genome", fasta, "--out-groups", str(og), "--out-clusters", str(oc)])
    assert len(og.read_text().splitlines()) == 1
    assert len(oc.read_text().splitlines()) == 1


# ------------------------------------------------------------- regression vs. old implementation

pysamstats_available = importlib.util.find_spec("pysamstats") is not None


@pytest.mark.skipif(not pysamstats_available, reason="pysamstats not installed")
@pytest.mark.parametrize("seed", [1, 2, 3])
def test_matches_legacy_pysamstats_implementation(tmp_path, seed):
    """The rewrite must give exactly the numbers of the original script."""
    from legacy import add_conv_stats_v1 as legacy

    rng = random.Random(seed)
    chroms = random_genome(rng)
    fasta = write_fasta(tmp_path / "genome.fa", chroms)
    bam = write_bam(tmp_path / "reads.bam", chroms, random_reads(rng, chroms))
    b, f = pysam.AlignmentFile(bam), pysam.FastaFile(fasta)

    for _ in range(40):
        chrom = rng.choice(list(chroms))
        start = rng.randint(0, len(chroms[chrom]) - 200)
        end = start + rng.randint(5, 150)
        strand = rng.choice("+-")

        # groups
        line = f"{chrom},{strand},{start},{end},G,SEQ,7,0,0,0\n"
        old = legacy.process_group_line(line, bam, fasta).rstrip("\n").split("\t")
        new = acs.group_stats(b, f, chrom, start, end, strand)
        assert [int(x) for x in old[7:]] == [new[c] for c in acs.GROUP_STAT_COLUMNS]

        # clusters
        for conv in ("T>C", "G>A"):
            events = rng.randint(1, 50)
            line = f"{chrom},{strand},{start},{end},C,SEQ,7,0,0,1,{events},0\n"
            old = legacy.process_clust_line(line, bam, fasta, conv).rstrip("\n").split("\t")
            non_conv = acs.non_conversion_mismatches(b, f, chrom, start, end, strand, conv)
            assert int(old[12]) == max(non_conv, 1)
            assert math.isclose(float(old[13]), acs.conversion_specificity(events, non_conv))
