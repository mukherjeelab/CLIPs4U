"""tRNA / rRNA handling: discard regions, summary for the report, motif input (Phase 2.6)."""

import csv
import gzip
import subprocess

import pysam
import pytest

import build_small_rna_regions as bsr
import filter_alignments as fa
import motif_input_bed as mib
import small_rna_summary as srs
from clips4u.convmask import Regions
from conftest import have_tools
from synthetic import write_bam, write_fasta


def test_regions_overlap_is_strand_aware():
    r = Regions([("c", 10, 20, "+"), ("c", 15, 30, "+"), ("c", 50, 60, "-")])
    assert len(r) == 2  # 10-20 and 15-30 merged
    assert r.overlaps("c", "+", 29, 40) and r.overlaps("c", "+", 0, 11)
    assert not r.overlaps("c", "+", 30, 40) and not r.overlaps("c", "+", 0, 10)
    assert not r.overlaps("c", "-", 10, 20) and r.overlaps("c", "-", 55, 56)
    assert not r.overlaps("other", "+", 0, 100)


def _table(path, rows):
    cols = ["seqnames", "start", "end", "strand", "gene_id", "gene_name", "gene_type", "transcript_type",
            "source", "exon_starts", "exon_ends"]
    with gzip.open(path, "wt") as out:
        out.write("\t".join(cols) + "\n")
        for r in rows:
            out.write("\t".join(r.get(c, "") for c in cols) + "\n")


def test_build_small_rna_regions(tmp_path):
    trna, rep = tmp_path / "t.tsv.gz", tmp_path / "r.tsv.gz"
    _table(trna, [{"seqnames": "chr1", "start": "11", "end": "80", "strand": "-", "gene_name": "tRNA-Ala-AGC-1-1",
                   "gene_type": "tRNA"},
                  {"seqnames": "chr1", "start": "200", "end": "270", "strand": "+", "gene_name": "tRNA-Und-NNN-1-1",
                   "gene_type": "Pseudo_tRNA"}])
    _table(rep, [{"seqnames": "chr2", "start": "1", "end": "100", "strand": "+", "gene_name": "LSU-rRNA_Hsa",
                  "gene_type": "repeat", "transcript_type": "rRNA"},
                 {"seqnames": "chr2", "start": "300", "end": "600", "strand": "+", "gene_name": "AluY",
                  "gene_type": "repeat", "transcript_type": "SINE"}])
    gtf = tmp_path / "a.gtf"
    gtf.write_text('chrM\tx\texon\t5\t70\t.\t+\t.\tgene_id "m"; transcript_id "mt"; gene_type "Mt_tRNA"; gene_name "MT-TF";\n'
                   'chr3\tx\texon\t5\t70\t.\t+\t.\tgene_id "p"; transcript_id "pt"; gene_type "protein_coding"; gene_name "X";\n')
    manifest = tmp_path / "m.tsv"
    manifest.write_text("contig\tclass\tlength\tn_members\tn_genomic_copies\tmembers\tfeatures\n"
                        "ext_tRNA-Ala-AGC-1\ttrna\t75\t1\t1\tx\t\next_RNU1-1\tncrna\t164\t1\t1\tx\t\n")
    out = tmp_path / "regions.bed"
    assert bsr.main(["--gtf", str(gtf), "--trna-table", str(trna), "--repeats-table", str(rep),
                     "--manifest", str(manifest), "--output", str(out)]) == 0
    rows = [ln.split("\t")[:4] + [ln.rstrip().split("\t")[5]] for ln in out.read_text().splitlines()]
    assert rows == [["chr1", "10", "80", "tRNA-Ala-AGC-1-1", "-"], ["chr2", "0", "100", "LSU-rRNA_Hsa", "+"],
                    ["chrM", "4", "70", "MT-TF", "+"], ["ext_tRNA-Ala-AGC-1", "0", "75", "ext_tRNA-Ala-AGC-1", "+"]]


@pytest.mark.skipif(not have_tools("samtools"), reason="samtools not on PATH")
def test_filter_alignments_discards_sense_small_rna_reads(tmp_path):
    chroms = {"c": "ACGT" * 50}
    reads = [{"name": "sense", "chrom": "c", "pos": 20, "seq": chroms["c"][20:40]},
             {"name": "antisense", "chrom": "c", "pos": 20, "seq": chroms["c"][20:40], "flag": 16},
             {"name": "outside", "chrom": "c", "pos": 120, "seq": chroms["c"][120:140]}]
    bam = write_bam(tmp_path / "a.bam", chroms, reads)
    fasta = write_fasta(tmp_path / "ref.fa", chroms)
    sam = tmp_path / "in.sam"
    subprocess.run(f"samtools calmd -S <(samtools view -h {bam}) {fasta} > {sam}", shell=True, check=True,
                   executable="/bin/bash", capture_output=True)
    regions = tmp_path / "r.bed"
    regions.write_text("c\t30\t60\ttRNA\t0\t+\n")
    out, stats = tmp_path / "out.sam", tmp_path / "s.tsv"
    assert fa.main(["--sam", str(sam), "--output", str(out), "--stats", str(stats),
                    "--discard-regions", str(regions)]) == 0
    assert sorted(r.query_name for r in pysam.AlignmentFile(str(out))) == ["antisense", "outside"]
    assert "alignments_discarded_small_rna\t1" in stats.read_text()


ANNOT_COLS = ["chromosome", "start", "end", "strand", "ClusterCoords", "ClusterID", "ClusterSequence", "ReadCount",
              "gene_id", "gene_type", "gene_name", "mRNA_region", "repeat_type", "conversion_specificity"]
CLUSTERS = [
    ("ext_tRNA-Ala-AGC-1", "tRNA_mature", "tRNA-Ala-AGC-1", "", 50),
    ("ext_tRNA-Ala-AGC-2", "tRNA_mature", "tRNA-Ala-AGC-2", "", 10),
    ("chr6", "tRNA", "tRNA-Ala-AGC-3-1", "", 5),
    ("ext_MT-TF", "Mt_tRNA_mature", "MT-TF", "", 7),
    ("ext_rRNA45S", "rRNA_45S", "45S_18S", "", 30),
    ("chr21", "repeat", "LSU-rRNA_Hsa", "rRNA", 4),
    ("chr1", "rRNA", "RNA5S1", "", 3),
    ("chr2", "repeat", "AluY", "SINE", 9),
    ("chr3", "protein_coding", "GAPDH", "threeUTRs", 100),
]


def _annot(tmp_path):
    path, stats = tmp_path / "annot.tsv", tmp_path / "stats.tsv"
    with open(path, "w") as out, open(stats, "w") as st:
        out.write("\t".join(ANNOT_COLS) + "\n")
        st.write("ClusterID\tConversionEventCount\n")
        for i, (chrom, gtype, name, rtype, reads) in enumerate(CLUSTERS):
            row = dict.fromkeys(ANNOT_COLS, "")
            row.update(chromosome=chrom, start="10", end="40", strand="+", ClusterID=f"G{i}.1", ReadCount=str(reads),
                       gene_type=gtype, gene_name=name, repeat_type=rtype)
            out.write("\t".join(row[c] for c in ANNOT_COLS) + "\n")
            st.write(f"G{i}.1\t{reads // 2}\n")
    return path, stats


def test_small_rna_summary_tables(tmp_path):
    annot, stats = _annot(tmp_path)
    assert srs.main(["--clusters", str(annot), "--stats", str(stats), "--outdir", str(tmp_path / "o"),
                     "--sample", "S"]) == 0
    trna = list(csv.DictReader(open(tmp_path / "o" / "S_trna_isotypes.tsv"), delimiter="\t"))
    assert [(r["compartment"], r["isotype"], r["anticodon"], r["origin"], r["clusters"], r["reads"]) for r in trna] == [
        ("nuclear", "Ala", "AGC", "contig", "2", "60"), ("mt", "F", "", "contig", "1", "7"),
        ("nuclear", "Ala", "AGC", "genome", "1", "5")]
    rrna = {(r["region"], r["origin"]): r["reads"]
            for r in csv.DictReader(open(tmp_path / "o" / "S_rrna_regions.tsv"), delimiter="\t")}
    assert rrna == {("18S", "contig"): "30", ("LSU (28S/5.8S) copy", "genome"): "4", ("5S", "genome"): "3"}


def test_motif_input_excludes_small_rna(tmp_path):
    annot, _ = _annot(tmp_path)
    bed = tmp_path / "f.bed"
    bed.write_text("".join(f"{c[0]}\t9\t40\tG{i}.1\t60\t+\n" for i, c in enumerate(CLUSTERS)))
    out = tmp_path / "m.bed"
    assert mib.main(["--bed", str(bed), "--clusters", str(annot), "--exclude-small-rna", "--output", str(out)]) == 0
    assert [ln.split("\t")[3] for ln in out.read_text().splitlines()] == ["G7.1", "G8.1"]  # AluY, GAPDH
    assert mib.main(["--bed", str(bed), "--clusters", str(annot), "--output", str(out)]) == 0
    assert len(out.read_text().splitlines()) == len(CLUSTERS)


def test_motif_input_max_clusters(tmp_path):
    """Phase 6: the N clusters with most reads, in BED order."""
    annot, _ = _annot(tmp_path)
    bed = tmp_path / "f.bed"
    bed.write_text("".join(f"{c[0]}\t9\t40\tG{i}.1\t60\t+\n" for i, c in enumerate(CLUSTERS)))
    out = tmp_path / "m.bed"
    ids = lambda: [ln.split("\t")[3] for ln in out.read_text().splitlines()]  # noqa: E731
    assert mib.main(["--bed", str(bed), "--clusters", str(annot), "--max-clusters", "3", "--output", str(out)]) == 0
    assert ids() == ["G0.1", "G4.1", "G8.1"]  # 50, 30, 100 reads
    assert mib.main(["--bed", str(bed), "--clusters", str(annot), "--exclude-small-rna", "--max-clusters", "1",
                     "--output", str(out)]) == 0
    assert ids() == ["G8.1"]
    assert mib.main(["--bed", str(bed), "--clusters", str(annot), "--max-clusters", "0", "--output", str(out)]) == 0
    assert len(ids()) == len(CLUSTERS)


def test_profiles_along_contigs(tmp_path):
    chroms = {"ext_rRNA45S": "T" * 30 + "A" * 30, "ext_tRNA-Ala-AGC-1": "TTTTAAAACCCCGGGGTTTTCCA", "chr1": "A" * 50}
    reads = [{"name": "a", "chrom": "ext_rRNA45S", "pos": 0, "seq": "TCTT" + "T" * 6},
             {"name": "b", "chrom": "ext_rRNA45S", "pos": 2, "seq": "TTTTTTTT"},
             {"name": "anti", "chrom": "ext_rRNA45S", "pos": 0, "seq": "TCTT", "flag": 16},
             {"name": "t", "chrom": "ext_tRNA-Ala-AGC-1", "pos": 16, "seq": "TCTTCCA"}]
    bam = write_bam(tmp_path / "p.bam", chroms, reads)
    srs.profiles(bam, "T>C", str(tmp_path), "S", write_fasta(tmp_path / "ref.fa", chroms))
    prof = list(csv.DictReader(open(tmp_path / "S_rrna45s_profile.tsv"), delimiter="\t"))
    assert prof[0] == {"position": "1", "coverage": "1", "conversions": "0"}
    assert prof[1] == {"position": "2", "coverage": "1", "conversions": "1"}  # antisense read ignored
    assert prof[2]["coverage"] == "2"
    trna = list(csv.DictReader(open(tmp_path / "S_trna_profile.tsv"), delimiter="\t"))
    assert len(trna) == 100 and sum(int(r["conversions"]) for r in trna) == 1
