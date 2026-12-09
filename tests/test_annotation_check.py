import gzip
import os

from clips4u.annotation import gtf_gene_types, read_ranks, unranked_gene_types

GTF = (
    "##comment\n"
    'chr1\tx\tgene\t1\t10\t.\t+\t.\tgene_id "a"; gene_type "protein_coding";\n'
    'chr1\tx\ttranscript\t1\t10\t.\t+\t.\tgene_id "a"; gene_type "protein_coding";\n'
    'chr1\tx\tgene\t20\t30\t.\t+\t.\tgene_id "b"; gene_type "lncRNA";\n'
    'chr1\tx\tgene\t40\t50\t.\t-\t.\tgene_id "c"; gene_type "brand_new_type";\n'
    'chr1\tx\tgene\t60\t70\t.\t-\t.\tgene_id "d"; gene_type "brand_new_type";\n'
)


def test_gene_types_counted_on_gene_records(tmp_path):
    gtf = tmp_path / "a.gtf"
    gtf.write_text(GTF)
    assert gtf_gene_types(str(gtf)) == {"protein_coding": 1, "lncRNA": 1, "brand_new_type": 2}


def test_gzipped_gtf(tmp_path):
    gtf = tmp_path / "a.gtf.gz"
    with gzip.open(gtf, "wt") as handle:
        handle.write(GTF)
    assert gtf_gene_types(str(gtf))["brand_new_type"] == 2


def test_unranked(tmp_path):
    gtf = tmp_path / "a.gtf"
    gtf.write_text(GTF)
    ranks = tmp_path / "ranks.txt"
    ranks.write_text("protein_coding\nlncRNA\n\n")
    assert unranked_gene_types(str(gtf), str(ranks)) == {"brand_new_type": 2}


def test_bundled_rank_files_are_readable(repo_dir):
    for organism in ("hs", "mm"):
        ranks = read_ranks(os.path.join(repo_dir, "annotation", organism, "annot_categories.txt"))
        assert ranks[0] == "rRNA"
        assert {"protein_coding", "lncRNA", "tRNA", "repeat"} <= set(ranks)
        assert len(ranks) == len(set(ranks)), "duplicate categories"


# --------------------------------------------------------------------------- tRNA / repeat sources

import csv  # noqa: E402

import pytest  # noqa: E402

import build_annotation_table as bat  # noqa: E402
from clips4u.annotation import chrom_name_map, parse_gtrnadb, parse_rmsk, rename_rows  # noqa: E402
from clips4u.config import merge_config, normalize_config  # noqa: E402
from clips4u.genome import annotation_sources, resolve_annotation_sources  # noqa: E402
from fixtures_annotation import (  # noqa: E402
    GENOME_NAMES, write_chrom_alias, write_fai, write_gtrnadb_archive, write_rmsk,
)


def test_chrom_name_map_ucsc_to_genbank(tmp_path):
    mapping = chrom_name_map(write_chrom_alias(tmp_path / "alias.txt"), GENOME_NAMES)
    assert mapping["chr1"] == "chr1"
    assert mapping["chr1_KI270713v1_random"] == "KI270713.1"
    assert mapping["NC_000001.11"] == "chr1"
    assert "chr7_KI270803v1_alt" not in mapping  # not part of the genome


def test_chrom_name_map_ensembl_style(tmp_path):
    mapping = chrom_name_map(write_chrom_alias(tmp_path / "alias.txt"), ["1", "KI270713.1"])
    assert mapping["chr1"] == "1"


def test_parse_gtrnadb(tmp_path):
    archive = write_gtrnadb_archive(tmp_path / "hg38-tRNAs.tar.gz")
    rows = list(bat.trna_rows(archive, str(tmp_path / "x")))
    arg, gly, ala = rows
    # BED 0-based -> 1-based; intron between the two blocks
    assert (arg["start"], arg["end"], arg["strand"]) == (100, 185, "+")
    assert arg["exon_starts"] == "100,150" and arg["exon_ends"] == "136,185"
    assert arg["gene_type"] == "tRNA" and arg["transcript_type"] == "Arg"
    assert arg["gene_id"] == "chr1.trna9" and arg["gene_name"] == "tRNA-Arg-TCT-1-1"
    assert gly["gene_type"] == "Pseudo_tRNA" and "pseudo" in gly["source"]
    assert ala["gene_type"] == "Pseudo_tRNA" and "not in high confidence set" in ala["source"]


def test_parse_rmsk_rows(tmp_path):
    rows = list(parse_rmsk(write_rmsk(tmp_path / "rmsk.txt.gz")))
    assert len(rows) == 4
    assert rows[0] == {"seqnames": "chr1", "start": 301, "end": 400, "strand": "+", "gene_id": "rmsk_1",
                       "gene_name": "(TAACCC)n", "gene_type": "repeat", "transcript_type": "Simple_repeat",
                       "source": "RepeatMasker:Simple_repeat", "exon_starts": "", "exon_ends": ""}
    assert len(list(parse_rmsk(str(tmp_path / "rmsk.txt.gz"), exclude_classes=["tRNA"]))) == 3


def test_rename_rows_drops_unknown_sequences(tmp_path):
    mapping = chrom_name_map(write_chrom_alias(tmp_path / "alias.txt"), GENOME_NAMES)
    stats = {}
    rows = list(rename_rows(parse_rmsk(write_rmsk(tmp_path / "rmsk.txt.gz")), mapping, stats))
    assert [r["seqnames"] for r in rows] == ["chr1", "KI270713.1", "chr1"]
    assert stats["dropped"] == 1 and stats["dropped_seqs"] == {"chr7_KI270803v1_alt"}


def _read_table(path):
    import gzip
    with gzip.open(path, "rt") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def test_build_table_cli_trna(tmp_path):
    out = tmp_path / "trna.tsv.gz"
    rc = bat.main(["trna", "--archive", write_gtrnadb_archive(tmp_path / "a.tar.gz"),
                   "--chrom-alias", write_chrom_alias(tmp_path / "alias.txt"),
                   "--fai", write_fai(tmp_path / "g.fa.fai"), "--extract-dir", str(tmp_path / "ex"),
                   "--output", str(out)])
    assert rc == 0
    rows = _read_table(out)
    assert [r["seqnames"] for r in rows] == ["chr1", "KI270713.1"]  # alt-only tRNA dropped
    assert (tmp_path / "ex" / "hg38-mature-tRNAs.fa").exists()  # kept for the mature reference


def test_build_table_cli_rmsk_exclude(tmp_path):
    out = tmp_path / "rep.tsv.gz"
    rc = bat.main(["rmsk", "--rmsk", write_rmsk(tmp_path / "rmsk.txt.gz"), "--exclude-classes", "tRNA",
                   "--chrom-alias", write_chrom_alias(tmp_path / "alias.txt"),
                   "--fai", write_fai(tmp_path / "g.fa.fai"), "--output", str(out)])
    assert rc == 0
    assert [r["gene_name"] for r in _read_table(out)] == ["(TAACCC)n", "AluY"]


def test_build_table_cli_without_source_writes_empty_table(tmp_path):
    out = tmp_path / "trna.tsv.gz"
    assert bat.main(["trna", "--fai", write_fai(tmp_path / "g.fa.fai"), "--output", str(out)]) == 0
    assert _read_table(out) == []


def test_build_table_cli_fails_when_nothing_matches(tmp_path):
    out = tmp_path / "rep.tsv.gz"
    rc = bat.main(["rmsk", "--rmsk", write_rmsk(tmp_path / "rmsk.txt.gz"),
                   "--fai", write_fai(tmp_path / "g.fa.fai", names=["contigX"]), "--output", str(out)])
    assert rc == 1


def test_unsafe_archive_rejected(tmp_path):
    import io
    import tarfile
    bad = tmp_path / "bad.tar.gz"
    with tarfile.open(bad, "w:gz") as tar:
        info = tarfile.TarInfo("../escape.txt")
        info.size = 1
        tar.addfile(info, io.BytesIO(b"x"))
    with pytest.raises(ValueError, match="suspicious"):
        bat.trna_rows(str(bad), str(tmp_path / "ex"))


def test_annotation_sources_urls():
    hs = annotation_sources("GRCh38")
    assert hs["trna"] == "https://gtrnadb.ucsc.edu/genomes/eukaryota/Hsapi38/hg38-tRNAs.tar.gz"
    assert hs["rmsk"] == "https://hgdownload.soe.ucsc.edu/goldenPath/hg38/database/rmsk.txt.gz"
    assert hs["chrom_alias"] == "https://hgdownload.soe.ucsc.edu/goldenPath/hg38/bigZips/hg38.chromAlias.txt"
    assert "Mmusc39/mm39-tRNAs" in annotation_sources("GRCm39")["trna"]
    assert "/mm10/" in annotation_sources("GRCm38")["rmsk"]


def _cfg(defaults, repo_dir, **kw):
    return normalize_config(merge_config(defaults, {"three_prime_adapter": "A", **kw}), repo_dir)


def test_resolve_sources_defaults_follow_release(defaults, repo_dir):
    assert "hg38" in resolve_annotation_sources(_cfg(defaults, repo_dir))["rmsk"]
    assert "mm10" in resolve_annotation_sources(_cfg(defaults, repo_dir, organism="mm", genome_version="M25"))["rmsk"]
    assert "mm39" in resolve_annotation_sources(_cfg(defaults, repo_dir, organism="mm"))["trna"]


def test_resolve_sources_custom_genome_and_overrides(defaults, repo_dir):
    custom = _cfg(defaults, repo_dir, genome_fasta="/g.fa", gtf="/g.gtf")
    assert resolve_annotation_sources(custom) == {"trna": None, "rmsk": None, "chrom_alias": None}
    over = _cfg(defaults, repo_dir, genome_fasta="/g.fa", gtf="/g.gtf", trna_source="/my/trna.tar.gz", rmsk_source="none")
    assert resolve_annotation_sources(over) == {"trna": "/my/trna.tar.gz", "rmsk": None, "chrom_alias": None}
    assert resolve_annotation_sources(_cfg(defaults, repo_dir, rmsk_source="NONE"))["rmsk"] is None
