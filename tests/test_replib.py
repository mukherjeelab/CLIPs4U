import json

import pytest

import build_rep_library as brl
import fetch_dfam
from clips4u.config import merge_config, normalize_config
from clips4u.genome import resolve_rep_library_sources
from clips4u.replib import (
    dfam_page_url,
    dfam_records,
    efetch_fasta_url,
    gtf_transcripts,
    read_fasta,
    star_index_params,
    transcript_sequence,
)
from synthetic import write_fasta

PAGE = {"total_count": 3, "results": [
    {"accession": "DF000000002", "name": "AluY", "consensus_sequence": "ggccgggcgcgg"},
    {"accession": "DF000000123", "name": "LSU-rRNA_Hsa", "consensus_sequence": "ACGTACGT"},
    {"accession": "DF000000999", "name": "no/consensus", "consensus_sequence": None},
]}


def test_dfam_records():
    assert list(dfam_records([json.dumps(PAGE)])) == [
        ("DF000000002_AluY", "GGCCGGGCGCGG"), ("DF000000123_LSU-rRNA_Hsa", "ACGTACGT")]


def test_urls():
    assert dfam_page_url(9606, 1000) == ("https://dfam.org/api/families?clade=9606&clade_relatives=ancestors"
                                         "&format=full&limit=1000&start=1000")
    assert efetch_fasta_url("NR_046235.3").endswith("db=nuccore&id=NR_046235.3&rettype=fasta&retmode=text")


def test_read_fasta(tmp_path):
    fa = tmp_path / "a.fa"
    fa.write_text(">NR_046235.3 Homo sapiens 45S\nacgt\nAC\n>b\nGG\n")
    assert list(read_fasta(str(fa))) == [("NR_046235.3", "ACGTAC"), ("b", "GG")]


GTF = (
    'chr1\tx\texon\t3\t6\t.\t+\t.\tgene_id "g1"; transcript_id "t1"; gene_type "rRNA"; gene_name "RNA5S1";\n'
    'chr1\tx\texon\t11\t14\t.\t-\t.\tgene_id "g2"; transcript_id "t2"; gene_type "rRNA_pseudogene"; gene_name "RNA5SP1";\n'
    'chr1\tx\texon\t17\t18\t.\t-\t.\tgene_id "g2"; transcript_id "t2"; gene_type "rRNA_pseudogene"; gene_name "RNA5SP1";\n'
    'chr1\tx\texon\t1\t20\t.\t+\t.\tgene_id "g3"; transcript_id "t3"; gene_type "protein_coding"; gene_name "X";\n'
)
GENOME = {"chr1": "AACCGGTTAAACCCGGGTTT"}


def test_gtf_transcripts_and_sequences(tmp_path):
    gtf = tmp_path / "a.gtf"
    gtf.write_text(GTF)
    tx = gtf_transcripts(str(gtf))
    assert set(tx) == {"t1", "t2"}
    assert tx["t2"]["exons"] == [(11, 14), (17, 18)]
    fetch = lambda chrom, s, e: GENOME[chrom][s:e]  # noqa: E731
    assert transcript_sequence(fetch, tx["t1"]) == "CCGG"
    # minus strand, two exons: genome 11-14 "ACCC" + 17-18 "GT" -> "ACCCGT" -> revcomp "ACGGGT"
    assert transcript_sequence(fetch, tx["t2"]) == "ACGGGT"


def test_star_params_scale_with_library():
    assert star_index_params([1_741_027 // 1822] * 1822)["genomeSAindexNbases"] == 9  # old index used 9
    assert star_index_params([400])["genomeSAindexNbases"] == 4
    assert star_index_params([3_000_000_000])["genomeSAindexNbases"] == 14


def test_build_library_cli(tmp_path):
    dfam = tmp_path / "dfam.fa"
    dfam.write_text(">DF1_AluY\nGGCCGGGCGC\n")
    r45 = tmp_path / "45S.fa"
    r45.write_text(">NR_046235.3 45S\nACGTACGTACGT\n")
    gtf = tmp_path / "a.gtf"
    gtf.write_text(GTF)
    genome = write_fasta(tmp_path / "g.fa", GENOME)
    out, summary, params = tmp_path / "lib.fa", tmp_path / "s.tsv", tmp_path / "p.txt"
    rc = brl.main(["--dfam", str(dfam), "--rrna45s", str(r45), "--gtf", str(gtf), "--genome", genome,
                   "--output", str(out), "--summary", str(summary), "--star-params", str(params)])
    assert rc == 0
    names = [n for n, _ in read_fasta(str(out))]
    assert names == ["DF1_AluY", "NR_046235.3", "t1_RNA5S1", "t2_RNA5SP1"]
    text = summary.read_text()
    assert "Dfam consensus\t1\t10" in text and "45S pre-rRNA\t1\t12" in text and "rRNA_pseudogene\t1" in text
    assert params.read_text().startswith("--genomeSAindexNbases 4 --genomeChrBinNbits")


def test_build_library_cli_empty_fails(tmp_path):
    assert brl.main(["--output", str(tmp_path / "x.fa"), "--summary", str(tmp_path / "s"),
                     "--star-params", str(tmp_path / "p")]) == 1


def test_fetch_dfam_paging(tmp_path, monkeypatch):
    pages = {0: {"total_count": 1500, "results": [{"accession": "DF1", "name": "A", "consensus_sequence": "AC"}]},
             1000: {"total_count": 1500, "results": [{"accession": "DF2", "name": "B", "consensus_sequence": "GT"}]}}
    requested = []

    def fake_get(url, **kw):
        if "/version" in url:
            return {"dfam_version": "4.0", "release_date": "May 2026"}
        start = int(url.split("start=")[1])
        requested.append(start)
        return pages[start]

    monkeypatch.setattr(fetch_dfam, "_get_json", fake_get)
    out = tmp_path / "dfam.fa"
    assert fetch_dfam.main(["--taxon", "9606", "--output", str(out)]) == 0
    assert requested == [0, 1000]
    assert [n for n, _ in read_fasta(str(out))] == ["DF1_A", "DF2_B"]
    assert "Dfam 4.0 (May 2026), taxon 9606" in (tmp_path / "dfam.fa.version").read_text()


def test_fetch_dfam_user_source(tmp_path):
    src = tmp_path / "lib.fa"
    src.write_text(">x\nACGT\n")
    out = tmp_path / "dfam.fa"
    assert fetch_dfam.main(["--source", str(src), "--output", str(out)]) == 0
    assert out.read_text() == ">x\nACGT\n"


def _cfg(defaults, repo_dir, **kw):
    return normalize_config(merge_config(defaults, {"three_prime_adapter": "A", **kw}), repo_dir)


@pytest.mark.parametrize("organism,taxon,acc", [("hs", 9606, "NR_046235.3"), ("mm", 10090, "NR_046233.2")])
def test_resolve_rep_sources_defaults(defaults, repo_dir, organism, taxon, acc):
    src = resolve_rep_library_sources(_cfg(defaults, repo_dir, organism=organism, extended_reference=False))
    assert src["dfam"] == {"taxon": taxon}
    assert src["rrna45s"].endswith(f"id={acc}&rettype=fasta&retmode=text")
    assert src["gene_types"] == "rRNA,rRNA_pseudogene"


def test_resolve_rep_sources_overrides(defaults, repo_dir):
    src = resolve_rep_library_sources(_cfg(defaults, repo_dir, dfam_source="/x/lib.fa", rrna45s_source="none",
                                           rep_library_gene_types="none", extended_reference=False))
    assert src == {"dfam": {"source": "/x/lib.fa"}, "rrna45s": None, "gene_types": "", "exclude_contig_rnas": False}


def test_contig_rna_families_excluded(tmp_path):
    from clips4u.replib import CONTIG_RNA_FAMILY

    for name in ("DF1_tRNA-Ala-GCY", "DF2_LSU-rRNA_Hsa", "DF3_5S", "DF4_7SLRNA", "DF5_7SK", "DF6_HY1", "DF7_U6",
                 "SSU-rRNA_Cel"):
        assert CONTIG_RNA_FAMILY.match(name), name
    for name in ("DF8_AluY", "DF9_U13", "DF10_U14", "DF11_BC200", "DF12_L1HS", "DF13_tRNA_like"):
        assert not CONTIG_RNA_FAMILY.match(name), name
    dfam = tmp_path / "dfam.fa"
    dfam.write_text(">DF1_AluY\nGGCCGGGCGC\n>DF2_tRNA-Ala-GCY\nGGGGATGTAG\n>DF3_U13\nACGTACGTAC\n")
    out = tmp_path / "lib.fa"
    assert brl.main(["--dfam", str(dfam), "--exclude-contig-rnas", "--output", str(out),
                     "--summary", str(tmp_path / "s.tsv"), "--star-params", str(tmp_path / "p.txt")]) == 0
    assert [n for n, _ in read_fasta(str(out))] == ["DF1_AluY", "DF3_U13"]


def test_rep_sources_follow_extended_reference(defaults, repo_dir, tmp_path):
    from clips4u.genome import resource_paths

    cfg = _cfg(defaults, repo_dir, extended_reference=True, resources_dir=str(tmp_path))
    src = resolve_rep_library_sources(cfg)
    assert src["exclude_contig_rnas"] and src["rrna45s"] is None and src["gene_types"] == ""
    assert src["dfam"] == {"taxon": 9606}
    ref = resource_paths(cfg, repo_dir)
    assert ref["rep_idx"].endswith("GRCh38_gencode_50/rep_index_no_contig_rnas")
    cfg = _cfg(defaults, repo_dir, extended_reference=True, rep_library_exclude_contig_rnas=False)
    assert not resolve_rep_library_sources(cfg)["exclude_contig_rnas"]
    assert not resolve_rep_library_sources(_cfg(defaults, repo_dir, extended_reference=False))["exclude_contig_rnas"]
    # default (Phase 4.5): extended reference on for the built-in genomes -> contig RNAs excluded
    assert resolve_rep_library_sources(_cfg(defaults, repo_dir))["exclude_contig_rnas"]
