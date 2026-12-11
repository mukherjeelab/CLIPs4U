"""Extended reference (genome + mature small-RNA contigs), Phase 2.3."""

import gzip
import re

import pytest

import build_extended_genome as beg
import build_extra_contigs as bec
from clips4u import extref
from clips4u.config import ConfigError, merge_config, normalize_config
from clips4u.genome import resolve_extended_sources, resource_paths
from clips4u.replib import read_fasta
from synthetic import revcomp, write_fasta


def test_parse_classes():
    assert extref.parse_classes("all") == list(extref.CONTIG_CLASSES)
    assert extref.parse_classes("") == list(extref.CONTIG_CLASSES)
    assert extref.parse_classes("ncrna, trna") == ["trna", "ncrna"]  # canonical order
    assert extref.parse_classes(["rrna45s"]) == ["rrna45s"]
    assert extref.parse_classes("none") == []
    with pytest.raises(ValueError):
        extref.parse_classes("trna,snoRNA")


def test_contig_set_tag():
    assert extref.contig_set_tag(extref.CONTIG_CLASSES) == "all"
    assert extref.contig_set_tag(["trna", "rrna45s"], user_fasta=True) == "trna-rrna45s+user"


def test_mature_trna_cca_and_his():
    assert extref.mature_trna("tRNA-Ala-AGC-1-1", "gggacg") == "GGGACGCCA"
    assert extref.mature_trna("tRNA-His-GTG-1-1", "GCCGTG") == "GGCCGTGCCA"
    assert extref.isodecoder("tRNA-Ala-AGC-10-2") == "tRNA-Ala-AGC-10"
    assert extref.isodecoder("odd") == "odd"


GENOME = {"chr1": "AAAAACCCGGTTTAAAAAAAAAACCCGGTTTAAAAA" + "GGGTTTCCC" + "AAAAAAAAAA" + "TTTAAA" + "CCCCC",
          "chrM": "ACGTTTACCGGTAAACCC"}


def _fetch(chrom, s, e):
    return GENOME[chrom][s:e]


def _row(name, chrom, start, end, strand, gene_type="tRNA", blocks=None):
    r = {"seqnames": chrom, "start": str(start), "end": str(end), "strand": strand, "gene_name": name,
         "gene_type": gene_type, "exon_starts": "", "exon_ends": ""}
    if blocks:
        r["exon_starts"] = ",".join(str(b[0]) for b in blocks)
        r["exon_ends"] = ",".join(str(b[1]) for b in blocks)
    return r


def test_trna_contigs_merge_identical_copies_and_record_regions():
    rows = [
        _row("tRNA-Ala-AGC-1-1", "chr1", 6, 13, "+"),            # CCCGGTTT
        _row("tRNA-Ala-AGC-1-2", "chr1", 24, 31, "+"),           # same sequence
        _row("tRNA-Ala-AGC-2-1", "chr1", 37, 45, "-"),           # GGGTTTCCC -> revcomp GGGAAACCC
        # intron: blocks 56-58 (TTT) and 62-63 (CC), intron 59-61 (AAA): mature TTTCC
        _row("tRNA-Tyr-GTA-1-1", "chr1", 56, 63, "+", blocks=[(56, 58), (62, 63)]),
        _row("tRNA-Und-NNN-1-1", "chr1", 1, 5, "+", gene_type="Pseudo_tRNA"),
    ]
    contigs = extref.trna_contigs(rows, _fetch, flank=3)
    by_name = {c["name"]: c for c in contigs}
    assert set(by_name) == {"tRNA-Ala-AGC-1", "tRNA-Ala-AGC-2", "tRNA-Tyr-GTA-1"}
    ala = by_name["tRNA-Ala-AGC-1"]
    assert ala["seq"] == "CCCGGTTTCCA" and ala["members"] == ["tRNA-Ala-AGC-1-1", "tRNA-Ala-AGC-1-2"]
    assert ("chr1", 5, 13, "+", "body", "tRNA-Ala-AGC-1-1") in ala["copies"]
    assert ("chr1", 2, 5, "+", "flank", "tRNA-Ala-AGC-1-1") in ala["copies"]
    assert ("chr1", 13, 16, "+", "flank", "tRNA-Ala-AGC-1-1") in ala["copies"]
    assert by_name["tRNA-Ala-AGC-2"]["seq"] == revcomp("GGGTTTCCC") + "CCA"
    tyr = by_name["tRNA-Tyr-GTA-1"]
    assert tyr["seq"] == "TTTCCCCA"
    assert ("chr1", 58, 61, "+", "intron", "tRNA-Tyr-GTA-1-1") in tyr["copies"]


def test_mask_intervals_by_mode():
    contigs = extref.finalize(extref.trna_contigs(
        [_row("tRNA-Tyr-GTA-1-1", "chr1", 56, 63, "+", blocks=[(56, 58), (62, 63)])], _fetch, flank=2))
    assert extref.mask_intervals(contigs, "none") == []
    partial = [(s, e) for _, s, e, _ in extref.mask_intervals(contigs, "partial")]
    assert partial == [(55, 58), (61, 63)]  # exons only: leader, intron, trailer stay
    full = extref.merge_intervals(extref.mask_intervals(contigs, "full"))
    assert full == {"chr1": [(53, 65)]}
    assert extref.apply_mask("ACGTACGT", [(1, 3), (6, 20)]) == "ANNTACNN"


def test_finalize_names_unique_and_no_clash():
    cs = [{"name": "tRNA-Ala-AGC-1", "cls": "trna"}, {"name": "tRNA-Ala-AGC-1", "cls": "trna"},
          {"name": "odd/name", "cls": "user"}]
    extref.finalize(cs)
    assert [c["contig"] for c in cs] == ["ext_tRNA-Ala-AGC-1", "ext_tRNA-Ala-AGC-1_2", "ext_odd_name"]
    with pytest.raises(ValueError):
        extref.finalize([{"name": "x"}], genome_names={"ext_x"})


GB = """LOCUS       NR_046235              13357 bp    rRNA    linear   PRI 01-JAN-2026
VERSION     NR_046235.3
FEATURES             Location/Qualifiers
     source          1..12
                     /organism="Homo sapiens"
     rRNA            1..12
                     /gene="RNA45SN5"
                     /product="RNA, 45S pre-ribosomal N5"
     misc_feature    3..5
                     /gene="RNA45SN5"
                     /note="18S rRNA"
     misc_feature    8..>12
                     /note="28S rRNA"
ORIGIN
        1 acgtacgtac gt
//
"""


def test_parse_genbank_and_45s_sources(tmp_path):
    acc, seq, feats = extref.parse_genbank(GB)
    assert acc == "NR_046235.3" and seq == "ACGTACGTACGT"
    assert feats == [(1, 12, "rRNA", "RNA, 45S pre-ribosomal N5"), (3, 5, "misc_feature", "18S rRNA"),
                     (8, 12, "misc_feature", "28S rRNA")]
    gb = tmp_path / "a.txt"
    gb.write_text(GB)
    fa = tmp_path / "b.txt"
    fa.write_text(">X1 45S\nACGT\n")
    assert extref.read_45s(str(gb))[0] == "NR_046235.3"
    assert extref.read_45s(str(fa)) == ("X1", "ACGT", [])


GTF = "\n".join([
    'chrM\tx\texon\t3\t8\t.\t+\t.\tgene_id "m1"; transcript_id "mt1"; gene_type "Mt_tRNA"; gene_name "MT-TF";',
    'chr1\tx\texon\t6\t13\t.\t+\t.\tgene_id "g1"; transcript_id "t1"; gene_type "rRNA"; gene_name "RNA5S1";',
    'chr1\tx\texon\t24\t31\t.\t+\t.\tgene_id "g2"; transcript_id "t2"; gene_type "rRNA"; gene_name "RNA5S2";',
    'chr1\tx\texon\t37\t45\t.\t-\t.\tgene_id "g3"; transcript_id "t3"; gene_type "snRNA"; gene_name "RNU1-1";',
    'chr1\tx\texon\t50\t52\t.\t+\t.\tgene_id "g4"; transcript_id "t4"; gene_type "rRNA"; gene_name "RNA5-8SN1";',
]) + "\n"


def test_gtf_derived_contigs(tmp_path):
    gtf = tmp_path / "a.gtf"
    gtf.write_text(GTF)
    recs = extref.gtf_transcripts(str(gtf), {"Mt_tRNA", "rRNA", "snRNA"})
    mt = extref.mt_trna_contigs(recs, _fetch)
    assert [(c["name"], c["seq"]) for c in mt] == [("MT-TF", "GTTTACCCA")]
    nc, missing = extref.ncrna_contigs(recs, _fetch, ["RNA5S1", "RNU1-1", "RNY5"])
    assert missing == ["RNY5"]
    five_s = nc[0]
    assert five_s["name"] == "RNA5S1" and five_s["members"] == ["RNA5S1", "RNA5S2"]
    assert len([c for c in five_s["copies"] if c[4] == "body"]) == 2  # identical RNA5S2 is a copy
    gb = tmp_path / "45s.txt"
    gb.write_text(GB)
    reps = [{"seqnames": "chr1", "start": "60", "end": "64", "strand": "+", "gene_name": "LSU-rRNA_Hsa"},
            {"seqnames": "chr1", "start": "1", "end": "5", "strand": "+", "gene_name": "AluY"}]
    r = extref.rrna45s_contig(str(gb), reps, recs)
    assert r["seq"] == "ACGTACGTACGT" and len(r["features"]) == 3
    assert sorted((c[1], c[2], c[5]) for c in r["copies"]) == [(49, 52, "RNA5-8SN1"), (59, 64, "LSU-rRNA_Hsa")]


def _write_table(path, rows):
    cols = ["seqnames", "start", "end", "strand", "gene_id", "gene_name", "gene_type", "transcript_type",
            "source", "exon_starts", "exon_ends"]
    with gzip.open(path, "wt") as out:
        out.write("\t".join(cols) + "\n")
        for r in rows:
            out.write("\t".join(r.get(c, "") for c in cols) + "\n")


def test_build_cli_and_masked_genome(tmp_path):
    genome = write_fasta(tmp_path / "g.fa", GENOME)
    gtf = tmp_path / "a.gtf"
    gtf.write_text(GTF)
    trna = tmp_path / "trna.tsv.gz"
    _write_table(trna, [_row("tRNA-Ala-AGC-1-1", "chr1", 6, 13, "+"), _row("tRNA-Ala-AGC-1-2", "chr1", 24, 31, "+")])
    user = tmp_path / "u.fa"
    user.write_text(">RNY5\nACGTTT\n")
    out = {k: str(tmp_path / f"{k}.out") for k in ("fasta", "manifest", "copies", "gtf")}
    rc = bec.main(["--classes", "trna,mt_trna,ncrna", "--organism", "hs", "--genome", genome, "--gtf", str(gtf),
                   "--trna-table", str(trna), "--user-fasta", str(user), "--flank", "2",
                   "--fasta", out["fasta"], "--manifest", out["manifest"], "--copies", out["copies"],
                   "--gtf-out", out["gtf"]])
    assert rc == 0
    seqs = dict(read_fasta(out["fasta"]))
    # the tRNA and RNA5S1 happen to share CCCGGTTT, but the tRNA gets CCA -> different contigs
    assert seqs == {"ext_tRNA-Ala-AGC-1": "CCCGGTTTCCA", "ext_MT-TF": "GTTTACCCA", "ext_RNA5S1": "CCCGGTTT",
                    "ext_RNU1-1": revcomp(GENOME["chr1"][36:45]), "ext_user_RNY5": "ACGTTT"}
    manifest = open(out["manifest"]).read()
    assert "ext_tRNA-Ala-AGC-1\ttrna\t11\t2\t2\t" in manifest
    gtf_contigs = {ln.split("\t")[0] for ln in open(out["gtf"])}
    assert gtf_contigs == set(seqs)

    for mode, expect in (("none", GENOME["chr1"]),
                         ("partial", None), ("full", None)):
        ref = tmp_path / f"ref_{mode}.fa"
        bed = tmp_path / f"m_{mode}.bed"
        assert beg.main(["--genome", genome, "--contigs", out["fasta"], "--copies", out["copies"],
                         "--mode", mode, "--output", str(ref), "--masked-bed", str(bed)]) == 0
        recs = dict(read_fasta(str(ref)))
        assert set(recs) == set(GENOME) | set(seqs)
        chr1 = recs["chr1"]
        if mode == "none":
            assert chr1 == expect and bed.read_text() == ""
        else:
            assert chr1[5:13] == "N" * 8 and chr1[23:31] == "N" * 8   # tRNA / 5S bodies
            assert recs["chrM"][2:8] == "NNNNNN"                         # mt-tRNA body
            flank_masked = chr1[3:5] == "NN"
            assert flank_masked == (mode == "full")
        assert len(chr1) == len(GENOME["chr1"])


def _cfg(defaults, repo_dir, **kw):
    return normalize_config(merge_config(defaults, {"three_prime_adapter": "A", **kw}), repo_dir)


def test_config_and_paths(defaults, repo_dir, tmp_path):
    cfg = _cfg(defaults, repo_dir, resources_dir=str(tmp_path), extended_reference=False)
    ref = resource_paths(cfg, repo_dir)
    assert not ref["extended"] and ref["ref_fasta"] == ref["genome"]
    assert ref["bowtie_index"] == f"{tmp_path}/GRCh38_gencode_50/bowtie_index"

    cfg = _cfg(defaults, repo_dir, resources_dir=str(tmp_path), extended_reference=True,
               genomic_copy_masking="Partial", extra_contigs="trna,rrna45s")
    ref = resource_paths(cfg, repo_dir)
    gdir = f"{tmp_path}/GRCh38_gencode_50"
    assert ref["ref_fasta"] == f"{gdir}/ext_trna-rrna45s_partial/genome.fa"
    assert ref["ext_contigs"] == f"{gdir}/extra_contigs_trna-rrna45s/contigs.fa"
    assert ref["bowtie_index"] == f"{gdir}/ext_trna-rrna45s_partial/bowtie_index"
    assert ref["star_index"] == f"{gdir}/ext_trna-rrna45s_partial/star_index"
    assert resolve_extended_sources(cfg)["rrna45s"].endswith("id=NR_046235.3&rettype=gb&retmode=text")
    assert resolve_extended_sources(_cfg(defaults, repo_dir, extended_reference=True,
                                         extra_contigs="trna"))["rrna45s"] is None


@pytest.mark.parametrize("kw,msg", [
    ({"genomic_copy_masking": "soft"}, "genomic_copy_masking"),
    ({"extra_contigs": "trna,foo"}, "extra_contigs"),
    ({"genomic_copy_flank": -1}, "genomic_copy_flank"),
    ({"extended_reference": True, "bowtie_index_dir": "/x"}, "user-supplied"),
    ({"extended_reference": True, "extra_contigs": "none"}, "extra_contigs"),
])
def test_config_errors(defaults, repo_dir, kw, msg):
    with pytest.raises(ConfigError, match=msg):
        _cfg(defaults, repo_dir, **kw)


def test_45s_regions():
    feats = [(1, 12, "rRNA", "RNA, 45S"), (3, 4, "misc_feature", "18S rRNA"), (6, 6, "misc_feature", "5.8S rRNA"),
             (8, 10, "misc_feature", "28S rRNA")]
    assert extref.rrna45s_regions(12, feats) == [(1, 2, "5'ETS"), (3, 4, "18S"), (5, 5, "ITS1"), (6, 6, "5.8S"),
                                                 (7, 7, "ITS2"), (8, 10, "28S"), (11, 12, "3'ETS")]
    assert extref.rrna45s_regions(12, feats[:2]) == [(1, 12, "45S")]
    # mouse RefSeq record has no sub-features -> coordinates mapped from BK000964.3
    assert [r[2] for r in extref.rrna45s_regions(13400, extref.KNOWN_45S_FEATURES["NR_046233.2"])] == [
        "5'ETS", "18S", "ITS1", "5.8S", "ITS2", "28S", "3'ETS"]


def test_contig_gtf_records():
    contigs = extref.finalize([
        {"cls": "trna", "name": "tRNA-Ala-AGC-1", "seq": "A" * 75, "members": ["tRNA-Ala-AGC-1-1", "tRNA-Ala-AGC-1-2"]},
        {"cls": "mt_trna", "name": "MT-TF", "seq": "A" * 70, "members": ["MT-TF"]},
        {"cls": "ncrna", "name": "RNA5S1", "seq": "A" * 120, "members": ["RNA5S1"], "gene_type": "rRNA"},
        {"cls": "rrna45s", "name": "rRNA45S", "seq": "A" * 12, "members": ["NR_X"],
         "features": [(3, 4, "misc_feature", "18S rRNA"), (6, 6, "misc_feature", "5.8S rRNA"),
                      (8, 10, "misc_feature", "28S rRNA")]},
        {"cls": "user", "name": "user_RNY5", "seq": "A" * 80, "members": ["RNY5"]},
    ])
    gtf = extref.contig_gtf(contigs)
    lines = [ln.split("\t") for ln in gtf.splitlines()]
    assert {ln[2] for ln in lines} == {"gene", "transcript", "exon"} and all(ln[6] == "+" for ln in lines)
    exons = [ln for ln in lines if ln[2] == "exon"]
    by_gene = {re.search(r'gene_id "([^"]+)"', ln[8]).group(1): ln for ln in exons}
    ala = by_gene["ext_tRNA-Ala-AGC-1"]
    assert (ala[0], ala[3], ala[4]) == ("ext_tRNA-Ala-AGC-1", "1", "75")
    assert 'gene_type "tRNA_mature"' in ala[8] and 'transcript_type "Ala"' in ala[8] and 'anticodon "AGC"' in ala[8]
    assert 'members "tRNA-Ala-AGC-1-1,tRNA-Ala-AGC-1-2"' in ala[8]
    assert 'gene_type "Mt_tRNA_mature"' in by_gene["ext_MT-TF"][8]
    assert 'gene_type "rRNA"' in by_gene["ext_RNA5S1"][8]
    assert 'gene_type "user_contig"' in by_gene["ext_user_RNY5"][8]
    regions = [(ln[3], ln[4], re.search(r'gene_name "([^"]+)"', ln[8]).group(1)) for ln in exons
               if ln[0] == "ext_rRNA45S"]
    assert regions[1] == ("3", "4", "45S_18S") and regions[-1] == ("11", "12", "45S_3'ETS")
    assert "ext_rRNA45S_5ETS" in by_gene and all('gene_type "rRNA_45S"' in by_gene[g][8]
                                                 for g in by_gene if g.startswith("ext_rRNA45S"))


@pytest.mark.parametrize("organism", ["hs", "mm"])
def test_contig_gene_types_are_ranked(repo_dir, organism):
    ranks = open(f"{repo_dir}/annotation/{organism}/annot_categories.txt").read().split()
    for t in extref.CONTIG_GENE_TYPES.values():
        assert t in ranks
    assert ranks.index("tRNA_mature") < ranks.index("protein_coding")
