import os

import pytest

from clips4u.config import merge_config, normalize_config
from clips4u.genome import gencode_release_info, genome_id, merge_cli_params, resource_paths

BASE = "https://ftp.ebi.ac.uk/pub/databases/gencode"


def test_human_release_45():
    info = gencode_release_info("hs", "45")
    assert info["genome_url"] == f"{BASE}/Gencode_human/release_45/GRCh38.primary_assembly.genome.fa.gz"
    assert info["gtf_url"] == f"{BASE}/Gencode_human/release_45/gencode.v45.primary_assembly.basic.annotation.gtf.gz"
    assert info["md5_url"] == f"{BASE}/Gencode_human/release_45/MD5SUMS"


def test_human_old_release_has_no_basic_primary_gtf():
    # primary_assembly.basic GTFs exist from human release 42 on
    assert gencode_release_info("hs", "41")["gtf_file"] == "gencode.v41.primary_assembly.annotation.gtf.gz"
    assert gencode_release_info("hs", "42")["gtf_file"] == "gencode.v42.primary_assembly.basic.annotation.gtf.gz"


def test_mouse_release_uses_mouse_files():
    # regression: mouse runs used to download the human genome
    info = gencode_release_info("mm", "M35")
    assert info["genome_url"] == f"{BASE}/Gencode_mouse/release_M35/GRCm39.primary_assembly.genome.fa.gz"
    assert info["gtf_url"] == f"{BASE}/Gencode_mouse/release_M35/gencode.vM35.primary_assembly.basic.annotation.gtf.gz"


@pytest.mark.parametrize("release,assembly,gtf", [
    ("M25", "GRCm38", "gencode.vM25.primary_assembly.annotation.gtf.gz"),
    ("M26", "GRCm39", "gencode.vM26.primary_assembly.annotation.gtf.gz"),
    ("M30", "GRCm39", "gencode.vM30.primary_assembly.annotation.gtf.gz"),
    ("M31", "GRCm39", "gencode.vM31.primary_assembly.basic.annotation.gtf.gz"),
])
def test_mouse_assembly_switch(release, assembly, gtf):
    info = gencode_release_info("mm", release)
    assert info["assembly"] == assembly
    assert info["gtf_file"] == gtf


def test_merge_cli_params_override():
    merged = merge_cli_params("--runMode genomeGenerate --sjdbOverhang 100", "--sjdbOverhang 49 --genomeSAindexNbases 11")
    assert merged == "--runMode genomeGenerate --sjdbOverhang 49 --genomeSAindexNbases 11"


def test_merge_cli_params_commas_and_multivalue():
    merged = merge_cli_params("--a 1", "--b,x,y")
    assert merged == "--a 1 --b x y"


def test_merge_cli_params_rejects_dangling_value():
    with pytest.raises(ValueError):
        merge_cli_params("", "value --a 1")


def _cfg(defaults, repo_dir, **kw):
    return normalize_config(merge_config(defaults, {"three_prime_adapter": "A", **kw}), repo_dir)


def test_resource_paths_default(defaults, repo_dir, tmp_path):
    cfg = _cfg(defaults, repo_dir, resources_dir=str(tmp_path), extended_reference=False)
    paths = resource_paths(cfg, repo_dir)
    assert genome_id(cfg) == "GRCh38_gencode_50"
    assert paths["genome"] == str(tmp_path / "GRCh38_gencode_50" / "genome.fa")
    assert paths["bowtie_index"] == str(tmp_path / "GRCh38_gencode_50" / "bowtie_index")
    assert paths["rep_idx"] == str(tmp_path / "GRCh38_gencode_50" / "rep_index")
    assert not paths["bowtie_index_user"]
    # nothing inside the repository's tracked annotation dir is written to
    assert not paths["rep_idx"].startswith(os.path.join(repo_dir, "annotation"))


def test_resource_paths_mouse(defaults, repo_dir, tmp_path):
    cfg = _cfg(defaults, repo_dir, resources_dir=str(tmp_path), organism="mm")
    paths = resource_paths(cfg, repo_dir)
    assert genome_id(cfg) == "GRCm39_gencode_M39"
    assert paths["trna_annot"] == str(tmp_path / "GRCm39_gencode_M39" / "trna_annotation.rds")


def test_resource_paths_user_files(defaults, repo_dir, tmp_path):
    cfg = _cfg(defaults, repo_dir, resources_dir=str(tmp_path), genome_fasta="/data/hg38.fa.gz", gtf="/data/g.gtf",
               bowtie_index_dir="/idx/bt", rep_idx="/idx/rep")
    paths = resource_paths(cfg, repo_dir)
    assert genome_id(cfg) == "custom_hg38"
    assert paths["bowtie_index"] == "/idx/bt" and paths["bowtie_index_user"]
    assert paths["rep_idx"] == "/idx/rep" and paths["rep_idx_user"]
