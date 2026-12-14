import os
import warnings

import pytest

from clips4u.config import (
    ConfigError,
    adapter_flags,
    discover_samples,
    find_config_in_dir,
    merge_config,
    nextseq_flag,
    normalize_config,
    normalize_genome_version,
    sample_name_from_path,
    to_bool,
    umi_trim_command,
)


def base_cfg(defaults, **kw):
    cfg = merge_config(defaults, {"three_prime_adapter": "TGGAATTCTCGG", **kw})
    return cfg


# ----------------------------------------------------------------- booleans / merge

@pytest.mark.parametrize("value,expected", [
    (True, True), (False, False), ("True", True), ("false", False), (1, True), (0, False),
    ("1", True), ("0", False), ("", False), (None, False), ("yes", True), ("no", False),
])
def test_to_bool(value, expected):
    assert to_bool(value) is expected


def test_to_bool_rejects_garbage():
    with pytest.raises(ConfigError):
        to_bool("maybe")


def test_merge_keeps_false_and_zero():
    # regression: the old merge used truthiness, so False/0 could not override defaults
    merged = merge_config({"nextseq": True, "umi": 5, "x": "a"}, {"nextseq": False, "umi": 0})
    assert merged["nextseq"] is False
    assert merged["umi"] == 0
    assert merged["x"] == "a"


def test_merge_empty_means_default():
    merged = merge_config({"threads": 4, "aligner": "bowtie"}, {"threads": "", "aligner": None})
    assert merged == {"threads": 4, "aligner": "bowtie"}


def test_merge_warns_on_unknown_key():
    with pytest.warns(UserWarning, match="typo_key"):
        merge_config({"a": 1}, {"typo_key": 2})


# ----------------------------------------------------------------- normalize

def test_normalize_defaults(defaults, repo_dir):
    cfg = normalize_config(base_cfg(defaults), repo_dir)
    assert cfg["aligner"] == "bowtie"
    assert cfg["organism"] == "hs"
    assert cfg["genome_version"] == "50"
    assert cfg["umi"] == 0
    assert cfg["rem_rep"] is False
    assert cfg["CONVERSION"] == "T>C"
    assert cfg["conversion_specificity_cutoff"] == 0.6
    assert cfg["annot_rank"].endswith(os.path.join("annotation", "hs", "annot_categories.txt"))
    assert cfg["resources_dir"] == os.path.join(repo_dir, "resources")
    assert cfg["peak_caller"] == "paralyzer"
    assert (cfg["pcliptools_min_depth"], cfg["pcliptools_min_width"], cfg["pcliptools_max_width"],
            cfg["pcliptools_min_mapq"], cfg["pcliptools_min_baseq"], cfg["pcliptools_fdr"]) == (3, 11, 50, 55, 20, 0.05)


@pytest.mark.parametrize("value,expected", [("", "paralyzer"), ("PCLIPtools", "pcliptools"), ("both", "both")])
def test_peak_caller(defaults, repo_dir, value, expected):
    assert normalize_config(base_cfg(defaults, peak_caller=value), repo_dir)["peak_caller"] == expected


@pytest.mark.parametrize("method,value,expected", [("meme", "", 1000), ("streme", "", 0), ("", "", 0),
                                                   ("meme", 0, 0), ("streme", "250", 250)])
def test_motif_max_clusters(defaults, repo_dir, method, value, expected):
    cfg = normalize_config(base_cfg(defaults, motif_enrichment_method=method, motif_max_clusters=value), repo_dir)
    assert cfg["motif_max_clusters"] == expected
    if not method:
        assert cfg["motif_enrichment_method"] == "streme"


@pytest.mark.parametrize("method", ["meme", "streme", "dreme"])
def test_motif_params_default_per_method(defaults, repo_dir, method):
    from clips4u.config import DEFAULT_MOTIF_PARAMS
    cfg = normalize_config(base_cfg(defaults, motif_enrichment_method=method, motif_enrichment_params=""), repo_dir)
    assert cfg["motif_enrichment_params"] == DEFAULT_MOTIF_PARAMS[method]
    cfg = normalize_config(base_cfg(defaults, motif_enrichment_method=method, motif_enrichment_params="-x 1"), repo_dir)
    assert cfg["motif_enrichment_params"] == "-x 1"


@pytest.mark.parametrize("value", [-1, "many"])
def test_motif_max_clusters_invalid(defaults, repo_dir, value):
    with pytest.raises(ConfigError, match="motif_max_clusters"):
        normalize_config(base_cfg(defaults, motif_max_clusters=value), repo_dir)


@pytest.mark.parametrize("value", ["S", "s", "star", "Star", "STAR"])
def test_star_aliases(defaults, repo_dir, value):
    assert normalize_config(base_cfg(defaults, aligner=value), repo_dir)["aligner"] == "star"


def test_unknown_aligner(defaults, repo_dir):
    with pytest.raises(ConfigError, match="aligner"):
        normalize_config(base_cfg(defaults, aligner="bwa"), repo_dir)


def test_adapters_required(defaults, repo_dir):
    with pytest.raises(ConfigError, match="adapter"):
        normalize_config(merge_config(defaults, {}), repo_dir)


def test_five_prime_adapter_alone_is_enough(defaults, repo_dir):
    cfg = normalize_config(merge_config(defaults, {"five_prime_adapter": "ACGT"}), repo_dir)
    assert cfg["five_prime_adapter"] == "ACGT"


@pytest.mark.parametrize("key,value", [
    ("CONVERSION", "A>G"), ("signal_extension", "FOO"), ("motif_enrichment_method", "homer"),
    ("organism", "dm"), ("threads", "many"), ("umi", "abc"), ("threads", 0),
    ("peak_caller", "piranha"), ("pcliptools_fdr", 0), ("pcliptools_fdr", "x"), ("pcliptools_min_depth", 0),
    ("pcliptools_min_width", 60),
])
def test_invalid_values(defaults, repo_dir, key, value):
    with pytest.raises(ConfigError):
        normalize_config(base_cfg(defaults, **{key: value}), repo_dir)


def test_genome_and_gtf_together(defaults, repo_dir):
    with pytest.raises(ConfigError, match="together"):
        normalize_config(base_cfg(defaults, genome_fasta="/x/genome.fa"), repo_dir)


def test_ga_conversion(defaults, repo_dir):
    assert normalize_config(base_cfg(defaults, CONVERSION="G>A"), repo_dir)["CONVERSION"] == "G>A"


@pytest.mark.parametrize("organism,version,expected", [
    ("hs", None, "50"), ("hs", "", "50"), ("hs", 44, "44"), ("hs", "38", "38"),
    ("mm", None, "M39"), ("mm", "35", "M35"), ("mm", "M25", "M25"), ("mm", "m30", "M30"),
])
def test_genome_version(organism, version, expected):
    assert normalize_genome_version(organism, version) == expected


@pytest.mark.parametrize("organism,version", [("hs", "M35"), ("hs", 19), ("mm", "Mx")])
def test_genome_version_invalid(organism, version):
    with pytest.raises(ConfigError):
        normalize_genome_version(organism, version)


# ----------------------------------------------------------------- samples

@pytest.mark.parametrize("path,name", [
    ("/a/ZFP36.fq.gz", "ZFP36"),
    ("/a/s1.rep1.fastq.gz", "s1.rep1"),  # old code: "s1"
    ("s2.fq", "s2"),
    ("s3_R1.fastq", "s3_R1"),
])
def test_sample_name(path, name):
    assert sample_name_from_path(path) == name


def test_sample_name_requires_fastq_extension():
    with pytest.raises(ConfigError):
        sample_name_from_path("/a/sample.bam")


def touch(path):
    open(path, "w").close()
    return str(path)


def test_discover_from_input_files(tmp_path):
    a, b = touch(tmp_path / "a.rep1.fq.gz"), touch(tmp_path / "a.rep2.fq.gz")
    samples = discover_samples({"input_files": f"{a}, {b}"}, str(tmp_path))
    assert list(samples) == ["a.rep1", "a.rep2"]


def test_discover_input_files_as_list_and_relative(tmp_path):
    touch(tmp_path / "x.fastq")
    samples = discover_samples({"input_files": ["x.fastq"]}, str(tmp_path))
    assert samples["x"] == str(tmp_path / "x.fastq")


def test_discover_from_directory_ignores_other_files(tmp_path):
    touch(tmp_path / "s1.fq.gz")
    touch(tmp_path / "config.yaml")
    touch(tmp_path / "notes.txt")
    (tmp_path / "subdir.fq").mkdir()
    samples = discover_samples({"input_files": ""}, str(tmp_path))
    assert list(samples) == ["s1"]


def test_discover_duplicate_names(tmp_path):
    (tmp_path / "d1").mkdir()
    (tmp_path / "d2").mkdir()
    a, b = touch(tmp_path / "d1" / "s.fq.gz"), touch(tmp_path / "d2" / "s.fq.gz")
    with pytest.raises(ConfigError, match="same sample name"):
        discover_samples({"input_files": f"{a},{b}"}, str(tmp_path))


def test_discover_missing_file(tmp_path):
    with pytest.raises(ConfigError, match="does not exist"):
        discover_samples({"input_files": str(tmp_path / "nope.fq.gz")}, str(tmp_path))


def test_discover_falls_back_to_test_data(tmp_path):
    test_fq = tmp_path / "ZFP36.fq.gz"
    test_fq.write_bytes(b"x" * 2000)
    test_fq = str(test_fq)
    work = tmp_path / "work"
    work.mkdir()
    with pytest.warns(UserWarning, match="test data"):
        samples = discover_samples({"input_files": ""}, str(work), test_fastq=test_fq)
    assert list(samples) == ["ZFP36"]


def test_missing_test_data_gives_download_hint(tmp_path):
    pointer = tmp_path / "ZFP36.fq.gz"
    pointer.write_text("version https://git-lfs.github.com/spec/v1\n")  # a git-lfs pointer, not data
    with pytest.raises(ConfigError, match="download_test_data.py"):
        discover_samples({"input_files": ""}, str(_empty_dir(tmp_path)), test_fastq=str(pointer))


def _empty_dir(tmp_path):
    d = tmp_path / "empty"
    d.mkdir()
    return d


def test_discover_nothing(tmp_path):
    with pytest.raises(ConfigError, match="No input"):
        discover_samples({"input_files": ""}, str(tmp_path))


def test_samplesheet(tmp_path):
    touch(tmp_path / "r1.fq.gz")
    touch(tmp_path / "r2.fq.gz")
    sheet = tmp_path / "samples.tsv"
    sheet.write_text("sample\tfastq\n# comment\nctrl\tr1.fq.gz\ntreat\t" + str(tmp_path / "r2.fq.gz") + "\n")
    samples = discover_samples({"samplesheet": str(sheet)}, "/nonexistent")
    assert samples == {"ctrl": str(tmp_path / "r1.fq.gz"), "treat": str(tmp_path / "r2.fq.gz")}


def test_samplesheet_bad_columns(tmp_path):
    sheet = tmp_path / "samples.csv"
    sheet.write_text("name,file\na,b\n")
    with pytest.raises(ConfigError, match="columns"):
        discover_samples({"samplesheet": str(sheet)}, str(tmp_path))


# ----------------------------------------------------------------- config file discovery

def test_find_config_single(tmp_path):
    touch(tmp_path / "my.yaml")
    assert find_config_in_dir(str(tmp_path)) == str(tmp_path / "my.yaml")


def test_find_config_none(tmp_path):
    assert find_config_in_dir(str(tmp_path)) is None


def test_find_config_multiple(tmp_path):
    touch(tmp_path / "a.yaml")
    touch(tmp_path / "b.yml")
    with pytest.raises(ConfigError, match="Multiple"):
        find_config_in_dir(str(tmp_path))


# ----------------------------------------------------------------- shell fragments

@pytest.mark.parametrize("umi,cmd", [
    (0, ""), (6, "| fastx_trimmer -f 7"), (-4, "| fastx_trimmer -t 4"),
])
def test_umi_command(umi, cmd):
    assert umi_trim_command(umi) == cmd


def test_adapter_flags():
    assert adapter_flags("AAA", "CCC") == "-a AAA -g CCC"
    assert adapter_flags("AAA", "") == "-a AAA"
    assert adapter_flags("", "CCC") == "-g CCC"


def test_nextseq_flag():
    assert nextseq_flag(True) == "--nextseq-trim=15"
    assert nextseq_flag(False) == ""
