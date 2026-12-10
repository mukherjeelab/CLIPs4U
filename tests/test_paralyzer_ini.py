import pytest

from clips4u.config import merge_config, normalize_config
from clips4u.paralyzer import ini_config, render_ini


def _cfg(defaults, repo_dir, **kw):
    return normalize_config(merge_config(defaults, {"three_prime_adapter": "A", **kw}), repo_dir)


def _lines(text):
    return [line for line in text.splitlines() if line]


def test_ini_default(defaults, repo_dir):
    text = render_ini(_cfg(defaults, repo_dir), sam="/w/ali/s.sam", genome_2bit="/r/genome.2bit", out_prefix="/w/PARalyzer/s")
    lines = _lines(text)
    assert lines[0] == "BANDWIDTH=3"
    assert "CONVERSION=T>C" in lines
    assert "MINIMUM_READ_COUNT_PER_GROUP=5" in lines
    assert "EXTEND_BY_READ" in lines
    assert "GENOME_2BIT_FILE=/r/genome.2bit" in lines
    assert "SAM_FILE=/w/ali/s.sam" in lines
    assert "OUTPUT_CLUSTERS_FILE=/w/PARalyzer/s.clusters" in lines
    assert "OUTPUT_READS_FILE=/w/PARalyzer/s_PARalyzer_Utilized.sam" in lines


def test_ini_collapsed(defaults, repo_dir):
    text = render_ini(_cfg(defaults, repo_dir, use_pcr_duplicates=True), sam="/s.sam", genome_2bit="/g.2bit", out_prefix="/o")
    assert "SAM_FILE=/s.sam=COLLAPSED" in _lines(text)


def test_ini_additional_nucleotides(defaults, repo_dir):
    # regression: previously rendered as "=2"
    cfg = _cfg(defaults, repo_dir, signal_extension="ADDITIONAL_NUCLEOTIDES_BEYOND_SIGNAL", ADDITIONAL_NUCLEOTIDES_BEYOND_SIGNAL=5)
    lines = _lines(render_ini(cfg, sam="/s.sam", genome_2bit="/g.2bit", out_prefix="/o"))
    assert "ADDITIONAL_NUCLEOTIDES_BEYOND_SIGNAL=5" in lines
    assert not any(line.startswith("=") for line in lines)


def test_ini_hafner(defaults, repo_dir):
    cfg = _cfg(defaults, repo_dir, signal_extension="HAFNER_APPROACH")
    assert "HAFNER_APPROACH" in _lines(render_ini(cfg, sam="/s.sam", genome_2bit="/g.2bit", out_prefix="/o"))


def test_ini_missing_parameter(defaults, repo_dir):
    cfg = _cfg(defaults, repo_dir)
    cfg["BANDWIDTH"] = ""
    with pytest.raises(ValueError, match="BANDWIDTH"):
        render_ini(cfg, sam="/s.sam", genome_2bit="/g.2bit", out_prefix="/o")


@pytest.mark.parametrize("kw", [{}, {"use_pcr_duplicates": True},
                                {"signal_extension": "ADDITIONAL_NUCLEOTIDES_BEYOND_SIGNAL",
                                 "ADDITIONAL_NUCLEOTIDES_BEYOND_SIGNAL": 4}])
def test_ini_config_is_sufficient_and_ignores_other_keys(defaults, repo_dir, kw):
    """The rule passes only ini_config(P) as params: same ini, and e.g. motif settings do not rerun PARalyzer."""
    cfg = _cfg(defaults, repo_dir, **kw)
    args = dict(sam="/s.sam", genome_2bit="/g.2bit", out_prefix="/o")
    assert render_ini(ini_config(cfg), **args) == render_ini(cfg, **args)
    other = {**cfg, "motif_enrichment_params": "-nmotifs 3", "mask_conversions": True}
    assert ini_config(other) == ini_config(cfg)
