"""Aligner options from the common alignment settings (Phase 3.1 / 3.2)."""

import pytest

from clips4u.aligners import (bowtie2_params, bowtie_params, option_value, select_args, set_option,
                              star_params, star_soft_clips)
from clips4u.config import ConfigError, merge_config, normalize_config


def cfg(defaults, repo_dir, **kw):
    return normalize_config(merge_config(defaults, {"three_prime_adapter": "A", **kw}), repo_dir)


def test_set_and_read_options():
    assert set_option("-v 1 -m 10 --best", "-v", 2) == "-v 2 -m 10 --best"
    assert set_option("--best", "-m", 5) == "--best -m 5"
    assert set_option("-v 1 -v 3", "-v", 0) == "-v 0"
    assert option_value("--a x --a y", ("--a",)) == "y"
    assert star_soft_clips("--runMode alignReads") and star_soft_clips("--alignEndsType Local")
    assert not star_soft_clips("--alignEndsType EndToEnd")


def test_defaults_keep_legacy_parameters(defaults, repo_dir):
    c = cfg(defaults, repo_dir)
    assert c["max_mismatches"] is None and c["max_multimappers"] is None and c["allow_indels"] is None
    assert c["soft_clipping"] == "reject"
    assert bowtie_params(c) == "-v 1 -m 10 --best --strata -S"
    assert star_params(cfg(defaults, repo_dir, aligner="star")) == " ".join(defaults["star_map_params"].split())


def test_common_settings_translate_per_aligner(defaults, repo_dir):
    c = cfg(defaults, repo_dir, max_mismatches=2, max_multimappers=5)
    assert bowtie_params(c) == "-v 2 -m 5 --best --strata -S"
    s = star_params(cfg(defaults, repo_dir, aligner="star", max_mismatches=2, max_multimappers=5, allow_indels=False))
    assert "--outFilterMismatchNmax 2" in s and "--outFilterMismatchNoverReadLmax 1" in s
    assert "--outFilterMultimapNmax 5" in s and "--outSAMmultNmax 1" in s and "--outMultimapperOrder Random" in s
    assert "--scoreDelOpen -1000" in s and "--scoreInsOpen -1000" in s
    b2 = bowtie2_params(cfg(defaults, repo_dir, aligner="bowtie2", max_mismatches=2, max_multimappers=5))
    assert "-k 11" in b2 and "--score-min C,-12,0" in b2 and "--rdg 1000,1000" in b2 and "--end-to-end" in b2
    assert "--local" not in b2


def test_bowtie2_defaults_equal_bowtie_v1_m10(defaults, repo_dir):
    c = cfg(defaults, repo_dir, aligner="bt2")
    assert c["aligner"] == "bowtie2"
    b2 = bowtie2_params(c)
    assert "-k 21" in b2 and "--score-min C,-6,0" in b2 and "--mp 6,6" in b2
    sel = select_args(c, "bowtie2")
    assert "--max-mismatches 1" in sel and "--max-multimappers 10" in sel and "--report-limit 21" in sel
    assert "--soft-clips reject" in sel and "--allow-indels" not in sel
    gaps = bowtie2_params(cfg(defaults, repo_dir, aligner="bowtie2", allow_indels=True))
    assert "--rdg" not in gaps
    assert "--allow-indels" in select_args(cfg(defaults, repo_dir, aligner="bowtie2", allow_indels=True), "bowtie2")


def test_star_selection_only_checks_clips_and_gaps(defaults, repo_dir):
    sel = select_args(cfg(defaults, repo_dir, aligner="star"), "star")
    assert "--allow-indels" in sel and "--max-multimappers 1000000" in sel  # legacy: STAR keeps its gaps
    assert "--allow-indels" not in select_args(cfg(defaults, repo_dir, aligner="star", allow_indels=False), "star")


@pytest.mark.parametrize("kw,msg", [
    ({"aligner": "bowtie2", "bowtie2_map_params": "--local"}, "local alignment"),
    ({"aligner": "bowtie2", "bowtie2_map_params": "--very-sensitive-local"}, "local alignment"),
    ({"aligner": "bowtie2", "bowtie2_map_params": "--end-to-end -k 5"}, "-k"),
    ({"aligner": "bowtie2", "bowtie2_map_params": "--score-min L,0,-0.2"}, "--score-min"),
    ({"aligner": "star", "star_map_params": "--runMode alignReads --alignEndsType Local"}, "soft clipping"),
    ({"aligner": "star", "star_map_params": "--runMode alignReads"}, "soft clipping"),
    ({"aligner": "bowtie", "allow_indels": True}, "cannot align with gaps"),
    ({"soft_clipping": "keep"}, "soft_clipping"),
    ({"max_mismatches": -1}, "max_mismatches"),
    ({"max_multimappers": 0}, "max_multimappers"),
    ({"aligner": "bwa"}, "Unknown aligner"),
])
def test_unsafe_or_invalid_settings_are_rejected(defaults, repo_dir, kw, msg):
    with pytest.raises(ConfigError, match=msg):
        cfg(defaults, repo_dir, **kw)


def test_clipping_allowed_only_with_hard_clips(defaults, repo_dir):
    c = cfg(defaults, repo_dir, aligner="bowtie2", bowtie2_map_params="--local", soft_clipping="hard_clip")
    b2 = bowtie2_params(c)
    assert "--local" in b2 and "--score-min" not in b2  # local scoring left to bowtie2
    assert "--soft-clips hard_clip" in select_args(c, "bowtie2")
    s = cfg(defaults, repo_dir, aligner="star", star_map_params="--runMode alignReads --alignEndsType Local",
            soft_clipping="hard_clip")
    assert "--soft-clips hard_clip" in select_args(s, "star")


def test_comma_values_are_kept(defaults, repo_dir):
    b2 = bowtie2_params(cfg(defaults, repo_dir, aligner="bowtie2"))
    assert "-i S,1,0.5" in b2 and "--mp 6,6" in b2
