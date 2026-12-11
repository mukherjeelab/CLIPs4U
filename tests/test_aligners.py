"""Aligner options from the common alignment settings (Phase 3.1 / 3.2)."""

import pytest

from clips4u.aligners import (bowtie2_params, bowtie_params, hisat3n_params, ngm_params, option_value, select_args,
                              set_option,
                              star_params, star_soft_clips)
from clips4u.config import ConfigError, merge_config, normalize_config


#: the pre-Phase-4.5 defaults: plain bowtie -v 1 -m 10 on the genome (most tests check option translation)
LEGACY = {"extended_reference": False, "conversion_aware": False}


def cfg(defaults, repo_dir, **kw):
    return normalize_config(merge_config(defaults, {"three_prime_adapter": "A", **LEGACY, **kw}), repo_dir)


def test_phase45_defaults(defaults, repo_dir):
    """Shipped defaults: extended reference, conversion-aware bowtie + length budget, contig preference + slack."""
    c = normalize_config(merge_config(defaults, {"three_prime_adapter": "A"}), repo_dir)
    assert c["extended_reference"] and c["genomic_copy_masking"] == "none"
    assert c["conversion_aware"] and c["multimapper_assignment"] == "prefer_contigs"
    assert c["mismatch_length_budget"] == "15:0,20:2,26:3" and c["contig_mismatch_slack"] == 0
    p = bowtie_params(c).split()
    assert p[p.index("-v") + 1] == "3" and p[p.index("-k") + 1] == "101" and "--best" in p and "-m" not in p
    sel = select_args(c)
    for opt in ("--conversion 'T>C'", "--max-conversions 2", "--length-budget 15:0,20:2,26:3",
                "--prefer-prefix ext_", "--soft-clips reject"):
        assert opt in sel
    assert "--prefer-slack" not in sel  # opt-in (cost ZFP36 pc genes)
    # STAR: no contig preference / conversion-aware alignment (not available), budget off, no config error
    star = normalize_config(merge_config(defaults, {"three_prime_adapter": "A", "aligner": "star"}), repo_dir)
    assert not star["conversion_aware"] and star["multimapper_assignment"] == "random"
    assert star["contig_mismatch_slack"] == 0 and star["mismatch_length_budget"] == ""
    # HISAT-3N is always conversion-aware: budget on by default; "off" disables it
    h3n = normalize_config(merge_config(defaults, {"three_prime_adapter": "A", "aligner": "hisat3n"}), repo_dir)
    assert h3n["mismatch_length_budget"] == "15:0,20:2,26:3"
    off = normalize_config(merge_config(defaults, {"three_prime_adapter": "A", "mismatch_length_budget": "off"}),
                           repo_dir)
    assert off["mismatch_length_budget"] == ""
    # genome only: random assignment, no slack
    g = normalize_config(merge_config(defaults, {"three_prime_adapter": "A", "extended_reference": False}), repo_dir)
    assert g["multimapper_assignment"] == "random" and g["contig_mismatch_slack"] == 0 and g["conversion_aware"]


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


def test_conversion_aware_bowtie(defaults, repo_dir):
    c = cfg(defaults, repo_dir, conversion_aware=True)
    p = bowtie_params(c)
    assert p.split() == ["-v", "3", "--best", "-S", "-k", "21"] or set(p.split()) == {"-v", "3", "--best", "-S", "-k", "21"}
    assert "-m" not in p.split() and "--strata" not in p.split()
    sel = select_args(c)
    assert "--conversion 'T>C' --max-conversions 2" in sel and "--max-mismatches 1" in sel and "--best-first" in sel
    with pytest.raises(ConfigError, match="at most 3 mismatches"):
        cfg(defaults, repo_dir, conversion_aware=True, max_conversions=3)
    assert "--max-conversions 1" in select_args(cfg(defaults, repo_dir, conversion_aware=True, max_mismatches=2))


def test_conversion_aware_bowtie2_budget(defaults, repo_dir):
    c = cfg(defaults, repo_dir, aligner="bowtie2", conversion_aware=True, max_conversions=3)
    assert "--score-min C,-24,0" in bowtie2_params(c)
    assert "--conversion 'T>C' --max-conversions 3" in select_args(c)


def test_hisat3n_and_ngm_options(defaults, repo_dir):
    h = cfg(defaults, repo_dir, aligner="hisat-3n")
    hp = hisat3n_params(h)
    assert "--base-change T,C" in hp and "--no-softclip" in hp and "--score-min C,-6,0" in hp and "-k 21" in hp
    assert "--conversion 'T>C' --max-conversions 4" in select_args(h)
    assert "--base-change G,A" in hisat3n_params(cfg(defaults, repo_dir, aligner="hisat3n", CONVERSION="G>A"))
    n = cfg(defaults, repo_dir, aligner="nextgenmap")
    np_ = ngm_params(n)
    assert "--slam-seq 2" in np_ and " -e" in np_ and "-n 21" in np_ and "--strata" in np_ and "-l" not in np_.split()
    assert "--conversion 'T>C'" in select_args(n)


@pytest.mark.parametrize("kw,msg", [
    ({"aligner": "ngm", "CONVERSION": "G>A"}, "only T>C"),
    ({"aligner": "ngm", "ngm_map_params": "-l"}, "-l"),
    ({"aligner": "ngm", "ngm_map_params": "--local"}, "--local"),
    ({"aligner": "hisat3n", "hisat3n_map_params": "--sp 1,0"}, "--sp"),
    ({"aligner": "hisat3n", "hisat3n_map_params": "--base-change C,T"}, "--base-change"),
    ({"aligner": "star", "conversion_aware": True}, "not available for STAR"),
])
def test_phase33_invalid_settings(defaults, repo_dir, kw, msg):
    with pytest.raises(ConfigError, match=msg):
        cfg(defaults, repo_dir, **kw)


def test_prefer_contigs(defaults, repo_dir):
    c = cfg(defaults, repo_dir, extended_reference=True, multimapper_assignment="prefer_contigs")
    p = bowtie_params(c).split()
    assert "-m" not in p and "--strata" not in p and "--best" in p and p[p.index("-k") + 1] == "101"
    assert p[p.index("-v") + 1] == "1"
    sel = select_args(c)
    assert "--prefer-prefix ext_" in sel and "--best-first" in sel and "--report-limit 101" in sel
    assert "--conversion" not in sel
    b2 = cfg(defaults, repo_dir, aligner="bowtie2", extended_reference=True, multimapper_assignment="prefer_contigs")
    assert "-k 101" in bowtie2_params(b2) and "--prefer-prefix ext_" in select_args(b2)
    assert "--prefer-prefix" not in select_args(cfg(defaults, repo_dir, extended_reference=True,
                                                    multimapper_assignment="random"))
    assert "--prefer-slack" not in sel
    slack = cfg(defaults, repo_dir, extended_reference=True, multimapper_assignment="prefer_contigs",
                contig_mismatch_slack=1)
    assert "--prefer-slack 1" in select_args(slack)


@pytest.mark.parametrize("kw,msg", [
    ({"multimapper_assignment": "prefer_contigs"}, "needs extended_reference"),
    ({"multimapper_assignment": "prefer_contigs", "extended_reference": True, "aligner": "star"}, "not available for STAR"),
    ({"multimapper_assignment": "contigs"}, "multimapper_assignment must be one of"),
    ({"contig_mismatch_slack": 1}, "contig_mismatch_slack needs multimapper_assignment"),
    ({"contig_mismatch_slack": -1}, "contig_mismatch_slack must be >= 0"),
])
def test_prefer_contigs_invalid(defaults, repo_dir, kw, msg):
    with pytest.raises(ConfigError, match=msg):
        cfg(defaults, repo_dir, **kw)
