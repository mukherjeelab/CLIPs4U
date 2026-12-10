"""Aligner command lines from the common alignment settings (Phase 3.1 / 3.2).

Common settings (config):
  max_mismatches    mismatches per alignment (bowtie -v, bowtie2 via selection, STAR outFilterMismatchNmax)
  max_multimappers  best-stratum alignments a read may have (bowtie -m, bowtie2 via selection,
                    STAR outFilterMultimapNmax; one alignment per read is reported)
  allow_indels      gapped alignments (bowtie: never possible)
  soft_clipping     reject | hard_clip - what happens to soft-clipped alignments (bowtie2 --local,
                    STAR Local / Extend5pOfRead1). PARalyzer 1.5 mis-counts conversions in soft-clipped
                    reads, so they never reach it: they are rejected or converted to hard clips.

``None`` (empty in the config) keeps the aligner's own parameters (``bowtie_map_params``,
``star_map_params``) unchanged - the behaviour before Phase 3. bowtie2 has no such legacy:
its defaults are 1 mismatch, 10 multimappers, no gaps (= bowtie ``-v 1 -m 10 --best --strata``).
"""

from __future__ import annotations

from typing import Any, Mapping

BOWTIE2_DEFAULT_MISMATCHES = 1
BOWTIE2_DEFAULT_MULTIMAPPERS = 10
#: bowtie2 mismatch penalty used with the constant score threshold (FASTA input: maximum quality)
BOWTIE2_MM_PENALTY = 6
#: options the workflow sets itself (alignment count / scoring) - not allowed in bowtie2_map_params
BOWTIE2_RESERVED = ("-k", "-a", "--all", "-M", "--score-min", "--mp", "--np", "--rdg", "--rfg", "-f", "-q",
                    "-U", "-x", "-S", "-p", "--threads", "--un", "--al")
STAR_LOCAL_ENDS = ("Local", "Extend5pOfRead1", "Extend5pOfReads12")


def tokens(params: str) -> list:
    """Whitespace-separated tokens (commas are part of values, e.g. bowtie2 ``-i S,1,0.5``)."""
    return (params or "").split()


def option_value(params: str, names) -> str | None:
    """Value of the last occurrence of an option (``-v 1`` / ``--alignEndsType EndToEnd``)."""
    toks = tokens(params)
    value = None
    for i, t in enumerate(toks):
        if t in names and i + 1 < len(toks):
            value = toks[i + 1]
    return value


def has_option(params: str, names) -> bool:
    return any(t in names or any(t.startswith(n + "=") for n in names if n.startswith("--"))
               for t in tokens(params))


def set_option(params: str, name: str, value) -> str:
    """Replace (all occurrences of) ``name <value>`` or append it."""
    toks = tokens(params)
    out, i, done = [], 0, False
    while i < len(toks):
        if toks[i] == name and i + 1 < len(toks):
            if not done:
                out += [name, str(value)]
                done = True
            i += 2
            continue
        out.append(toks[i])
        i += 1
    if not done:
        out += [name, str(value)]
    return " ".join(out)


# --- bowtie (1) -------------------------------------------------------------------------------

def bowtie_params(cfg: Mapping[str, Any]) -> str:
    """bowtie_map_params with -v / -m replaced by the common settings when these are set."""
    params = " ".join(tokens(cfg["bowtie_map_params"]))
    if cfg.get("max_mismatches") is not None:
        params = set_option(params, "-v", cfg["max_mismatches"])
    if cfg.get("max_multimappers") is not None:
        params = set_option(params, "-m", cfg["max_multimappers"])
    return params


# --- bowtie2 ----------------------------------------------------------------------------------

def bowtie2_local(cfg: Mapping[str, Any]) -> bool:
    return has_option(cfg.get("bowtie2_map_params", ""), ("--local", "--very-sensitive-local",
                                                         "--sensitive-local", "--fast-local",
                                                         "--very-fast-local"))


def bowtie2_settings(cfg: Mapping[str, Any]) -> dict:
    mm = cfg.get("max_mismatches")
    mult = cfg.get("max_multimappers")
    mm = BOWTIE2_DEFAULT_MISMATCHES if mm is None else mm
    mult = BOWTIE2_DEFAULT_MULTIMAPPERS if mult is None else mult
    # one more than allowed tells "too many"; the extra slack keeps reads whose best stratum is
    # small but which also have worse hits
    report_limit = 2 * mult + 1
    return {"max_mismatches": mm, "max_multimappers": mult, "report_limit": report_limit,
            "allow_indels": bool(cfg.get("allow_indels"))}


def bowtie2_params(cfg: Mapping[str, Any]) -> str:
    """Full bowtie2 option string (without -x / -U / -p)."""
    s = bowtie2_settings(cfg)
    user = " ".join(tokens(cfg["bowtie2_map_params"]))
    # unaligned reads stay in the output: the selection step counts them for the report
    opts = [f"-k {s['report_limit']}", "-f"]
    if not bowtie2_local(cfg):
        # constant threshold: max_mismatches x mismatch penalty, independent of the read length
        pen = BOWTIE2_MM_PENALTY
        opts.append(f"--mp {pen},{pen} --np {pen} --score-min C,-{pen * s['max_mismatches']},0")
        if not s["allow_indels"]:
            opts.append("--rdg 1000,1000 --rfg 1000,1000")
    return " ".join([user] + opts).strip()


# --- STAR -------------------------------------------------------------------------------------

def star_soft_clips(params: str) -> bool:
    """STAR clips ends unless ``--alignEndsType EndToEnd`` (its default is Local)."""
    ends = option_value(params, ("--alignEndsType",))
    return ends is None or ends in STAR_LOCAL_ENDS


def star_params(cfg: Mapping[str, Any]) -> str:
    params = " ".join(tokens(cfg["star_map_params"]))
    if cfg.get("max_mismatches") is not None:
        params = set_option(params, "--outFilterMismatchNmax", cfg["max_mismatches"])
        # the relative limit would otherwise still apply on top of the absolute one
        params = set_option(params, "--outFilterMismatchNoverReadLmax", 1)
    mult = cfg.get("max_multimappers")
    if mult is not None:
        params = set_option(params, "--outFilterMultimapNmax", mult)
    mult = int(option_value(params, ("--outFilterMultimapNmax",)) or 10)  # STAR default: 10
    if mult > 1:
        # one (random) alignment per read: PARalyzer must not see a read twice
        params = set_option(params, "--outSAMmultNmax", 1)
        params = set_option(params, "--outMultimapperOrder", "Random")
    if cfg.get("allow_indels") is False:
        # gap penalties far above any achievable score
        params = set_option(params, "--scoreDelOpen", -1000)
        params = set_option(params, "--scoreInsOpen", -1000)
    return params


# --- selection step ---------------------------------------------------------------------------

def select_args(cfg: Mapping[str, Any], aligner: str) -> str:
    """Arguments of ``select_alignments.py`` for an aligner (bowtie2: full selection; STAR: only the
    soft-clip / gap checks - STAR applies mismatch and multimapper limits itself)."""
    min_len = cfg.get("MINIMUM_READ_LENGTH") or 15
    common = f"--soft-clips {cfg['soft_clipping']} --min-aligned-length {min_len}"
    if aligner == "bowtie2":
        s = bowtie2_settings(cfg)
        args = (f"--max-mismatches {s['max_mismatches']} --max-multimappers {s['max_multimappers']} "
                f"--report-limit {s['report_limit']} {common}")
        return args + (" --allow-indels" if s["allow_indels"] else "")
    if aligner == "star":
        args = f"--max-mismatches 1000000 --max-multimappers 1000000 {common}"
        return args + ("" if cfg.get("allow_indels") is False else " --allow-indels")
    raise ValueError(f"no selection step for aligner {aligner!r}")


def check(cfg: Mapping[str, Any]) -> list:
    """Configuration errors of the alignment settings (empty list: fine)."""
    errors = []
    if cfg["aligner"] == "bowtie2":
        used = [t for t in BOWTIE2_RESERVED if has_option(cfg["bowtie2_map_params"], (t,))]
        if used:
            errors.append(f"bowtie2_map_params must not contain {', '.join(used)} (set by the workflow from "
                          "max_mismatches / max_multimappers / allow_indels)")
        if bowtie2_local(cfg) and cfg["soft_clipping"] != "hard_clip":
            errors.append("bowtie2 local alignment soft-clips read ends; PARalyzer mis-counts conversions in "
                          "soft-clipped reads. Use end-to-end alignment (recommended) or set "
                          "soft_clipping: hard_clip")
    if cfg["aligner"] == "star" and star_soft_clips(cfg["star_map_params"]) and cfg["soft_clipping"] != "hard_clip":
        errors.append("star_map_params allow soft clipping (--alignEndsType missing, Local or Extend5p...); "
                      "PARalyzer mis-counts conversions in soft-clipped reads. Add --alignEndsType EndToEnd "
                      "(recommended) or set soft_clipping: hard_clip")
    if cfg["aligner"] == "bowtie" and cfg.get("allow_indels"):
        errors.append("allow_indels: bowtie (1) cannot align with gaps; use bowtie2 or STAR")
    return errors
