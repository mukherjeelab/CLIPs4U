"""Aligner command lines from the common alignment settings (Phase 3).

Common settings (config):
  max_mismatches    mismatches per alignment (conversion-aware: non-conversion mismatches)
  max_multimappers  best-stratum alignments a read may have; one alignment per read is reported
  allow_indels      gapped alignments (bowtie: never possible)
  soft_clipping     reject | hard_clip - what happens to soft-clipped alignments (bowtie2 --local,
                    STAR Local / Extend5pOfRead1). PARalyzer 1.5 mis-counts conversions in soft-clipped
                    reads, so they never reach it: they are rejected or converted to hard clips.
  conversion_aware  count conversions (CONVERSION, in read orientation) separately from other
                    mismatches; up to max_conversions are allowed on top of max_mismatches (Phase 3.3)
  max_conversions   default: bowtie 3 - max_mismatches (bowtie allows at most -v 3), otherwise 4

Aligners:
  bowtie   ``-v N -m M --best --strata`` (legacy). Conversion-aware: ``-v N+K -k 2M+1 --best`` and the
           selection step (approach 3.3a)
  bowtie2  ``-k 2M+1`` with a constant score threshold + selection step (3.1); conversion-aware: the
           threshold covers N+K mismatches
  star     own filters; output checked for soft clips / gaps only
  ngm      NextGenMap with SLAM-seq scoring (T>C cheap, other mismatches full penalty), end-to-end
           (approach 3.3b); always conversion-aware, T>C only
  hisat3n  HISAT-3N three-letter alignment (``--base-change T,C`` / ``G,A``), ``--no-softclip``
           (approach 3.3c); always conversion-aware

``None`` (empty in the config) keeps ``bowtie_map_params`` / ``star_map_params`` unchanged - the
behaviour before Phase 3. The other aligners have no legacy: 1 mismatch, 10 multimappers, no gaps.
"""

from __future__ import annotations

from typing import Any, Mapping

from clips4u.extref import PREFIX as CONTIG_PREFIX  # extended-reference contig names

DEFAULT_MISMATCHES = 1
DEFAULT_MULTIMAPPERS = 10
DEFAULT_CONVERSIONS = 4
#: mismatch penalty used with constant score thresholds (FASTA input: maximum quality)
MM_PENALTY = 6
BOWTIE_MAX_V = 3
#: hits requested per read with multimapper_assignment: prefer_contigs - tRNA genes have up to ~30
#: identical genomic copies, all of them must be listed for the contig hit to be found reliably
PREFER_CONTIGS_REPORT_LIMIT = 101

#: aligners whose output always goes through the selection step
SELECTING = ("bowtie2", "ngm", "hisat3n")
#: aligners that always count conversions separately
ALWAYS_CONVERSION_AWARE = ("ngm", "hisat3n")
COMMON_RESERVED = ("-k", "-f", "-q", "-U", "-x", "-S", "-p", "--threads", "--un", "--al")
BOWTIE2_RESERVED = COMMON_RESERVED + ("-a", "--all", "-M", "--score-min", "--mp", "--np", "--rdg", "--rfg")
HISAT3N_RESERVED = BOWTIE2_RESERVED + ("--base-change", "--no-softclip", "--sp")
NGM_RESERVED = ("-r", "--reference", "-q", "--qry", "-o", "--output", "-n", "--topn", "--strata", "-t",
                "--threads", "--slam-seq", "--bs-mapping", "-l", "--local", "-e", "--end-to-end",
                "--gap-read-penalty", "--gap-ref-penalty", "-k", "--kmer", "--kmer-skip")
STAR_LOCAL_ENDS = ("Local", "Extend5pOfRead1", "Extend5pOfReads12")
BOWTIE2_LOCAL = ("--local", "--very-sensitive-local", "--sensitive-local", "--fast-local", "--very-fast-local")
HISAT3N_BASE_CHANGE = {"T>C": "T,C", "G>A": "G,A"}
#: NextGenMap k-mer settings for 15-50 nt reads (index files depend on them)
NGM_KMER, NGM_KMER_SKIP = 10, 0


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


def drop_option(params: str, name: str, takes_value: bool = False) -> str:
    toks = tokens(params)
    out, i = [], 0
    while i < len(toks):
        if toks[i] == name:
            i += 2 if takes_value else 1
            continue
        out.append(toks[i])
        i += 1
    return " ".join(out)


def conversion_aware(cfg: Mapping[str, Any]) -> bool:
    return cfg["aligner"] in ALWAYS_CONVERSION_AWARE or bool(cfg.get("conversion_aware"))


def prefer_contigs(cfg: Mapping[str, Any]) -> bool:
    return cfg.get("multimapper_assignment") == "prefer_contigs"


def bowtie_k_mode(cfg: Mapping[str, Any]) -> bool:
    """bowtie reports all hits (-k) and the selection step chooses (instead of -m / --strata)."""
    return cfg["aligner"] == "bowtie" and (conversion_aware(cfg) or prefer_contigs(cfg))


def settings(cfg: Mapping[str, Any]) -> dict:
    """Effective limits of the selection step (and of the aligners that use it)."""
    aligner = cfg["aligner"]
    mm = cfg.get("max_mismatches")
    mult = cfg.get("max_multimappers")
    if aligner == "bowtie":  # legacy defaults are in bowtie_map_params
        mm = int(option_value(cfg["bowtie_map_params"], ("-v",)) or DEFAULT_MISMATCHES) if mm is None else mm
        mult = int(option_value(cfg["bowtie_map_params"], ("-m",)) or DEFAULT_MULTIMAPPERS) if mult is None else mult
    mm = DEFAULT_MISMATCHES if mm is None else mm
    mult = DEFAULT_MULTIMAPPERS if mult is None else mult
    conv = cfg.get("max_conversions")
    aware = conversion_aware(cfg)
    if conv is None:
        conv = max(0, BOWTIE_MAX_V - mm) if aligner == "bowtie" else DEFAULT_CONVERSIONS
    return {"max_mismatches": mm, "max_multimappers": mult, "max_conversions": conv if aware else 0,
            "conversion_aware": aware,
            # one more than allowed tells "too many"; the slack keeps reads whose best stratum is
            # small but which also have worse hits
            "report_limit": max(2 * mult + 1, PREFER_CONTIGS_REPORT_LIMIT if prefer_contigs(cfg) else 0),
            "allow_indels": bool(cfg.get("allow_indels"))}


def _gaps_off(opts: list, s: dict):
    if not s["allow_indels"]:
        opts.append("--rdg 1000,1000 --rfg 1000,1000")


# --- bowtie (1) -------------------------------------------------------------------------------

def bowtie_params(cfg: Mapping[str, Any]) -> str:
    """bowtie_map_params with -v / -m replaced by the common settings when these are set;
    conversion-aware: all alignments with up to N+K mismatches (-k), selection afterwards."""
    params = " ".join(tokens(cfg["bowtie_map_params"]))
    if bowtie_k_mode(cfg):
        s = settings(cfg)
        params = drop_option(drop_option(params, "-m", True), "--strata")
        params = set_option(params, "-v", s["max_mismatches"] + s["max_conversions"])
        params = set_option(params, "-k", s["report_limit"])
        if "--best" not in tokens(params):
            params += " --best"
        return params
    if cfg.get("max_mismatches") is not None:
        params = set_option(params, "-v", cfg["max_mismatches"])
    if cfg.get("max_multimappers") is not None:
        params = set_option(params, "-m", cfg["max_multimappers"])
    return params


# --- bowtie2 ----------------------------------------------------------------------------------

def bowtie2_local(cfg: Mapping[str, Any]) -> bool:
    return has_option(cfg.get("bowtie2_map_params", ""), BOWTIE2_LOCAL)


def bowtie2_params(cfg: Mapping[str, Any]) -> str:
    """Full bowtie2 option string (without -x / -U / -p)."""
    s = settings(cfg)
    user = " ".join(tokens(cfg["bowtie2_map_params"]))
    # unaligned reads stay in the output: the selection step counts them for the report
    opts = [f"-k {s['report_limit']}", "-f"]
    if not bowtie2_local(cfg):
        # constant threshold: (mismatches + conversions) x mismatch penalty, independent of read length
        budget = s["max_mismatches"] + s["max_conversions"]
        opts.append(f"--mp {MM_PENALTY},{MM_PENALTY} --np {MM_PENALTY} --score-min C,-{MM_PENALTY * budget},0")
        _gaps_off(opts, s)
    return " ".join([user] + opts).strip()


# --- HISAT-3N ---------------------------------------------------------------------------------

def hisat3n_params(cfg: Mapping[str, Any]) -> str:
    """HISAT-3N options: conversions are free in the 3-letter alignment, the threshold covers the
    other mismatches; never soft clips."""
    s = settings(cfg)
    user = " ".join(tokens(cfg["hisat3n_map_params"]))
    opts = [f"--base-change {HISAT3N_BASE_CHANGE[cfg['CONVERSION']]}", "--no-softclip", f"-k {s['report_limit']}",
            "-f", f"--mp {MM_PENALTY},{MM_PENALTY} --np {MM_PENALTY} --score-min C,-{MM_PENALTY * s['max_mismatches']},0"]
    _gaps_off(opts, s)
    return " ".join([user] + opts).strip()


def hisat3n_index_name(cfg: Mapping[str, Any]) -> str:
    return "hisat3n_" + HISAT3N_BASE_CHANGE[cfg["CONVERSION"]].replace(",", "") + "_index"


# --- NextGenMap -------------------------------------------------------------------------------

def ngm_params(cfg: Mapping[str, Any]) -> str:
    """NextGenMap options (without -r / -q / -o / -t): SLAM-seq scoring, end-to-end, top-n hits."""
    s = settings(cfg)
    user = " ".join(tokens(cfg["ngm_map_params"]))
    opts = ["--slam-seq 2", "-e", f"-n {s['report_limit']}", "--strata", f"-k {NGM_KMER}",
            f"--kmer-skip {NGM_KMER_SKIP}"]
    if not s["allow_indels"]:
        opts.append("--gap-read-penalty 100 --gap-ref-penalty 100")
    return " ".join([user] + opts).strip()


def ngm_index_name() -> str:
    return f"ngm_k{NGM_KMER}_s{NGM_KMER_SKIP}_index"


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

def uses_selection(cfg: Mapping[str, Any]) -> bool:
    return cfg["aligner"] in SELECTING or cfg["aligner"] == "star" or (
        cfg["aligner"] == "bowtie" and (bowtie_k_mode(cfg) or bool(cfg.get("mismatch_length_budget"))))


def select_args(cfg: Mapping[str, Any], aligner: str | None = None) -> str:
    """Arguments of ``select_alignments.py`` (STAR: only the soft-clip / gap checks - STAR applies the
    mismatch and multimapper limits itself)."""
    aligner = aligner or cfg["aligner"]
    min_len = cfg.get("MINIMUM_READ_LENGTH") or 15
    common = f"--soft-clips {cfg['soft_clipping']} --min-aligned-length {min_len}"
    if aligner == "star":
        args = f"--max-mismatches 1000000 --max-multimappers 1000000 {common}"
        if cfg.get("mismatch_length_budget"):
            args += f" --length-budget {cfg['mismatch_length_budget']}"
        return args + ("" if cfg.get("allow_indels") is False else " --allow-indels")
    s = settings({**cfg, "aligner": aligner})
    args = (f"--max-mismatches {s['max_mismatches']} --max-multimappers {s['max_multimappers']} "
            f"--report-limit {s['report_limit']} {common}")
    if cfg.get("mismatch_length_budget"):
        args += f" --length-budget {cfg['mismatch_length_budget']}"
    if aligner == "bowtie":
        args += " --best-first"  # bowtie -k ... --best lists hits by increasing mismatches
    if s["conversion_aware"]:
        # quoted: "T>C" would otherwise be a shell redirection
        args += f" --conversion '{cfg['CONVERSION']}' --max-conversions {s['max_conversions']}"
    if prefer_contigs(cfg):
        args += f" --prefer-prefix {CONTIG_PREFIX}"
        if cfg.get("contig_mismatch_slack"):
            args += f" --prefer-slack {int(cfg['contig_mismatch_slack'])}"
    return args + (" --allow-indels" if s["allow_indels"] else "")


def _reserved(params: str, reserved) -> list:
    return [t for t in reserved if has_option(params, (t,))]


def check(cfg: Mapping[str, Any]) -> list:
    """Configuration errors of the alignment settings (empty list: fine)."""
    errors = []
    aligner = cfg["aligner"]
    clip_hint = ("PARalyzer mis-counts conversions in soft-clipped reads. Use end-to-end alignment "
                 "(recommended) or set soft_clipping: hard_clip")
    for name, key, reserved in (("bowtie2", "bowtie2_map_params", BOWTIE2_RESERVED),
                                ("hisat3n", "hisat3n_map_params", HISAT3N_RESERVED),
                                ("ngm", "ngm_map_params", NGM_RESERVED)):
        if aligner == name:
            used = _reserved(cfg.get(key, ""), reserved)
            if used:
                errors.append(f"{key} must not contain {', '.join(used)} (set by the workflow from "
                              "max_mismatches / max_multimappers / allow_indels / CONVERSION)")
    if aligner == "bowtie2" and bowtie2_local(cfg) and cfg["soft_clipping"] != "hard_clip":
        errors.append("bowtie2 local alignment soft-clips read ends; " + clip_hint)
    if aligner == "star" and star_soft_clips(cfg["star_map_params"]) and cfg["soft_clipping"] != "hard_clip":
        errors.append("star_map_params allow soft clipping (--alignEndsType missing, Local or Extend5p...); "
                      + clip_hint)
    if aligner == "bowtie" and cfg.get("allow_indels"):
        errors.append("allow_indels: bowtie (1) cannot align with gaps; use bowtie2, hisat3n or STAR")
    if aligner == "star" and cfg.get("conversion_aware"):
        errors.append("conversion_aware is not available for STAR (use bowtie, bowtie2, ngm or hisat3n)")
    if prefer_contigs(cfg) and not cfg.get("extended_reference"):
        errors.append("multimapper_assignment: prefer_contigs needs extended_reference: True")
    if prefer_contigs(cfg) and aligner == "star":
        errors.append("multimapper_assignment: prefer_contigs is not available for STAR (reports one hit per read)")
    if cfg.get("contig_mismatch_slack") and not prefer_contigs(cfg):
        errors.append("contig_mismatch_slack needs multimapper_assignment: prefer_contigs")
    if aligner == "ngm" and cfg.get("CONVERSION", "T>C") != "T>C":
        errors.append("NextGenMap SLAM-seq scoring supports only T>C conversions")
    if aligner == "bowtie" and conversion_aware(cfg):
        s = settings(cfg)
        if s["max_mismatches"] + s["max_conversions"] > BOWTIE_MAX_V:
            errors.append(f"bowtie allows at most {BOWTIE_MAX_V} mismatches: max_mismatches + max_conversions "
                          f"= {s['max_mismatches'] + s['max_conversions']}")
    return errors
