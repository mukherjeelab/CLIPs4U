"""Configuration loading, merging, normalisation and validation."""

from __future__ import annotations

import os
import warnings
from collections import OrderedDict
from typing import Any, Mapping

import yaml

EMPTY = (None, "")

TRUE_VALUES = {"true", "yes", "y", "1", "t"}
FALSE_VALUES = {"false", "no", "n", "0", "f", ""}

ALIGNERS = {
    "bowtie": "bowtie", "b": "bowtie", "bt": "bowtie", "bowtie1": "bowtie",
    "star": "star", "s": "star",
    "bowtie2": "bowtie2", "bt2": "bowtie2", "b2": "bowtie2",
    "ngm": "ngm", "nextgenmap": "ngm",
    "hisat3n": "hisat3n", "hisat-3n": "hisat3n", "h3n": "hisat3n",
}
SOFT_CLIP_POLICIES = ("reject", "hard_clip")
MULTIMAPPER_ASSIGNMENTS = ("random", "prefer_contigs")
#: Phase 4.5 defaults (see docs/dev_changes.md, Phase 4.5): conversion-aware alignment for bowtie, the length
#: budget for every conversion-aware aligner, contig preference (+ slack) with the extended reference
CONVERSION_AWARE_BY_DEFAULT = ("bowtie",)
DEFAULT_LENGTH_BUDGET = "15:0,20:2,26:3"
PEAK_CALLERS = ("paralyzer", "pcliptools", "both")
DEFAULT_CONTIG_MISMATCH_SLACK = 0  # slack 1 cost ZFP36 24 pc genes (Phase 4.5): opt-in
CONVERSIONS = ("T>C", "G>A")
SIGNAL_EXTENSIONS = ("EXTEND_BY_READ", "HAFNER_APPROACH", "ADDITIONAL_NUCLEOTIDES_BEYOND_SIGNAL")
MOTIF_METHODS = ("meme", "dreme", "streme")
# used when motif_enrichment_params is empty; sequences are RNA sense strand, so no reverse complement
DEFAULT_MOTIF_PARAMS = {
    "meme": "-dna -mod anr -evt 0.05 -minw 3",
    "streme": "--rna --minw 4 --maxw 12",  # RNA alphabet: given strand only
    "dreme": "-dna -norc",
}
ORGANISMS = ("hs", "mm")
DEFAULT_GENOME_VERSION = {"hs": "50", "mm": "M39"}
FASTQ_EXTENSIONS = (".fastq.gz", ".fq.gz", ".fastq", ".fq")
BOOL_KEYS = ("nextseq", "rem_rep", "use_pcr_duplicates", "extended_reference", "mask_conversions",
             "discard_small_rna", "motif_exclude_small_rna", "conversion_aware")
STRING_KEYS = (
    "cutadapt_params1", "cutadapt_params2", "star_rem_reps_params",
    "bowtie_index_params", "bowtie_map_params", "star_index_params",
    "star_map_params", "motif_enrichment_params", "paralyzer_memory",
    "three_prime_adapter", "five_prime_adapter", "genome_fasta", "gtf",
    "annot_rank", "rep_idx", "bowtie_index_dir", "star_index_dir",
    "resources_dir", "samplesheet", "trna_source", "rmsk_source", "chrom_alias_source",
    "dfam_source", "rrna45s_source", "extra_contigs", "genomic_copy_masking", "extra_contigs_fasta",
    "snp_source", "snp_vcf", "mask_bed", "modification_source",
    "bowtie2_index_dir", "bowtie2_index_params", "bowtie2_map_params", "soft_clipping",
    "hisat3n_map_params", "ngm_map_params", "mismatch_length_budget", "multimapper_assignment",
)


class ConfigError(ValueError):
    """Raised when the user configuration is invalid."""


def to_bool(value: Any) -> bool:
    """Interpret YAML/CLI style booleans ("True", 1, "yes", "", None ...)."""
    if isinstance(value, bool):
        return value
    if value is None:
        return False
    if isinstance(value, (int, float)):
        return value != 0
    text = str(value).strip().lower()
    if text in TRUE_VALUES:
        return True
    if text in FALSE_VALUES:
        return False
    raise ConfigError(f"Cannot interpret {value!r} as a boolean")


def load_yaml(path: str) -> dict:
    with open(path, encoding="utf-8") as handle:
        data = yaml.safe_load(handle) or {}
    if not isinstance(data, dict):
        raise ConfigError(f"{path} does not contain a YAML mapping")
    return data


def find_config_in_dir(workdir: str) -> str | None:
    """Return the single YAML file in ``workdir`` (old auto-detection behaviour).

    Returns ``None`` if there is no YAML file, raises if there are several,
    because silently running without a config is never what the user wants.
    """
    candidates = sorted(
        f for f in os.listdir(workdir)
        if f.endswith((".yml", ".yaml")) and os.path.isfile(os.path.join(workdir, f))
    )
    if not candidates:
        return None
    if len(candidates) > 1:
        raise ConfigError(
            f"Multiple YAML files found in {workdir}: {', '.join(candidates)}. "
            "Please select one with --configfile."
        )
    return os.path.join(workdir, candidates[0])


def merge_config(defaults: Mapping[str, Any], user: Mapping[str, Any]) -> dict:
    """Overlay ``user`` on ``defaults``.

    Only ``None`` and ``""`` mean "use the default". ``False`` and ``0`` are
    real values and override the default (the previous implementation used a
    truthiness test, so e.g. ``nextseq: False`` could never override ``True``).
    """
    merged = dict(defaults)
    unknown = [k for k in user if k not in defaults]
    if unknown:
        warnings.warn(f"Unknown configuration keys (ignored by defaults): {', '.join(sorted(unknown))}")
    for key, value in user.items():
        if value in EMPTY:
            merged.setdefault(key, value)
            continue
        merged[key] = value
    return merged


def _as_str(value: Any) -> str:
    return "" if value in EMPTY else str(value)


def normalize_config(cfg: Mapping[str, Any], repo_dir: str) -> dict:
    """Validate the merged configuration and convert values to canonical types."""
    out = dict(cfg)

    for key in STRING_KEYS:
        out[key] = _as_str(out.get(key))

    for key in BOOL_KEYS:
        out[key] = to_bool(out.get(key))
    if cfg.get("extended_reference") in EMPTY:
        # Phase 4.5 default: on for the built-in genomes; off with a custom genome (contig sources may be missing)
        # or user-supplied indexes (they would lack the contigs)
        out["extended_reference"] = not (out["genome_fasta"] or out["bowtie_index_dir"] or out["bowtie2_index_dir"]
                                         or out["star_index_dir"])
    if cfg.get("motif_exclude_small_rna") in EMPTY:
        out["motif_exclude_small_rna"] = True  # default on
    # filter library without the RNAs of the extended reference's contigs: default follows extended_reference
    excl = cfg.get("rep_library_exclude_contig_rnas")
    out["rep_library_exclude_contig_rnas"] = out["extended_reference"] if excl in EMPTY else to_bool(excl)

    # threads
    try:
        threads = out.get("threads")
        out["threads"] = 1 if threads in EMPTY else int(threads)
    except (TypeError, ValueError):
        raise ConfigError(f"threads must be an integer, got {cfg.get('threads')!r}")
    if out["threads"] < 1:
        raise ConfigError("threads must be >= 1")

    # adapters
    if not out["three_prime_adapter"] and not out["five_prime_adapter"]:
        raise ConfigError("At least one of three_prime_adapter / five_prime_adapter must be provided")

    # umi
    umi = out.get("umi")
    try:
        out["umi"] = 0 if umi in EMPTY else int(umi)
    except (TypeError, ValueError):
        raise ConfigError(f"umi must be an integer (positive: 5' UMI, negative: 3' UMI), got {umi!r}")

    # aligner
    aligner = _as_str(out.get("aligner")).strip().lower() or "bowtie"
    if aligner not in ALIGNERS:
        raise ConfigError(f"Unknown aligner {cfg.get('aligner')!r}; use 'bowtie', 'bowtie2', 'star', 'ngm' or "
                          "'hisat3n'")
    out["aligner"] = ALIGNERS[aligner]

    # common alignment settings (empty: keep the aligner's own parameters, see clips4u.aligners)
    for key, low in (("max_mismatches", 0), ("max_multimappers", 1), ("max_conversions", 0),
                     ("contig_mismatch_slack", 0)):
        value = cfg.get(key)
        if value in EMPTY:
            out[key] = None
            continue
        try:
            out[key] = int(value)
        except (TypeError, ValueError):
            raise ConfigError(f"{key} must be an integer, got {value!r}")
        if out[key] < low:
            raise ConfigError(f"{key} must be >= {low}")
    out["allow_indels"] = None if cfg.get("allow_indels") in EMPTY else to_bool(cfg.get("allow_indels"))
    clip = (out["soft_clipping"] or "reject").lower()
    if clip not in SOFT_CLIP_POLICIES:
        raise ConfigError(f"soft_clipping must be one of {SOFT_CLIP_POLICIES}, got {clip!r}")
    out["soft_clipping"] = clip
    # Phase 4.5 defaults: empty values follow the aligner and extended_reference
    if cfg.get("conversion_aware") in EMPTY:
        out["conversion_aware"] = out["aligner"] in CONVERSION_AWARE_BY_DEFAULT
    assign = (out["multimapper_assignment"] or "").lower()
    if not assign:
        assign = "prefer_contigs" if out["extended_reference"] and out["aligner"] != "star" else "random"
    if assign not in MULTIMAPPER_ASSIGNMENTS:
        raise ConfigError(f"multimapper_assignment must be one of {MULTIMAPPER_ASSIGNMENTS}, got {assign!r}")
    out["multimapper_assignment"] = assign
    if out["contig_mismatch_slack"] is None:
        out["contig_mismatch_slack"] = DEFAULT_CONTIG_MISMATCH_SLACK if assign == "prefer_contigs" else 0
    budget_text = out["mismatch_length_budget"].strip().lower()
    if budget_text in ("off", "none", "0"):
        out["mismatch_length_budget"] = ""
    elif not budget_text:
        from clips4u.aligners import conversion_aware

        out["mismatch_length_budget"] = DEFAULT_LENGTH_BUDGET if conversion_aware(out) else ""
    if out["mismatch_length_budget"]:
        from clips4u.alnselect import parse_length_budget

        try:
            budget = parse_length_budget(out["mismatch_length_budget"])
        except ValueError:
            raise ConfigError("mismatch_length_budget must look like '15:0,20:2,26:3' "
                              "(min read length:max mismatches incl. conversions)")
        out["mismatch_length_budget"] = ",".join(f"{a}:{b}" for a, b in budget)

    # organism / genome
    organism = _as_str(out.get("organism")).strip().lower() or "hs"
    if organism not in ORGANISMS:
        raise ConfigError(f"organism must be one of {ORGANISMS}, got {organism!r}")
    out["organism"] = organism
    if bool(out["genome_fasta"]) != bool(out["gtf"]):
        raise ConfigError("genome_fasta and gtf must be provided together")
    out["genome_version"] = normalize_genome_version(organism, out.get("genome_version"))

    # PARalyzer
    conv = _as_str(out.get("CONVERSION")) or "T>C"
    if conv not in CONVERSIONS:
        raise ConfigError(f"CONVERSION must be one of {CONVERSIONS}, got {conv!r}")
    out["CONVERSION"] = conv
    ext = _as_str(out.get("signal_extension")) or "EXTEND_BY_READ"
    if ext not in SIGNAL_EXTENSIONS:
        raise ConfigError(f"signal_extension must be one of {SIGNAL_EXTENSIONS}, got {ext!r}")
    out["signal_extension"] = ext

    # peak caller (Phase 5): PARalyzer, PCLIPtools method (clips4u.pcliptools) or both
    caller = (_as_str(out.get("peak_caller")) or "paralyzer").strip().lower()
    if caller not in PEAK_CALLERS:
        raise ConfigError(f"peak_caller must be one of {PEAK_CALLERS}, got {caller!r}")
    out["peak_caller"] = caller
    for key, default, low in (("pcliptools_min_depth", 3, 1), ("pcliptools_min_width", 11, 1),
                              ("pcliptools_max_width", 50, 1), ("pcliptools_min_mapq", 55, 0),
                              ("pcliptools_min_baseq", 20, 0)):
        value = cfg.get(key)
        try:
            out[key] = default if value in EMPTY else int(value)
        except (TypeError, ValueError):
            raise ConfigError(f"{key} must be an integer, got {value!r}")
        if out[key] < low:
            raise ConfigError(f"{key} must be >= {low}")
    if out["pcliptools_min_width"] > out["pcliptools_max_width"]:
        raise ConfigError("pcliptools_min_width must not exceed pcliptools_max_width")
    try:
        fdr = cfg.get("pcliptools_fdr")
        out["pcliptools_fdr"] = 0.05 if fdr in EMPTY else float(fdr)
    except (TypeError, ValueError):
        raise ConfigError(f"pcliptools_fdr must be a number, got {cfg.get('pcliptools_fdr')!r}")
    if not 0 < out["pcliptools_fdr"] <= 1:
        raise ConfigError("pcliptools_fdr must be in (0, 1]")

    # motif enrichment
    method = (_as_str(out.get("motif_enrichment_method")) or "streme").lower()  # Phase 6: was meme
    if method not in MOTIF_METHODS:
        raise ConfigError(f"motif_enrichment_method must be one of {MOTIF_METHODS}, got {method!r}")
    out["motif_enrichment_method"] = method
    if not _as_str(out.get("motif_enrichment_params")):
        out["motif_enrichment_params"] = DEFAULT_MOTIF_PARAMS[method]
    cap = cfg.get("motif_max_clusters")
    try:
        # MEME run time grows steeply with the input (ZFP36 top 1000: 10 min); STREME takes seconds
        out["motif_max_clusters"] = (1000 if method == "meme" else 0) if cap in EMPTY else int(cap)
    except (TypeError, ValueError):
        raise ConfigError(f"motif_max_clusters must be an integer, got {cap!r}")
    if out["motif_max_clusters"] < 0:
        raise ConfigError("motif_max_clusters must be >= 0 (0: all clusters)")

    try:
        out["conversion_specificity_cutoff"] = float(
            0.6 if out.get("conversion_specificity_cutoff") in EMPTY else out["conversion_specificity_cutoff"]
        )
    except (TypeError, ValueError):
        raise ConfigError("conversion_specificity_cutoff must be a number")

    # extended reference (genome + mature small-RNA contigs)
    from clips4u.extref import MASKING_MODES, parse_classes

    try:
        out["extra_contigs"] = parse_classes(out.get("extra_contigs"))
    except ValueError as exc:
        raise ConfigError(str(exc))
    mode = (_as_str(out.get("genomic_copy_masking")) or "none").lower()
    if mode not in MASKING_MODES:
        raise ConfigError(f"genomic_copy_masking must be one of {MASKING_MODES}, got {mode!r}")
    out["genomic_copy_masking"] = mode
    try:
        flank = 50 if out.get("genomic_copy_flank") in EMPTY else int(out["genomic_copy_flank"])
    except (TypeError, ValueError):
        raise ConfigError("genomic_copy_flank must be an integer")
    if flank < 0:
        raise ConfigError("genomic_copy_flank must be >= 0")
    out["genomic_copy_flank"] = flank
    if out["extended_reference"]:
        if out["bowtie_index_dir"] or out["bowtie2_index_dir"] or out["star_index_dir"]:
            raise ConfigError("extended_reference cannot be combined with a user-supplied bowtie_index_dir / "
                              "bowtie2_index_dir / star_index_dir (the indexes must contain the extra contigs)")
        if not out["extra_contigs"] and not out["extra_contigs_fasta"]:
            raise ConfigError("extended_reference is on but extra_contigs is 'none' and no extra_contigs_fasta given")
        if out["extra_contigs_fasta"] and not os.path.exists(out["extra_contigs_fasta"]):
            raise ConfigError(f"extra_contigs_fasta {out['extra_contigs_fasta']} does not exist")

    # masking of false-positive conversion sites
    for key in ("snp_vcf", "mask_bed"):
        items = [x.strip() for x in out[key].replace(";", ",").split(",") if x.strip()]
        missing = [x for x in items if "://" not in x and not os.path.exists(x)]
        if missing and out["mask_conversions"]:
            raise ConfigError(f"{key}: file(s) not found: {', '.join(missing)}")
        out[key] = items

    # alignment settings that depend on several sections (aligner, CONVERSION)
    from clips4u.aligners import check as check_alignment

    errors = check_alignment(out)
    if errors:
        raise ConfigError("; ".join(errors))

    # paths with repository defaults
    annotation_dir = os.path.join(repo_dir, "annotation", organism)
    if not out["annot_rank"]:
        out["annot_rank"] = os.path.join(annotation_dir, "annot_categories.txt")
    out["resources_dir"] = os.path.abspath(out["resources_dir"] or os.path.join(repo_dir, "resources"))
    return out


def normalize_genome_version(organism: str, version: Any) -> str:
    """Return a GENCODE release string: '45' for human, 'M35' for mouse."""
    if version in EMPTY:
        return DEFAULT_GENOME_VERSION[organism]
    text = str(version).strip().upper()
    if organism == "mm":
        number = text[1:] if text.startswith("M") else text
        if not number.isdigit():
            raise ConfigError(f"Invalid mouse GENCODE release {version!r} (expected e.g. 'M35')")
        if int(number) < 2:
            raise ConfigError("Mouse GENCODE release must be >= M2")
        return f"M{int(number)}"
    if not text.isdigit():
        raise ConfigError(f"Invalid human GENCODE release {version!r} (expected e.g. '45')")
    if int(text) < 20:
        raise ConfigError("Human GENCODE release must be >= 20 (GRCh38)")
    return str(int(text))


# --------------------------------------------------------------------------- samples

def sample_name_from_path(path: str) -> str:
    """Derive a sample name by stripping the FASTQ extension only.

    ``sampleA.rep1.fq.gz`` -> ``sampleA.rep1`` (the old code cut at the first
    dot which made ``sampleA.rep1`` and ``sampleA.rep2`` collide).
    """
    base = os.path.basename(path)
    for ext in FASTQ_EXTENSIONS:
        if base.endswith(ext):
            return base[: -len(ext)]
    raise ConfigError(f"{path} does not have a FASTQ extension ({', '.join(FASTQ_EXTENSIONS)})")


def _split_inputs(input_files: Any) -> list[str]:
    if input_files in EMPTY:
        return []
    if isinstance(input_files, (list, tuple)):
        return [str(x).strip() for x in input_files if str(x).strip()]
    return [x.strip() for x in str(input_files).split(",") if x.strip()]


def read_samplesheet(path: str) -> "OrderedDict[str, str]":
    """Read a TSV/CSV sample sheet with columns ``sample`` and ``fastq``."""
    import csv

    samples: "OrderedDict[str, str]" = OrderedDict()
    base = os.path.dirname(os.path.abspath(path))
    with open(path, newline="", encoding="utf-8") as handle:
        dialect = "excel-tab" if path.endswith((".tsv", ".txt")) else "excel"
        reader = csv.DictReader((line for line in handle if not line.startswith("#")), dialect=dialect)
        if not reader.fieldnames or not {"sample", "fastq"} <= set(reader.fieldnames):
            raise ConfigError(f"Sample sheet {path} must have 'sample' and 'fastq' columns")
        for row in reader:
            name, fastq = row["sample"].strip(), row["fastq"].strip()
            if not os.path.isabs(fastq):
                fastq = os.path.join(base, fastq)
            if name in samples:
                raise ConfigError(f"Duplicate sample name {name!r} in {path}")
            samples[name] = fastq
    return samples


def discover_samples(cfg: Mapping[str, Any], workdir: str, test_fastq: str | None = None) -> "OrderedDict[str, str]":
    """Resolve the sample -> FASTQ mapping.

    Priority: ``samplesheet`` > ``input_files`` > FASTQ files in ``workdir`` >
    bundled test data (with a warning).
    """
    if cfg.get("samplesheet"):
        samples = read_samplesheet(cfg["samplesheet"])
    else:
        paths = _split_inputs(cfg.get("input_files"))
        if not paths:
            paths = sorted(
                os.path.join(workdir, f) for f in os.listdir(workdir)
                if f.endswith(FASTQ_EXTENSIONS) and os.path.isfile(os.path.join(workdir, f))
            )
        if not paths and test_fastq:
            if not os.path.exists(test_fastq) or os.path.getsize(test_fastq) < 1000:
                raise ConfigError(
                    f"No input files given or found in {workdir}, and the test dataset {test_fastq} "
                    "is not available. Download it with: python test_data/download_test_data.py"
                )
            warnings.warn(f"No input files given or found in {workdir}; running on test data {test_fastq}")
            paths = [test_fastq]
        samples = OrderedDict()
        for path in paths:
            path = path if os.path.isabs(path) else os.path.join(workdir, path)
            name = sample_name_from_path(path)
            if name in samples:
                raise ConfigError(f"Two input files map to the same sample name {name!r}: {samples[name]} and {path}")
            samples[name] = os.path.abspath(path)

    if not samples:
        raise ConfigError("No input FASTQ files found")
    for name, path in samples.items():
        if not name or any(c in name for c in "/ \t{}"):
            raise ConfigError(f"Invalid sample name {name!r}")
        if not os.path.exists(path):
            raise ConfigError(f"Input file for sample {name!r} does not exist: {path}")
    return samples


# --------------------------------------------------------------------------- small helpers

def umi_trim_command(umi: int) -> str:
    """fastx_trimmer pipe fragment that removes a 5' (umi>0) or 3' (umi<0) UMI."""
    umi = int(umi)
    if umi == 0:
        return ""
    if umi > 0:
        return f"| fastx_trimmer -f {umi + 1}"
    return f"| fastx_trimmer -t {abs(umi)}"


def nextseq_flag(nextseq: bool) -> str:
    return "--nextseq-trim=15" if nextseq else ""


def adapter_flags(three_prime: str, five_prime: str) -> str:
    flags = []
    if three_prime:
        flags.append(f"-a {three_prime}")
    if five_prime:
        flags.append(f"-g {five_prime}")
    return " ".join(flags)
