"""PARalyzer configuration (.ini) generation."""

from __future__ import annotations

from typing import Any, Mapping

NUMERIC_KEYS = (
    "BANDWIDTH",
    "MINIMUM_READ_COUNT_PER_GROUP",
    "MINIMUM_READ_COUNT_PER_CLUSTER",
    "MINIMUM_READ_COUNT_FOR_KDE",
    "MINIMUM_CLUSTER_SIZE",
    "MINIMUM_CONVERSION_LOCATIONS_FOR_CLUSTER",
    "MINIMUM_CONVERSION_COUNT_FOR_CLUSTER",
    "MINIMUM_READ_COUNT_FOR_CLUSTER_INCLUSION",
    "MINIMUM_READ_LENGTH",
    "MAXIMUM_NUMBER_OF_NON_CONVERSION_MISMATCHES",
)
#: every config key the ini depends on (rule params: other config changes must not rerun PARalyzer)
INI_KEYS = NUMERIC_KEYS + ("CONVERSION", "signal_extension", "ADDITIONAL_NUCLEOTIDES_BEYOND_SIGNAL",
                           "use_pcr_duplicates")


def ini_config(cfg: Mapping[str, Any]) -> dict:
    """The part of the workflow config used by :func:`render_ini`."""
    return {k: cfg.get(k) for k in INI_KEYS}


def signal_extension_line(cfg: Mapping[str, Any]) -> str:
    """Return the signal-extension line of the ini file.

    The previous shell implementation wrote ``=2`` instead of
    ``ADDITIONAL_NUCLEOTIDES_BEYOND_SIGNAL=2`` for that mode, which PARalyzer
    does not understand.
    """
    mode = cfg["signal_extension"]
    if mode == "ADDITIONAL_NUCLEOTIDES_BEYOND_SIGNAL":
        extra = cfg.get("ADDITIONAL_NUCLEOTIDES_BEYOND_SIGNAL")
        if extra in (None, ""):
            raise ValueError("ADDITIONAL_NUCLEOTIDES_BEYOND_SIGNAL must be set for this signal_extension mode")
        return f"ADDITIONAL_NUCLEOTIDES_BEYOND_SIGNAL={int(extra)}"
    return mode


def render_ini(cfg: Mapping[str, Any], *, sam: str, genome_2bit: str, out_prefix: str) -> str:
    """Render a PARalyzer ini file.

    ``out_prefix`` is the absolute path prefix of the outputs, e.g.
    ``/work/PARalyzer/sample``.
    """
    lines = []
    for key in NUMERIC_KEYS:
        value = cfg.get(key)
        if value in (None, ""):
            raise ValueError(f"PARalyzer parameter {key} is not set")
        lines.append(f"{key}={value}")
    lines.insert(1, f"CONVERSION={cfg['CONVERSION']}")
    lines.append("")
    lines.append(signal_extension_line(cfg))
    lines.append("")
    lines.append(f"GENOME_2BIT_FILE={genome_2bit}")
    sam_line = f"SAM_FILE={sam}"
    if cfg.get("use_pcr_duplicates"):
        sam_line += "=COLLAPSED"
    lines.append(sam_line)
    lines.append("")
    lines.append(f"OUTPUT_DISTRIBUTIONS_FILE={out_prefix}.distribution")
    lines.append(f"OUTPUT_GROUPS_FILE={out_prefix}.groups")
    lines.append(f"OUTPUT_CLUSTERS_FILE={out_prefix}.clusters")
    lines.append(f"OUTPUT_READS_FILE={out_prefix}_PARalyzer_Utilized.sam")
    return "\n".join(lines) + "\n"
