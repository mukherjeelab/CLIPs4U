"""Checks of the annotation inputs."""

from __future__ import annotations

import gzip
import re
from collections import Counter

GENE_TYPE_RE = re.compile(r'gene_type "([^"]+)"')


def gtf_gene_types(gtf_path: str) -> Counter:
    """Count ``gene_type`` values of ``gene`` records (falls back to all records if there are none)."""
    opener = gzip.open if gtf_path.endswith(".gz") else open
    genes: Counter = Counter()
    other: Counter = Counter()
    with opener(gtf_path, "rt") as handle:
        for line in handle:
            if line.startswith("#"):
                continue
            fields = line.rstrip("\n").split("\t")
            if len(fields) < 9:
                continue
            match = GENE_TYPE_RE.search(fields[8])
            if not match:
                continue
            (genes if fields[2] == "gene" else other)[match.group(1)] += 1
    return genes if genes else other


def read_ranks(path: str) -> list[str]:
    with open(path) as handle:
        return [line.strip() for line in handle if line.strip() and not line.startswith("#")]


def unranked_gene_types(gtf_path: str, rank_path: str) -> dict[str, int]:
    """Gene types present in the GTF but absent from the rank file.

    Overlaps with such features are discarded by the annotation step, so the
    affected clusters end up annotated with a lower-ranked feature or as
    ``unannotated_region``.
    """
    ranked = set(read_ranks(rank_path))
    return {t: n for t, n in gtf_gene_types(gtf_path).most_common() if t not in ranked}


# --------------------------------------------------------------------------- chromosome names

def read_fai_names(fai_path: str) -> list[str]:
    with open(fai_path) as handle:
        return [line.split("\t", 1)[0] for line in handle if line.strip()]


def chrom_name_map(alias_path: str | None, target_names) -> dict[str, str]:
    """Map source (UCSC) sequence names to the names used by the target genome.

    ``alias_path`` is a UCSC ``chromAlias.txt`` file (first column = UCSC name,
    further columns = aliases such as GenBank ``KI270713.1`` or Ensembl ``1``).
    Every name of a row that also occurs in ``target_names`` is used as target,
    so GENCODE (``chr1``, ``KI270713.1``) and Ensembl (``1``) genomes both work.
    Source names without a counterpart are absent from the result.
    """
    targets = set(target_names)
    mapping = {name: name for name in targets}
    if alias_path:
        opener = gzip.open if alias_path.endswith(".gz") else open
        with opener(alias_path, "rt") as handle:
            for line in handle:
                if line.startswith("#") or not line.strip():
                    continue
                names = [n for n in line.rstrip("\n").split("\t") if n]
                hit = next((n for n in names if n in targets), None)
                if hit is None:
                    continue
                for n in names:
                    mapping.setdefault(n, hit)
    return mapping


# --------------------------------------------------------------------------- standard table

TABLE_COLUMNS = ["seqnames", "start", "end", "strand", "gene_id", "gene_name", "gene_type",
                 "transcript_type", "source", "exon_starts", "exon_ends"]
"""Columns of the intermediate annotation table (1-based inclusive coordinates;
exon_* are comma separated 1-based blocks, empty when the feature has one block)."""


def write_table(rows, path: str) -> int:
    n = 0
    with gzip.open(path, "wt") as out:
        out.write("\t".join(TABLE_COLUMNS) + "\n")
        for row in rows:
            out.write("\t".join(str(row.get(c, "")) for c in TABLE_COLUMNS) + "\n")
            n += 1
    return n


# --------------------------------------------------------------------------- GtRNAdb

def _tsv_rows(path: str):
    with open(path) as handle:
        for line in handle:
            if line.strip():
                yield line.rstrip("\n").split("\t")


def parse_gtrnadb(bed: str, name_map: str, confidence_out: str, detailed_out: str | None = None):
    """Yield tRNA annotation rows from GtRNAdb files.

    * ``gene_type`` is ``tRNA`` for the high-confidence set and ``Pseudo_tRNA``
      for everything else (pseudogenes, secondary filtered, low score);
    * ``transcript_type`` is the isotype (``Gly``, ``SeC``, ``Und`` ...);
    * introns (BED blocks) are kept as exon_starts/exon_ends.
    """
    gtrnadb_to_scan = {}
    for fields in _tsv_rows(name_map):
        if fields[0] == "tRNAscan-SE_id" or len(fields) < 2:
            continue
        gtrnadb_to_scan[fields[1]] = fields[0]

    def scan_ids(path):
        ids, notes = set(), {}
        for fields in _tsv_rows(path):
            if len(fields) < 3 or not fields[1].strip().isdigit():
                continue  # header lines
            scan_id = f"{fields[0].strip()}.trna{fields[1].strip()}"
            ids.add(scan_id)
            notes[scan_id] = fields[-1].strip()
        return ids, notes

    high_conf, _ = scan_ids(confidence_out)
    notes = scan_ids(detailed_out)[1] if detailed_out else {}

    for fields in _tsv_rows(bed):
        chrom, start0, end, name, _score, strand = fields[:6]
        start0, end = int(start0), int(end)
        scan_id = gtrnadb_to_scan.get(name, "")
        isotype = name.split("-")[1] if name.startswith("tRNA-") and name.count("-") >= 2 else "Und"
        exon_starts = exon_ends = ""
        if len(fields) >= 12 and int(fields[9]) > 1:
            sizes = [int(x) for x in fields[10].strip(",").split(",")]
            offsets = [int(x) for x in fields[11].strip(",").split(",")]
            exon_starts = ",".join(str(start0 + o + 1) for o in offsets)
            exon_ends = ",".join(str(start0 + o + s) for o, s in zip(offsets, sizes))
        high = scan_id in high_conf
        yield {
            "seqnames": chrom, "start": start0 + 1, "end": end, "strand": strand,
            "gene_id": scan_id or name, "gene_name": name,
            "gene_type": "tRNA" if high else "Pseudo_tRNA",
            "transcript_type": isotype,
            "source": "GtRNAdb" + ("" if high else f" ({notes.get(scan_id, 'not in high confidence set')})"),
            "exon_starts": exon_starts, "exon_ends": exon_ends,
        }


# --------------------------------------------------------------------------- RepeatMasker (UCSC rmsk)

def parse_rmsk(path: str, exclude_classes=()):
    """Yield repeat annotation rows from a UCSC ``rmsk.txt(.gz)`` table.

    ``gene_type`` is ``repeat``, ``transcript_type`` the repeat class (LINE,
    SINE, Simple_repeat, ...), ``gene_name`` the repeat name; the repeat family
    is appended to ``source``.
    """
    opener = gzip.open if path.endswith(".gz") else open
    excluded = set(exclude_classes)
    with opener(path, "rt") as handle:
        for line in handle:
            f = line.rstrip("\n").split("\t")
            if len(f) < 17 or f[0].startswith("#"):
                continue
            rep_class = f[11]
            if rep_class in excluded:
                continue
            yield {
                "seqnames": f[5], "start": int(f[6]) + 1, "end": int(f[7]), "strand": f[9],
                "gene_id": f"rmsk_{f[16]}", "gene_name": f[10], "gene_type": "repeat",
                "transcript_type": rep_class, "source": f"RepeatMasker:{f[12]}",
                "exon_starts": "", "exon_ends": "",
            }


def rename_rows(rows, mapping: dict, stats: dict):
    """Translate seqnames with ``mapping``; rows on unknown sequences are dropped and counted."""
    for row in rows:
        target = mapping.get(row["seqnames"])
        if target is None:
            stats["dropped"] = stats.get("dropped", 0) + 1
            stats.setdefault("dropped_seqs", set()).add(row["seqnames"])
            continue
        stats["kept"] = stats.get("kept", 0) + 1
        row["seqnames"] = target
        yield row
