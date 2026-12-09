#!/usr/bin/env python
"""Build the tRNA (GtRNAdb) or repeat (UCSC RepeatMasker) annotation table.

The output is a gzipped TSV in the CLIPs4U standard layout (see
``clips4u.annotation.TABLE_COLUMNS``) whose sequence names match the genome
(.fai), translated with a UCSC chromAlias table. Without a source an empty
table is written, so the annotation step still works.

    build_annotation_table.py trna --archive hg38-tRNAs.tar.gz --fai genome.fa.fai \
        --chrom-alias hg38.chromAlias.txt --extract-dir trna/ --output trna.tsv.gz
    build_annotation_table.py rmsk --rmsk rmsk.txt.gz --fai genome.fa.fai \
        --chrom-alias hg38.chromAlias.txt --output repeats.tsv.gz
"""

from __future__ import annotations

import argparse
import glob
import os
import sys
import tarfile

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "lib"))

from clips4u.annotation import (  # noqa: E402
    chrom_name_map,
    parse_gtrnadb,
    parse_rmsk,
    read_fai_names,
    rename_rows,
    write_table,
)


def _safe_extract(archive: str, dest: str) -> None:
    os.makedirs(dest, exist_ok=True)
    with tarfile.open(archive) as tar:
        for member in tar.getmembers():
            target = os.path.realpath(os.path.join(dest, member.name))
            if not target.startswith(os.path.realpath(dest) + os.sep) or not (member.isfile() or member.isdir()):
                raise ValueError(f"Refusing to extract suspicious archive member {member.name!r}")
        if hasattr(tarfile, "data_filter"):
            tar.extractall(dest, filter="data")
        else:  # Python < 3.12: members were validated above
            tar.extractall(dest)


def _one(pattern: str, directory: str) -> str:
    hits = sorted(glob.glob(os.path.join(directory, "**", pattern), recursive=True))
    if len(hits) != 1:
        raise FileNotFoundError(f"expected exactly one {pattern} in {directory}, found {hits}")
    return hits[0]


def trna_rows(archive: str, extract_dir: str):
    _safe_extract(archive, extract_dir)
    detailed = glob.glob(os.path.join(extract_dir, "**", "*-tRNAs-detailed.out"), recursive=True)
    return parse_gtrnadb(
        bed=_one("*-tRNAs.bed", extract_dir),
        name_map=_one("*-tRNAs_name_map.txt", extract_dir),
        confidence_out=_one("*-tRNAs-confidence-set.out", extract_dir),
        detailed_out=detailed[0] if detailed else None,
    )


def main(argv=None) -> int:
    parser = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    parser.add_argument("kind", choices=["trna", "rmsk"])
    parser.add_argument("--archive", help="GtRNAdb <db>-tRNAs.tar.gz (trna)")
    parser.add_argument("--extract-dir", help="where to unpack the GtRNAdb archive (trna)")
    parser.add_argument("--rmsk", help="UCSC rmsk.txt(.gz) (rmsk)")
    parser.add_argument("--exclude-classes", default="", help="comma separated repeat classes to skip (rmsk)")
    parser.add_argument("--fai", required=True)
    parser.add_argument("--chrom-alias", default=None)
    parser.add_argument("--output", required=True)
    args = parser.parse_args(argv)

    source = args.archive if args.kind == "trna" else args.rmsk
    if not source:
        n = write_table([], args.output)
        print(f"No {args.kind} source configured: wrote an empty annotation table", file=sys.stderr)
        return 0

    if args.kind == "trna":
        rows = trna_rows(args.archive, args.extract_dir or os.path.dirname(args.output))
    else:
        excluded = [c for c in args.exclude_classes.split(",") if c]
        rows = parse_rmsk(args.rmsk, excluded)

    mapping = chrom_name_map(args.chrom_alias, read_fai_names(args.fai))
    stats: dict = {}
    n = write_table(rename_rows(rows, mapping, stats), args.output)
    dropped = stats.get("dropped", 0)
    print(f"{args.kind}: {n} features written, {dropped} dropped on {len(stats.get('dropped_seqs', ()))} "
          f"sequences absent from the genome", file=sys.stderr)
    if dropped:
        print("  e.g. " + ", ".join(sorted(stats["dropped_seqs"])[:10]), file=sys.stderr)
    if n == 0:
        print(f"ERROR: no {args.kind} feature matched the genome's sequence names; "
              "check chrom_alias_source", file=sys.stderr)
        return 1
    return 0


if __name__ == "__main__":
    sys.exit(main())
