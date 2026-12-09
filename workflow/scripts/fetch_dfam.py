#!/usr/bin/env python
"""Fetch Dfam curated repeat-family consensus sequences for a taxon as FASTA.

    fetch_dfam.py --taxon 9606 --output dfam.fa            # Dfam API, incl. ancestral clades
    fetch_dfam.py --source my_repeats.fa --output dfam.fa  # user-supplied consensus library

The Dfam release used is written to ``<output>.version``.
"""

from __future__ import annotations

import argparse
import json
import os
import shutil
import sys
import time

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "lib"))

from download_reference import _open, download_and_verify  # noqa: E402
from clips4u.replib import DFAM_API, dfam_page_url, dfam_records, write_fasta  # noqa: E402

PAGE = 1000


def _get_json(url: str, retries: int = 4, wait: float = 15.0) -> dict:
    for attempt in range(1, retries + 1):
        try:
            with _open(url) as response:
                return json.loads(response.read().decode())
        except Exception as exc:  # noqa: BLE001 - retried
            print(f"attempt {attempt} for {url} failed: {exc}", file=sys.stderr)
            if attempt == retries:
                raise
            time.sleep(wait * attempt)
    raise RuntimeError("unreachable")


def fetch_pages(taxon: int):
    first = _get_json(dfam_page_url(taxon, 0, PAGE))
    total = int(first.get("total_count", 0))
    yield first
    for start in range(PAGE, total, PAGE):
        yield _get_json(dfam_page_url(taxon, start, PAGE))


def main(argv=None) -> int:
    parser = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    group = parser.add_mutually_exclusive_group(required=True)
    group.add_argument("--taxon", type=int, help="NCBI taxon id (9606 human, 10090 mouse)")
    group.add_argument("--source", help="FASTA (path or URL) to use instead of the Dfam API")
    parser.add_argument("--output", required=True)
    args = parser.parse_args(argv)

    if args.source:
        if args.source.endswith(".gz"):
            download_and_verify(args.source, None, args.output + ".gz", retries=2)
            import gzip
            with gzip.open(args.output + ".gz", "rb") as src, open(args.output, "wb") as dst:
                shutil.copyfileobj(src, dst)
            os.remove(args.output + ".gz")
        else:
            download_and_verify(args.source, None, args.output, retries=2)
        with open(args.output + ".version", "w") as handle:
            handle.write(f"user-supplied: {args.source}\n")
        return 0

    try:
        version = _get_json(DFAM_API.replace("/families", "/version"))
    except Exception:  # noqa: BLE001 - informative only
        version = {}
    summary = write_fasta(dfam_records(fetch_pages(args.taxon)), args.output)
    with open(args.output + ".version", "w") as handle:
        handle.write(f"Dfam {version.get('dfam_version', '?')} ({version.get('release_date', '?')}), "
                     f"taxon {args.taxon} incl. ancestors: {summary['sequences']} families, {summary['bases']} bp\n")
    print(f"Dfam taxon {args.taxon}: {summary['sequences']} families, {summary['bases']} bp", file=sys.stderr)
    if summary["sequences"] == 0:
        print("ERROR: no Dfam families retrieved", file=sys.stderr)
        return 1
    return 0


if __name__ == "__main__":
    sys.exit(main())
