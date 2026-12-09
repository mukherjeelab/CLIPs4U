#!/usr/bin/env python
"""Download a (gzipped) reference file, verify its MD5 checksum and decompress it.

Used by the ``download_genome`` / ``download_gtf`` rules. Works with any URL
scheme supported by ``urllib`` (https, ftp, file), streams data to disk and
computes the checksum incrementally (the previous implementation read the
whole 3 GB genome into memory to hash it, and depended on the ``wget``
Python package).
"""

from __future__ import annotations

import argparse
import gzip
import hashlib
import os
import shutil
import sys
import tempfile
import time
import urllib.request

CHUNK = 1 << 20


def parse_md5sums(text: str, filename: str) -> str:
    """Return the checksum of ``filename`` from an ``MD5SUMS`` style listing."""
    for line in text.splitlines():
        parts = line.split()
        if len(parts) >= 2 and parts[-1].lstrip("*") == filename:
            return parts[0].lower()
    raise KeyError(f"{filename} not listed in checksum file")


def md5_of(path: str) -> str:
    digest = hashlib.md5()
    with open(path, "rb") as handle:
        for chunk in iter(lambda: handle.read(CHUNK), b""):
            digest.update(chunk)
    return digest.hexdigest()


def fetch(url: str, dest: str) -> None:
    with urllib.request.urlopen(url) as response, open(dest, "wb") as out:
        shutil.copyfileobj(response, out, CHUNK)


def fetch_text(url: str) -> str:
    with urllib.request.urlopen(url) as response:
        return response.read().decode()


def gunzip(src: str, dest: str) -> None:
    with gzip.open(src, "rb") as f_in, open(dest, "wb") as f_out:
        shutil.copyfileobj(f_in, f_out, CHUNK)


def download_and_verify(url: str, md5_url: str | None, output: str, retries: int = 3, wait: float = 5.0) -> None:
    out_dir = os.path.dirname(os.path.abspath(output)) or "."
    os.makedirs(out_dir, exist_ok=True)
    filename = url.rstrip("/").split("/")[-1]
    expected = parse_md5sums(fetch_text(md5_url), filename) if md5_url else None

    last_error: Exception | None = None
    for attempt in range(1, retries + 1):
        tmp = tempfile.NamedTemporaryFile(dir=out_dir, prefix=".dl_", suffix="_" + filename, delete=False)
        tmp.close()
        try:
            print(f"[{attempt}/{retries}] downloading {url}", file=sys.stderr)
            fetch(url, tmp.name)
            if expected is not None:
                got = md5_of(tmp.name)
                if got != expected:
                    raise ValueError(f"MD5 mismatch for {filename}: expected {expected}, got {got}")
                print(f"MD5 OK ({expected})", file=sys.stderr)
            partial = output + ".partial"
            if filename.endswith(".gz") and not output.endswith(".gz"):
                gunzip(tmp.name, partial)
            else:
                shutil.copyfile(tmp.name, partial)
            os.replace(partial, output)
            return
        except Exception as exc:  # noqa: BLE001 - retried and re-raised below
            last_error = exc
            print(f"attempt {attempt} failed: {exc}", file=sys.stderr)
            if attempt < retries:
                time.sleep(wait)
        finally:
            if os.path.exists(tmp.name):
                os.remove(tmp.name)
    raise RuntimeError(f"Could not download and validate {url}") from last_error


def main(argv=None) -> int:
    parser = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    parser.add_argument("--url", required=True)
    parser.add_argument("--md5-url", default=None, help="URL of an MD5SUMS listing (optional)")
    parser.add_argument("--output", required=True, help="Output path (decompressed if the URL ends in .gz)")
    parser.add_argument("--retries", type=int, default=3)
    args = parser.parse_args(argv)
    download_and_verify(args.url, args.md5_url, args.output, args.retries)
    return 0


if __name__ == "__main__":
    sys.exit(main())
