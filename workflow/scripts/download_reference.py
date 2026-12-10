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
import pathlib
import shutil
import sys
import tempfile
import time
import urllib.request

CHUNK = 1 << 20


def parse_md5sums(text: str, filename: str) -> str:
    """Return the checksum of ``filename`` from an ``MD5SUMS`` style listing.

    A listing with a single entry is used whatever file name it gives (e.g. dbSNP's
    ``00-common_all.vcf.gz.md5`` names the file ``common_all_20180418.vcf.gz``)."""
    entries = [line.split() for line in text.splitlines() if len(line.split()) >= 2]
    for parts in entries:
        if parts[-1].lstrip("*") == filename:
            return parts[0].lower()
    if len(entries) == 1 and len(entries[0][0]) == 32:
        return entries[0][0].lower()
    raise KeyError(f"{filename} not listed in checksum file")


def md5_of(path: str) -> str:
    digest = hashlib.md5()
    with open(path, "rb") as handle:
        for chunk in iter(lambda: handle.read(CHUNK), b""):
            digest.update(chunk)
    return digest.hexdigest()


def _as_url(url_or_path: str) -> str:
    """Local paths (no URL scheme) are accepted as well."""
    if "://" in url_or_path:
        return url_or_path
    return pathlib.Path(url_or_path).resolve().as_uri()


# Some servers (e.g. GtRNAdb) answer 403 to the default "Python-urllib" agent.
USER_AGENT = "CLIPs4U-workflow (reference download)"


def _open(url: str, timeout: float = 300):
    request = urllib.request.Request(_as_url(url), headers={"User-Agent": USER_AGENT})
    return urllib.request.urlopen(request, timeout=timeout)


def fetch(url: str, dest: str) -> None:
    with _open(url) as response, open(dest, "wb") as out:
        shutil.copyfileobj(response, out, CHUNK)


def fetch_text(url: str) -> str:
    with _open(url) as response:
        return response.read().decode()


def check_content(path: str, filename: str) -> None:
    """Reject obviously wrong downloads (e.g. an HTML error/redirect page)."""
    with open(path, "rb") as handle:
        head = handle.read(512)
    if filename.endswith((".gz", ".tgz")):
        if head[:2] != b"\x1f\x8b":
            raise ValueError(f"{filename} is not gzip compressed (got {head[:40]!r})")
    elif head.lstrip().lower().startswith((b"<!doctype html", b"<html")):
        raise ValueError(f"{filename}: received an HTML page instead of the expected file")


def gunzip(src: str, dest: str) -> None:
    with gzip.open(src, "rb") as f_in, open(dest, "wb") as f_out:
        shutil.copyfileobj(f_in, f_out, CHUNK)


def download_and_verify(url: str, md5_url: str | None, output: str, retries: int = 4, wait: float = 15.0) -> None:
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
            check_content(tmp.name, filename)
            if expected is not None:
                got = md5_of(tmp.name)
                if got != expected:
                    raise ValueError(f"MD5 mismatch for {filename}: expected {expected}, got {got}")
                print(f"MD5 OK ({expected})", file=sys.stderr)
            partial = output + ".partial"
            if filename.endswith(".gz") and not output.endswith((".gz", ".tgz")):
                gunzip(tmp.name, partial)
            else:
                shutil.copyfile(tmp.name, partial)
            os.replace(partial, output)
            return
        except Exception as exc:  # noqa: BLE001 - retried and re-raised below
            last_error = exc
            print(f"attempt {attempt} failed: {exc}", file=sys.stderr)
            if attempt < retries:
                time.sleep(wait * attempt)  # back off: outages of FTP mirrors often last minutes
        finally:
            if os.path.exists(tmp.name):
                os.remove(tmp.name)
    raise RuntimeError(f"Could not download and validate {url}") from last_error


def main(argv=None) -> int:
    parser = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    parser.add_argument("--url", required=True)
    parser.add_argument("--md5-url", default=None, help="URL of an MD5SUMS listing (optional)")
    parser.add_argument("--output", required=True, help="Output path (decompressed if the URL ends in .gz)")
    parser.add_argument("--retries", type=int, default=4)
    args = parser.parse_args(argv)
    download_and_verify(args.url, args.md5_url, args.output, args.retries)
    return 0


if __name__ == "__main__":
    sys.exit(main())
