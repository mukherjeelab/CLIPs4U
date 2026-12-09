import gzip
import hashlib

import pytest

from download_reference import download_and_verify, parse_md5sums


def test_parse_md5sums():
    text = "abc123  GRCh38.primary_assembly.genome.fa.gz\ndef456 *gencode.v45.annotation.gtf.gz\n"
    assert parse_md5sums(text, "GRCh38.primary_assembly.genome.fa.gz") == "abc123"
    assert parse_md5sums(text, "gencode.v45.annotation.gtf.gz") == "def456"
    with pytest.raises(KeyError):
        parse_md5sums(text, "missing.gz")


def _remote(tmp_path, content=b">chr1\nACGT\n", bad_md5=False):
    remote = tmp_path / "remote"
    remote.mkdir()
    gz = remote / "genome.fa.gz"
    with gzip.open(gz, "wb") as handle:
        handle.write(content)
    md5 = "0" * 32 if bad_md5 else hashlib.md5(gz.read_bytes()).hexdigest()
    (remote / "MD5SUMS").write_text(f"{md5}  genome.fa.gz\n")
    return gz.as_uri(), (remote / "MD5SUMS").as_uri()


def test_download_verify_and_decompress(tmp_path):
    url, md5_url = _remote(tmp_path)
    out = tmp_path / "out" / "genome.fa"
    download_and_verify(url, md5_url, str(out), retries=1)
    assert out.read_bytes() == b">chr1\nACGT\n"
    # no temporary files left behind
    assert sorted(p.name for p in out.parent.iterdir()) == ["genome.fa"]


def test_download_md5_mismatch(tmp_path):
    url, md5_url = _remote(tmp_path, bad_md5=True)
    out = tmp_path / "out" / "genome.fa"
    with pytest.raises(RuntimeError):
        download_and_verify(url, md5_url, str(out), retries=2, wait=0)
    assert not out.exists()
    assert list(out.parent.iterdir()) == []
