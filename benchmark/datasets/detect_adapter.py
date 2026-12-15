#!/usr/bin/env python
"""Detect the 3' adapter, a barcode / UMI before it and 5' random bases from reads (Phase 6 benchmark).

    python detect_adapter.py <reads.fq.gz> [--n 200000] [--json out.json]

For each known adapter the share of reads containing its first 10 nt is reported. For the best adapter the
bases right before the adapter are profiled per position (fixed barcode -> one dominant base; UMI -> about
25 % each), as are the first read positions (5' UMI). The insert length distribution (adapter start) and,
when no known adapter is found, the most frequent 10-mers of the read 3' ends are reported as well.
The result is advice; the dataset settings (dataset_settings.tsv) are set by hand from it.
"""
import argparse
import collections
import gzip
import json
import sys

KNOWN = {
    "illumina_smallrna_v1.5 (Solexa)": "TCGTATGCCGTCTTCTGCTTG",
    "truseq_smallrna_RA3": "TGGAATTCTCGGGTGCCAAGG",
    "truseq_universal / NEB": "AGATCGGAAGAGCACACGTCT",
    "nextflex / qiaseq": "AACTGTAGGCACCATCAAT",
    "polyA": "AAAAAAAAAAAAAAAAAAAA",
}
PROBE = 10


def reads(path, n):
    op = gzip.open if path.endswith(".gz") else open
    with op(path, "rt") as fh:
        for i, line in enumerate(fh):
            if i % 4 == 1:
                yield line.strip()
                if (i // 4) + 1 >= n:
                    return


def profile(seqs, width):
    """Per-position base fractions of equal-length strings (dominant base and its share)."""
    out = []
    for p in range(width):
        c = collections.Counter(s[p] for s in seqs if len(s) > p)
        tot = sum(c.values()) or 1
        b, k = c.most_common(1)[0] if c else ("N", 0)
        out.append({"pos": p, "base": b, "share": round(k / tot, 3)})
    return out


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("fastq")
    ap.add_argument("--n", type=int, default=200000)
    ap.add_argument("--json")
    a = ap.parse_args()
    seqs = list(reads(a.fastq, a.n))
    if not seqs:
        sys.exit(f"{a.fastq}: no reads")
    lens = collections.Counter(len(s) for s in seqs)
    res = {"reads": len(seqs), "read_len_mode": lens.most_common(1)[0][0], "adapters": {}}
    for name, ad in KNOWN.items():
        probe = ad[:PROBE]
        res["adapters"][name] = round(sum(probe in s for s in seqs) / len(seqs), 4)
    best = max(res["adapters"], key=res["adapters"].get)
    res["best"] = best
    probe = KNOWN[best][:PROBE]
    before, starts = [], collections.Counter()
    for s in seqs:
        i = s.find(probe)
        if i >= 0:
            starts[i] += 1
            if i >= 10:
                before.append(s[i - 10:i])
    # position -10..-1 before the adapter probe
    res["before_adapter"] = [dict(d, pos=d["pos"] - 10) for d in profile(before, 10)]
    res["adapter_start"] = dict(sorted(starts.items()))
    res["read_start"] = profile(seqs, 8)
    ends = collections.Counter(s[-PROBE:] for s in seqs if len(s) >= 20)
    res["top_3p_10mers"] = ends.most_common(8)
    txt = [f"{a.fastq}: {len(seqs)} reads, modal length {res['read_len_mode']}"]
    txt += [f"  {k:34s} {v:7.2%}" for k, v in res["adapters"].items()]
    txt.append(f"best: {best} ({KNOWN[best]})")
    txt.append("  bases before adapter (pos base share): " +
               " ".join(f"{d['pos']}:{d['base']}{d['share']:.2f}" for d in res["before_adapter"]))
    txt.append("  read start: " + " ".join(f"{d['pos']}:{d['base']}{d['share']:.2f}" for d in res["read_start"]))
    tot = sum(starts.values())
    if tot:
        txt.append("  insert length (adapter start) quartiles: " + ", ".join(
            str(next(k for k, c in _cum(starts) if c >= q * tot)) for q in (0.25, 0.5, 0.75)))
    txt.append("  top 3' 10-mers: " + ", ".join(f"{k} {v}" for k, v in res["top_3p_10mers"]))
    print("\n".join(txt))
    if a.json:
        with open(a.json, "w") as fh:
            json.dump(res, fh, indent=1)


def _cum(counter):
    c = 0
    for k in sorted(counter):
        c += counter[k]
        yield k, c


if __name__ == "__main__":
    sys.exit(main())
