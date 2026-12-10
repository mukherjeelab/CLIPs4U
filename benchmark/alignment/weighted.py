#!/usr/bin/env python
"""Weighted summary of evaluate.py output for a realistic class mix.

    weighted.py summary.tsv [--conv 0.45,0.30,0.15,0.07,0.03] [--mm 0.85,0.15]

correct / wrong / equivalent as % of all reads, precision = correct / (correct + wrong).
"""
import argparse
import csv
import collections

ap = argparse.ArgumentParser()
ap.add_argument("summary", nargs="+")
ap.add_argument("--conv", default="0.45,0.30,0.15,0.07,0.03")
ap.add_argument("--mm", default="0.85,0.15")
a = ap.parse_args()
wc = [float(x) for x in a.conv.split(",")]
wm = [float(x) for x in a.mm.split(",")]
rows = [r for s in a.summary for r in csv.DictReader(open(s), delimiter="\t")]
acc = collections.defaultdict(lambda: collections.Counter())
order = []
for r in rows:
    cls = r["class"]
    if len(cls) == 4 and cls[0] == "m" and cls[2] == "c":
        m, c = int(cls[1]), int(cls[3])
        w = wm[m] * wc[c]
        n = int(r["reads"])
        if r["approach"] not in order:
            order.append(r["approach"])
        for k in ("correct", "wrong", "equivalent"):
            acc[r["approach"]][k] += w * int(r[k]) / n
print(f"{'approach':<34}{'correct%':>9}{'wrong%':>8}{'equiv%':>8}{'precision%':>11}")
for ap_ in order:
    c, w, e = (100 * acc[ap_][k] for k in ("correct", "wrong", "equivalent"))
    print(f"{ap_:<34}{c:>9.1f}{w:>8.1f}{e:>8.1f}{100 * c / (c + w):>11.1f}")
