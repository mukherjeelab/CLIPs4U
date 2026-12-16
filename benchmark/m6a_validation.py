#!/usr/bin/env python
"""Phase 6: m6A co-localisation of call sets (env: clips4u-bench). IGF2BP1 is a reported m6A reader (Huang 2018,
all three IGF2BPs; m6A-dependent IGF2BP1 binding mostly by RIP: Mueller 2019, 2025), so its calls should sit
nearer m6A sites than a region-matched background, and more so than calls of RBPs without m6A biology
(PUM2, QKI, AGO2 in HEK293 = positional controls: m6A and 3'UTR binding share the stop-codon / 3'UTR bias).

    python benchmark/m6a_validation.py [--datasets HAFNER2010_IGF2BP1,...] [--flank 50]

m6A sites: GLORI, HEK293T (Liu et al. 2023 Nat Biotechnol, GEO GSE210563; per-site tables, 1-based GRCh38,
FDR-filtered by the authors) in <m6a-dir>:
  confident = in both WT replicates (GSM6432590/91) and in neither in-vitro-transcribed control (GSM6432639/40);
  ratio = mean Ratio (methylated fraction) of the WT replicates; high = ratio >= 0.5;
  METTL3-dependent = STM2457-treated (GSM6432635/36) mean ratio < half the WT ratio (absent counts as 0).
Calls: exonic calls only (midpoint in CDS / UTR / ncRNA exon of the Ensembl-canonical transcript, as in
evaluate_calls.py), in transcript coordinates. Per call: any site within +-flank nt of the call midpoint; background:
the same window shifted (+-200, 100, 300, 50 nt; up to two) inside the call's region, overlapping no call of the
sample (exactly the evaluate_calls.py transcript-shift background, wider window). Sequence-matched control:
m6A sites per DRACH motif in call vs background windows (separates methylation from DRACH-rich sequence). Also a site-density profile
around call midpoints vs background centres (+-200 nt, 10-nt bins).

Per-call bootstrap (--bootstrap, default 2000; benchmark/bootstrap.py) of m6A per DRACH enrichment: 95% CI per
caller (m6a_per_drach_ci_lo / _hi) and log2 ratio for every caller pair (m6a_boot_pairs.tsv).
Writes <m6a-dir>/m6a_validation.tsv (one row per dataset x caller x site class) and m6a_profile.tsv.
"""
import argparse
import bisect
import collections
import csv
import gzip
import os
import re
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import bootstrap as bs  # noqa: E402  (before numpy: single-threaded BLAS)
import evaluate_calls as ev  # noqa: E402
import numpy as np  # noqa: E402
import pysam  # noqa: E402

BENCH = "/DATA/CLIPs4U_runs/bench"
DEFAULT_DS = ("HAFNER2010_IGF2BP1,HAFNER2010_IGF2BP1_6SG,"
              "HAFNER2010_PUM2,HAFNER2010_QKI,HAFNER2010_AGO2_miR7,HAFNER2010_AGO2_miR124")
FILES = {"wt": ["GSM6432590_293T-mRNA-1_35bp_m2", "GSM6432591_293T-mRNA-2_35bp_m2"],
         "stm": ["GSM6432635_GLORI-293T-STM20-1_35bp_m2", "GSM6432636_GLORI-293T-STM20-2_35bp_m2"],
         "ivt": ["GSM6432639_IVT-1_35bp_m2", "GSM6432640_IVT-2_35bp_m2"]}
DRACH = re.compile(r"(?=[AGT][AG]AC[ACT])")  # m6A consensus; the A is at match + 2
PROFILE = 200
BIN = 10


def read_sites(path):
    """{(chrom, strand, 0-based pos): Ratio}. Column by header: the WT tables have Transcript / NonCR / NormeRatio,
    the STM2457 and IVT tables do not; Ratio (methylated fraction, not normalised) is in both."""
    out = {}
    with gzip.open(path, "rt") as fh:
        hdr = next(fh).rstrip("\n").split("\t")
        c, s, st, r = (hdr.index(x) for x in ("Chr", "Sites", "Strand", "Ratio"))
        for ln in fh:
            f = ln.rstrip("\n").split("\t")
            out[(f[c], f[st], int(f[s]) - 1)] = float(f[r])
    return out


def load_m6a(d):
    rd = {k: [read_sites(os.path.join(d, f"{f}.totalm6A.FDR.csv.gz")) for f in v] for k, v in FILES.items()}
    wt1, wt2 = rd["wt"]
    ivt = set(rd["ivt"][0]) | set(rd["ivt"][1])
    sites = {}
    for k in set(wt1) & set(wt2):
        if k in ivt:
            continue
        r = (wt1[k] + wt2[k]) / 2
        stm = (rd["stm"][0].get(k, 0.0) + rd["stm"][1].get(k, 0.0)) / 2
        sites[k] = {"confident": True, "high": r >= 0.5, "mettl3_dep": stm < r / 2}
    by = collections.defaultdict(list)
    for (c, st, p), cl in sites.items():
        by[(c, st)].append((p, cl))
    for v in by.values():
        v.sort()
    n = collections.Counter(k for cl in sites.values() for k, x in cl.items() if x)
    print(f"m6A sites: WT rep1 {len(wt1)}, rep2 {len(wt2)}, IVT {len(ivt)}; {dict(n)}", file=sys.stderr)
    return {k: ([p for p, _ in v], [cl for _, cl in v]) for k, v in by.items()}


class TxSites:
    """m6A sites of a transcript in transcript coordinates, cached per transcript."""

    def __init__(self, m6a):
        self.m6a, self.cache = m6a, {}

    def get(self, tid, t):
        if tid not in self.cache:
            pos, cls = self.m6a.get((t.chrom, t.strand), ([], []))
            out = []
            for s, e in t.exons:
                for i in range(bisect.bisect_left(pos, s), bisect.bisect_left(pos, e)):
                    out.append((t.tpos(pos[i]), cls[i]))
            out.sort(key=lambda x: x[0])
            self.cache[tid] = ([p for p, _ in out], [c for _, c in out])
        return self.cache[tid]


def window_classes(tpos, tcls, lo, hi):
    """Site classes present in transcript window [lo, hi)."""
    hit = set()
    for i in range(bisect.bisect_left(tpos, lo), bisect.bisect_left(tpos, hi)):
        hit |= {k for k, x in tcls[i].items() if x}
    return hit


def free(t, lo, hi, occ, c, st):
    return not occ.hit(c, st, [t.gpos(x) for x in list(range(lo, hi, 5)) + [hi - 1]])


def drach(seq):
    return len(DRACH.findall(seq))


def evaluate(calls, asg, tx, txs, occ, flank, fa):
    classes = ("confident", "high", "mettl3_dep")
    n = nbg = cov = 0
    hit, bghit = collections.Counter(), collections.Counter()
    prof_c, prof_b = collections.Counter(), collections.Counter()
    nsite = collections.Counter()  # confident sites / DRACH motifs in call and background windows
    per_call = []  # (call m6A, call DRACH, background m6A, background DRACH) for the bootstrap

    for call, (region, tid, _b) in zip(calls, asg):
        if region not in ev.EXONIC or tid not in tx:
            continue
        t = tx[tid]
        c, s, e, _, _, st = call
        tm = t.tpos((s + e) // 2)
        if tm is None:
            continue
        a, b = t.segment(region)
        tpos, tcls = txs.get(tid, t)
        n += 1
        seq = t.seq(fa)
        for k in window_classes(tpos, tcls, tm - flank, tm + flank + 1):
            hit[k] += 1
        cm = bisect.bisect_left(tpos, tm + flank + 1) - bisect.bisect_left(tpos, tm - flank)
        cd = drach(seq[max(0, tm - flank): tm + flank + 1])
        nsite["call_m6a"] += cm
        nsite["call_drach"] += cd
        bm0, bd0 = nsite["bg_m6a"], nsite["bg_drach"]
        for i in range(bisect.bisect_left(tpos, tm - PROFILE), bisect.bisect_left(tpos, tm + PROFILE + 1)):
            prof_c[(tpos[i] - tm + PROFILE) // BIN] += 1
        bgs = 0
        for sh in ev.SHIFTS:
            for d in (-sh, sh):
                m = tm + d
                if bgs >= 2 or m - flank < a or m + flank + 1 > b or not free(t, m - flank, m + flank + 1, occ, c, st):
                    continue
                bgs += 1
                nbg += 1
                for k in window_classes(tpos, tcls, m - flank, m + flank + 1):
                    bghit[k] += 1
                nsite["bg_m6a"] += bisect.bisect_left(tpos, m + flank + 1) - bisect.bisect_left(tpos, m - flank)
                nsite["bg_drach"] += drach(seq[m - flank: m + flank + 1])
                for i in range(bisect.bisect_left(tpos, m - PROFILE), bisect.bisect_left(tpos, m + PROFILE + 1)):
                    prof_b[(tpos[i] - m + PROFILE) // BIN] += 1
        cov += bgs > 0
        per_call.append((cm, cd, nsite["bg_m6a"] - bm0, nsite["bg_drach"] - bd0))
    rows = []
    for k in classes:
        fc = 100 * hit[k] / n if n else float("nan")
        fb = 100 * bghit[k] / nbg if nbg else float("nan")
        rows.append({"sites": k, "exonic_calls": n, "pct_calls": round(fc, 2), "pct_bg": round(fb, 2),
                     "enr": round(fc / fb, 2) if fb else "", "bg_cov": round(100 * cov / n, 1) if n else ""})
    # sequence-matched: methylated sites per DRACH motif (calls vs background) and DRACH density itself
    q = lambda x, y: x / y if y else float("nan")
    mc, mb = q(nsite["call_m6a"], nsite["call_drach"]), q(nsite["bg_m6a"], nsite["bg_drach"])
    dc, db = q(nsite["call_drach"], n), q(nsite["bg_drach"], nbg)
    for r in rows:
        r.update({"drach_per_call": round(dc, 3), "drach_per_bg": round(db, 3), "drach_enr": round(q(dc, db), 2),
                  "m6a_per_drach_call": round(mc, 4), "m6a_per_drach_bg": round(mb, 4),
                  "m6a_per_drach_enr": round(q(mc, mb), 2)})
    prof = [(i * BIN - PROFILE, round(prof_c[i] / n, 4) if n else 0, round(prof_b[i] / nbg, 4) if nbg else 0)
            for i in range(2 * PROFILE // BIN + 1)]
    return rows, prof, per_call


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--datasets", default=DEFAULT_DS)
    ap.add_argument("--variant", default="full")
    ap.add_argument("--flank", type=int, default=50)
    ap.add_argument("--top", type=int, default=1000)
    ap.add_argument("--bootstrap", type=int, default=2000, help="per-call bootstrap replicates (0: off)")
    ap.add_argument("--m6a-dir", default=os.path.join(BENCH, "_m6a"))
    ap.add_argument("--annot-dir", default=os.path.join(BENCH, "_annot"))
    a = ap.parse_args()
    regions = os.path.join(a.annot_dir, "regions_gencode50_canonical_tx.bed.gz")
    tx = ev.load_transcripts(os.path.join(a.annot_dir, "transcripts_gencode50_canonical.tsv.gz"))
    txs = TxSites(load_m6a(a.m6a_dir))
    fa = pysam.FastaFile(ev.FASTA)
    out, prof_out, reps = [], [], {}
    brng = np.random.default_rng(11)
    for ds in a.datasets.split(","):
        vdir = os.path.join(BENCH, ds, a.variant)
        samples = list(csv.DictReader(open(os.path.join(BENCH, ds, "samples.tsv")), delimiter="\t"))
        callers = sorted(os.listdir(os.path.join(vdir, "calls")))
        for smp in samples:
            s = smp["sample"]
            sets = {c: os.path.join(vdir, "calls", c, f"{s}.bed") for c in callers}
            sets = {c: p for c, p in sets.items() if os.path.exists(p)}
            occ = ev.Occupied(sets.values())
            for caller, bed in sets.items():
                calls = ev.read_bed(bed)
                asg = ev.assign(calls, regions, os.path.join(vdir, f".m6a_{caller}_{s}.bed"))
                for tag, (sub, sasg) in (("all", (calls, asg)),
                                         (f"top{a.top}", ev.top(calls, asg, ev.SCORE.get(caller), a.top))):
                    if not sub:
                        continue
                    rows, prof, pc = evaluate(sub, sasg, tx, txs, occ, a.flank, fa)
                    if a.bootstrap and pc:
                        reps[(ds, tag, caller)] = bs.ratio_reps(pc, a.bootstrap, brng)
                        lo, hi = bs.pct_ci(reps[(ds, tag, caller)])
                        for r in rows:
                            r["m6a_per_drach_ci_lo"], r["m6a_per_drach_ci_hi"] = round(lo, 3), round(hi, 3)
                    for r in rows:
                        out.append({"dataset": ds, "rbp": smp["rbp"], "sample": s, "caller": caller, "set": tag,
                                    "calls": len(sub), **r})
                    if tag == "all":
                        r = rows[0]
                        print(f"{ds} {caller}: m6A {r['pct_calls']}/{r['pct_bg']} ({r['enr']}), DRACH/window "
                              f"{r['drach_per_call']}/{r['drach_per_bg']} ({r['drach_enr']}), m6A per DRACH "
                              f"{r['m6a_per_drach_call']}/{r['m6a_per_drach_bg']} ({r['m6a_per_drach_enr']})",
                              file=sys.stderr)
                        prof_out += [{"dataset": ds, "caller": caller, "offset": o, "sites_per_call": pc,
                                      "sites_per_bg": pb} for o, pc, pb in prof]
    pairs = []
    for ds, tag in sorted({k[:2] for k in reps}):
        names = sorted(k[2] for k in reps if k[:2] == (ds, tag))
        for ca, cb, d, lo, hi, p in bs.pairwise({c: reps[(ds, tag, c)] for c in names}, names,
                                                lambda x, y: np.log2(x / y)):
            pairs.append({"dataset": ds, "set": tag, "caller_a": ca, "caller_b": cb,
                          "log2_m6a_per_drach_ratio": round(d, 4), "ci_lo": round(lo, 4), "ci_hi": round(hi, 4),
                          "boot_p": f"{p:.3g}"})
    for name, rows in (("m6a_validation.tsv", out), ("m6a_profile.tsv", prof_out), ("m6a_boot_pairs.tsv", pairs)):
        if not rows:
            continue
        with open(os.path.join(a.m6a_dir, name), "w", newline="") as fh:
            w = csv.DictWriter(fh, fieldnames=list(rows[0]), delimiter="\t")
            w.writeheader()
            w.writerows(rows)
    print(f"wrote {a.m6a_dir}/m6a_validation.tsv, m6a_profile.tsv", file=sys.stderr)


if __name__ == "__main__":
    main()
