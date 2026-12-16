#!/usr/bin/env python
"""Phase 6 evaluation of the standardised call sets of one benchmark dataset (env: clips4u-bench).

    python benchmark/evaluate_calls.py <bench_dir>/<dataset> [--variant full] [--top 1000]

Reads <dataset>/<variant>/calls/<caller>/<sample>.bed (written by run_benchmark.py) and writes
<dataset>/<variant>/evaluation.tsv and evaluation_overlap.tsv:
  * calls, median width
  * region of the call midpoint (strand-specific; priority small-RNA contig > CDS > 3'UTR > 5'UTR >
    ncRNA exon > intron > intergenic) on Ensembl-canonical GENCODE v50 transcripts
  * known motif (benchmark/datasets/known_motifs.tsv, keyed by dataset or else by RBP) in a fixed --window nt window centred on each call
    (sense strand), for all calls and, where the caller has a usable score, its top --top calls:
      - transcript-shift background: the same window moved +-shift nt along the spliced transcript,
        staying inside the call's region (5'UTR / CDS / 3'UTR / ncRNA exon; introns and intergenic:
        genomic shift inside the intron / genomically; small-RNA contigs: inside the contig) and not
        overlapping any call of any caller of the sample; shifts tried in order 200, 100, 300, 50 nt,
        up to two background windows per call
      - shuffled background (second measure): each call window dinucleotide-shuffled --shuffles times
    motif = % of call windows with the motif; motif_bg / motif_shufbg = % of background windows;
    enr / shufenr = ratios; bg_cov = % of calls with at least one transcript-shift background window.
  * pairwise overlap: share of caller A's calls overlapped by caller B's (same strand)
  * per-call bootstrap (--bootstrap, default 2000; benchmark/bootstrap.py) of the transcript-shift enrichment:
    95% CIs per caller and of every caller pair (evaluation_boot.tsv, evaluation_boot_pairs.tsv)
"""
import argparse
import bisect
import collections
import csv
import gzip
import os
import random
import re
import statistics
import subprocess
import sys

import pysam

REPO = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
RES = os.path.join(REPO, "resources", "GRCh38_gencode_50")
FASTA = os.path.join(RES, "ext_all_none", "genome.fa")
GTF = os.path.join(RES, "annotation.gtf")
PRIORITY = ["small_RNA_contig", "CDS", "3UTR", "5UTR", "ncRNA_exon", "intron", "intergenic"]
EXONIC = {"CDS", "3UTR", "5UTR", "ncRNA_exon"}
SHIFTS = (200, 100, 300, 50)
# score direction per caller (None: no usable score)
SCORE = {"clips4u_paralyzer": "high", "clips4u_pcliptools": "high", "clips4u_consensus": None,
         "pcliptools_upstream": "low", "wavclusterr": None, "clipper": "low"}
COMP = str.maketrans("ACGTN", "TGCAN")


def rc(s):
    return s.translate(COMP)[::-1]


# ----------------------------------------------------------------------------- annotation
def build_annotation(gtf, regions_out, tx_out):
    """Canonical transcripts: regions BED6 (name = region|tid|gene_type|gene_name) and transcript table."""
    tx = {}
    attr = re.compile(r'(\S+) "([^"]*)"')
    with open(gtf) as fh:
        for ln in fh:
            # exact tag: GENCODE 50 also has "Ensembl_canonical_extended" (a second transcript for most genes)
            if ln.startswith("#") or 'tag "Ensembl_canonical";' not in ln:
                continue
            f = ln.rstrip("\n").split("\t")
            if f[2] not in ("exon", "CDS"):
                continue
            a = dict(attr.findall(f[8]))
            t = tx.setdefault(a["transcript_id"], {"chrom": f[0], "strand": f[6], "gtype": a.get("gene_type", "."),
                                                    "name": a.get("gene_name", "."), "exon": [], "CDS": []})
            t[f[2]].append((int(f[3]) - 1, int(f[4])))
    rows = []
    with gzip.open(tx_out, "wt") as fo:
        for tid, t in tx.items():
            ex = sorted(t["exon"])
            cmin = min(c[0] for c in t["CDS"]) if t["CDS"] else -1
            cmax = max(c[1] for c in t["CDS"]) if t["CDS"] else -1
            fo.write(f"{tid}\t{t['chrom']}\t{t['strand']}\t{','.join(str(s) for s, _ in ex)}\t"
                     f"{','.join(str(e) for _, e in ex)}\t{cmin}\t{cmax}\t{t['gtype']}\t{t['name']}\n")
            lab = f"{tid}|{t['gtype']}|{t['name']}"
            for (s1, e1), (s2, _) in zip(ex, ex[1:]):
                if s2 > e1:
                    rows.append((t["chrom"], e1, s2, "intron|" + lab, t["strand"]))
            if t["CDS"]:
                for s, e in t["CDS"]:
                    rows.append((t["chrom"], s, e, "CDS|" + lab, t["strand"]))
                up, down = ("5UTR", "3UTR") if t["strand"] == "+" else ("3UTR", "5UTR")
                for s, e in ex:
                    if min(e, cmin) > s:
                        rows.append((t["chrom"], s, min(e, cmin), f"{up}|" + lab, t["strand"]))
                    if e > max(s, cmax):
                        rows.append((t["chrom"], max(s, cmax), e, f"{down}|" + lab, t["strand"]))
            else:
                for s, e in ex:
                    rows.append((t["chrom"], s, e, "ncRNA_exon|" + lab, t["strand"]))
    rows.sort()
    with gzip.open(regions_out, "wt") as fh:
        for c, s, e, n, st in rows:
            fh.write(f"{c}\t{s}\t{e}\t{n}\t0\t{st}\n")


class Transcript:
    def __init__(self, f):
        self.chrom, self.strand = f[1], f[2]
        self.exons = list(zip(map(int, f[3].split(",")), map(int, f[4].split(","))))
        self.cmin, self.cmax = int(f[5]), int(f[6])
        order = self.exons if self.strand == "+" else self.exons[::-1]
        self.order, self.offsets, o = order, [], 0
        for s, e in order:
            self.offsets.append(o)
            o += e - s
        self.length = o
        self._seq = None

    def tpos(self, g):
        for (s, e), o in zip(self.order, self.offsets):
            if s <= g < e:
                return o + (g - s if self.strand == "+" else e - 1 - g)
        return None

    def gpos(self, t):
        for (s, e), o in zip(self.order, self.offsets):
            if o <= t < o + e - s:
                return s + (t - o) if self.strand == "+" else e - 1 - (t - o)
        return None

    def segment(self, region):
        """[start, end) of the region in transcript coordinates."""
        if self.cmin < 0:
            return 0, self.length
        if self.strand == "+":
            a, b = self.tpos(self.cmin), self.tpos(self.cmax - 1) + 1
        else:
            a, b = self.tpos(self.cmax - 1), self.tpos(self.cmin) + 1
        return {"5UTR": (0, a), "CDS": (a, b), "3UTR": (b, self.length)}.get(region, (0, self.length))

    def seq(self, fa):
        if self._seq is None:
            s = "".join(fa.fetch(self.chrom, a, b).upper() for a, b in self.exons)
            self._seq = s if self.strand == "+" else rc(s)
        return self._seq


def load_transcripts(path):
    with gzip.open(path, "rt") as fh:
        return {f[0]: Transcript(f) for f in (ln.rstrip("\n").split("\t") for ln in fh)}


# ----------------------------------------------------------------------------- calls
def read_bed(path):
    out = []
    with open(path) as fh:
        for ln in fh:
            f = ln.rstrip("\n").split("\t")
            if len(f) >= 6:
                score = float(f[4]) if f[4] not in ("", ".") else 0.0
                out.append((f[0], int(f[1]), int(f[2]), f[3], score, f[5]))
    return out


def assign(calls, regions_bed, tmp):
    """Per call: (region, transcript id or None, region bounds (genomic, for introns))."""
    with open(tmp, "w") as fh:
        for i, (c, s, e, _, _, st) in enumerate(calls):
            m = (s + e) // 2
            fh.write(f"{c}\t{m}\t{m + 1}\t{i}\t0\t{st}\n")
    res = [("small_RNA_contig" if c.startswith("ext_") else "intergenic", None, None) for c, *_r in calls]
    p = subprocess.run(f"bedtools intersect -s -wa -wb -a {tmp} -b {regions_bed}", shell=True,
                       capture_output=True, text=True, check=True)
    rank = {r: k for k, r in enumerate(PRIORITY)}
    for ln in p.stdout.splitlines():
        f = ln.split("\t")
        i = int(f[3])
        reg, tid = f[9].split("|")[:2]
        if rank[reg] < rank[res[i][0]]:
            res[i] = (reg, tid, (int(f[7]), int(f[8])))
    os.remove(tmp)
    return res


class Occupied:
    """Union of all calls of a sample (any caller), per chrom / strand, for background exclusion."""

    def __init__(self, beds):
        iv = collections.defaultdict(list)
        for bed in beds:
            for c, s, e, _, _, st in read_bed(bed):
                iv[(c, st)].append((s, e))
        self.iv = {}
        for k, v in iv.items():
            v.sort()
            merged = [list(v[0])]
            for s, e in v[1:]:
                if s <= merged[-1][1]:
                    merged[-1][1] = max(merged[-1][1], e)
                else:
                    merged.append([s, e])
            self.iv[k] = ([m[0] for m in merged], [m[1] for m in merged])

    def hit(self, c, st, positions):
        starts, ends = self.iv.get((c, st), ([], []))
        for g in positions:
            i = bisect.bisect_right(starts, g) - 1
            if i >= 0 and g < ends[i]:
                return True
        return False


def windows(call, region, tid, bounds, tx, fa, lens, occ, w):
    """Call window and up to two transcript-shift background windows (sense sequences)."""
    c, s, e, _, _, st = call
    mid = (s + e) // 2
    half = w // 2
    bgs = []
    if region in EXONIC and tid in tx:
        t = tx[tid]
        tm = t.tpos(mid)
        if tm is None:
            return None, []
        a, b = t.segment(region)
        seq = t.seq(fa)
        if tm - half < 0 or tm - half + w > t.length:
            return None, []
        call_w = seq[tm - half: tm - half + w]
        for sh in SHIFTS:
            for d in (-sh, sh):
                lo = tm - half + d
                if lo < a or lo + w > b or len(bgs) >= 2:
                    continue
                if occ.hit(c, st, [t.gpos(x) for x in range(lo, lo + w)]):
                    continue
                bgs.append(seq[lo: lo + w])
        return call_w, bgs
    # genomic: introns (inside the intron), small-RNA contigs (inside the contig), intergenic
    lo_lim, hi_lim = (bounds if region == "intron" else (0, lens.get(c, 0)))
    if mid - half < 0 or mid - half + w > lens.get(c, 0):
        return None, []
    get = (lambda a: fa.fetch(c, a, a + w).upper()) if st == "+" else (lambda a: rc(fa.fetch(c, a, a + w).upper()))
    call_w = get(mid - half)
    for sh in SHIFTS:
        for d in (-sh, sh):
            lo = mid - half + d
            if lo < lo_lim or lo + w > hi_lim or len(bgs) >= 2:
                continue
            if occ.hit(c, st, range(lo, lo + w)):
                continue
            bgs.append(get(lo))
    return call_w, bgs


def dinuc_shuffle(seq, rng):
    """Altschul-Erickson dinucleotide shuffle (random Eulerian path keeping dinucleotide counts)."""
    if len(seq) < 3:
        return seq
    edges = collections.defaultdict(list)
    for a, b in zip(seq, seq[1:]):
        edges[a].append(b)
    last = seq[-1]
    while True:  # random last-exit edge per vertex must form a tree rooted at the last letter
        lastexit = {v: rng.choice(edges[v]) for v in edges if v != last}
        ok = True
        for v in lastexit:
            seen, u = set(), v
            while u != last:
                if u in seen or u not in lastexit:
                    ok = False
                    break
                seen.add(u)
                u = lastexit[u]
            if not ok:
                break
        if ok:
            break
    order = {}
    for v, outs in edges.items():
        rest = list(outs)
        if v in lastexit:
            rest.remove(lastexit[v])
        rng.shuffle(rest)
        order[v] = rest + ([lastexit[v]] if v in lastexit else [])
    out, v = [seq[0]], seq[0]
    for _ in range(len(seq) - 1):
        v = order[v].pop(0)
        out.append(v)
    return "".join(out)


def motif_stats(calls, assigned, tx, fa, lens, occ, rx, w, shuffles, rng):
    n = hit = nbg = bghit = nsh = shhit = covered = 0
    per_call = []  # (call hit, 1, background hits, background windows) for the bootstrap
    for call, (region, tid, bounds) in zip(calls, assigned):
        cw, bgs = windows(call, region, tid, bounds, tx, fa, lens, occ, w)
        if cw is None:
            continue
        n += 1
        h = bool(rx.search(cw))
        hit += h
        covered += bool(bgs)
        bh = sum(bool(rx.search(b)) for b in bgs)
        nbg += len(bgs)
        bghit += bh
        per_call.append((h, 1, bh, len(bgs)))
        for _ in range(shuffles):
            nsh += 1
            shhit += bool(rx.search(dinuc_shuffle(cw, rng)))
    pct = lambda k, m: 100 * k / m if m else float("nan")
    fr, fb, fs = pct(hit, n), pct(bghit, nbg), pct(shhit, nsh)
    return {"motif": round(fr, 1), "motif_bg": round(fb, 1), "enr": round(fr / fb, 2) if fb else "",
            "motif_shufbg": round(fs, 1), "shufenr": round(fr / fs, 2) if fs else "",
            "bg_cov": round(pct(covered, n), 1), "per_call": per_call}


def top(calls, assigned, direction, n):
    if direction is None:
        return None, None
    idx = sorted(range(len(calls)), key=lambda i: calls[i][4], reverse=(direction == "high"))[:n]
    return [calls[i] for i in idx], [assigned[i] for i in idx]


def motif_boot(boot_in, a, vdir):
    """Per-call bootstrap of the transcript-shift motif enrichment: 95% CI per caller and of log2(enrichment
    ratio) for every caller pair (calls of each caller resampled independently). evaluation_boot.tsv,
    evaluation_boot_pairs.tsv. Enrichments whose background share rests on few hits are unstable: bg_hits given."""
    import bootstrap as bs  # first: sets single-threaded BLAS before numpy loads
    import numpy as np
    rng = np.random.default_rng(a.seed)
    reps, out, pairs = {}, [], []
    for (s, tag, c), pc in boot_in.items():
        reps[(s, tag, c)] = bs.ratio_reps(pc, a.bootstrap, rng)
        lo, hi = bs.pct_ci(reps[(s, tag, c)])
        x = np.asarray(pc).sum(axis=0)
        out.append(f"{s}\t{tag}\t{c}\t{bs.ratio_point(pc):.4g}\t{lo:.4g}\t{hi:.4g}\t{int(x[0])}\t{int(x[2])}\n")
    for s, tag in sorted({(k[0], k[1]) for k in reps}):
        names = sorted(k[2] for k in reps if k[:2] == (s, tag))
        for ca, cb, d, lo, hi, p in bs.pairwise({c: reps[(s, tag, c)] for c in names}, names,
                                                lambda x, y: np.log2(x / y)):
            pairs.append(f"{s}\t{tag}\t{ca}\t{cb}\t{d:.4g}\t{lo:.4g}\t{hi:.4g}\t{p:.3g}\n")
    with open(os.path.join(vdir, "evaluation_boot.tsv"), "w") as fh:
        fh.write("sample\tset\tcaller\tenr\tci_lo\tci_hi\tcall_hits\tbg_hits\n" + "".join(out))
    with open(os.path.join(vdir, "evaluation_boot_pairs.tsv"), "w") as fh:
        fh.write("sample\tset\tcaller_a\tcaller_b\tlog2_enr_ratio\tci_lo\tci_hi\tboot_p\n" + "".join(pairs))


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("dataset_dir")
    ap.add_argument("--variant", default="full")
    ap.add_argument("--top", type=int, default=1000)
    ap.add_argument("--window", type=int, default=30)
    ap.add_argument("--shuffles", type=int, default=10)
    ap.add_argument("--seed", type=int, default=11)
    ap.add_argument("--annot-dir", default="/DATA/CLIPs4U_runs/bench/_annot")
    ap.add_argument("--bootstrap", type=int, default=2000, help="per-call bootstrap replicates (0: off)")
    a = ap.parse_args()
    os.makedirs(a.annot_dir, exist_ok=True)
    regions = os.path.join(a.annot_dir, "regions_gencode50_canonical_tx.bed.gz")
    txfile = os.path.join(a.annot_dir, "transcripts_gencode50_canonical.tsv.gz")
    if not (os.path.exists(regions) and os.path.exists(txfile)):
        print("building annotation ...", file=sys.stderr)
        build_annotation(GTF, regions, txfile)
    tx = load_transcripts(txfile)
    ds = os.path.basename(os.path.normpath(a.dataset_dir))
    vdir = os.path.join(a.dataset_dir, a.variant)
    samples = {r["sample"]: r for r in csv.DictReader(open(os.path.join(a.dataset_dir, "samples.tsv")), delimiter="\t")}
    motifs = {r["rbp"]: r for r in csv.DictReader(open(os.path.join(REPO, "benchmark", "datasets", "known_motifs.tsv")),
                                                    delimiter="\t")}
    fa = pysam.FastaFile(FASTA)
    lens = dict(zip(fa.references, fa.lengths))
    callers = sorted(os.listdir(os.path.join(vdir, "calls")))
    rows, overlap, boot_in = [], [], {}
    for s, info in samples.items():
        m = motifs.get(ds) or motifs.get(info["rbp"])  # dataset-keyed rows (miRNA seed sites) win
        rx = re.compile(m["motif_regex"]) if m else None
        sets = {c: os.path.join(vdir, "calls", c, f"{s}.bed") for c in callers}
        sets = {c: p for c, p in sets.items() if os.path.exists(p)}
        occ = Occupied(sets.values())
        for caller, bed in sets.items():
            calls = read_bed(bed)
            asg = assign(calls, regions, os.path.join(vdir, f".mid_{caller}_{s}.bed"))
            reg = collections.Counter(r for r, _, _ in asg)
            row = {"dataset": ds, "variant": a.variant, "sample": s, "rbp": info["rbp"], "role": info["role"],
                   "caller": caller, "calls": len(calls),
                   "median_width": statistics.median(e - b for _, b, e, *_x in calls) if calls else 0}
            for r in PRIORITY:
                row[f"pct_{r}"] = round(100 * reg[r] / len(calls), 1) if calls else 0
            row["motif_name"] = m["motif_name"] if m else ""
            for tag, (sub, sasg) in (("all", (calls, asg)), (f"top{a.top}", top(calls, asg, SCORE.get(caller), a.top))):
                st = (motif_stats(sub, sasg, tx, fa, lens, occ, rx, a.window, a.shuffles, random.Random(a.seed))
                      if rx and sub else {})
                for k in ("motif", "motif_bg", "enr", "motif_shufbg", "shufenr", "bg_cov"):
                    row[f"{k}_{tag}"] = st.get(k, "")
                if st.get("per_call"):
                    boot_in[(s, tag, caller)] = st["per_call"]
            rows.append(row)
        for x in sets:
            nx = len(read_bed(sets[x]))
            for y in sets:
                if x == y or not nx:
                    continue
                k = int(subprocess.run(f"bedtools intersect -s -u -a {sets[x]} -b {sets[y]} | wc -l", shell=True,
                                       capture_output=True, text=True).stdout)
                overlap.append({"sample": s, "caller": x, "overlapped_by": y, "calls": nx, "pct": round(100 * k / nx, 1)})
    for name, data in (("evaluation.tsv", rows), ("evaluation_overlap.tsv", overlap)):
        if data:
            with open(os.path.join(vdir, name), "w") as fh:
                wr = csv.DictWriter(fh, fieldnames=list(data[0]), delimiter="\t")
                wr.writeheader()
                wr.writerows(data)
    if a.bootstrap and boot_in:
        motif_boot(boot_in, a, vdir)
    t = f"top{a.top}"
    cols = ["sample", "caller", "calls", "pct_3UTR", "pct_intron", "motif_all", "motif_bg_all", "enr_all",
            "motif_shufbg_all", "shufenr_all", "bg_cov_all", f"motif_{t}", f"motif_bg_{t}", f"enr_{t}"]
    print("\t".join(cols))
    for r in rows:
        print("\t".join(str(r.get(c, "")) for c in cols))


if __name__ == "__main__":
    main()
