#!/usr/bin/env python
"""Knockdown validation of call sets (Phase 6 item 4; env clips4u-bench).

    python benchmark/knockdown_validation.py --de <rnaseq_dir>/de_<perturbation>.tsv \\
        --dataset-dir <bench>/<PAR-CLIP dataset> --sample <GSM> [--region 3UTR]

Targets of a caller = genes whose canonical transcript contains >= 1 call midpoint in --region (3UTR, CDS,
5UTR, exonic = any of these, intron, any). Genes are those tested by DESeq2 with baseMean >= --min-basemean;
gene types restricted to protein_coding unless --all-types. Background = tested genes with no call of ANY
caller anywhere in the gene (same background for every caller), matched to each caller's targets by
expression (baseMean deciles; background resampled to the targets' decile distribution).

Per caller, two-sided (an RBP can repress some targets and activate others): targets, median log2FC
(apeglm-shrunk) of targets and matched background, delta and two-sided Mann-Whitney p; responsiveness
(median |log2FC| difference, one-sided Mann-Whitney: targets change more); % targets significantly up and
down (padj < 0.05) vs matched background with Fisher odds ratios (targets vs unique background genes);
delta and % up / down by sites per gene (1 / 2 / 3+); the same on each caller's top-K target genes
(K = smallest target set; genes ranked by number of calls). Writes <dataset>/<variant>/kd_<rnaseq dataset>_<perturbation>_<region>.tsv and a CDF plot (.png).
"""
import argparse
import collections
import csv
import gzip
import os
import random
import statistics
import sys

from scipy import stats

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import evaluate_calls as ev  # noqa: E402

EXONIC = {"3UTR", "CDS", "5UTR"}


def load_de(path, min_bm, all_types):
    de = {}
    for r in csv.DictReader(open(path), delimiter="\t"):
        if r["log2FC_shrunk"] in ("NA", "") or float(r["baseMean"]) < min_bm:
            continue
        if not all_types and r.get("type") != "protein_coding":
            continue
        de[r["gene"]] = {"lfc": float(r["log2FC_shrunk"]), "bm": float(r["baseMean"]),
                         "padj": float(r["padj"]) if r["padj"] not in ("NA", "") else 1.0, "name": r.get("name", "")}
    return de


def tx_to_gene(tx2gene):
    with open(tx2gene) as fh:
        return {f[0]: f[1] for f in (ln.rstrip("\n").split("\t") for ln in fh)}


def targets(calls, asg, t2g, region):
    per_gene = collections.Counter()
    any_gene = set()
    for call, (reg, tid, _b) in zip(calls, asg):
        if tid is None:
            continue
        g = t2g.get(tid)
        if g is None:
            continue
        any_gene.add(g)
        ok = (region == "any" or reg == region or (region == "exonic" and reg in EXONIC))
        if ok:
            per_gene[g] += 1
    return per_gene, any_gene


def matched_background(target_genes, bg_genes, de, rng, n_draw=20000):
    """Background LFCs resampled to the targets' baseMean-decile distribution."""
    allbm = sorted(de[g]["bm"] for g in list(target_genes) + list(bg_genes))
    cuts = [allbm[int(len(allbm) * q / 10)] for q in range(1, 10)]
    dec = lambda bm: sum(bm >= c for c in cuts)
    bins = collections.defaultdict(list)
    for g in bg_genes:
        bins[dec(de[g]["bm"])].append(g)
    tdec = collections.Counter(dec(de[g]["bm"]) for g in target_genes)
    total = sum(tdec.values())
    out = []
    for d, k in tdec.items():
        pool = bins.get(d) or [g for b in bins.values() for g in b]
        out += rng.choices(pool, k=max(1, round(n_draw * k / total)))
    return out


def summarise(tg, bg_pool, de, rng):
    """Two-sided: shift of log2FC, responsiveness (|log2FC|), significant up / down shares with Fisher odds ratios."""
    tl = [de[g]["lfc"] for g in tg]
    mb = matched_background(tg, bg_pool, de, rng)
    bl = [de[g]["lfc"] for g in mb]
    out = {"targets": len(tg)}
    if not tl:
        return out, tl, bl
    out["median_lfc_targets"] = round(statistics.median(tl), 4)
    out["median_lfc_bg"] = round(statistics.median(bl), 4)
    out["delta"] = round(out["median_lfc_targets"] - out["median_lfc_bg"], 4)
    out["mwu_p"] = f"{stats.mannwhitneyu(tl, bl, alternative='two-sided').pvalue:.2e}"
    ta, ba = [abs(x) for x in tl], [abs(x) for x in bl]
    out["delta_abs"] = round(statistics.median(ta) - statistics.median(ba), 4)
    out["mwu_abs_p"] = f"{stats.mannwhitneyu(ta, ba, alternative='greater').pvalue:.2e}"
    bg_unique = sorted(set(mb))
    for lab, test in (("up", lambda g: de[g]["padj"] < 0.05 and de[g]["lfc"] > 0),
                      ("down", lambda g: de[g]["padj"] < 0.05 and de[g]["lfc"] < 0)):
        kt, kb = sum(map(test, tg)), sum(map(test, bg_unique))
        out[f"pct_{lab}_targets"] = round(100 * kt / len(tg), 1)
        out[f"pct_{lab}_bg"] = round(100 * sum(map(test, mb)) / len(mb), 1)
        odds, p = stats.fisher_exact([[kt, len(tg) - kt], [kb, len(bg_unique) - kb]])
        out[f"OR_{lab}"], out[f"fisher_{lab}_p"] = round(odds, 2), f"{p:.2e}"
    return out, tl, bl


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--de", required=True)
    ap.add_argument("--dataset-dir", required=True)
    ap.add_argument("--sample", required=True)
    ap.add_argument("--variant", default="full")
    ap.add_argument("--region", default="3UTR", choices=["3UTR", "CDS", "5UTR", "exonic", "intron", "any"])
    ap.add_argument("--min-basemean", type=float, default=10)
    ap.add_argument("--all-types", action="store_true")
    ap.add_argument("--tx2gene", default="/DATA/CLIPs4U_runs/bench/_rnaseq/tx2gene.tsv")
    ap.add_argument("--annot-dir", default="/DATA/CLIPs4U_runs/bench/_annot")
    ap.add_argument("--seed", type=int, default=7)
    a = ap.parse_args()
    rng = random.Random(a.seed)
    de = load_de(a.de, a.min_basemean, a.all_types)
    t2g = tx_to_gene(a.tx2gene)
    regions = os.path.join(a.annot_dir, "regions_gencode50_canonical_tx.bed.gz")
    v = os.path.join(a.dataset_dir, a.variant)
    callers = sorted(c for c in os.listdir(os.path.join(v, "calls"))
                     if os.path.exists(os.path.join(v, "calls", c, f"{a.sample}.bed")))
    per, anyg = {}, set()
    for c in callers:
        calls = ev.read_bed(os.path.join(v, "calls", c, f"{a.sample}.bed"))
        asg = ev.assign(calls, regions, os.path.join(v, f".kd_{c}.tmp"))
        per[c], genes_any = targets(calls, asg, t2g, a.region)
        anyg |= genes_any
    bg_pool = [g for g in de if g not in anyg]
    tested = {c: {g: n for g, n in per[c].items() if g in de} for c in callers}
    k = min(len(t) for t in tested.values() if t)
    rows, curves = [], {}
    for c in callers:
        tg = list(tested[c])
        if not tg:
            continue
        row = {"caller": c, "region": a.region, "tested_genes": len(de), "background_genes": len(bg_pool)}
        s, tl, bl = summarise(tg, bg_pool, de, rng)
        row.update(s)
        curves[c] = tl
        curves.setdefault("background (matched to clips4u_paralyzer)" if c == "clips4u_paralyzer" else None, bl)
        for lab, sel in (("1site", [g for g in tg if tested[c][g] == 1]), ("2sites", [g for g in tg if tested[c][g] == 2]),
                         ("3plus", [g for g in tg if tested[c][g] >= 3])):
            ss, _, _ = summarise(sel, bg_pool, de, rng) if sel else ({"targets": 0}, 0, 0)
            row[f"n_{lab}"], row[f"delta_{lab}"] = ss["targets"], ss.get("delta", "")
            row[f"pct_up_{lab}"], row[f"pct_down_{lab}"] = ss.get("pct_up_targets", ""), ss.get("pct_down_targets", "")
        topk = sorted(tg, key=lambda g: (-tested[c][g], rng.random()))[:k]
        st, _, _ = summarise(topk, bg_pool, de, rng)
        row.update({"topK": k, "delta_topK": st["delta"], "mwu_p_topK": st["mwu_p"],
                    "pct_up_topK": st["pct_up_targets"], "pct_down_topK": st["pct_down_targets"],
                    "OR_up_topK": st["OR_up"], "OR_down_topK": st["OR_down"]})
        rows.append(row)
    curves.pop(None, None)
    pert = os.path.basename(a.de)[3:-4]
    rnaseq = os.path.basename(os.path.dirname(os.path.abspath(a.de)))  # RNA-seq dataset: several per CLIP set
    out = os.path.join(v, f"kd_{rnaseq}_{pert}_{a.region}.tsv")
    with open(out, "w") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0]), delimiter="\t")
        w.writeheader()
        w.writerows(rows)
    cols = ["caller", "targets", "delta", "mwu_p", "delta_abs", "mwu_abs_p", "pct_up_targets", "pct_up_bg", "OR_up",
            "pct_down_targets", "pct_down_bg", "OR_down", "delta_1site", "delta_2sites", "delta_3plus", "topK",
            "delta_topK", "pct_up_topK", "pct_down_topK"]
    print("\t".join(cols))
    for r in rows:
        print("\t".join(str(r.get(c, "")) for c in cols))
    try:
        import matplotlib
        matplotlib.use("Agg")
        import matplotlib.pyplot as plt
        fig, ax = plt.subplots(figsize=(6, 4.5))
        for lab, vals in curves.items():
            xs = sorted(vals)
            ax.plot(xs, [i / len(xs) for i in range(1, len(xs) + 1)], lw=2 if "background" not in lab else 1.5,
                    ls="--" if "background" in lab else "-", color="0.4" if "background" in lab else None,
                    label=f"{lab} (n={len(vals)})" if "background" not in lab else lab)
        ax.set_xlim(-1, 1)
        ax.axvline(0, color="0.8", lw=0.8)
        ax.set_xlabel(f"log2 fold change ({pert} vs control, apeglm)")
        ax.set_ylabel("cumulative fraction")
        ax.set_title(f"{os.path.basename(os.path.normpath(a.dataset_dir))} targets ({a.region})")
        ax.legend(fontsize=7, frameon=False)
        fig.tight_layout()
        fig.savefig(out[:-4] + ".png", dpi=150)
    except ImportError:
        pass
    print(f"wrote {out}", file=sys.stderr)


if __name__ == "__main__":
    main()
