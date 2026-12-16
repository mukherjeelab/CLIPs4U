"""Bootstrap confidence intervals for the Phase 6 caller comparisons (env clips4u-bench).

Two designs:
  * paired gene bootstrap (knockdown / TE validation): all callers are scored on the same tested genes, so one
    multinomial resample of genes per replicate is applied to every caller; caller differences are paired.
  * per-call bootstrap (motif / m6A enrichment): each caller's calls are resampled independently; an enrichment
    is a ratio of sums (hits per call window / hits per background window), recomputed per replicate.
Intervals are percentile 95% intervals; a pairwise p is the two-sided bootstrap p of the difference
(2 x the smaller share of replicates on either side of 0, floored at 1/B).
"""
import itertools
import os

for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"):  # tiny products: threads only thrash
    os.environ.setdefault(_v, "1")
import numpy as np  # noqa: E402


def pct_ci(x, level=0.95):
    x = np.asarray(x, float)
    x = x[np.isfinite(x)]
    if not len(x):
        return float("nan"), float("nan")
    a = (1 - level) / 2
    return float(np.quantile(x, a)), float(np.quantile(x, 1 - a))


def boot_p(d):
    d = np.asarray(d, float)
    d = d[np.isfinite(d)]
    if not len(d):
        return float("nan")
    p = 2 * min((d <= 0).mean(), (d >= 0).mean())
    return max(min(p, 1.0), 1 / len(d))


def weighted_median(sorted_vals, w_sorted):
    """Median of values (pre-sorted) with weights in the same order; NaN when weights sum to 0."""
    c = np.cumsum(w_sorted, axis=-1)
    tot = c[..., -1:]
    idx = np.argmax(c >= 0.5 * tot, axis=-1)
    out = sorted_vals[idx]
    return np.where(tot[..., 0] > 0, out, np.nan)


def pairwise(reps, names, transform=lambda a, b: a - b):
    """reps: {name: replicate array} (paired: same replicate index = same resample). Rows of pairwise differences."""
    rows = []
    for a, b in itertools.combinations(names, 2):
        d = transform(reps[a], reps[b])
        lo, hi = pct_ci(d)
        rows.append((a, b, float(np.nanmedian(d)), lo, hi, boot_p(d)))
    return rows


def ratio_reps(per_call, B, rng):
    """per_call: array (n_calls, 4) = call hits, call windows (1 / 0), background hits, background windows.
    Replicates of (sum hits / sum windows) / (sum bg hits / sum bg windows)."""
    x = np.asarray(per_call, float)
    n = len(x)
    if n == 0:
        return np.full(B, np.nan)
    s = np.empty((B, x.shape[1]))
    for b in range(B):  # per-replicate counts: memory O(n), not O(B x n)
        s[b] = np.bincount(rng.integers(0, n, n), minlength=n) @ x
    with np.errstate(divide="ignore", invalid="ignore"):
        return (s[:, 0] / s[:, 1]) / (s[:, 2] / s[:, 3])


def gene_boot(lfc, up, down, decile, bg, sets, B, rng):
    """Paired gene bootstrap of the knockdown metrics. lfc / up / down / decile / bg: arrays over tested genes;
    sets: {name: boolean target mask}. Background = bg genes reweighted to each target set's expression-decile
    distribution (the weighted form of knockdown_validation.matched_background). Returns ({name: {metric:
    point}}, {name: {metric: replicate array}}) for delta (median log2FC targets - background), OR_up, OR_down."""
    n = len(lfc)
    order = np.argsort(lfc)
    ls = lfc[order]
    nd = int(decile.max()) + 1

    def metrics(w):
        out = {}
        for k, m in sets.items():
            wt = w * m
            wb = w * bg
            tw, bw = np.bincount(decile, wt, nd), np.bincount(decile, wb, nd)
            with np.errstate(divide="ignore", invalid="ignore"):
                f = np.where(bw > 0, tw / bw, 0.0)
            wb = wb * f[decile]
            r = {"delta": weighted_median(ls, wt[order]) - weighted_median(ls, wb[order])}
            for lab, ind in (("up", up), ("down", down)):
                with np.errstate(divide="ignore", invalid="ignore"):
                    pt, pb = (wt @ ind) / wt.sum(), (wb @ ind) / wb.sum()
                    r[f"OR_{lab}"] = (pt / (1 - pt)) / (pb / (1 - pb))
            out[k] = r
        return out

    point = metrics(np.ones(n))
    reps = {k: {m: np.empty(B) for m in point[k]} for k in sets}
    for b in range(B):
        res = metrics(np.bincount(rng.integers(0, n, n), minlength=n).astype(float))
        for k, r in res.items():
            for m, v in r.items():
                reps[k][m][b] = v
    return point, reps


def ratio_point(per_call):
    s = np.asarray(per_call, float).sum(axis=0)
    with np.errstate(divide="ignore", invalid="ignore"):
        return float((s[0] / s[1]) / (s[2] / s[3]))
