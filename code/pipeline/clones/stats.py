"""Group contrasts with effect sizes. At n in the thousands every difference is
'significant', so an effect size travels with every p-value (template weakness 3)."""
from __future__ import annotations

import numpy as np
import pandas as pd
from scipy.stats import kruskal, mannwhitneyu

from . import paths as P


def cliffs_delta(x, y) -> float:
    x = np.asarray(x, float)
    y = np.sort(np.asarray(y, float))
    below = np.searchsorted(y, x, side="left")              # y < x
    above = len(y) - np.searchsorted(y, x, side="right")    # y > x
    return float((below.sum() - above.sum()) / (len(x) * len(y)))


def epsilon_squared(H: float, n: int) -> float:
    """Kruskal-Wallis effect size, Tomczak & Tomczak (2014): H / (n - 1)."""
    return float(H / (n - 1))


def bh(p) -> np.ndarray:
    p = np.asarray(p, float)
    q = np.full_like(p, np.nan)
    ok = np.isfinite(p)
    n = int(ok.sum())
    if n == 0:
        return q
    pv = p[ok]
    order = np.argsort(pv)
    ranked = pv[order] * n / np.arange(1, n + 1)
    ranked = np.minimum.accumulate(ranked[::-1])[::-1]
    out = np.empty(n)
    out[order] = np.minimum(ranked, 1.0)
    q[ok] = out
    return q


def boot_median_diff(x, y, n_boot: int = 2000, seed: int = P.SEED):
    rng = np.random.default_rng(seed)
    x, y = np.asarray(x, float), np.asarray(y, float)
    d = float(np.median(x) - np.median(y))
    diffs = np.empty(n_boot)
    for i in range(n_boot):
        diffs[i] = np.median(rng.choice(x, len(x))) - np.median(rng.choice(y, len(y)))
    lo, hi = np.percentile(diffs, [2.5, 97.5])
    return d, float(lo), float(hi)


def one_vs_rest(df: pd.DataFrame, value: str, group: str = "clone",
                groups=P.CLONES) -> pd.DataFrame:
    rows = []
    for g in groups:
        x = df.loc[df[group] == g, value].to_numpy(float)
        y = df.loc[df[group] != g, value].to_numpy(float)
        u = mannwhitneyu(x, y, alternative="two-sided")
        d, lo, hi = boot_median_diff(x, y)
        rows.append({"metric": value, "clone": g, "n": len(x), "median": float(np.median(x)),
                     "median_rest": float(np.median(y)), "median_diff": d, "ci_lo": lo,
                     "ci_hi": hi, "cliffs_delta": cliffs_delta(x, y),
                     "U": float(u.statistic), "p": float(u.pvalue)})
    return pd.DataFrame(rows)


def kruskal_clones(df: pd.DataFrame, value: str, group: str = "clone",
                   groups=P.CLONES) -> dict:
    samples = [df.loc[df[group] == g, value].to_numpy(float) for g in groups]
    H, p = kruskal(*samples)
    n = int(sum(len(s) for s in samples))
    return {"H": float(H), "p": float(p), "epsilon_sq": epsilon_squared(H, n), "n": n}
