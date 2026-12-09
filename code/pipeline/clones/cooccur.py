"""Gene-gene co-occurrence, crude and lineage-adjusted.

The template (Costa et al. 2026) concedes its co-occurrence 'may in part be due to clonal
inheritance'. Here every pair gets a crude Fisher OR and a Cochran-Mantel-Haenszel OR
stratified by ST. A pair linked only through shared ancestry loses its association
inside strata ('clonal'); a pair that moves together keeps it ('co-transfer').
CP in both directions and RR are reported for comparability with the template.
"""
from __future__ import annotations

import numpy as np
import pandas as pd
from scipy.stats import fisher_exact
from statsmodels.stats.contingency_tables import StratifiedTable

from .stats import bh

MIN_STRATUM = 5          # carriers AND non-carriers of each gene for a stratum to count as testable


def candidates(fam: pd.DataFrame, lo: float = 0.05, hi: float = 0.95,
               min_carriers: int = 30) -> list[str]:
    prev, n = fam.mean(), fam.sum()
    return sorted(prev[prev.between(lo, hi) & (n >= min_carriers)].index)


def _table(a: np.ndarray, b: np.ndarray) -> np.ndarray:
    return np.array([[np.sum(a & b), np.sum(a & ~b)],
                     [np.sum(~a & b), np.sum(~a & ~b)]], float)


def _varies(x: np.ndarray) -> bool:
    s = int(x.sum())
    return s >= MIN_STRATUM and len(x) - s >= MIN_STRATUM


def _ratio(num: float, den: float) -> float:
    """nan when both are 0 (or either is nan), inf when only the denominator is 0."""
    if np.isnan(num) or np.isnan(den) or (num == 0 and den == 0):
        return np.nan
    return np.inf if den == 0 else num / den


def pair_stats(a, b, strata) -> dict:
    a, b = np.asarray(a, bool), np.asarray(b, bool)
    strata = np.asarray(strata)
    t = _table(a, b)
    n11, n10, n01, n00 = t.ravel()
    or_crude, p_crude = fisher_exact(t)
    pb_a = n11 / (n11 + n10) if n11 + n10 else np.nan
    pb_not_a = n01 / (n01 + n00) if n01 + n00 else np.nan
    out = {"n11": int(n11), "n10": int(n10), "n01": int(n01), "n00": int(n00),
           "or_crude": float(or_crude), "p_crude": float(p_crude),
           "cp_b_given_a": pb_a, "cp_a_given_b": n11 / (n11 + n01) if n11 + n01 else np.nan,
           "rr": pb_a / pb_not_a if pb_not_a else np.inf}
    # template (Costa et al. 2026) post-hoc metrics. BDPS = P(A|B)/P(B|A); from raw counts
    # it reduces to P(A)/P(B). Fold change = RR(A given B) / RR(B given A).
    pa_b = out["cp_a_given_b"]
    pa_not_b = n10 / (n10 + n00) if n10 + n00 else np.nan
    out["rr_a_given_b"] = _ratio(pa_b, pa_not_b)
    out["bdps"] = _ratio(pa_b, pb_a)
    out["fold_change"] = _ratio(out["rr_a_given_b"], out["rr"])
    tables, testable = [], 0
    for s in np.unique(strata):
        m = strata == s
        am, bm = a[m], b[m]
        if am.all() or not am.any() or bm.all() or not bm.any():
            continue                    # a gene constant within the stratum carries no information
        tables.append(_table(am, bm))
        testable += _varies(am) and _varies(bm)
    out["n_informative_strata"] = len(tables)
    out["n_testable_strata"] = int(testable)
    if tables:
        st = StratifiedTable(tables, shift_zeros=True)
        lo, hi = st.oddsratio_pooled_confint()
        out.update(or_cmh=float(st.oddsratio_pooled), cmh_lo=float(lo), cmh_hi=float(hi),
                   p_cmh=float(st.test_null_odds(correction=True).pvalue),
                   p_breslow_day=(float(st.test_equal_odds().pvalue) if len(tables) > 1
                                  else np.nan))
    else:
        out.update(or_cmh=np.nan, cmh_lo=np.nan, cmh_hi=np.nan, p_cmh=np.nan,
                   p_breslow_day=np.nan)
    return out


def classify(r, alpha: float = 0.05) -> str:
    if r["n_testable_strata"] < 2:
        return "untestable"
    if r["q_cmh"] < alpha and r["cmh_lo"] > 1:
        return "co-transfer"
    if r["q_cmh"] < alpha and r["cmh_hi"] < 1:
        return "exclusion"
    if r["q_crude"] < alpha:
        return "clonal"
    return "none"


def run(fam: pd.DataFrame, strata) -> pd.DataFrame:
    genes = candidates(fam)
    rows = []
    for i, g1 in enumerate(genes):
        for g2 in genes[i + 1:]:
            rows.append({"gene_a": g1, "gene_b": g2,
                         **pair_stats(fam[g1].to_numpy(), fam[g2].to_numpy(), strata)})
    df = pd.DataFrame(rows)
    if df.empty:
        return df
    df["q_crude"] = bh(df.p_crude.to_numpy())
    df["q_cmh"] = bh(df.p_cmh.to_numpy())
    df["class"] = df.apply(classify, axis=1)
    return df


TEMPLATE_P = 0.005       # Costa et al. 2026, Methods: gene-replicon Fisher p < 0.005


def cross(genes: pd.DataFrame, reps: pd.DataFrame, strata) -> pd.DataFrame:
    """Gene x plasmid-replicon co-occurrence (template Supplementary Fig. 3B): every pair with
    both members in 5-95% of genomes. template_sig is the template's rule (Fisher p < 0.005);
    the ST-stratified CMH class is set beside it, as for gene pairs."""
    rows = [{"gene": g, "replicon": r,
             **pair_stats(genes[g].to_numpy(), reps[r].to_numpy(), strata)}
            for g in candidates(genes, min_carriers=1)
            for r in candidates(reps, min_carriers=1)]
    df = pd.DataFrame(rows)
    if df.empty:
        return df
    df["template_sig"] = df.p_crude < TEMPLATE_P
    df["q_crude"] = bh(df.p_crude.to_numpy())
    df["q_cmh"] = bh(df.p_cmh.to_numpy())
    df["class"] = df.apply(classify, axis=1)
    return df
