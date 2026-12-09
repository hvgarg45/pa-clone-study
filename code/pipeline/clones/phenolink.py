"""Within clones, does carrying the drug's pre-declared mechanism predict laboratory R?

Exposure definitions are fixed before any data are seen (spec amendment 5):
  acquired     non-intrinsic AMR gene whose AMRFinder Subclass tokens meet DRUG_SUBCLASS
  chromosomal  OQ-50 literature map (oq50_mechanism_specificity.PREDICTED) plus
               MECH__Ribosomal_aminoglycoside -> AMK, TOB. CZA and C/T have no pre-declared
               chromosomal mechanism; adding AmpC for them now would be a post-hoc choice.
  any          acquired OR chromosomal
Strata are clones (12 + other); a stratum enters CMH only with >= 10 R and >= 10 S.
Phenotypes are the original 1,360 labels only.
"""
from __future__ import annotations

import numpy as np
import pandas as pd
from statsmodels.stats.contingency_tables import StratifiedTable

from . import paths as P
from .stats import bh

DRUGS = ["AMK", "TOB", "IPM", "MEM", "CIP", "LVX", "CAZ", "FEP", "TZP", "CZA", "C_T", "ATM"]
DRUG_SUBCLASS = {
    "AMK": {"AMIKACIN", "AMINOGLYCOSIDE"}, "TOB": {"TOBRAMYCIN", "AMINOGLYCOSIDE"},
    "IPM": {"CARBAPENEM"}, "MEM": {"CARBAPENEM"},
    "CIP": {"QUINOLONE"}, "LVX": {"QUINOLONE"},
    "CAZ": {"CEPHALOSPORIN", "CARBAPENEM"}, "FEP": {"CEPHALOSPORIN", "CARBAPENEM"},
    "TZP": {"BETA-LACTAM", "CEPHALOSPORIN", "CARBAPENEM"},
    "CZA": {"CARBAPENEM"}, "C_T": {"CARBAPENEM"}, "ATM": {"CEPHALOSPORIN"},
}
_AG = ["MECH__MexXY_derepression", "MECH__Ribosomal_aminoglycoside"]
_FQ = ["MECH__QRDR_target_site", "EPI__gyrA_x_parC", "MECH__MexAB_OprM_derepression"]
DRUG_MECH = {
    "AMK": _AG, "TOB": _AG,
    "IPM": ["MECH__OprD_loss"], "MEM": ["MECH__OprD_loss", "MECH__MexAB_OprM_derepression"],
    "CIP": _FQ, "LVX": _FQ,
    "CAZ": ["MECH__AmpC_derepression", "MECH__PBP3_ftsI_alteration"],
    "FEP": ["MECH__AmpC_derepression", "MECH__PBP3_ftsI_alteration"],
    "TZP": ["MECH__AmpC_derepression"],
    "ATM": ["MECH__MexAB_OprM_derepression", "MECH__AmpC_derepression",
            "MECH__PBP3_ftsI_alteration"],
    "CZA": [], "C_T": [],
}
MIN_R = MIN_S = 10


def subclass_hits(subclass, drug: str) -> bool:
    return bool(set(str(subclass).split("/")) & DRUG_SUBCLASS[drug])


def _norm(g: str) -> str:
    g = str(g)
    return g[1:] if g[:1] == "s" and g[1:2].isdigit() else g


def load_mech() -> pd.DataFrame:
    m = pd.read_csv(P.MECH, sep="\t", dtype={0: str})
    m = m.rename(columns={m.columns[0]: "genome_id"})
    m["genome_id"] = m.genome_id.map(_norm)
    return m.set_index("genome_id")


def exposure(drug: str, acq: pd.DataFrame, mech: pd.DataFrame, ids) -> pd.DataFrame:
    ids = list(ids)
    missing = sorted(set(ids) - set(mech.index))
    if missing:
        raise RuntimeError(f"{len(missing)} genomes absent from the MECH matrix: {missing[:3]}")
    hit = acq[acq.subclass.map(lambda s: subclass_hits(s, drug))]
    acq_ids = set(hit.genome_id)
    cols = DRUG_MECH[drug]
    chrom = (mech.loc[ids, cols].astype(int).max(axis=1) > 0).to_numpy() if cols \
        else np.zeros(len(ids), bool)
    e = pd.DataFrame({"acquired": [g in acq_ids for g in ids], "chromosomal": chrom},
                     index=pd.Index(ids, name="genome_id"))
    e["any"] = e.acquired | e.chromosomal
    return e


def _t(y, x):
    return np.array([[np.sum(x & y), np.sum(x & ~y)],
                     [np.sum(~x & y), np.sum(~x & ~y)]], float)


def _eligible(y) -> bool:
    return int(y.sum()) >= MIN_R and int((~y).sum()) >= MIN_S


def cmh(y, x, strata) -> dict:
    y, x, strata = np.asarray(y, bool), np.asarray(x, bool), np.asarray(strata)
    t = _t(y, x)
    or_crude = (t[0, 0] * t[1, 1]) / (t[0, 1] * t[1, 0]) if t[0, 1] * t[1, 0] else np.inf
    tables, used = [], []
    for s in sorted(set(strata)):
        m = strata == s
        if _eligible(y[m]):
            tables.append(_t(y[m], x[m]))
            used.append(str(s))
    out = {"n": int(len(y)), "n_strata": len(tables), "strata": ";".join(used),
           "or_crude": float(or_crude)}
    if not tables:
        return {**out, "or_cmh": np.nan, "cmh_lo": np.nan, "cmh_hi": np.nan,
                "p_cmh": np.nan, "p_breslow_day": np.nan}
    st = StratifiedTable(tables, shift_zeros=True)
    lo, hi = st.oddsratio_pooled_confint()
    return {**out, "or_cmh": float(st.oddsratio_pooled), "cmh_lo": float(lo),
            "cmh_hi": float(hi), "p_cmh": float(st.test_null_odds(correction=True).pvalue),
            "p_breslow_day": float(st.test_equal_odds().pvalue) if len(tables) > 1 else np.nan}


def per_stratum(y, x, strata) -> list[dict]:
    y, x, strata = np.asarray(y, bool), np.asarray(x, bool), np.asarray(strata)
    rows = []
    for s in sorted(set(strata)):
        m = strata == s
        ym, xm = y[m], x[m]
        nR = int(ym.sum())
        rows.append({"stratum": str(s), "n": int(m.sum()), "n_R": nR,
                     "pct_R": 100 * nR / m.sum(),
                     "sensitivity": float(xm[ym].mean()) if nR else np.nan,
                     "specificity": float((~xm[~ym]).mean()) if (~ym).any() else np.nan,
                     "included": _eligible(ym)})
    return rows


def run(labels: pd.DataFrame, acq: pd.DataFrame, mech: pd.DataFrame,
        clone_by_genome: pd.Series) -> tuple[pd.DataFrame, pd.DataFrame]:
    rows, srows = [], []
    for drug in DRUGS:
        lab = labels[(labels.drug == drug) & labels.genome_id.isin(clone_by_genome.index)]
        if not lab.genome_id.is_unique:
            raise RuntimeError(f"{drug}: duplicate genome labels")
        ids = list(lab.genome_id)
        y = (lab.label == "R").to_numpy()
        e = exposure(drug, acq, mech, ids)
        strata = clone_by_genome.reindex(ids).to_numpy()
        for kind in ("any", "acquired", "chromosomal"):
            rows.append({"drug": drug, "exposure": kind, "n_exposed": int(e[kind].sum()),
                         **cmh(y, e[kind].to_numpy(), strata)})
        srows += [{"drug": drug, **r} for r in per_stratum(y, e["any"].to_numpy(), strata)]
    t = pd.DataFrame(rows)
    t["q_cmh"] = bh(t.p_cmh.to_numpy())
    return t, pd.DataFrame(srows)
