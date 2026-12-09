"""Plasmid-section summaries (figures C5, C6, C8): pure functions on DataFrames.

Each summary follows a row of docs/research/2026-10-28-plasmid-methods-evidence.md:
  carriage_by_clone   O3 (carriage and plasmids per genome by lineage, Robertson et al. 2023), O4
  cluster_by_clone    O5 (dominant label per MOB-cluster), O6 (masked fraction as a number)
  amr_by_family       O8, O9 (min group size 10, Robertson et al. 2023)
  pair_same_plasmid   O11 (descriptive only)
  pf_fate, pf_detection, pf_by_clone   O17 (agreement with MOB-suite, not sensitivity)
  agreement           O18 (observed agreement and marginals beside kappa)
Proportions carry Wilson 95% intervals (O10). Percentages are 0-100.

Inputs: `plasmids` = plasmids.plasmid_table; `contigs` = plasmids.apply_mask output; `loc` =
plasmids.amr_location; PlasmidFinder hits = mobile.threshold_hits (genome_id, contig, gene, ident,
cov); `clone` = genome_id -> clone over the whole cohort (it defines every denominator).
"""
from __future__ import annotations

import math
from collections import Counter

import pandas as pd

from . import paths as P

ORDER = P.CLONES + ["other"]
MOBILITY = ("conjugative", "mobilizable", "non-mobilizable")
Z = 1.959963984540054


def wilson(k: int, n: int) -> tuple[float, float]:
    if n == 0:
        return float("nan"), float("nan")
    p = k / n
    d = 1 + Z * Z / n
    c = (p + Z * Z / (2 * n)) / d
    h = Z * math.sqrt(p * (1 - p) / n + Z * Z / (4 * n * n)) / d
    return max(0.0, c - h), min(1.0, c + h)


def _pct(k: int, n: int) -> tuple[float, float, float]:
    lo, hi = wilson(k, n)
    return (100 * k / n if n else float("nan")), 100 * lo, 100 * hi


def _groups(clone: pd.Series):
    for c in ORDER:
        yield c, clone.index[clone == c]
    yield "all", clone.index


def carriage_by_clone(counts_raw: pd.Series, counts_f: pd.Series, plasmids: pd.DataFrame,
                      clone: pd.Series) -> pd.DataFrame:
    rows = {}
    for c, ids in _groups(clone):
        r, f = counts_raw.reindex(ids, fill_value=0), counts_f.reindex(ids, fill_value=0)
        pct, lo, hi = _pct(int((r > 0).sum()), len(ids))
        pct_f, lo_f, hi_f = _pct(int((f > 0).sum()), len(ids))
        mob = plasmids.loc[plasmids.genome_id.isin(ids), "mobility"]
        row = {"n": len(ids), "pct_any": pct, "lo": lo, "hi": hi,
               "pct_any_f": pct_f, "lo_f": lo_f, "hi_f": hi_f,
               "mean_plasmids": float(r.mean()) if len(r) else float("nan"),
               "median_plasmids": float(r.median()) if len(r) else float("nan"),
               "n_plasmids": int(len(mob))}
        for m in MOBILITY:
            row[f"pct_{m.replace('-', '')}"] = 100 * float((mob == m).mean()) if len(mob) else float("nan")
        rows[c] = row
    return pd.DataFrame.from_dict(rows, orient="index")


def _mode(values) -> str:
    c = Counter(v for v in values if v)
    return c.most_common(1)[0][0] if c else "-"


def _pf_at(hits: pd.DataFrame, setting: tuple[int, int]) -> pd.DataFrame:
    mi, mc = setting
    return hits[(hits.ident >= mi) & (hits["cov"] >= mc)]


def _visible(hits: pd.DataFrame, contigs: pd.DataFrame) -> set[tuple[str, str]]:
    """(genome, cluster) pairs with a PlasmidFinder hit on one of the cluster's plasmid contigs."""
    h = hits.merge(contigs[["genome_id", "contig", "molecule_type", "cluster_id"]],
                   on=["genome_id", "contig"], how="left")
    if h.molecule_type.isna().any():
        raise ValueError("PlasmidFinder hit on a contig MOB-suite never saw")
    h = h[h.molecule_type == "plasmid"]
    return set(zip(h.genome_id, h.cluster_id))


def cluster_by_clone(plasmids: pd.DataFrame, contigs: pd.DataFrame, pf_hits: pd.DataFrame,
                     clone: pd.Series, top: int | None = 20) -> pd.DataFrame:
    """Top clusters by genome count (all when top is None). pct_pf80 uses the template's 80/80 setting."""
    pl = plasmids[plasmids.genome_id.isin(clone.index)]
    n_g = pl.groupby("cluster_id").genome_id.nunique().sort_values(ascending=False, kind="stable")
    vis = _visible(_pf_at(pf_hits, P.PF_THRESHOLDS["template"]), contigs)
    pc = contigs[contigs.molecule_type == "plasmid"]
    rows = []
    for cl in n_g.index[:top]:
        sub = pl[pl.cluster_id == cl]
        cc = pc[pc.cluster_id == cl]
        row = {"cluster_id": cl, "rep": _mode(",".join(x) for x in sub.rep_types),
               "relaxase": _mode(",".join(x) for x in sub.relaxase_types),
               "mobility": _mode(sub.mobility), "n_genomes": int(n_g[cl])}
        carriers = set(sub.genome_id)
        for c in ORDER:
            ids = clone.index[clone == c]
            row[f"pct_{c}"] = 100 * sum(g in carriers for g in ids) / len(ids) if len(ids) else float("nan")
        row["pct_pf80"] = 100 * sum((g, cl) in vis for g in sub.genome_id) / len(sub)
        row["masked_frac"] = float((cc.molecule_type_f == "chromosome").mean()) if len(cc) else float("nan")
        rows.append(row)
    return pd.DataFrame(rows)


def amr_by_family(loc: pd.DataFrame, min_n: int = 10) -> pd.DataFrame:
    rows = []
    for fam, g in loc.groupby("family"):
        if len(g) < min_n:
            continue
        k, kf = int((g.molecule_type == "plasmid").sum()), int((g.molecule_type_f == "plasmid").sum())
        pct, lo, hi = _pct(k, len(g))
        pf, lof, hif = _pct(kf, len(g))
        rows.append({"family": fam, "n": len(g), "pct_plasmid": pct, "lo": lo, "hi": hi,
                     "pct_plasmid_f": pf, "lo_f": lof, "hi_f": hif, "n_plasmid": k, "n_plasmid_f": kf})
    t = pd.DataFrame(rows, columns=["family", "n", "pct_plasmid", "lo", "hi", "pct_plasmid_f",
                                    "lo_f", "hi_f", "n_plasmid", "n_plasmid_f"])
    return t.sort_values(["pct_plasmid", "n"], ascending=False, kind="stable").reset_index(drop=True)


def amr_by_clone_family(loc: pd.DataFrame, clone: pd.Series, families) -> pd.DataFrame:
    l = loc[loc.family.isin(set(families))].assign(clone=lambda d: d.genome_id.map(clone))
    rows = []
    for (c, f), g in l.groupby(["clone", "family"]):
        rows.append({"clone": c, "family": f, "n": len(g),
                     "pct_plasmid": 100 * float((g.molecule_type == "plasmid").mean())})
    return pd.DataFrame(rows, columns=["clone", "family", "n", "pct_plasmid"])


def pair_same_plasmid(loc: pd.DataFrame, pairs: pd.DataFrame) -> pd.DataFrame:
    """For each co-transfer or clonal pair: genomes with both families, and genomes where one
    reconstructed plasmid (raw) carries both."""
    fam_g = loc.groupby("family").genome_id.agg(set)
    on_pl = loc[loc.molecule_type == "plasmid"]
    fam_pl = on_pl.groupby("family").apply(lambda d: set(zip(d.genome_id, d.cluster_id)))
    rows = []
    for r in pairs[pairs["class"].isin(["co-transfer", "clonal"])].to_dict("records"):
        a, b = r["gene_a"], r["gene_b"]
        both = fam_g.get(a, set()) & fam_g.get(b, set())
        same = {g for g, _ in fam_pl.get(a, set()) & fam_pl.get(b, set())} & both
        rows.append({"gene_a": a, "gene_b": b, "class": r["class"], "n_both": len(both),
                     "n_same": len(same), "frac_same": len(same) / len(both) if both else float("nan")})
    return pd.DataFrame(rows, columns=["gene_a", "gene_b", "class", "n_both", "n_same", "frac_same"])


def pf_fate(pf_hits: pd.DataFrame, contigs: pd.DataFrame, settings=P.PF_THRESHOLDS) -> pd.DataFrame:
    lab = contigs[["genome_id", "contig", "molecule_type"]]
    rows = []
    for name, s in settings.items():
        h = _pf_at(pf_hits, s).merge(lab, on=["genome_id", "contig"], how="left")
        if h.molecule_type.isna().any():
            raise ValueError("PlasmidFinder hit on a contig MOB-suite never saw")
        chrom = h.molecule_type != "plasmid"
        rows.append({"setting": name, "on_plasmid": int((~chrom).sum()),
                     "incq2_on_chromosome": int((chrom & (h.gene == "IncQ2_1")).sum()),
                     "other_on_chromosome": int((chrom & (h.gene != "IncQ2_1")).sum()), "n": len(h)})
    return pd.DataFrame(rows)


def pf_detection(pf_hits: pd.DataFrame, plasmids: pd.DataFrame, contigs: pd.DataFrame,
                 loc: pd.DataFrame, top_clusters, settings=P.PF_THRESHOLDS) -> pd.DataFrame:
    keys = set(zip(plasmids.genome_id, plasmids.cluster_id))
    lp = loc[loc.molecule_type == "plasmid"]
    groups = {"all": keys,
              "AMR-carrying": keys & set(zip(lp.genome_id, lp.cluster_id)),
              "blaKPC-carrying": keys & set(zip(lp.genome_id[lp.family == "blaKPC"],
                                                lp.cluster_id[lp.family == "blaKPC"]))}
    for cl in top_clusters:
        groups[cl] = {k for k in keys if k[1] == cl}
    rows = []
    for name, s in settings.items():
        vis = _visible(_pf_at(pf_hits, s), contigs)
        for g, ks in groups.items():
            d = len(ks & vis)
            rows.append({"setting": name, "group": g, "n": len(ks), "detected": d,
                         "pct": 100 * d / len(ks) if ks else float("nan")})
    return pd.DataFrame(rows)


def pf_by_clone(pf_hits: pd.DataFrame, plasmids: pd.DataFrame, clone: pd.Series,
                settings=P.PF_THRESHOLDS) -> pd.DataFrame:
    typed = set(plasmids.genome_id[plasmids.rep_types.map(len) > 0])
    rows = {}
    share = lambda s, ids: 100 * sum(g in s for g in ids) / len(ids) if len(ids) else float("nan")
    for c, ids in _groups(clone):
        row = {"n": len(ids)}
        for name, s in settings.items():
            row[f"pct_pf_{name}"] = share(set(_pf_at(pf_hits, s).genome_id), ids)
        row["pct_mob_typed"] = share(typed, ids)
        rows[c] = row
    return pd.DataFrame.from_dict(rows, orient="index")


def agreement(a: pd.Series, b: pd.Series) -> dict:
    a, b = pd.Series(a).astype(bool).to_numpy(), pd.Series(b).astype(bool).to_numpy()
    po = float((a == b).mean())
    pa, pb = float(a.mean()), float(b.mean())
    pe = pa * pb + (1 - pa) * (1 - pb)
    return {"n": len(a), "p_obs": po, "kappa": (po - pe) / (1 - pe) if pe < 1 else float("nan"),
            "prev_a": pa, "prev_b": pb}


def truth_recovery(t: pd.DataFrame) -> pd.DataFrame:
    """Closed-genome truth arm (figure C7-A, register O12). `t` has one row per contig of a closed
    genome with its header (contig_id), size, and the raw (I_type) and -g (G_type) MOB-suite label.
    A contig is an annotated plasmid when its header names a plasmid. The input is the closed
    sequence itself, so this measures wrongful masking, not reconstruction error."""
    t = t.assign(ann=t.contig_id.str.contains(r"\bplasmid\b", case=False, regex=True))
    rows = []
    for g, d in t.groupby("genome_id", sort=True):
        a, c = d[d.ann], d[~d.ann]
        rows.append({"genome_id": g, "n_annotated": int(len(a)), "annotated_bp": int(a["size"].sum()),
                     "raw_bp": int(a.loc[a.I_type == "plasmid", "size"].sum()),
                     "g_bp": int(a.loc[a.G_type == "plasmid", "size"].sum()),
                     "chrom_called_plasmid_bp_raw": int(c.loc[c.I_type == "plasmid", "size"].sum()),
                     "chrom_called_plasmid_bp_g": int(c.loc[c.G_type == "plasmid", "size"].sum())})
    return pd.DataFrame(rows)
