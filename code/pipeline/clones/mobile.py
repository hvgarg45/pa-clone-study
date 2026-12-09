"""Mobile-element layers: PlasmidFinder replicons (template fidelity; expected sparse in
P. aeruginosa, which is itself a reportable result) and IntegronFinder integrons (primary).

An integron 'complete' = integrase + attC sites; 'In0' = integrase only; 'CALIN' = attC
cluster without integrase. Carriage below means >= 1 complete integron.
"""
from __future__ import annotations

from pathlib import Path

import pandas as pd

from . import paths as P
from .cooccur import candidates
from .virulence import load_layer, read_abricate

KINDS = ("complete", "In0", "CALIN")


def replicons(ids, strict: bool = True):
    d, missing = load_layer("plasmidfinder", ids, strict=strict)
    return d.rename(columns={"gene": "replicon"})[["genome_id", "replicon"]], missing


def threshold_hits(ids) -> pd.DataFrame:
    """Every hit of the 80/60 PlasmidFinder run (P.PF_THRESHOLD_DIR), for all genomes or none."""
    frames, missing = [], []
    for g in ids:
        f = P.PF_THRESHOLD_DIR / f"{g}_plasmidfinder.tsv"
        if f.is_file() and f.stat().st_size > 0:
            frames.append(read_abricate(f, g))
        else:
            missing.append(g)
    if missing:
        raise RuntimeError(f"{len(missing)} genomes have no PlasmidFinder threshold-run output, e.g. {missing[:3]}")
    return pd.concat(frames, ignore_index=True)


def replicon_thresholds(hits: pd.DataFrame, clone: pd.Series, settings=P.PF_THRESHOLDS,
                        min_carriers: int = 30) -> pd.DataFrame:
    """One row per (identity, coverage) setting: hits, genomes with a replicon (overall and per
    clone, %), IncQ2_1 hits, and the replicons in the template's 5-95% band. clone is indexed by
    genome_id and defines the cohort."""
    rows = []
    for name, (mi, mc) in settings.items():
        h = hits[(hits.ident >= mi) & (hits["cov"] >= mc) & hits.genome_id.isin(clone.index)]
        mat = (pd.crosstab(h.genome_id, h.gene).clip(upper=1)
               .reindex(clone.index, fill_value=0))
        band = candidates(mat, min_carriers=min_carriers)
        anyrep = mat.sum(axis=1) > 0
        r = {"setting": name, "min_identity": mi, "min_coverage": mc, "hits": len(h),
             "genomes": int(anyrep.sum()), "pct_genomes": 100 * anyrep.mean(),
             "IncQ2_1": int((h.gene == "IncQ2_1").sum()), "n_replicon_types": int(h.gene.nunique()),
             "n_band": len(band), "band_replicons": ";".join(band)}
        r.update({f"pct_{c}": 100 * v for c, v in anyrep.groupby(clone).mean().items()})
        rows.append(r)
    return pd.DataFrame(rows)


def read_integron_summary(path: Path) -> dict[str, int]:
    d = pd.read_csv(path, sep="\t", comment="#")
    return {k: int(pd.to_numeric(d[k], errors="coerce").fillna(0).sum()) if k in d else 0
            for k in KINDS}


def integrons(ids, strict: bool = True):
    rows, missing = {}, []
    for g in ids:
        f = P.screen_file("integronfinder", g, P.SCREEN_DIR["integronfinder"])
        if f.is_file() and f.stat().st_size > 0:
            rows[g] = read_integron_summary(f)
        else:
            missing.append(g)
    if missing and strict:
        raise RuntimeError(f"{len(missing)} genomes have no integronfinder output, "
                           f"e.g. {missing[:3]}")
    df = pd.DataFrame.from_dict(rows, orient="index", columns=list(KINDS))
    return df.rename_axis("genome_id"), missing
