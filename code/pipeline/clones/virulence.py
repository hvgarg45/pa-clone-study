"""ABRicate VFDB hits -> virulence genes per functional category, and the exoU/exoS type.

exoU vs exoS is the P. aeruginosa analogue of the template's SCCmec ring: the two T3SS
effectors are near-mutually exclusive and mark the two major population groups.
"""
from __future__ import annotations

import re
from pathlib import Path

import numpy as np
import pandas as pd

from . import paths as P

_VF = re.compile(r"\[(?P<vf>[^\[\]]+?) \((?P<vfid>VF\d+)\) - "
                 r"(?P<cat>[^\[\]]+?) \((?P<vfc>VFC\d+)\)\]")
FIG_CATEGORIES = ["Adherence", "Biofilm", "Immune modulation", "Effector delivery system",
                  "Motility", "Exotoxin"]


def category_of(product) -> str | float:
    m = _VF.search(str(product))
    return m.group("cat") if m else np.nan


def read_abricate(path: Path, gid: str) -> pd.DataFrame:
    d = pd.read_csv(path, sep="\t", dtype=str)
    out = pd.DataFrame({"genome_id": gid, "gene": d["GENE"],
                        "cov": pd.to_numeric(d["%COVERAGE"]),
                        "ident": pd.to_numeric(d["%IDENTITY"]), "product": d["PRODUCT"],
                        "contig": d["SEQUENCE"]})
    return out


def load_layer(tool: str, ids, strict: bool = True):
    frames, missing = [], []
    for g in ids:
        f = P.screen_file(tool, g, P.SCREEN_DIR[tool])
        if f.is_file() and f.stat().st_size > 0:
            frames.append(read_abricate(f, g))
        else:
            missing.append(g)
    if missing and strict:
        raise RuntimeError(f"{len(missing)} genomes have no {tool} output, e.g. {missing[:3]}")
    cols = ["genome_id", "gene", "cov", "ident", "product"]
    df = pd.concat(frames, ignore_index=True) if frames else pd.DataFrame(columns=cols)
    return df, missing


def total_counts(vf: pd.DataFrame, ids) -> pd.Series:
    """Distinct VFDB genes per genome, categorised or not (template Fig. 2A)."""
    ids = [str(i) for i in ids]
    return (vf.drop_duplicates(["genome_id", "gene"]).groupby("genome_id").size()
              .reindex(ids, fill_value=0).astype(int).rename("vf_total"))


def category_counts(vf: pd.DataFrame, ids) -> pd.DataFrame:
    ids = list(ids)
    d = vf.assign(category=vf["product"].map(category_of)).dropna(subset=["category"])
    d = d.drop_duplicates(["genome_id", "gene"])
    m = pd.crosstab(d.genome_id, d.category) if len(d) else pd.DataFrame()
    return m.reindex(index=ids, fill_value=0).fillna(0).astype(int).rename_axis("genome_id")


def exo_type(genes) -> str:
    s, u = "exoS" in genes, "exoU" in genes
    return "both" if s and u else "exoS" if s else "exoU" if u else "neither"
