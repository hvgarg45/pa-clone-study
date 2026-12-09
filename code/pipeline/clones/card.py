"""ABRicate + CARD layer: the template's resistance-gene source (Costa et al. 2026).

Unlike the AMRFinderPlus layer (genes.py), nothing is excluded or collapsed here: the
template counts every CARD hit, intrinsic genes included, under the name CARD reports.
  * class    one RESISTANCE token -> that class; several -> "multidrug"; none -> "unknown"
  * burden   distinct CARD genes per genome (the template's "total AMR genes per genome")
  * profile  the exact set of CARD genes a genome carries (template Fig. 3A/C)
  * intrinsic  for display only (T3): OXA-50-family alleles (AMRFinder's reference catalogue,
             or CARD's own description incl. "OXA-50-var", or OXA-50 itself), PDC alleles,
             and core genes carried by >95% of genomes. On this cohort 7,615 of 7,620
             genomes carry exactly one OXA-50-family allele (5 carry none, none carries
             two): the single chromosomal locus.
"""
from __future__ import annotations

import re
from pathlib import Path

import pandas as pd

from . import paths as P

COLS = ["genome_id", "gene", "cov", "ident", "resistance"]


def read_card(path: Path, gid: str) -> pd.DataFrame:
    d = pd.read_csv(path, sep="\t", dtype=str, keep_default_na=False)
    return pd.DataFrame({"genome_id": gid, "gene": d["GENE"],
                         "cov": pd.to_numeric(d["%COVERAGE"]),
                         "ident": pd.to_numeric(d["%IDENTITY"]),
                         "resistance": d["RESISTANCE"]}, columns=COLS)


def load_card(ids, strict: bool = True):
    frames, missing = [], []
    for g in ids:
        f = P.screen_file("card", g, P.SCREEN_DIR["card"])
        if f.is_file() and f.stat().st_size > 0:
            frames.append(read_card(f, g))
        else:
            missing.append(g)
    if missing and strict:
        raise RuntimeError(f"{len(missing)} genomes have no card output, e.g. {missing[:3]}")
    df = pd.concat(frames, ignore_index=True) if frames else pd.DataFrame(columns=COLS)
    return df, missing


def gene_matrix(calls: pd.DataFrame, ids) -> pd.DataFrame:
    ids = [str(i) for i in ids]
    d = calls.drop_duplicates(["genome_id", "gene"])
    m = pd.crosstab(d.genome_id, d.gene) if len(d) else pd.DataFrame(index=pd.Index([], name="genome_id"))
    return (m.reindex(index=ids, fill_value=0).fillna(0).clip(upper=1).astype(int)
             .rename_axis("genome_id").rename_axis(None, axis=1))


def gene_class(calls: pd.DataFrame) -> pd.Series:
    def one(s: str) -> str:
        toks = sorted({t.strip().lower() for t in str(s).split(";") if t.strip()})
        return "unknown" if not toks else toks[0] if len(toks) == 1 else "multidrug"
    first = calls.drop_duplicates("gene").set_index("gene")["resistance"]
    return first.map(one).rename("gene_class")


def burden_template(mat: pd.DataFrame) -> pd.Series:
    return mat.sum(axis=1).astype(int).rename("burden_card")


def profiles(mat: pd.DataFrame, clone: pd.Series) -> pd.DataFrame:
    genes = mat.apply(lambda r: ";".join(sorted(mat.columns[r.to_numpy() == 1])), axis=1)
    t = pd.DataFrame({"genes": genes, "clone": clone.reindex(mat.index).to_numpy()})
    counts = t.groupby(["genes", "clone"]).size().unstack(fill_value=0)
    counts = counts.reindex(columns=P.CLONES + ["other"], fill_value=0)
    counts.insert(0, "n", counts.sum(axis=1))
    out = counts.sort_values(["n"], ascending=False, kind="mergesort").reset_index()
    out.insert(0, "profile_id", [f"P{i + 1}" for i in range(len(out))])
    return out


AMRF_CATALOG = P.BW / "phase3_ml/amrfinder_db/ReferenceGeneCatalog.txt"
CARD_SEQS = Path.home() / "miniconda3/envs/abricate/db/card/sequences"
CORE = 0.95
_CARD_OXA50 = re.compile(r"~~~(OXA-\d+)~~~[^~\n]*~~~[^\n]*\bOXA-50(?:-var)? family")


def oxa50_alleles(catalog: Path = AMRF_CATALOG, card_seqs: Path = CARD_SEQS) -> set[str]:
    """CARD-style names (OXA-N) of OXA-50-family alleles. A named allele's family does not
    change between database releases, so the catalogue's version need not match the run's."""
    cat = pd.read_csv(catalog, sep="\t", dtype=str, usecols=["allele", "product_name"])
    fam = {a[3:] for a, prod in zip(cat.allele.fillna(""), cat.product_name.fillna(""))
           if a.startswith("blaOXA-") and "OXA-50 family" in prod}
    fam |= set(_CARD_OXA50.findall(Path(card_seqs).read_text()))
    return fam | {"OXA-50"}


def intrinsic_card(genes, oxa50: set, prev: pd.Series) -> pd.DataFrame:
    def rule(g: str) -> str:
        if g in oxa50:
            return "OXA-50 family"
        if g.startswith("PDC-"):
            return "PDC"
        if prev.get(g, 0.0) > CORE:
            return "core (>95% of genomes)"
        return ""
    r = [rule(g) for g in genes]
    return pd.DataFrame({"gene": list(genes), "intrinsic": [bool(x) for x in r], "rule": r})


def gene_carriage(mat: pd.DataFrame, classes: pd.Series, oxa50: set) -> pd.DataFrame:
    prev = mat.mean()
    t = intrinsic_card(list(mat.columns), oxa50, prev)
    t.insert(1, "gene_class", classes.reindex(mat.columns).fillna("unknown").to_numpy())
    t.insert(2, "n", mat.sum().astype(int).to_numpy())
    t.insert(3, "pct", (100 * prev).round(3).to_numpy())
    return t.sort_values(["n", "gene"], ascending=[False, True], kind="mergesort").reset_index(drop=True)
