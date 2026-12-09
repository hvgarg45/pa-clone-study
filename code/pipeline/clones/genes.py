"""AMRFinderPlus calls -> acquired resistance gene families per genome.

Two P. aeruginosa traps from the feasibility probe are handled here:
  * the intrinsic resistome (PDC, OXA-50 family, Mex efflux, APH(3')-IIb, CatB7, FosA) is
    excluded by NAME, because AMRFinder's Scope column is a DB partition, not intrinsic vs
    acquired, and OXA-50-family alleles such as OXA-395/OXA-396 carry unrelated numbers;
  * allele fragmentation (OQ-40) is undone by the family rule below.
Point mutations (Subtype POINT*) are not genes and never enter a count here.
"""
from __future__ import annotations

import re
from pathlib import Path

import pandas as pd

from . import paths as P

INTRINSIC_SYMBOLS = {"aph(3')-IIb", "catB7", "fosA"}
_OXA50 = re.compile(r"\bOXA-50\b")
_FAMILY = re.compile(r"(\S+) family")
_ALLELE = re.compile(r"-\d+[A-Za-z]*$")
COLS = {"Contig id": "contig", "Element symbol": "symbol", "Element name": "name", "Type": "type",
        "Subtype": "subtype", "Class": "cls", "Subclass": "subclass", "Method": "method"}


def is_intrinsic(symbol, name, cls) -> bool:
    s, n = str(symbol), str(name)
    return (s.startswith("blaPDC") or bool(_OXA50.search(n)) or str(cls) == "EFFLUX"
            or s in INTRINSIC_SYMBOLS)


def family_of(symbol, name) -> str:
    s = str(symbol)
    m = _FAMILY.search(str(name))
    if m:
        return ("bla" + m.group(1)) if s.startswith("bla") else m.group(1)
    if s.startswith("blaOXA"):
        return s                      # OXA numbering is not a family; OXA-N names its own
    if s.startswith("bla"):
        return _ALLELE.sub("", s)     # blaVIM-2 -> blaVIM, blaCTX-M-15 -> blaCTX-M
    return s


def read_amrfinder(path: Path, gid: str) -> pd.DataFrame:
    d = pd.read_csv(path, sep="\t", dtype=str, usecols=list(COLS)).rename(columns=COLS)
    d.insert(0, "genome_id", gid)
    return d


def db_version(d: Path) -> str:
    return (Path(d) / "DB_VERSION.txt").read_text().splitlines()[0].strip()


def load_calls(ids, dirs=(P.AMRF_AUDITED, P.AMRF_COHORT), strict: bool = True):
    versions = {str(d): db_version(d) for d in dirs if (Path(d) / "DB_VERSION.txt").exists()}
    if len(set(versions.values())) > 1:
        raise RuntimeError(f"AMRFinder DB versions differ: {versions}")
    frames, missing = [], []
    for g in ids:
        for d in dirs:
            f = P.screen_file("amrfinder", g, d)
            if f.is_file() and f.stat().st_size > 0:
                frames.append(read_amrfinder(f, g))
                break
        else:
            missing.append(g)
    if missing and strict:
        raise RuntimeError(f"{len(missing)} genomes have no AMRFinder output, e.g. {missing[:3]}")
    calls = (pd.concat(frames, ignore_index=True) if frames
             else pd.DataFrame(columns=["genome_id", *COLS.values()]))
    calls["intrinsic"] = [is_intrinsic(s, n, c)
                          for s, n, c in zip(calls.symbol, calls["name"], calls.cls)]
    calls["family"] = [family_of(s, n) for s, n in zip(calls.symbol, calls["name"])]
    return calls, missing


def acquired(calls: pd.DataFrame) -> pd.DataFrame:
    return calls[(calls.subtype == "AMR") & ~calls.intrinsic.astype(bool)]


def family_matrix(acq: pd.DataFrame, ids, level: str = "family") -> pd.DataFrame:
    ids = list(ids)
    if acq.empty:
        return pd.DataFrame(index=pd.Index(ids, name="genome_id"))
    m = pd.crosstab(acq.genome_id, acq[level]).clip(upper=1)
    return m.reindex(ids, fill_value=0).rename_axis("genome_id").astype(int)
