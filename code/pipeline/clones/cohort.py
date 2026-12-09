"""The 7,620-genome clone cohort: QC-passed genomes with a resolved MLST v2 ST.

    conda activate base && python3 -c "from pipeline.clones.cohort import load_cohort; print(load_cohort().shape)"
"""
from __future__ import annotations

from pathlib import Path

import numpy as np
import pandas as pd

from . import paths as P

# UN M49 regions for every country present in the cohort (82). Georgia and Turkey are
# Western Asia under M49; Russia is Eastern Europe.
_REGIONS = {
    "Africa": ["Cameroon", "Cote d'Ivoire", "Democratic Republic of the Congo", "Egypt",
               "Ghana", "Kenya", "Morocco", "Nigeria", "Reunion", "Rwanda", "Sierra Leone",
               "South Africa", "Sudan", "Tanzania", "Tunisia", "Uganda"],
    "Asia": ["Afghanistan", "Bangladesh", "China", "Gaza Strip", "Georgia", "Hong Kong",
             "India", "Indonesia", "Iran", "Israel", "Japan", "Jordan", "Kazakhstan",
             "Lebanon", "Malaysia", "Myanmar", "Nepal", "Pakistan", "Philippines",
             "Saudi Arabia", "Singapore", "South Korea", "Taiwan", "Thailand", "Turkey",
             "Viet Nam"],
    "Europe": ["Austria", "Belgium", "Bulgaria", "Croatia", "Czech Republic", "Denmark",
               "Estonia", "France", "Germany", "Greece", "Hungary", "Italy", "Netherlands",
               "Norway", "Poland", "Portugal", "Romania", "Russia", "Serbia", "Slovakia",
               "Spain", "Sweden", "Switzerland", "Ukraine", "United Kingdom"],
    "North America": ["Canada", "Costa Rica", "Mexico", "Panama", "USA"],
    "South America": ["Argentina", "Brazil", "Chile", "Colombia", "Ecuador", "Peru",
                      "Uruguay", "Venezuela"],
    "Oceania": ["Australia", "New Zealand"],
}
CONTINENT = {c: region for region, cs in _REGIONS.items() for c in cs}

PERIODS = [(1950, 1999, "<2000"), (2000, 2009, "2000-09"), (2010, 2014, "2010-14"),
           (2015, 2019, "2015-19"), (2020, 2025, "2020-25")]
MIN_YEAR = 1950


def assembly_index(dirs=P.ASSEMBLY_DIRS) -> dict[str, Path]:
    """genome id -> assembly; the first directory wins for ids present in both."""
    idx: dict[str, Path] = {}
    for d in dirs:
        for f in sorted(Path(d).glob("*.fna")):
            idx.setdefault(f.name[: -len(".fna")], f)
    return idx


def clone_of(st: str) -> str:
    label = f"ST{st}"
    return label if label in P.CLONES else "other"


def period_of(year) -> str | float:
    y = pd.to_numeric(pd.Series([year]), errors="coerce").iloc[0]
    if pd.isna(y) or y < MIN_YEAR:
        return np.nan
    for lo, hi, label in PERIODS:
        if lo <= y <= hi:
            return label
    return np.nan


def load_cohort() -> pd.DataFrame:
    ids = set(P.QC_IDS.read_text().split())
    ml = pd.read_csv(P.MLST, sep="\t", dtype=str)
    ml = ml[(ml.status == "resolved") & ml.genome_id.isin(ids)]
    if not ml.genome_id.is_unique:
        raise RuntimeError("MLST v2 table has duplicate genome ids")
    meta = pd.read_csv(P.META, sep="\t", dtype=str)
    meta = meta.drop_duplicates("genome_id").set_index("genome_id").reindex(ml.genome_id)
    idx = assembly_index()

    df = pd.DataFrame({"genome_id": ml.genome_id.to_numpy(), "st": ml.st.to_numpy()})
    df["clone"] = df.st.map(clone_of)
    df["country"] = meta.isolation_country.to_numpy()
    df["continent"] = df.country.map(CONTINENT)
    year = pd.to_numeric(meta.collection_year, errors="coerce").to_numpy()
    df["year"] = np.where(year >= MIN_YEAR, year, np.nan)
    df["period"] = df.year.map(period_of)
    df["assembly"] = df.genome_id.map(lambda g: str(idx[g]) if g in idx else np.nan)
    pheno = set(pd.read_csv(P.PHENO, dtype=str, usecols=["genome_id"]).genome_id)
    df["has_phenotype"] = df.genome_id.isin(pheno)
    return df.sort_values("genome_id").reset_index(drop=True)
