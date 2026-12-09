"""Stratified subsample for the iiita pan-genome, and the template's openness statistics.

  fluidity (Kislyuk et al. 2011): mean over genome pairs of unique genes / total genes.
  Heaps' gamma: slope of log mean pan-genome size on log genomes sampled, over random
  orderings; 0 = closed, 1 = every genome adds only new genes.
"""
from __future__ import annotations

from pathlib import Path

import numpy as np
import pandas as pd

from . import paths as P


def select_subsample(coh: pd.DataFrame, per_clone: int = 100, n_background: int = 200,
                     seed: int = P.SEED) -> pd.DataFrame:
    parts = [g.sample(n=min(len(g), per_clone), random_state=seed)
             for _, g in coh[coh.clone != "other"].groupby("clone")]
    other = coh[coh.clone == "other"]
    one_per_st = other.groupby("st").sample(n=1, random_state=seed)
    bg = one_per_st.sample(n=min(n_background, len(one_per_st)), random_state=seed)
    return pd.concat(parts + [bg]).sort_values("genome_id").reset_index(drop=True)


def read_rtab(path: Path) -> pd.DataFrame:
    return pd.read_csv(path, sep="\t", index_col=0)


def fluidity(rtab: pd.DataFrame) -> float:
    x = rtab.to_numpy().astype(bool).T.astype(float)          # genomes x genes
    m = x.sum(axis=1)
    shared = x @ x.T
    tot = m[:, None] + m[None, :]
    iu = np.triu_indices(len(m), 1)
    return float(np.mean((tot - 2 * shared)[iu] / tot[iu]))


def heaps_gamma(rtab: pd.DataFrame, n_perm: int = 100, seed: int = P.SEED) -> float:
    x = rtab.to_numpy().astype(bool).T
    n = x.shape[0]
    rng = np.random.default_rng(seed)
    sizes = np.zeros((n_perm, n))
    for i in range(n_perm):
        seen = np.logical_or.accumulate(x[rng.permutation(n)], axis=0)
        sizes[i] = seen.sum(axis=1)
    gamma, _ = np.polyfit(np.log(np.arange(1, n + 1)), np.log(sizes.mean(axis=0)), 1)
    return float(gamma)
