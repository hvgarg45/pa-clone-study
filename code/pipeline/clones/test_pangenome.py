import numpy as np
import pandas as pd
import pytest

from pipeline.clones import cohort as K
from pipeline.clones import pangenome as G


def _rtab(x):
    x = np.asarray(x)
    return pd.DataFrame(x.T, index=[f"gene{i}" for i in range(x.shape[1])],
                        columns=[f"g{j}" for j in range(x.shape[0])])


def test_identical_genomes_are_closed_and_not_fluid():
    r = _rtab(np.ones((10, 50), int))
    assert G.fluidity(r) == pytest.approx(0.0) and G.heaps_gamma(r) == pytest.approx(0.0)


def test_disjoint_genomes_are_fully_fluid_and_open():
    x = np.kron(np.eye(10, dtype=int), np.ones((1, 10), int))   # 10 genomes, 10 private genes each
    r = _rtab(x)
    assert G.fluidity(r) == pytest.approx(1.0) and G.heaps_gamma(r) == pytest.approx(1.0)


def test_subsample_is_1400_capped_and_deterministic():
    coh = K.load_cohort()
    s = G.select_subsample(coh)
    assert len(s) == 1400 and s.genome_id.is_unique
    assert s[s.clone != "other"].clone.value_counts().eq(100).all()
    bg = s[s.clone == "other"]
    assert len(bg) == 200 and bg.st.is_unique
    assert G.select_subsample(coh).genome_id.tolist() == s.genome_id.tolist()
