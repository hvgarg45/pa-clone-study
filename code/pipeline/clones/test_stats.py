import numpy as np
import pandas as pd
import pytest

from pipeline.clones import stats as S


@pytest.mark.parametrize("x,y,want", [
    ([1, 2, 3], [1, 2, 3], 0.0), ([4, 5], [1, 2], 1.0), ([1, 2], [4, 5], -1.0),
    ([1, 2, 3], [2], 0.0), ([1, 1, 2], [1], 1 / 3)])
def test_cliffs_delta(x, y, want):
    assert S.cliffs_delta(x, y) == pytest.approx(want)


def test_epsilon_squared():
    assert S.epsilon_squared(10.0, 11) == pytest.approx(1.0)


def test_bh_matches_hand_computation_and_keeps_nan():
    q = S.bh([0.01, 0.04, 0.03, np.nan])
    assert q[:3] == pytest.approx([0.03, 0.04, 0.04]) and np.isnan(q[3])


def test_bootstrap_ci_brackets_the_point_estimate():
    rng = np.random.default_rng(0)
    x, y = rng.normal(5, 1, 200), rng.normal(3, 1, 300)
    d, lo, hi = S.boot_median_diff(x, y)
    assert lo < d < hi and 1.5 < d < 2.5


def test_one_vs_rest_and_kruskal_shapes():
    df = pd.DataFrame({"clone": ["A"] * 30 + ["B"] * 30 + ["other"] * 30,
                       "v": list(range(30)) + list(range(10, 40)) + list(range(5, 35))})
    t = S.one_vs_rest(df, "v", groups=["A", "B"])
    assert list(t.clone) == ["A", "B"] and set(t.columns) >= {"cliffs_delta", "ci_lo", "p"}
    assert "q" not in t.columns
    k = S.kruskal_clones(df, "v", groups=["A", "B"])
    assert k["n"] == 60 and 0 <= k["epsilon_sq"] <= 1
