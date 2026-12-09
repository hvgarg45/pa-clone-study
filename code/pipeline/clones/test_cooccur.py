import math

import numpy as np
import pandas as pd
import pytest

from pipeline.clones import cooccur as C


def _block(n11, n10, n01, n00):
    a = [1] * n11 + [1] * n10 + [0] * n01 + [0] * n00
    b = [1] * n11 + [0] * n10 + [1] * n01 + [0] * n00
    return a, b


def _data(blocks):
    a, b, s = [], [], []
    for k, blk in enumerate(blocks):
        x, y = _block(*blk)
        a += x; b += y; s += [f"ST{k}"] * len(x)
    return np.array(a), np.array(b), np.array(s)


def _classify(blocks):
    a, b, s = _data(blocks)
    fam = pd.DataFrame({"g1": a, "g2": b})
    return C.run(fam, s).iloc[0]


def test_shared_ancestry_is_clonal_not_cotransfer():
    # independent within every stratum (OR exactly 1), prevalence differs between strata
    r = _classify([(64, 16, 16, 4), (1, 9, 9, 81), (1, 9, 9, 81), (1, 9, 9, 81)])
    assert r.or_crude > 3 and r.p_crude < 1e-6
    assert r.cmh_lo < 1 < r.cmh_hi
    assert r["class"] == "clonal"


def test_linkage_within_strata_is_cotransfer():
    r = _classify([(28, 2, 2, 68)] * 3)
    assert r.cmh_lo > 1 and r["class"] == "co-transfer"


def test_avoidance_within_strata_is_exclusion():
    r = _classify([(0, 30, 30, 40)] * 3)
    assert r.cmh_hi < 1 and r["class"] == "exclusion"


def test_one_varying_stratum_is_untestable():
    r = _classify([(28, 2, 2, 68), (0, 0, 0, 100)])
    assert r.n_testable_strata == 1 and r["class"] == "untestable"


def test_genes_constant_in_every_stratum_do_not_crash():
    a, b, s = _data([(50, 0, 0, 0), (0, 0, 0, 50)])
    r = C.pair_stats(a, b, s)
    assert r["n_informative_strata"] == 0 and np.isnan(r["or_cmh"])


def test_candidates_use_the_prevalence_band_and_carrier_floor():
    fam = pd.DataFrame({"rare": [1] * 20 + [0] * 980, "ok": [1] * 100 + [0] * 900,
                        "universal": [1] * 990 + [0] * 10})
    assert C.candidates(fam) == ["ok"]


def _hand(n11, n10, n01, n00):
    a = np.r_[np.ones(n11 + n10), np.zeros(n01 + n00)].astype(bool)
    b = np.r_[np.ones(n11), np.zeros(n10), np.ones(n01), np.zeros(n00)].astype(bool)
    return a, b, np.zeros(len(a))


def test_bdps_equals_prevalence_ratio():
    rng = np.random.default_rng(0)
    a, b = rng.random(200) < 0.3, rng.random(200) < 0.45
    r = C.pair_stats(a, b, np.zeros(200))
    assert r["bdps"] == pytest.approx(a.mean() / b.mean())


def test_fold_change_hand_table():
    r = C.pair_stats(*_hand(10, 10, 5, 75))
    assert r["rr_a_given_b"] == pytest.approx((10 / 15) / (10 / 85))
    assert r["rr"] == pytest.approx((10 / 20) / (5 / 80))
    assert r["fold_change"] == pytest.approx(r["rr_a_given_b"] / r["rr"])


def test_zero_cooccurrence_gives_nan_not_error():
    r = C.pair_stats(*_hand(0, 10, 5, 85))
    assert math.isnan(r["bdps"])


# ---- Task 12: gene x replicon (template Supplementary Fig. 3B) -----------------------------
def _cross_inputs(n: int = 400):
    rng = np.random.default_rng(0)
    st = np.array([f"ST{i % 4}" for i in range(n)])
    g1 = (rng.random(n) < 0.5).astype(int)
    genes = pd.DataFrame({"g1": g1, "g_rare": (np.arange(n) < 4).astype(int),
                          "g2": (rng.random(n) < 0.3).astype(int)})
    reps = pd.DataFrame({"r_with_g1": g1, "r_core": (np.arange(n) >= 2).astype(int),
                         "r_rand": (rng.random(n) < 0.2).astype(int)})
    return genes, reps, st


def test_cross_keeps_only_in_band_genes_and_replicons():
    genes, reps, st = _cross_inputs()
    r = C.cross(genes, reps, st)
    assert sorted(set(r.gene)) == ["g1", "g2"]                  # g_rare is 1%: out
    assert sorted(set(r.replicon)) == ["r_rand", "r_with_g1"]    # r_core is 99.5%: out
    assert len(r) == 2 * 2


def test_cross_template_rule_is_fisher_p_below_0005():
    genes, reps, st = _cross_inputs()
    r = C.cross(genes, reps, st).set_index(["gene", "replicon"])
    assert C.TEMPLATE_P == 0.005
    assert bool(r.loc[("g1", "r_with_g1"), "template_sig"])
    assert (r.template_sig == (r.p_crude < 0.005)).all()
    assert {"or_crude", "or_cmh", "q_crude", "q_cmh", "class"} <= set(r.columns)
