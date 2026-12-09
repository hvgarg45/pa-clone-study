import numpy as np
import pandas as pd

from pipeline.clones import paths as P
from pipeline.clones import phenolink as L


def test_maps_cover_exactly_the_modelled_drugs():
    drugs = set(pd.read_csv(P.PHENO, dtype=str).drug)
    assert set(L.DRUG_SUBCLASS) == set(L.DRUG_MECH) == drugs == set(L.DRUGS)
    assert L.DRUG_MECH["CZA"] == [] and L.DRUG_MECH["C_T"] == []   # acquired-only, pre-declared


def test_mech_columns_exist_and_ids_are_normalised():
    mech = L.load_mech()
    cols = {c for v in L.DRUG_MECH.values() for c in v}
    assert cols <= set(mech.columns)
    assert not mech.index.str.match(r"^s\d").any()


def test_subclass_tokens():
    assert L.subclass_hits("AMIKACIN/KANAMYCIN/TOBRAMYCIN", "TOB")
    assert not L.subclass_hits("GENTAMICIN", "TOB")
    assert L.subclass_hits("CARBAPENEM", "MEM") and not L.subclass_hits("CARBAPENEM", "ATM")


def test_exposure_refuses_genomes_missing_from_the_mech_matrix():
    mech = pd.DataFrame({"MECH__OprD_loss": [1]}, index=pd.Index(["g1"], name="genome_id"))
    acq = pd.DataFrame(columns=["genome_id", "subclass"])
    try:
        L.exposure("IPM", acq, mech, ["g1", "g2"])
    except RuntimeError as e:
        assert "g2" in str(e)
    else:
        raise AssertionError("missing genome was silently treated as unexposed")


def test_exposure_combines_acquired_and_chromosomal():
    mech = pd.DataFrame({"MECH__OprD_loss": [1, 0, 0]},
                        index=pd.Index(["g1", "g2", "g3"], name="genome_id"))
    acq = pd.DataFrame({"genome_id": ["g2"], "subclass": ["CARBAPENEM"]})
    e = L.exposure("IPM", acq, mech, ["g1", "g2", "g3"])
    assert e.acquired.tolist() == [False, True, False]
    assert e.chromosomal.tolist() == [True, False, False]
    assert e["any"].tolist() == [True, True, False]


def _strata(blocks):
    y, x, s = [], [], []
    for k, (xr, xs, nr, ns) in enumerate(blocks):     # exposed R, exposed S, unexposed R, unexposed S
        y += [1] * xr + [0] * xs + [1] * nr + [0] * ns
        x += [1] * (xr + xs) + [0] * (nr + ns)
        s += [f"ST{k}"] * (xr + xs + nr + ns)
    return np.array(y, bool), np.array(x, bool), np.array(s)


def test_cmh_detects_a_within_clone_effect_and_drops_thin_strata():
    y, x, s = _strata([(18, 2, 4, 16), (15, 5, 5, 15), (3, 0, 2, 40)])   # third: 5 R, excluded
    r = L.cmh(y, x, s)
    assert r["n_strata"] == 2 and r["strata"] == "ST0;ST1"
    assert r["cmh_lo"] > 1


def test_no_eligible_stratum_returns_nan_not_a_crash():
    y, x, s = _strata([(3, 0, 2, 40)])
    r = L.cmh(y, x, s)
    assert r["n_strata"] == 0 and np.isnan(r["or_cmh"])
