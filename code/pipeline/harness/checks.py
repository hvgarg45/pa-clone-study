"""Post-run asserts.

assert_no_regression exists because of a specific hazard. phase_d_train resumes via
already_done(), keyed on (drug, model, variant, fold). A resume meant only to ADD
model 6 could, if any input shifted underneath it, rewrite rows that were already
correct -- and nothing in the pipeline would have said so. Bit-identical is the only
safe bar, because "close enough" is how a silent rewrite hides.

assert_sane catches the failed fit that still produces a file: a model that predicts
one constant value for every genome yields an undefined-but-computable AUROC and
looks like a result.
"""
from __future__ import annotations
import numpy as np
import pandas as pd


# Tolerance for "unchanged". NOT a convenience fudge -- it is calibrated to one
# specific, measured artifact.
#
# pandas 3.0.2's default to_csv writes 16 significant digits for float64, but 17 are
# required to round-trip exactly. So a value that is merely READ AND REWRITTEN -- never
# refitted -- can move by one unit in the last place. Step 1 hit exactly this: of
# 31,843 pre-existing rows, one moved by 1.264e-16 relative (6.6e-24 absolute on a
# probability of 5.2e-08).
#
# 1e-12 sits four orders of magnitude above that noise floor and many orders below any
# real change: a genuine refit moves probabilities by 1e-3 or more, never 1e-12. The
# writers now use float_format='%.17g' so new files round-trip exactly; this tolerance
# exists for files written before that fix.
_ULP_RTOL = 1e-12


def assert_no_regression(old: pd.DataFrame, new: pd.DataFrame, keys: list[str],
                         rtol: float = _ULP_RTOL) -> int:
    """Every row present in `old` must survive unchanged in `new`.

    Returns the number of preserved rows so the caller can report it.
    """
    if len(old) == 0:
        return 0
    o = old.set_index(keys).sort_index()
    n = new.set_index(keys).sort_index()

    missing = o.index.difference(n.index)
    assert len(missing) == 0, (
        f"[non-regression] {len(missing)} previously-present rows are missing from the "
        f"new output, e.g. {list(missing[:3])}")

    common = o.index.intersection(n.index)
    lhs = o.loc[common, ["y_true", "y_prob"]].astype(float).to_numpy()
    rhs = n.loc[common, ["y_true", "y_prob"]].astype(float).to_numpy()

    # y_true is a label: it must be EXACTLY equal, no tolerance. If a phenotype moved,
    # the run is invalid regardless of how small the float difference looks.
    label_diff = int((lhs[:, 0] != rhs[:, 0]).sum())
    assert label_diff == 0, (
        f"[non-regression] {label_diff} pre-existing rows have a different y_true. "
        f"The phenotype cannot change between runs; an input moved underneath this one.")

    # y_prob tolerates only the measured CSV round-trip noise (see _ULP_RTOL).
    prob_diff = ~np.isclose(lhs[:, 1], rhs[:, 1], rtol=rtol, atol=0.0, equal_nan=True)
    n_changed = int(prob_diff.sum())
    assert n_changed == 0, (
        f"[non-regression] {n_changed} pre-existing rows changed y_prob by more than "
        f"rtol={rtol:g}. A resume must only ADD rows; rewriting history means an input "
        f"moved underneath it.")
    return int(len(common))


def assert_complete(oof: pd.DataFrame, expected_folds: int = 5) -> pd.Series:
    """Every (drug, model, variant) cell must have all folds."""
    counts = oof.groupby(["drug", "model", "variant"])["fold"].nunique()
    bad = counts[counts != expected_folds]
    assert bad.empty, (
        f"[completeness] {len(bad)} incomplete cells (expected {expected_folds} folds): "
        f"{bad.head(5).to_dict()}")
    return counts


def assert_sane(oof: pd.DataFrame) -> None:
    """Reject outputs that are well-formed but meaningless."""
    assert not oof["y_prob"].isna().any(), "[sanity] NaN in y_prob"
    assert not oof["y_true"].isna().any(), "[sanity] NaN in y_true"
    assert oof["y_prob"].astype(float).between(0.0, 1.0).all(), \
        "[sanity] y_prob outside [0, 1]"
    for cell, g in oof.groupby(["drug", "model", "variant", "fold"]):
        assert g["y_prob"].nunique() > 1, (
            f"[sanity] constant y_prob in {cell} -- the model predicted one value for "
            f"every genome. That is a failed fit, not a result.")
