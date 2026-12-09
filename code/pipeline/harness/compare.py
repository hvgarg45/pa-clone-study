"""Prove that a comparison differs in exactly one intended variable.

Several of this project's defects were conflations rather than errors -- the numbers
were computed correctly, but two things had moved at once, so the difference between
them measured nothing:

  * the stpool c1fix comparison   -- folds AND weights differed (OQ-61)
  * the random-CV comparator      -- fold structure AND weighting differed (OQ-64)
  * phase_d2 on the v2 matrix     -- force-include AND the MECH block would have
                                     differed, had it been run unchanged

Each is caught here mechanically, by declaring the intended variable up front and
hashing everything else. The declaration is the point: a comparison whose variable
cannot be named in advance is not an experiment.

LIMITATION -- read this before trusting it alone.

This module catches "more things differed than I declared". It does NOT catch the
inverse: something that stayed the SAME when it should have changed. OQ-61 was the
inverse failure -- the stpool run reused st's weights, so the weights hash *matched*
across the two runs, which to this module looks like a properly controlled comparison.

The inverse case is covered by config.assert_weights_match_folds(), which binds a
weights directory to the SHA-256 of the fold file it was built from. The two checks
are complementary and neither replaces the other:

    compare.assert_one_variable    -- nothing undeclared may differ
    config.assert_weights_match_folds -- fold-derived inputs MUST track their folds
"""
from __future__ import annotations

# Run settings that must match for two runs to be comparable at all. These are not
# inputs (they have no file hash), so they are checked separately.
#
# include_mech is here because of a real blind spot: steps 2 and 3 read the SAME
# combined_features.pkl and differ only in a runtime flag selecting which columns to
# use. Their input hashes are therefore identical, so without this the harness would
# call them "identical" and could not police the single most important comparison in
# the plan -- the one that attributes the v2 gain.
_INVARIANT_SETTINGS = ("seed", "optuna_trials", "cv_scheme", "include_mech")


def assert_one_variable(manifest_a: dict, manifest_b: dict,
                        may_differ: set[str]) -> list[str]:
    """Return the inputs that differed; raise if any undeclared one did.

    `may_differ` names the intended variable(s) under test -- keys of the manifests'
    `inputs` dict, or any of _INVARIANT_SETTINGS when the setting itself is the thing
    being varied.
    """
    ia, ib = manifest_a.get("inputs", {}), manifest_b.get("inputs", {})
    only_a, only_b = set(ia) - set(ib), set(ib) - set(ia)
    assert not (only_a or only_b), (
        f"[comparability] the two runs declare different inputs "
        f"(only in A: {sorted(only_a)}; only in B: {sorted(only_b)}) -- they are "
        f"not comparable at all")

    differed = sorted(k for k in ia if ia[k] != ib[k])
    undeclared = sorted(set(differed) - may_differ)
    assert not undeclared, (
        f"[comparability] {len(undeclared)} input(s) differ that were NOT declared: "
        f"{undeclared}. Declared variable(s): {sorted(may_differ) or 'none'}. "
        f"A comparison differing in more than one thing measures nothing.")

    for key in _INVARIANT_SETTINGS:
        if key in may_differ:
            continue
        va, vb = manifest_a.get(key), manifest_b.get(key)
        assert va == vb, (
            f"[comparability] {key} differs between runs ({va!r} vs {vb!r}) and was "
            f"not declared as the variable under test")
    return differed
