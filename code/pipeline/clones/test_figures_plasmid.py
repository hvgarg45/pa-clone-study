import os
import re
from pathlib import Path

import numpy as np
import pytest

from pipeline.clones import paths as P

DEV = os.environ.get("CLONES_PLASMID_DEV")          # dev: a scratch dir holding the plasmid CSVs
pytestmark = pytest.mark.skipif(
    not DEV and not (P.tables_dir() / "mob_carriage_by_clone.csv").exists(),
    reason="plasmid tables not built (Task 7) and no CLONES_PLASMID_DEV")


@pytest.fixture(scope="module")
def built(tmp_path_factory):
    from pipeline.clones import figures_plasmid as FP
    mp = pytest.MonkeyPatch()
    if DEV:
        mp.setattr(P, "tables_dir", lambda: Path(DEV))
        mp.setattr(P, "fig_dir", lambda: tmp_path_factory.mktemp("figs"))
    outs = FP.build()
    yield FP, outs
    mp.undo()


def test_every_plasmid_panel_written(built):
    FP, outs = built
    assert all(o.exists() for o in outs)
    got = {re.match(r"(C\d)_[a-z_]+?_([A-D])_", o.name).groups() for o in outs}   # C6_amr_location_A_slug.png
    want = ({("C5", L) for L in "ABCD"} | {("C6", L) for L in "ABC"} | {("C7", "B"), ("C7", "C")}
            | {("C8", L) for L in "ABC"})
    assert want <= got


def test_c5a_two_bars_per_clone(built):
    FP, _ = built
    ax = FP.LAST_FIG["plasmid"][0].axes[0]
    bars = [p for c in ax.containers if hasattr(c, "patches") for p in c.patches]
    assert len(bars) == 2 * len(FP.ORDER)


def test_c6a_bars_match_families(built):
    FP, _ = built
    from pipeline.clones.figures import _read
    fam = FP.shown_families(_read("amr_location_by_family.csv"))
    assert len(fam) == min(FP.SHOWN_FAMILIES, len(_read("amr_location_by_family.csv")))
    ax = FP.LAST_FIG["plasmid"][4].axes[0]
    labels = [t.get_text().rsplit(" (n=", 1)[0] for t in ax.get_yticklabels()]
    assert labels == list(fam.family)


def test_c8b_stacks_sum_to_hits(built):
    FP, _ = built
    from pipeline.clones.figures import _read
    fate = _read("pf_fate.csv")
    ax = FP.LAST_FIG["plasmid"][-2].axes[0]
    tops = {}
    for c in ax.containers:
        for i, r in enumerate(c.patches):
            tops[i] = max(tops.get(i, 0), r.get_y() + r.get_height())
    assert np.allclose([tops[i] for i in range(len(fate))], fate.n)


def test_c6a_pairs_raw_and_g_bars(built):
    FP, _ = built
    ax = FP.LAST_FIG["plasmid"][4].axes[0]
    bars = [p for c in ax.containers if hasattr(c, "patches") for p in c.patches]
    assert len(bars) == 2 * len(ax.get_yticklabels())


def test_no_hatching_and_g_legend_label(built):
    FP, _ = built
    for i in (0, 4):                                    # C5A, C6A
        ax = FP.LAST_FIG["plasmid"][i].axes[0]
        assert not any(p.get_hatch() for p in ax.patches)
        assert "with chromosome filter (-g)" in [t.get_text() for t in ax.get_legend().get_texts()]
