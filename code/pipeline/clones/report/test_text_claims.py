"""Regression tests for the final review's findings on the report text and poster.

Each test reproduces one finding: a phrase the data do not support, or a word-form result
that must be checked against the files on every build (claims.check)."""
import re

import pytest

from pipeline.clones import paths as P
from pipeline.clones.report import claims, values

TEXT = P.REPO / "reports/clone_study/text"
POSTER = P.REPO / "reports/clone_study/poster/poster.tex.in"


def _all_text() -> str:
    return "\n".join(f.read_text(encoding="utf-8") for f in sorted(TEXT.glob("*.md"))) + \
        "\n" + POSTER.read_text(encoding="utf-8")


@pytest.mark.parametrize("phrase", [
    "not a lineage proxy",                     # Q3 pooled 'other' dominates every testable drug
    "not explained by resistant lineages",
    "six separate lineages",
    "without being told",                      # the exposure map is drug-specific by design
    "multiplies the odds",                     # causal phrasing
    "known to sit adjacent",                   # uncited literature claim
    "complete class 1 integrons",              # IntegronFinder does not classify integrase class
    "presumably because many duplicated genomes come from low-burden",
    "{{regain_arcs_one_intr}} of {{regain_card_arcs}} arcs touch",
    "A third of that network is intrinsic",
    "The two clones with the highest resistance burden, ST235 and ST357",
    "the two highest-resistance clones carry fewer",
])
def test_unsupported_phrases_are_gone(phrase):
    assert phrase not in _all_text()


def test_incq2_shares_are_not_any_replicon_shares():
    """IncQ2_1 prevalence is not the any-replicon share (replicon_pct_*)."""
    for line in _all_text().splitlines():
        if "IncQ2_1" in line or "{{rep_replicon}}" in line:
            assert "replicon_pct_" not in line or "any replicon" in line, line


def test_claims_hold_against_the_files():
    v = values.all_values(P.OUT)
    assert claims.check(v, P.OUT) == []


def test_claims_fail_when_the_data_change(tmp_path):
    import shutil
    import pandas as pd
    dst = tmp_path / "clones"
    shutil.copytree(P.OUT, dst, ignore=shutil.ignore_patterns("*.rds", "partial", "*smoke*"))
    co = pd.read_csv(dst / "cooccurrence.csv")
    co.loc[co["class"] == "exclusion", "class"] = "none"
    co.to_csv(dst / "cooccurrence.csv", index=False)
    v = values.all_values(dst)
    assert any("exclusion" in f for f in claims.check(v, dst))


def test_named_clone_stratum_values():
    v = values.all_values(P.OUT)
    assert v["pl_other_share_MEM"] == "72"
    assert v["pl_other_share_CIP"] == "94"
    assert v["pl_named_strata_MEM"] == "5"
    assert v["pl_stratum_or_MEM_ST235"] == "88.6"
    assert v["regain_arcs_touch_intr"] == "72"


def test_report_uses_slide_renders():
    """Study figures come from the one-panel-per-slide renders, which are legible at page
    width; the paper composites are too small and crowded (the ReGAIN network above all)."""
    from pipeline.clones.report import render
    srcs = []
    for f in sorted(TEXT.glob("*.md")):
        for b in render.parse_blocks(f.read_text(encoding="utf-8")):
            if b["kind"] == "figure" and not b["attrs"]["src"].startswith("@out/"):
                srcs += b["attrs"]["src"].split(",")
    assert srcs and not [s for s in srcs if "/paper/" in s]
    assert all((P.REPO / s).is_file() for s in srcs), [s for s in srcs if not (P.REPO / s).is_file()]
    assert "figures/clones/slide/T3_resistance_F_network.png" in srcs
