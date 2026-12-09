import pandas as pd
import pytest

from pipeline.clones import paths as P
from pipeline.clones.report import tables as T

RES = P.OUT


def test_every_table_builds():
    for tid, fn in T.TABLES.items():
        df = fn(RES)
        assert isinstance(df, pd.DataFrame) and len(df) > 0, tid


def test_tables_match_files():
    c = T.TABLES["cooc_classes"](RES).set_index("class")
    assert c.loc[["co-transfer", "clonal", "exclusion", "none"], "pairs"].tolist() == ["50", "13", "2", "1"]
    b = T.TABLES["burden_ovr"](RES).set_index("clone")
    assert len(b) == 12 and b.at["ST233", "Cliff's δ"] == "0.68"


def test_regain_vs_cmh_crosstab():
    t = T.TABLES["regain_vs_cmh"](RES).set_index("CMH class")
    assert t.loc["clonal", ["pairs", "ReGAIN arc", "no arc"]].tolist() == ["13", "10", "3"]
    assert t.loc["co-transfer", ["pairs", "ReGAIN arc", "no arc"]].tolist() == ["50", "34", "16"]


def test_focal_matches_writeup():
    f = T.TABLES["focal"](RES).set_index("clone")
    assert f.at["ST235", "CARD profiles"] == "294"
    assert f.at["ST235", "own top-30 cover (%)"] == "47.4"
    assert f.at["ST244", "own top-30 cover (%)"] == "85.7"


def test_screens_reads_versions():
    s = T.TABLES["screens"](RES)
    txt = s.to_csv()
    assert "1.2.0" in txt and "4.2.7" in txt and "2026-08-07.1" in txt and "6,052" in txt


def test_to_pipe_keeps_names():
    df = pd.DataFrame({"gene A": ["aph(3'')-Ib", "IncQ2_1"], "x": ["1", "2"]})
    s = T.to_pipe(df)
    assert "aph(3'')-Ib" in s and "IncQ2_1" in s
    assert s.splitlines()[1].startswith("|")
