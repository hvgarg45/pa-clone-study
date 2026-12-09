from pathlib import Path

import pytest

from pipeline.clones import mobile as M

FIXTURE = Path(__file__).parent / "fixtures" / "integron_example.summary"


def test_summary_counts_by_integron_type(tmp_path):
    f = tmp_path / "x.summary"
    f.write_text("# integron_finder 2.0.5\n"
                 "ID_replicon\tID_integron\tcomplete\tIn0\tCALIN\ttopology\tsize\n"
                 "c1\tintegron_01\t1\t0\t0\tlin\t1000\n"
                 "c2\tintegron_01\t0\t0\t2\tlin\t900\n")
    assert M.read_integron_summary(f) == {"complete": 1, "In0": 0, "CALIN": 2}


def test_summary_without_integrons_is_all_zero(tmp_path):
    f = tmp_path / "y.summary"
    f.write_text("ID_replicon\tID_integron\tcomplete\tIn0\tCALIN\ttopology\tsize\n")
    assert M.read_integron_summary(f) == {"complete": 0, "In0": 0, "CALIN": 0}


@pytest.mark.skipif(not FIXTURE.exists(), reason="smoke fixture not captured yet")
def test_parser_reads_the_real_integronfinder_output():
    r = M.read_integron_summary(FIXTURE)
    assert set(r) == {"complete", "In0", "CALIN"} and all(v >= 0 for v in r.values())


def test_missing_integron_output_raises(tmp_path, monkeypatch):
    monkeypatch.setitem(M.P.SCREEN_DIR, "integronfinder", tmp_path)
    with pytest.raises(RuntimeError, match="no integronfinder output"):
        M.integrons(["g1"])


def _hits():
    import pandas as pd
    # g1-g4 ST1, g5 other; IncQ2_1 is a low-identity hit, Col_1 a high-identity, low-coverage one
    return pd.DataFrame({
        "genome_id": ["g1", "g2", "g3", "g4", "g1", "g5"],
        "gene": ["IncQ2_1", "IncQ2_1", "IncQ2_1", "IncQ2_1", "Col_1", "IncU_1"],
        "ident": [83.0, 84.0, 82.0, 85.0, 99.0, 98.0],
        "cov": [99.0, 98.0, 100.0, 97.0, 65.0, 100.0],
    })


def test_threshold_table_filters_each_setting():
    import pandas as pd
    clone = pd.Series(["ST1"] * 4 + ["other"], index=[f"g{i}" for i in range(1, 6)])
    t = M.replicon_thresholds(_hits(), clone, {"template": (80, 80), "plasmidfinder_default": (90, 60)},
                              min_carriers=1).set_index("setting")
    assert t.loc["template", ["hits", "genomes", "IncQ2_1"]].tolist() == [5, 5, 4]
    assert t.loc["plasmidfinder_default", ["hits", "genomes", "IncQ2_1"]].tolist() == [2, 2, 0]
    assert t.loc["template", ["min_identity", "min_coverage"]].tolist() == [80, 80]
    assert t.loc["template", "pct_ST1"] == 100.0 and t.loc["plasmidfinder_default", "pct_ST1"] == 25.0
    assert t.loc["template", "pct_genomes"] == 100.0


def test_threshold_table_names_the_band_replicons():
    import pandas as pd
    clone = pd.Series(["ST1"] * 4 + ["other"], index=[f"g{i}" for i in range(1, 6)])
    t = M.replicon_thresholds(_hits(), clone, {"template": (80, 80), "plasmidfinder_default": (90, 60)},
                              min_carriers=1).set_index("setting")
    # 5-95% of the 5 genomes: IncQ2_1 (80%) and IncU_1 (20%) in band under 80/80
    assert t.loc["template", "band_replicons"] == "IncQ2_1;IncU_1"
    assert t.loc["template", "n_band"] == 2
    assert t.loc["plasmidfinder_default", "band_replicons"] == "Col_1;IncU_1"


def test_missing_threshold_run_output_raises(tmp_path, monkeypatch):
    monkeypatch.setattr(M.P, "PF_THRESHOLD_DIR", tmp_path)
    with pytest.raises(RuntimeError, match="no PlasmidFinder threshold-run output"):
        M.threshold_hits(["g1"])
