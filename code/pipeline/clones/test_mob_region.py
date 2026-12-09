import pandas as pd
import pytest

from pipeline.clones import mob_region as MR


def test_region_coverage_unions_overlaps():
    assert MR.covered_bp([(1, 100), (50, 150), (300, 310)]) == 161
    assert MR.covered_bp([(150, 50)]) == 101          # minus-strand coordinates
    assert MR.covered_bp([]) == 0


def _contigs():
    return pd.DataFrame({"genome_id": ["g1", "g1", "g2", "g3"], "contig": ["p", "c", "c", "c"],
                         "molecule_type": ["plasmid", "chromosome", "chromosome", "chromosome"],
                         "cluster_id": ["AE985", "-", "-", "-"]})


def _hits(rows):
    return pd.DataFrame(rows, columns=["genome_id", "contig", "qstart", "qend", "pident"])


def test_region_summary_shares_sum_to_one():
    h = _hits([("g1", "p", 1, 80, 99.0), ("g1", "c", 61, 90, 99.0), ("g2", "c", 1, 70, 95.0)])
    s = MR.region_summary(h, _contigs(), qlen=100).set_index("genome_id")
    g1 = s.loc["g1"]
    assert g1.cov_frac == 0.9 and g1.present and g1.called_ae985
    assert g1.bp_on_ae985 == 80 and g1.bp_on_chromosome == 30
    assert abs(g1.share_ae985 + g1.share_chromosome + g1.share_other_plasmid - 1) < 1e-9
    assert s.loc["g2", "share_chromosome"] == 1.0 and not s.loc["g2", "called_ae985"]


def test_region_absent_below_60pct():
    h = _hits([("g2", "c", 1, 59, 99.0)])
    s = MR.region_summary(h, _contigs(), qlen=100).set_index("genome_id")
    assert not s.loc["g2", "present"]
    assert s.loc["g3", "cov_frac"] == 0 and not s.loc["g3", "present"]   # no hits is a row, not missing


def test_extract_query(tmp_path):
    db = tmp_path / "db.fas"
    db.write_text(">A1 x\nAC\nGT\n>CP042268 plasmid\nAAA\nCC\n>B2\nT\n")
    out = MR.extract_query(db, "CP042268", tmp_path / "q.fas")
    assert out.read_text() == ">CP042268\nAAACC\n"
    with pytest.raises(ValueError):
        MR.extract_query(db, "NOPE", tmp_path / "q2.fas")
