import numpy as np
import pandas as pd
import pytest

from pipeline.clones import run_analysis as A


def _df():
    return pd.DataFrame({"genome_id": [f"g{i}" for i in range(8)],
                         "st": ["1", "1", "1", "2", "2", "2", "3", "3"],
                         "country": ["A", "A", "B", "A", np.nan, np.nan, "C", "C"],
                         "year": [2010, 2010, 2010, 2011, 2011, 2011, np.nan, np.nan]})


def test_dereplicate_keeps_one_per_st_country_year_with_missing_as_its_own_key():
    d = A.dereplicate(_df())
    # keys: (1,A,2010) (1,B,2010) (2,A,2011) (2,NA,2011) (3,C,NA)
    assert len(d) == 5 and d.genome_id.is_unique


def test_dereplicate_is_deterministic():
    assert A.dereplicate(_df()).genome_id.tolist() == A.dereplicate(_df()).genome_id.tolist()


def test_incomplete_screens_are_refused_outside_partial_mode(monkeypatch):
    monkeypatch.delenv("CLONES_PARTIAL", raising=False)
    monkeypatch.setattr(A.G, "load_calls",
                        lambda ids, strict=True: (_ for _ in ()).throw(
                            RuntimeError("5 genomes have no AMRFinder output")))
    with pytest.raises(RuntimeError, match="no AMRFinder output"):
        A.build()


def _pl_contigs():
    return pd.DataFrame({"genome_id": ["g1", "g1", "g2"], "contig": ["a", "b", "c"], "size": [1, 2, 3],
                         "molecule_type": ["plasmid", "plasmid", "chromosome"],
                         "cluster_id": ["AE985", "AF876", "-"]})


def _pl_mob(clusters):
    return pd.DataFrame({"genome_id": "g1", "plasmid_id": clusters, "cluster_id": clusters,
                         "mobility": "conjugative", "rep_types": [[] for _ in clusters],
                         "relaxase_types": [[] for _ in clusters]})


def test_build_gates_plasmid_counts():
    A._check_plasmids(_pl_contigs(), _pl_mob(["AE985", "AF876"]))          # consistent: passes
    with pytest.raises(AssertionError, match="mobtyper"):
        A._check_plasmids(_pl_contigs(), _pl_mob(["AE985", "AF876", "AA001"]))   # a mobtyper row with no contig


def test_depth_summary_is_per_genome_and_group():
    rel = pd.DataFrame({"genome_id": ["g1"] * 4, "contig": list("abcd"),
                        "group": ["chromosome", "chromosome", "AE985", "AE985"],
                        "rel_depth": [1.0, 1.0, 2.0, 4.0]})
    s = A._depth_summary(rel).set_index(["genome_id", "group"])
    assert s.loc[("g1", "AE985"), "median_rel_depth"] == 3.0 and s.loc[("g1", "AE985"), "n_contigs"] == 2
    assert s.loc[("g1", "AE985"), "q05"] == 2.1 and s.loc[("g1", "chromosome"), "q95"] == 1.0


def test_gtest_summary_rows_flattens_nested_keys():
    s = {"n_genomes": 200, "kpc_location_agree_all": True,
         "random_any_plasmid_pct": {"I": 76.9, "G": 13.1}, "truth": {"called_plasmid_I": 15}}
    t = A._gtest_summary_rows(s).set_index("key").value
    assert t["n_genomes"] == "200" and t["kpc_location_agree_all"] == "True"
    assert t["random_any_plasmid_pct.G"] == "13.1" and t["truth.called_plasmid_I"] == "15"


def test_truth_contigs_labels_each_arm():
    raw = pd.DataFrame({"genome_id": ["t1", "t1"], "contig_id": ["A.1 X plasmid pA", "B.1 X chromosome"],
                        "size": ["100", "6000"], "molecule_type": ["plasmid", "chromosome"]})
    g = pd.DataFrame({"genome_id": ["t1", "t1"], "contig_id": ["A.1 X plasmid pA", "B.1 X chromosome"],
                      "molecule_type": ["chromosome", "chromosome"]})
    ph = pd.DataFrame({"genome_id": ["t1", "t1"], "acc": ["A.1", "B.1"], "masked": ["False", "False"]})
    t = A._truth_contigs(raw, g, ph).set_index("acc")
    assert t.loc["A.1", "I_type"] == "plasmid" and t.loc["A.1", "G_type"] == "chromosome"
    assert t.loc["A.1", "P_type"] == "plasmid" and t.loc["A.1", "size"] == 100
