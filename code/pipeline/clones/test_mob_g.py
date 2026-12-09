import pandas as pd
import pytest

from pipeline.clones import mob_g as MG


def _contigs(types, clusters, gids=None, contigs=None, sizes=None):
    n = len(types)
    return pd.DataFrame({"genome_id": gids or ["g1"] * n, "contig": contigs or [f"c{i}" for i in range(n)],
                         "size": sizes or [1000] * n, "molecule_type": types, "cluster_id": clusters})


def test_three_arms_joins_raw_posthoc_and_g_per_contig():
    raw = _contigs(["plasmid", "plasmid", "chromosome"], ["AE985", "AA1", "-"])
    g = _contigs(["chromosome", "plasmid", "chromosome"], ["-", "AA1", "-"])
    t = MG.three_arms(raw, {("g1", "c0")}, g).set_index("contig")
    assert t.loc["c0", ["I_type", "P_type", "G_type"]].tolist() == ["plasmid", "chromosome", "chromosome"]
    assert t.loc["c1", ["I_cluster", "P_cluster", "G_cluster"]].tolist() == ["AA1", "AA1", "AA1"]
    assert t.loc["c0", "P_cluster"] == "-"


def test_three_arms_fails_when_a_contig_is_missing_from_one_arm():
    raw = _contigs(["plasmid", "chromosome"], ["AA1", "-"])
    g = _contigs(["plasmid"], ["AA1"])
    with pytest.raises(ValueError, match="contig sets differ"):
        MG.three_arms(raw, set(), g)


def test_per_genome_counts_distinct_clusters_and_classes_with_zero_rows():
    raw = _contigs(["plasmid", "plasmid", "plasmid", "chromosome"], ["AE985", "AE985", "AF876", "-"],
                   gids=["g1", "g1", "g1", "g2"])
    t = MG.three_arms(raw, set(), raw)
    c = MG.per_genome(t, "I", ["g1", "g2", "g3"])
    assert c.loc["g1", ["I_n", "I_AE985", "I_AF876", "I_other"]].tolist() == [2, 1, 1, 0]
    assert c.loc["g2", "I_n"] == 0 and c.loc["g3", "I_n"] == 0


def test_agreement_uses_the_predeclared_criteria_per_stratum():
    g = pd.DataFrame({"P_n": [1, 0, 2, 0], "G_n": [1, 0, 1, 1], "stratum": ["a", "a", "a", "b"]},
                     index=["g1", "g2", "g3", "g4"])
    amr = pd.DataFrame({"genome_id": ["g1", "g3", "g4"], "family": ["blaKPC", "aac", "blaKPC"],
                        "P_type": ["plasmid", "chromosome", "chromosome"],
                        "G_type": ["plasmid", "plasmid", "chromosome"]})
    s = MG.agreement(g, amr)
    assert s["all"]["any_plasmid_agree"] == 0.75 and s["all"]["count_agree"] == 0.5
    assert s["all"]["amr_location_agree"] == pytest.approx(2 / 3)
    assert s["all"]["kpc_location_agree_all"] is True and s["all"]["n_kpc_hits"] == 2
    assert s["a"]["any_plasmid_agree"] == 1.0 and s["b"]["count_agree"] == 0.0
    assert s["all"]["criteria"] == {"any_plasmid_agree": 0.98, "count_agree": 0.95, "amr_location_agree": 0.98}


def test_stratum_marks_filter_db_truth_and_other_genomes():
    s = MG.stratum(["g1", "g2", "g3"], filter_db={"g1"}, truth={"g2"})
    assert s.tolist() == ["closed, in filter database", "closed, held out (truth arm)", "not in filter database"]


def test_carriage_by_clone_reports_all_three_arms_with_wilson():
    g = pd.DataFrame({"I_n": [1, 1, 0, 2], "P_n": [1, 0, 0, 0], "G_n": [0, 0, 0, 1]}, index=["a", "b", "c", "d"])
    clone = pd.Series({"a": "ST235", "b": "ST235", "c": "other", "d": "other"})
    t = MG.carriage_by_clone(g, clone).set_index("clone")
    assert t.loc["ST235", ["n", "pct_I", "pct_P", "pct_G"]].tolist() == [2, 100.0, 50.0, 0.0]
    assert t.loc["all", "pct_G"] == 25.0 and t.loc["all", "lo_G"] < 25.0 < t.loc["all", "hi_G"]


def test_check_counts_binds_filtered_counts_to_g_not_p():
    gen = pd.DataFrame({"n_plasmids": [3, 1], "n_plasmids_f": [1, 0]})
    ok = pd.DataFrame({"I_n": [3, 1], "P_n": [2, 0], "G_n": [1, 0]})    # P differs, G matches
    MG.check_counts(ok, gen)
    with pytest.raises(AssertionError, match="-g counts"):
        MG.check_counts(ok.assign(G_n=[2, 0]), gen)
