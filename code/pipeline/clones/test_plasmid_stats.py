import pandas as pd
import pytest

from pipeline.clones import plasmid_stats as PS

SETTINGS = {"template": (80, 80), "plasmidfinder_default": (90, 60)}


def test_wilson_known_value():
    lo, hi = PS.wilson(5, 10)
    assert (round(lo, 4), round(hi, 4)) == (0.2366, 0.7634)
    assert all(pd.isna(x) for x in PS.wilson(0, 0))


def _clone():
    return pd.Series({"g1": "ST235", "g2": "ST235", "g3": "other", "g4": "other"}, name="clone")


def _plasmids():
    return pd.DataFrame({"genome_id": ["g1", "g1", "g3"], "cluster_id": ["AE985", "AF876", "AE985"],
                         "n_contigs": [2, 1, 1], "bp": [5000, 1500, 3000],
                         "mobility": ["mobilizable", "conjugative", "non-mobilizable"],
                         "rep_types": [["IncP"], [], ["IncP"]], "relaxase_types": [["MOBP"], [], []]})


def test_carriage_counts_zero_plasmid_genomes():
    raw = pd.Series({"g1": 2, "g2": 0, "g3": 1, "g4": 0})
    filt = pd.Series({"g1": 1, "g2": 0, "g3": 0, "g4": 0})
    t = PS.carriage_by_clone(raw, filt, _plasmids(), _clone())
    assert t.loc["ST235", "n"] == 2 and t.loc["ST235", "pct_any"] == 50.0
    assert t.loc["other", "pct_any_f"] == 0.0 and t.loc["ST235", "mean_plasmids"] == 1.0
    assert t.loc["ST235", "pct_conjugative"] == 50.0 and t.loc["all", "n"] == 4
    assert t.loc["ST235", "lo"] < 50 < t.loc["ST235", "hi"]


def _contigs():
    return pd.DataFrame({"genome_id": ["g1", "g1", "g1", "g3", "g3"],
                         "contig": ["a", "b", "c", "d", "e"],
                         "molecule_type": ["plasmid", "plasmid", "plasmid", "plasmid", "chromosome"],
                         "cluster_id": ["AE985", "AE985", "AF876", "AE985", "-"],
                         "molecule_type_f": ["chromosome", "plasmid", "plasmid", "chromosome", "chromosome"],
                         "cluster_id_f": ["-", "AE985", "AF876", "-", "-"]})


def _pf():
    return pd.DataFrame({"genome_id": ["g1", "g3", "g3"], "contig": ["c", "e", "d"],
                         "gene": ["IncP-6_1", "IncQ2_1", "ColRNAI_1"],
                         "ident": [99.0, 81.0, 95.0], "cov": [100.0, 100.0, 70.0]})


def test_cluster_by_clone_masked_frac():
    t = PS.cluster_by_clone(_plasmids(), _contigs(), _pf(), _clone(), top=2).set_index("cluster_id")
    assert t.index.tolist() == ["AE985", "AF876"]                 # by genome count
    assert t.loc["AE985", "masked_frac"] == pytest.approx(2 / 3)
    assert t.loc["AE985", "pct_ST235"] == 50.0 and t.loc["AE985", "rep"] == "IncP"
    assert t.loc["AF876", "pct_pf80"] == 100.0 and t.loc["AE985", "pct_pf80"] == 0.0


def _loc():
    return pd.DataFrame({"genome_id": ["g1", "g1", "g1", "g3", "g3"],
                         "family": ["blaKPC", "sul", "blaKPC", "sul", "aac"],
                         "molecule_type": ["plasmid", "plasmid", "chromosome", "chromosome", "plasmid"],
                         "cluster_id": ["AE985", "AF876", "-", "-", "AE985"],
                         "molecule_type_f": ["plasmid", "plasmid", "chromosome", "chromosome", "chromosome"],
                         "cluster_id_f": ["AE985", "AF876", "-", "-", "-"]})


def test_amr_by_family_min_n():
    t = PS.amr_by_family(_loc(), min_n=2).set_index("family")
    assert set(t.index) == {"blaKPC", "sul"}
    assert t.loc["blaKPC", "pct_plasmid"] == 50.0 and t.loc["sul", "pct_plasmid_f"] == 50.0


def test_pair_same_plasmid_requires_shared_cluster():
    pairs = pd.DataFrame({"gene_a": ["blaKPC", "aac"], "gene_b": ["sul", "sul"],
                          "class": ["co-transfer", "exclusion"]})
    t = PS.pair_same_plasmid(_loc(), pairs)
    assert len(t) == 1                                            # exclusion is dropped
    r = t.iloc[0]
    assert r.n_both == 1 and r.n_same == 0                        # g1: AE985 vs AF876


def test_pf_fate_counts_incq2_separately():
    t = PS.pf_fate(_pf(), _contigs(), {"loose": (80, 60)}).iloc[0]
    assert (t.n, t.on_plasmid, t.incq2_on_chromosome, t.other_on_chromosome) == (3, 2, 1, 0)


def test_pf_detection_kpc_group():
    t = PS.pf_detection(_pf(), _plasmids(), _contigs(), _loc(), ["AE985"], {"loose": (80, 60)})
    t = t.set_index("group")
    assert t.loc["all", "n"] == 3 and t.loc["all", "detected"] == 2   # g1 AF876, g3 AE985
    assert t.loc["blaKPC-carrying", "n"] == 1 and t.loc["blaKPC-carrying", "detected"] == 0
    assert t.loc["AE985", "n"] == 2 and t.loc["AE985", "detected"] == 1


def test_pf_by_clone():
    t = PS.pf_by_clone(_pf(), _plasmids(), _clone(), SETTINGS)
    assert t.loc["ST235", "pct_pf_template"] == 50.0 and t.loc["other", "pct_pf_template"] == 50.0
    assert t.loc["ST235", "pct_mob_typed"] == 50.0


def test_agreement_reports_observed_with_kappa():
    r = PS.agreement(pd.Series([1, 1, 0, 0]), pd.Series([1, 0, 0, 0]))
    assert r["p_obs"] == 0.75 and r["kappa"] == pytest.approx(0.5) and r["prev_b"] == 0.25


def test_truth_recovery_bp():
    t = pd.DataFrame({"genome_id": ["c1"] * 4,
                      "contig_id": ["NZ_1.1 X chromosome, complete genome", "NZ_2.1 X plasmid pA, complete sequence",
                                    "NZ_3.1 X plasmid pB, complete sequence", "NZ_4.1 X plasmid unnamed2"],
                      "size": [6000, 100, 50, 10],
                      "I_type": ["chromosome", "plasmid", "plasmid", "chromosome"],
                      "G_type": ["chromosome", "chromosome", "plasmid", "chromosome"]})
    r = PS.truth_recovery(t).iloc[0]
    assert (r.annotated_bp, r.raw_bp, r.g_bp, r.n_annotated) == (160, 150, 50, 3)
    assert r.chrom_called_plasmid_bp_raw == 0


def test_amr_by_family_reports_filtered_ci_and_counts():
    loc = pd.DataFrame({"family": ["blaKPC"] * 10, "molecule_type": ["plasmid"] * 7 + ["chromosome"] * 3,
                        "molecule_type_f": ["plasmid"] * 2 + ["chromosome"] * 8})
    r = PS.amr_by_family(loc).iloc[0]
    assert (r.n_plasmid, r.n_plasmid_f) == (7, 2) and r.pct_plasmid_f == 20.0
    assert r.lo_f < 20.0 < r.hi_f
