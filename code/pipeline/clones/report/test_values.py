import shutil
from pathlib import Path

import pandas as pd
import pytest

from pipeline.clones import paths as P
from pipeline.clones.report import values as V

RES = P.OUT
MANUAL = P.REPO / "reports/clone_study/values_manual.yaml"


@pytest.fixture(scope="module")
def vals():
    return V.compute(RES)


@pytest.mark.parametrize("key,expected", [
    ("cohort_n", "7,620"), ("clone_n_ST235", "633"), ("n_in_clones", "2,811"),
    ("burden_eps2", "0.49"), ("card_eps2", "0.48"),
    ("n_cotransfer", "50"), ("n_clonal", "13"), ("n_exclusion", "2"),
    ("or_cmh_floR2_tetG", "496"), ("vf_immune_delta_ST244", "0.83"),
    ("regain_card_arcs", "116"), ("regain_acq_arcs", "47"), ("regain_clonal_with_arc", "10"),
    ("card_genes", "579"), ("card_intrinsic", "248"), ("derep_n", "3,950"),
])
def test_compute_known_values(vals, key, expected):
    assert vals[key] == expected


def test_regain_cp_vs_observed(vals):
    assert vals["regain_cp_r"] == "0.975"
    assert vals["regain_cp_off_by_0_10"] == "32"


def test_values_follow_the_files(tmp_path):
    dst = tmp_path / "clones"
    shutil.copytree(RES, dst, ignore=shutil.ignore_patterns("*.rds", "partial", "*smoke*"))
    car = pd.read_csv(dst / "carriage_by_clone.csv", dtype={"clone": str})
    car.loc[car.clone == "ST235", "n"] = 600
    car.to_csv(dst / "carriage_by_clone.csv", index=False)
    assert V.compute(dst)["clone_n_ST235"] == "600"


@pytest.mark.parametrize("x,s", [(496.3, "496"), (35.71, "35.7"), (5.221, "5.22"),
                                 (1.0702, "1.07"), (100.0, "100"), (10.04, "10.0")])
def test_fmt_or(x, s):
    assert V.fmt_or(x) == s


def test_fmt_q():
    assert V.fmt_q(1.1e-173) == "1.1 × 10⁻¹⁷³"
    assert V.fmt_q(0.0) == "< 10⁻³⁰⁰"
    assert V.fmt_q(0.024) == "0.024"


def test_manual_values_have_sources():
    raw = V.load_manual_raw(MANUAL)
    assert raw, "manual values file is empty"
    for k, v in raw.items():
        assert str(v.get("value", "")).strip(), k
        assert str(v.get("source", "")).strip(), k


def test_duplicate_key_rejected(tmp_path):
    m = tmp_path / "m.yaml"
    m.write_text("cohort_n:\n  value: '1'\n  source: test\n")
    with pytest.raises(ValueError, match="cohort_n"):
        V.all_values(RES, m)


@pytest.mark.parametrize("key,expected", [
    ("or_crude_blaVIM_floR2", "5.22"), ("or_cmh_blaVIM_floR2", "1.07"), ("card_band_genes", "23"),
])
def test_compute_example_pair_values(vals, key, expected):
    assert vals[key] == expected


@pytest.mark.parametrize("key,expected", [
    ("pheno_n", "1,360"), ("pheno_records", "6,089"), ("pheno_in_cohort", "1,333"),
    ("pheno_not_in_cohort", "27"), ("lab_call_pct", "88.6"), ("checkm_pending_n", "313"),
    ("checkm_done_n", "7,307"), ("cont_n_Europe", "2,769"), ("cont_missing_n", "366"),
    ("year_missing_n", "1,589"), ("period_n_before2000", "119"), ("pct_in_clones", "36.9"),
])
def test_compute_cohort_values(vals, key, expected):
    assert vals[key] == expected


@pytest.mark.parametrize("key,expected", [
    ("burden_med_ST233", "10"), ("burden_ST233_delta", "0.68"), ("derep_ST111_delta", "0.48"),
    ("card_ST235_delta", "0.63"), ("carb_pct_ST463", "83.0"), ("integron_pct_ST111", "52.2"),
    ("vf_eps2_Motility", "0.93"), ("vf_Immunemodulation_ST244_med", "27"),
    ("pair_aph3pp_Ib__aph6_Id_or_cmh", "309"), ("pheno_rows_testable", "21"), ("pheno_rows_sig", "19"),
    ("n_drugs_untestable", "5"), ("card_band_intrinsic", "9"), ("ncard_untestable", "169"),
    ("pl_AMK_acquired_or", "58.2"), ("top10_with_sul1", "8"), ("derep_pairs", "55"), ("derep_same", "50"), ("derep_dropped", "11"), ("derep_clonal_to_cotransfer", "4"), ("derep_dropped_gene", "AAC(6')-Ib"), ("pair_strata_min", "6"), ("pair_strata_max", "29"), ("bd_reject_n", "66"), ("contpct_Asia_ST463", "88.5"), ("other_n_sts", "1,061"),
])
def test_compute_generated_values(vals, key, expected):
    assert vals[key] == expected


def test_gslug_keeps_primes_distinct():
    assert V.gslug("aph(3'')-Ib") != V.gslug("aph(3')-Ib")


@pytest.mark.parametrize("key,expected", [
    ("pheno_or_min", "2.76"), ("pheno_or_max", "58.2"),
    ("derep_pairs", "55"), ("derep_same", "50"), ("derep_dropped", "11"),
    ("derep_clonal_to_cotransfer", "4"), ("derep_dropped_gene", "AAC(6')-Ib"),
    ("pair_strata_min", "6"), ("pair_strata_max", "29"), ("bd_reject_n", "66"),
])
def test_compute_pair_and_phenotype_summaries(vals, key, expected):
    assert vals[key] == expected


@pytest.mark.parametrize("key,expected", [
    ("card_profiles_n", "2,119"), ("card_top30_pct", "40.7"), ("card_top30_common", "48"),
    ("card_top30_vary", "42"), ("card_top30_vary_intrinsic", "28"),
    ("card_intrinsic_oxa50", "87"), ("card_intrinsic_pdc", "112"), ("card_intrinsic_core", "49"),
    ("regain_arcs_acq_acq", "44"), ("regain_arcs_one_intr", "39"), ("regain_arcs_both_intr", "33"),
    ("regain_hub_top", "sul1"), ("regain_hub_top_n", "12"), ("regain_strength_one", "6"),
    ("regain_cotransfer_with_arc", "34"), ("regain_cotransfer_no_arc", "16"), ("regain_noarc_amino", "14"),
    ("rep_card_flagged", "16"), ("rep_card_flagged_intrinsic", "9"), ("rep_card_untestable", "15"),
    ("rep_acq_flagged", "6"), ("rep_acq_cotransfer", "3"), ("rep_replicon", "IncQ2_1"),
    ("rep_qac_or_crude", "0.58"), ("rep_qac_or_cmh", "2.02"), ("rep_qac_ci", "[1.38, 2.96]"),
])
def test_compute_template_layer_values(vals, key, expected):
    assert vals[key] == expected


@pytest.mark.parametrize("key,expected", [
    ("pf_def_identity", "90"), ("pf_def_coverage", "60"),
    ("pf_hits_template", "765"), ("pf_hits_default", "186"),
    ("pf_incq2_template", "483"), ("pf_incq2_default", "1"), ("pf_band_default", "0"),
    ("pf_pct_genomes_template", "8.7"), ("pf_pct_genomes_default", "1.7"),
    ("pf_pct_ST253_default", "3.5"), ("pf_pct_ST308_default", "0.7"), ("pf_pct_other_default", "1.9"),
])
def test_compute_plasmidfinder_threshold_values(vals, key, expected):
    assert vals[key] == expected


def test_card_intrinsic_rules_sum_to_total(vals):
    parts = sum(int(vals[f"card_intrinsic_{k}"].replace(",", "")) for k in ("oxa50", "pdc", "core"))
    assert parts == int(vals["card_intrinsic"].replace(",", ""))


def test_regain_arc_types_sum_to_total(vals):
    parts = sum(int(vals[f"regain_arcs_{k}"]) for k in ("acq_acq", "one_intr", "both_intr"))
    assert parts == int(vals["regain_card_arcs"])


@pytest.mark.parametrize("key,expected", [
    ("regain_cp_worst_a", "sul1"), ("regain_cp_worst_regain", "0.39"), ("regain_cp_worst_obs", "0.79"),
    ("focal_profiles_ST235", "294"), ("focal_cover_ST235", "47.4"), ("focal_cover_ST244", "85.7"),
    ("focal_top1_pct_ST244", "49.4"), ("focal_cohort_top30_ST235", "3.5"),
])
def test_compute_focal_and_cp_values(vals, key, expected):
    assert vals[key] == expected


def test_mob_g_values_present(vals):
    for k in ("mob_unmasked_contigs", "mob_other_calls_raw", "mob_other_calls_g", "mob_AE985_calls_g",
              "amr_loc_n_plasmid_blaKPC", "amr_loc_n_plasmid_f_blaKPC", "mob_pct_any_ST463_f",
              "mob_pct_any_indb_g", "mob_pct_any_notdb_g"):
        assert k in vals
    # cohort -g: every AE985 call removed, one AF876 call left (287.27645); research note 2026-11-16
    assert vals["mob_AE985_calls_g"] == "0" and vals["mob_AF876_calls_g"] == "1"
    assert (vals["amr_loc_n_plasmid_blaKPC"], vals["amr_loc_n_plasmid_f_blaKPC"]) == ("227", "66")
    assert vals["mob_unmasked_contigs"] == "7"
    assert not any(k.startswith(("gtest_any_agree", "gtest_random_any_", "truth_bp_p")) for k in vals)
