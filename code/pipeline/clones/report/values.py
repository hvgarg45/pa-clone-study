"""Values for the clone-study report: every result number the prose quotes, read from
`results/clones/`, so a rebuild after the cohort changes updates the text with the tables.

`compute()` reads the result files; `values_manual.yaml` holds the few numbers that live
outside them, each with its source. A key may come from one place only.
"""
from __future__ import annotations

import json
import math
from pathlib import Path

import numpy as np
import pandas as pd
import yaml

from pipeline.clones import paths as P

FOCAL = ["ST235", "ST244", "ST111", "ST274", "ST357"]
TEMPLATE_N = 379   # genomes in the template study (Costa et al. 2026), a cited fact
SUP = str.maketrans("-0123456789", "⁻⁰¹²³⁴⁵⁶⁷⁸⁹")


def fmt_int(n) -> str:
    return f"{int(round(n)):,}"


def fmt_pct(x: float) -> str:
    return f"{x:.1f}"


def fmt_d(x: float) -> str:
    """ε², Cliff's δ and other unit-scale effect sizes: 2 dp, a true minus sign."""
    s = f"{x:.2f}"
    return "−" + s[1:] if s.startswith("-") else s


def fmt_or(x: float) -> str:
    if x >= 100:
        return f"{x:.0f}"
    if x >= 10:
        return f"{x:.1f}"
    return f"{x:.2f}"


def fmt_ci(lo: float, hi: float) -> str:
    return f"[{fmt_or(lo)}, {fmt_or(hi)}]"


def fmt_q(x: float) -> str:
    if x == 0:
        return "< 10⁻³⁰⁰"
    if x >= 0.001:
        return f"{x:.2g}" if x < 0.1 else f"{x:.2f}"
    m, e = f"{x:.1e}".split("e")
    return f"{m} × 10{str(int(e)).translate(SUP)}"


def slug(s: str) -> str:
    return "".join(ch for ch in s if ch.isalnum())


def gslug(s: str) -> str:
    """Gene-name slug for value keys: ' -> p, - and / -> _, other punctuation dropped,
    so aph(3'')-Ib -> aph3pp_Ib and aph(3')-Ib -> aph3p_Ib stay distinct."""
    out = s.replace("'", "p").replace("-", "_").replace("/", "_").replace(" ", "_")
    return "".join(ch for ch in out if ch.isalnum() or ch == "_")


def _put(v: dict, key: str, val: str) -> None:
    if key in v and v[key] != val:
        raise ValueError(f"value key collision: {key}")
    v[key] = val


def _pair_values(v: dict, df: pd.DataFrame, prefix: str) -> None:
    for r in df.to_dict("records"):
        k = f"{prefix}_{gslug(r['gene_a'])}__{gslug(r['gene_b'])}"
        _put(v, f"{k}_n11", fmt_int(r["n11"]))
        _put(v, f"{k}_or_crude", fmt_or(r["or_crude"]))
        _put(v, f"{k}_q_crude", fmt_q(r["q_crude"]))
        _put(v, f"{k}_cp_ab", f"{r['cp_a_given_b']:.2f}")
        _put(v, f"{k}_cp_ba", f"{r['cp_b_given_a']:.2f}")
        if pd.notna(r["or_cmh"]):
            _put(v, f"{k}_or_cmh", fmt_or(r["or_cmh"]))
            _put(v, f"{k}_cmh_ci", fmt_ci(r["cmh_lo"], r["cmh_hi"]))
            _put(v, f"{k}_q_cmh", fmt_q(r["q_cmh"]))
        _put(v, f"{k}_strata", fmt_int(r["n_testable_strata"]))
        _put(v, f"{k}_class", r["class"])


def _csv(res: Path, name: str) -> pd.DataFrame:
    return pd.read_csv(res / name, dtype={"genome_id": str, "clone": str})


def _pair(df: pd.DataFrame, a: str, b: str, ca: str = "gene_a", cb: str = "gene_b") -> pd.Series:
    m = ((df[ca] == a) & (df[cb] == b)) | ((df[ca] == b) & (df[cb] == a))
    if m.sum() != 1:
        raise KeyError(f"pair {a}–{b}: {m.sum()} rows")
    return df[m].iloc[0]


def _regain_cp_check(res: Path) -> dict:
    """ReGAIN's network-inferred P(gene_a | gene_b) against the count-based one."""
    e = _csv(res, "regain/regain_edges.csv")
    c = _csv(res, "cooccurrence_card.csv")
    fwd = {(r.gene_a, r.gene_b): r.cp_a_given_b for r in c.itertuples()}
    rev = {(r.gene_b, r.gene_a): r.cp_b_given_a for r in c.itertuples()}
    obs = [fwd.get((a, b), rev.get((a, b))) for a, b in zip(e.gene_a, e.gene_b)]
    if any(o is None for o in obs):
        raise KeyError("ReGAIN pair without a count-based row")
    obs = np.asarray(obs, float)
    d = np.abs(e.cp.to_numpy(float) - obs)
    w = int(np.argmax(d))
    return {"r": float(np.corrcoef(e.cp.to_numpy(float), obs)[0, 1]),
            "off": int((d > 0.10).sum()),
            "worst_a": e.gene_a.iloc[w], "worst_b": e.gene_b.iloc[w],
            "worst_regain": f"{e.cp.iloc[w]:.2f}", "worst_obs": f"{obs[w]:.2f}"}


def _mob_values(v: dict, res: Path) -> None:
    """MOB-suite section (09), from run_analysis.plasmid_tables. Raw output is primary; *_f keys
    are the cohort MOB-suite -g run (chromosome filter), shown beside it."""
    car = _csv(res, "mob_carriage_by_clone.csv").rename(columns={"Unnamed: 0": "clone"}).set_index("clone")
    man = json.loads((res / "RUN_MANIFEST_clones_analysis.json").read_text())
    v["filter_db_n"] = fmt_int(man["mob_filter_db_n"])
    v["mob_unmasked_contigs"] = fmt_int(man["mob_unmasked_contigs"])
    al = car.loc["all"]
    v["mob_n_plasmids"] = fmt_int(al.n_plasmids)
    v["mob_pct_any_cohort"] = fmt_pct(al.pct_any)
    v["mob_ci_any_cohort"] = f"{fmt_pct(al.lo)}–{fmt_pct(al.hi)}"
    v["mob_pct_any_f_cohort"] = fmt_pct(al.pct_any_f)
    v["mob_mean_cohort"] = f"{al.mean_plasmids:.2f}"
    v["mob_pct_nonmob_cohort"] = fmt_pct(al.pct_nonmobilizable)
    v["mob_pct_conj_cohort"] = fmt_pct(al.pct_conjugative)
    v["mob_pct_mobz_cohort"] = fmt_pct(al.pct_mobilizable)
    cl = car.loc[P.CLONES]
    for c in P.CLONES:
        v[f"mob_pct_any_{c}"] = fmt_pct(car.at[c, "pct_any"])
        v[f"mob_pct_any_{c}_f"] = fmt_pct(car.at[c, "pct_any_f"])
        v[f"mob_mean_{c}"] = f"{car.at[c, 'mean_plasmids']:.1f}"
    for tag, c in (("hi", cl.pct_any.idxmax()), ("lo", cl.pct_any.idxmin())):
        v[f"mob_{tag}_clone"] = c
        v[f"mob_{tag}_pct"] = fmt_pct(car.at[c, "pct_any"])
        v[f"mob_{tag}_ci"] = f"{fmt_pct(car.at[c, 'lo'])}–{fmt_pct(car.at[c, 'hi'])}"
    gen = _csv(res, "mob_genome.csv")
    v["mob_n_plasmids_f"] = fmt_int(gen.n_plasmids_f.sum())
    v["mob_n_removed_f"] = fmt_int(gen.n_plasmids.sum() - gen.n_plasmids_f.sum())
    v["mob_pct_removed_f"] = fmt_pct(100 * (1 - gen.n_plasmids_f.sum() / gen.n_plasmids.sum()))
    # cohort -g against raw, by plasmid class and by filter-database stratum (pipeline.clones.mob_g)
    mg = _csv(res / "mob_g", "mob_g_genome.csv")
    v["mob_other_calls_raw"] = fmt_int(mg.I_other.sum())
    v["mob_other_calls_g"] = fmt_int(mg.G_other.sum())
    for cid in ("AE985", "AF876"):
        v[f"mob_{cid}_calls_raw"] = fmt_int(mg[f"I_{cid}"].sum())
        v[f"mob_{cid}_calls_g"] = fmt_int(mg[f"G_{cid}"].sum())
    ms = json.loads((res / "mob_g" / "mob_g_summary.json").read_text())
    for tag, stratum in (("indb", "closed, in filter database"), ("notdb", "not in filter database")):
        v[f"mob_pct_any_{tag}_raw"] = fmt_pct(ms["any_plasmid_pct"][stratum]["I"])
        v[f"mob_pct_any_{tag}_g"] = fmt_pct(ms["any_plasmid_pct"][stratum]["G"])
    v["amr_loc_pct_plasmid_all"] = fmt_pct(ms["amr_on_plasmid_pct"]["I"])
    v["amr_loc_pct_plasmid_f_all"] = fmt_pct(ms["amr_on_plasmid_pct"]["G"])
    v["amr_loc_n_acquired_hits"] = fmt_int(ms["n_acquired_hits"])

    clu = _csv(res, "mob_cluster_by_clone.csv")
    n = len(coh := _csv(res, "cohort.csv"))
    for i, r in enumerate(clu.head(3).itertuples(), 1):
        v[f"mob_top{i}_cluster"] = r.cluster_id
        v[f"mob_top{i}_pct"] = fmt_pct(100 * r.n_genomes / n)
    v["mob_n_top_clusters"] = fmt_int(len(clu))
    v["mob_top_nonmob"] = fmt_int((clu.mobility == "non-mobilizable").sum())
    v["mob_top_pf80_zero"] = fmt_int((clu.pct_pf80 == 0).sum())
    v["mob_top_masked_max"] = fmt_pct(100 * clu.masked_frac.max())
    for cid in ("AE985", "AF876", "AE788"):
        r = clu[clu.cluster_id == cid].iloc[0]
        v[f"mob_{cid}_pct"] = fmt_pct(100 * r.n_genomes / n)
        v[f"mob_{cid}_masked"] = fmt_pct(100 * r.masked_frac)
    a788 = clu.set_index("cluster_id").loc["AE788"]
    v["mob_AE788_pct_ST463"] = fmt_pct(a788.pct_ST463)
    v["mob_AE788_pct_ST175"] = fmt_pct(a788.pct_ST175)
    v["mob_AE788_pct_max_other"] = fmt_pct(max(a788[f"pct_{c}"] for c in P.CLONES + ["other"]
                                               if c not in ("ST463", "ST175")))

    fam = _csv(res, "amr_location_by_family.csv")
    v["amr_loc_n_families"] = fmt_int(len(fam))
    v["amr_loc_min_n"] = "10"
    for r in fam.itertuples():
        k = gslug(r.family)
        v[f"amr_loc_pct_plasmid_{k}"] = fmt_pct(r.pct_plasmid)
        v[f"amr_loc_ci_{k}"] = f"{fmt_pct(r.lo)}–{fmt_pct(r.hi)}"
        v[f"amr_loc_n_{k}"] = fmt_int(r.n)
        v[f"amr_loc_pct_plasmid_f_{k}"] = fmt_pct(r.pct_plasmid_f)
        v[f"amr_loc_n_plasmid_{k}"] = fmt_int(r.n_plasmid)
        v[f"amr_loc_n_plasmid_f_{k}"] = fmt_int(r.n_plasmid_f)
    v["amr_loc_n_majority_plasmid"] = fmt_int((fam.pct_plasmid > 50).sum())
    pr = _csv(res, "pair_same_plasmid.csv")
    for k in ("co-transfer", "clonal"):
        t = pr[pr["class"] == k]
        v[f"pair_same_median_{slug(k)}"] = fmt_pct(100 * t.frac_same.median())
        v[f"pair_same_n_{slug(k)}"] = fmt_int(len(t))
    v["pair_same_max"] = fmt_pct(100 * pr.frac_same.max())

    dep = _csv(res, "mob_depth.csv")
    v["depth_n_genomes"] = fmt_int(dep.genome_id.nunique())
    v["depth_pct_genomes"] = fmt_pct(100 * dep.genome_id.nunique() / n)
    for g, k in (("AE985", "ae985"), ("AF876", "af876"), ("other plasmid", "other")):
        d = dep[dep.group == g].median_rel_depth
        v[f"depth_median_{k}"] = f"{d.median():.2f}"
        v[f"depth_n_{k}"] = fmt_int(len(d))
    ch = dep[dep.group == "chromosome"]
    v["depth_chrom_q05"] = f"{ch.q05.median():.2f}"
    v["depth_chrom_q95"] = f"{ch.q95.median():.2f}"

    reg = _csv(res, "mob_region.csv")
    for k, sub in (("called", reg[reg.called_ae985]), ("uncalled", reg[~reg.called_ae985])):
        pres = sub[sub.present]
        v[f"region_n_{k}"] = fmt_int(len(sub))
        v[f"region_pct_present_{k}"] = fmt_pct(100 * sub.present.mean())
        v[f"region_share_ae985_{k}"] = fmt_pct(100 * pres.share_ae985.mean())
        v[f"region_share_chrom_{k}"] = fmt_pct(100 * pres.share_chromosome.mean())
        v[f"region_median_cov_{k}"] = fmt_pct(100 * sub.cov_frac.median())
    v["region_pct_present_all"] = fmt_pct(100 * reg.present.mean())
    v["region_min_cov"] = fmt_pct(100 * reg.cov_frac.min())
    v["region_min_share_chrom_uncalled"] = fmt_pct(100 * reg[~reg.called_ae985].share_chromosome.min())
    v["region_median_cov_all"] = fmt_pct(100 * reg.cov_frac.median())

    det = _csv(res, "pf_detection.csv")
    for s, k in (("template", "template"), ("plasmidfinder_default", "default")):
        d = det[det.setting == s].set_index("group")
        for g, gk in (("all", "all"), ("AMR-carrying", "amr"), ("blaKPC-carrying", "kpc"), ("AE788", "ae788")):
            v[f"pfmob_{gk}_detected_{k}"] = fmt_int(d.at[g, "detected"])
            v[f"pfmob_{gk}_n"] = fmt_int(d.at[g, "n"])
            v[f"pfmob_{gk}_pct_{k}"] = fmt_pct(d.at[g, "pct"])
    fate = _csv(res, "pf_fate.csv").set_index("setting")
    agr = _csv(res, "pf_agreement.csv").set_index("setting")
    for s, k in (("template", "template"), ("plasmidfinder_default", "default")):
        f = fate.loc[s]
        v[f"pfmob_on_plasmid_{k}"] = fmt_int(f.on_plasmid)
        v[f"pfmob_on_plasmid_pct_{k}"] = fmt_pct(100 * f.on_plasmid / f.n)
        v[f"pfmob_incq2_chrom_{k}"] = fmt_int(f.incq2_on_chromosome)
        a = agr.loc[s]
        v[f"pfmob_kappa_{k}"] = f"{a.kappa:.2f}"
        v[f"pfmob_pobs_{k}"] = fmt_pct(100 * a.p_obs)
        v[f"pfmob_prev_pf_{k}"] = fmt_pct(100 * a.prev_b)
    v["pfmob_prev_mob"] = fmt_pct(100 * agr.iloc[0].prev_a)

    gs = _csv(res, "mob_gtest_summary.csv").set_index("key").value
    v["gtest_n"] = fmt_int(int(gs["n_genomes"]))
    v["gtest_masked_60_80"] = fmt_int(int(gs["masked_cov_60_80"]))
    v["gtest_nb_002"] = fmt_pct(float(gs["neighbour_lt_0.002_pct"]))
    v["gtest_nb_02"] = fmt_pct(float(gs["neighbour_lt_0.02_pct"]))
    for k in ("annotated_plasmid_contigs", "called_plasmid_I", "called_plasmid_G", "lost_to_filter_G",
              "genomes_with_a_loss_G"):
        v[f"truth_{k}"] = fmt_int(int(gs[f"truth.{k}"]))
    tr = _csv(res, "mob_gtest_truth.csv")
    v["truth_n_genomes"] = fmt_int(len(tr))
    v["truth_bp_raw"] = fmt_pct(100 * tr.raw_bp.sum() / tr.annotated_bp.sum())
    v["truth_bp_g"] = fmt_pct(100 * tr.g_bp.sum() / tr.annotated_bp.sum())
    v["truth_zero_raw"] = fmt_int((tr.raw_bp == 0).sum())
    big = tr[tr.annotated_bp >= 400_000]
    v["truth_n_big"] = fmt_int(len(big))
    v["truth_big_zero_raw"] = fmt_int((big.raw_bp == 0).sum())
    v["truth_chrom_fp_bp"] = fmt_int(int(tr.chrom_called_plasmid_bp_raw.sum() + tr.chrom_called_plasmid_bp_g.sum()))

    for name, k in (("replicon_gene_mobsuite_acquired.csv", "rep_mob_acq"), ("replicon_gene_mobsuite.csv", "rep_mob")):
        t = _csv(res, name)
        sig = t[t.template_sig.astype(str).str.lower() == "true"]
        v[f"{k}_tested"] = fmt_int(len(t))
        v[f"{k}_flagged"] = fmt_int(len(sig))
        v[f"{k}_cotransfer"] = fmt_int((sig["class"] == "co-transfer").sum())
        v[f"{k}_clonal"] = fmt_int((sig["class"] == "clonal").sum())
        v[f"{k}_replicons"] = ", ".join(sorted(sig.replicon.unique())) or "none"
        v[f"{k}_band"] = ", ".join(sorted(t.replicon.unique())) or "none"


def compute(res: Path = P.OUT) -> dict[str, str]:
    res = Path(res)
    v: dict[str, str] = {}
    man = json.loads((res / "RUN_MANIFEST_clones_analysis.json").read_text())

    coh = _csv(res, "cohort.csv")
    v["cohort_n"] = fmt_int(len(coh))
    car = _csv(res, "carriage_by_clone.csv").set_index("clone")
    for c in P.CLONES:
        v[f"clone_n_{c}"] = fmt_int(car.at[c, "n"])
    v["n_clones"] = fmt_int(len(P.CLONES))
    from pipeline.clones import phenolink as PL
    from pipeline.clones import cooccur as CO
    v["min_stratum_rs"] = fmt_int(PL.MIN_R)
    v["min_pair_stratum"] = fmt_int(CO.MIN_STRATUM)
    v["n_in_clones"] = fmt_int(car.loc[P.CLONES, "n"].sum())
    v["n_other"] = fmt_int(car.at["other", "n"])
    v["scale_vs_template"] = fmt_int(len(coh) / TEMPLATE_N)
    v["pct_in_clones"] = fmt_pct(100 * car.loc[P.CLONES, "n"].sum() / len(coh))
    v["pct_ST235"] = fmt_pct(100 * car.at["ST235", "n"] / len(coh))
    for k, n in coh.continent.value_counts().items():
        v[f"cont_n_{slug(k)}"] = fmt_int(n)
    v["cont_missing_n"] = fmt_int(coh.continent.isna().sum())
    for (c, k), n in coh.groupby("clone").continent.value_counts(normalize=True, dropna=False).items():
        if pd.isna(k):
            continue
        v[f"contpct_{slug(k)}_{c}"] = fmt_pct(100 * n)
    v["other_n_sts"] = fmt_int(coh.loc[coh.clone == "other", "st"].astype(str).nunique())
    for k, n in coh.period.value_counts().items():
        v[f"period_n_{slug(k.replace('<', 'before'))}"] = fmt_int(n)
    v["year_missing_n"] = fmt_int(coh.period.isna().sum())
    ph = coh.has_phenotype.astype(str).str.lower().eq("true")
    v["pheno_in_cohort"] = fmt_int(ph.sum())
    v["pheno_in_ST235"] = fmt_int((ph & coh.clone.eq("ST235")).sum())
    v["derep_n"] = fmt_int(man["derep_n"])
    v["families"] = fmt_int(man["families"])
    v["families_in_band"] = fmt_int(man["families_in_band"])

    bk = _csv(res, "burden_kruskal.csv").set_index("metric")
    v["burden_eps2"] = fmt_d(bk.at["burden", "epsilon_sq"])
    v["burden_H"] = f"{bk.at['burden', 'H']:,.1f}"
    ck = _csv(res, "burden_card_kruskal.csv").set_index("metric")
    v["card_eps2"] = fmt_d(ck.at["burden_card", "epsilon_sq"])
    v["card_H"] = f"{ck.at['burden_card', 'H']:,.1f}"

    co = _csv(res, "cooccurrence.csv")
    cls = co["class"].value_counts()
    v["n_pairs"] = fmt_int(len(co))
    for k in ("co-transfer", "clonal", "exclusion", "none"):
        v[f"n_{k.replace('-', '')}"] = fmt_int(cls.get(k, 0))
    r = _pair(co, "floR2", "tet(G)")
    v["or_cmh_floR2_tetG"] = fmt_or(r.or_cmh)
    r = _pair(co, "blaVIM", "floR2")
    v["or_crude_blaVIM_floR2"] = fmt_or(r.or_crude)
    v["or_cmh_blaVIM_floR2"] = fmt_or(r.or_cmh)

    vo = _csv(res, "virulence_one_vs_rest.csv")
    r = vo[(vo.metric == "vf_Immune modulation") & (vo.clone == "ST244")].iloc[0]
    v["vf_immune_delta_ST244"] = fmt_d(r.cliffs_delta)

    rg = json.loads((res / "regain/RUN_MANIFEST_clones_regain.json").read_text())
    v["card_band_genes"] = fmt_int(rg["n_genes"])
    v["regain_card_arcs"] = fmt_int(len(_csv(res, "regain/regain_network_arcs.csv")))
    v["regain_acq_arcs"] = fmt_int(len(_csv(res, "regain_acquired/regain_network_arcs.csv")))
    rc = _csv(res, "regain_acquired/regain_vs_cmh.csv")
    v["regain_clonal_with_arc"] = fmt_int(((rc.cmh_class == "clonal") & rc.arc).sum())
    v["regain_clonal_no_arc"] = fmt_int(((rc.cmh_class == "clonal") & ~rc.arc).sum())

    prof = _csv(res, "card_profiles.csv")
    v["card_profiles_n"] = fmt_int(len(prof))
    v["card_top30_pct"] = fmt_pct(100 * prof.n.head(30).sum() / len(coh))
    sets = [set(g.split(";")) for g in prof.genes.head(30)]
    allg, common = set.union(*sets), set.intersection(*sets)
    v["card_top30_common"] = fmt_int(len(common))
    v["card_top30_vary"] = fmt_int(len(allg - common))
    cg = _csv(res, "card_gene_carriage.csv")
    intr = cg.set_index("gene").intrinsic.astype(str).str.lower().eq("true")
    v["card_genes"] = fmt_int(len(cg))
    v["card_intrinsic"] = fmt_int(cg.intrinsic.astype(str).str.lower().eq("true").sum())

    pheno = res.parents[1] / "phenotypes/phenotypes_training_long.csv" if (res.parents[1] / "phenotypes").exists() \
        else P.REPO / "results/phenotypes/phenotypes_training_long.csv"
    pl = pd.read_csv(pheno, dtype={"genome_id": str})
    v["pheno_n"] = fmt_int(pl.genome_id.nunique())
    v["pheno_records"] = fmt_int(len(pl))
    v["pheno_drugs"] = fmt_int(pl.drug.nunique())
    v["lab_call_pct"] = fmt_pct(100 * pl.label_source.eq("lab call").mean())
    v["mic_rule_pct"] = fmt_pct(100 * pl.label_source.str.startswith("MIC").mean())
    v["pheno_not_in_cohort"] = fmt_int(pl.genome_id.nunique() - int(ph.sum()))
    ck = P.REPO / "docs/research/iiita_clone_qc_mobsuite/stage1_checkm/checkm_ids_313.txt"
    n_ck = sum(1 for line in open(ck) if line.strip())
    v["checkm_pending_n"] = fmt_int(n_ck)
    v["checkm_done_n"] = fmt_int(len(coh) - n_ck)
    qc = pd.read_csv(P.REPO / "docs/research/iiita_clone_qc_mobsuite/return/qc_results_313.tsv", sep="\t",
                     dtype={"genome_id": str})
    ok = qc["pass"].astype(str).str.lower() == "true"
    v["checkm_iiita_n"] = fmt_int(len(qc))
    v["checkm_iiita_pass_n"] = fmt_int(ok.sum())
    v["checkm_iiita_fail_n"] = fmt_int((~ok).sum())
    v["checkm_iiita_min_compl"] = f"{qc.completeness.min():.2f}"
    v["checkm_iiita_max_contam"] = f"{qc.contamination.max():.2f}"

    # per clone
    for c in P.CLONES + ["other"]:
        for col, key in (("pct_exoS", "exoS"), ("pct_exoU", "exoU"), ("pct_exo_both", "exoboth"),
                         ("pct_integron", "integron"), ("pct_any_replicon", "replicon"),
                         ("pct_carbapenemase", "carb")):
            v[f"{key}_pct_{c}"] = fmt_pct(car.at[c, col])
        v[f"burden_med_{c}"] = f"{car.at[c, 'median_burden']:g}"
    for name, pre in (("burden_one_vs_rest.csv", "burden"), ("burden_card_one_vs_rest.csv", "card"),
                      ("derep_burden_one_vs_rest.csv", "derep")):
        d = _csv(res, name)
        for r in d.itertuples():
            m = {"burden": "", "burden_card": "", "burden_band": "band_", "burden_allele": "allele_"}[r.metric]
            k = f"{pre}_{m}{r.clone}"
            v[f"{k}_delta"] = fmt_d(r.cliffs_delta)
            v[f"{k}_med"] = f"{r.median:g}"
            v[f"{k}_medrest"] = f"{r.median_rest:g}"
            v[f"{k}_diff"] = f"{r.median_diff:g}"
            v[f"{k}_ci"] = f"[{r.ci_lo:g}, {r.ci_hi:g}]"
            v[f"{k}_q"] = fmt_q(r.q)
            v[f"{k}_n"] = fmt_int(r.n)
    for r in bk.itertuples():
        v[f"kw_{r.Index}_eps2"] = fmt_d(r.epsilon_sq)
    vk = _csv(res, "virulence_kruskal.csv")
    for r in vk.itertuples():
        v[f"vf_eps2_{slug(r.metric.removeprefix('vf_'))}"] = fmt_d(r.epsilon_sq)
        v[f"vf_p_{slug(r.metric.removeprefix('vf_'))}"] = fmt_q(r.p)
    for r in vo.itertuples():
        k = f"vf_{slug(r.metric.removeprefix('vf_'))}_{r.clone}"
        v[f"{k}_delta"] = fmt_d(r.cliffs_delta)
        v[f"{k}_med"] = f"{r.median:g}"
        v[f"{k}_medrest"] = f"{r.median_rest:g}"
        v[f"{k}_diff"] = f"{r.median_diff:g}"
        v[f"{k}_ci"] = f"[{r.ci_lo:g}, {r.ci_hi:g}]"
        v[f"{k}_q"] = fmt_q(r.q)
    # pairs
    _pair_values(v, co, "pair")
    _pair_values(v, _csv(res, "cooccurrence_card.csv"), "cpair")
    _pair_values(v, _csv(res, "cooccurrence_derep.csv"), "dpair")
    cc = _csv(res, "cooccurrence_card.csv")["class"].value_counts()
    for k, n in cc.items():
        v[f"ncard_{k.replace('-', '')}"] = fmt_int(n)
    v["ncard_pairs"] = fmt_int(cc.sum())
    v["pair_strata_min"] = fmt_int(co.n_testable_strata.min())
    v["pair_strata_max"] = fmt_int(co.n_testable_strata.max())
    v["bd_reject_n"] = fmt_int((co.p_breslow_day < 0.05).sum())
    dr = _csv(res, "cooccurrence_derep.csv")
    mm = co.merge(dr[["gene_a", "gene_b", "class"]], on=["gene_a", "gene_b"], how="left", suffixes=("", "_d"))
    kept = mm[mm.class_d.notna()]
    bo = _csv(res, "burden_one_vs_rest.csv").query("metric == 'burden'").set_index("clone").cliffs_delta
    bd = _csv(res, "derep_burden_one_vs_rest.csv").query("metric == 'burden'").set_index("clone").cliffs_delta
    v["derep_delta_up_n"] = fmt_int((bd.loc[bo.index] > bo).sum())
    from pipeline.clones.run_analysis import dereplicate
    kept_ids = set(dereplicate(coh).genome_id)
    in_derep = coh.genome_id.isin(kept_ids)
    v["derep_removed_n"] = fmt_int((~in_derep).sum())
    v["derep_removed_mean"] = f"{coh.loc[~in_derep, 'burden'].mean():.2f}"
    v["derep_kept_mean"] = f"{coh.loc[in_derep, 'burden'].mean():.2f}"
    v["derep_pairs"] = fmt_int(len(kept))
    v["derep_dropped"] = fmt_int(mm.class_d.isna().sum())
    v["derep_same"] = fmt_int((kept["class"] == kept.class_d).sum())
    v["derep_clonal_to_cotransfer"] = fmt_int(((kept["class"] == "clonal") & (kept.class_d == "co-transfer")).sum())
    v["derep_clonal_kept"] = fmt_int(((kept["class"] == "clonal") & (kept.class_d == "clonal")).sum())
    v["derep_none_to_clonal"] = fmt_int(((kept["class"] == "none") & (kept.class_d == "clonal")).sum())
    dropped = mm[mm.class_d.isna()]
    shared = set.intersection(*[{a, b} for a, b in zip(dropped.gene_a, dropped.gene_b)]) if len(dropped) else set()
    v["derep_dropped_gene"] = ", ".join(sorted(shared)) if shared else "several genes"
    top = co[co["class"] == "co-transfer"].sort_values("or_cmh", ascending=False).head(10)
    v["top10_with_sul1"] = fmt_int(((top.gene_a == "sul1") | (top.gene_b == "sul1")).sum())
    # phenotype link
    pc = _csv(res, "phenolink_cmh.csv")
    for r in pc.itertuples():
        k = f"pl_{r.drug}_{r.exposure}"
        v[f"{k}_n_exposed"] = fmt_int(r.n_exposed)
        v[f"{k}_strata"] = fmt_int(r.n_strata)
        if r.n_exposed > 0 and pd.notna(r.or_cmh):
            v[f"{k}_or"] = fmt_or(r.or_cmh)
            v[f"{k}_ci"] = fmt_ci(r.cmh_lo, r.cmh_hi)
            v[f"{k}_q"] = fmt_q(r.q_cmh)
    ps = _csv(res, "phenolink_by_stratum.csv")
    ps = ps[ps.included.astype(str).str.lower() == "true"]
    for d, g in ps.groupby("drug"):
        v[f"pl_other_share_{d}"] = f"{100 * g.loc[g.stratum == 'other', 'n'].sum() / g.n.sum():.0f}"
        named = g[g.stratum != "other"]
        v[f"pl_named_strata_{d}"] = fmt_int(len(named))
        v[f"pl_named_list_{d}"] = ", ".join(named.stratum)
        for r in g.itertuples():
            se, sp = r.sensitivity, r.specificity
            if 0 < se < 1 and 0 < sp < 1:
                orv = fmt_or((se / (1 - se)) * (sp / (1 - sp)))
            else:
                orv = "not finite"
            v[f"pl_stratum_or_{d}_{r.stratum}"] = orv
    tested = set(pc.loc[pc.n_strata >= 2, "drug"])
    nm = ps[(ps.stratum != "other") & ps.drug.isin(tested)]
    se, sp = nm.sensitivity.to_numpy(float), nm.specificity.to_numpy(float)
    with np.errstate(divide="ignore"):
        positive = (se > 0) & (sp > 0) & ((se == 1) | (sp == 1) | ((se / (1 - se)) * (sp / (1 - sp)) > 1))
    v["pl_named_strata_total"] = fmt_int(len(nm))
    v["pl_named_strata_positive"] = fmt_int(int(positive.sum()))
    v["pl_named_strata_drugs"] = fmt_int(nm.drug.nunique())
    v["pl_named_strata_clones"] = fmt_int(nm.stratum.nunique())
    v["pl_named_n_min"] = fmt_int(nm.n.min())
    v["pl_named_n_max"] = fmt_int(nm.n.max())
    t = pc[pc.n_strata >= 2]
    v["pheno_rows_testable"] = fmt_int(len(t))
    v["pheno_rows_sig"] = fmt_int((t.q_cmh < 0.05).sum())
    v["n_drugs_testable"] = fmt_int(t.drug.nunique())
    v["n_drugs_untestable"] = fmt_int(pc[pc.n_strata < 2].drug.nunique())
    sig = t[(t.n_exposed > 0) & (t.q_cmh < 0.05)]
    v["pheno_or_min"] = fmt_or(sig.or_cmh.min())
    v["pheno_or_max"] = fmt_or(sig.or_cmh.max())
    v["pheno_bd_min_p"] = f"{t[t.n_exposed > 0].p_breslow_day.min():.2f}"
    # ReGAIN gene band
    eg = set(_csv(res, "regain/regain_edges.csv").gene_a)
    v["card_band_intrinsic"] = fmt_int(sum(bool(intr.get(g, False)) for g in eg))
    v["card_band_acquired"] = fmt_int(sum(not bool(intr.get(g, False)) for g in eg))

    v["card_top30_vary_intrinsic"] = fmt_int(len((allg - common) & set(cg.loc[intr[cg.gene].to_numpy(), "gene"])))
    for rule, key in (("OXA-50 family", "oxa50"), ("PDC", "pdc"), ("core (>95% of genomes)", "core")):
        v[f"card_intrinsic_{key}"] = fmt_int((cg.rule == rule).sum())
    arcs = _csv(res, "regain/regain_network_arcs.csv")
    k = arcs.from_gene.map(intr).astype(int) + arcs.to_gene.map(intr).astype(int)
    v["regain_arcs_acq_acq"] = fmt_int((k == 0).sum())
    v["regain_arcs_one_intr"] = fmt_int((k == 1).sum())
    v["regain_arcs_both_intr"] = fmt_int((k == 2).sum())
    v["regain_arcs_touch_intr"] = fmt_int((k >= 1).sum())
    acq_arcs = arcs[k == 0]
    hub = pd.concat([acq_arcs.from_gene, acq_arcs.to_gene]).value_counts()
    v["regain_hub_top"] = hub.index[0]
    v["regain_hub_top_n"] = fmt_int(hub.iloc[0])
    v["regain_strength_one"] = fmt_int((acq_arcs.strength >= 0.999).sum())
    rc2 = _csv(res, "regain_acquired/regain_vs_cmh.csv")
    ct = rc2[rc2.cmh_class == "co-transfer"]
    v["regain_cotransfer_with_arc"] = fmt_int(ct.arc.sum())
    v["regain_cotransfer_no_arc"] = fmt_int((~ct.arc).sum())
    noarc = ct[~ct.arc]
    amino = {"aph(3'')-Ib", "aph(6)-Id", "aac(6')-Ib4"}
    v["regain_noarc_amino"] = fmt_int(sum(bool({a, b} & amino) for a, b in zip(noarc.gene_a, noarc.gene_b)))
    for c in FOCAL:
        cnt = prof[c]
        v[f"focal_profiles_{c}"] = fmt_int((cnt > 0).sum())
        v[f"focal_cover_{c}"] = fmt_pct(100 * cnt.sort_values(ascending=False).head(30).sum() / car.at[c, "n"])
        v[f"focal_top1_pct_{c}"] = fmt_pct(100 * cnt.max() / car.at[c, "n"])
        v[f"focal_cohort_top30_{c}"] = fmt_pct(100 * prof[c].head(30).sum() / car.at[c, "n"])
    rp = _csv(res, "replicon_gene_plasmidfinder.csv")
    sig_rp = rp[rp.template_sig.astype(str).str.lower() == "true"]
    v["rep_card_flagged"] = fmt_int(len(sig_rp))
    v["rep_card_tested"] = fmt_int(len(rp))
    v["rep_card_flagged_intrinsic"] = fmt_int(sig_rp.gene.map(intr).fillna(False).astype(bool).sum())
    v["rep_card_untestable"] = fmt_int((rp["class"] == "untestable").sum())
    rpa = _csv(res, "replicon_gene_plasmidfinder_acquired.csv")
    sa = rpa[rpa.template_sig.astype(str).str.lower() == "true"]
    v["rep_acq_flagged"] = fmt_int(len(sa))
    v["rep_acq_tested"] = fmt_int(len(rpa))
    v["rep_acq_cotransfer"] = fmt_int((sa["class"] == "co-transfer").sum())
    v["rep_replicon"] = rp.replicon.iloc[0]
    v["rep_replicon_pct"] = fmt_pct(100 * coh.n_replicons.gt(0).mean()) if "n_replicons" in coh else "n/a"
    qc = rp[(rp.gene == "qacEdelta1")]
    if len(qc) == 1:
        v["rep_qac_or_crude"] = fmt_or(qc.or_crude.iloc[0])
        v["rep_qac_or_cmh"] = fmt_or(qc.or_cmh.iloc[0])
        v["rep_qac_ci"] = fmt_ci(qc.cmh_lo.iloc[0], qc.cmh_hi.iloc[0])
    th = _csv(res, "plasmidfinder_thresholds.csv").set_index("setting")
    for k, row in (("template", th.loc["template"]), ("default", th.loc["plasmidfinder_default"])):
        v[f"pf_hits_{k}"] = fmt_int(row.hits)
        v[f"pf_incq2_{k}"] = fmt_int(row.IncQ2_1)
        v[f"pf_band_{k}"] = fmt_int(row.n_band)
        v[f"pf_pct_genomes_{k}"] = fmt_pct(row.pct_genomes)
        for c in ("ST253", "ST308", "other"):
            v[f"pf_pct_{c}_{k}"] = fmt_pct(row[f"pct_{c}"])
    v["pf_def_identity"] = fmt_int(th.at["plasmidfinder_default", "min_identity"])
    v["pf_def_coverage"] = fmt_int(th.at["plasmidfinder_default", "min_coverage"])

    _mob_values(v, res)

    cp = _regain_cp_check(res)
    v["regain_cp_r"] = f"{cp['r']:.3f}"
    v["regain_cp_off_by_0_10"] = fmt_int(cp["off"])
    v["regain_cp_worst_a"] = cp["worst_a"]
    v["regain_cp_worst_b"] = cp["worst_b"]
    v["regain_cp_worst_regain"] = cp["worst_regain"]
    v["regain_cp_worst_obs"] = cp["worst_obs"]
    v["regain_card_pairs_directed"] = fmt_int(len(_csv(res, "regain/regain_edges.csv")))
    return v


def load_manual_raw(path: Path) -> dict[str, dict]:
    return yaml.safe_load(Path(path).read_text()) or {}


def load_manual(path: Path) -> dict[str, str]:
    return {k: str(d["value"]) for k, d in load_manual_raw(path).items()}


def all_values(res: Path = P.OUT,
               manual: Path = P.REPO / "reports/clone_study/values_manual.yaml") -> dict[str, str]:
    comp, man = compute(res), load_manual(manual)
    dup = sorted(set(comp) & set(man))
    if dup:
        raise ValueError(f"keys defined both computed and manual: {', '.join(dup)}")
    return {**comp, **man}
