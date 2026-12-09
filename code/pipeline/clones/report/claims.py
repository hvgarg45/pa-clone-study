"""Claims the report text states in words, checked against the result files on every build.

Value tokens update themselves when the data change; a sentence such as "Five clones carry
a median of four or more" does not. Each check below guards one such sentence, named by the
file that states it. `check()` returns the claims that no longer hold; the build fails on any.
"""
from __future__ import annotations

import json

from pathlib import Path

import pandas as pd

from pipeline.clones import paths as P

FIVE_LOW = {"ST244", "ST274", "ST146", "ST253", "ST395"}
UNTESTABLE = {"LVX", "FEP", "TZP", "C_T", "ATM"}
ST233_SET = ["sul1", "blaVIM", "tet(G)", "floR2", "aac(6')-Il", "dfrB5", "ANT(3'')-Ia",
             "aac(3)-Id", "blaOXA-1", "cmlA6"]


def _i(v: dict, k: str) -> int:
    return int(v[k].replace(",", ""))


def _csv(res: Path, name: str) -> pd.DataFrame:
    return pd.read_csv(Path(res) / name, dtype={"genome_id": str, "clone": str})


def check(v: dict[str, str], res: Path = P.OUT) -> list[str]:
    res = Path(res)
    bad: list[str] = []

    def need(ok: bool, claim: str) -> None:
        if not ok:
            bad.append(claim)

    bo = _csv(res, "burden_one_vs_rest.csv")
    b = bo[bo.metric == "burden"].set_index("clone")
    need((b["median"] >= 4).sum() == 5, "05_results_q1: five clones carry a median of four or more")
    need(set(b.index[b["median"] == 0]) == FIVE_LOW,
         "05_results_q1: the five clones ST244, ST274, ST146, ST253, ST395 have median 0")
    for m in ("burden", "burden_band", "burden_allele"):
        d = bo[bo.metric == m].set_index("clone").cliffs_delta
        need(d.idxmax() == "ST233", f"05_results_q1: ST233 has the largest δ ({m})")
    card = _csv(res, "burden_card_one_vs_rest.csv").set_index("clone").cliffs_delta
    need(set(card.nlargest(3).index) == set(b.cliffs_delta.nlargest(3).index) == {"ST233", "ST235", "ST357"},
         "08_results_template: the top three clones are ST233, ST235, ST357 under both definitions")
    need(set(card.index[card > 0]) == set(b.index[b.cliffs_delta > 0]) and (card > 0).sum() == 7,
         "08_results_template: the same seven clones lead under both definitions")

    coh = _csv(res, "cohort.csv")
    st146 = coh[coh.clone == "ST146"]
    need(st146.burden.max() == 0 and st146.integron_complete.max() == 0,
         "05_results_q1: ST146 carries no acquired family and no complete integron")

    vk = _csv(res, "virulence_kruskal.csv").set_index("metric").epsilon_sq.drop("vf_total")
    need(set(vk.index[vk >= 0.75]) == {"vf_Motility", "vf_Adherence", "vf_Immune modulation"},
         "05_results_q1: three classes (motility, adherence, immune modulation) have ε² ≥ 0.75")
    need(set(vk.index[vk < 0.01]) == {"vf_Exotoxin", "vf_Regulation"},
         "05_results_q1: two classes (exotoxin, regulation) show no clone difference")

    prev = pd.read_csv(res / "family_prevalence_by_clone.csv", index_col=0)
    hi233 = set(prev.loc["ST233"][prev.loc["ST233"] > 50].index) & set(prev.loc[P.CLONES].max().nlargest(20).index)
    need(hi233 == set(ST233_SET), "05_results_q1: ST233's >50% family list")
    need(all(70 <= prev.at["ST233", g] <= 80 for g in ("blaVIM", "floR2", "tet(G)")),
         "06_results_q2 / 10_discussion: ST233 carries blaVIM, floR2, tet(G) in roughly three-quarters")
    need(prev.at["ST463", "blaKPC"] >= 85, "05_results_q1: blaKPC in almost all ST463 genomes")
    need(all(85 <= prev.at["ST175", g] <= 95 for g in ("sul1", "ant(2'')-Ia")),
         "05_results_q1: ST175 carries sul1 and ant(2'')-Ia in about nine of ten genomes")
    top20 = prev.loc[P.CLONES].max().nlargest(20).index
    need(all((prev.loc[c, top20] < 50).all() for c in ("ST274", "ST146", "ST253")),
         "05_results_q1: ST274, ST146, ST253 carry none of the families in half their genomes")

    need(float(v["derep_removed_mean"]) > float(v["derep_kept_mean"]),
         "05_results_q1: dereplication removed higher-burden genomes (comparison group loses burden)")
    need(_i(v, "derep_delta_up_n") > _i(v, "n_clones") // 2, "05_results_q1: δ rises for most clones after dereplication")
    vt = _csv(res, "virulence_one_vs_rest.csv").query("metric == 'vf_total'").set_index("clone").cliffs_delta
    need(all(vt[c] < 0 for c in ("ST233", "ST235", "ST357")),
         "01/05/10/11: the three highest-burden clones carry fewer virulence genes than the rest")
    need(set(b.cliffs_delta.nlargest(3).index) == {"ST233", "ST235", "ST357"},
         "01/05/10/11: ST233, ST235, ST357 are the three highest-burden clones")
    need(_i(v, "n_exclusion") == 2, "06_results_q2: two pairs exclude each other (exclusion class)")
    frac = _i(v, "n_clonal") / _i(v, "n_pairs")
    need(0.15 <= frac <= 0.25, "06_results_q2 / 10_discussion: clonal pairs are about a fifth")
    need(_i(v, "derep_clonal_to_cotransfer") == 4, "06_results_q2: these four pairs (clonal → co-transfer)")

    need(_i(v, "card_band_intrinsic") == 9, "08_results_template: nine intrinsic genes in the CARD band")
    cg = _csv(res, "card_gene_carriage.csv").set_index("gene")
    band = set(_csv(res, "regain/regain_edges.csv").gene_a)
    rules = cg.loc[sorted(band)].query("intrinsic == True").rule.value_counts()
    need(rules.get("OXA-50 family", 0) == 7 and rules.get("PDC", 0) == 2,
         "08_results_template: seven OXA-50-family alleles plus two PDC alleles")
    need(_i(v, "regain_arcs_touch_intr") * 2 > _i(v, "regain_card_arcs"),
         "08_results_template / 10_discussion: more than half the CARD network touches an intrinsic gene")

    rp = _csv(res, "replicon_gene_plasmidfinder.csv")
    need(rp.replicon.nunique() == 1, "08_results_template: only one PlasmidFinder replicon in the band")
    need(_i(v, "pf_band_default") == 0,
         "08_results_template / 11_limitations: no replicon reaches the band at PlasmidFinder's default thresholds")
    need(max(float(v["pf_pct_ST253_default"]), float(v["pf_pct_ST308_default"])) < 10,
         "05_results_q1: both exceptions depend on the template's 80% identity threshold")

    pc = _csv(res, "phenolink_cmh.csv")
    need(set(pc.loc[pc.n_strata < 2, "drug"]) == UNTESTABLE,
         "07_results_q3: the five untestable drugs are LVX, FEP, TZP, C/T, ATM")
    need(_i(v, "pl_named_strata_MEM") == 5, "07_results_q3: meropenem has five named-clone strata")
    need(v["pl_named_strata_positive"] == v["pl_named_strata_total"],
         "07_results_q3 / 10_discussion: every named-clone stratum shows a positive association")
    _mob_claims(need, res)
    return bad


def _mob_claims(need, res: Path) -> None:
    """09_mobsuite, and the plasmid lines of 05, 10 and 11."""
    car = _csv(res, "mob_carriage_by_clone.csv").rename(columns={"Unnamed: 0": "clone"}).set_index("clone")
    need(car.at["all", "pct_nonmobilizable"] > 50, "09: most reconstructed plasmids are predicted non-mobilizable")
    cl = car.loc[P.CLONES]
    hi, lo = cl.pct_any.idxmax(), cl.pct_any.idxmin()
    need(cl.at[hi, "lo"] > cl.at[lo, "hi"], "09: carriage differs between clones (extreme clones' Wilson CIs disjoint)")
    clu = _csv(res, "mob_cluster_by_clone.csv").set_index("cluster_id")
    need(clu.index[0] == "AE985", "09/10: AE985 is MOB-suite's commonest cluster")
    ae = clu.loc["AE985"]
    need(ae.mobility == "non-mobilizable" and ae.rep == "-" and ae.relaxase == "-",
         "09: MOB-suite lists AE985 as non-mobilizable with no replicon or relaxase")
    a788 = clu.loc["AE788", [f"pct_{c}" for c in P.CLONES + ["other"]]].astype(float).sort_values(ascending=False)
    need(list(a788.index[:2]) == ["pct_ST463", "pct_ST175"], "09: AE788 is commonest in ST463, then ST175")
    mg = _csv(res / "mob_g", "mob_g_genome.csv")
    gen = _csv(res, "mob_genome.csv").set_index("genome_id")
    need(bool((mg.set_index("genome_id").G_n.reindex(gen.index) == gen.n_plasmids_f).all()),
         "09: mob_g's -g counts equal the report tables' filtered counts, genome by genome")
    need(mg.G_AE985.sum() == 0, "09: -g removes every AE985 call")
    need(mg.G_AF876.sum() < 0.01 * mg.I_AF876.sum(), "09: -g removes nearly every AF876 call (<1% left)")
    ms = json.loads((res / "mob_g" / "mob_g_summary.json").read_text())
    need(ms["amr_on_plasmid_pct"]["G"] < ms["amr_on_plasmid_pct"]["I"], "09: -g moves acquired hits off plasmid contigs")
    man = json.loads((res / "RUN_MANIFEST_clones_analysis.json").read_text())
    need(man["mob_unmasked_contigs"] > 0, "09: some contigs move from chromosome to plasmid under -g")
    fam = _csv(res, "amr_location_by_family.csv").set_index("family")
    big = fam[fam.n >= 100]
    need(big.pct_plasmid.idxmax() == "blaKPC", "09: blaKPC has the highest plasmid share of families with >=100 hits")
    rest = big.drop(index="blaKPC")
    need((rest.pct_plasmid < 50).mean() > 0.5, "11: most other common families sit mainly on chromosome contigs")
    band = set(_csv(res, "replicon_gene_mobsuite_acquired.csv").replicon)
    need(band == {clu.at["AF876", "rep"]}, "09: the only in-band MOB-suite replicon is AF876's")
    reg = _csv(res, "mob_region.csv")
    need(bool(reg.present.astype(str).str.lower().eq("true").all()), "09: CP042268 region present in every assembly")
    un = reg[reg.called_ae985.astype(str).str.lower() == "false"]
    need(un.share_chromosome.min() >= 0.99, "09: in uncalled genomes >=99% of covered CP042268 bases are on chromosome contigs")
    dep = _csv(res, "mob_depth.csv")
    ch = dep[dep.group == "chromosome"]
    m = dep[dep.group == "AE985"].median_rel_depth.median()
    need(ch.q05.median() <= m <= ch.q95.median(), "09: AE985 depth lies within the chromosome contigs' range")
    fate = _csv(res, "pf_fate.csv").set_index("setting")
    t = fate.loc["template"]
    need(t.on_plasmid / t.n < 0.5, "05/09: most PlasmidFinder 80/80 hits lie on chromosome contigs")
    need(t.incq2_on_chromosome > t.other_on_chromosome, "09: most chromosome-contig PlasmidFinder hits are IncQ2_1")
    det = _csv(res, "pf_detection.csv")
    k = det[det.group == "blaKPC-carrying"]
    need(bool((k.pct < 10).all()), "10: PlasmidFinder misses nearly all blaKPC-carrying MOB-suite plasmids (<10%, both settings)")
    need(bool((det[det.group == "all"].pct < 10).all()), "09: PlasmidFinder rarely agrees with MOB-suite (<10% of plasmids detected)")
