"""Report tables for the clone study, each built from its result file at build time.

A table id here is the id of a `::: {.table id=…}` block in the report text. Cells are
pre-formatted strings, so what the reader sees is exactly what the formatter produced.
"""
from __future__ import annotations

import json
import re
from pathlib import Path
from typing import Callable

import pandas as pd

from pipeline.clones import paths as P
from pipeline.clones.report.values import fmt_ci, fmt_d, fmt_int, fmt_or, fmt_pct, fmt_q, _csv

ORDER = P.CLONES + ["other"]
CLASS_RULE = {
    "co-transfer": "within-ST OR > 1 (CMH q < 0.05, CI above 1)",
    "clonal": "crude q < 0.05, within-ST not significant",
    "exclusion": "within-ST OR < 1 (CMH q < 0.05, CI below 1)",
    "none": "neither crude nor within-ST significant",
    "untestable": "fewer than 2 ST strata with ≥5 carriers and ≥5 non-carriers of both genes",
}


def _vf(metric: str) -> str:
    return "total" if metric == "vf_total" else metric.removeprefix("vf_")


def _abricate_db(path: Path, db: str) -> str:
    for line in path.read_text().splitlines():
        f = line.split("\t")
        if f[0] == db:
            return f"{f[0].upper() if db != 'plasmidfinder' else 'PlasmidFinder'}, {int(f[1]):,} sequences, dated {f[3]}"
    raise KeyError(db)


def _version(path: Path, pat: str) -> str:
    m = re.search(pat, path.read_text(), re.M)
    if not m:
        raise KeyError(f"{pat} not in {path}")
    return m.group(1)


def screens(res: Path) -> pd.DataFrame:
    sd = P.SCREEN_DIR
    abr = sd["card"] / "VERSIONS.txt"
    amr = (sd["amrfinder"] / "DB_VERSION.txt").read_text().split()
    amr_ver = next(x.split("=")[1] for x in amr if x.startswith("amrfinder="))
    rg = json.loads((res / "regain/RUN_MANIFEST_clones_regain.json").read_text())
    rows = [
        ("Resistance genes (primary layer)", "AMRFinderPlus", amr_ver,
         f"database {amr[0]}; organism option P. aeruginosa"),
        ("Resistance genes (template layer)", "ABRicate", _version(abr, r"^abricate (\d\S*)"),
         _abricate_db(abr, "card") + "; 80% identity, 80% coverage"),
        ("Virulence genes", "ABRicate", _version(sd["vfdb"] / "VERSIONS.txt", r"^abricate (\d\S*)"),
         _abricate_db(sd["vfdb"] / "VERSIONS.txt", "vfdb")),
        ("Plasmid replicons", "ABRicate", _version(sd["plasmidfinder"] / "VERSIONS.txt", r"^abricate (\d\S*)"),
         _abricate_db(sd["plasmidfinder"] / "VERSIONS.txt", "plasmidfinder")),
        ("Integrons", "IntegronFinder",
         _version(sd["integronfinder"] / "VERSIONS.txt", r"^integron_finder version (\d\S*)"), "built-in models"),
        ("Bayesian-network co-occurrence", "ReGAIN", rg["regain_version"][0].split()[-1],
         f"mode {rg['mode']}, {rg['bootstraps']} bootstraps, {rg['resamples']} resamples"),
        ("Plasmid reconstruction", "MOB-suite (mob_recon)", "3.1.9",
         f"database distributed with 3.1.9 ({fmt_int(len(pd.read_csv(P.MOB_DB / 'clusters.txt', sep=chr(9))))} reference plasmids); default settings"),
    ]
    return pd.DataFrame(rows, columns=["layer", "tool", "version", "database and settings"])


def clone_sizes(res: Path) -> pd.DataFrame:
    coh = _csv(res, "cohort.csv")
    n = len(coh)
    cont = ["Europe", "Asia", "North America", "South America", "Africa", "Oceania"]
    rows = []
    for c in ORDER:
        g = coh[coh.clone == c]
        r = {"clone": c, "genomes": fmt_int(len(g)), "% of cohort": fmt_pct(100 * len(g) / n)}
        for k in cont:
            r[k] = fmt_pct(100 * (g.continent == k).mean())
        r["no country"] = fmt_pct(100 * g.continent.isna().mean())
        rows.append(r)
    return pd.DataFrame(rows)


def _ovr(res: Path, name: str, metric: str) -> pd.DataFrame:
    d = _csv(res, name)
    d = d[d.metric == metric].sort_values("cliffs_delta", ascending=False)
    return pd.DataFrame({
        "clone": d.clone, "genomes": d.n.map(fmt_int),
        "median": d["median"].map(lambda x: f"{x:g}"), "median, rest": d.median_rest.map(lambda x: f"{x:g}"),
        "difference [95% CI]": [f"{m:g} [{lo:g}, {hi:g}]" for m, lo, hi in zip(d.median_diff, d.ci_lo, d.ci_hi)],
        "Cliff's δ": d.cliffs_delta.map(fmt_d), "q": d.q.map(fmt_q),
    })


def burden_ovr(res: Path) -> pd.DataFrame:
    return _ovr(res, "burden_one_vs_rest.csv", "burden")


def card_burden_ovr(res: Path) -> pd.DataFrame:
    return _ovr(res, "burden_card_one_vs_rest.csv", "burden_card")


def burden_derep(res: Path) -> pd.DataFrame:
    a = _csv(res, "burden_one_vs_rest.csv").query("metric == 'burden'").set_index("clone")
    b = _csv(res, "derep_burden_one_vs_rest.csv").query("metric == 'burden'").set_index("clone")
    cl = a.sort_values("cliffs_delta", ascending=False).index
    return pd.DataFrame({
        "clone": cl, "genomes, all": a.loc[cl, "n"].map(fmt_int).values,
        "genomes, dereplicated": b.loc[cl, "n"].map(fmt_int).values,
        "δ, all": a.loc[cl, "cliffs_delta"].map(fmt_d).values,
        "δ, dereplicated": b.loc[cl, "cliffs_delta"].map(fmt_d).values,
    })


def burden_definitions(res: Path) -> pd.DataFrame:
    k = _csv(res, "burden_kruskal.csv").set_index("metric")
    ck = _csv(res, "burden_card_kruskal.csv").set_index("metric")
    lab = {"burden": "acquired families (primary)", "burden_band": "acquired families in the 5–95% band",
           "burden_allele": "acquired alleles", "burden_card": "all CARD genes (template)"}
    rows = [(lab[m], f"{k.at[m, 'H']:,.1f}", fmt_d(k.at[m, "epsilon_sq"]), fmt_int(k.at[m, "n"]))
            for m in k.index]
    rows.append((lab["burden_card"], f"{ck.at['burden_card', 'H']:,.1f}",
                 fmt_d(ck.at["burden_card", "epsilon_sq"]), fmt_int(ck.at["burden_card", "n"])))
    return pd.DataFrame(rows, columns=["burden definition", "Kruskal–Wallis H", "ε²", "genomes"])


def carriage(res: Path) -> pd.DataFrame:
    c = _csv(res, "carriage_by_clone.csv").set_index("clone").loc[ORDER]
    return pd.DataFrame({
        "clone": c.index, "genomes": c.n.map(fmt_int).values,
        "exoS (%)": c.pct_exoS.map(fmt_pct).values, "exoU (%)": c.pct_exoU.map(fmt_pct).values,
        "both (%)": c.pct_exo_both.map(fmt_pct).values,
        "complete integron (%)": c.pct_integron.map(fmt_pct).values,
        "any replicon (%)": c.pct_any_replicon.map(fmt_pct).values,
        "carbapenemase (%)": c.pct_carbapenemase.map(fmt_pct).values,
        "median acquired families": c.median_burden.map(lambda x: f"{x:g}").values,
    })


def virulence_eps2(res: Path) -> pd.DataFrame:
    k = _csv(res, "virulence_kruskal.csv").sort_values("epsilon_sq", ascending=False)
    return pd.DataFrame({"VFDB class": k.metric.map(_vf), "Kruskal–Wallis H": k.H.map(lambda x: f"{x:,.1f}"),
                         "ε²": k.epsilon_sq.map(fmt_d), "p": k.p.map(fmt_q)})


def _classes(df: pd.DataFrame, order: list[str]) -> pd.DataFrame:
    vc = df["class"].value_counts()
    return pd.DataFrame([(c, fmt_int(vc.get(c, 0)), CLASS_RULE[c]) for c in order if c in vc.index or c != "untestable"],
                        columns=["class", "pairs", "rule"])


def cooc_classes(res: Path) -> pd.DataFrame:
    return _classes(_csv(res, "cooccurrence.csv"), ["co-transfer", "clonal", "exclusion", "none", "untestable"])


def card_pair_classes(res: Path) -> pd.DataFrame:
    return _classes(_csv(res, "cooccurrence_card.csv"), ["untestable", "co-transfer", "clonal", "none", "exclusion"])


def _pairs(d: pd.DataFrame) -> pd.DataFrame:
    return pd.DataFrame({
        "gene A": d.gene_a, "gene B": d.gene_b, "both": d.n11.map(fmt_int),
        "crude OR": d.or_crude.map(fmt_or), "within-ST OR [95% CI]": [
            f"{fmt_or(o)} {fmt_ci(lo, hi)}" for o, lo, hi in zip(d.or_cmh, d.cmh_lo, d.cmh_hi)],
        "testable strata": d.n_testable_strata.map(fmt_int), "q (within ST)": d.q_cmh.map(fmt_q),
    })


def cooc_top(res: Path) -> pd.DataFrame:
    d = _csv(res, "cooccurrence.csv")
    return _pairs(d[d["class"] == "co-transfer"].sort_values("or_cmh", ascending=False).head(10))


def cooc_clonal(res: Path) -> pd.DataFrame:
    d = _csv(res, "cooccurrence.csv")
    d = d[d["class"] == "clonal"].sort_values("or_crude", ascending=False)
    t = _pairs(d)
    t.insert(4, "q (crude)", d.q_crude.map(fmt_q).values)
    return t


def cooc_exclusion(res: Path) -> pd.DataFrame:
    d = _csv(res, "cooccurrence.csv")
    return _pairs(d[d["class"] == "exclusion"])


def _or_cell(r) -> str:
    if r.n_exposed == 0:
        return "n/a (0 exposed)"
    s = f"{fmt_or(r.or_cmh)} {fmt_ci(r.cmh_lo, r.cmh_hi)}"
    return s if r.q_cmh < 0.05 else f"{s}, q {fmt_q(r.q_cmh)}"


def _phenolink(res: Path, testable: bool) -> pd.DataFrame:
    d = _csv(res, "phenolink_cmh.csv")
    d = d[(d.n_strata >= 2) == testable]
    rows = []
    for drug, g in d.groupby("drug", sort=False):
        g = g.set_index("exposure")
        r = {"drug": drug.replace("_", "/"), "strata": fmt_int(g.at["any", "n_strata"]),
             "genomes": fmt_int(g.at["any", "n"])}
        if testable:
            r["strata used"] = g.at["any", "strata"].replace(";", ", ")
        for e in ("any", "acquired", "chromosomal"):
            r[f"{e}: OR [95% CI]"] = _or_cell(g.loc[e])
        rows.append(r)
    return pd.DataFrame(rows)


def phenolink(res: Path) -> pd.DataFrame:
    return _phenolink(res, True)


def phenolink_untestable(res: Path) -> pd.DataFrame:
    return _phenolink(res, False)


def regain_vs_cmh(res: Path) -> pd.DataFrame:
    d = _csv(res, "regain_acquired/regain_vs_cmh.csv")
    rows = []
    for c in ["clonal", "co-transfer", "exclusion", "none"]:
        g = d[d.cmh_class == c]
        if len(g):
            rows.append((c, fmt_int(len(g)), fmt_int(g.arc.sum()), fmt_int((~g.arc).sum())))
    return pd.DataFrame(rows, columns=["CMH class", "pairs", "ReGAIN arc", "no arc"])


def regain_arc_types(res: Path) -> pd.DataFrame:
    arcs = _csv(res, "regain/regain_network_arcs.csv")
    intr = _csv(res, "card_gene_carriage.csv").set_index("gene").intrinsic.astype(str).str.lower().eq("true")
    k = arcs.from_gene.map(intr).astype(int) + arcs.to_gene.map(intr).astype(int)
    lab = {0: "both acquired", 1: "one intrinsic end", 2: "both intrinsic"}
    vc = k.value_counts()
    return pd.DataFrame([(lab[i], fmt_int(vc.get(i, 0))) for i in (0, 1, 2)], columns=["arc type", "arcs"])


def regain_top_arcs(res: Path) -> pd.DataFrame:
    arcs = _csv(res, "regain/regain_network_arcs.csv")
    e = _csv(res, "regain/regain_edges.csv")
    intr = _csv(res, "card_gene_carriage.csv").set_index("gene").intrinsic.astype(str).str.lower().eq("true")
    a = arcs[~arcs.from_gene.map(intr) & ~arcs.to_gene.map(intr)]
    # regain_edges: cp/rr are for gene_a given gene_b, i.e. the arc from -> to reads gene_a = to, gene_b = from
    m = a.merge(e, left_on=["to_gene", "from_gene"], right_on=["gene_a", "gene_b"], how="left")
    m = m.sort_values("rr", ascending=False).head(10)
    return pd.DataFrame({"from": m.from_gene, "to": m.to_gene, "bootstrap strength": m.strength.map(lambda x: f"{x:.2f}"),
                         "ReGAIN P(to | from)": m.cp.map(lambda x: f"{x:.2f}"), "ReGAIN RR": m.rr.map(fmt_or)})


def _replicon(res: Path, name: str, layer: str) -> dict:
    d = _csv(res, name)
    intr = _csv(res, "card_gene_carriage.csv").set_index("gene").intrinsic.astype(str).str.lower().eq("true")
    sig = d[d.template_sig.astype(str).str.lower() == "true"]
    n_intr = int(sig.gene.map(intr).fillna(False).astype(bool).sum()) if layer == "CARD genes" else 0
    vc = sig["class"].value_counts()
    return {"gene layer": layer, "replicons in band": fmt_int(d.replicon.nunique()), "genes tested": fmt_int(len(d)),
            "flagged by the template rule": fmt_int(len(sig)),
            "of which intrinsic": fmt_int(n_intr) if layer == "CARD genes" else "—",
            "within-ST class of flagged pairs": ", ".join(f"{k} {v}" for k, v in vc.items())}


def replicon_summary(res: Path) -> pd.DataFrame:
    return pd.DataFrame([_replicon(res, "replicon_gene_plasmidfinder.csv", "CARD genes"),
                         _replicon(res, "replicon_gene_plasmidfinder_acquired.csv", "acquired families")])


def mob_replicon_summary(res: Path) -> pd.DataFrame:
    return pd.DataFrame([_replicon(res, "replicon_gene_mobsuite.csv", "CARD genes"),
                         _replicon(res, "replicon_gene_mobsuite_acquired.csv", "acquired families")])


def pf_thresholds(res: Path) -> pd.DataFrame:
    """PlasmidFinder 80/80 (template) vs 90/60 (PlasmidFinder CLI defaults), with MOB-suite agreement."""
    th = _csv(res, "plasmidfinder_thresholds.csv").set_index("setting")
    fate = _csv(res, "pf_fate.csv").set_index("setting")
    det = _csv(res, "pf_detection.csv")
    agr = _csv(res, "pf_agreement.csv").set_index("setting")
    rows = []
    for s, lab in (("template", "80/80 (template)"), ("plasmidfinder_default", "90/60 (PlasmidFinder default)")):
        d = det[det.setting == s].set_index("group")
        f, a, t = fate.loc[s], agr.loc[s], th.loc[s]
        rows.append({
            "setting": lab, "hits": fmt_int(t.hits), "genomes with a hit (%)": fmt_pct(t.pct_genomes),
            "IncQ2_1 hits": fmt_int(t.IncQ2_1), "replicons in the 5–95% band": fmt_int(t.n_band),
            "hits on MOB-suite plasmid contigs (%)": fmt_pct(100 * f.on_plasmid / f.n),
            "MOB-suite plasmids with a hit": f"{fmt_int(d.at['all', 'detected'])} / {fmt_int(d.at['all', 'n'])}",
            "AMR-carrying": f"{fmt_int(d.at['AMR-carrying', 'detected'])} / {fmt_int(d.at['AMR-carrying', 'n'])}",
            "blaKPC-carrying": f"{fmt_int(d.at['blaKPC-carrying', 'detected'])} / {fmt_int(d.at['blaKPC-carrying', 'n'])}",
            "genome agreement (%), kappa": f"{fmt_pct(100 * a.p_obs)}, {a.kappa:.2f}",
        })
    return pd.DataFrame(rows)


FOCAL = ["ST235", "ST244", "ST111", "ST274", "ST357"]


def focal(res: Path) -> pd.DataFrame:
    prof = _csv(res, "card_profiles.csv")
    car = _csv(res, "carriage_by_clone.csv").set_index("clone")
    cb = _csv(res, "burden_card_one_vs_rest.csv").set_index("clone")
    vo = _csv(res, "virulence_one_vs_rest.csv")
    rows = []
    for c in FOCAL:
        cnt = prof[c]
        v = vo[vo.clone == c]
        tot = v[v.metric == "vf_total"].iloc[0]
        cls = v[v.metric != "vf_total"].assign(a=lambda x: x.cliffs_delta.abs()).sort_values("a", ascending=False).iloc[0]
        rows.append({
            "clone": c, "CARD profiles": fmt_int((cnt > 0).sum()),
            "own top-30 cover (%)": fmt_pct(100 * cnt.sort_values(ascending=False).head(30).sum() / car.at[c, "n"]),
            "CARD genes, δ": fmt_d(cb.at[c, "cliffs_delta"]),
            "virulence total, median vs rest (δ)": f"{tot['median']:g} vs {tot.median_rest:g} ({fmt_d(tot.cliffs_delta)})",
            "largest class difference (δ)": f"{_vf(cls.metric)} {cls['median']:g} vs {cls.median_rest:g} ({fmt_d(cls.cliffs_delta)})",
        })
    return pd.DataFrame(rows)


TABLES: dict[str, Callable[[Path], pd.DataFrame]] = {
    "screens": screens, "clone_sizes": clone_sizes,
    "burden_ovr": burden_ovr, "burden_derep": burden_derep, "burden_definitions": burden_definitions,
    "carriage": carriage, "virulence_eps2": virulence_eps2,
    "cooc_classes": cooc_classes, "cooc_top": cooc_top, "cooc_clonal": cooc_clonal, "cooc_exclusion": cooc_exclusion,
    "phenolink": phenolink, "phenolink_untestable": phenolink_untestable,
    "card_burden_ovr": card_burden_ovr, "card_pair_classes": card_pair_classes,
    "regain_arc_types": regain_arc_types, "regain_top_arcs": regain_top_arcs, "regain_vs_cmh": regain_vs_cmh,
    "replicon_summary": replicon_summary, "focal": focal,
    "mob_replicon_summary": mob_replicon_summary, "pf_thresholds": pf_thresholds,
}


def _cell(x) -> str:
    return str(x).replace("|", "\\|").replace("\n", " ")


def to_pipe(df: pd.DataFrame) -> str:
    cols = [_cell(c) for c in df.columns]
    lines = ["| " + " | ".join(cols) + " |", "|" + "|".join("---" for _ in cols) + "|"]
    lines += ["| " + " | ".join(_cell(v) for v in row) + " |" for row in df.itertuples(index=False)]
    return "\n".join(lines)
