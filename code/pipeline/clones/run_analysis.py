"""Every clone-study table from the screen outputs.

    conda activate base && python3 -m pipeline.clones.run_analysis
    conda activate base && CLONES_PARTIAL=1 python3 -m pipeline.clones.run_analysis   # dev only

Full mode raises if any screen is incomplete for any of the 7,620 genomes. Partial mode
restricts to genomes with every layer present and writes ONLY to results/clones/partial/,
so a partial table can never be mistaken for a final one.
"""
from __future__ import annotations

from pathlib import Path

import pandas as pd

from harness import provenance as PV   # pipeline/ is put on sys.path by pipeline/clones/__init__.py
from . import card as CA
from . import cohort as K
from . import cooccur as CO
from . import genes as G
from . import mob_g as MG
from . import mob_region as MR
from . import mobile as M
from . import paths as P
from . import phenolink as L
from . import plasmid_stats as PS
from . import plasmids as PL
from . import stats as S
from . import virulence as V

STEP = "clones_analysis"
DECLARED = ("descriptive clone contrasts; no model training; tests, thresholds and "
            "exposure maps pre-declared in docs/specs/2026-10-10-clone-comparative-design.md")


def dereplicate(df: pd.DataFrame, seed: int = P.SEED) -> pd.DataFrame:
    key = pd.DataFrame({"st": df.st.astype(str),
                        "country": df.country.fillna("<missing>").astype(str),
                        "year": df.year.fillna(-1).astype(int).astype(str)}, index=df.index)
    pick = key.groupby(["st", "country", "year"]).sample(n=1, random_state=seed).index
    return df.loc[sorted(pick)].reset_index(drop=True)


def assemble(strict: bool):
    coh = K.load_cohort()
    ids = list(coh.genome_id)
    calls, m1 = G.load_calls(ids, strict=strict)
    vf, m2 = V.load_layer("vfdb", ids, strict=strict)
    rep, m3 = M.replicons(ids, strict=strict)
    integ, m4 = M.integrons(ids, strict=strict)
    card, m5 = CA.load_card(ids, strict=strict)
    missing = set(m1) | set(m2) | set(m3) | set(m4) | set(m5)
    coh = coh[~coh.genome_id.isin(missing)].reset_index(drop=True)
    ids = list(coh.genome_id)

    acq = G.acquired(calls[calls.genome_id.isin(ids)])
    fam = G.family_matrix(acq, ids)
    allele = G.family_matrix(acq, ids, level="symbol")
    band = fam.loc[:, fam.mean().between(0.05, 0.95)]
    assert list(fam.index) == ids, "family matrix lost genomes"
    coh["burden"] = fam.sum(axis=1).to_numpy()
    coh["burden_band"] = band.sum(axis=1).to_numpy()
    coh["burden_allele"] = allele.sum(axis=1).to_numpy()

    cats = V.category_counts(vf, ids)
    assert list(cats.index) == ids, "virulence counts lost genomes"
    for c in cats.columns:
        coh[f"vf_{c}"] = cats[c].to_numpy()
    coh["vf_total"] = V.total_counts(vf, ids).to_numpy()
    genes_by = vf.groupby("genome_id").gene.apply(set)
    coh["exo_type"] = [V.exo_type(genes_by.get(g, set())) for g in ids]
    coh["n_replicons"] = (rep.groupby("genome_id").replicon.nunique()
                          .reindex(ids, fill_value=0).to_numpy())
    integ = integ.reindex(ids)
    assert integ.notna().all().all(), "integron table lost genomes"
    for k in M.KINDS:
        coh[f"integron_{k}"] = integ[k].astype(int).to_numpy()
    coh["has_integron"] = coh.integron_complete > 0
    carb = set(acq[acq.subclass.fillna("").str.contains("CARBAPENEM")].genome_id)
    coh["carbapenemase"] = coh.genome_id.isin(carb)
    card = card[card.genome_id.isin(ids)]
    cmat = CA.gene_matrix(card, ids)
    assert list(cmat.index) == ids, "CARD matrix lost genomes"
    coh["burden_card"] = CA.burden_template(cmat).to_numpy()

    counts = {"cohort": len(coh), "excluded_incomplete_screens": len(missing),
              "amr_db": G.db_version(P.AMRF_AUDITED), "families": int(fam.shape[1]),
              "families_in_band": int(band.shape[1]), "card_genes": int(cmat.shape[1]),
              "card_db": _card_db()}
    rmat = (pd.crosstab(rep.genome_id, rep.replicon).clip(upper=1)
            .reindex(ids, fill_value=0).astype(int))           # PlasmidFinder, genome x replicon
    return coh, fam, acq, counts, cmat, CA.gene_class(card), rmat


def _card_db() -> str:
    v = P.SCREEN_DIR["card"] / "VERSIONS.txt"
    lines = [l for l in v.read_text().splitlines() if l.startswith("card\t")] if v.exists() else []
    return lines[0] if lines else "unknown"


def _with_q(t: pd.DataFrame) -> pd.DataFrame:
    t = t.copy()
    t["q"] = S.bh(t.p.to_numpy())
    return t


def build() -> Path:
    out = P.tables_dir()
    out.mkdir(parents=True, exist_ok=True)
    coh, fam, acq, counts, cmat, cclass, rmat = assemble(strict=not P.partial())
    coh.to_csv(out / "cohort.csv", index=False)

    burden = ["burden", "burden_band", "burden_allele"]
    _with_q(pd.concat([S.one_vs_rest(coh, m) for m in burden])).to_csv(
        out / "burden_one_vs_rest.csv", index=False)
    pd.DataFrame([{"metric": m, **S.kruskal_clones(coh, m)} for m in burden]).to_csv(
        out / "burden_kruskal.csv", index=False)

    vfm = [c for c in coh.columns if c.startswith("vf_")]
    _with_q(pd.concat([S.one_vs_rest(coh, m) for m in vfm])).to_csv(
        out / "virulence_one_vs_rest.csv", index=False)
    pd.DataFrame([{"metric": m, **S.kruskal_clones(coh, m)} for m in vfm]).to_csv(
        out / "virulence_kruskal.csv", index=False)

    g = coh.groupby("clone")
    carriage = pd.DataFrame({
        "n": g.size(),
        "pct_exoS": g.exo_type.apply(lambda s: 100 * (s == "exoS").mean()),
        "pct_exoU": g.exo_type.apply(lambda s: 100 * (s == "exoU").mean()),
        "pct_exo_both": g.exo_type.apply(lambda s: 100 * (s == "both").mean()),
        "pct_integron": 100 * g.has_integron.mean(),
        "pct_any_replicon": g.n_replicons.apply(lambda s: 100 * (s > 0).mean()),
        "pct_carbapenemase": 100 * g.carbapenemase.mean(),
        "median_burden": g.burden.median(),
    }).reindex(P.CLONES + ["other"])
    carriage.to_csv(out / "carriage_by_clone.csv")

    common = fam.columns[fam.sum() >= 30]
    (fam[common].groupby(coh.clone.to_numpy()).mean() * 100).reindex(
        P.CLONES + ["other"]).to_csv(out / "family_prevalence_by_clone.csv")

    co = CO.run(fam, coh.st.to_numpy())
    co.to_csv(out / "cooccurrence.csv", index=False)
    d = dereplicate(coh)
    CO.run(fam.loc[d.genome_id], d.st.to_numpy()).to_csv(
        out / "cooccurrence_derep.csv", index=False)
    _with_q(pd.concat([S.one_vs_rest(d, m) for m in burden])).to_csv(
        out / "derep_burden_one_vs_rest.csv", index=False)

    # template layer (spec amendments 11-12): CARD burden, profiles, carriage, lineage-corrected CMH
    _with_q(S.one_vs_rest(coh, "burden_card")).to_csv(out / "burden_card_one_vs_rest.csv", index=False)
    pd.DataFrame([{"metric": "burden_card", **S.kruskal_clones(coh, "burden_card")}]).to_csv(
        out / "burden_card_kruskal.csv", index=False)
    CA.profiles(cmat, coh.set_index("genome_id").clone).to_csv(out / "card_profiles.csv", index=False)
    CA.gene_carriage(cmat, cclass, CA.oxa50_alleles()).to_csv(out / "card_gene_carriage.csv", index=False)
    CO.run(cmat, coh.st.to_numpy()).to_csv(out / "cooccurrence_card.csv", index=False)
    # template Supp. Fig. 3B: genes x replicons, both in 5-95%, Fisher p < 0.005 (+ CMH by ST).
    # PlasmidFinder now; the MOB-suite replicons follow the iiita return (Task 2)
    CO.cross(cmat, rmat, coh.st.to_numpy()).to_csv(
        out / "replicon_gene_plasmidfinder.csv", index=False)
    CO.cross(fam, rmat, coh.st.to_numpy()).to_csv(
        out / "replicon_gene_plasmidfinder_acquired.csv", index=False)
    # PlasmidFinder thresholds: the template's 80/80 is primary; PlasmidFinder's own defaults (90/60)
    # are the sensitivity setting. The 80/80 subset of the 80/60 run must reproduce the study screen.
    th = M.threshold_hits(list(coh.genome_id))
    t80 = th[(th.ident >= 80) & (th["cov"] >= 80)]
    assert (pd.crosstab(t80.genome_id, t80.gene).clip(upper=1).reindex(rmat.index, fill_value=0)
            .astype(int).equals(rmat)), "80/80 subset of the threshold run differs from the PlasmidFinder screen"
    M.replicon_thresholds(th, coh.set_index("genome_id").clone).to_csv(
        out / "plasmidfinder_thresholds.csv", index=False)
    pl_inputs, pl_counts = plasmid_tables(out, coh, acq, fam, cmat, co, th)
    pl_inputs.update(gtest_tables(out))

    labels = pd.read_csv(P.PHENO, dtype=str)
    clone_by = coh.set_index("genome_id").clone
    cmh, strata = L.run(labels, acq, L.load_mech(), clone_by)
    cmh.to_csv(out / "phenolink_cmh.csv", index=False)
    strata.to_csv(out / "phenolink_by_stratum.csv", index=False)

    inputs = PV.hash_inputs({"mlst": P.MLST, "qc_ids": P.QC_IDS, "metadata": P.META,
                             "phenotypes": P.PHENO, "mech": P.MECH, **pl_inputs})
    PV.write_run_manifest(out, STEP, DECLARED, inputs,
                          extra={**counts, **pl_counts, "partial": P.partial(), "derep_n": len(d),
                                 "seed": P.SEED, "regain_manifest_sha": _regain_sha()})
    return out


def _check_plasmids(contigs: pd.DataFrame, mob: pd.DataFrame, filtered: bool = False) -> None:
    """Every contig cluster has a MOB-typer row (plasmid_table raises otherwise) and every MOB-typer
    row has contigs: the two MOB-suite reports describe the same plasmids. `filtered` checks the -g
    run's contig labels (the _f columns) against the -g run's own mobtyper rows."""
    n = len(PL.plasmid_table(contigs, mob, filtered=filtered))
    assert n == len(mob), f"{n} contig-report plasmids vs {len(mob)} mobtyper rows"


def _depth_summary(rel: pd.DataFrame) -> pd.DataFrame:
    """Per genome and contig group: median, 5th and 95th percentile relative depth and contig count
    (figure C7-B). The chromosome median is 1 by construction; its q05-q95 is the reference spread."""
    g = rel.groupby(["genome_id", "group"]).rel_depth
    return pd.DataFrame({"median_rel_depth": g.median(), "q05": g.quantile(0.05),
                         "q95": g.quantile(0.95), "n_contigs": g.size()}).reset_index()


def plasmid_tables(out: Path, coh: pd.DataFrame, acq, fam, cmat, co, th):
    """MOB-suite section tables (figures C5-C8), per docs/research/2026-10-28-plasmid-methods-evidence.md.
    The filtered (_f) view is the cohort MOB-suite -g run (iiita job 2, P.MOB_G_DIR); raw stays primary.
    The heavy region step (mob_region) ran beforehand. The combined -g contig table and region hits
    are written to BW here and hashed into the manifest."""
    ids = list(coh.genome_id)
    clone = coh.set_index("genome_id").clone
    contigs_raw, _ = PL.load_contigs(ids)
    mob, _ = PL.load_mob(ids)
    g = MG.load_g_contigs(ids)
    g_path = P.MOB_G_DIR.parent / "g_contigs.tsv"
    g.to_csv(g_path, sep="\t", index=False)
    contigs = PL.apply_g(contigs_raw, g)
    mob_g, _ = PL.load_mob(ids, gdir=P.MOB_G_DIR)
    _check_plasmids(contigs, mob)
    _check_plasmids(contigs, mob_g, filtered=True)
    pl = PL.plasmid_table(contigs, mob)
    pl_f = PL.plasmid_table(contigs, mob_g, filtered=True)
    n_raw, n_f = PL.genome_counts(pl, ids), PL.genome_counts(pl_f, ids)
    pd.DataFrame({"genome_id": ids, "clone": clone.reindex(ids).to_numpy(),
                  "n_plasmids": n_raw.to_numpy(), "n_plasmids_f": n_f.to_numpy()}).to_csv(
        out / "mob_genome.csv", index=False)
    PS.carriage_by_clone(n_raw, n_f, pl, clone).to_csv(out / "mob_carriage_by_clone.csv")
    clusters = PS.cluster_by_clone(pl, contigs, th, clone, top=20)
    clusters.to_csv(out / "mob_cluster_by_clone.csv", index=False)
    PS.cluster_by_clone(pl, contigs, th, clone, top=None).to_csv(out / "mob_cluster_by_clone_all.csv", index=False)

    loc = PL.amr_location(acq, contigs)
    byfam = PS.amr_by_family(loc)
    byfam.to_csv(out / "amr_location_by_family.csv", index=False)
    PS.amr_by_clone_family(loc, clone, byfam.family).to_csv(
        out / "amr_location_by_clone_family.csv", index=False)
    PS.pair_same_plasmid(loc, co).to_csv(out / "pair_same_plasmid.csv", index=False)

    idx = K.assembly_index()
    depths = pd.concat([PL.contig_depths(idx[g], g) for g in ids], ignore_index=True)
    rel = PL.relative_depth(contigs, depths)
    _depth_summary(rel).to_csv(out / "mob_depth.csv", index=False)

    hits = MR.combine(P.MOB_REGION_DIR / "parts", ids)
    hits_path = P.MOB_REGION_DIR / "region_hits.tsv"
    hits.to_csv(hits_path, sep="\t", index=False)
    query = P.MOB_REGION_DIR / f"{MR.QUERY}.fasta"
    qlen = len("".join(query.read_text().splitlines()[1:]))
    MR.region_summary(hits, contigs, qlen).to_csv(out / "mob_region.csv", index=False)

    PS.pf_fate(th, contigs).to_csv(out / "pf_fate.csv", index=False)
    PS.pf_detection(th, pl, contigs, loc, list(clusters.cluster_id[:15])).to_csv(
        out / "pf_detection.csv", index=False)
    PS.pf_by_clone(th, pl, clone).to_csv(out / "pf_by_clone.csv")
    typed = pd.Series(clone.index.isin(pl.genome_id[pl.rep_types.map(len) > 0]), index=clone.index)
    agree = []
    for name, (mi, mc) in P.PF_THRESHOLDS.items():
        has = set(th.genome_id[(th.ident >= mi) & (th["cov"] >= mc)])
        pf = pd.Series(clone.index.isin(has), index=clone.index)
        agree.append({"setting": name, **PS.agreement(typed, pf)})
    pd.DataFrame(agree).to_csv(out / "pf_agreement.csv", index=False)

    # template Supp. Fig. 3B on MOB-suite replicons (register O19)
    mrep = PL.rep_matrix(mob, ids)
    CO.cross(cmat, mrep, coh.st.to_numpy()).to_csv(out / "replicon_gene_mobsuite.csv", index=False)
    CO.cross(fam, mrep, coh.st.to_numpy()).to_csv(out / "replicon_gene_mobsuite_acquired.csv", index=False)

    counts = {"mob_plasmids": len(pl), "mob_plasmids_f": len(pl_f),
              "mob_filter_db_n": len(pd.read_csv(P.MOB_FILTER_MANIFEST, sep="\t")),
              "mob_masked_contigs": int(((contigs.molecule_type == "plasmid")
                                         & (contigs.molecule_type_f == "chromosome")).sum()),
              "mob_unmasked_contigs": int(((contigs.molecule_type == "chromosome")
                                           & (contigs.molecule_type_f == "plasmid")).sum()),
              "depth_genomes": int(rel.genome_id.nunique()), "region_query": MR.QUERY,
              "region_qlen": qlen}
    return {"mob_g_contigs": g_path, "mob_filter_db": P.MOB_FILTER_MANIFEST,
            "mob_region_hits": hits_path, "mob_region_query": query}, counts


def _gtest_summary_rows(summary: dict, prefix: str = "") -> pd.DataFrame:
    """compare_summary.json flattened to key/value rows (nested keys joined with '.')."""
    rows = []
    for k, v in summary.items():
        key = f"{prefix}{k}"
        if isinstance(v, dict):
            rows += _gtest_summary_rows(v, key + ".").to_dict("records")
        else:
            rows.append({"key": key, "value": str(v)})
    return pd.DataFrame(rows, columns=["key", "value"])


def _truth_contigs(raw: pd.DataFrame, g: pd.DataFrame, posthoc: pd.DataFrame) -> pd.DataFrame:
    """One row per contig of the held-out complete genomes with its raw (I), -g (G) and post-hoc (P)
    MOB-suite label. P = raw plasmid not masked by the post-hoc rule."""
    t = raw.assign(acc=raw.contig_id.str.split().str[0], size=raw["size"].astype(int))
    t = t.rename(columns={"molecule_type": "I_type"})
    g = g.assign(acc=g.contig_id.str.split().str[0])[["genome_id", "acc", "molecule_type"]]
    t = t.merge(g.rename(columns={"molecule_type": "G_type"}), on=["genome_id", "acc"], how="left")
    m = posthoc.assign(masked=posthoc.masked.astype(str).str.lower() == "true")[["genome_id", "acc", "masked"]]
    t = t.merge(m, on=["genome_id", "acc"], how="left")
    if t.G_type.isna().any() or t.masked.isna().any():
        raise ValueError("truth contig missing from the -g run or the post-hoc table")
    t["P_type"] = t.I_type.where(~(t.masked & (t.I_type == "plasmid")), "chromosome")
    return t[["genome_id", "acc", "contig_id", "size", "I_type", "G_type", "P_type"]]


def gtest_tables(out: Path) -> dict:
    """The 220-genome -g test (docs/research/2026-10-27-mobsuite-chromosome-filter-test.md) as report
    tables: its summary (compare.py) and the per-genome truth-arm recovery (figure C7-A)."""
    import json
    W = P.MOB_GTEST_DIR
    _gtest_summary_rows(json.loads((W / "compare_summary.json").read_text())).to_csv(
        out / "mob_gtest_summary.csv", index=False)
    s = pd.read_csv(W / "sample.tsv", sep="\t", dtype=str)
    truth = list(s.genome_id[s.arm == "truth"])
    cols = ["contig_id", "size", "molecule_type"]
    read = lambda d, g: pd.read_csv(d / g / "contig_report.txt", sep="\t", dtype=str, keep_default_na=False,
                                    usecols=cols).assign(genome_id=g)
    raw = pd.concat([read(P.SCREEN_DIR["mobsuite"], g) for g in truth], ignore_index=True)
    gg = pd.concat([read(W / "run_G", g) for g in truth], ignore_index=True)
    ph = pd.read_csv(W / "posthoc_contigs.tsv", sep="\t", dtype={"genome_id": str, "acc": str},
                     keep_default_na=False)
    t = _truth_contigs(raw, gg, ph[ph.genome_id.isin(truth)])
    rec = PS.truth_recovery(t)
    p = PS.truth_recovery(t.assign(G_type=t.P_type))[["genome_id", "g_bp"]].rename(columns={"g_bp": "p_bp"})
    rec.merge(p, on="genome_id").to_csv(out / "mob_gtest_truth.csv", index=False)
    return {"mob_gtest_summary": W / "compare_summary.json", "mob_gtest_sample": W / "sample.tsv",
            "mob_gtest_posthoc": W / "posthoc_contigs.tsv"}


def _regain_sha() -> str | None:
    import hashlib
    m = P.tables_dir() / "regain" / "RUN_MANIFEST_clones_regain.json"
    return hashlib.sha256(m.read_bytes()).hexdigest() if m.exists() else None


if __name__ == "__main__":
    p = build()
    print(f"DONE tables -> {p}")
