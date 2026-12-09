"""Cohort-wide MOB-suite -g return (iiita, 2026-11-16) against raw MOB-suite and the post-hoc rule.

Arms, per contig: I = raw mob_recon (iiita job 1, the primary layer); P = the post-hoc rule (mob_filter.py,
the filtered view until 2026-11-18); G = true mob_recon -g (iiita job 2, docs/research/iiita_mobsuite_g/).
Measures are those fixed in docs/research/2026-10-27-mobsuite-chromosome-filter-test.md and computed by
docs/research/mobsuite_gtest/compare.py on the 220-genome sample (plasmid = one primary cluster per genome;
classes AE985 / AF876 / other; P-vs-G agreement on any-plasmid status, exact count, acquired-AMR location,
blaKPC location), here applied to all 7,620 cohort genomes. The criteria are reported as measured values;
which filtered view the report uses is the researcher's decision, not made here.

    conda activate base
    python3 -m pipeline.clones.mob_g          # writes results/clones/mob_g/ + RUN_MANIFEST_clones_mob_g.json
"""
from __future__ import annotations

import json
from pathlib import Path

import pandas as pd

from harness import provenance as PV   # pipeline/ is put on sys.path by pipeline/clones/__init__.py
from . import genes as GE
from . import mob_filter as MF
from . import paths as P
from . import plasmid_stats as PS
from . import plasmids as PL

ARMS = ("I", "P", "G")
CLASSES = ("AE985", "AF876")
CRITERIA = {"any_plasmid_agree": 0.98, "count_agree": 0.95, "amr_location_agree": 0.98}
STRATA = ("closed, in filter database", "closed, held out (truth arm)", "not in filter database")
STEP, DECLARED = "clones_mob_g", "cohort MOB-suite -g return (iiita) vs raw and post-hoc"


def three_arms(raw: pd.DataFrame, masked: set, g: pd.DataFrame) -> pd.DataFrame:
    """One row per contig with I/P/G molecule type and primary cluster. P is raw with masked contigs
    turned chromosomal (register O6, as plasmids.apply_mask); G is read from the -g contig_report."""
    m = PL.apply_mask(raw, masked)
    t = m.rename(columns={"molecule_type": "I_type", "cluster_id": "I_cluster",
                          "molecule_type_f": "P_type", "cluster_id_f": "P_cluster"})[
        ["genome_id", "contig", "size", "I_type", "I_cluster", "P_type", "P_cluster"]]
    gg = g.rename(columns={"molecule_type": "G_type", "cluster_id": "G_cluster"})[
        ["genome_id", "contig", "G_type", "G_cluster"]]
    j = t.merge(gg, on=["genome_id", "contig"], how="outer", indicator=True)
    if not (j._merge == "both").all():
        bad = j[j._merge != "both"].iloc[0]
        raise ValueError(f"contig sets differ between raw and -g, e.g. {bad.genome_id} {bad.contig}")
    return j.drop(columns="_merge")


def per_genome(t: pd.DataFrame, arm: str, ids) -> pd.DataFrame:
    """Plasmids (distinct primary clusters) per genome for one arm, by class; absent genomes are 0."""
    ids = [str(i) for i in ids]
    k = t.loc[t[f"{arm}_type"] == "plasmid", ["genome_id", f"{arm}_cluster"]].drop_duplicates()
    out = pd.DataFrame(index=pd.Index(ids, name="genome_id"))
    out[f"{arm}_n"] = k.groupby("genome_id").size()
    for c in CLASSES:
        out[f"{arm}_{c}"] = k[k[f"{arm}_cluster"] == c].groupby("genome_id").size()
    out[f"{arm}_other"] = k[~k[f"{arm}_cluster"].isin(CLASSES)].groupby("genome_id").size()
    return out.fillna(0).astype(int)


def _agree(g: pd.DataFrame, a: pd.DataFrame) -> dict:
    kp = a[a.family == "blaKPC"]
    return {"n_genomes": int(len(g)),
            "any_plasmid_agree": float(((g.P_n > 0) == (g.G_n > 0)).mean()) if len(g) else float("nan"),
            "count_agree": float((g.P_n == g.G_n).mean()) if len(g) else float("nan"),
            "amr_location_agree": float((a.P_type == a.G_type).mean()) if len(a) else float("nan"),
            "n_amr_hits": int(len(a)),
            "kpc_location_agree_all": bool((kp.P_type == kp.G_type).all()),
            "n_kpc_hits": int(len(kp)),
            "criteria": dict(CRITERIA)}


def agreement(g: pd.DataFrame, amr: pd.DataFrame) -> dict:
    """P vs G on the pre-declared criteria, for the cohort and for each stratum (measured, not decided)."""
    out = {"all": _agree(g, amr)}
    for s in g.stratum.unique():
        ids = set(g.index[g.stratum == s])
        out[s] = _agree(g[g.stratum == s], amr[amr.genome_id.isin(ids)])
    return out


def stratum(ids, filter_db: set, truth: set) -> pd.Series:
    ids = [str(i) for i in ids]
    return pd.Series([STRATA[0] if i in filter_db else STRATA[1] if i in truth else STRATA[2] for i in ids],
                     index=ids, name="stratum")


def carriage_by_clone(g: pd.DataFrame, clone: pd.Series) -> pd.DataFrame:
    """% of genomes with >= 1 plasmid per clone under each arm, Wilson 95% (spec, Definitions)."""
    rows = []
    for name, idx in PS._groups(clone.reindex(g.index)):
        row = {"clone": name, "n": len(idx)}
        for a in ARMS:
            k = int((g.loc[idx, f"{a}_n"] > 0).sum())
            row[f"pct_{a}"], row[f"lo_{a}"], row[f"hi_{a}"] = PS._pct(k, len(idx))
        rows.append(row)
    return pd.DataFrame(rows)


def amr_by_family(a: pd.DataFrame, min_n: int = 10) -> pd.DataFrame:
    """% of acquired hits on plasmid contigs per family (>= min_n hits, register O9), under each arm."""
    rows = []
    for fam, x in a.groupby("family"):
        if len(x) < min_n:
            continue
        rows.append({"family": fam, "n": len(x),
                     **{f"pct_{k}": 100 * float((x[f"{k}_type"] == "plasmid").mean()) for k in ARMS}})
    return pd.DataFrame(rows).sort_values("n", ascending=False).reset_index(drop=True)


def load_g_contigs(ids, gdir: Path = P.MOB_G_DIR) -> pd.DataFrame:
    missing = [g for g in ids if not (Path(gdir) / g / "contig_report.txt").is_file()]
    if missing:
        raise RuntimeError(f"{len(missing)} genomes have no -g contig_report, e.g. {missing[:3]}")
    return pd.concat([PL.read_contigs(Path(gdir) / g, g) for g in ids], ignore_index=True)


def check_counts(g: pd.DataFrame, gen: pd.DataFrame) -> None:
    """Per-genome plasmid counts here must equal run_analysis's mob_genome.csv: raw (I) against
    n_plasmids, and -g (G) against n_plasmids_f, which is the cohort -g run since 2026-11-18."""
    assert (g.I_n.to_numpy() == gen.n_plasmids.to_numpy()).all(), "raw plasmid counts differ from mob_genome.csv"
    assert (g.G_n.to_numpy() == gen.n_plasmids_f.to_numpy()).all(), "-g counts differ from mob_genome.csv"


def main() -> Path:
    out = P.tables_dir() / "mob_g"
    out.mkdir(parents=True, exist_ok=True)
    gen = pd.read_csv(P.tables_dir() / "mob_genome.csv", dtype={"genome_id": str})
    ids = list(gen.genome_id)
    clone = gen.set_index("genome_id").clone
    raw, _ = PL.load_contigs(ids)
    filt = MF.combine(P.MOB_FILTER_DIR / "parts", ids)
    t = three_arms(raw, MF.masked_set(filt), load_g_contigs(ids))
    man = pd.read_csv(P.MOB_FILTER_MANIFEST, sep="\t", dtype={"genome_id": str})
    smp = pd.read_csv(P.MOB_GTEST_DIR / "sample.tsv", sep="\t", dtype={"genome_id": str})
    st = stratum(ids, set(man.genome_id), set(smp.genome_id[smp.arm == "truth"]))
    g = pd.concat([per_genome(t, a, ids) for a in ARMS], axis=1).join(st).join(clone)
    check_counts(g, gen)
    g.to_csv(out / "mob_g_genome.csv")

    calls, missing = GE.load_calls(ids)
    assert not missing, missing[:3]
    acq = GE.acquired(calls)
    lab = t.set_index(["genome_id", "contig"])[[f"{a}_type" for a in ARMS]]
    a = acq.join(lab, on=["genome_id", "contig"])
    assert a.I_type.notna().all(), "acquired hit on a contig MOB-suite never saw"
    a = a.join(st, on="genome_id")

    summ = {"agreement_P_vs_G": agreement(g, a),
            "any_plasmid_pct": {s: {k: round(100 * float((g.loc[g.stratum.eq(s) | (s == "all"), f"{k}_n"] > 0)
                                                         .mean()), 1) for k in ARMS} for s in ("all",) + STRATA},
            "plasmids": {k: {"total": int(g[f"{k}_n"].sum()), **{c: int(g[f"{k}_{c}"].sum())
                                                                for c in CLASSES + ("other",)}} for k in ARMS},
            "amr_on_plasmid_pct": {k: round(100 * float((a[f"{k}_type"] == "plasmid").mean()), 1) for k in ARMS},
            "n_acquired_hits": int(len(a)),
            "kpc_on_plasmid": {k: int(((a.family == "blaKPC") & (a[f"{k}_type"] == "plasmid")).sum())
                               for k in ARMS},
            "n_kpc_hits": int((a.family == "blaKPC").sum()),
            "contigs": {"I_plasmid": int((t.I_type == "plasmid").sum()),
                        "I_plasmid_to_chromosome_P": int(((t.I_type == "plasmid") & (t.P_type == "chromosome")).sum()),
                        "I_plasmid_to_chromosome_G": int(((t.I_type == "plasmid") & (t.G_type == "chromosome")).sum()),
                        "I_chromosome_to_plasmid_G": int(((t.I_type == "chromosome") & (t.G_type == "plasmid")).sum())},
            "strata_n": g.stratum.value_counts().to_dict()}
    (out / "mob_g_summary.json").write_text(json.dumps(summ, indent=2))
    carriage_by_clone(g, clone).to_csv(out / "mob_g_carriage_by_clone.csv", index=False)
    amr_by_family(a).to_csv(out / "mob_g_amr_by_family.csv", index=False)
    inputs = PV.hash_inputs({"mob_genome": P.tables_dir() / "mob_genome.csv",
                             "filter_manifest": P.MOB_FILTER_MANIFEST,
                             "gtest_sample": P.MOB_GTEST_DIR / "sample.tsv",
                             "g_archive": P.MOB_G_DIR.parent / "iiita_return_g.tar.gz"})
    PV.write_run_manifest(out, STEP, DECLARED, inputs, extra={"n_genomes": len(ids)})
    print(json.dumps(summ, indent=2))
    return out


if __name__ == "__main__":
    main()
