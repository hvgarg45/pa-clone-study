"""ReGAIN (Bring Horvath et al. 2026, Bioinformatics, doi:10.1093/bioinformatics/btag505):
Bayesian-network co-occurrence on the CARD layer, with the template's parameters.

The template (Costa et al. 2026) ran ReGAIN v1.0.5, which is no longer retrievable; this
uses v1.8.0 (spec amendment 9). Genes in 5-95% of genomes, bnS, 500 bootstraps, 100
resamples. ReGAIN rejects special characters in variable names and any variable with a
single state, so names are sanitised reversibly and the band is applied to the exact
matrix handed over. The CMH analysis (cooccur.py) remains primary for co-transfer; ReGAIN
has no lineage correction and is the template-comparability arm.

--layer acquired (Task 10) runs the same settings on the AMRFinderPlus acquired families
behind cooccurrence.csv (intrinsic genes excluded by element name), because in
P. aeruginosa the CARD 5-95% band admits intrinsic OXA-50/PDC allele variants that the
template's all-acquired band did not; regain_vs_cmh.csv then sets each of those pairs'
ReGAIN arc beside its lineage-corrected CMH class.

    python3 -m pipeline.clones.regain_run [--smoke] [--layer card|acquired]
"""
from __future__ import annotations

import re
import subprocess
import tempfile
from pathlib import Path

import pandas as pd

REGAIN_N, REGAIN_R = 500, 100
REGAIN_LO, REGAIN_HI = 0.05, 0.95
REGAIN_ENV = Path.home() / "miniconda3/envs/regain"
BNS_MAX_GENES = 99          # README: bnS below 100 genes, bnL at 100 or more

_BAD = re.compile(r"[^A-Za-z0-9_]")


def sanitize(names) -> dict[str, str]:
    out, used = {}, set()
    for name in names:
        tok = _BAD.sub("_", str(name))
        if not tok[:1].isalpha():
            tok = "g_" + tok
        cand, k = tok, 2
        while cand in used:
            cand, k = f"{tok}_{k}", k + 1
        used.add(cand)
        out[name] = cand
    return out


def inputs(mat: pd.DataFrame, classes: pd.Series, lo: float = REGAIN_LO, hi: float = REGAIN_HI):
    n = len(mat)
    carriers = mat.sum()
    prev = carriers / n
    keep = [g for g in mat.columns
            if lo <= prev[g] <= hi and 1 <= carriers[g] <= n - 1]
    names = sanitize(keep)
    data = mat[keep].rename(columns=names).astype(int)
    meta = pd.DataFrame({"Gene": [names[g] for g in keep],
                         "GeneClass": [classes.get(g, "unknown") for g in keep]})
    return data, meta, names


def acquired_layer(calls: pd.DataFrame, ids) -> tuple[pd.DataFrame, pd.Series]:
    """Acquired AMRFinderPlus families restricted to cooccur.candidates, i.e. exactly the
    genes whose 66 pairs the CMH analysis tested; class = the family's commonest Class."""
    from . import cooccur as CO
    from . import genes as GN
    acq = GN.acquired(calls)
    fam = GN.family_matrix(acq, ids)
    keep = CO.candidates(fam)
    classes = (acq[acq.family.isin(keep)].groupby("family").cls
               .agg(lambda s: s.value_counts().index[0]))
    return fam[keep], classes


def compare_cmh(edges: pd.DataFrame, arcs: pd.DataFrame, cooc: pd.DataFrame) -> pd.DataFrame:
    """One row per pair of cooccurrence.csv: its CMH class beside ReGAIN's arc (if any, in
    either direction) and ReGAIN's CP and RR both ways (cp_ab = P(a|b), rr_ab = RR(a|b))."""
    pairs = {frozenset(p) for p in zip(cooc.gene_a, cooc.gene_b)}
    arc_by = {}
    for r in arcs.itertuples():
        k = frozenset((r.from_gene, r.to_gene))
        if k not in pairs:
            raise KeyError(f"arc {r.from_gene} -> {r.to_gene} is not a co-occurrence pair")
        arc_by.setdefault(k, r)                    # an undirected pair keeps its first arc
    e = edges.set_index(["gene_a", "gene_b"])
    rows = []
    for c in cooc.to_dict("records"):              # "class" is a keyword: no itertuples
        a, b = c["gene_a"], c["gene_b"]
        arc = arc_by.get(frozenset((a, b)))
        rows.append({"gene_a": a, "gene_b": b, "cmh_class": c["class"],
                     "or_crude": c["or_crude"], "or_cmh": c["or_cmh"],
                     "q_crude": c["q_crude"], "q_cmh": c["q_cmh"], "arc": arc is not None,
                     "arc_from": arc.from_gene if arc is not None else None,
                     "arc_to": arc.to_gene if arc is not None else None,
                     "arc_strength": float(arc.strength) if arc is not None else float("nan"),
                     "rr_ab": float(e.loc[(a, b), "rr"]), "rr_ba": float(e.loc[(b, a), "rr"]),
                     "cp_ab": float(e.loc[(a, b), "cp"]), "cp_ba": float(e.loc[(b, a), "cp"])})
    return pd.DataFrame(rows)


def command(matrix_csv: Path, meta_csv: Path, out: Path, n_genes: int, threads: int = 12,
            n: int = REGAIN_N, r: int = REGAIN_R) -> list[str]:
    mode = "bnS" if n_genes <= BNS_MAX_GENES else "bnL"
    return ["regain", mode, "-i", str(matrix_csv), "-M", str(meta_csv), "-o", str(out),
            "-T", str(threads), "-n", str(n), "-r", str(r)]


_ARCS_R = r"""
suppressMessages(library(bnlearn))
a <- commandArgs(TRUE)
s <- readRDS(a[1])
avg <- averaged.network(s, threshold = as.numeric(a[3]))
k <- as.data.frame(arcs(avg))
m <- merge(k, s, by = c("from", "to"), sort = FALSE)
write.csv(m[, c("from", "to", "strength", "direction")], a[2], row.names = FALSE)
"""


def network_arcs(rds: Path, name_map: dict[str, str], threshold: float = 0.5,
                 env: Path = REGAIN_ENV) -> pd.DataFrame:
    """The network ReGAIN draws: bnlearn averaged.network over its saved bootstrap strengths
    (network.rds), at the threshold bayesQueryGrain.r:186 hard-codes. ReGAIN's query table
    covers every pair, so the arcs are only recoverable here. An arc kept in both directions
    is undirected in the averaged network."""
    with tempfile.TemporaryDirectory() as d:
        script, out = Path(d) / "arcs.R", Path(d) / "arcs.csv"
        script.write_text(_ARCS_R)
        subprocess.run([str(env / "bin" / "Rscript"), str(script), str(rds), str(out),
                        str(threshold)], check=True, capture_output=True)
        a = pd.read_csv(out)
    inv = {tok: name for name, tok in name_map.items()}
    res = pd.DataFrame({"from_gene": a["from"].map(inv), "to_gene": a["to"].map(inv),
                        "strength": a.strength.astype(float),
                        "direction": a.direction.astype(float)})
    if res[["from_gene", "to_gene"]].isna().any().any():
        raise KeyError("network.rds has a variable missing from the name map")
    both = set(zip(res.from_gene, res.to_gene))
    res["undirected"] = [(b, a_) in both for a_, b in zip(res.from_gene, res.to_gene)]
    return res


def read_results(run_dir: Path, name_map: dict[str, str]) -> pd.DataFrame:
    """One row per directed pair, oriented as cooccur.pair_stats is.

    ReGAIN's Conditional_Probability is P(Gene_2 | Gene_1), so gene_a = Gene_2 and gene_b =
    Gene_1: cp = P(a|b) (the template's P(A|B)) and bdps = P(a|b)/P(b|a). ReGAIN's own
    Fold_Change is (RR(a|b)/RR(b|a)) / 2; the halving is in neither its README nor the
    template, so it is kept as fold_change_regain and fold_change is the documented ratio.
    """
    run_dir = Path(run_dir)
    inv = {tok: name for name, tok in name_map.items()}
    q = pd.read_csv(run_dir / "Query_Results.csv")
    ph = pd.read_csv(run_dir / "post_hoc_analysis.csv")
    ph = ph.rename(columns={"Gene_A": "Gene_1", "Gene_B": "Gene_2", "BDPS": "bdps",
                            "Fold_Change": "fold_change_regain"})
    d = q.merge(ph, on=["Gene_1", "Gene_2"], how="left")
    rev = q[["Gene_1", "Gene_2", "Relative_Risk_Mean"]].rename(
        columns={"Gene_1": "Gene_2", "Gene_2": "Gene_1", "Relative_Risk_Mean": "rr_reverse"})
    d = d.merge(rev, on=["Gene_1", "Gene_2"], how="left")
    out = pd.DataFrame({"gene_a": d.Gene_2.map(inv), "gene_b": d.Gene_1.map(inv),
                        "cp": d.Conditional_Probability_Mean.astype(float),
                        "rr": d.Relative_Risk_Mean.astype(float),
                        "bdps": d.bdps.astype(float),
                        "fold_change": (d.Relative_Risk_Mean / d.rr_reverse).astype(float),
                        "fold_change_regain": d.fold_change_regain.astype(float)})
    if out[["gene_a", "gene_b"]].isna().any().any():
        raise KeyError("ReGAIN output has a variable missing from the name map")
    rest = d.drop(columns=["Gene_1", "Gene_2", "Conditional_Probability_Mean",
                           "Relative_Risk_Mean", "bdps", "fold_change_regain", "rr_reverse"])
    return pd.concat([out, rest], axis=1)


def manifest_inputs(out: Path, tables: Path) -> dict[str, Path]:
    """What a run's manifest hashes: the cohort, and the matrix and metadata ReGAIN reads."""
    return {"cohort": Path(tables) / "cohort.csv",
            "matrix": Path(out) / "matrix.csv", "metadata": Path(out) / "metadata.csv"}


def export_inputs(layer: str, tables: Path) -> dict[str, Path]:
    """What the arc export reads besides network.rds: the CMH table, for the acquired layer."""
    return {"cooccurrence": Path(tables) / "cooccurrence.csv"} if layer == "acquired" else {}


def main(argv=None) -> int:
    import argparse
    import os
    import subprocess
    import time

    from harness import provenance as PV          # pipeline/ is on sys.path via clones/__init__.py
    from . import card as CA
    from . import paths as P

    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--smoke", action="store_true", help="-n 10 -r 10 into regain_smoke/")
    ap.add_argument("--threads", type=int, default=12)
    ap.add_argument("--arcs-only", action="store_true",
                    help="export the averaged-network arcs of an existing run; ReGAIN's "
                         "bootstrap is unseeded, so re-running would change the results")
    ap.add_argument("--layer", choices=["card", "acquired"], default="card",
                    help="card: the template's layer; acquired: AMRFinderPlus acquired families "
                         "(the cooccurrence.csv gene set), compared pair by pair with CMH")
    a = ap.parse_args(argv)
    n, r = (10, 10) if a.smoke else (REGAIN_N, REGAIN_R)
    stem = "regain" if a.layer == "card" else "regain_acquired"
    out = P.tables_dir() / (stem + ("_smoke" if a.smoke else ""))
    out.mkdir(parents=True, exist_ok=True)
    if a.arcs_only:
        return _export_arcs(out, a.layer)

    ids = list(pd.read_csv(P.tables_dir() / "cohort.csv", dtype={"genome_id": str}).genome_id)
    if a.layer == "card":
        calls, _ = CA.load_card(ids, strict=True)
        mat, classes = CA.gene_matrix(calls, ids), CA.gene_class(calls)
    else:
        from . import genes as GN
        calls, _ = GN.load_calls(ids, strict=True)
        mat, classes = acquired_layer(calls, ids)
    data, meta, names = inputs(mat, classes)
    data.index = ["g" + i for i in data.index]   # bnS reads row.names with type conversion
    data.to_csv(out / "matrix.csv", index_label="genome")
    meta.to_csv(out / "metadata.csv", index=False)
    pd.Series(names, name="token").rename_axis("gene").to_csv(out / "names.csv")

    cmd = command(out / "matrix.csv", out / "metadata.csv", out / "network",
                  n_genes=len(names), threads=a.threads, n=n, r=r)
    env = {**os.environ, "PATH": f"{REGAIN_ENV / 'bin'}:{os.environ.get('PATH', '')}"}
    t0 = time.time()
    with open(out / "regain.log", "w") as log:
        rc = subprocess.run(cmd + ["--no-viz"], cwd=out, env=env, stdout=log,
                            stderr=subprocess.STDOUT).returncode
    wall = round(time.time() - t0, 1)
    if rc != 0:
        raise SystemExit(f"regain exited {rc}; see {out / 'regain.log'}")
    edges = read_results(out, names)
    edges.to_csv(out / "regain_edges.csv", index=False)

    ver = subprocess.run(["regain", "-v"], capture_output=True, text=True, env=env)
    PV.write_run_manifest(
        out, "clones_regain",
        f"ReGAIN Bayesian-network co-occurrence on the {a.layer} layer",
        PV.hash_inputs(manifest_inputs(out, P.tables_dir())),
        extra={"regain_version": (ver.stdout or ver.stderr).strip().splitlines()[-1:],
               "layer": a.layer, "mode": cmd[1], "n_genes": len(names), "n_genomes": len(data),
               "bootstraps": n, "resamples": r, "threads": a.threads,
               "threshold": "0.5, hard-coded at regain/bayesQueryGrain.r:186",
               "smoke": a.smoke, "edges": len(edges), "wall_seconds": wall})
    print(f"DONE regain {cmd[1]} genes={len(names)} edges={len(edges)} wall={wall}s -> {out}")
    return _export_arcs(out, a.layer)


def _export_arcs(out: Path, layer: str = "card") -> int:
    import json
    s = pd.read_csv(out / "names.csv")
    arcs = network_arcs(out / "network.rds", dict(zip(s.gene, s.token)))
    arcs.to_csv(out / "regain_network_arcs.csv", index=False)
    man = out / "RUN_MANIFEST_clones_regain.json"
    from harness import provenance as PV
    from . import paths as P
    m = json.loads(man.read_text())
    sha, dirty = PV.git_state()
    m["network_arcs"] = {"n": len(arcs), "undirected": int(arcs.undirected.sum()),
                         "threshold": 0.5, "rule": "bnlearn averaged.network on network.rds",
                         "bootstrap_seeded": False, "git_sha": sha, "git_dirty": dirty,
                         "inputs": PV.hash_inputs({"network": out / "network.rds",
                                                   **export_inputs(layer, P.tables_dir())})}
    man.write_text(json.dumps(m, indent=2))
    print(f"ARCS {len(arcs)} ({int(arcs.undirected.sum())} in undirected pairs) -> "
          f"{out / 'regain_network_arcs.csv'}")
    if layer == "acquired":
        cmp_ = compare_cmh(pd.read_csv(out / "regain_edges.csv"), arcs,
                           pd.read_csv(P.tables_dir() / "cooccurrence.csv"))
        cmp_.to_csv(out / "regain_vs_cmh.csv", index=False)
        print(f"COMPARE {len(cmp_)} pairs, {int(cmp_.arc.sum())} with an arc -> "
              f"{out / 'regain_vs_cmh.csv'}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
