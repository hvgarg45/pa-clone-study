import re
from pathlib import Path

import numpy as np
import pytest
import pandas as pd

from pipeline.clones import regain_run as G

TOKEN = re.compile(r"^[A-Za-z][A-Za-z0-9_]*$")


def test_sanitize_unique_and_reversible():
    names = ["aac(6')-Ib", "aac(6')_Ib", "blaOXA-50", "APH(3')-IIb"]
    m = G.sanitize(names)
    assert len(set(m.values())) == 4
    assert all(TOKEN.match(v) for v in m.values())
    assert {v: k for k, v in m.items()}.keys() == set(m.values())
    assert sorted({v: k for k, v in m.items()}.values()) == sorted(names)


def _mat(prev: dict, n: int = 100) -> pd.DataFrame:
    return pd.DataFrame({g: (np.arange(n) < round(p * n)).astype(int) for g, p in prev.items()},
                        index=[f"287.{i}" for i in range(n)])


def test_inputs_drop_single_state_genes():
    mat = _mat({"all": 1.0, "half": 0.5})
    data, meta, names = G.inputs(mat, pd.Series({"all": "x", "half": "y"}), lo=0.0, hi=1.0)
    assert list(names) == ["half"]
    assert all(set(data[c].unique()) == {0, 1} for c in data.columns)


def test_inputs_band():
    mat = _mat({"g04": 0.04, "g05": 0.05, "g95": 0.95, "g96": 0.96})
    data, meta, names = G.inputs(mat, pd.Series("c", index=mat.columns))
    assert sorted(names) == ["g05", "g95"]
    assert list(meta.columns) == ["Gene", "GeneClass"]
    assert sorted(meta.Gene) == sorted(data.columns)


def test_command_bns_below_100_bnl_at_100(tmp_path):
    c99 = G.command(tmp_path / "m.csv", tmp_path / "meta.csv", tmp_path / "o", n_genes=99)
    c100 = G.command(tmp_path / "m.csv", tmp_path / "meta.csv", tmp_path / "o", n_genes=100)
    assert c99[1] == "bnS" and c100[1] == "bnL"
    for c in (c99, c100):
        i, j = c.index("-n"), c.index("-r")
        assert (c[i + 1], c[j + 1]) == ("500", "100")


# fixtures: real ReGAIN v1.8.0 demo output (bnS -n 10 -r 10), two gene pairs in both directions
FIX = __import__("pathlib").Path(__file__).parent / "fixtures" / "regain"
NAMES = {"23S G2576T": "X23S_G2576T", "aac(6')-I": "aac6p_I",
         "aac(6')-Ie-aph(2'')-Ia": "aac6p_Ie_aph2pp_Ia"}


def test_read_results_restores_names():
    r = G.read_results(FIX, NAMES)
    assert set(r.gene_a) | set(r.gene_b) <= set(NAMES)
    for c in ("cp", "rr", "bdps", "fold_change", "fold_change_regain"):
        assert r[c].dtype.kind == "f", c


def test_read_results_orientation_matches_pair_stats():
    # cp = P(gene_a | gene_b); bdps = P(a|b) / P(b|a), as cooccur.pair_stats defines it
    r = G.read_results(FIX, NAMES).set_index(["gene_a", "gene_b"])
    ab = r.loc[("aac(6')-I", "23S G2576T")]
    ba = r.loc[("23S G2576T", "aac(6')-I")]
    assert ab.bdps == pytest.approx(ab.cp / ba.cp, rel=1e-6)


def test_fold_change_is_the_documented_ratio():
    r = G.read_results(FIX, NAMES).set_index(["gene_a", "gene_b"])
    ab = r.loc[("aac(6')-I", "23S G2576T")]
    ba = r.loc[("23S G2576T", "aac(6')-I")]
    assert ab.fold_change == pytest.approx(ab.rr / ba.rr, rel=1e-6)
    assert ab.fold_change == pytest.approx(2 * ab.fold_change_regain, rel=1e-6)  # ReGAIN halves it


FIX = Path(__file__).parent / "fixtures" / "regain"
needs_r = pytest.mark.skipif(not (G.REGAIN_ENV / "bin" / "Rscript").exists(),
                             reason="regain env (Rscript + bnlearn) absent")


def _smoke_names() -> dict:
    s = pd.read_csv(FIX / "smoke_names.csv")
    return dict(zip(s.gene, s.token))


@needs_r
def test_network_arcs_are_the_averaged_network():
    arcs = G.network_arcs(FIX / "smoke_network.rds", _smoke_names(), threshold=0.5)
    assert list(arcs.columns) == ["from_gene", "to_gene", "strength", "direction", "undirected"]
    assert len(arcs) > 0 and (arcs.strength >= 0.5).all()
    assert set(arcs.from_gene) | set(arcs.to_gene) <= set(_smoke_names())   # names, not tokens


@needs_r
def test_network_arcs_follow_the_threshold():
    # Not a subset relation: averaged.network drops arcs that would close a cycle, so a
    # pair kept at 0.9 can be absent at 0.5 (seen on this fixture: aadA -> OXA-10).
    lo = G.network_arcs(FIX / "smoke_network.rds", _smoke_names(), threshold=0.5)
    hi = G.network_arcs(FIX / "smoke_network.rds", _smoke_names(), threshold=0.9)
    assert (hi.strength >= 0.9).all() and len(hi) < len(lo)


@needs_r
def test_network_arcs_unknown_token_raises():
    names = _smoke_names()
    names.pop(next(iter(names)))
    with pytest.raises(KeyError):
        G.network_arcs(FIX / "smoke_network.rds", names, threshold=0.5)


# ---- Task 10: acquired-only layer, compared pair by pair with the ST-stratified CMH --------
def _calls(n: int = 1000) -> pd.DataFrame:
    rows = []
    for i in range(n):
        gid = f"287.{i}0"                                  # ids that a float would collapse
        if i < 100:
            rows.append((gid, "blaVIM", "BETA-LACTAM", False))     # 10%: in band
        if i < 300:
            rows.append((gid, "sul1", "SULFONAMIDE", False))       # 30%: in band
        if i < 30:
            rows.append((gid, "floR2", "PHENICOL", False))         # 3%: below band
        rows.append((gid, "blaOXA-50", "BETA-LACTAM", True))       # intrinsic, every genome
    d = pd.DataFrame(rows, columns=["genome_id", "family", "cls", "intrinsic"])
    d["subtype"] = "AMR"
    return d


def test_acquired_layer_is_the_cooccurrence_gene_set():
    from pipeline.clones import cooccur as CO
    from pipeline.clones import genes as GN
    calls = _calls()
    ids = [f"287.{i}0" for i in range(1000)]
    data, classes = G.acquired_layer(calls, ids)
    fam = GN.family_matrix(GN.acquired(calls), ids)
    assert sorted(data.columns) == CO.candidates(fam) == ["blaVIM", "sul1"]
    assert list(data.index) == ids
    assert classes.to_dict() == {"blaVIM": "BETA-LACTAM", "sul1": "SULFONAMIDE"}


def _cooc() -> pd.DataFrame:
    return pd.DataFrame({"gene_a": ["a", "a", "b"], "gene_b": ["b", "c", "c"],
                         "class": ["co-transfer", "clonal", "none"],
                         "or_crude": [5.0, 3.0, 1.0], "or_cmh": [4.0, 1.1, 1.0],
                         "q_crude": [1e-9, 1e-4, 0.5], "q_cmh": [1e-6, 0.4, 0.6]})


def _edges() -> pd.DataFrame:
    pairs = [("a", "b"), ("b", "a"), ("a", "c"), ("c", "a"), ("b", "c"), ("c", "b")]
    return pd.DataFrame({"gene_a": [p[0] for p in pairs], "gene_b": [p[1] for p in pairs],
                         "cp": [0.9, 0.8, 0.5, 0.4, 0.2, 0.3],
                         "rr": [3.0, 2.5, 1.5, 1.4, 1.0, 1.0]})


def test_compare_cmh_one_row_per_cooccurrence_pair():
    arcs = pd.DataFrame({"from_gene": ["b"], "to_gene": ["a"], "strength": [0.98],
                         "direction": [0.7], "undirected": [False]})
    r = G.compare_cmh(_edges(), arcs, _cooc()).set_index(["gene_a", "gene_b"])
    assert len(r) == 3
    ab = r.loc[("a", "b")]
    assert ab.arc and ab.arc_from == "b" and ab.arc_to == "a" and ab.arc_strength == 0.98
    assert ab.cmh_class == "co-transfer"
    assert ab.cp_ab == 0.9 and ab.cp_ba == 0.8 and ab.rr_ab == 3.0 and ab.rr_ba == 2.5
    assert not r.loc[("a", "c")].arc and np.isnan(r.loc[("a", "c")].arc_strength)


def test_compare_cmh_arc_outside_the_pair_set_raises():
    arcs = pd.DataFrame({"from_gene": ["a"], "to_gene": ["z"], "strength": [0.6],
                         "direction": [0.6], "undirected": [False]})
    with pytest.raises(KeyError):
        G.compare_cmh(_edges(), arcs, _cooc())


REAL = Path(__file__).resolve().parents[2] / "results" / "clones" / "regain"


@pytest.mark.skipif(not (REAL / "Query_Results.csv").is_file(), reason="needs the full ReGAIN run")
def test_read_results_cp_is_observed_p_a_given_b_on_real_output():
    # a flipped direction is self-consistent in bdps and fold_change; only the data can tell
    s = pd.read_csv(REAL / "names.csv")
    e = G.read_results(REAL, dict(zip(s.gene, s.token)))
    m = (pd.read_csv(REAL / "matrix.csv", dtype={"genome": str}).set_index("genome")
         .rename(columns=dict(zip(s.token, s.gene))).astype(bool))
    both = np.array([(m[a] & m[b]).sum() for a, b in zip(e.gene_a, e.gene_b)])
    p_a_given_b = both / m[e.gene_b].sum().to_numpy()
    p_b_given_a = both / m[e.gene_a].sum().to_numpy()
    assert np.corrcoef(e.cp, p_a_given_b)[0, 1] > 0.9
    assert np.corrcoef(e.cp, p_b_given_a)[0, 1] < 0.5


def test_manifest_inputs_hash_what_regain_reads(tmp_path):
    got = G.manifest_inputs(tmp_path / "run", tmp_path / "tables")
    assert got == {"cohort": tmp_path / "tables" / "cohort.csv",
                   "matrix": tmp_path / "run" / "matrix.csv",
                   "metadata": tmp_path / "run" / "metadata.csv"}


def test_arcs_export_inputs_add_cooccurrence_for_the_acquired_layer(tmp_path):
    assert G.export_inputs("card", tmp_path) == {}
    assert G.export_inputs("acquired", tmp_path) == {"cooccurrence": tmp_path / "cooccurrence.csv"}
