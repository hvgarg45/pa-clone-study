from pathlib import Path

import pandas as pd
import pytest

from pipeline.clones import card as C

FIX = Path(__file__).parent / "fixtures" / "card"
IDS = ["287.1000", "287.2", "287.3", "287.4"]


@pytest.fixture
def calls(monkeypatch):
    monkeypatch.setitem(C.P.SCREEN_DIR, "card", FIX)
    df, missing = C.load_card(IDS)
    assert missing == []
    return df


def test_header_only_loads_as_zero_row(calls):
    m = C.gene_matrix(calls, IDS)
    assert m.loc["287.2"].sum() == 0


def test_id_with_trailing_zero_survives(calls):
    assert "287.1000" in C.gene_matrix(calls, IDS).index


def test_multiclass_gene_is_multidrug(calls):
    cls = C.gene_class(calls)
    assert cls["aac(6')-Ib-cr"] == "multidrug"
    assert cls["APH(3')-IIb"] == "aminoglycoside"


def test_empty_resistance_is_unknown(calls):
    assert C.gene_class(calls)["MexG"] == "unknown"


def test_burden_template_counts_distinct_genes(calls):
    b = C.burden_template(C.gene_matrix(calls, IDS))
    assert b.to_dict() == {"287.1000": 2, "287.2": 0, "287.3": 1, "287.4": 2}


def test_profiles_counts_and_order(calls):
    mat = C.gene_matrix(calls, IDS)
    clone = pd.Series({"287.1000": "ST235", "287.2": "other", "287.3": "ST111", "287.4": "ST235"})
    pr = C.profiles(mat, clone)
    assert pr.n.tolist() == sorted(pr.n.tolist(), reverse=True)
    top = pr.iloc[0]
    assert top.n == 2 and top.genes == "APH(3')-IIb;aac(6')-Ib-cr" and top.ST235 == 2
    assert (pr.genes == "").sum() == 1          # the empty profile is its own row
    assert pr.n.sum() == len(IDS)


def test_oxa50_alleles_from_catalog_and_card_descriptions(tmp_path):
    cat = tmp_path / "ReferenceGeneCatalog.txt"
    cat.write_text("allele\tproduct_name\n"
                   "blaOXA-395\tOXA-50 family oxacillin-hydrolyzing class D beta-lactamase OXA-395\n"
                   "blaOXA-10\toxacillin-hydrolyzing class D beta-lactamase OXA-10\n"
                   "blaOXA-50\toxacillin-hydrolyzing class D beta-lactamase OXA-50\n")
    seqs = tmp_path / "sequences"
    seqs.write_text(">card~~~OXA-1294~~~PQ1:0-789~~~penicillin_beta-lactam OXA-50-var family class D beta-lactamase OXA-1294.\nACGT\n"
                    ">card~~~OXA-2~~~X1:0-10~~~penicillin_beta-lactam OXA-2 is a beta-lactamase.\nACGT\n")
    assert C.oxa50_alleles(cat, seqs) == {"OXA-395", "OXA-1294", "OXA-50"}


def test_intrinsic_card_rules():
    genes = ["OXA-395", "PDC-374", "MexG", "VIM-2", "OXA-10"]
    prev = pd.Series({"OXA-395": 0.10, "PDC-374": 0.71, "MexG": 0.973, "VIM-2": 0.07, "OXA-10": 0.09})
    t = C.intrinsic_card(genes, {"OXA-395", "OXA-50"}, prev).set_index("gene")
    assert t.intrinsic.to_dict() == {"OXA-395": True, "PDC-374": True, "MexG": True,
                                     "VIM-2": False, "OXA-10": False}
    assert t.loc["OXA-395", "rule"] == "OXA-50 family"
    assert t.loc["PDC-374", "rule"] == "PDC"
    assert t.loc["MexG", "rule"] == "core (>95% of genomes)"
    assert t.loc["VIM-2", "rule"] == ""


def test_gene_carriage_counts_and_flags():
    mat = pd.DataFrame({"A": [1, 1, 0, 0], "B": [1, 1, 1, 1]}, index=IDS)
    cls = pd.Series({"A": "carbapenem", "B": "multidrug"})
    t = C.gene_carriage(mat, cls, {"OXA-50"}).set_index("gene")
    assert t.loc["A", "n"] == 2 and t.loc["A", "pct"] == 50.0
    assert t.loc["B", "intrinsic"] and not t.loc["A", "intrinsic"]   # B is core (100%)
    assert t.loc["A", "gene_class"] == "carbapenem"
    assert list(t.index) == ["B", "A"]                                # most carried first
