import pytest

from pipeline.clones.report import render as R


def test_resolve():
    assert R.resolve("n = {{a}} and {{b}}", {"a": "1", "b": "2"}) == "n = 1 and 2"


def test_resolve_unknown_key_fails():
    with pytest.raises(KeyError, match="nope"):
        R.resolve("{{a}} {{nope}} {{zip}}", {"a": "1"})


DOC = """Intro {{ref:X}} and {{ref:T}}.

::: {.figure id=X src=a.png}
First caption.
:::

::: {.table id=T}
Table caption.
:::

::: {.figure id=Y src=b.png}
Second caption.
:::

Then {{ref:Y}}.
"""


def test_numbering_and_refs():
    out, labels = R.number_blocks(DOC)
    assert labels == {"X": "Figure 1", "T": "Table 1", "Y": "Figure 2"}
    assert "Intro Figure 1 and Table 1." in out
    assert "Then Figure 2." in out
    assert "{{ref:" not in out


def test_unknown_ref_fails():
    with pytest.raises(KeyError, match="Z"):
        R.number_blocks("See {{ref:Z}}.")


def test_duplicate_block_id_fails():
    with pytest.raises(ValueError, match="X"):
        R.number_blocks("::: {.figure id=X src=a}\nc\n:::\n\n::: {.figure id=X src=b}\nd\n:::\n")


@pytest.mark.parametrize("text,allowed,hits", [
    ("ST235 has 633 genomes", set(), ["633"]),
    ("{{clone_n_ST235}} genomes", set(), []),
    ("q < 0.05 by BH", {"0.05"}, []),
    ("OXA-50, PDC-374 and IncQ2_1 and aph(3'')-Ib", set(), []),
    ("a 2-gene difference in 7 clones", set(), []),
    ("cited [@costa2026; @x2014] here", set(), []),
    ("see `regain_edges.csv` and https://x.org/a/123", set(), []),
    ("ε² was 0.49 overall", set(), ["0.49"]),
    ("12.5% of genomes", set(), ["12.5"]),
])
def test_audit_numbers(text, allowed, hits):
    assert R.audit_numbers(text, allowed) == hits


def test_audit_skips_block_headers():
    assert R.audit_numbers("::: {.figure id=C1 src=figures/C1_population.png width=16cm}\n", set()) == []


def test_audit_skips_versions_and_dates():
    assert R.audit_numbers("mlst 2.35.0 and CheckM 1.2.4, database dated 2026-09-14", set()) == []
    assert R.audit_numbers("ratio 2.35 here", set()) == ["2.35"]


def test_audit_skips_years():
    assert R.audit_numbers("periods 2000–09, 2015–19 and before 1950; CLSI from 2008 to 2018", set()) == []
    assert R.audit_numbers("in 3012 genomes", set()) == ["3012"]


@pytest.mark.parametrize("text,hits", [
    ("ST235 δ -0.43 here", ["0.43"]),               # ASCII-hyphen negative must not escape
    ("1999 genomes were typed", ["1999"]),          # bare year-like integers are counts
    ("CLSI guidelines from 2008 to 2018", []),
    ("before 1950 and the 2015–19 period", []),
    ("Costa et al. 2026 found", []),
])
def test_audit_closes_escape_hatches(text, hits):
    assert R.audit_numbers(text, set()) == hits


def test_allow_list_holds_no_headline_counts():
    from pipeline.clones import paths as P
    allowed = R.load_allowed(P.REPO / "reports/clone_study/allowed_numbers.txt")
    assert not allowed & {"10", "12", "13", "50"}, allowed & {"10", "12", "13", "50"}
