import re
from pathlib import Path

import pytest
from docx import Document
from docx.enum.text import WD_ALIGN_PARAGRAPH
from PIL import Image

from pipeline.clones.report import build as B
from pipeline.clones.report.docx_build import style

GENES = ["aph(3'')-Ib", "IncQ2_1", "tet(G)"]


def _fixture(tmp: Path, body_extra: str = "", src: str | None = None) -> Path:
    text = tmp / "text"
    text.mkdir()
    png = tmp / "fig.png"
    Image.new("RGB", (600, 300), "white").save(png, dpi=(300, 300))
    (text / "00_title.md").write_text(
        "::: {.titlepage}\nClone study\n\n[PLACEHOLDER: author]\n:::\n\n[[PAGEBREAK]]\n\n[[TOC]]\n\n[[PAGEBREAK]]\n")
    (text / "01_body.md").write_text(f"""# Results

The cohort has {{{{cohort_n}}}} genomes in the cohort, shown in {{{{ref:F1}}}} and {{{{ref:T1}}}}. {body_extra}

::: {{.figure id=F1 src={src or png}}}
A test figure.
:::

::: {{.table id=T1}}
Pair classes.
:::

::: {{.table id=cooc_classes}}
Classes from the file.
:::

::: {{.table id=S1}}
A static table.

| gene A | gene B |
|---|---|
| {GENES[0]} | {GENES[1]} |
| {GENES[2]} | x |
:::
""")
    return text


@pytest.fixture(scope="module")
def built(tmp_path_factory):
    tmp = tmp_path_factory.mktemp("doc")
    text = _fixture(tmp)
    out = tmp / "out"
    rc = B.main(["--text-dir", str(text), "--out", str(out), "--skip-word", "--no-diagrams",
                 "--tables", "T1=cooc_classes"])
    assert rc == 0
    return Document(str(out / "clone_study_report.docx")), out


def _para(doc, needle):
    return next(p for p in doc.paragraphs if needle in p.text)


def test_body_style(built):
    doc, _ = built
    p = _para(doc, "genomes in the cohort")
    st = p.style
    assert st.font.name == "Times New Roman" and st.font.size.pt == 12
    assert st.paragraph_format.line_spacing == 1.5
    assert st.paragraph_format.alignment == WD_ALIGN_PARAGRAPH.JUSTIFY
    assert all(r.font.size is None and r.font.name is None for r in p.runs)


def test_values_and_refs_resolved(built):
    doc, _ = built
    p = _para(doc, "genomes in the cohort")
    assert "7,620" in p.text and "Figure 1" in p.text and "Table 1" in p.text


def test_heading_colour(built):
    doc, _ = built
    h = style(doc, "Heading 1")
    assert str(h.font.color.rgb) == "1F3A5F" and h.font.name == "Times New Roman"


def test_table_header_shaded(built):
    doc, _ = built
    for t in doc.tables:
        xml = t.rows[0].cells[0]._tc.xml
        assert 'w:fill="D9E2EC"' in xml


def test_table_cells_10pt(built):
    doc, _ = built
    for t in doc.tables:
        for run in t.rows[1].cells[0].paragraphs[0].runs:
            assert run.font.size.pt == 10


def test_footer_has_page_field(built):
    doc, _ = built
    assert "PAGE" in doc.sections[0].footer._element.xml


def test_toc_field_present(built):
    doc, _ = built
    assert 'TOC \\o' in doc.element.body.xml


def test_gene_names_survive_to_docx(built):
    doc, _ = built
    cells = " ".join(c.text for t in doc.tables for row in t.rows for c in row.cells)
    for g in GENES:
        assert g in cells


def test_captions_numbered(built):
    doc, _ = built
    alltext = "\n".join(p.text for p in doc.paragraphs)
    assert "Figure 1. A test figure." in alltext
    assert "Table 1. Pair classes." in alltext and "Table 3. A static table." in alltext


def test_placeholders_listed(tmp_path, capsys):
    text = _fixture(tmp_path)
    assert B.main(["--text-dir", str(text), "--out", str(tmp_path / "o"), "--skip-word", "--no-diagrams",
                   "--tables", "T1=cooc_classes"]) == 0
    out = capsys.readouterr().out
    assert "[PLACEHOLDER: author]" in out and "00_title.md" in out
    doc = Document(str(tmp_path / "o" / "clone_study_report.docx"))
    assert any("[PLACEHOLDER: author]" in p.text for p in doc.paragraphs)


def test_missing_figure_fails(tmp_path, capsys):
    text = _fixture(tmp_path, src=str(tmp_path / "nope.png"))
    rc = B.main(["--text-dir", str(text), "--out", str(tmp_path / "o"), "--skip-word", "--no-diagrams",
                 "--tables", "T1=cooc_classes"])
    assert rc != 0 and "nope.png" in capsys.readouterr().out


def test_audit_blocks_build(tmp_path, capsys):
    text = _fixture(tmp_path, body_extra="ST235 has 633 genomes.")
    rc = B.main(["--text-dir", str(text), "--out", str(tmp_path / "o"), "--skip-word", "--no-diagrams",
                 "--tables", "T1=cooc_classes"])
    assert rc != 0 and "633" in capsys.readouterr().out


def test_h1_starts_a_page_and_toc_styles_are_times(built):
    doc, _ = built
    assert style(doc, "Heading 1").paragraph_format.page_break_before is True
    for n in ("toc 1", "toc 2", "toc 3"):
        st = next(s for s in doc.styles if s.name.lower() == n)
        assert st.font.name == "Times New Roman" and st.font.size.pt == 12


def test_refs_div_places_bibliography_where_asked(tmp_path):
    """A ::: {#refs} div must pass through untouched so citeproc puts the bibliography there."""
    from pipeline.clones.report import render as R
    text = "# References\n\n::: {#refs}\n:::\n\n# Appendix\n\nTail.\n"
    out, labels = R.number_blocks(text)
    assert labels == {} and "#refs" in out
    assert R.audit_numbers(text, set()) == []


def test_only_times_fonts_in_document(built):
    """Theme fonts and code spans must be Times too: Word resolves asciiTheme runs (the
    contents entries, page fields) through the theme, which otherwise supplies Cambria/Arial."""
    import re
    import zipfile
    doc, out = built
    with zipfile.ZipFile(out / "clone_study_report.docx") as z:
        theme = z.read("word/theme/theme1.xml").decode()
        styles = z.read("word/styles.xml").decode()
    latin = re.findall(r'<a:latin typeface="([^"]*)"', theme)
    assert latin and all(t == "Times New Roman" for t in latin), latin
    named = set(re.findall(r'w:(?:ascii|hAnsi)="([^"]+)"', styles))
    assert named <= {"Times New Roman"}, sorted(named - {"Times New Roman"})


def test_generated_table_placeholders_listed(tmp_path, capsys, monkeypatch):
    # a placeholder inside a generated table must reach the build's placeholder list
    import pandas as pd
    from pipeline.clones.report import tables
    monkeypatch.setitem(tables.TABLES, "screens",
                        lambda res: pd.DataFrame({"screen": ["x"], "note": ["[PLACEHOLDER: results pending]"]}))
    text = _fixture(tmp_path, body_extra="See {{ref:screens}}.\n\n::: {.table id=screens}\nScreens.\n:::\n")
    assert B.main(["--text-dir", str(text), "--out", str(tmp_path / "o"), "--skip-word", "--no-diagrams",
                   "--tables", "T1=cooc_classes"]) == 0
    assert "results pending" in capsys.readouterr().out


def _panels(tmp_path, n=3):
    pngs = []
    for i in range(n):
        p = tmp_path / f"panel{i}.png"
        Image.new("RGB", (640, 360), "white").save(p, dpi=(200, 200))
        pngs.append(p)
    return pngs


def test_multi_panel_figure_one_caption(tmp_path):
    """src=a,b,c stacks the panels and captions the figure once, below the last."""
    pngs = _panels(tmp_path)
    text = _fixture(tmp_path, src=",".join(str(p) for p in pngs))
    assert B.main(["--text-dir", str(text), "--out", str(tmp_path / "o"), "--skip-word", "--no-diagrams",
                   "--tables", "T1=cooc_classes"]) == 0
    doc = Document(str(tmp_path / "o" / "clone_study_report.docx"))
    with_img = [p for p in doc.paragraphs if p._p.xpath(".//w:drawing")]
    assert len(with_img) == 3
    caps = [p.text for p in doc.paragraphs if p.text.startswith("Figure 1.")]
    assert caps == ["Figure 1. A test figure."]
    for p in with_img[:-1]:
        assert p.style.name == "Figure Panel"
        assert p.style.paragraph_format.keep_with_next
        assert p.style.paragraph_format.alignment == WD_ALIGN_PARAGRAPH.CENTER


def test_missing_panel_fails(tmp_path, capsys):
    pngs = _panels(tmp_path, 2)
    text = _fixture(tmp_path, src=f"{pngs[0]},{tmp_path / 'gone.png'}")
    rc = B.main(["--text-dir", str(text), "--out", str(tmp_path / "o"), "--skip-word", "--no-diagrams",
                 "--tables", "T1=cooc_classes"])
    assert rc != 0 and "gone.png" in capsys.readouterr().out


def test_empty_src_fails(tmp_path, capsys):
    text = _fixture(tmp_path)
    body = text / "01_body.md"
    body.write_text(re.sub(r"id=F1 src=\S+\}", "id=F1 src=}", body.read_text()))
    rc = B.main(["--text-dir", str(text), "--out", str(tmp_path / "o"), "--skip-word", "--no-diagrams",
                 "--tables", "T1=cooc_classes"])
    assert rc != 0 and "F1" in capsys.readouterr().out
