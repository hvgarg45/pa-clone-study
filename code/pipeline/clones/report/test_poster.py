import re
import shutil
import subprocess

import pytest

from pipeline.clones import paths as P
from pipeline.clones.report import poster, render, values

A0_PT = (2384, 3370)


@pytest.fixture(scope="module")
def vals():
    return values.all_values(P.OUT)


@pytest.fixture(scope="module")
def built(tmp_path_factory, vals):
    out = tmp_path_factory.mktemp("poster")
    return poster.write_tex(out, vals), out


def test_poster_tex_resolved(built):
    tex, _ = built
    src = tex.read_text(encoding="utf-8")
    assert "{{" not in src
    template = poster.TEMPLATE.read_text(encoding="utf-8")
    assert poster.audit_tex(template, render.load_allowed(poster.ALLOWED)) == []


def test_poster_figures_exist(built):
    tex, out = built
    for m in re.finditer(r"includegraphics\[[^\]]*\]\{([^}]+)\}", tex.read_text()):
        assert (out / m.group(1)).exists() or (P.REPO / m.group(1)).exists(), m.group(1)


@pytest.mark.skipif(shutil.which("tectonic") is None and not poster.compiler(),
                    reason="no LaTeX compiler installed")
def test_poster_pdf_is_a0_in_times(built, vals):
    tex, out = built
    pdf = poster.compile_tex(tex)
    info = subprocess.run(["pdfinfo", str(pdf)], capture_output=True, text=True).stdout
    w, h = (float(x) for x in re.search(r"Page size:\s+([\d.]+) x ([\d.]+)", info).groups())
    assert abs(w - A0_PT[0]) < 2 and abs(h - A0_PT[1]) < 2, (w, h)
    fonts = subprocess.run(["pdffonts", str(pdf)], capture_output=True, text=True).stdout
    assert "Times" in fonts or "NimbusRoman" in fonts, fonts


def test_audit_tex_ignores_layout_but_not_results():
    allowed = set()
    layout = ("\\documentclass[25pt, a0paper, margin=25mm]{tikzposter}\n"
              "\\column{0.34}\n\\vspace{6mm}\n\\includegraphics[width=0.98\\linewidth]{D1.png}\n"
              "\\definecolor{accent}{HTML}{1F3A5F}\n% a comment with 1234\n")
    assert poster.audit_tex(layout, allowed) == []
    assert poster.audit_tex("clonal & 13 & 10 & 3 \\\\\n", allowed) == ["13", "10"]


@pytest.mark.parametrize("text,hits", [
    ("ReGAIN draws 633 in total", ["633"]),
    ("a bracketed [50 of 66] claim", ["50", "66"]),
    ("\\vspace{6mm} \\includegraphics[width=0.5\\linewidth]{x}", []),
])
def test_audit_tex_closes_escape_hatches(text, hits):
    assert poster.audit_tex(text, set()) == hits


def test_poster_placeholders_listed():
    assert any("MOB-suite headline" in p for p in poster.placeholders(poster.TEMPLATE.read_text()))
