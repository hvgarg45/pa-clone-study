"""A0 poster for the clone study, built from the same values as the report.

The template is `reports/clone_study/poster/poster.tex.in`, with `{{key}}` tokens resolved
from `results/clones/` exactly as the report's text is. It compiles with tectonic (conda env
`poster`) or any XeLaTeX on PATH.
"""
from __future__ import annotations

import os
import re
import shutil
import subprocess
from pathlib import Path

from pipeline.clones import paths as P
from pipeline.clones.report import diagrams, render

ROOT = P.REPO / "reports/clone_study"
TEMPLATE = ROOT / "poster/poster.tex.in"
ALLOWED = ROOT / "allowed_numbers.txt"
CONDA_POSTER = Path.home() / "miniconda3/envs/poster/bin"
FIGURES = {
    "D1.png": None,                     # drawn into the output directory
    "D2.png": None,
    "C3_resistome.png": P.REPO / "figures/clones/paper/C3_resistome.png",
    "T3_resistance.png": P.REPO / "figures/clones/paper/T3_resistance.png",
    "C4_phenotype_link.png": P.REPO / "figures/clones/paper/C4_phenotype_link.png",
}


_LATEX_LAYOUT = [
    re.compile(r"(?<!\\)%.*$", re.M),                      # comments
    re.compile(r"\\[A-Za-z]+\*?\[[^\]]*\]"),                 # macro option brackets
    re.compile(r"\\(?:column|vspace|hspace|parbox)\{[^}]*\}"),  # layout arguments
    re.compile(r"[\d.]+\\(?:linewidth|textwidth)"),        # relative widths
    re.compile(r"\b[\d.]+(?:pt|mm|cm|em|ex|in)\b"),          # lengths (unit attached)
    re.compile(r"\{HTML\}\{[0-9A-Fa-f]{6}\}"),               # colour codes
]


def audit_tex(text: str, allowed: set[str]) -> list[str]:
    """The report's number audit, after removing LaTeX layout (lengths, options, colours)."""
    for pat in _LATEX_LAYOUT:
        text = pat.sub(" ", text)
    return render.audit_numbers(text, allowed)


def placeholders(text: str) -> list[str]:
    return render.PLACEHOLDER.findall(text)


def compiler() -> Path | None:
    """XeLaTeX-capable compiler: tectonic from the poster env, or anything on PATH."""
    for cand in (CONDA_POSTER / "tectonic", CONDA_POSTER / "xelatex"):
        if cand.exists():
            return cand
    for name in ("tectonic", "xelatex", "lualatex"):
        found = shutil.which(name)
        if found:
            return Path(found)
    return None


def write_tex(out_dir: Path, vals: dict[str, str]) -> Path:
    out_dir = Path(out_dir)
    out_dir.mkdir(parents=True, exist_ok=True)
    diagrams.draw_all(out_dir, vals)
    for name, src in FIGURES.items():
        if src is not None:
            shutil.copy(src, out_dir / name)
    src = TEMPLATE.read_text(encoding="utf-8")
    hits = audit_tex(src, render.load_allowed(ALLOWED))
    if hits:
        raise ValueError(f"poster template has hand-typed numbers: {', '.join(hits)}")
    tex = out_dir / "poster.tex"
    tex.write_text(render.resolve(src, vals), encoding="utf-8")
    return tex


def compile_tex(tex: Path, timeout: int = 900) -> Path:
    exe = compiler()
    if exe is None:
        raise RuntimeError("no LaTeX compiler found (expected tectonic in the `poster` conda env)")
    tex = Path(tex)
    if exe.name == "tectonic":
        cmd = [str(exe), "-X", "compile", "--outdir", str(tex.parent), str(tex)]
    else:
        cmd = [str(exe), "-interaction=nonstopmode", f"-output-directory={tex.parent}", str(tex)]
    env = {**os.environ, "HOME": str(Path.home())}
    r = subprocess.run(cmd, capture_output=True, text=True, timeout=timeout, env=env, cwd=tex.parent)
    pdf = tex.with_suffix(".pdf")
    if not pdf.exists():
        raise RuntimeError(f"{exe.name} failed:\n{r.stdout[-2000:]}\n{r.stderr[-2000:]}")
    return pdf


def build(out_dir: Path = ROOT / "out/poster", vals: dict[str, str] | None = None) -> Path:
    from pipeline.clones.report import values as V
    tex = write_tex(out_dir, vals if vals is not None else V.all_values())
    for p in placeholders(tex.read_text(encoding="utf-8")):
        print(f"  poster: {p}")
    return compile_tex(tex)


if __name__ == "__main__":
    print(build())
