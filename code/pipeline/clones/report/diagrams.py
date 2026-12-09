"""Explanatory diagrams for the clone-study report (D1 study design, D2 why lineage
correction matters, D3 data layers and rules). Drawn with matplotlib patches only, in
Times New Roman, with the report's restrained palette. Numbers come from `values`.
"""
from __future__ import annotations

from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib import font_manager
from matplotlib.patches import FancyArrowPatch, FancyBboxPatch, Rectangle

ACCENT = "#1F3A5F"
FILL = "#D9E2EC"
LIGHT = "#F2F5F8"
GREY = "#6B7280"
PENDING = "#9CA3AF"
WIDTH_IN = 6.3          # 16 cm: the text width of an A4 page with 2.5 cm margins
TIMES_FILES = [Path("/mnt/c/Windows/Fonts") / f for f in ("times.ttf", "timesbd.ttf",
                                                         "timesi.ttf", "timesbi.ttf")]

# D2: two clones in which genes A and B are independent (OR = 1 in each); pooled, they
# look associated. Rows: A present / absent; columns: B present / absent.
D2_TOY = {"clone 1": ((64, 16), (16, 4)), "clone 2": ((1, 9), (9, 81))}


def _style():
    for f in TIMES_FILES:
        if f.exists():
            font_manager.fontManager.addfont(str(f))
    plt.rcParams.update({"font.family": "serif", "font.serif": ["Times New Roman", "DejaVu Serif"],
                         "font.size": 8.5, "mathtext.fontset": "stix"})


def _canvas(h_in: float):
    _style()
    fig = plt.figure(figsize=(WIDTH_IN, h_in))
    ax = fig.add_axes([0, 0, 1, 1])
    ax.set_xlim(0, WIDTH_IN)
    ax.set_ylim(0, h_in)
    ax.axis("off")
    return fig, ax


def _box(ax, x, y, w, h, text, fill=LIGHT, edge=ACCENT, bold_first=False, size=8.5,
         dashed=False, color="black", align="center"):
    ax.add_patch(FancyBboxPatch((x, y), w, h, boxstyle="round,pad=0.02,rounding_size=0.06",
                                fc=fill, ec=edge, lw=0.9, ls="--" if dashed else "-"))
    lines = text.split("\n")
    if bold_first and len(lines) > 1:
        ax.text(x + w / 2 if align == "center" else x + 0.08, y + h - 0.1, lines[0],
                ha=align, va="top", fontsize=size + 0.5, fontweight="bold", color=color)
        ax.text(x + w / 2 if align == "center" else x + 0.08, y + h - 0.3, "\n".join(lines[1:]),
                ha=align, va="top", fontsize=size, color=color, linespacing=1.25)
    else:
        ax.text(x + w / 2, y + h / 2, text, ha="center", va="center", fontsize=size, color=color,
                fontweight="bold" if bold_first else "normal", linespacing=1.25)


def _arrow(ax, x0, y0, x1, y1, color=ACCENT):
    ax.add_patch(FancyArrowPatch((x0, y0), (x1, y1), arrowstyle="-|>", mutation_scale=9,
                                 lw=0.9, color=color, shrinkA=1, shrinkB=1))


def _heading(ax, x, y, text):
    ax.text(x, y, text, ha="left", va="bottom", fontsize=9.5, fontweight="bold", color=ACCENT)


def _tbox(ax, x, y, w, h, title, body, fill=LIGHT, edge=ACCENT, size=7.6, dashed=False, color="black"):
    """A box with a bold (possibly multi-line) title and a body below it, left-aligned."""
    ax.add_patch(FancyBboxPatch((x, y), w, h, boxstyle="round,pad=0.02,rounding_size=0.06",
                                fc=fill, ec=edge, lw=0.9, ls="--" if dashed else "-"))
    ax.text(x + 0.08, y + h - 0.08, title, ha="left", va="top", fontsize=size + 0.6,
            fontweight="bold", color=color, linespacing=1.15)
    nt = title.count("\n") + 1
    ax.text(x + 0.08, y + h - 0.12 - 0.165 * nt, body, ha="left", va="top", fontsize=size,
            color=color, linespacing=1.2)


def _line(ax, xs, ys, color=ACCENT):
    ax.plot(xs, ys, color=color, lw=0.9, solid_capstyle="butt")


def draw_d1(v: dict[str, str]):
    """Study design: cohort -> screens -> questions."""
    fig, ax = _canvas(4.15)
    top = 3.75
    _heading(ax, 0.05, top + 0.12, "Cohort")
    _heading(ax, 1.8, top + 0.12, "Screens (full assemblies)")
    _heading(ax, 3.95, top + 0.12, "Questions and analyses")
    _tbox(ax, 0.05, 1.75, 1.5, top - 1.75, f"{v['cohort_n']} genomes",
          "QC-passed, ST resolved\n(MLST v2)\n\n12 clones of ≥100 genomes:\n"
          f"{v['n_in_clones']} genomes\n\nall other STs (\"other\"):\n{v['n_other']} genomes")
    _tbox(ax, 0.05, 0.55, 1.5, 0.95, f"{v['pheno_n']} genomes",
          "with laboratory AST labels\n(12 drugs)")
    screens = [("AMRFinderPlus", "acquired resistance genes;\nintrinsic genes named", False),
               ("ABRicate + CARD", "template resistance layer", False),
               ("ABRicate + VFDB", "virulence genes; exoU/exoS", False),
               ("PlasmidFinder, IntegronFinder", "replicons; complete integrons", False),
               ("MOB-suite", "plasmid reconstruction; mobility", False)]
    h, gap = 0.52, 0.115
    ys = [top - h - i * (h + gap) for i in range(len(screens))]
    for y, (name, sub, pend) in zip(ys, screens):
        _tbox(ax, 1.8, y, 1.85, h, name, sub, dashed=pend, edge=PENDING if pend else ACCENT,
              color=GREY if pend else "black", size=7.3)
    mids = [y + h / 2 for y in ys]
    # cohort -> every screen
    _line(ax, [1.55, 1.68], [2.75, 2.75], GREY)
    _line(ax, [1.68, 1.68], [mids[-1], mids[0]], GREY)
    for m in mids:
        _arrow(ax, 1.68, m, 1.79, m, color=GREY)
    qs = [("Q1  How do the clones differ?", "resistance burden, virulence classes,\ncarbapenemases, integrons; effect sizes"),
          ("Q2  Which genes travel together\nbeyond shared ancestry?", "co-occurrence within ST (CMH);\nthe template's ReGAIN network"),
          ("Q3  Does the mechanism predict\nlaboratory resistance within clones?", "per drug, CMH over clone strata")]
    qh = [0.85, 1.0, 0.95]
    qy, y = [], top
    for hh in qh:
        y -= hh
        qy.append(y)
        y -= 0.12
    for (q, sub), y0, hh in zip(qs, qy, qh):
        _tbox(ax, 3.95, y0, 2.3, hh, q, sub, fill=FILL, size=7.3)
    # screens -> questions
    xr = 3.8
    for m in mids[:-1]:
        _line(ax, [3.65, xr], [m, m], ACCENT)
    _line(ax, [xr, xr], [qy[2] + qh[2] / 2, mids[0]], ACCENT)
    for y0, hh in zip(qy, qh):
        _arrow(ax, xr, y0 + hh / 2, 3.94, y0 + hh / 2)
    # phenotypes -> Q3, routed under the screens column
    yb = 0.3
    _line(ax, [0.8, 0.8], [0.55, yb], ACCENT)
    _line(ax, [0.8, 5.1], [yb, yb], ACCENT)
    _arrow(ax, 5.1, yb, 5.1, qy[2] - 0.01)
    ax.text(2.7, yb + 0.04, "laboratory S/R labels", ha="center", va="bottom", fontsize=7.3, color=ACCENT)
    return fig


def _two_by_two(ax, x, y, t, title, or_text, cell=0.36):
    ax.text(x + cell * 2.5, y + 2 * cell + 0.42, title, ha="center", va="bottom", fontsize=9, fontweight="bold")
    ax.text(x + cell * 2, y + 2 * cell + 0.08, "B+", ha="center", va="bottom", fontsize=8, color=GREY)
    ax.text(x + cell * 3, y + 2 * cell + 0.08, "B−", ha="center", va="bottom", fontsize=8, color=GREY)
    for i, lab in enumerate(("A+", "A−")):
        ax.text(x + cell * 1.35, y + cell * (1.5 - i), lab, ha="right", va="center", fontsize=8, color=GREY)
        for j in range(2):
            ax.add_patch(Rectangle((x + cell * (1.5 + j), y + cell * (1 - i)), cell, cell,
                                   fc=FILL if i == j == 0 else "white", ec=ACCENT, lw=0.8))
            ax.text(x + cell * (2 + j), y + cell * (1.5 - i), f"{t[i][j]}", ha="center", va="center", fontsize=9)
    ax.text(x + cell * 2.5, y - 0.12, or_text, ha="center", va="top", fontsize=9)


def _or(t) -> float:
    (a, b), (c, d) = t
    return a * d / (b * c)


def draw_d2(v: dict[str, str]):
    """Why lineage correction matters: independent within clones, associated when pooled."""
    fig, ax = _canvas(2.75)
    tabs = list(D2_TOY.items())
    pooled = tuple(tuple(sum(t[i][j] for _, t in tabs) for j in range(2)) for i in range(2))
    _two_by_two(ax, 0.15, 1.2, tabs[0][1], "Clone 1: both genes common", f"within clone: OR = {_or(tabs[0][1]):.2f}")
    _two_by_two(ax, 1.95, 1.2, tabs[1][1], "Clone 2: both genes rare", f"within clone: OR = {_or(tabs[1][1]):.2f}")
    _two_by_two(ax, 4.45, 1.2, pooled, "Both clones pooled", f"crude: OR = {_or(pooled):.2f}")
    _arrow(ax, 3.55, 1.56, 4.55, 1.56)
    ax.text(4.05, 1.62, "pool", ha="center", va="bottom", fontsize=8, color=GREY)
    ax.text(0.05, 2.6, "Illustrative counts of genomes; rows gene A present / absent, columns gene B present / absent",
            fontsize=8, style="italic", color=GREY, va="top")
    ax.text(0.05, 0.78,
            "Within each clone, carrying gene A tells nothing about gene B (OR = 1). Because clone 1 carries both often\n"
            "and clone 2 rarely, pooling makes them look linked. The Cochran–Mantel–Haenszel test compares genomes only\n"
            "within the same ST, so this lineage effect cannot create an association.",
            fontsize=8.5, va="top", linespacing=1.35)
    ax.text(0.05, 0.08,
            f"In the cohort: blaVIM–floR2, crude OR {v['or_crude_blaVIM_floR2']} → within-ST OR {v['or_cmh_blaVIM_floR2']}"
            " (class: clonal).", fontsize=8.5, va="bottom", color=ACCENT, fontweight="bold")
    return fig


def draw_d3(v: dict[str, str]):
    """Data layers: tool -> what it gives -> the rule applied -> where it is used."""
    fig, ax = _canvas(4.2)
    cols = [(0.05, 1.25, "Tool"), (1.4, 1.55, "What it gives"), (3.05, 1.6, "Rule applied"), (4.75, 1.5, "Used in")]
    for x, w, h in cols:
        _heading(ax, x, 3.95, h)
    rows = [
        ("AMRFinderPlus", f"acquired gene families:\n{v['families']}, {v['families_in_band']} in 5–95% band",
         "intrinsic genes excluded\n(PDC, OXA-50 family, efflux,\naph(3')-IIb, catB7, fosA)",
         "burden; co-occurrence\n(CMH); ReGAIN (acquired);\nphenotype link"),
        ("ABRicate + CARD", f"CARD genes: {v['card_genes']},\n{v['card_intrinsic']} flagged intrinsic",
         "intrinsic flagged, not\nremoved (template)", "template burden; profiles;\nReGAIN (CARD)"),
        ("ABRicate + VFDB", "virulence genes in\nVFDB classes", "exoU / exoS from\neffector genes", "virulence contrasts;\nT3SS type"),
        ("PlasmidFinder", "replicon calls", "5–95% band\n(template)", "gene–replicon test"),
        ("IntegronFinder", "complete integrons,\nIn0, CALIN", "complete = intI +\nattC cassettes", "carriage by clone"),
        ("MOB-suite", "reconstructed plasmids,\nmobility", "raw calls primary;\n-g run (chromosome\nfilter) beside it", "plasmid carriage;\ngene location; checks"),
    ]
    y = 3.3
    for i, row in enumerate(rows):
        pend = False
        for (x, w, _), txt in zip(cols, row):
            _box(ax, x, y, w, 0.56, txt, fill=FILL if x == 0.05 else LIGHT, size=7.3,
                 dashed=pend, edge=PENDING if pend else ACCENT, color=GREY if pend else "black",
                 bold_first=(x == 0.05))
        for (x0, w0, _), (x1, _, _) in zip(cols[:-1], cols[1:]):
            _arrow(ax, x0 + w0 + 0.01, y + 0.28, x1 - 0.01, y + 0.28, color=PENDING if pend else GREY)
        y -= 0.64
    return fig


def draw_all(out_dir: Path, values: dict[str, str]) -> dict[str, Path]:
    out_dir = Path(out_dir)
    out_dir.mkdir(parents=True, exist_ok=True)
    out = {}
    for key, fn in (("D1", draw_d1), ("D2", draw_d2), ("D3", draw_d3)):
        fig = fn(values)
        png = out_dir / f"{key}.png"
        fig.savefig(png, dpi=300, facecolor="white")
        fig.savefig(png.with_suffix(".pdf"), facecolor="white")
        plt.close(fig)
        out[key] = png
    return out
