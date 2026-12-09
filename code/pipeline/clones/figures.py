"""Figures C1-C4 for the clone-comparative study, paper and slide profiles.

    conda activate base && python3 -m pipeline.clones.figures
    conda activate base && CLONES_PARTIAL=1 python3 -m pipeline.clones.figures   # dev

C1's tree panel is added by Task 13 once the iiita core tree returns.
"""
from __future__ import annotations

import re
import textwrap
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib.patches import Patch

from ..figures import figstyle as S
from . import cohort as K
from . import paths as P
from .phenolink import DRUGS

ORDER = P.CLONES + ["other"]
_TAB = plt.get_cmap("tab20").colors
# "other" is #6b6b6b, not tab20's #bdbdbd: against ST395 (#c49c94) the lighter grey
# sits at normal-vision dE 8.7, below the dE 15 floor, so the two were
# indistinguishable even to full colour vision, and adjacent-pair CVD separation
# failed. #6b6b6b lifts the pair to 13.5 and turns CVD separation to PASS
# (scripts/validate_palette.js, dataviz skill). tab20's own paired order is kept:
# reordering its dark steps first collapses green/orange to protan dE 0.7.
CLONE_COLOR = {c: _TAB[i] for i, c in enumerate(P.CLONES)} | {"other": "#6b6b6b"}
CLASS_COLOR = {"co-transfer": "#1b8a5a", "clonal": "#2f5d9e", "exclusion": "#c0392b",
               "none": "#bdbdbd", "untestable": "#e6e6e6"}
EXO_COLOR = {"exoS": "#2f5d9e", "exoU": "#c0392b", "both": "#7b3294", "neither": "#bdbdbd"}
VF_SHOWN = ["Adherence", "Biofilm", "Immune modulation", "Effector delivery system",
            "Motility", "Exotoxin"]


LAST_FIG: dict = {}          # builder name -> its Figure, kept for tests (savefig closes nothing)
MEDIAN_DOT = "#2f5d9e"
REST_GREY = "#bdbdbd"        # "all other genomes" in the focal-clone figures; "other" is #6b6b6b
# template Fig. 2: A total, B-G its six VFDB categories in its order; H Motility, the large
# P. aeruginosa category the S. argenteus template had no counterpart for (spec amendment 13)
T2_PANELS = [("vf_total", "Total virulence genes"), ("vf_Adherence", "Adherence"),
             ("vf_Biofilm", "Biofilm"), ("vf_Immune modulation", "Immune modulation"),
             ("vf_Exoenzyme", "Exoenzyme"), ("vf_Exotoxin", "Exotoxin"),
             ("vf_Effector delivery system", "Effector delivery system"),
             ("vf_Motility", "Motility")]


def _read(name: str) -> pd.DataFrame:
    df = pd.read_csv(P.tables_dir() / name, dtype={"genome_id": str, "st": str})
    return df


def _savefig(fig, path, tries: int = 5, pause: float = 0.5, **kw):
    """savefig, retrying EINVAL only: on /mnt/d a Windows-side scanner can briefly hold a
    PNG written moments before (full-suite load, 2026-10-25). Any other error is raised."""
    import errno
    import time
    for i in range(tries):
        try:
            return fig.savefig(path, **kw)
        except OSError as e:
            if e.errno != errno.EINVAL or i == tries - 1:
                raise
            time.sleep(pause)


def _save(fig, stem: str, profile: str) -> Path:
    p = S.PROFILES[profile]
    d = P.fig_dir() / profile
    d.mkdir(parents=True, exist_ok=True)
    out = d / f"{stem}.{p['ext']}"
    meta = {"CreationDate": None} if p["ext"] == "pdf" else {"Software": None}
    _savefig(fig, out, metadata=meta)
    if profile == "paper":
        _savefig(fig, d / f"{stem}.png", metadata={"Software": None})
    plt.close(fig)
    return out


def share(coh: pd.DataFrame, by: str) -> pd.DataFrame:
    t = pd.crosstab(coh[by], coh.clone, normalize="index") * 100
    return t.reindex(columns=ORDER, fill_value=0.0)


def _stacked(ax, t: pd.DataFrame, colors: dict, n: pd.Series):
    left = np.zeros(len(t))
    for c in t.columns:
        ax.barh(range(len(t)), t[c], left=left, color=colors[c], height=0.72,
                edgecolor="white", linewidth=0.3, label=c)
        left += t[c].to_numpy()
    # n.get: panel C reindexes to ORDER, which deliberately keeps a row for a clone
    # with no genomes, while value_counts() omits it -- n[i] would raise KeyError.
    ax.set_yticks(range(len(t)), [f"{i} (n={int(n.get(i, 0))})" for i in t.index])
    ax.set_xlim(0, 100)
    ax.set_xlabel("% of genomes")
    ax.grid(axis="y", visible=False)
    ax.invert_yaxis()


def _c1_panels(coh) -> list:
    """(title, draw(fig, ax, p)) per C1 panel -- shared by the composite and the slides."""
    def continent(fig, ax, p):
        _stacked(ax, share(coh, "continent"), CLONE_COLOR, coh.continent.value_counts())

    def period(fig, ax, p):
        periods = [lab for *_, lab in K.PERIODS]
        t = share(coh, "period").reindex(periods).dropna(how="all")
        _stacked(ax, t, CLONE_COLOR, coh.period.value_counts())

    def exo(fig, ax, p):
        e = (pd.crosstab(coh.clone, coh.exo_type, normalize="index") * 100).reindex(ORDER)
        e = e.reindex(columns=[c for c in EXO_COLOR if c in e.columns], fill_value=0)
        _stacked(ax, e, EXO_COLOR, coh.clone.value_counts())
        # Below the axes: these 0-100% stacked bars fill the whole panel, so no corner
        # is free -- "best" still landed on ST235-ST274 in the full-cohort review.
        ax.legend(loc="upper center", bbox_to_anchor=(0.5, -0.2), ncol=4,
                  frameon=False, fontsize=p["base_font"] - 1)

    def carriage(fig, ax, p):
        car = coh.groupby("clone")[["has_integron", "carbapenemase"]].mean().reindex(ORDER) * 100
        y = np.arange(len(car))
        ax.barh(y - 0.2, car.has_integron, 0.4, color="#4a3aa7", label="complete integron")
        ax.barh(y + 0.2, car.carbapenemase, 0.4, color="#e34948", label="carbapenemase gene")
        ax.set_yticks(y, car.index)
        ax.invert_yaxis()
        ax.set_xlim(0, 100)
        ax.set_xlabel("% of genomes")
        ax.legend(loc="upper center", bbox_to_anchor=(0.5, -0.2), ncol=2,
                  frameon=False, fontsize=p["base_font"] - 1)

    return [("Clone share by continent", continent),
            ("Clone share by collection period", period),
            ("T3SS effector type by clone", exo),
            ("Integron and carbapenemase carriage", carriage)]


def _clone_handles() -> list:
    return [Patch(color=CLONE_COLOR[c], label=c) for c in ORDER]


def _focal_handles(focal: str) -> list:
    return [Patch(color=CLONE_COLOR[focal], label=focal),
            Patch(color=REST_GREY, label="all other genomes")]


def c1(profile: str) -> Path:
    p = S.apply_profile(profile)
    coh = _read("cohort.csv")
    fig, ax = plt.subplots(2, 2, figsize=(p["w2"], p["w2"] * 0.68))
    for a, (title, draw) in zip(ax.ravel(), _c1_panels(coh)):
        draw(fig, a, p)
        a.set_title(title)
    fig.legend(handles=_clone_handles(), loc="upper center", ncol=7, bbox_to_anchor=(0.5, 1.04),
               fontsize=p["base_font"] - 1)
    for a, letter in zip(ax.ravel(), "ABCD"):
        S.panel_label(a, letter, p)
    fig.tight_layout()
    return _save(fig, "C1_population", profile)


def _clone_ticks(ax, pos, data, label_n: bool, show_medians: bool, labels=None):
    """Clone x-axis; on slides, n under each label and the median written above its group."""
    labels = ORDER if labels is None else labels
    if show_medians:
        for x, d in zip(pos, data):
            if len(d):
                ax.annotate(f"{np.median(d):g}", (x, np.median(d)), xytext=(0, 9),
                            textcoords="offset points", ha="center", va="bottom",
                            fontsize="small", zorder=5,
                            bbox=dict(boxstyle="round,pad=0.15", fc="white", ec="none", alpha=0.8))
    if label_n:
        ax.set_xticks(pos, [f"{c}\nn={len(d):,}" for c, d in zip(labels, data)])
    else:
        ax.set_xticks(pos, labels, rotation=60, ha="right")
    ax.grid(axis="x", visible=False)


def _box_by_clone(ax, coh, col, p, label_n: bool = False, show_medians: bool = False):
    data = [coh.loc[coh.clone == c, col].to_numpy() for c in ORDER]
    bp = ax.boxplot(data, patch_artist=True, showfliers=False, widths=0.65)
    for patch, c in zip(bp["boxes"], ORDER):
        patch.set_facecolor(CLONE_COLOR[c])
        patch.set_edgecolor("#4a4a4a")
    for m in bp["medians"]:
        m.set_color("#1a1a1a")
    _clone_ticks(ax, range(1, len(ORDER) + 1), data, label_n, show_medians)


def _p_text(p: float) -> str:
    return "p < 1e-300" if p < 1e-300 else f"p = {p:.1e}"


def _violin_by_clone(ax, coh, col, q_by_clone: dict, seed: int = P.SEED,
                     label_n: bool = False, show_medians: bool = False):
    """Template style: violin + box + jittered genomes per group, median as a large dot,
    '*' over each clone whose one-vs-rest Mann-Whitney q < 0.05."""
    data = [coh.loc[coh.clone == c, col].to_numpy(float) for c in ORDER]
    _violins(ax, data, ORDER, [CLONE_COLOR[c] for c in ORDER],
             [q_by_clone.get(c, 1.0) < 0.05 for c in ORDER], seed, label_n, show_medians)


def _violins(ax, data, labels, colors, stars, seed: int = P.SEED,
             label_n: bool = False, show_medians: bool = False):
    rng = np.random.default_rng(seed)
    pos = np.arange(1, len(labels) + 1)
    for x, d, col in zip(pos, data, colors):
        if len(d) > 1 and np.ptp(d) > 0:              # a KDE needs variation
            vp = ax.violinplot([d], positions=[x], widths=0.8, showextrema=False)
            for b in vp["bodies"]:
                b.set_facecolor(col); b.set_edgecolor("none"); b.set_alpha(0.55)
        ax.scatter(x + rng.uniform(-0.2, 0.2, len(d)), d, s=1, alpha=0.15, color="#4a4a4a",
                   linewidths=0, rasterized=True, zorder=2)
    bp = ax.boxplot(data, positions=pos, widths=0.22, showfliers=False, patch_artist=True,
                    zorder=3)
    for b in bp["boxes"]:
        b.set_facecolor("white"); b.set_alpha(0.85); b.set_edgecolor("#1a1a1a")
    for m in bp["medians"]:
        m.set_visible(False)
    ax.scatter(pos, [np.median(d) if len(d) else np.nan for d in data], s=24,
               color=MEDIAN_DOT, zorder=4)
    top = max((d.max() for d in data if len(d)), default=1.0)
    lo = min((d.min() for d in data if len(d)), default=0.0)
    pad = (top - lo) * 0.06 or 0.5
    for x, star in zip(pos, stars):
        if star:
            ax.text(x, top + pad, "*", ha="center", va="bottom", fontsize="large")
    ax.set_ylim(lo - pad, top + 3 * pad)
    _clone_ticks(ax, pos, data, label_n, show_medians, labels)


def fig_t2(profile: str) -> Path:
    """Template Fig. 2 analogue: virulence genes per genome by clone, total and by category."""
    p = S.apply_profile(profile)
    coh = _read("cohort.csv")
    kw = _read("virulence_kruskal.csv").set_index("metric")
    ovr = _read("virulence_one_vs_rest.csv")
    fig, axes = plt.subplots(2, 4, figsize=(p["w2"], p["w2"] * 0.62), squeeze=False)
    for a, L, (col, name) in zip(axes.ravel(), "ABCDEFGH", T2_PANELS):
        q = ovr[ovr.metric == col].set_index("clone").q.to_dict()
        _violin_by_clone(a, coh, col, q)
        r = kw.loc[col]
        a.set_title(f"{L}  {textwrap.fill(name, 22)}\nε² = {r.epsilon_sq:.2f}, {_p_text(r.p)}",
                    loc="left", fontsize="medium")   # wrap: only G is long enough
        a.tick_params(axis="x", labelsize="small")
    for a in axes[:, 0]:
        a.set_ylabel("genes per genome")
    fig.text(0.01, 0.005, "ε², p: Kruskal–Wallis across the 12 clones. * clone vs all other "
             "genomes, Mann–Whitney, BH q < 0.05. Large dot: median; box: interquartile range.",
             fontsize="small", va="bottom")
    fig.tight_layout(rect=(0, 0.03, 1, 1), w_pad=2.5)   # G's long title needs the gap
    LAST_FIG["t2"] = fig
    return _save(fig, "T2_virulence", profile)


def fig_t2_slides() -> list[Path]:
    """T2 at one panel per 16:9 slide, for reading: counts under the labels, medians shown."""
    p = S.apply_profile("slide")
    coh = _read("cohort.csv")
    kw = _read("virulence_kruskal.csv").set_index("metric")
    ovr = _read("virulence_one_vs_rest.csv")
    outs, figs = [], []
    for L, (col, name) in zip("ABCDEFGH", T2_PANELS):
        fig, a = plt.subplots(figsize=(p["w2"], p["w2"] * 9 / 16))
        q = ovr[ovr.metric == col].set_index("clone").q.to_dict()
        _violin_by_clone(a, coh, col, q, label_n=True, show_medians=True)
        r = kw.loc[col]
        a.set_title(f"{L}  {name}\nKruskal–Wallis across the 12 clones: ε² = {r.epsilon_sq:.2f}, "
                    f"{_p_text(r.p)}", loc="left")
        a.set_ylabel("virulence genes per genome")
        a.tick_params(axis="x", labelsize="small")
        fig.text(0.01, 0.01, "* clone vs all other genomes, Mann–Whitney, BH q < 0.05.   "
                 "Dot: median (value shown); box: interquartile range; violin: distribution; "
                 "grey points: genomes.", fontsize="small", va="bottom")
        fig.tight_layout(rect=(0, 0.04, 1, 1))
        figs.append(fig)
        slug = name.lower().replace(" ", "_")
        outs.append(_save(fig, f"T2_virulence_{L}_{slug}", "slide"))
    LAST_FIG["t2_slides"] = figs
    return outs


# ---- T3: template Fig. 3 analogue (CARD layer + ReGAIN) -------------------------------
INTRINSIC_GREY = "#8a8a86"
# fixed CARD drug-class colours; any class not listed falls back to "unknown" grey
CARD_CLASS_COLOR = {"aminoglycoside": "#1f77b4", "penicillin_beta-lactam": "#ff7f0e",
                    "multidrug": "#7b3294", "carbapenem": "#c0392b",
                    "cephalosporin": "#e377c2", "fluoroquinolone": "#2ca02c",
                    "sulfonamide": "#17becf", "tetracycline": "#bcbd22",
                    "phenicol": "#8c564b", "disinfecting_agents_and_antiseptics": "#9467bd",
                    "diaminopyrimidine": "#98df8a", "macrolide": "#e7ba52",
                    "rifamycin": "#393b79", "peptide": "#d6616b", "phosphonic_acid": "#a55194",
                    "glycopeptide": "#637939", "bicyclomycin-like": "#8c6d31",
                    "nucleoside": "#9c9ede", "unknown": "#6b6b6b"}
_SPECIES = "Pseudomonas_aeruginosa_"     # CARD's prefix on chromosomal entries, e.g. ..._catB7


def _gene_label(g: str) -> str:
    return g[len(_SPECIES):] if g.startswith(_SPECIES) else g
T3_TOP = 30


def _class_color(c: str) -> str:
    return CARD_CLASS_COLOR.get(c, CARD_CLASS_COLOR["unknown"])


def _class_label(c: str) -> str:
    return c.replace("_", " ")


def _t3_data(focal: str | None = None) -> dict:
    """focal: the clone's own commonest profiles. The cohort-wide top 30 hold only 3.5% of
    ST235 (the template's focal clone was 56% of its data, so the two coincided there)."""
    reg = P.tables_dir() / "regain"
    prof = _read("card_profiles.csv")
    car = _read("card_gene_carriage.csv").set_index("gene")
    if focal is not None:
        prof = prof[prof[focal] > 0].sort_values([focal, "n"], ascending=[False, False],
                                                 kind="stable")
    top = prof.head(T3_TOP).reset_index(drop=True)
    sets = [set(s.split(";")) for s in top.genes.fillna("")]
    shared = set.intersection(*sets)
    vary = set().union(*sets) - shared
    n_single = 0
    if focal is not None:     # a clone's profiles vary in ~40-70 genes: keep those in >= 2 bars
        single = {g for g in vary if sum(g in st for st in sets) < 2}
        vary, n_single = vary - single, len(single)
    rows = sorted(vary, key=lambda g: (bool(car.loc[g, "intrinsic"]), -car.loc[g, "n"], g))
    edges = pd.read_csv(reg / "regain_edges.csv")
    arcs = pd.read_csv(reg / "regain_network_arcs.csv")
    net = sorted(set(edges.gene_a) | set(edges.gene_b),
                 key=lambda g: (bool(car.loc[g, "intrinsic"]), car.loc[g, "gene_class"], g))
    return {"top": top, "sets": sets, "rows": rows, "n_shared": len(shared), "car": car,
            "coh": _read("cohort.csv"), "kw": _read("burden_card_kruskal.csv").iloc[0],
            "ovr": _read("burden_card_one_vs_rest.csv"), "edges": edges, "arcs": arcs,
            "net": net, "focal": focal, "n_single": n_single}


def _gene_label_colors(ax, car, axis: str = "y", full: dict | None = None):
    labs = ax.get_yticklabels() if axis == "y" else ax.get_xticklabels()
    for lab in labs:
        g = (full or {}).get(lab.get_text(), lab.get_text())
        if g in car.index and car.loc[g, "intrinsic"]:
            lab.set_color(INTRINSIC_GREY); lab.set_fontstyle("italic")
        else:
            lab.set_color("#1a1a1a")


def _t3_profiles(ax, d, p, focal: str | None = None):
    top, x = d["top"], np.arange(len(d["top"]))
    bottom = np.zeros(len(top))
    stacks = ([(top[c], CLONE_COLOR[c]) for c in ORDER] if focal is None else
              [(top[focal], CLONE_COLOR[focal]), (top.n - top[focal], REST_GREY)])
    for h, col in stacks:
        ax.bar(x, h, bottom=bottom, width=0.8, color=col, linewidth=0)
        bottom += h.to_numpy()
    for xi, n in zip(x, top.n):
        ax.text(xi, n, f" {n}", rotation=90, ha="center", va="bottom",
                fontsize=p["base_font"] - 1.5)
    ax.set_ylim(0, top.n.max() * 1.22)
    ax.set_xlim(-0.6, len(top) - 0.4)
    ax.set_xticks([])
    ax.set_ylabel("genomes")
    ax.grid(axis="x", visible=False)


def _t3_matrix(ax, d, p):
    rows, car, sets = d["rows"], d["car"], d["sets"]
    y = {g: i for i, g in enumerate(rows)}
    xs = np.arange(len(sets))
    gx, gy = np.meshgrid(xs, np.arange(len(rows)))
    ax.scatter(gx.ravel(), gy.ravel(), s=p["markersize"] * 2, color="#e6e6e6", zorder=1)
    for j, s in enumerate(sets):
        here = sorted(y[g] for g in s if g in y)
        if len(here) > 1:
            ax.plot([j, j], [here[0], here[-1]], color="#4a4a4a", lw=0.8, zorder=2)
        for g in s:
            if g in y:
                ax.scatter([j], [y[g]], s=p["markersize"] * 5, zorder=3,
                           color=INTRINSIC_GREY if car.loc[g, "intrinsic"] else "#1a1a1a")
    ax.set_yticks(range(len(rows)), [_gene_label(g) for g in rows], fontsize=p["base_font"] - 1.5)
    _gene_label_colors(ax, car, full={_gene_label(g): g for g in rows})
    ax.set_xticks(xs, d["top"].profile_id, rotation=90, fontsize=p["base_font"] - 2)
    ax.set_xlim(-0.6, len(sets) - 0.4)
    ax.set_ylim(len(rows) - 0.5, -0.5)
    ax.grid(False)
    which = f"the {len(sets)} commonest" + (f" in {d['focal']}" if d.get("focal") else "")
    single = (f", nor {d['n_single']} found in only one" if d.get("n_single") else "")
    ax.set_xlabel(f"profile ({which}); {d['n_shared']} genes carried in "
                  f"every one of them are not shown{single}", fontsize=p["base_font"] - 1)


def _t3_carriage(ax, d, p):
    rows, car = d["rows"], d["car"]
    for i, g in enumerate(rows):
        intr = bool(car.loc[g, "intrinsic"])
        ax.barh(i, car.loc[g, "pct"], height=0.7, color=_class_color(car.loc[g, "gene_class"]),
                alpha=0.4 if intr else 1.0, edgecolor=INTRINSIC_GREY if intr else "none",
                linewidth=0.6)
    ax.set_ylim(len(rows) - 0.5, -0.5)
    ax.set_yticks([])
    ax.invert_xaxis()
    ax.set_xlabel("% of genomes")
    ax.grid(axis="y", visible=False)


def _t3_class_handles(d) -> list:
    genes = set(d["rows"]) | (set() if d.get("focal") else set(d["net"]))   # focal: no panel F
    classes = sorted({d["car"].loc[g, "gene_class"] for g in genes})
    return ([Patch(color=_class_color(c), label=_class_label(c)) for c in classes]
            + [Patch(facecolor=INTRINSIC_GREY, edgecolor="#1a1a1a", label="intrinsic gene")])


def _t3_footer(ax, d, p, note: str, ncol: int, title: str = "gene class (D, F)"):
    ax.set_axis_off()
    leg = ax.legend(handles=_t3_class_handles(d), loc="upper center", ncol=ncol, frameon=False,
                    fontsize=p["base_font"] - 1.5, title=title,
                    title_fontsize=p["base_font"] - 1.5, bbox_to_anchor=(0.5, 1.0))
    if note:   # placed below the legend's own extent, so the two can never overlap
        ax.figure.canvas.draw()
        y0 = ax.transAxes.inverted().transform(
            leg.get_window_extent().transformed(ax.figure.dpi_scale_trans.inverted())
            .transformed(ax.figure.dpi_scale_trans).p0)[1]
        ax.text(0.0, y0 - 0.04, textwrap.fill(note, 175 if p["ext"] == "pdf" else 120),
                transform=ax.transAxes, ha="left", va="top", fontsize=p["base_font"] - 1.5)


def _t3_burden(ax, d, p):
    q = d["ovr"].set_index("clone").q.to_dict()
    _violin_by_clone(ax, d["coh"], "burden_card", q,
                     label_n=p["ext"] != "pdf", show_medians=p["ext"] != "pdf")
    ax.set_ylabel("CARD genes per genome")
    return f"ε² = {d['kw'].epsilon_sq:.2f}, {_p_text(d['kw'].p)}"


def _t3_heat(fig, ax, d, p):
    net, e = d["net"], d["edges"]
    m = (e.pivot(index="gene_a", columns="gene_b", values="cp")
         .reindex(index=net, columns=net).to_numpy(dtype=float, copy=True))   # pandas 3: views are read-only
    np.fill_diagonal(m, np.nan)
    cmap = plt.get_cmap("Blues").copy()
    cmap.set_bad("#d9d9d9")
    im = ax.imshow(m, cmap=cmap, vmin=0, vmax=1, aspect="auto")
    ax.set_xticks(range(len(net)), net, rotation=90, fontsize=p["base_font"] - 2)
    ax.set_yticks(range(len(net)), net, fontsize=p["base_font"] - 2)
    _gene_label_colors(ax, d["car"], "x")
    _gene_label_colors(ax, d["car"], "y")
    ax.set_xlabel("condition gene B")
    ax.set_ylabel("gene A")
    ax.grid(False)
    fig.colorbar(im, ax=ax, fraction=0.046, pad=0.02, label="P(A | B), ReGAIN")


def _t3_network(fig, ax, d, p):
    import networkx as nx
    from matplotlib.colors import LogNorm
    car, net, arcs, e = d["car"], d["net"], d["arcs"], d["edges"]
    rr = e.set_index(["gene_b", "gene_a"]).rr            # RR(to | from) for arc from -> to
    G = nx.DiGraph()
    G.add_nodes_from(net)
    w = [float(rr.get((f, t), np.nan)) for f, t in zip(arcs.from_gene, arcs.to_gene)]
    G.add_edges_from(zip(arcs.from_gene, arcs.to_gene))
    pos = nx.circular_layout(net)
    intr = {g: bool(car.loc[g, "intrinsic"]) for g in net}
    wv = np.clip(np.nan_to_num(np.array(w), nan=1.0), 0.05, None)
    norm = LogNorm(vmin=max(wv.min(), 0.1), vmax=max(wv.max(), 10))
    cmap = plt.get_cmap("plasma_r")
    edgelist = list(zip(arcs.from_gene, arcs.to_gene))
    colors = [INTRINSIC_GREY if (intr[f] or intr[t]) else cmap(norm(x))
              for (f, t), x in zip(edgelist, wv)]
    widths = [0.4 + 1.6 * (np.log10(x) - np.log10(norm.vmin)) /
              (np.log10(norm.vmax) - np.log10(norm.vmin)) for x in wv]
    nx.draw_networkx_edges(G, pos, edgelist=edgelist, ax=ax, edge_color=colors,
                           width=widths, arrows=True, arrowsize=6 if p["ext"] == "pdf" else 12,
                           alpha=0.85, node_size=p["markersize"] * 12,
                           connectionstyle="arc3,rad=0.08")
    nx.draw_networkx_nodes(G, pos, ax=ax, node_size=p["markersize"] * 12,
                           node_color=[INTRINSIC_GREY if intr[g] else
                                       _class_color(car.loc[g, "gene_class"]) for g in net],
                           edgecolors="#1a1a1a", linewidths=0.4)
    for g, (x, y) in pos.items():
        a = np.arctan2(y, x)
        ax.text(1.16 * np.cos(a), 1.16 * np.sin(a), g, fontsize=p["base_font"] - 1.5,
                ha="left" if np.cos(a) > 0.15 else "right" if np.cos(a) < -0.15 else "center",
                va="bottom" if np.sin(a) > 0.15 else "top" if np.sin(a) < -0.15 else "center",
                color=INTRINSIC_GREY if intr[g] else "#1a1a1a",
                fontstyle="italic" if intr[g] else "normal")
    ax.set_xlim(-1.8, 1.8)
    ax.set_ylim(-1.78, 1.5)
    ax.set_aspect("equal")
    ax.set_axis_off()
    sm = plt.cm.ScalarMappable(norm=norm, cmap=cmap)
    fig.colorbar(sm, ax=ax, fraction=0.035, pad=0.0, label="relative risk, acquired–acquired arcs")
    n_acq = sum(1 for f, t in edgelist if not (intr[f] or intr[t]))
    ax.text(0.0, -1.76, f"{len(edgelist)} arcs; {n_acq} between acquired genes (coloured), "
            f"{len(edgelist) - n_acq} touching an intrinsic gene (grey)",
            ha="center", va="bottom", fontsize=p["base_font"] - 1.5)


T3_TITLES = {"A": "AMR gene profiles (CARD)", "B": "CARD genes per genome",
             "C": "Genes in each profile", "D": "Gene carriage",
             "E": "Conditional probability (ReGAIN)", "F": "ReGAIN network"}


T3_NOTE = ("Grey italic = intrinsic gene (OXA-50 family, PDC, or carried by >95% of genomes); "
           "profiles and burden count every CARD gene, as the template does. B: Kruskal–Wallis "
           "across the 12 clones; * clone vs all other genomes, Mann–Whitney, BH q < 0.05. "
           "E–F: ReGAIN v1.8.0 on the 23 CARD genes in 5–95% of genomes, 500 bootstraps, arcs "
           "kept at bootstrap strength ≥ 0.5; no lineage correction.")


def _t3_upset(fig, spec, d, p, focal: str | None = None):
    """A over C (profile columns), D left of C (gene rows); limits aligned, no shared axes,
    so hiding D's ticks cannot hide C's gene names."""
    g = spec.subgridspec(2, 2, height_ratios=[0.32, 1], width_ratios=[0.2, 1])
    axA, axC, axD = fig.add_subplot(g[0, 1]), fig.add_subplot(g[1, 1]), fig.add_subplot(g[1, 0])
    _t3_profiles(axA, d, p, focal)
    _t3_matrix(axC, d, p)
    _t3_carriage(axD, d, p)
    return axA, axC, axD


def fig_t3(profile: str) -> Path:
    """Template Fig. 3 analogue: CARD profiles (UpSet A/C/D), burden, ReGAIN CP and network.
    Intrinsic genes (OXA-50 family, PDC, core >95%) are grey/italic throughout."""
    p = S.apply_profile(profile)
    d = _t3_data()
    fig = plt.figure(figsize=(p["w2"], p["w2"] * 1.4), layout="constrained")
    # C carries ~40 gene rows: the UpSet row gets the height they need at 5 pt
    gs = fig.add_gridspec(4, 1, height_ratios=[1.95, 0.42, 1.18, 0.36])
    axA, axC, axD = _t3_upset(fig, gs[0], d, p)
    axB = fig.add_subplot(gs[1])
    sub = _t3_burden(axB, d, p)
    bot = gs[2].subgridspec(1, 2, width_ratios=[1, 1.05])
    axE, axF = fig.add_subplot(bot[0]), fig.add_subplot(bot[1])
    _t3_heat(fig, axE, d, p)
    _t3_network(fig, axF, d, p)
    for L, a in zip("ABCDEF", (axA, axB, axC, axD, axE, axF)):
        a.set_title(f"{L}  {T3_TITLES[L]}" + (f"   {sub}" if L == "B" else ""), loc="left")
    fig.legend(handles=_clone_handles(), loc="outside upper center", ncol=13,
               fontsize=p["base_font"] - 1.5, frameon=False, columnspacing=0.8,
               handlelength=1.0)
    _t3_footer(fig.add_subplot(gs[3]), d, p, T3_NOTE, ncol=6)
    LAST_FIG["t3"] = fig
    return _save(fig, "T3_resistance", profile)


def _t3_acd_slide(d, p, W, H, focal: str | None = None):
    # ~40 gene rows and 30 count labels: slide-size type cannot fit, so this one slide
    # drops to ~11 pt (gene names ~9.5 pt)
    q = dict(p, base_font=11.0, markersize=p["markersize"] * 0.75)
    with plt.rc_context({"font.size": 11.0, "axes.titlesize": 13.0, "axes.labelsize": 11.0,
                         "xtick.labelsize": 10.0, "ytick.labelsize": 10.0}):
        fig = plt.figure(figsize=(W, H * 1.6), layout="constrained")
        gs = fig.add_gridspec(2, 1, height_ratios=[1, 0.07])
        axA, axC, axD = _t3_upset(fig, gs[0], d, q, focal)
        for L, a in (("A", axA), ("C", axC), ("D", axD)):
            extra = f": {focal} vs all other genomes" if focal and L == "A" else ""
            a.set_title(f"{L}  {T3_TITLES[L]}{extra}", loc="left")
            a.tick_params(labelsize=10.0)   # ticks are rebuilt from rcParams at draw time
        handles = _clone_handles() if focal is None else _focal_handles(focal)
        fig.legend(handles=handles, loc="outside upper center", ncol=13,
                   fontsize=q["base_font"] - 1, frameon=False, columnspacing=0.8,
                   handlelength=1.0)
        _t3_footer(fig.add_subplot(gs[1]), d, q, "", ncol=5, title="gene class (D)")
    return fig


def fig_t3_slides() -> list[Path]:
    """T3 at slide size: the UpSet block (A, C, D) on one slide, then B, E and F."""
    p = S.apply_profile("slide")
    d = _t3_data()
    W, H = p["w2"], p["w2"] * 9 / 16
    outs, figs = [], []

    fig = _t3_acd_slide(d, p, W, H)
    figs.append(fig); outs.append(_save(fig, "T3_resistance_ACD_profiles", "slide"))

    fig, ax = plt.subplots(figsize=(W, H), layout="constrained")
    sub = _t3_burden(ax, d, p)
    ax.set_title(f"B  {T3_TITLES['B']}\nKruskal–Wallis across the 12 clones: {sub}", loc="left")
    figs.append(fig); outs.append(_save(fig, "T3_resistance_B_burden", "slide"))

    fig, ax = plt.subplots(figsize=(W, H * 1.25), layout="constrained")
    _t3_heat(fig, ax, d, p)
    ax.set_title(f"E  {T3_TITLES['E']}\nP(row gene | column gene); grey italic = intrinsic gene",
                 loc="left")
    figs.append(fig); outs.append(_save(fig, "T3_resistance_E_conditional_probability", "slide"))

    fig, ax = plt.subplots(figsize=(W, H * 1.25), layout="constrained")
    _t3_network(fig, ax, d, p)
    ax.set_title(f"F  {T3_TITLES['F']} (arcs at bootstrap strength ≥ 0.5)", loc="left")
    figs.append(fig); outs.append(_save(fig, "T3_resistance_F_network", "slide"))
    LAST_FIG["t3_slides"] = figs
    return outs


# ---- focal clone vs the rest: the template's own design, for the five largest clones ------
FOCAL_N = 5
FOCAL_NOTE = ("δ: Cliff's delta, clone vs all other genomes (positive = higher in the clone). "
              "q: Mann–Whitney, BH across every clone × measure in the table; * q < 0.05. "
              "Large dot: median; box: interquartile range.")


def focal_clones(coh, k: int = FOCAL_N) -> list[str]:
    """The k largest named clones by genome count (the template contrasts one clone with the rest)."""
    return list(coh.loc[coh.clone != "other", "clone"].value_counts().index[:k])


def _focal_panel(ax, coh, col, clone, row, label_n: bool, show_medians: bool) -> str:
    """Clone vs every other genome; returns the δ/q line for the panel title. The star goes
    in the title: drawn over the violin it collided with the median label."""
    data = [coh.loc[coh.clone == clone, col].to_numpy(float),
            coh.loc[coh.clone != clone, col].to_numpy(float)]
    _violins(ax, data, [clone, "rest"], [CLONE_COLOR[clone], REST_GREY], [False, False],
             label_n=label_n, show_medians=show_medians)
    q = "q < 1e-300" if row.q < 1e-300 else f"q = {row.q:.1e}"
    return f"δ = {row.cliffs_delta:+.2f}, {q}" + (" *" if row.q < 0.05 else "")


def _ovr_row(t: pd.DataFrame, metric: str, clone: str):
    r = t[(t.metric == metric) & (t.clone == clone)]
    assert len(r) == 1, (metric, clone, len(r))
    return r.iloc[0]


def fig_t2_focal(clone: str, profile: str) -> Path:
    """Template Fig. 2 design: the eight T2 measures, one clone against all other genomes."""
    p = S.apply_profile(profile)
    coh, ovr = _read("cohort.csv"), _read("virulence_one_vs_rest.csv")
    slide = p["ext"] != "pdf"
    fig, axes = plt.subplots(2, 4, figsize=(p["w2"], p["w2"] * (0.62 if slide else 0.55)),
                             squeeze=False, layout="constrained")
    for a, L, (col, name) in zip(axes.ravel(), "ABCDEFGH", T2_PANELS):
        sub = _focal_panel(a, coh, col, clone, _ovr_row(ovr, col, clone), True, slide)
        a.set_title(f"{L}  {textwrap.fill(name, 26)}\n{sub}", loc="left",
                    fontsize="small" if slide else "medium")
        a.tick_params(axis="x", labelsize="small")
    for a in axes[:, 0]:
        a.set_ylabel("genes per genome")
    fig.suptitle(f"Virulence genes: {clone} vs all other genomes", x=0.01, ha="left")
    fig.text(0.01, 0.0, FOCAL_NOTE, fontsize="x-small" if slide else "small", va="top",
             wrap=True)
    LAST_FIG["t2_focal"] = fig
    return _save(fig, f"T2_focal_{clone}_virulence", profile)


T3_FOCAL_NOTE = ("A: the {clone} genomes' 30 commonest CARD gene profiles; each bar splits the "
                 "genomes with that profile into {clone} and all others. Grey italic = intrinsic "
                 "gene (OXA-50 family, PDC, or carried by >95% of genomes); profiles and burden "
                 "count every CARD gene, as the template does.")


def _t3_focal_burden(ax, d, clone, p, slide: bool) -> str:
    return _focal_panel(ax, d["coh"], "burden_card", clone,
                        _ovr_row(d["ovr"], "burden_card", clone), True, slide)


def fig_t3_focal(clone: str, profile: str) -> list[Path]:
    """Template Fig. 3 A-D design for one clone: profile bars split clone / rest, and the
    CARD burden clone vs rest. E-F (ReGAIN) are cohort-wide and stay in T3."""
    p = S.apply_profile(profile)
    d = _t3_data(focal=clone)
    if profile == "paper":
        fig = plt.figure(figsize=(p["w2"], p["w2"] * 1.15), layout="constrained")
        gs = fig.add_gridspec(3, 1, height_ratios=[1.95, 0.55, 0.12])
        axA, axC, axD = _t3_upset(fig, gs[0], d, p, focal=clone)
        bot = gs[1].subgridspec(1, 2, width_ratios=[0.3, 1])
        axB = fig.add_subplot(bot[0])
        sub = _t3_focal_burden(axB, d, clone, p, False)
        axB.set_ylabel("CARD genes per genome")
        for L, a in zip("ABCD", (axA, axB, axC, axD)):
            a.set_title(f"{L}  {T3_TITLES[L]}" + (f"\n{sub}" if L == "B" else ""), loc="left")
        fig.legend(handles=_focal_handles(clone), loc="outside upper center", ncol=2,
                   frameon=False, fontsize=p["base_font"] - 1)
        _t3_footer(fig.add_subplot(bot[1]), d, p, "", ncol=3, title="gene class (D)")
        axN = fig.add_subplot(gs[2])             # the note spans the page; B's row cannot hold it
        axN.set_axis_off()
        axN.text(0.0, 1.0, textwrap.fill(T3_FOCAL_NOTE.format(clone=clone) + " " + FOCAL_NOTE, 175),
                 transform=axN.transAxes, ha="left", va="top", fontsize=p["base_font"] - 1.5)
        LAST_FIG["t3_focal"] = [fig]
        return [_save(fig, f"T3_focal_{clone}_resistance", profile)]

    W, H = p["w2"], p["w2"] * 9 / 16
    fig1 = _t3_acd_slide(d, p, W, H, focal=clone)
    out1 = _save(fig1, f"T3_focal_{clone}_ACD_profiles", "slide")
    fig2, ax = plt.subplots(figsize=(W * 0.6, H), layout="constrained")
    sub = _t3_focal_burden(ax, d, clone, p, True)
    ax.set_ylabel("CARD genes per genome")
    ax.set_title(f"B  {T3_TITLES['B']}: {clone} vs all other genomes\n{sub}", loc="left")
    out2 = _save(fig2, f"T3_focal_{clone}_B_burden", "slide")
    LAST_FIG["t3_focal"] = [fig1, fig2]
    return [out1, out2]


def c2_categories(coh=None) -> list[str]:
    coh = _read("cohort.csv") if coh is None else coh
    return [c for c in VF_SHOWN if f"vf_{c}" in coh.columns]


def c2(profile: str) -> Path:
    p = S.apply_profile(profile)
    coh = _read("cohort.csv")
    cats = c2_categories(coh)
    fig, axes = plt.subplots(2, 3, figsize=(p["w2"], p["w2"] * 0.62), squeeze=False)
    for a, c in zip(axes.ravel(), cats):
        _box_by_clone(a, coh, f"vf_{c}", p)
        a.set_title(c)
        a.set_ylabel("genes per genome")
    for a in axes.ravel()[len(cats):]:
        a.set_visible(False)
    fig.tight_layout()
    return _save(fig, "C2_virulence", profile)


def _c3_panels(coh, prev, co, slide: bool = False) -> list:
    """(title, draw(fig, ax, p)) per C3 panel -- shared by the composite and the slides."""
    top = prev.loc[P.CLONES].max().sort_values(ascending=False).index[:20]

    def families(fig, ax, p):
        m = prev.loc[ORDER, top]
        im = ax.imshow(m.to_numpy(), aspect="auto", cmap="Blues", vmin=0, vmax=100)
        ax.set_yticks(range(len(m)), m.index)
        ax.set_xticks(range(len(top)), top, rotation=70 if not slide else 45, ha="right",
                      fontsize=p["base_font"] - 1.5)
        ax.grid(False)
        fig.colorbar(im, ax=ax, label="% carriage", fraction=0.04)

    def burden(fig, ax, p):
        _box_by_clone(ax, coh, "burden", p, label_n=slide, show_medians=slide)
        ax.set_ylabel("acquired families per genome")

    def lineage(fig, ax, p):
        ok = co[np.isfinite(co.or_cmh) & np.isfinite(co.or_crude) & (co.or_crude > 0)]
        for cls, g in ok.groupby("class"):
            ax.scatter(np.log2(g.or_crude), np.log2(g.or_cmh), s=p["markersize"] * 3,
                       color=CLASS_COLOR[cls], label=f"{cls} ({len(g)})", alpha=0.85,
                       edgecolor="white", linewidth=0.3)
        lim = np.nanmax(np.abs(np.log2(ok[["or_crude", "or_cmh"]].to_numpy()))) if len(ok) else 1
        ax.plot([-lim, lim], [-lim, lim], color="#8a8a86", ls="--", lw=0.8)
        ax.axhline(0, color="#8a8a86", lw=0.6)
        ax.set_xlabel("log2 OR, crude")
        ax.set_ylabel("log2 OR, within ST (CMH)")
        ax.legend(fontsize=p["base_font"] - 1.5, loc="upper left")

    def network(fig, a, p):
        ct = co[co["class"] == "co-transfer"]
        nodes = sorted(set(ct.gene_a) | set(ct.gene_b))
        a.set_axis_off()
        if nodes:
            th = np.linspace(0, 2 * np.pi, len(nodes), endpoint=False)
            xy = {n: (np.cos(t), np.sin(t)) for n, t in zip(nodes, th)}
            w = np.log2(ct.or_cmh.clip(lower=1))
            for (_, r), lw in zip(ct.iterrows(), w):
                (x0, y0), (x1, y1) = xy[r.gene_a], xy[r.gene_b]
                a.plot([x0, x1], [y0, y1], color=CLASS_COLOR["co-transfer"],
                       lw=0.4 + 2.6 * lw / max(w.max(), 1), alpha=0.7)
            for n, (x, y) in xy.items():
                a.scatter([x], [y], s=p["markersize"] * 6, color="#1a1a1a", zorder=3)
                # anchored on the side facing away from the ring, so a label never
                # sits on its own node (centred labels overlapped the side nodes)
                a.text(1.09 * x, 1.09 * y, n, fontsize=p["base_font"] - 1.5,
                       ha="left" if x > 0.15 else "right" if x < -0.15 else "center",
                       va="bottom" if y > 0.15 else "top" if y < -0.15 else "center")
            a.set_xlim(-1.75, 1.75)
            a.set_ylim(-1.35, 1.35)

    return [("Acquired gene families by clone", families),
            ("Acquired resistance burden", burden),
            ("Lineage correction of co-occurrence", lineage),
            ("Co-transferred gene pairs (CMH)", network)]


def _c3_data():
    prev = pd.read_csv(P.tables_dir() / "family_prevalence_by_clone.csv", index_col=0)
    return _read("cohort.csv"), prev, _read("cooccurrence.csv")


def c3(profile: str) -> Path:
    p = S.apply_profile(profile)
    fig, ax = plt.subplots(2, 2, figsize=(p["w2"], p["w2"] * 0.85))
    for a, (title, draw) in zip(ax.ravel(), _c3_panels(*_c3_data())):
        draw(fig, a, p)
        a.set_title(title)
    for a2, letter in zip(ax.ravel(), "ABCD"):
        S.panel_label(a2, letter, p)
    fig.tight_layout()
    return _save(fig, "C3_resistome", profile)


def _drug_label(code: str) -> str:
    """Display name for a drug code (C_T is the file-safe form of C/T)."""
    return code.replace("_", "/")


def resistance_matrix() -> pd.DataFrame:
    t = _read("phenolink_by_stratum.csv")
    t = t[t.included]
    m = t.pivot(index="drug", columns="stratum", values="pct_R")
    return m.reindex(index=DRUGS, columns=[c for c in ORDER])


def forest_points(cmh: pd.DataFrame, exposure: str) -> pd.DataFrame:
    """C4B rows for one exposure: drugs with >= 1 exposed genome and a finite CMH OR.
    A 0-exposed row has no estimate (zero-cell shifting would invent one). A drug with a
    single qualifying stratum (pooled "other") is not lineage-corrected."""
    g = cmh[(cmh.exposure == exposure) & (cmh.n_exposed > 0)]
    g = g[np.isfinite(g.or_cmh.to_numpy(float))]
    return g.assign(lineage_corrected=g.n_strata >= 2)


def _c4_panels(m, cmh) -> list:
    """(title, draw(fig, ax, p)) per C4 panel -- shared by the composite and the slides."""
    def heat(fig, ax, p):
        im = ax.imshow(m.to_numpy(), aspect="auto", cmap="Reds", vmin=0, vmax=100)
        for i in range(m.shape[0]):
            for j in range(m.shape[1]):
                v = m.iat[i, j]
                if np.isfinite(v):
                    ax.text(j, i, f"{v:.0f}", ha="center", va="center",
                            fontsize=p["base_font"] - 2,
                            color="white" if v > 60 else "#1a1a1a")
        ax.set_xticks(range(m.shape[1]), m.columns, rotation=60, ha="right")
        ax.set_yticks(range(m.shape[0]), [_drug_label(d) for d in m.index])
        ax.grid(False)
        fig.colorbar(im, ax=ax, fraction=0.035, label="% R")

    def forest(fig, ax, p):
        sty = {"any": ("o", "#1a1a1a"), "acquired": ("s", "#e34948"),
               "chromosomal": ("^", "#2f5d9e")}
        pos = {d: i for i, d in enumerate(DRUGS)}
        for k, (mk, col) in sty.items():
            g = forest_points(cmh, k)
            y = g.drug.map(pos).to_numpy(float) + {"any": 0, "acquired": -0.22, "chromosomal": 0.22}[k]
            for lc in (True, False):
                m_ = (g.lineage_corrected == lc).to_numpy()
                if not m_.any():
                    continue
                ax.errorbar(g.or_cmh[m_], y[m_],
                            xerr=[g.or_cmh[m_] - g.cmh_lo[m_], g.cmh_hi[m_] - g.or_cmh[m_]],
                            fmt=mk, color=col, mfc=col if lc else "white", ms=p["markersize"] * 0.8,
                            lw=0.8, label=k if lc else None)
        ax.axvline(1, color="#8a8a86", ls="--", lw=0.8)
        ax.set_xscale("log")
        ax.set_yticks(range(len(DRUGS)), [_drug_label(d) for d in DRUGS])
        ax.invert_yaxis()
        ax.set_xlabel("OR for R, within clone (CMH)")
        from matplotlib.lines import Line2D
        ax.plot([], [], ls="none", marker="o", mfc="white", mec="#5a5a5a", color="#5a5a5a",
                label="open: one stratum,\nnot lineage-corrected")
        # below the axes: the lower-right corner holds the C/T and ATM intervals
        ax.legend(fontsize=p["base_font"] - 1.5, loc="upper center",
                  bbox_to_anchor=(0.5, -0.17), ncol=2, frameon=False)

    return [("% resistant (clones with ≥10 R and ≥10 S)", heat),
            ("Mechanism → resistance", forest)]


def c4(profile: str) -> Path:
    p = S.apply_profile(profile)
    fig, ax = plt.subplots(1, 2, figsize=(p["w2"], p["w2"] * 0.45),
                           gridspec_kw={"width_ratios": [2.2, 1]})
    for a, (title, draw) in zip(ax, _c4_panels(resistance_matrix(), _read("phenolink_cmh.csv"))):
        draw(fig, a, p)
        a.set_title(title)
    for a, letter in zip(ax, "AB"):
        S.panel_label(a, letter, p)
    fig.tight_layout()
    return _save(fig, "C4_phenotype_link", profile)


def _slide(stem: str, letter: str, title: str, draw, legend=None) -> tuple:
    """One panel on one 16:9 slide; the letter keeps the composite's panel name."""
    p = S.apply_profile("slide")
    fig, ax = plt.subplots(figsize=(p["w2"], p["w2"] * 9 / 16))
    draw(fig, ax, p)
    ax.set_title(f"{letter}  {title}", loc="left")
    if legend:
        ax.legend(handles=legend, loc="center left", bbox_to_anchor=(1.01, 0.5), frameon=False)
    fig.tight_layout()
    slug = re.sub(r"[^a-z0-9]+", "_", title.lower()).strip("_")
    return fig, _save(fig, f"{stem}_{letter}_{slug}", "slide")


def c_slides() -> list[Path]:
    """C1-C4 at one panel per 16:9 slide, for reading."""
    coh = _read("cohort.csv")
    jobs = [("C1_population", L, t, d, _clone_handles() if L in "AB" else None)
            for L, (t, d) in zip("ABCD", _c1_panels(coh))]
    for L, c in zip("ABCDEFGH", c2_categories(coh)):
        def d2(fig, ax, p, c=c):
            _box_by_clone(ax, coh, f"vf_{c}", p, label_n=True, show_medians=True)
            ax.set_ylabel("genes per genome")
        jobs.append(("C2_virulence", L, c, d2, None))
    jobs += [("C3_resistome", L, t, d, None)
             for L, (t, d) in zip("ABCD", _c3_panels(*_c3_data(), slide=True))]
    jobs += [("C4_phenotype_link", L, t, d, None)
             for L, (t, d) in zip("AB", _c4_panels(resistance_matrix(),
                                                   _read("phenolink_cmh.csv")))]
    figs, outs = [], []
    for job in jobs:
        f, out = _slide(*job)
        figs.append(f); outs.append(out)
    LAST_FIG["c_slides"] = figs
    return outs


def build_all() -> list[Path]:
    # T3's six panels do not fit one slide at 16 pt (constrained layout collapses);
    # fig_t3_slides is its slide form
    focal = focal_clones(_read("cohort.csv"))
    return ([f(prof) for prof in ("paper", "slide") for f in (c1, c2, c3, c4, fig_t2)]
            + [fig_t3("paper")] + fig_t2_slides() + c_slides() + fig_t3_slides()
            + [fig_t2_focal(c, prof) for c in focal for prof in ("paper", "slide")]
            + [o for c in focal for prof in ("paper", "slide") for o in fig_t3_focal(c, prof)]
            + _plasmid_figures())


def _plasmid_figures() -> list[Path]:
    from . import figures_plasmid       # imported here: figures_plasmid itself imports this module
    return figures_plasmid.build()


if __name__ == "__main__":
    for o in build_all():
        print(o)
