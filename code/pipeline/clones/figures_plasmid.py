"""Figures C5-C8: the MOB-suite plasmid section, one panel per 16:9 slide (as C1-C4's slides).

    conda activate base && python3 -m pipeline.clones.figures_plasmid

Every panel is drawn from a results/clones CSV written by run_analysis.plasmid_tables, and every
operation behind it is a row of docs/research/2026-10-28-plasmid-methods-evidence.md (cited by row
in the comments). Raw MOB-suite output is primary; the cohort `-g` run (chromosome filter) is shown beside it.
"""
from __future__ import annotations

from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib.patches import Patch

from . import paths as P
from .figures import CLASS_COLOR, CLONE_COLOR, LAST_FIG, ORDER, _read, _slide, _violins

RAW, FILT = "#2f5d9e", "#97aecf"        # FILT: RAW mixed 50% with white (same hue), the -g arm
G_LABEL = "with chromosome filter (-g)"
MOB_COLOR = {"conjugative": "#c0392b", "mobilizable": "#e69f00", "non-mobilizable": "#bdbdbd"}
PF_COLOR = {"template": "#1b8a5a", "plasmidfinder_default": "#a6dba0", "mob": "#2f5d9e"}
PF_LABEL = {"template": "PlasmidFinder 80/80", "plasmidfinder_default": "PlasmidFinder 90/60"}
PLACE_COLOR = {"ae985": "#2f5d9e", "other_plasmid": "#9ecae1", "chromosome": "#8a8a86",
               "absent": "#ffffff"}
SHOWN_FAMILIES = 30                 # display cut for C6 (register O20); the workbook has every family
HIGHLIGHT = "AE788"                 # the blaKPC plasmid the filter masks (truth arm)


def _err(v, lo, hi):
    """Interval half-widths, floored at 0 (a Wilson bound at p = 0 or 1 equals p up to rounding)."""
    v = np.asarray(v, float)
    return [np.clip(v - np.asarray(lo, float), 0, None), np.clip(np.asarray(hi, float) - v, 0, None)]


def _ticks(ax, labels, n=None, rot=0):
    """Clone labels with n on a second line, horizontal: rotated two-line labels overlap."""
    lab = [f"{c}\n{int(n[c]):,}" if n is not None else c for c in labels]
    ax.set_xticks(range(len(labels)), lab, rotation=rot, ha="right" if rot else "center",
                  fontsize="x-small")
    if n is not None:
        ax.annotate("n =", (0, 0), xycoords="axes fraction", xytext=(-6, -14), textcoords="offset points",
                    ha="right", va="top", fontsize="x-small")


# --- C5 plasmid content by clone ---------------------------------------------------------------
def _c5_panels(car: pd.DataFrame, gen: pd.DataFrame, clu: pd.DataFrame) -> list:
    car = car.reindex(ORDER)

    def a(fig, ax, p):                                   # O3, O6, O10
        x = np.arange(len(ORDER))
        for off, col, lo, hi, color, lab in (
                (-0.2, "pct_any", "lo", "hi", RAW, "MOB-suite (raw)"),
                (0.2, "pct_any_f", "lo_f", "hi_f", FILT, G_LABEL)):
            v = car[col].to_numpy()
            ax.bar(x + off, v, width=0.4, color=color, edgecolor="white", label=lab)
            ax.errorbar(x + off, v, yerr=_err(v, car[lo], car[hi]), fmt="none", ecolor="#1a1a1a",
                        elinewidth=0.8, capsize=2)
        _ticks(ax, ORDER, car.n)
        ax.set_ylim(0, 100)
        ax.set_ylabel("% of genomes with ≥1 plasmid\n(Wilson 95% CI)")

    def b(fig, ax, p):                                   # O3 (V: violin)
        data = [gen.loc[gen.clone == c, "n_plasmids"].to_numpy(float) for c in ORDER]
        _violins(ax, data, ORDER, [CLONE_COLOR[c] for c in ORDER], [False] * len(ORDER),
                 label_n=True)
        for i, c in enumerate(ORDER, 1):
            ax.scatter(i, car.loc[c, "mean_plasmids"], marker="D", s=22, color="#c0392b", zorder=5)
        ax.set_ylabel("reconstructed plasmids per genome")

    def c(fig, ax, p):                                   # O4
        bottom = np.zeros(len(ORDER))
        for m, col in (("conjugative", "pct_conjugative"), ("mobilizable", "pct_mobilizable"),
                       ("non-mobilizable", "pct_nonmobilizable")):
            v = car[col].fillna(0).to_numpy()
            ax.bar(range(len(ORDER)), v, bottom=bottom, color=MOB_COLOR[m], edgecolor="white", label=m)
            bottom += v
        _ticks(ax, ORDER, car.n_plasmids)
        ax.set_ylim(0, 100)
        ax.set_ylabel("% of the clone's reconstructed plasmids")

    def d(fig, ax, p):                                   # O5, O6 (masked fraction as a number)
        m = clu[[f"pct_{c}" for c in ORDER]].to_numpy(float)
        im = ax.imshow(m, aspect="auto", cmap="Blues", vmin=0, vmax=100)
        ax.set_xticks(range(len(ORDER)), ORDER, rotation=45, ha="right")
        rows = [f"{r.cluster_id}  {r.rep} / {r.relaxase}" for r in clu.itertuples()]
        ax.set_yticks(range(len(clu)), rows)
        for t in ax.get_yticklabels():
            if t.get_text().startswith(HIGHLIGHT):
                t.set_fontweight("bold")
        for i, r in enumerate(clu.itertuples()):
            ax.text(len(ORDER) + 0.1, i, f"{r.pct_pf80:.0f}", va="center", fontsize="small")
            ax.text(len(ORDER) + 1.3, i, f"{100 * r.masked_frac:.0f}", va="center", fontsize="small")
        ax.text(len(ORDER) + 0.1, -1, "PF80 %", fontsize="small", rotation=45)
        ax.text(len(ORDER) + 1.3, -1, "masked %", fontsize="small", rotation=45)
        ax.set_xlim(-0.5, len(ORDER) + 2.3)
        ax.grid(False)
        fig.colorbar(im, ax=ax, fraction=0.025, pad=0.12, label="% of clone's genomes")

    return [("Plasmid carriage by clone", a), ("Plasmids per genome", b),
            ("Predicted mobility", c), ("Top 20 MOB-clusters by clone", d)]


# --- C6 where acquired resistance genes sit ----------------------------------------------------
def _c6_panels(fam: pd.DataFrame, cf: pd.DataFrame, pairs: pd.DataFrame) -> list:
    def a(fig, ax, p):                                   # O8, O9, O10
        y = np.arange(len(fam))
        for off, col, lo, hi, color, lab in ((-0.2, "pct_plasmid", "lo", "hi", RAW, "MOB-suite (raw)"),
                                             (0.2, "pct_plasmid_f", "lo_f", "hi_f", FILT, G_LABEL)):
            v = fam[col].to_numpy()                      # inverted y: raw (y - 0.2) sits above -g
            ax.barh(y + off, v, height=0.4, color=color, label=lab)
            ax.errorbar(v, y + off, xerr=_err(v, fam[lo], fam[hi]), fmt="none", ecolor="#1a1a1a",
                        elinewidth=0.6)
        ax.set_yticks(y, [f"{f} (n={n})" for f, n in zip(fam.family, fam.n)], fontsize="small")
        ax.invert_yaxis()
        ax.set_xlim(0, 100)
        ax.set_xlabel(f"% of hits on contigs MOB-suite assigns to a plasmid (Wilson 95% CI);\n"
                      f"the {len(fam)} most frequent families")

    def b(fig, ax, p):
        fams = list(fam.family)
        t = cf[cf.family.isin(fams) & cf.clone.isin(ORDER)]
        xs = t.clone.map({c: i for i, c in enumerate(ORDER)})
        ys = t.family.map({f: i for i, f in enumerate(fams)})
        sc = ax.scatter(xs, ys, c=t.pct_plasmid, s=8 + 3 * np.sqrt(t.n) * 4, cmap="viridis",
                        vmin=0, vmax=100, edgecolors="none")
        ax.set_xticks(range(len(ORDER)), ORDER, rotation=45, ha="right")
        ax.set_yticks(range(len(fams)), fams, fontsize="small")
        ax.invert_yaxis()
        fig.colorbar(sc, ax=ax, fraction=0.025, label="% of hits on plasmid contigs")

    def c(fig, ax, p):                                   # O11 (descriptive only)
        rng = np.random.default_rng(P.SEED)
        for i, k in enumerate(("co-transfer", "clonal")):
            v = 100 * pairs.loc[pairs["class"] == k, "frac_same"].dropna().to_numpy()
            ax.scatter(i + rng.uniform(-0.15, 0.15, len(v)), v, s=18, color=CLASS_COLOR[k], alpha=0.8)
            if len(v):
                ax.plot([i - 0.25, i + 0.25], [np.median(v)] * 2, color="#1a1a1a", lw=1.5)
        ax.set_xticks([0, 1], [f"{k}\n({int((pairs['class'] == k).sum())} pairs)"
                               for k in ("co-transfer", "clonal")])
        ax.set_xlim(-0.6, 1.6)
        ax.set_ylabel("% of genomes with both genes in which\none reconstructed plasmid carries both")

    return [("Acquired genes on plasmid contigs", a), ("By clone and gene family", b),
            ("Gene pairs on the same plasmid", c)]


# --- C7 checking MOB-suite in this species -----------------------------------------------------
def _c7_panels(depth: pd.DataFrame, region: pd.DataFrame, truth: pd.DataFrame | None) -> list:
    panels = []
    if truth is not None:
        def a(fig, ax, p):                               # O12
            t = truth.sort_values("annotated_bp")
            y = np.arange(len(t))
            raw, g = 100 * t.raw_bp / t.annotated_bp, 100 * t.g_bp / t.annotated_bp
            ax.barh(y + 0.2, raw, height=0.4, color=RAW, label="MOB-suite (raw)")
            ax.barh(y - 0.2, g, height=0.4, color=FILT, label=G_LABEL)
            for yi, r, gg in zip(y, raw, g):                 # a zero is a result, not missing data
                for off, v in ((0.2, r), (-0.2, gg)):
                    if v == 0:
                        ax.text(0.8, yi + off, "0", va="center", fontsize="x-small", color="#555")
            lab = [f"{gid}  ({k} plasmid{'s' if k > 1 else ''}, {bp / 1000:,.0f} kb)"
                   for gid, k, bp in zip(t.genome_id, t.n_annotated, t.annotated_bp)]
            ax.set_yticks(y, lab, fontsize="x-small")
            ax.set_xlim(0, 105)
            ax.set_xlabel("% of annotated plasmid bp that MOB-suite assigns to a plasmid")
        panels.append(("A", "Closed genomes: annotated plasmid recovered", a))

    def b(fig, ax, p):                                   # O13 (one-directional reading)
        groups = ["AE985", "AF876", "other plasmid"]
        rng = np.random.default_rng(P.SEED)
        ch = depth[depth.group == "chromosome"]
        lo, hi = ch.q05.median(), ch.q95.median()
        ax.axhspan(lo, hi, color="#e0e0e0", zorder=0, label="chromosome contigs, median 5–95%")
        ax.axhline(1, color="#555", ls="--", lw=1)
        for i, g in enumerate(groups):
            v = depth.loc[depth.group == g, "median_rel_depth"].to_numpy()
            ax.scatter(i + rng.uniform(-0.25, 0.25, len(v)), v, s=3, alpha=0.3, color="#4a4a4a",
                       rasterized=True)
            if len(v):
                ax.boxplot([v], positions=[i], widths=0.35, showfliers=False)
        ax.set_yscale("log")
        n = depth.groupby("group").genome_id.nunique()
        ax.set_xticks(range(len(groups)), [f"{g}\n({int(n.get(g, 0))} genomes)" for g in groups])
        ax.set_ylabel("contig depth / median chromosome depth\n(per-genome median; log)")
    panels.append(("B", "SPAdes depth relative to chromosome", b))

    def c(fig, ax, p):                                   # O14 (continuous shares, no majority rule)
        rows = []
        for called in (True, False):
            r = region[region.called_ae985 == called]
            pr = r[r.present]
            share = {k: 100 * pr[f"share_{k}"].sum() / len(r) for k in ("ae985", "other_plasmid", "chromosome")}
            rows.append({"absent": 100 * (~r.present).sum() / len(r), **share, "n": len(r)})
        t = pd.DataFrame(rows, index=["AE985 called", "AE985 not called"])
        left = np.zeros(2)
        for k, lab in (("ae985", "on AE985 contigs"), ("other_plasmid", "on other plasmid contigs"),
                       ("chromosome", "on chromosome contigs"), ("absent", "region absent (<60%)")):
            ax.barh([0, 1], t[k], left=left, color=PLACE_COLOR[k], edgecolor="#4a4a4a", lw=0.4, label=lab)
            left += t[k].to_numpy()
        ax.set_yticks([0, 1], [f"{i} (n={int(n)})" for i, n in zip(t.index, t.n)])
        ax.invert_yaxis()
        ax.set_xlim(0, 100)
        ax.set_xlabel("% of genomes; present genomes split by where the covered CP042268 bases sit")
    panels.append(("C", "AE985 reference region (CP042268)", c))
    return panels


# --- C8 PlasmidFinder versus MOB-suite ---------------------------------------------------------
def _c8_panels(byc: pd.DataFrame, fate: pd.DataFrame, det: pd.DataFrame) -> list:
    byc = byc.reindex(ORDER)

    def a(fig, ax, p):                                   # O16, O17
        x = np.arange(len(ORDER))
        for off, col, key in ((-0.27, "pct_pf_template", "template"),
                              (0, "pct_pf_plasmidfinder_default", "plasmidfinder_default"),
                              (0.27, "pct_mob_typed", "mob")):
            ax.bar(x + off, byc[col], width=0.27, color=PF_COLOR[key],
                   label=PF_LABEL.get(key, "MOB-suite plasmid with a replicon type"))
        _ticks(ax, ORDER, byc.n)
        ax.set_ylim(0, 100)
        ax.set_ylabel("% of genomes")

    def b(fig, ax, p):
        cols = [("on_plasmid", "on a MOB-suite plasmid contig", "#2f5d9e"),
                ("incq2_on_chromosome", "IncQ2_1 on a chromosome contig", "#e69f00"),
                ("other_on_chromosome", "other replicon on a chromosome contig", "#8a8a86")]
        bottom = np.zeros(len(fate))
        for col, lab, color in cols:
            ax.bar(range(len(fate)), fate[col], bottom=bottom, color=color, label=lab, width=0.55)
            bottom += fate[col].to_numpy()
        ax.set_xticks(range(len(fate)), [f"{PF_LABEL[s]}\n({n} hits)" for s, n in zip(fate.setting, fate.n)])
        ax.set_ylabel("PlasmidFinder hits")

    def c(fig, ax, p):
        groups = list(dict.fromkeys(det.group))
        x = np.arange(len(groups))
        for off, s in ((-0.2, "template"), (0.2, "plasmidfinder_default")):
            v = det[det.setting == s].set_index("group").reindex(groups)
            bars = ax.bar(x + off, v.pct, width=0.4, color=PF_COLOR[s], label=PF_LABEL[s])
            ax.bar_label(bars, labels=[f"{d}" for d in v.detected], fontsize="x-small", padding=1)
        n = det[det.setting == "template"].set_index("group").n
        ax.set_xticks(x, [f"{g} (n={int(n[g])})" for g in groups], rotation=60, ha="right")
        for t in ax.get_xticklabels():
            if t.get_text().startswith(HIGHLIGHT):
                t.set_fontweight("bold"); t.set_color("#c0392b")
        ax.set_ylim(0, max(10.0, 1.25 * float(det.pct.max())))
        ax.set_ylabel("% of MOB-suite plasmids\nwith a PlasmidFinder hit\n(bar label: number detected)")

    return [("Genomes typed by each tool", a), ("Where PlasmidFinder hits sit", b),
            ("MOB-suite plasmids PlasmidFinder detects", c)]


def shown_families(fam: pd.DataFrame, k: int = SHOWN_FAMILIES) -> pd.DataFrame:
    """The k most frequent families (by hits), in the table's order (% on plasmid, descending)."""
    keep = set(fam.nlargest(k, "n", keep="first").family)
    return fam[fam.family.isin(keep)].reset_index(drop=True)


def _handles(kind: str) -> list | None:
    if kind == "raw_filt":
        return [Patch(color=RAW, label="MOB-suite (raw)"), Patch(color=FILT, label=G_LABEL)]
    if kind == "mobility":
        return [Patch(color=v, label=k) for k, v in MOB_COLOR.items()]
    if kind == "region":
        return [Patch(facecolor=PLACE_COLOR[k], edgecolor="#4a4a4a", label=l) for k, l in
                (("ae985", "on AE985 contigs"), ("other_plasmid", "on other plasmid contigs"),
                 ("chromosome", "on chromosome contigs"), ("absent", "region absent (<60%)"))]
    if kind == "pf3":
        return [Patch(color=PF_COLOR["template"], label=PF_LABEL["template"]),
                Patch(color=PF_COLOR["plasmidfinder_default"], label=PF_LABEL["plasmidfinder_default"]),
                Patch(color=PF_COLOR["mob"], label="MOB-suite plasmid\nwith a replicon type")]
    if kind == "pf2":
        return [Patch(color=PF_COLOR[k], label=PF_LABEL[k]) for k in PF_LABEL]
    if kind == "fate":
        return [Patch(color="#2f5d9e", label="on a MOB-suite\nplasmid contig"),
                Patch(color="#e69f00", label="IncQ2_1 on a\nchromosome contig"),
                Patch(color="#8a8a86", label="other replicon on a\nchromosome contig")]
    if kind == "depth":
        return [Patch(color="#e0e0e0", label="chromosome contigs,\nmedian 5–95% range")]
    return None


def build() -> list[Path]:
    car = _read("mob_carriage_by_clone.csv").rename(columns={"Unnamed: 0": "clone"}).set_index("clone")
    jobs = []
    c5 = _c5_panels(car, _read("mob_genome.csv"), _read("mob_cluster_by_clone.csv"))
    for L, (t, d), h in zip("ABCD", c5, ("raw_filt", None, "mobility", None)):
        jobs.append(("C5_plasmids", L, t, d, _handles(h)))
    fam = shown_families(_read("amr_location_by_family.csv"))
    c6 = _c6_panels(fam, _read("amr_location_by_clone_family.csv"), _read("pair_same_plasmid.csv"))
    for L, (t, d), h in zip("ABC", c6, ("raw_filt", None, None)):
        jobs.append(("C6_amr_location", L, t, d, _handles(h)))
    truth = _read("mob_gtest_truth.csv")
    for L, t, d in _c7_panels(_read("mob_depth.csv"), _read("mob_region.csv"), truth):
        jobs.append(("C7_mob_check", L, t, d, _handles({"B": "depth", "C": "region"}.get(L, "raw_filt"))))
    byc = _read("pf_by_clone.csv").rename(columns={"Unnamed: 0": "clone"}).set_index("clone")
    c8 = _c8_panels(byc, _read("pf_fate.csv"), _read("pf_detection.csv"))
    for L, (t, d), h in zip("ABC", c8, ("pf3", "fate", "pf2")):
        jobs.append(("C8_plasmidfinder", L, t, d, _handles(h)))
    figs, outs = [], []
    for job in jobs:
        f, out = _slide(*job)
        figs.append(f); outs.append(out)
    LAST_FIG["plasmid"] = figs
    return outs


if __name__ == "__main__":
    for o in build():
        print(o)
