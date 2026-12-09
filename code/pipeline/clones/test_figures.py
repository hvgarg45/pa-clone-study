import numpy as np
import pytest

from pipeline.clones import paths as P

pytestmark = pytest.mark.skipif(not (P.tables_dir() / "cohort.csv").exists(),
                                reason="clone tables not built (set CLONES_PARTIAL=1 during dev)")


def test_shares_sum_to_100():
    from pipeline.clones import figures as F
    coh = F._read("cohort.csv")
    for by in ("continent", "period"):
        assert np.allclose(F.share(coh, by).sum(axis=1), 100)


def test_resistance_matrix_is_the_stratum_table():
    from pipeline.clones import figures as F
    m = F.resistance_matrix()
    t = F._read("phenolink_by_stratum.csv")
    for _, r in t[t.included].iterrows():
        assert m.loc[r.drug, r.stratum] == pytest.approx(r.pct_R)
    assert m.isna().sum().sum() == (~t.included).sum() + (m.size - len(t))


def test_all_figures_build_in_both_profiles():
    from pipeline.clones import figures as F
    outs = F.build_all()
    n_slides = 8 + 4 + len(F.c2_categories()) + 4 + 2 + 4            # T2, C1, C2, C3, C4, T3 slides
    n_focal = 5 * (2 + 3)                    # per focal clone: T2 paper+slide, T3 paper+2 slides
    n_plasmid = 4 + 3 + 3 + 3                # C5 A-D, C6 A-C, C7 A-C, C8 A-C (slides)
    assert len(outs) == 11 + n_slides + n_focal + n_plasmid         # T3 composite: paper only
    assert all(p.exists() and p.stat().st_size > 0 for p in outs)
    assert all(str(P.fig_dir()) in str(p) for p in outs)


def test_fig_t2_panels():
    from pipeline.clones import figures as F
    out = F.fig_t2("paper")
    assert out.exists() and out.stat().st_size > 0 and out.stem == "T2_virulence"
    fig = F.LAST_FIG["t2"]
    titles = [(a.get_title("left") or a.get_title()) for a in fig.axes if a.get_visible()]
    want = ["Total virulence genes", "Adherence", "Biofilm", "Immune modulation",
            "Exoenzyme", "Exotoxin", "Effector delivery system", "Motility"]
    assert len(titles) == 8
    for t, L, w in zip(titles, "ABCDEFGH", want):     # long names wrap; compare the words
        assert " ".join(t.split()).startswith(f"{L} {w}"), t


def test_fig_t2_slides_one_panel_per_slide():
    from pipeline.clones import figures as F
    outs = F.fig_t2_slides()
    assert len(outs) == 8 and all(p.exists() and p.stat().st_size > 0 for p in outs)
    assert all(p.parent.name == "slide" and p.stem.startswith("T2_virulence_") for p in outs)
    figs = F.LAST_FIG["t2_slides"]
    assert len(figs) == 8 and all(len([a for a in f.axes if a.get_visible()]) == 1 for f in figs)
    for f, (L, (_, name)) in zip(figs, zip("ABCDEFGH", F.T2_PANELS)):
        t = f.axes[0].get_title("left")
        assert " ".join(t.split()).startswith(f"{L} {name}"), t


def test_c_slides_one_panel_per_slide():
    from pipeline.clones import figures as F
    outs = F.c_slides()
    n_c2 = len(F.c2_categories())
    want = {"C1": 4, "C2": n_c2, "C3": 4, "C4": 2}
    got = {k: sum(p.stem.startswith(k + "_") for p in outs) for k in want}
    assert got == want, got
    assert all(p.parent.name == "slide" and p.exists() and p.stat().st_size > 0 for p in outs)
    for f in F.LAST_FIG["c_slides"]:                 # one data panel; a colorbar may ride along
        main = [a for a in f.axes if a.get_visible() and a.get_label() != "<colorbar>"]
        assert len(main) == 1 and main[0].get_title("left"), [a.get_title() for a in main]


def _t3_axes(fig):
    return {a.get_title("left")[:1]: a for a in fig.axes      # [:1] of "" is "" -- in any str
            if a.get_visible() and a.get_title("left")[:1] in list("ABCDEF")}


def test_fig_t3_panels():
    import pandas as pd
    from matplotlib.patches import FancyArrowPatch
    from pipeline.clones import figures as F
    path = F.fig_t3("paper")
    assert path.exists() and path.stat().st_size > 0
    ax = _t3_axes(F.LAST_FIG["t3"])
    assert sorted(ax) == list("ABCDEF")
    bars_x = {round(r.get_x() + r.get_width() / 2, 6) for r in ax["A"].patches}
    assert 0 < len(bars_x) <= 30                                   # top-30 profiles
    arcs = pd.read_csv(F.P.tables_dir() / "regain" / "regain_network_arcs.csv")
    drawn = [p for p in ax["F"].patches if isinstance(p, FancyArrowPatch)]
    assert len(drawn) == len(arcs)                                  # the averaged network, not 506 query rows


def test_fig_t3_greys_intrinsic_gene_labels():
    import pandas as pd
    from matplotlib.colors import to_hex
    from pipeline.clones import figures as F
    F.fig_t3("paper")
    ax = _t3_axes(F.LAST_FIG["t3"])
    car = pd.read_csv(F.P.tables_dir() / "card_gene_carriage.csv").set_index("gene")
    for lab in ax["E"].get_yticklabels():
        g = lab.get_text()
        want = F.INTRINSIC_GREY if car.loc[g, "intrinsic"] else "#1a1a1a"
        assert to_hex(lab.get_color()) == want, g


def test_fig_t3_slides():
    from pipeline.clones import figures as F
    outs = F.fig_t3_slides()
    assert len(outs) == 4 and all(p.parent.name == "slide" and p.exists() for p in outs)


def _overlaps(texts, renderer):
    boxes = [t.get_window_extent(renderer) for t in texts if t.get_text()]
    return [(a, b) for i, a in enumerate(boxes) for b in boxes[i + 1:] if a.overlaps(b)]


def test_fig_t3_acd_slide_labels_do_not_overlap():
    from pipeline.clones import figures as F
    F.fig_t3_slides()
    fig = F.LAST_FIG["t3_slides"][0]
    fig.canvas.draw()
    r = fig.canvas.get_renderer()
    ax = _t3_axes(fig)
    assert not _overlaps(ax["C"].get_yticklabels(), r)          # gene names
    assert not _overlaps(ax["A"].texts, r)                       # genomes per profile


def test_fig_t3_acd_slide_legend_names_only_its_panels():
    from pipeline.clones import figures as F
    F.fig_t3_slides()
    fig = F.LAST_FIG["t3_slides"][0]
    titles = [a.get_legend().get_title().get_text() for a in fig.axes if a.get_legend()]
    assert titles == ["gene class (D)"], titles      # the slide has no panel F



def test_fig_t3_e_slide_title_clears_the_colour_bar():
    """The panel E title once ran past the heatmap and sat on the colour bar's "1.0"."""
    from pipeline.clones import figures as F
    F.fig_t3_slides()
    fig = F.LAST_FIG["t3_slides"][2]
    fig.canvas.draw()
    r = fig.canvas.get_renderer()
    heat, *others = fig.axes
    title = heat._left_title.get_window_extent(r)          # set_title(loc="left")
    assert title.x1 <= heat.get_window_extent(r).x1 and title.y1 <= fig.bbox.y1
    for cb in others:
        assert not title.overlaps(cb.get_tightbbox(r)), cb


# ---- Task 11: focal clone vs the rest (the template's design), five largest clones ---------
def test_focal_clones_are_the_five_largest():
    from pipeline.clones import figures as F
    assert F.focal_clones(F._read("cohort.csv")) == ["ST235", "ST244", "ST111", "ST274", "ST357"]


@pytest.mark.parametrize("profile", ["paper", "slide"])
def test_fig_t2_focal_two_groups_per_panel(profile):
    from pipeline.clones import figures as F
    out = F.fig_t2_focal("ST111", profile)
    assert out.exists() and out.stat().st_size > 0 and "ST111" in out.stem
    panels = [a for a in F.LAST_FIG["t2_focal"].axes if a.get_visible() and a.get_title("left")]
    assert len(panels) == 8
    for a in panels:
        labs = [t.get_text() for t in a.get_xticklabels()]
        assert len(labs) == 2 and labs[0].startswith("ST111") and labs[1].startswith("rest"), labs


@pytest.mark.parametrize("profile", ["paper", "slide"])
def test_fig_t3_focal_bars_split_clone_and_rest(profile):
    from matplotlib.colors import to_hex
    from pipeline.clones import figures as F
    outs = F.fig_t3_focal("ST235", profile)
    assert len(outs) == (1 if profile == "paper" else 2)
    assert all(p.exists() and "ST235" in p.stem for p in outs)
    ax = _t3_axes(F.LAST_FIG["t3_focal"][0])
    assert {"A", "B"} <= set(ax) or {"A", "C", "D"} <= set(ax)
    colours = {to_hex(r.get_facecolor()) for r in ax["A"].patches}
    assert colours == {to_hex(F.CLONE_COLOR["ST235"]), F.REST_GREY}, colours


def test_fig_t3_focal_shows_the_clones_own_commonest_profiles():
    from matplotlib.colors import to_hex
    from pipeline.clones import figures as F
    F.fig_t3_focal("ST235", "paper")
    ax = _t3_axes(F.LAST_FIG["t3_focal"][0])["A"]
    mine = sum(r.get_height() for r in ax.patches
               if to_hex(r.get_facecolor()) == to_hex(F.CLONE_COLOR["ST235"]))
    prof = F._read("card_profiles.csv")
    want = prof.ST235.sort_values(ascending=False).head(F.T3_TOP).sum()
    assert mine == want                  # the cohort-wide top 30 hold only 3.5% of ST235


def test_fig_t3_focal_rows_are_genes_in_two_or_more_shown_profiles():
    from pipeline.clones import figures as F
    d = F._t3_data(focal="ST244")
    for g in d["rows"]:
        assert sum(g in s for s in d["sets"]) >= 2, g
    assert d["n_single"] > 0                       # stated on the axis, not silently dropped


def test_every_card_class_has_its_own_colour():
    from pipeline.clones import figures as F
    classes = set(F._read("card_gene_carriage.csv").gene_class) - {"unknown"}
    assert classes <= set(F.CARD_CLASS_COLOR), classes - set(F.CARD_CLASS_COLOR)
    assert len(set(F.CARD_CLASS_COLOR.values())) == len(F.CARD_CLASS_COLOR)


# A Windows-side process (scanner/thumbnailer) can briefly hold a PNG the suite just wrote
# on /mnt/d, so a rewrite fails with EINVAL (seen 2026-10-25 under full-suite load only).
class _Flaky:
    def __init__(self, fails: int, errno_: int = 22):
        self.fails, self.errno_, self.calls = fails, errno_, 0

    def savefig(self, path, **kw):
        self.calls += 1
        if self.calls <= self.fails:
            raise OSError(self.errno_, "Invalid argument")


def test_savefig_retries_a_transient_einval():
    from pipeline.clones import figures as F
    f = _Flaky(fails=2)
    F._savefig(f, "x.png", pause=0)
    assert f.calls == 3


def test_savefig_gives_up_and_raises_other_errors():
    from pipeline.clones import figures as F
    with pytest.raises(OSError):
        F._savefig(_Flaky(fails=99), "x.png", pause=0)          # bounded
    f = _Flaky(fails=1, errno_=28)                               # ENOSPC is not retried
    with pytest.raises(OSError):
        F._savefig(f, "x.png", pause=0)
    assert f.calls == 1


def test_c4_forest_drops_unexposed_rows_and_marks_single_stratum():
    from pipeline.clones import figures as F
    cmh = F._read("phenolink_cmh.csv")
    chrom = F.forest_points(cmh, "chromosomal")
    assert "CZA" not in set(chrom.drug) and "C_T" not in set(chrom.drug)   # 0 exposed by design
    anyx = F.forest_points(cmh, "any").set_index("drug")
    assert bool(anyx.at["MEM", "lineage_corrected"]) is True               # 6 strata
    assert bool(anyx.at["LVX", "lineage_corrected"]) is False              # pooled "other" only
