"""Supplementary workbook for the clone-study report: one sheet per result table, read
from its CSV, with a README sheet naming each sheet's source and contents."""
from __future__ import annotations

from pathlib import Path

import pandas as pd
from openpyxl import Workbook
from openpyxl.styles import Alignment, Font, PatternFill
from openpyxl.utils import get_column_letter

from pipeline.clones import paths as P

HEADER_FILL = PatternFill("solid", fgColor="D9E2EC")

SHEETS: list[tuple[str, str, str]] = [
    ("carriage_by_clone", "carriage_by_clone.csv", "Per clone: genomes, exoS/exoU type, complete integrons, any PlasmidFinder replicon, carbapenemase carriage (%), median acquired families."),
    ("burden_one_vs_rest", "burden_one_vs_rest.csv", "Acquired-family burden, each clone against all other genomes: medians, median difference with bootstrap 95% CI, Cliff's delta, Mann-Whitney U, p, BH q. Three definitions (metric)."),
    ("burden_card_one_vs_rest", "burden_card_one_vs_rest.csv", "Template burden (all CARD genes per genome), each clone against the rest."),
    ("derep_burden", "derep_burden_one_vs_rest.csv", "As burden_one_vs_rest, after dereplication to one genome per ST x country x year."),
    ("virulence_one_vs_rest", "virulence_one_vs_rest.csv", "VFDB genes per genome by class (metric), each clone against the rest."),
    ("virulence_kruskal", "virulence_kruskal.csv", "Kruskal-Wallis across the 12 clones per VFDB class, with epsilon squared."),
    ("cooccurrence_acquired", "cooccurrence.csv", "All pairs of the in-band acquired families: 2x2 counts (n11 both, n10 A only, n01 B only, n00 neither), crude OR, template CP/RR/BDPS/fold change, CMH OR stratified by ST with CI, Breslow-Day p, BH q, class."),
    ("cooccurrence_card", "cooccurrence_card.csv", "As cooccurrence_acquired, for the CARD genes in the 5-95% band."),
    ("cooccurrence_derep", "cooccurrence_derep.csv", "As cooccurrence_acquired, after dereplication."),
    ("phenolink_cmh", "phenolink_cmh.csv", "Per drug and exposure (any / acquired / chromosomal mechanism): OR for laboratory resistance, crude and CMH within clone strata."),
    ("phenolink_by_stratum", "phenolink_by_stratum.csv", "Per drug and stratum: genomes, resistant, sensitivity and specificity of the exposure, whether the stratum entered the CMH test."),
    ("regain_edges_card", "regain/regain_edges.csv", "ReGAIN on the CARD band: per directed pair, network-inferred P(gene_a | gene_b), RR, BDPS, fold change (documented and ReGAIN's halved value), bootstrap SD and CI."),
    ("regain_arcs_card", "regain/regain_network_arcs.csv", "Arcs of the averaged CARD network (bootstrap strength >= 0.5)."),
    ("regain_edges_acquired", "regain_acquired/regain_edges.csv", "As regain_edges_card, for the acquired families."),
    ("regain_arcs_acquired", "regain_acquired/regain_network_arcs.csv", "Arcs of the averaged acquired-family network."),
    ("regain_vs_cmh", "regain_acquired/regain_vs_cmh.csv", "Each acquired pair: CMH class, crude and within-ST OR, and whether ReGAIN draws an arc."),
    ("replicon_card", "replicon_gene_plasmidfinder.csv", "CARD gene x PlasmidFinder replicon pairs: Fisher (template rule, p < 0.005) and CMH by ST."),
    ("replicon_acquired", "replicon_gene_plasmidfinder_acquired.csv", "As replicon_card, for acquired families."),
    ("card_gene_carriage", "card_gene_carriage.csv", "Every CARD gene: drug class, genomes carrying it, %, intrinsic flag and the rule that set it."),
    ("card_profiles", "card_profiles.csv", "Distinct CARD gene profiles: genes, genomes, and genomes per clone."),
    ("mob_carriage", "mob_carriage_by_clone.csv", "MOB-suite per clone (and 'all'): genomes, % with >=1 reconstructed plasmid raw and with the chromosome filter, cohort MOB-suite -g run (Wilson 95% CI), mean and median plasmids per genome, plasmids, % conjugative / mobilizable / non-mobilizable."),
    ("mob_clusters", "mob_cluster_by_clone_all.csv", "Every MOB-suite primary cluster: most common replicon, relaxase and mobility, genomes, % of each clone's genomes, % of its plasmids with a PlasmidFinder 80/80 hit, share of its contigs the -g run labels chromosome."),
    ("amr_location", "amr_location_by_family.csv", "Acquired families with >= 10 hits: hits, % on contigs MOB-suite assigns to a plasmid (Wilson 95% CI), same with the -g run (Wilson 95% CI), and hit counts on plasmid contigs for both."),
    ("amr_location_by_clone", "amr_location_by_clone_family.csv", "As amr_location, per clone and family."),
    ("replicon_mobsuite_card", "replicon_gene_mobsuite.csv", "CARD gene x MOB-suite replicon pairs: Fisher (template rule, p < 0.005) and CMH by ST."),
    ("replicon_mobsuite_acquired", "replicon_gene_mobsuite_acquired.csv", "As replicon_mobsuite_card, for acquired families."),
    ("plasmidfinder_vs_mobsuite", "pf_detection.csv", "MOB-suite plasmids with a PlasmidFinder hit on one of their contigs, at 80/80 and 90/60: all, AMR-carrying, blaKPC-carrying and the 15 commonest clusters."),
]


def _is_id(col: str) -> bool:
    return col == "genome_id" or col.endswith("_id")


def write_frames(frames: dict[str, pd.DataFrame], out: Path, readme: list[tuple[str, str, str]]) -> Path:
    wb = Workbook()
    ws = wb.active
    ws.title = "README"
    ws.append(["Clone-comparative study of P. aeruginosa: supplementary tables"])
    ws["A1"].font = Font(bold=True, size=12)
    ws.append(["Each sheet is the named result file, unchanged. Genome ids are text. Source paths are relative to results/clones/."])
    ws.append([])
    ws.append(["sheet", "source file", "contents"])
    for c in ws[4]:
        c.font, c.fill = Font(bold=True), HEADER_FILL
    for row in readme:
        ws.append(list(row))
    for col, w in zip("ABC", (26, 44, 120)):
        ws.column_dimensions[col].width = w
    for row in ws.iter_rows(min_row=5):
        row[2].alignment = Alignment(wrap_text=True, vertical="top")

    for name, df in frames.items():
        sh = wb.create_sheet(name[:31])
        sh.append(list(df.columns))
        ids = [i for i, c in enumerate(df.columns) if _is_id(str(c))]
        for row in df.itertuples(index=False):
            vals = []
            for i, v in enumerate(row):
                if pd.isna(v):
                    v = None
                elif i in ids:
                    v = str(v)
                elif hasattr(v, "item"):
                    v = v.item()
                vals.append(v)
            sh.append(vals)
        for i in ids:
            for (c,) in sh.iter_rows(min_row=2, min_col=i + 1, max_col=i + 1):
                c.number_format = "@"
        for c in sh[1]:
            c.font, c.fill = Font(bold=True), HEADER_FILL
        sh.freeze_panes = "A2"
        sh.auto_filter.ref = sh.dimensions
        for i, col in enumerate(df.columns, start=1):
            width = max([len(str(col))] + [len(str(x)) for x in df.iloc[:200, i - 1]]) + 2
            sh.column_dimensions[get_column_letter(i)].width = min(width, 40)
    out = Path(out)
    out.parent.mkdir(parents=True, exist_ok=True)
    wb.save(out)
    return out


def build(results: Path = P.OUT, out: Path = P.REPO / "reports/clone_study/out/clone_study_supplementary.xlsx") -> Path:
    frames = {s: pd.read_csv(Path(results) / csv, dtype={"genome_id": str}) for s, csv, _ in SHEETS}
    return write_frames(frames, out, SHEETS)
