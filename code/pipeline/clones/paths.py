"""Fixed paths and pre-declared constants for the clone-comparative study.

Spec: docs/specs/2026-10-10-clone-comparative-design.md
"""
from __future__ import annotations

import os
from pathlib import Path

REPO = Path(__file__).resolve().parents[2]
BW = Path("/home/mayan/bio_work/amr_project")

MLST = BW / "results/mlst/mlst_v2_20260914.tsv"           # v2 only; never mlst_results/
QC_IDS = BW / "qc_results/FINAL_genome_ids.txt"
META = BW / "metadata_manifest.tsv"
# Main directory first: 9 ids exist in both as different assemblies, and the audited
# AMRFinder v2 run resolved them this way. genomes/chromosomes/ is deliberately absent --
# it strips plasmid contigs from 246 complete genomes.
ASSEMBLY_DIRS = (BW / "genomes/final_all_genomes_raw",
                 BW / "supplementary_susceptible/genomes")
PHENO = REPO / "results/phenotypes/phenotypes_training_long.csv"
MECH = BW / "amr_results/chromosomal_agg_v2/chromosomal_agg_matrix.tsv"
AMRF_AUDITED = BW / "amr_results/amrfinder_v2_2026-08-07"

SCREEN_DIR = {
    "amrfinder": BW / "amr_results/amrfinder_v2_cohort",
    "vfdb": BW / "abricate_results/vfdb_full",
    "plasmidfinder": BW / "abricate_results/plasmidfinder",
    "card": BW / "abricate_results/card_full",
    "mobsuite": BW / "plasmid_results/mobsuite",
    "integronfinder": BW / "integron_results",
}
AMRF_COHORT = SCREEN_DIR["amrfinder"]
# PlasmidFinder threshold sensitivity: one ABRicate run at minid 80 / mincov 60, from which the
# template's 80/80 and PlasmidFinder's own CLI defaults (identity 0.90, coverage 0.60) are both filtered
PF_THRESHOLD_DIR = BW / "pf_vs_mob/pf_cov60"
PF_THRESHOLDS = {"template": (80, 80), "plasmidfinder_default": (90, 60)}
MOB_FILTER_DIR = BW / "mobsuite_filter"                    # cohort-wide post-hoc -g rule (register O6/O7)
MOB_FILTER_DB = BW / "mobsuite_gtest/filterdb/chroms"     # 756 closed cohort chromosomes, truth arm held out
MOB_FILTER_MANIFEST = BW / "mobsuite_gtest/chroms_manifest.tsv"
MOB_GTEST_DIR = BW / "mobsuite_gtest"                      # 220-genome -g test (sample.tsv, run_G/, posthoc_contigs.tsv, compare_*)
MOB_G_DIR = BW / "iiita_transfer/iiita_return_g/mobsuite_g"     # cohort-wide true -g run (iiita job 2, returned 2026-11-16)
MOB_REGION_DIR = BW / "mobsuite_region"                    # AE985 same-region test (register O14)
MOB_DB = BW / "mobsuite_gtest/mobsuite_db"                # MOB-suite 3.1.9 database, local copy (mobsuite_gtest)

OUT = REPO / "results/clones"
FIG = REPO / "figures/clones"

CLONES = ["ST235", "ST244", "ST111", "ST274", "ST357", "ST233",
          "ST463", "ST146", "ST308", "ST253", "ST175", "ST395"]
SEED = 0


def screen_file(tool: str, gid: str, outdir: Path | None = None) -> Path:
    """Where one genome's output for one screen lives."""
    d = Path(outdir) if outdir is not None else SCREEN_DIR[tool]
    if tool == "integronfinder":
        return d / gid / f"Results_Integron_Finder_{gid}" / f"{gid}.summary"
    if tool == "mobsuite":
        return d / gid / "contig_report.txt"   # written for every genome, plasmids or not
    return d / f"{gid}_{tool}.tsv"


def partial() -> bool:
    """Development mode over incomplete screens. Never the mode for quoted numbers."""
    return os.environ.get("CLONES_PARTIAL") == "1"


def tables_dir() -> Path:
    return OUT / "partial" if partial() else OUT


def fig_dir() -> Path:
    return FIG / "partial" if partial() else FIG
