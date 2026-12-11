# Analysis map

Which module produces which output, and where each appears in the manuscript.
Run order is the order of `run_analysis.py`; every step writes to `results/clones/`.

## Cohort and lineage

| Module | Writes | Appears as |
|---|---|---|
| `cohort.py` | `cohort.csv` | Table 1 (clones and geography); Supplementary Data 1 |
| `pangenome.py` | core/accessory summaries | Methods |

## Screening

| Module | Reads | Writes |
|---|---|---|
| `run_screens.py` | assemblies | per-genome tool outputs (AMRFinderPlus, ABRicate/CARD, VFDB, PlasmidFinder, IntegronFinder, MOB-suite) |
| `genes.py` | AMRFinderPlus | acquired/intrinsic split, gene families |
| `card.py` | ABRicate/CARD | `card_profiles.csv`, `card_gene_carriage.csv` (Figure 5) |
| `virulence.py` | ABRicate/VFDB | virulence counts by category |
| `mobile.py` | IntegronFinder, PlasmidFinder | integron and replicon calls |

## Comparisons between clones

| Module | Writes | Appears as |
|---|---|---|
| `stats.py` via `run_analysis.py` | `burden_kruskal.csv`, `burden_one_vs_rest.csv` | Figure 3b; Supplementary Data 6 |
| | `virulence_kruskal.csv`, `virulence_one_vs_rest.csv` | Figure 4; Supplementary Data 3 |
| | `carriage_by_clone.csv` | Supplementary Data 7 |
| | `family_prevalence_by_clone.csv` | Figure 3a |

## Gene-pair association — the central test

| Module | Writes | Appears as |
|---|---|---|
| `cooccur.py` | `cooccurrence.csv` | Figure 3c, 3d; Supplementary Data 8 |
| | `cooccurrence_card.csv`, `cooccurrence_derep.csv` | sensitivity analyses |
| `regain_run.py` | `regain_acquired/regain_edges.csv` | Supplementary Data 9 |
| | `regain_acquired/regain_vs_cmh.csv` | Figure 6b; Supplementary Data 10 |

`cooccur.run()` computes each pair twice: pooled across the cohort, and within
sequence type by Cochran-Mantel-Haenszel. A pair is **co-transfer** when the
within-ST estimate stays significant, **clonal** when only the pooled one is.

## Plasmids and mobile elements

| Module | Writes | Appears as |
|---|---|---|
| `plasmids.py`, `plasmid_stats.py` | `mob_genome.csv`, `mob_carriage_by_clone.csv`, `mob_cluster_by_clone.csv` | Figure 8; Supplementary Data 4 |
| `mob_filter.py`, `mob_g.py`, `mob_region.py` | `mob_gtest_summary.csv`, `pf_*.csv` | plasmid-calling sensitivity |
| `run_analysis.py` (cross) | `replicon_gene_mobsuite.csv` | Supplementary Data 11 |

## Genotype against phenotype

| Module | Writes | Appears as |
|---|---|---|
| `phenolink.py` | `phenolink_cmh.csv` | Figure 7b; Supplementary Data 12 |
| | `phenolink_by_stratum.csv` | Figure 7a; Supplementary Data 13 |

## Outputs for publication

| Module | Writes |
|---|---|
| `figures.py`, `figures_plasmid.py` | `figures/clones/paper/*.pdf` and `.png` (manuscript Figures 1-8) |
| `make_supplementary.py` | `data/S1`-`S7`, `Supplementary_Data_1_genomes.csv` |
| `make_workbook.py` | `data/Supplementary_Data.xlsx` (14 sheets) |
| `report/build.py` | the manuscript and report |

## Provenance

Every analysis run writes a `RUN_MANIFEST_*.json` recording the git commit and
SHA-256 hashes of its inputs (`pipeline/harness/provenance.py`). A run that
overwrote its own tracked outputs records `git_dirty: true`.
