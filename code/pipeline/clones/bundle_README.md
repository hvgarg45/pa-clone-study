# ST-clone comparative study of *Pseudomonas aeruginosa*: analysis bundle

**Bundle:** `@NAME@` · built @DATE@ from branch `@BRANCH@` at commit `@SHA@` · @N@ files

This bundle holds everything produced for the clone-comparative study of 12 high-risk sequence-type clones (7,620 genomes), after Costa et al. 2026 (*npj Antimicrob Resist* 4:14):

- every script;
- every result table and figure;
- the built report;
- the raw output of each tool, both the screens run locally and the jobs run on the IIIT-A computing cluster (iiita).

**Start with `01_report/built/clone_study_report.pdf`.** It describes the methods and every result, and each figure and table caption names the result file it comes from.

`MANIFEST.tsv` lists every file with its section, size, SHA-256 and a one-line description. `SHA256SUMS` lets you check the bundle after transfer: from inside the bundle folder, run `sha256sum -c SHA256SUMS`.

## Layout

| folder | contents |
|---|---|
| `01_report/built/` | The report (`.docx`, `.pdf`, `.md`); the supplementary workbook (`clone_study_supplementary.xlsx`, every table at full length); diagrams D1–D3; the poster. |
| `01_report/source/` | Report source text, bibliography, and the build's rules. Every result number in the text is a `{{token}}` filled from `03_results_tables/`; the build fails on any hand-typed result. |
| `02_figures/` | Study figures. `paper/`: print versions (C1–C4, T2, T3, focal-clone T2/T3). `slide/`: one panel per file, including the plasmid figures C5–C8. |
| `03_results_tables/` | Every analysis table, written by one clean build. `RUN_MANIFEST_clones_analysis.json` records the commit that produced them, that the tree was clean (`git_dirty: false`), and the SHA-256 of every input. `regain*/` hold the ReGAIN Bayesian-network runs. |
| `04_scripts/analysis_pipeline/` | All analysis, figure and report code, with its tests (`test_*.py`). |
| `04_scripts/iiita_job_checkm_mobsuite/` | iiita job 1: the brief given to the cluster session (`PROMPT_iiita.md`, `CLAUDE_iiita.md`), the job scripts (CheckM on 313 genomes; MOB-suite on the cohort), their gates, and the imported return. |
| `04_scripts/iiita_job_mobsuite_g/` | iiita job 2: the cohort-wide MOB-suite `-g` run. It is **still running**. Contains the brief, the scripts, and the closed-chromosome manifest with sequence checksums. |
| `04_scripts/local_mobsuite_g_test/` | The local `-g` test: sample selection, filter-database build, the `-g` run, the post-hoc rule, and the comparison. |
| `04_scripts/local_plasmidfinder_thresholds/` | The PlasmidFinder 80/60 run and the 80/80 vs 90/60 comparison. |
| `05_iiita_outputs/` | iiita job 1's return, exactly as delivered. `iiita_return.tar.gz` (checksum in `iiita_return.sha256`) holds MOB-suite `mob_recon` output for all 7,620 genomes and the CheckM tables. `REPORT.md` is the cluster's gate report; every gate passed. |
| `06_raw_tool_outputs/` | Raw per-genome output of every local screen (listed below). |
| `07_inputs/` | The input tables: QC-passed ids, MLST v2, BV-BRC metadata, laboratory phenotype labels, and chromosomal-mechanism calls. |
| `08_documentation/` | Study design and its amendments, implementation plans, research notes (including the `-g` test's pre-declared decision rule and the plasmid evidence register), and the project's wiki pages for the study. |

### Raw tool outputs (`06_raw_tool_outputs/`)

| folder | tool | where it ran |
|---|---|---|
| `amrfinderplus_v2/` | AMRFinderPlus 4.2.7, organism *P. aeruginosa*; the genomes the earlier audited v2 run did not cover | local |
| `abricate_vfdb/`, `abricate_card/`, `abricate_plasmidfinder/` | ABRicate 1.2.0 with VFDB, CARD, PlasmidFinder (80% identity / 80% coverage, the template's setting) | local |
| `abricate_plasmidfinder_cov60/` | PlasmidFinder at 80/60; the 80/80 and 90/60 views are filtered from it | local |
| `integronfinder/` | IntegronFinder | local |
| `mobsuite_posthoc_filter/` | MOB-suite's `-g` masking rule applied after the run to the iiita output, through MOB-suite's own code. **Interim:** this is the report's filtered view until the cohort `-g` run returns, and it failed its pre-declared agreement test against `-g` (report section 09). | local |
| `ae985_region_blast/` | BLAST of CP042268, AE985's only reference, against every assembly | local |
| `mobsuite_g_test/` | The 220-genome `-g` test. `sample.tsv` lists the arms. `run_G/` holds per-genome MOB-suite reports with `-g`; `run_B/` is the baseline reproducibility check against iiita. Also the post-hoc table, the comparison (`compare_*`), and per-genome time and memory (`logs_G/*.time`). | local |

Tool versions and databases are in the report's tools table (methods) and in `05_iiita_outputs/VERSIONS.txt`.

## What is not included, and why

- **The genome assemblies.** They are public BV-BRC/NCBI assemblies, identified by the genome ids in `03_results_tables/cohort.csv`, and are inputs, not results.
- **9 GB of per-genome `-g` run logs.** They are verbose MOB-suite logs; the `.time` resource files are included.
- **The two databases the `-g` test used:**
  - the 6 GB BLAST database of 756 closed cohort chromosomes. It can be rebuilt with `04_scripts/local_mobsuite_g_test/build_filterdb.sh`; its chromosomes and their checksums are in `04_scripts/iiita_job_mobsuite_g/`.
  - the 3 GB MOB-suite 3.1.9 database. This is the database distributed with MOB-suite 3.1.9, and its checksums matched the iiita copy.
- **FASTA files that MOB-suite writes into the `-g` test folders.** They are copies of input sequence. iiita's own `mob_recon` FASTA output is kept, inside `iiita_return.tar.gz`.

## Status at the time of this bundle

- **Complete:**
  - all screens on the 7,620-genome cohort;
  - CheckM on the 313 genomes measured on iiita (313 of 313 pass);
  - MOB-suite on the cohort;
  - the analyses, figures and report.
- **Running:** the cohort-wide MOB-suite `-g` run on iiita (started 2026-10-29, about 10 days). When it returns, it replaces the post-hoc filter as the filtered plasmid view, and the bundle will be rebuilt.
- **Raw MOB-suite output is the primary plasmid result throughout.** Any chromosome filter is a sensitivity view, because the `-g` test showed the filter removing real plasmids (report section 09).

## Re-running

The scripts expect the project's data layout (`pipeline/clones/paths.py` sets every input path) and its conda environments (`base` for Python and tests; tool environments for the screens). The order is:

```bash
python3 -m pipeline.clones.run_screens --tool <amrfinder|vfdb|card|plasmidfinder|integronfinder>   # screens (resumable)
python3 -m pipeline.clones.run_analysis       # all tables -> results/clones/, with RUN_MANIFEST
python3 -m pipeline.clones.figures            # all study figures
python3 -m pipeline.clones.report.build       # report, workbook, diagrams
python3 -m pytest pipeline/clones -q          # 400 tests
python3 -m pipeline.clones.make_bundle        # this bundle
```
