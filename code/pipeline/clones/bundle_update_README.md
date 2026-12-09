# ST-clone comparative study: update bundle

**Bundle:** `@NAME@` · built @DATE@ from branch `@BRANCH@` at commit `@SHA@` · @N@ files

This bundle updates **`@SINCE@`**, which you already have. It holds only the files that are new, or whose content changed, since that bundle. Put each file at the same path inside the earlier bundle. Every file not listed here is unchanged.

| change | files |
|---|---|
| new | @N_NEW@ |
| changed (same path, new content) | @N_CHANGED@ |
| renamed, content unchanged (not shipped again) | @N_RENAMED@ |
| removed | @N_REMOVED@ |

- `MANIFEST.tsv` lists every shipped file with its section, status (`new` or `changed`), size, SHA-256 and a one-line description.
- `CHANGES.tsv` lists renamed and removed paths.
- `SHA256SUMS` checks the transfer: from inside this folder, run `sha256sum -c SHA256SUMS`.

## What changed: the cohort-wide MOB-suite `-g` run

The earlier bundle said the cohort-wide MOB-suite `-g` run was still running on iiita, and that the report's filtered plasmid view was an interim post-hoc rule. That run has now returned and been checked, and **it replaces the post-hoc rule everywhere in the report.** Raw MOB-suite output is still the primary plasmid result.

- **The run.** MOB-suite 3.1.9 `mob_recon -g` on all 7,620 genomes, against the 756 closed cohort chromosomes, with the 20 truth-arm genomes held out, at Mash distance 0.02. All 7,620 finished, 0 failed, and every gate in the cluster's report passed (`05_iiita_outputs/job2_mobsuite_g/REPORT_g.md`).
- **Results, raw → `-g`** (report section 09):
  - genomes with any plasmid: 64.2% → 11.5%;
  - acquired resistance-gene hits on plasmid contigs: 28.1% → 2.1%;
  - blaKPC hits on plasmid contigs: 227 → 66;
  - 7 contigs move from chromosome to plasmid.
- **The limitation is now stated in section 11.** `-g` labels as chromosome any contig that matches a closed chromosome within that Mash distance. A plasmid integrated into some reference genome's chromosome is therefore masked in every genome within that distance of it [Robertson et al. 2023].
- **The post-hoc filter is retired.** Its output stays in the earlier bundle (`06_raw_tool_outputs/mobsuite_posthoc_filter/`) for the record only; nothing in the report reads it now.

## Where the new and changed files are

| section | new | changed |
|---|---|---|
@TABLE@

- **`01_report/`**: the rebuilt report (`.docx`, `.md`), supplementary workbook and diagrams; source text for methods (04), plasmids (09) and limitations (11). **Start with `01_report/built/clone_study_report.docx`.** The PDF was not regenerated: the earlier bundle's `clone_study_report.pdf` is out of date, and its local copy is now named `clone_study_report_OLD_2026-11-01_not_updated.pdf`. Diagrams D1 and D2 were re-rendered but their content did not change.
- **`02_figures/slide/`**: C5A, C6A and C7A now show raw and `-g` as paired bars, dark and light, each with its own confidence interval; C5D's "masked %" column (the share of each cluster's calls the filter removes) now comes from the `-g` run.
- **`03_results_tables/`**: rebuilt plasmid tables (`mob_*`, `amr_location_by_family.csv`) and their `RUN_MANIFEST_clones_analysis.json` (clean tree, input hashes). `mob_g/` is new: the `-g` run summarised and compared with the raw output, with its own `RUN_MANIFEST`.
- **`04_scripts/analysis_pipeline/`**: `mob_g.py` (parses and checks the `-g` return), the plasmid-layer and figure code that now read it, the report's values and claims, their tests, and the builder of this bundle (`make_bundle_update.py`).
- **`05_iiita_outputs/job2_mobsuite_g/`**: the `-g` return exactly as delivered (`iiita_return_g.tar.gz`, checksum in `iiita_return_g.sha256`), the cluster's gate report, tool versions and flags, the filter-database build logs, and `g_contigs.tsv` (every contig's `-g` label, as the analysis reads it).
- **`08_documentation/`**: the design and plan for the replacement, the research note on the return, and the updated wiki pages.

## Not included

- **The 756-chromosome BLAST database.** Its build script, manifest and checksums are in the earlier bundle (`04_scripts/iiita_job_mobsuite_g/`), and its Mash sketch checksum is in `VERSIONS_g.txt`.
- **The unpacked `-g` output.** It is all inside `iiita_return_g.tar.gz`.

## Re-building this bundle

```bash
python3 -m pipeline.clones.make_bundle_update --since <earlier bundle zip>
```
