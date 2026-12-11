# Lineage-corrected comparative genomics of *Pseudomonas aeruginosa*

*Clone-specific resistance and virulence strategies across 7,620 genomes*

Supplementary data and analysis code for a comparative genomic study of the major
global *P. aeruginosa* high-risk clones.

[![tests](https://github.com/hvgarg45/pa-clone-study/actions/workflows/tests.yml/badge.svg)](https://github.com/hvgarg45/pa-clone-study/actions/workflows/tests.yml)
[![License: MIT](https://img.shields.io/badge/code-MIT-blue.svg)](LICENSE)
[![Data: CC BY 4.0](https://img.shields.io/badge/data-CC%20BY%204.0-green.svg)](LICENSE-DATA)

> **Status: manuscript in preparation.** This repository is private pending submission.
> The paper link and Zenodo DOI will be added here on acceptance.

## The study

7,620 quality-controlled public genomes with a resolved MLST sequence type, spanning the
twelve sequence types that reach 100 genomes. The study compares acquired resistance
burden, virulence gene content and mobile-element context across clones; tests every pair
of common acquired resistance gene families both pooled and **within** sequence types, so
that shared ancestry cannot create an apparent gene association; and tests mechanism
carriage against laboratory susceptibility inside each clone.

![Study workflow](figures/Fig1_workflow.png)

*Figure 1. Study workflow. Every figure, with its caption, is in [`figures/`](figures/README.md).*

## Repository layout

```
data/        supplementary tables (see data/DATA_DICTIONARY.md)
code/        the analysis package and its test suite
docs/        ANALYSIS_MAP.md - which module produces which output and figure
figures/     the manuscript figures, with captions in figures/README.md
```

## Data

**`data/Supplementary_Data.xlsx`** is the supplementary workbook: 14 sheets, one per data
item, in the layout journals expect. **`data/Supplementary_Data_1_genomes.csv`** is the
same genome-level content as one flat table (7,620 x 279) for programmatic use, and the
`S1`–`S7` files hold the long-form equivalents.

| File | Rows | Contents |
|---|---|---|
| `Supplementary_Data.xlsx` | 14 sheets | Everything below, as a workbook |
| `Supplementary_Data_1_genomes.csv` | 7,620 | One row per genome: metadata, lineage, and wide `VF_` / `AMR_` / `AST_` blocks |
| `S1_genomes.csv` | 7,620 | Accession, BioSample, sequence type, clone, country, year, assembly quality |
| `S2_mlst_profiles.csv` | 7,620 | Seven-locus allelic profile |
| `S3_amr_gene_calls.csv` | 21,896 | Acquired resistance gene calls, one row per genome and gene |
| `S4_virulence_by_genome.csv` | 7,620 | Virulence counts by VFDB category; T3SS effector type |
| `S5_mobile_elements_by_genome.csv` | 7,620 | Integrons, replicon count, carbapenemase, burden |
| `S6_susceptibility.csv` | 5,994 | Laboratory susceptibility records for 1,333 genomes |
| `S7_analysis_results.xlsx` | 20 sheets | Aggregated analysis results |

Column definitions are in **[`data/DATA_DICTIONARY.md`](data/DATA_DICTIONARY.md)**.
SHA-256 checksums for every file are in `data/CHECKSUMS.sha256`.

Genome assemblies are public and were obtained from BV-BRC; `assembly_accession` and
`biosample` identify each record at NCBI. Acquired determinants only are reported —
intrinsic genes (PDC/AmpC alleles, the OXA-50 family, efflux structural genes) are
excluded. Susceptibility records are laboratory calls; computational predictions were not
used.

## Installation

```bash
git clone https://github.com/hvgarg45/pa-clone-study
cd pa-clone-study
conda env create -f environment.yml
conda activate pa-clone-study
```

For the analysis code alone, `pip install -r requirements.txt` is enough; the external
screening tools in `environment.yml` are needed only to regenerate screening outputs from
assemblies.

## Running the analysis

```bash
python -m pytest                                # 116 unit tests, 30 skipped
python -m pipeline.clones.run_analysis          # full analysis (needs the input data)
python -m pipeline.clones.make_supplementary    # rebuild data/
python -m pipeline.clones.make_workbook         # rebuild the workbook
```

**[`docs/ANALYSIS_MAP.md`](docs/ANALYSIS_MAP.md)** maps every module to the outputs and
figures it produces.

The full analysis reads genome assemblies and screening outputs of about 250 GB, which are
too large to distribute here; paths are declared in `code/pipeline/clones/paths.py`. The
tables in `data/` are the derived outputs of those steps, so the comparative analyses can
be reproduced from this repository alone.

On a clean clone `pytest` runs 116 unit tests and skips 30 figure-rendering tests. The
suites that validate a completed analysis run need the input tree and are skipped
automatically when it is absent (`conftest.py`).

## Tools and versions

| Layer | Tool | Version | Database and settings |
|---|---|---|---|
| Assembly QC | CheckM | 1.2.4 | completeness ≥ 95%, contamination ≤ 5% |
| Typing | mlst | 2.35.0 | PubMLST, 14 Sep 2026 |
| Resistance genes (primary) | AMRFinderPlus | 4.2.7 | database 2026-08-07.1; organism *P. aeruginosa* |
| Resistance genes (comparison) | ABRicate | 1.2.0 | CARD, 6,052 sequences, 2026-Mar-3; 80% identity, 80% coverage |
| Virulence genes | ABRicate | 1.2.0 | VFDB, 4,592 sequences, 2026-Mar-3 |
| Plasmid replicons | ABRicate | 1.2.0 | PlasmidFinder, 488 sequences, 2026-Mar-3 |
| Integrons | IntegronFinder | 2.0.5 | built-in models |
| Plasmid reconstruction | MOB-suite (`mob_recon`) | 3.1.9 | database distributed with 3.1.9 (23,240 reference plasmids) |
| Co-occurrence network | ReGAIN | 1.8.0 | mode `bnS`, 500 bootstraps, 100 resamples |

## Citation

See [`CITATION.cff`](CITATION.cff). Please also cite the tools above; ReGAIN is
Bring Horvath *et al.*, and the screening tools are cited in the manuscript Methods.

## Licence

Code: MIT ([`LICENSE`](LICENSE)). Data: CC BY 4.0 ([`LICENSE-DATA`](LICENSE-DATA)).
Genome assemblies and susceptibility records derive from public BV-BRC and NCBI records
and remain subject to their original terms.
