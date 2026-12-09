# Lineage-corrected analysis of the *Pseudomonas aeruginosa* resistome

Supplementary data and analysis code for a comparative genomic study of the major
global *P. aeruginosa* high-risk clones.

**Status: manuscript in preparation. This repository is private pending submission.**

## Study

7,620 quality-controlled public genomes with a resolved MLST sequence type, spanning the
twelve sequence types that reach 100 genomes in the cohort. The study compares acquired
resistance burden, virulence gene content and mobile-element context across clones, and
tests every pair of common acquired resistance gene families both pooled and *within*
sequence types, so that shared ancestry cannot create an apparent gene association.
Mechanism carriage is then tested against laboratory susceptibility within clones.

## Data

**`data/Supplementary_Data_1_genomes.csv` is the single-table supplementary file**:
one row per genome, 7,620 x 278 — identity and provenance, assembly quality, lineage
with the seven MLST loci, summary counts, then wide blocks prefixed `VF_` (virulence
counts by VFDB category), `AMR_` (222 acquired resistance gene families, 0/1) and
`AST_` (laboratory susceptibility per drug, blank where untested). The files below
hold the same information in long form.

| File | Rows | Contents |
|---|---|---|
| `data/S1_genomes.csv` | 7,620 | Accession, BioSample, sequence type, clone, country, year, assembly quality |
| `data/S2_mlst_profiles.csv` | 7,620 | Seven-locus allelic profile and sequence type |
| `data/S3_amr_gene_calls.csv` | 21,896 | Acquired resistance gene calls (AMRFinderPlus), one row per genome and gene |
| `data/S4_virulence_by_genome.csv` | 7,620 | Virulence gene counts by VFDB category; T3SS effector type |
| `data/S5_mobile_elements_by_genome.csv` | 7,620 | Integron calls, replicon count, carbapenemase carriage, resistance burden |
| `data/S6_susceptibility.csv` | 5,994 | Laboratory susceptibility records for the 1,333 phenotyped genomes |
| `data/S7_analysis_results.xlsx` | 20 sheets | Aggregated analysis results |

Genome assemblies are public and were obtained from BV-BRC; `assembly_accession` and
`biosample` identify each record at NCBI. `S3` lists acquired determinants only —
intrinsic genes (PDC/AmpC alleles, the OXA-50 family, efflux structural genes) are
excluded. `S6` holds laboratory records only; computational predictions were not used.

SHA-256 checksums for every data file are in `data/CHECKSUMS.sha256`.

## Code

`code/pipeline/clones/` is the analysis package, with its test suite.

```
cohort.py       the 7,620-genome cohort and clone assignment
genes.py        AMRFinderPlus parsing; intrinsic/acquired split; gene families
card.py         CARD screening via ABRicate
virulence.py    VFDB categories
mobile.py       integrons; plasmids
plasmids.py  mob_*.py  plasmid_stats.py   MOB-suite runs and filters
cooccur.py      pooled and within-sequence-type gene-pair tests
stats.py        Kruskal-Wallis, Cliff's delta, Cochran-Mantel-Haenszel, BH correction
phenolink.py    mechanism carriage against laboratory susceptibility, within clones
regain_run.py   lineage-blind co-occurrence network comparison
figures.py  figures_plasmid.py   figures
report/         manuscript and report build
make_supplementary.py   builds the tables in data/
```

Run the tests with `python3 -m pytest code/pipeline/clones -q` from the repository root.
209 unit tests pass against the code alone. Tests that validate a completed analysis run
need the input data tree described below and will error without it.

The analysis reads genome assemblies and screening outputs that are too large to
distribute here (about 250 GB). Paths are declared in `code/pipeline/clones/paths.py`.
The tables in `data/` are the derived outputs those steps produce.

## Licence

Code: MIT (`LICENSE`). Data: CC BY 4.0 (`LICENSE-DATA`).

## Citation

See `CITATION.cff`. **Add co-authors and the ORCID before making this repository public.**
