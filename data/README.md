# Clone-study supplementary data

Comparative genomic analysis of *Pseudomonas aeruginosa* high-risk clones.
Cohort: 7,620 QC-passed genomes with a resolved MLST v2 sequence type; 12
clones (sequence types with at least 100 genomes in the cohort).

| File | Rows | Contents |
|---|---|---|
| `S1_genomes.csv` | 7,620 | One row per genome: accession, BioSample, sequence type, clone, country, year, assembly quality |
| `S2_mlst_profiles.csv` | 7,620 | Seven-locus allelic profile and sequence type per genome |
| `S3_amr_gene_calls.csv` | 21,896 | Acquired resistance gene calls (AMRFinderPlus), one row per genome and gene |
| `S4_virulence_by_genome.csv` | 7,620 | Virulence gene counts by VFDB category, and T3SS effector type, per genome |
| `S5_mobile_elements_by_genome.csv` | 7,620 | Integron calls, replicon count, carbapenemase carriage and resistance burden per genome |
| `S6_susceptibility.csv` | 5,994 | Laboratory susceptibility records (S/R) for phenotyped cohort genomes |
| `Supplementary_Data_1_genomes.csv` | 7,620 | One row per genome: metadata, lineage, 222 resistance gene families, virulence counts, susceptibility |
| `S7_analysis_results.xlsx` | - | Aggregated analysis results (20 sheets) |

Genome assemblies are public and were obtained from BV-BRC; `assembly_accession` and
`biosample` identify each record at NCBI. `S3` lists acquired resistance genes only:
intrinsic determinants (PDC/AmpC alleles, OXA-50 family, efflux structural genes) are
excluded. `S6` holds laboratory susceptibility records only; computational predictions
were not used.

Tools and versions are listed in the manuscript Methods. Analysis code accompanies this
bundle. Checksums for every file are in `CHECKSUMS.sha256`.
