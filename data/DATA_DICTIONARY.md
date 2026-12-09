# Data dictionary

Column definitions for the supplementary tables. `Supplementary_Data.xlsx` holds
the same content as 14 sheets; the CSVs are provided for programmatic use.

## Supplementary_Data_1_genomes.csv — one row per genome (7,620 x 279)

### Identity and provenance
| Column | Definition |
|---|---|
| `genome_id` | BV-BRC genome identifier. Primary key. Read as text: ids such as `287.1000` lose a digit if parsed as a number |
| `assembly_accession` | NCBI assembly accession (GCA_*). Empty for 1,363 genomes BV-BRC has no accession for |
| `biosample` | NCBI BioSample accession. Present for 7,582 genomes |
| `genome_name` | Strain name as recorded in BV-BRC |
| `isolation_source` | Source as recorded, verbatim and uncontrolled (sputum, blood, urine, ...) |
| `host` | Host species as recorded |

### Assembly quality
| Column | Definition |
|---|---|
| `n_contigs`, `total_length_bp`, `gc_percent`, `n50` | Assembly statistics |
| `checkm_completeness`, `checkm_contamination` | CheckM estimates (%) |
| `checkm_source` | `BV-BRC` (7,307) or `This study` (313, measured with CheckM 1.2.4 because BV-BRC has no CheckM result for them). BV-BRC's own completeness estimate for those 313 is not a CheckM value and is not used |
| `blast_16s_identity` | % identity of the 16S gene to the reference, species confirmation |

### Collection and lineage
| Column | Definition |
|---|---|
| `collection_year`, `country`, `continent` | Collection metadata; continent by UN M49 |
| `sequence_type` | MLST sequence type (mlst 2.35.0, PubMLST 14 Sep 2026) |
| `clone` | One of the 12 clones, or `other` |
| `mlst_acsA` … `mlst_trpE` | Allele number at each of the seven loci |

### Summary counts
| Column | Definition |
|---|---|
| `t3ss_effector` | `exoS`, `exoU`, `both` or `neither` |
| `n_acquired_amr_genes` | Acquired resistance gene families carried. Intrinsic genes excluded |
| `n_card_genes` | CARD genes detected by ABRicate at 80/80 |
| `carbapenemase` | Carries a carbapenemase gene |
| `integron_complete`, `integron_In0`, `integron_CALIN` | Integron element counts. Complete = integrase plus at least one *attC* site |
| `has_integron` | At least one complete integron |
| `n_replicons` | Plasmid replicons reconstructed by MOB-suite |

### Wide blocks
| Prefix | Definition |
|---|---|
| `VF_*` | Count of distinct VFDB genes in that functional category |
| `AMR_*` | 1 if the genome carries any gene of that acquired resistance family, else 0. 222 families |
| `AST_*` | Laboratory susceptibility: `R`, `S`, or empty where the drug was not tested. 12 drugs |

## Long-form files

| File | Key | Contents |
|---|---|---|
| `S1_genomes.csv` | `genome_id` | Identity, lineage and assembly quality |
| `S2_mlst_profiles.csv` | `genome_id` | Seven-locus profile and call status |
| `S3_amr_gene_calls.csv` | `genome_id`, `gene_symbol` | One row per gene call, with family, class, % identity and coverage, contig |
| `S4_virulence_by_genome.csv` | `genome_id` | VFDB counts by category |
| `S5_mobile_elements_by_genome.csv` | `genome_id` | Integrons, replicons, carbapenemase, burden |
| `S6_susceptibility.csv` | `genome_id`, `drug` | One row per laboratory record, with MIC where available |
| `S7_analysis_results.xlsx` | — | Aggregated analysis results, 20 sheets |

## Conventions

- **Acquired vs intrinsic.** Intrinsic determinants that every *P. aeruginosa* carries
  (PDC/AmpC alleles, the OXA-50 family, efflux structural genes) are excluded from all
  gene counts and from the `AMR_` block. They carry no information between genomes.
- **Gene families, not alleles.** `AMR_` columns are families (`blaVIM`), so a genome with
  *bla*VIM-2 and *bla*VIM-4 counts once. Allele detail is in `S3_amr_gene_calls.csv`.
- **Phenotypes are laboratory records only.** Computational predictions are excluded.
- **Blank means not measured**, never zero or susceptible.
