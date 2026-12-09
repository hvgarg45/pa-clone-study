"""Build the clone-study supplementary data bundle.

Curated, per-genome tables: accessions, sequence types and allelic profiles, acquired
resistance gene calls, virulence and mobile-element summaries, and susceptibility records,
plus the aggregated analysis workbook.

    conda activate base && python3 -m pipeline.clones.make_supplementary
"""
from __future__ import annotations

import hashlib
import shutil
from pathlib import Path

import pandas as pd

from pipeline.clones import cohort as K
from pipeline.clones import genes as G
from pipeline.clones import paths as P

LOCI = ["acsA", "aroE", "guaA", "mutL", "nuoD", "ppsA", "trpE"]
OUT = P.REPO / "reports/clone_study/out/supplementary"

META_COLS = ["assembly_accession", "biosample", "genome_name", "contigs", "size_bp", "n50",
             "checkm_completeness", "checkm_contamination", "blast_16s_identity"]


def genomes_table(cohort: pd.DataFrame, meta: pd.DataFrame) -> pd.DataFrame:
    """One row per cohort genome: accession, lineage and assembly quality."""
    keep = [c for c in META_COLS if c in meta.columns]
    out = cohort.merge(meta[["genome_id", *keep]], on="genome_id", how="left")
    out = out.rename(columns={"st": "sequence_type", "year": "collection_year",
                              "country": "isolation_country"})
    cols = ["genome_id", *keep[:3], "sequence_type", "clone", "isolation_country",
            "continent", "collection_year", *keep[3:], "has_phenotype"]
    return out[[c for c in cols if c in out.columns]]


def mlst_table(mlst: pd.DataFrame, ids) -> pd.DataFrame:
    """Seven-locus allelic profile per genome, as called by mlst v2."""
    d = mlst[mlst.genome_id.isin(set(ids))].copy()
    d = d.rename(columns={"st": "sequence_type"})
    cols = ["genome_id", "sequence_type", "status", *LOCI,
            *[c for c in ("caller", "db_version") if c in d.columns]]
    return d[[c for c in cols if c in d.columns]].reset_index(drop=True)


def amr_calls_table(calls: pd.DataFrame, clone_of: dict) -> pd.DataFrame:
    """Every acquired (non-intrinsic) AMR gene call, one row per genome and gene."""
    acq = G.acquired(calls).copy()
    acq["clone"] = acq.genome_id.map(clone_of)
    acq = acq.rename(columns={"symbol": "gene_symbol", "name": "gene_name", "cls": "drug_class",
                              "subclass": "drug_subclass", "family": "gene_family"})
    cols = ["genome_id", "clone", "gene_symbol", "gene_name", "gene_family", "drug_class",
            "drug_subclass", "pct_identity", "pct_coverage", "method", "contig"]
    return acq[[c for c in cols if c in acq.columns]].reset_index(drop=True)


def susceptibility_table(pheno: pd.DataFrame, clone_of: dict) -> pd.DataFrame:
    """Laboratory susceptibility records for cohort genomes."""
    d = pheno[pheno.genome_id.isin(clone_of)].copy()
    d["clone"] = d.genome_id.map(clone_of)
    d = d.rename(columns={"ST": "sequence_type", "label": "phenotype",
                          "antibiotic_class": "drug_class"})
    cols = ["genome_id", "clone", "sequence_type", "drug", "antibiotic", "drug_class",
            "phenotype", "mic", "sign", "label_source"]
    return d[[c for c in cols if c in d.columns]].reset_index(drop=True)


def load_enriched_cohort() -> pd.DataFrame:
    """The cohort table the analysis itself wrote, with the screening columns attached.

    `cohort.load_cohort()` returns identity columns only; the per-genome screening results
    are added during the analysis run and persisted here.
    """
    f = P.OUT / "cohort.csv"
    if not f.is_file():
        raise FileNotFoundError(f"{f} missing - run pipeline.clones.run_analysis first")
    return pd.read_csv(f, dtype={"genome_id": str}, low_memory=False)


def _subset(cohort: pd.DataFrame, prefix: str, extra=()) -> pd.DataFrame:
    cols = [c for c in cohort.columns if c.startswith(prefix)]
    extra = [e for e in extra if e in cohort.columns]
    if not cols and not extra:
        raise ValueError(f"no columns matching {prefix!r} and none of the extras are present")
    return cohort[["genome_id", "clone", *cols, *extra]]


def checksum_lines(d: Path) -> list[str]:
    out = []
    for f in sorted(Path(d).rglob("*")):
        if f.is_file() and f.name != "CHECKSUMS.sha256":
            h = hashlib.sha256(f.read_bytes()).hexdigest()
            out.append(f"{h}  {f.relative_to(d)}")
    return out


README = """# Clone-study supplementary data

Comparative genomic analysis of *Pseudomonas aeruginosa* high-risk clones.
Cohort: {n_genomes} QC-passed genomes with a resolved MLST v2 sequence type; {n_clones}
clones (sequence types with at least 100 genomes in the cohort).

| File | Rows | Contents |
|---|---|---|
{table}

Genome assemblies are public and were obtained from BV-BRC; `assembly_accession` and
`biosample` identify each record at NCBI. `S3` lists acquired resistance genes only:
intrinsic determinants (PDC/AmpC alleles, OXA-50 family, efflux structural genes) are
excluded. `S6` holds laboratory susceptibility records only; computational predictions
were not used.

Tools and versions are listed in the manuscript Methods. Analysis code accompanies this
bundle. Checksums for every file are in `CHECKSUMS.sha256`.
"""


def main() -> None:
    OUT.mkdir(parents=True, exist_ok=True)
    co = load_enriched_cohort()
    ids = list(co.genome_id)
    clone_of = dict(zip(co.genome_id, co.clone))

    meta = pd.read_csv(P.META, sep="\t", dtype={"genome_id": str}, low_memory=False)
    mlst = pd.read_csv(P.MLST, sep="\t", dtype=str)
    pheno = pd.read_csv(P.PHENO, dtype={"genome_id": str})
    calls, _ = G.load_calls(ids, strict=False)

    written = {}
    def write(name, df, desc):
        f = OUT / name
        df.to_csv(f, index=False)
        written[name] = (len(df), desc)

    write("S1_genomes.csv", genomes_table(co, meta),
          "One row per genome: accession, BioSample, sequence type, clone, country, year, assembly quality")
    write("S2_mlst_profiles.csv", mlst_table(mlst, ids),
          "Seven-locus allelic profile and sequence type per genome")
    write("S3_amr_gene_calls.csv", amr_calls_table(calls, clone_of),
          "Acquired resistance gene calls (AMRFinderPlus), one row per genome and gene")
    write("S4_virulence_by_genome.csv", _subset(co, "vf_", extra=("exo_type",)),
          "Virulence gene counts by VFDB category, and T3SS effector type, per genome")
    write("S5_mobile_elements_by_genome.csv",
          _subset(co, "integron_", extra=("has_integron", "n_replicons", "carbapenemase",
                                          "burden", "burden_card")),
          "Integron calls, replicon count, carbapenemase carriage and resistance burden per genome")
    write("S6_susceptibility.csv", susceptibility_table(pheno, clone_of),
          "Laboratory susceptibility records (S/R) for phenotyped cohort genomes")

    results = P.REPO / "reports/clone_study/out/clone_study_supplementary.xlsx"
    if results.is_file():
        shutil.copy2(results, OUT / "S7_analysis_results.xlsx")
        written["S7_analysis_results.xlsx"] = ("-", "Aggregated analysis results (20 sheets)")

    rows = "\n".join(f"| `{k}` | {v[0]:,} | {v[1]} |" if isinstance(v[0], int)
                     else f"| `{k}` | {v[0]} | {v[1]} |" for k, v in written.items())
    (OUT / "README.md").write_text(README.format(
        n_genomes=f"{len(co):,}", n_clones=len(P.CLONES), table=rows))
    (OUT / "CHECKSUMS.sha256").write_text("\n".join(checksum_lines(OUT)) + "\n")

    for k, v in written.items():
        print(f"{k:34s} {v[0]}")
    print(f"\n-> {OUT}")


if __name__ == "__main__":
    main()
