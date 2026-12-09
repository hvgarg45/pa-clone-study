import pandas as pd
import pytest

from pipeline.clones import make_supplementary as S


def test_genomes_table_carries_accessions_and_st():
    cohort = pd.DataFrame({"genome_id": ["1.1", "2.2"], "st": ["235", "244"],
                           "clone": ["ST235", "ST244"], "country": ["India", ""],
                           "continent": ["Asia", ""], "year": [2015.0, None],
                           "has_phenotype": [True, False]})
    meta = pd.DataFrame({"genome_id": ["1.1", "2.2"],
                         "assembly_accession": ["GCA_1", "GCA_2"],
                         "biosample": ["SAMN1", "SAMN2"],
                         "genome_name": ["Pa 1", "Pa 2"], "contigs": [10, 20],
                         "size_bp": [6_500_000, 6_600_000], "n50": [100_000, 200_000],
                         "checkm_completeness": [99.0, 98.0],
                         "checkm_contamination": [0.1, 0.2],
                         "blast_16s_identity": [99.9, 99.8]})
    out = S.genomes_table(cohort, meta)
    assert list(out.genome_id) == ["1.1", "2.2"]
    assert list(out.assembly_accession) == ["GCA_1", "GCA_2"]
    assert list(out.sequence_type) == ["235", "244"]
    assert "checkm_completeness" in out.columns


def test_genomes_table_keeps_every_cohort_genome_even_without_metadata():
    cohort = pd.DataFrame({"genome_id": ["1.1", "9.9"], "st": ["235", "111"],
                           "clone": ["ST235", "ST111"], "country": ["", ""],
                           "continent": ["", ""], "year": [None, None],
                           "has_phenotype": [False, False]})
    meta = pd.DataFrame({"genome_id": ["1.1"], "assembly_accession": ["GCA_1"],
                         "biosample": ["SAMN1"], "genome_name": ["Pa 1"], "contigs": [10],
                         "size_bp": [1], "n50": [1], "checkm_completeness": [99.0],
                         "checkm_contamination": [0.1], "blast_16s_identity": [99.9]})
    out = S.genomes_table(cohort, meta)
    assert len(out) == 2


def test_mlst_table_has_the_seven_loci():
    mlst = pd.DataFrame({"genome_id": ["1.1"], "st": ["235"], "status": ["resolved"],
                         "acsA": ["38"], "aroE": ["11"], "guaA": ["3"], "mutL": ["13"],
                         "nuoD": ["1"], "ppsA": ["2"], "trpE": ["4"],
                         "db_version": ["x"], "caller": ["mlst 2.35.0"]})
    out = S.mlst_table(mlst, ids=["1.1"])
    assert list(out.columns[:3]) == ["genome_id", "sequence_type", "status"]
    for locus in S.LOCI:
        assert locus in out.columns


def test_susceptibility_table_is_restricted_to_the_cohort():
    pheno = pd.DataFrame({"genome_id": ["1.1", "3.3"], "ST": ["235", "9"],
                          "drug": ["AMK", "AMK"], "antibiotic": ["amikacin"] * 2,
                          "antibiotic_class": ["aminoglycoside"] * 2, "label": ["R", "S"],
                          "mic": ["", ""], "sign": ["", ""], "label_source": ["lab call"] * 2})
    clone_of = {"1.1": "ST235"}
    out = S.susceptibility_table(pheno, clone_of)
    assert list(out.genome_id) == ["1.1"]
    assert list(out.clone) == ["ST235"]


def test_amr_calls_table_drops_intrinsic_and_keeps_family():
    calls = pd.DataFrame({"genome_id": ["1.1", "1.1"], "symbol": ["blaVIM-2", "blaPDC-3"],
                          "name": ["VIM", "PDC"], "cls": ["BETA-LACTAM"] * 2,
                          "subclass": ["CARBAPENEM"] * 2, "subtype": ["AMR"] * 2,
                          "pct_identity": ["100", "99"], "pct_coverage": ["100", "100"],
                          "method": ["BLASTX"] * 2, "contig": ["c1", "c2"],
                          "intrinsic": [False, True], "family": ["blaVIM", "blaPDC"]})
    out = S.amr_calls_table(calls, clone_of={"1.1": "ST111"})
    assert list(out.gene_symbol) == ["blaVIM-2"]
    assert list(out.gene_family) == ["blaVIM"]
    assert list(out.clone) == ["ST111"]


def test_checksums_cover_every_written_file(tmp_path):
    (tmp_path / "a.csv").write_text("x\n")
    (tmp_path / "b.csv").write_text("y\n")
    lines = S.checksum_lines(tmp_path)
    assert len(lines) == 2
    assert all(len(l.split("  ")[0]) == 64 for l in lines)


def test_subset_refuses_to_write_a_table_with_no_payload_columns():
    co = pd.DataFrame({"genome_id": ["1.1"], "clone": ["ST235"]})
    with pytest.raises(ValueError, match="no columns"):
        S._subset(co, "vf_")


def test_subset_keeps_prefixed_and_extra_columns():
    co = pd.DataFrame({"genome_id": ["1.1"], "clone": ["ST235"], "vf_Adherence": [44],
                       "vf_total": [299], "exo_type": ["exoS"], "burden": [4]})
    out = S._subset(co, "vf_", extra=("exo_type",))
    assert list(out.columns) == ["genome_id", "clone", "vf_Adherence", "vf_total", "exo_type"]


def test_enriched_cohort_has_the_screening_columns():
    co = S.load_enriched_cohort()
    for c in ("vf_total", "exo_type", "has_integron", "n_replicons", "carbapenemase", "burden"):
        assert c in co.columns, c
    assert len(co) == 7620
