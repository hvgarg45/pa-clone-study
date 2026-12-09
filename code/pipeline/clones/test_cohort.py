import pandas as pd
import pytest

from pipeline.clones import cohort as K
from pipeline.clones import paths as P


@pytest.fixture(scope="module")
def coh():
    return K.load_cohort()


def test_cohort_size_and_uniqueness(coh):
    assert len(coh) == 7620 and coh.genome_id.is_unique


def test_clone_sizes_match_the_spec(coh):
    want = {"ST235": 633, "ST244": 328, "ST111": 322, "ST274": 317, "ST357": 198,
            "ST233": 167, "ST463": 165, "ST146": 147, "ST308": 143, "ST253": 141,
            "ST175": 126, "ST395": 124}
    assert coh[coh.clone != "other"].clone.value_counts().to_dict() == want
    assert (coh.clone == "other").sum() == 7620 - sum(want.values())


def test_ids_are_text_and_trailing_zeros_survive(coh):
    assert coh.genome_id.map(type).eq(str).all()
    assert coh.genome_id.str.contains(r"\.\d*0$").any()


def test_every_genome_has_an_assembly(coh):
    assert coh.assembly.notna().all()
    assert coh.assembly.str.contains("supplementary_susceptible").sum() == 357


def test_ids_in_both_dirs_use_the_main_assembly(coh):
    raw = {f.stem for f in P.ASSEMBLY_DIRS[0].glob("*.fna")}
    both = coh[coh.genome_id.isin(raw)]
    assert both.assembly.str.contains("final_all_genomes_raw").all()


def test_every_country_has_a_continent(coh):
    c = coh.dropna(subset=["country"])
    assert c.continent.notna().all(), sorted(set(c[c.continent.isna()].country))


def test_implausible_years_are_missing(coh):
    assert coh.year.dropna().min() >= 1950


def test_period_bins():
    assert K.period_of(1999) == "<2000" and K.period_of(2012) == "2010-14"
    assert K.period_of(2025) == "2020-25"
    assert pd.isna(K.period_of(1882)) and pd.isna(K.period_of(None))


def test_clone_of():
    assert K.clone_of("235") == "ST235" and K.clone_of("1285") == "other"


def test_phenotyped_genomes_with_resolved_st(coh):
    assert coh.has_phenotype.sum() == 1333
