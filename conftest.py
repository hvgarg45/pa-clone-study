"""Skip the tests that need the input data tree when it is not present.

The analysis reads genome assemblies and screening outputs of about 250 GB, which are
not distributed with this repository. The modules listed below validate a completed
analysis run against those inputs; everything else is a unit test and runs anywhere.
"""
from pathlib import Path

import pytest

DATA_ROOT = Path("/home/mayan/bio_work/amr_project")
COHORT = Path(__file__).parent / "code" / "results" / "clones" / "cohort.csv"

NEEDS_DATA = {
    "test_cohort.py", "test_genes.py", "test_pangenome.py", "test_phenolink.py",
    "test_run_analysis.py", "test_run_screens.py", "test_make_supplementary.py",
    "test_diagrams.py", "test_docx_build.py", "test_poster.py", "test_references.py",
    "test_render.py", "test_tables.py", "test_text_claims.py", "test_values.py",
    "test_workbook.py",
}


def _have_data() -> bool:
    return DATA_ROOT.is_dir() and COHORT.is_file()


def pytest_ignore_collect(collection_path, config):
    """These modules read the data at import time, so they must not be collected."""
    return collection_path.name in NEEDS_DATA and not _have_data()
