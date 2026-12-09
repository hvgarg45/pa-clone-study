from pathlib import Path

from pipeline.clones import paths as P


def test_clone_set_is_the_prespecified_twelve():
    assert P.CLONES == ["ST235", "ST244", "ST111", "ST274", "ST357", "ST233",
                        "ST463", "ST146", "ST308", "ST253", "ST175", "ST395"]


def test_screen_file_layout(tmp_path):
    assert P.screen_file("vfdb", "287.1000", tmp_path) == tmp_path / "287.1000_vfdb.tsv"
    assert P.screen_file("amrfinder", "287.1000", tmp_path) == tmp_path / "287.1000_amrfinder.tsv"
    assert (P.screen_file("integronfinder", "287.1000", tmp_path)
            == tmp_path / "287.1000" / "Results_Integron_Finder_287.1000" / "287.1000.summary")


def test_audited_amrfinder_files_use_the_same_naming():
    assert P.screen_file("amrfinder", "1163395.3", P.AMRF_AUDITED).is_file()


def test_never_points_at_the_chromosome_only_directory():
    assert all("chromosomes" not in str(d) for d in P.ASSEMBLY_DIRS)


def test_partial_mode_redirects_outputs(monkeypatch):
    monkeypatch.delenv("CLONES_PARTIAL", raising=False)
    assert P.tables_dir() == P.OUT and P.fig_dir() == P.FIG
    monkeypatch.setenv("CLONES_PARTIAL", "1")
    assert P.tables_dir() == P.OUT / "partial" and P.fig_dir() == P.FIG / "partial"


def test_card_screen_paths():
    f = P.screen_file("card", "287.1000")
    assert f.name == "287.1000_card.tsv"
    assert f.parent == P.SCREEN_DIR["card"]


def test_mobsuite_paths():
    f = P.screen_file("mobsuite", "287.1000")
    assert f.parts[-2:] == ("287.1000", "contig_report.txt")
    assert f.parent.parent == P.SCREEN_DIR["mobsuite"]
