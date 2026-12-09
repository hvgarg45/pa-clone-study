from pathlib import Path

from pipeline.clones import paths as P
from pipeline.clones import run_screens as R


def test_amrfinder_command_is_the_audited_configuration():
    cmd = R.command("amrfinder", Path("/x/g.fna"), Path("/o/t.partial"), 3)
    assert cmd[cmd.index("--organism") + 1] == "Pseudomonas_aeruginosa"
    assert "--plus" in cmd and cmd[cmd.index("-d") + 1] == str(R.AMRF_DB)
    assert cmd[cmd.index("-o") + 1] == "/o/t.partial"


def test_amrfinder_db_is_the_audited_version():
    assert (R.AMRF_DB / "version.txt").read_text().strip() == "2026-08-07.1"


def test_abricate_commands_use_template_thresholds():
    for tool in ("vfdb", "plasmidfinder"):
        cmd = R.command(tool, Path("/x/g.fna"), Path("/o/t"), 1)
        assert cmd[:3] == ["abricate", "--db", tool]
        assert cmd[cmd.index("--minid") + 1] == "80" and cmd[cmd.index("--mincov") + 1] == "80"
        assert "--nopath" in cmd and cmd[-1] == "/x/g.fna"


def test_integronfinder_writes_into_the_temporary_dir():
    cmd = R.command("integronfinder", Path("/x/g.fna"), Path("/o/.g.partial"), 2)
    assert cmd[0] == "integron_finder" and cmd[cmd.index("--outdir") + 1] == "/o/.g.partial"


def test_pending_skips_only_nonempty_outputs(tmp_path):
    P.screen_file("vfdb", "a", tmp_path).write_text("")            # empty = crashed run
    P.screen_file("vfdb", "b", tmp_path).write_text("#FILE\n")
    assert R.pending("vfdb", ["a", "b", "c"], tmp_path) == ["a", "c"]


def test_amrfinder_targets_exclude_the_audited_run():
    t = R.targets("amrfinder")
    assert len(t) == 6287
    assert not any(P.screen_file("amrfinder", g, P.AMRF_AUDITED).exists() for g, _ in t)


def test_other_screens_target_the_whole_cohort_on_full_assemblies():
    t = R.targets("vfdb")
    assert len(t) == 7620 and all("chromosomes" not in a for _, a in t)


def test_card_command():
    assert R.command("card", Path("a.fna"), Path("t"), 1) == [
        "abricate", "--db", "card", "--minid", "80", "--mincov", "80",
        "--threads", "1", "--nopath", "a.fna"]


def test_every_abricate_tool_streams_stdout_to_its_file():
    # run_one writes stdout to the output file only for these; a missing one fails every genome
    assert {"vfdb", "plasmidfinder", "card"} <= set(R.ABRICATE_TOOLS)


def test_mobsuite_command():
    assert R.command("mobsuite", Path("a.fna"), Path("t"), 2) == [
        "mob_recon", "--infile", "a.fna", "--outdir", "t", "-n", "2"]


def test_directory_output_tools_include_mobsuite():
    # run_one writes these to .<gid>.partial/ and renames the directory on success
    assert R.DIR_TOOLS == {"integronfinder", "mobsuite"}
