"""Supervisor bundle for the ST-clone study: scripts, results, figures, report, iiita and local tool outputs.

    python3 -m pipeline.clones.make_bundle [--out DIR] [--dry-run]

Writes one zip (ZIP64, deflate; already-compressed archives stored) straight from the sources, with a
README, a labelled manifest (section, path, bytes, sha256, what it is) and a sha256 list inside.
Leaves out only bulk that is regenerable or an input: the genomes themselves (public assemblies,
listed by id), the 9 GB of -g run logs, the 6 GB closed-chromosome BLAST database and the 3 GB
MOB-suite database (their build scripts and checksums are included), and FASTA copies of input
sequence written by MOB-suite into the -g test folders.
"""
from __future__ import annotations

import argparse
import datetime as dt
import hashlib
import io
import subprocess
import zipfile
from pathlib import Path

from pipeline.clones import paths as P

R, BW = P.REPO, P.BW
DOCS = R / "docs"
STORED = {".gz", ".zip", ".png", ".xlsx", ".docx", ".pdf"}
SKIP_PARTS = {"__pycache__", ".pytest_cache"}
SKIP_SUFFIX = (":Zone.Identifier", ".pid", ".pyc")


def _git(*a: str) -> str:
    return subprocess.run(["git", *a], cwd=R, capture_output=True, text=True, check=True).stdout.strip()


def _files(src: Path, keep=lambda p: True):
    if src.is_file():
        yield src
        return
    for p in sorted(src.rglob("*")):
        if p.is_file() and not SKIP_PARTS & set(p.parts) and not p.name.endswith(SKIP_SUFFIX) and keep(p):
            yield p


def _gtest_keep(p: Path) -> bool:
    """-g test folder: per-genome MOB-suite reports and the test's own tables; no FASTA, no logs, no DBs."""
    rel = p.relative_to(P.MOB_GTEST_DIR)
    top = rel.parts[0]
    if top in ("filterdb", "mobsuite_db", "tmp"):
        return False
    if top == "logs_G":
        return p.suffix == ".time"                       # wall time / peak memory per genome
    if top in ("run_G", "run_B"):
        return p.suffix != ".fasta"
    return True


# (section, source, destination inside the bundle, label, keep-filter)
def plan() -> list[tuple]:
    S = P.SCREEN_DIR
    return [
        ("01_report", R / "reports/clone_study/out", "01_report/built",
         "the built report (docx, pdf, markdown), supplementary workbook, diagrams D1-D3 and poster", None),
        ("01_report", R / "reports/clone_study/text", "01_report/source/text",
         "report source text; every result number is a {{token}} resolved from 03_results_tables", None),
        ("01_report", R / "reports/clone_study/references.bib", "01_report/source/references.bib",
         "bibliography, each entry verified on PubMed or Crossref", None),
        ("01_report", R / "reports/clone_study/allowed_numbers.txt", "01_report/source/allowed_numbers.txt",
         "the only numbers the prose may state literally (method constants)", None),
        ("01_report", R / "reports/clone_study/values_manual.yaml", "01_report/source/values_manual.yaml",
         "the few report values that are not computed from tables, each with its source", None),
        ("01_report", R / "reports/clone_study/poster", "01_report/source/poster", "poster template", None),
        ("01_report", R / "reports/clone_study/README.md", "01_report/source/README.md", "how the report is built", None),
        ("02_figures", P.FIG, "02_figures",
         "study figures: paper/ (print) and slide/ (one panel per file)", None),
        ("03_results_tables", P.OUT, "03_results_tables",
         "every analysis table, from one clean build; RUN_MANIFEST_clones_analysis.json binds them to a "
         "commit and to SHA-256 hashes of their inputs", None),
        ("04_scripts", R / "pipeline/clones", "04_scripts/analysis_pipeline/pipeline/clones",
         "all analysis, figure and report code with its tests (test_*.py); entry points: run_screens.py, "
         "run_analysis.py, figures.py, report/build.py", None),
        ("04_scripts", R / "pipeline/harness", "04_scripts/analysis_pipeline/pipeline/harness",
         "provenance harness the build uses (RUN_MANIFEST, input hashing)", None),
        ("04_scripts", R / "pipeline/__init__.py", "04_scripts/analysis_pipeline/pipeline/__init__.py", "package marker", None),
        ("04_scripts", DOCS / "research/iiita_clone_qc_mobsuite", "04_scripts/iiita_job_checkm_mobsuite",
         "iiita job 1: CheckM on 313 genomes + MOB-suite on the cohort (brief, job scripts, gates, imported return)", None),
        ("04_scripts", DOCS / "research/iiita_mobsuite_g", "04_scripts/iiita_job_mobsuite_g",
         "iiita job 2: cohort-wide MOB-suite -g run (running; brief, job scripts, chromosome manifest + checksums)", None),
        ("04_scripts", DOCS / "research/mobsuite_gtest", "04_scripts/local_mobsuite_g_test",
         "local -g test: sample selection, filter database build, -g run, post-hoc rule, comparison", None),
        ("04_scripts", DOCS / "research/pf_vs_mob", "04_scripts/local_plasmidfinder_thresholds",
         "PlasmidFinder 80/60 run and the 80/80 vs 90/60 threshold comparison", None),
        ("05_iiita_outputs", BW / "iiita_transfer/iiita_return/iiita_return.tar.gz",
         "05_iiita_outputs/iiita_return.tar.gz",
         "iiita job 1 return as delivered: MOB-suite mob_recon output for all 7,620 genomes + CheckM-313", None),
        ("05_iiita_outputs", BW / "iiita_transfer/iiita_return/iiita_return.sha256",
         "05_iiita_outputs/iiita_return.sha256", "checksum of the return archive", None),
        ("05_iiita_outputs", BW / "iiita_transfer/iiita_return/REPORT.md", "05_iiita_outputs/REPORT.md",
         "iiita gate report (every gate PASS)", None),
        ("05_iiita_outputs", BW / "iiita_transfer/iiita_return/VERSIONS.txt", "05_iiita_outputs/VERSIONS.txt",
         "tool versions on iiita", None),
        ("05_iiita_outputs", BW / "iiita_transfer/iiita_return/stage1_checkm", "05_iiita_outputs/stage1_checkm",
         "CheckM tables for the 313 genomes", None),
        ("05_iiita_outputs", BW / "iiita_transfer/iiita_return/logs", "05_iiita_outputs/logs", "iiita run logs", None),
        ("06_raw_tool_outputs", S["amrfinder"], "06_raw_tool_outputs/amrfinderplus_v2",
         "AMRFinderPlus 4.2.7 (organism Pseudomonas_aeruginosa), one file per genome", None),
        ("06_raw_tool_outputs", S["vfdb"], "06_raw_tool_outputs/abricate_vfdb",
         "ABRicate + VFDB, one file per genome", None),
        ("06_raw_tool_outputs", S["card"], "06_raw_tool_outputs/abricate_card",
         "ABRicate + CARD (template resistance layer), one file per genome", None),
        ("06_raw_tool_outputs", S["plasmidfinder"], "06_raw_tool_outputs/abricate_plasmidfinder",
         "ABRicate + PlasmidFinder at 80/80 (template setting), one file per genome", None),
        ("06_raw_tool_outputs", P.PF_THRESHOLD_DIR, "06_raw_tool_outputs/abricate_plasmidfinder_cov60",
         "ABRicate + PlasmidFinder at 80/60, from which 80/80 and 90/60 are filtered", None),
        ("06_raw_tool_outputs", S["integronfinder"], "06_raw_tool_outputs/integronfinder",
         "IntegronFinder, one folder per genome", None),
        ("06_raw_tool_outputs", P.MOB_FILTER_DIR, "06_raw_tool_outputs/mobsuite_posthoc_filter",
         "post-hoc chromosome filter (MOB-suite's -g rule applied to the raw output); INTERIM stand-in "
         "for the cohort -g run", None),
        ("06_raw_tool_outputs", P.MOB_REGION_DIR, "06_raw_tool_outputs/ae985_region_blast",
         "BLAST of CP042268 (AE985's reference) against every assembly", None),
        ("06_raw_tool_outputs", P.MOB_GTEST_DIR, "06_raw_tool_outputs/mobsuite_g_test",
         "the 220-genome -g test: sample, per-genome MOB-suite reports with -g (run_G) and the baseline "
         "reproducibility check (run_B), post-hoc table, comparison, per-genome time/memory", _gtest_keep),
        ("07_inputs", P.QC_IDS, "07_inputs/qc_passed_genome_ids.txt", "genome ids passing assembly QC", None),
        ("07_inputs", P.MLST, "07_inputs/mlst_v2_20260914.tsv", "MLST v2 (mlst 2.35.0) for 8,862 genomes", None),
        ("07_inputs", P.META, "07_inputs/metadata_manifest.tsv", "BV-BRC metadata per genome", None),
        ("07_inputs", P.PHENO, "07_inputs/phenotypes_training_long.csv", "laboratory S/R labels (1,360 genomes)", None),
        ("07_inputs", P.MECH, "07_inputs/chromosomal_agg_matrix.tsv",
         "chromosomal mechanism calls used for the phenotype link", None),
        ("08_documentation", DOCS / "specs/2026-10-10-clone-comparative-design.md", "08_documentation/specs/",
         "study design (with amendments)", None),
        ("08_documentation", DOCS / "specs/2026-10-26-clone-study-report-design.md", "08_documentation/specs/",
         "report design", None),
        ("08_documentation", DOCS / "specs/2026-10-28-plasmid-section-design.md", "08_documentation/specs/",
         "plasmid section design and evidence register", None),
        *[("08_documentation", DOCS / f"plans/{n}", "08_documentation/plans/", "implementation plan", None)
          for n in ("2026-10-14-clone-comparative.md", "2026-10-22-clone-template-fidelity.md",
                    "2026-10-26-clone-study-report.md", "2026-10-28-plasmid-section.md")],
        *[("08_documentation", DOCS / f"research/{n}", "08_documentation/research_notes/", lab, None)
          for n, lab in (("2026-10-09-clone-comparative-feasibility.md", "feasibility probe"),
                         ("2026-10-22-clone-comparative-results.md", "results write-up (Q1-Q3)"),
                         ("2026-10-27-mobsuite-chromosome-filter-test.md", "-g test: design, decision rule, result"),
                         ("2026-10-28-plasmid-methods-evidence.md", "evidence register for plasmid operations"),
                         ("2026-10-28-plasmidfinder-thresholds.md", "PlasmidFinder threshold decision"),
                         ("2026-10-29-plasmid-project-split.md", "plasmid-tool research split"))],
        *[("08_documentation", R / f"wiki/{n}", "08_documentation/wiki/", "project wiki page", None)
          for n in ("pipeline-clone-comparative.md", "bench-clone-comparative.md",
                    "decision-clone-template-deviations.md", "decision-clone-plasmid-layer.md", "tool-mob-suite.md")],
    ]


def _dest(src: Path, base: Path, dst: str) -> str:
    if dst.endswith("/"):
        return dst + src.name
    return dst if base.is_file() else f"{dst}/{src.relative_to(base).as_posix()}"


def build(out_dir: Path, dry: bool = False) -> Path:
    today = dt.date.today().isoformat()
    name = f"ST_clone_study_bundle_{today}"
    rows, missing = [], []
    for sec, base, dst, label, keep in plan():
        if not base.exists():
            missing.append(str(base))
            continue
        for f in _files(base, keep or (lambda p: True)):
            rows.append((sec, f, _dest(f, base, dst), label))
    if missing:
        raise SystemExit("missing sources:\n" + "\n".join(missing))
    if dry:
        tot = sum(f.stat().st_size for _, f, _, _ in rows)
        print(f"{len(rows)} files, {tot / 1e9:.2f} GB uncompressed")
        return out_dir
    out_dir.mkdir(parents=True, exist_ok=True)
    zpath = out_dir / f"{name}.zip"
    man = ["section\tpath\tbytes\tsha256\tdescription"]
    sums = []
    with zipfile.ZipFile(zpath, "w", zipfile.ZIP_DEFLATED, compresslevel=6, allowZip64=True) as z:
        for sec, f, d, label in rows:
            h = hashlib.sha256()
            zi = zipfile.ZipInfo.from_file(f, f"{name}/{d}")
            zi.compress_type = zipfile.ZIP_STORED if f.suffix in STORED else zipfile.ZIP_DEFLATED
            with open(f, "rb") as fh, z.open(zi, "w", force_zip64=True) as zo:
                for chunk in iter(lambda: fh.read(1 << 20), b""):
                    h.update(chunk); zo.write(chunk)
            man.append(f"{sec}\t{d}\t{f.stat().st_size}\t{h.hexdigest()}\t{label}")
            sums.append(f"{h.hexdigest()}  {d}")
        z.writestr(f"{name}/MANIFEST.tsv", "\n".join(man) + "\n")
        z.writestr(f"{name}/SHA256SUMS", "\n".join(sums) + "\n")
        z.writestr(f"{name}/README.md", readme(name, len(rows)))
    print(zpath, f"{zpath.stat().st_size / 1e9:.2f} GB, {len(rows)} files")
    return zpath


def readme(name: str, n: int) -> str:
    sha = _git("rev-parse", "--short", "HEAD")
    branch = _git("rev-parse", "--abbrev-ref", "HEAD")
    tpl = (Path(__file__).with_name("bundle_README.md")).read_text()
    for k, v in {"@NAME@": name, "@N@": f"{n:,}", "@SHA@": sha, "@BRANCH@": branch,
                 "@DATE@": dt.date.today().isoformat()}.items():
        tpl = tpl.replace(k, v)
    return tpl


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--out", type=Path, default=R.parents[2] / "bundles" if ".claude" in R.parts else R / "bundles")
    ap.add_argument("--dry-run", action="store_true")
    a = ap.parse_args()
    build(a.out, a.dry_run)
