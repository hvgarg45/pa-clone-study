"""Resumable batch runner for the clone-study screens.

    conda activate base
    python3 -m pipeline.clones.run_screens --tool amrfinder --workers 3 --threads 3
    python3 -m pipeline.clones.run_screens --tool vfdb --workers 3 --threads 1
    python3 -m pipeline.clones.run_screens --tool plasmidfinder --workers 3 --threads 1
    python3 -m pipeline.clones.run_screens --tool integronfinder --workers 3 --threads 1
    ... --limit 2      # smoke test

AMRFinderPlus runs only on cohort genomes the audited v2 run did not cover, with the
identical binary, DB and flags, so the two directories form one single-DB screen.
Each output is written to a .partial name and renamed on success; a non-empty output
means done. Prints a final DONE line so waiters can key on log content.
"""
from __future__ import annotations

import argparse
import os
import shutil
import subprocess
import time
from concurrent.futures import ProcessPoolExecutor, as_completed
from pathlib import Path

from . import paths as P
from .cohort import load_cohort

AMRFINDER = P.BW / "phase3_ml/amrfinder_bin/amrfinder"
AMRF_DB = P.BW / "phase3_ml/amrfinder_db_v2/latest"
_ENVS = Path.home() / "miniconda3/envs"
TOOL_BIN = {"amrfinder": Path.home() / "miniconda3/bin",      # blast/hmmer the v2 run used
            "vfdb": _ENVS / "abricate/bin",
            "plasmidfinder": _ENVS / "abricate/bin",
            "card": _ENVS / "abricate/bin",
            "mobsuite": _ENVS / "mobsuite/bin",
            "integronfinder": _ENVS / "integron/bin"}
DIR_TOOLS = {"integronfinder", "mobsuite"}   # output is a directory, staged as .<gid>.partial/
ABRICATE_TOOLS = ("vfdb", "plasmidfinder", "card")   # write their table to stdout
ABRICATE_MIN = ("80", "80")       # ABRicate defaults (minid, mincov), as the template used


def _env(tool: str) -> dict:
    return {**os.environ, "PATH": f"{TOOL_BIN[tool]}:{os.environ.get('PATH', '')}"}


def _done(path: Path) -> bool:
    return path.is_file() and path.stat().st_size > 0


def command(tool: str, fasta: Path, tmp: Path, threads: int) -> list[str]:
    if tool == "amrfinder":
        return [str(AMRFINDER), "-n", str(fasta), "-d", str(AMRF_DB),
                "--organism", "Pseudomonas_aeruginosa", "--plus",
                "--blast_bin", str(TOOL_BIN["amrfinder"]),
                "--hmmer_bin", str(TOOL_BIN["amrfinder"]),
                "--threads", str(threads), "-o", str(tmp)]
    if tool in ABRICATE_TOOLS:
        return ["abricate", "--db", tool, "--minid", ABRICATE_MIN[0],
                "--mincov", ABRICATE_MIN[1], "--threads", str(threads), "--nopath", str(fasta)]
    if tool == "mobsuite":
        return ["mob_recon", "--infile", str(fasta), "--outdir", str(tmp), "-n", str(threads)]
    if tool == "integronfinder":
        return ["integron_finder", "--cpu", str(threads), "--outdir", str(tmp), str(fasta)]
    raise ValueError(f"unknown tool {tool!r}")


def pending(tool: str, ids: list[str], outdir: Path) -> list[str]:
    return [g for g in ids if not _done(P.screen_file(tool, g, outdir))]


def targets(tool: str) -> list[tuple[str, str]]:
    coh = load_cohort()
    pairs = list(zip(coh.genome_id, coh.assembly))
    if tool == "amrfinder":
        pairs = [(g, a) for g, a in pairs
                 if not _done(P.screen_file("amrfinder", g, P.AMRF_AUDITED))]
    return pairs


def _discard(p: Path) -> None:
    if p.is_dir():
        shutil.rmtree(p, ignore_errors=True)
    else:
        p.unlink(missing_ok=True)


def run_one(job: tuple[str, str, str, str, int, int]) -> tuple[str, str, float, str]:
    tool, gid, fasta, outdir, threads, timeout = job
    outdir = Path(outdir)
    out = P.screen_file(tool, gid, outdir)
    if _done(out):
        return gid, "skipped", 0.0, ""
    if tool in DIR_TOOLS:
        tmp, final = outdir / f".{gid}.partial", outdir / gid
    else:
        tmp, final = out.with_name(out.name + ".partial"), out
    _discard(tmp)
    cmd = command(tool, Path(fasta), tmp, threads)
    t0 = time.time()
    try:
        if tool in ABRICATE_TOOLS:
            with open(tmp, "w") as fh:
                p = subprocess.run(cmd, stdout=fh, stderr=subprocess.PIPE, text=True,
                                   env=_env(tool), timeout=timeout)
        else:
            p = subprocess.run(cmd, capture_output=True, text=True, env=_env(tool),
                               timeout=timeout)
    except subprocess.TimeoutExpired:
        _discard(tmp)
        return gid, "timeout", time.time() - t0, f">{timeout}s"
    if p.returncode != 0 or not tmp.exists():
        _discard(tmp)
        err = (p.stderr or "").strip().splitlines()
        return gid, "failed", time.time() - t0, err[-1] if err else "no output"
    _discard(final)
    tmp.rename(final)
    if not _done(out):
        return gid, "failed", time.time() - t0, f"no {out.name} after run"
    return gid, "ok", time.time() - t0, ""


def write_versions(tool: str, outdir: Path) -> None:
    outdir.mkdir(parents=True, exist_ok=True)
    if tool == "amrfinder":
        v = subprocess.run([str(AMRFINDER), "--version"], capture_output=True, text=True,
                           env=_env(tool)).stdout.strip()
        if v != "4.2.7":
            raise SystemExit(f"FATAL: amrfinder is {v!r}, the audited run used 4.2.7")
        db = (AMRF_DB / "version.txt").read_text().strip()
        # same format as amrfinder_v2_2026-08-07/DB_VERSION.txt, first line compared by genes.py
        (outdir / "DB_VERSION.txt").write_text(
            f"{db}\norganism=Pseudomonas_aeruginosa\namrfinder=4.2.7\n")
        return
    probes = {"vfdb": [["abricate", "--version"], ["abricate", "--list"]],
              "plasmidfinder": [["abricate", "--version"], ["abricate", "--list"]],
              "card": [["abricate", "--version"], ["abricate", "--list"]],
              "integronfinder": [["integron_finder", "--version"]],
              "mobsuite": [["mob_recon", "--version"]]}[tool]
    text = []
    for c in probes:
        r = subprocess.run(c, capture_output=True, text=True, env=_env(tool))
        text.append(f"$ {' '.join(c)}\n{(r.stdout or r.stderr).strip()}")
    (outdir / "VERSIONS.txt").write_text("\n\n".join(text) + "\n")


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--tool", required=True, choices=sorted(P.SCREEN_DIR))
    ap.add_argument("--workers", type=int, default=3)
    ap.add_argument("--threads", type=int, default=1)
    ap.add_argument("--timeout", type=int, default=1800, help="per-genome seconds")
    ap.add_argument("--limit", type=int, default=0, help="0 = all")
    a = ap.parse_args(argv)

    outdir = P.SCREEN_DIR[a.tool]
    write_versions(a.tool, outdir)
    todo = targets(a.tool)
    if a.limit:
        todo = todo[: a.limit]
    left = set(pending(a.tool, [g for g, _ in todo], outdir))
    jobs = [(a.tool, g, f, str(outdir), a.threads, a.timeout) for g, f in todo if g in left]
    print(f"{a.tool}: {len(todo)} targets, {len(todo) - len(jobs)} already done, "
          f"{len(jobs)} to run ({a.workers} workers x {a.threads} threads) -> {outdir}",
          flush=True)

    t0, done = time.time(), 0
    counts = {"ok": 0, "skipped": 0, "failed": 0, "timeout": 0}
    failures: list[tuple[str, str]] = []
    with ProcessPoolExecutor(max_workers=a.workers) as ex:
        futs = [ex.submit(run_one, j) for j in jobs]
        for fut in as_completed(futs):
            gid, status, _secs, msg = fut.result()
            counts[status] += 1
            done += 1
            if status in ("failed", "timeout"):
                failures.append((gid, msg))
            if done % 25 == 0 or done == len(jobs):
                el = time.time() - t0
                eta = (len(jobs) - done) / (done / el) if done and el else 0
                print(f"  {done}/{len(jobs)} {counts} {el / 60:.1f}m elapsed, "
                      f"ETA {eta / 60:.1f}m", flush=True)
    if failures:
        (outdir / f"FAILURES_{a.tool}.tsv").write_text(
            "".join(f"{g}\t{m}\n" for g, m in failures))
    print(f"DONE {a.tool} {counts}", flush=True)
    return 3 if failures else 0


if __name__ == "__main__":
    raise SystemExit(main())
