"""Bind every result to the code and inputs that produced it.

Eight defects in this pipeline shared one property: nothing failed loudly. A
weights directory built for one fold partition was silently consumed by a run
using another; a script that predated a feature block silently dropped it. Names
did not carry meaning, so nothing could check them.

A RUN_MANIFEST records what a result actually came from -- git SHA, dirty flag,
and a SHA-256 of every input -- so the next step can verify rather than assume.
"""
from __future__ import annotations
import datetime, hashlib, json, os, subprocess
from pathlib import Path

REPO_ROOT = Path(__file__).resolve().parents[2]


# Directories that hold RUN OUTPUTS rather than source. An untracked file appearing
# here is the pipeline doing its job, not uncommitted work.
_OUTPUT_DIRS = ("results/", "logs/")


def git_state(repo_root: Path = REPO_ROOT) -> tuple[str, bool]:
    """Return (short_sha, dirty).

    `dirty` must mean "the CODE differs from the committed state", not "a file
    appeared". The original version returned dirty whenever `git status --porcelain`
    produced any line at all, which had a self-defeating consequence: this function is
    called by write_run_manifest, which then WRITES a manifest into results/. An
    aborted run leaving its manifest untracked made the next run read dirty, and
    mark_verified then refused to certify a run whose code was fully committed. That
    is exactly what happened to step8_phase7_null.

    So: any modification to a TRACKED file is dirty wherever it lives, and untracked
    files are dirty only outside the output directories.
    """
    def _git(*args: str) -> str:
        return subprocess.run(["git", "-C", str(repo_root), *args],
                              capture_output=True, text=True, check=True).stdout.strip()
    try:
        sha = _git("rev-parse", "--short", "HEAD")
        dirty = False
        for line in _git("status", "--porcelain").splitlines():
            if not line.strip():
                continue
            status, path = line[:2], line[3:].strip().strip('"')
            if status == "??":
                if not path.startswith(_OUTPUT_DIRS):
                    dirty = True          # untracked work outside the output dirs
            else:
                dirty = True              # any tracked file modified, staged or not
        return sha, dirty
    except (subprocess.CalledProcessError, FileNotFoundError):
        return "unknown", True


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def hash_inputs(paths: dict[str, Path]) -> dict[str, str]:
    """Hash each declared input. A missing input is recorded, not silently skipped."""
    out: dict[str, str] = {}
    for label, p in paths.items():
        p = Path(p)
        out[label] = sha256_file(p) if p.is_file() else "MISSING"
    return out


def manifest_stem(step: str) -> str:
    """Scope a manifest name by CV scheme, so re-running a step under a different
    fold set cannot overwrite the original run's provenance.

    Steps 1-8 declared a FIXED `STEP` string, so running step6 on `stv2` silently
    overwrote the verified `st` manifest -- destroying the provenance record of the
    run whose numbers the thesis quotes. (Observed 2026-09-24; the file was recovered
    from git.) Steps 9 and 10 already embed the scheme in `STEP`, which is why they
    were unaffected.

    `st` keeps the bare name so every existing artefact stays exactly where it is, and
    a step that already carries the scheme is not suffixed twice.
    """
    scheme = os.environ.get("AMR_CV_SCHEME", "st")
    if scheme == "st" or step.endswith(f"_{scheme}"):
        return step
    return f"{step}_{scheme}"


def write_run_manifest(out_dir: Path, step: str, declared_variable: str,
                       inputs: dict[str, str], extra: dict | None = None) -> Path:
    out_dir = Path(out_dir)
    out_dir.mkdir(parents=True, exist_ok=True)
    sha, dirty = git_state()
    manifest = {
        "step": step,
        "declared_variable": declared_variable,
        "git_sha": sha,
        "git_dirty": dirty,
        "written": datetime.datetime.now().isoformat(timespec="seconds"),
        "inputs": inputs,
        "verified": False,
        **(extra or {}),
    }
    path = out_dir / f"RUN_MANIFEST_{manifest_stem(step)}.json"
    path.write_text(json.dumps(manifest, indent=2))
    return path


def read_run_manifest(path: Path) -> dict:
    return json.loads(Path(path).read_text())


def mark_verified(path: Path) -> None:
    """Postflight calls this. Refuses when the tree was dirty during the run."""
    m = read_run_manifest(path)
    if m.get("git_dirty"):
        raise RuntimeError(
            f"[provenance] refusing to mark {m['step']} verified: it ran from an "
            f"uncommitted tree (git_dirty=true). Commit the code and re-run.")
    m["verified"] = True
    Path(path).write_text(json.dumps(m, indent=2))
