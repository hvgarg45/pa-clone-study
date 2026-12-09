"""Update bundle for the ST-clone study: only what is new or changed since a bundle already delivered.

    python3 -m pipeline.clones.make_bundle_update --since bundles/ST_clone_study_bundle_2026-11-02.zip [--out DIR] [--dry-run]

Takes the full bundle's file plan (make_bundle.plan) plus the cohort MOB-suite -g return, hashes every
file, and compares each bundle path's SHA-256 with the MANIFEST.tsv inside the earlier zip. It ships
files that are new or whose content changed; a file whose content is unchanged but whose path changed is
recorded as renamed and not shipped; paths that no longer exist are recorded as removed. The zip holds a
README, MANIFEST.tsv (with a status column), CHANGES.tsv (renamed and removed paths) and SHA256SUMS.
"""
from __future__ import annotations

import argparse
import datetime as dt
import hashlib
import zipfile
from pathlib import Path

from pipeline.clones import make_bundle as MB
from pipeline.clones import paths as P

R, DOCS = MB.R, MB.DOCS
G = P.MOB_G_DIR.parent                     # iiita job 2 return, as imported locally

# Labels that changed meaning since the full bundle (keyed by bundle destination prefix).
RELABEL = {
    "04_scripts/iiita_job_mobsuite_g": "iiita job 2: cohort-wide MOB-suite -g run (complete, returned "
                                       "2026-11-16; brief, job scripts, chromosome manifest + checksums)",
    "06_raw_tool_outputs/mobsuite_posthoc_filter": "post-hoc chromosome filter; RETIRED 2026-11-18, replaced "
                                                   "by the cohort -g run (kept for the record only)",
}


def extra() -> list[tuple]:
    """Sources the full bundle did not plan for: the -g return and the documents written for it."""
    j2 = "05_iiita_outputs/job2_mobsuite_g"
    return [
        ("05_iiita_outputs", G / "iiita_return_g.tar.gz", f"{j2}/iiita_return_g.tar.gz",
         "iiita job 2 return as delivered: MOB-suite 3.1.9 mob_recon -g output for all 7,620 genomes, "
         "with per-genome logs and time files", None),
        ("05_iiita_outputs", G / "iiita_return_g.sha256", f"{j2}/iiita_return_g.sha256",
         "checksum of the job 2 return archive", None),
        ("05_iiita_outputs", G / "REPORT_g.md", f"{j2}/REPORT_g.md", "iiita gate report for job 2", None),
        ("05_iiita_outputs", G / "VERSIONS_g.txt", f"{j2}/VERSIONS_g.txt",
         "tool versions, filter-database checksum and flags used for job 2", None),
        ("05_iiita_outputs", G / "filterdb", f"{j2}/filterdb_logs",
         "makeblastdb and mash logs from building the 756-chromosome filter database on iiita", None),
        ("05_iiita_outputs", G / "g_contigs.tsv", f"{j2}/g_contigs.tsv",
         "every contig of every genome with its -g label, parsed from the return by "
         "pipeline/clones/mob_g.py (input to the analysis; hashed in its RUN_MANIFEST)", None),
        ("08_documentation", DOCS / "specs/2026-11-16-clone-mobg-report-design.md", "08_documentation/specs/",
         "design: the cohort -g run replaces the post-hoc filtered view in the report", None),
        ("08_documentation", DOCS / "plans/2026-11-16-clone-mobg-report.md", "08_documentation/plans/",
         "implementation plan for the -g replacement", None),
        ("08_documentation", DOCS / "research/2026-11-16-mobsuite-g-cohort-return.md",
         "08_documentation/research_notes/", "-g return: verification and comparison with raw and post-hoc", None),
    ]


def plan() -> list[tuple]:
    rows = []
    for sec, base, dst, label, keep in MB.plan() + extra():
        label = next((v for k, v in RELABEL.items() if dst.startswith(k)), label)
        rows.append((sec, base, dst, label, keep))
    return rows


def old_manifest(zpath: Path) -> dict[str, str]:
    """Bundle path -> sha256 from the MANIFEST.tsv inside an earlier bundle zip."""
    with zipfile.ZipFile(zpath) as z:
        name = next(n for n in z.namelist() if n.endswith("/MANIFEST.tsv") and n.count("/") == 1)
        lines = z.read(name).decode().splitlines()[1:]
    return {f[1]: f[3] for f in (l.split("\t") for l in lines if l)}


def classify(old: dict[str, str], cur: list[tuple[str, str]]) -> dict:
    """Split current (path, sha) pairs against the old manifest."""
    curd = dict(cur)
    gone = {p: h for p, h in old.items() if p not in curd}
    by_sha = {}
    for p, h in gone.items():
        by_sha.setdefault(h, []).append(p)
    new, changed, renamed, unchanged = [], [], [], 0
    for p, h in cur:
        if p in old:
            if old[p] == h:
                unchanged += 1
            else:
                changed.append(p)
        elif by_sha.get(h):
            renamed.append((by_sha[h].pop(0), p))
        else:
            new.append(p)
    moved = {o for o, _ in renamed}
    return {"new": new, "changed": changed, "renamed": renamed,
            "removed": sorted(p for p in gone if p not in moved), "unchanged": unchanged}


def _sha(f: Path) -> str:
    h = hashlib.sha256()
    with open(f, "rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def build(since: Path, out_dir: Path, dry: bool = False) -> Path:
    today = dt.date.today().isoformat()
    name = f"ST_clone_study_update_{today}"
    rows, missing = [], []
    for sec, base, dst, label, keep in plan():
        if not base.exists():
            missing.append(str(base))
            continue
        for f in MB._files(base, keep or (lambda p: True)):
            rows.append((sec, f, MB._dest(f, base, dst), label, _sha(f)))
    if missing:
        raise SystemExit("missing sources:\n" + "\n".join(missing))
    c = classify(old_manifest(since), [(d, h) for _, _, d, _, h in rows])
    ship = {p: "new" for p in c["new"]} | {p: "changed" for p in c["changed"]}
    sel = [r for r in rows if r[2] in ship]
    print(f"new {len(c['new'])}, changed {len(c['changed'])}, renamed {len(c['renamed'])}, "
          f"removed {len(c['removed'])}, unchanged {c['unchanged']}; shipping {len(sel)} files, "
          f"{sum(r[1].stat().st_size for r in sel) / 1e6:.1f} MB")
    if dry:
        for sec, f, d, _, _ in sel:
            print(f"  {ship[d]:8s} {d}")
        for o, n in c["renamed"]:
            print(f"  renamed  {o} -> {n}")
        for p in c["removed"]:
            print(f"  removed  {p}")
        return out_dir
    out_dir.mkdir(parents=True, exist_ok=True)
    zpath = out_dir / f"{name}.zip"
    man, sums = ["section\tpath\tstatus\tbytes\tsha256\tdescription"], []
    with zipfile.ZipFile(zpath, "w", zipfile.ZIP_DEFLATED, compresslevel=6, allowZip64=True) as z:
        for sec, f, d, label, h0 in sel:
            h = hashlib.sha256()
            zi = zipfile.ZipInfo.from_file(f, f"{name}/{d}")
            zi.compress_type = zipfile.ZIP_STORED if f.suffix in MB.STORED else zipfile.ZIP_DEFLATED
            with open(f, "rb") as fh, z.open(zi, "w", force_zip64=True) as zo:
                for chunk in iter(lambda: fh.read(1 << 20), b""):
                    h.update(chunk); zo.write(chunk)
            if h.hexdigest() != h0:
                raise SystemExit(f"{f} changed during the build")
            man.append(f"{sec}\t{d}\t{ship[d]}\t{f.stat().st_size}\t{h0}\t{label}")
            sums.append(f"{h0}  {d}")
        chg = ["change\told_path\tnew_path"] + [f"renamed\t{o}\t{n}" for o, n in c["renamed"]] + \
              [f"removed\t{p}\t" for p in c["removed"]]
        z.writestr(f"{name}/MANIFEST.tsv", "\n".join(man) + "\n")
        z.writestr(f"{name}/CHANGES.tsv", "\n".join(chg) + "\n")
        z.writestr(f"{name}/SHA256SUMS", "\n".join(sums) + "\n")
        z.writestr(f"{name}/README.md", readme(name, since, c, sel, ship))
    print(zpath, f"{zpath.stat().st_size / 1e6:.1f} MB")
    return zpath


def readme(name: str, since: Path, c: dict, sel: list, ship: dict) -> str:
    counts: dict[str, list[int]] = {}
    for sec, _, d, _, _ in sel:
        counts.setdefault(sec, [0, 0])[0 if ship[d] == "new" else 1] += 1
    table = "\n".join(f"| `{s}/` | {n} | {m} |" for s, (n, m) in sorted(counts.items()))
    tpl = Path(__file__).with_name("bundle_update_README.md").read_text()
    for k, v in {"@NAME@": name, "@DATE@": dt.date.today().isoformat(), "@SINCE@": since.stem,
                 "@SHA@": MB._git("rev-parse", "--short", "HEAD"),
                 "@BRANCH@": MB._git("rev-parse", "--abbrev-ref", "HEAD"),
                 "@N@": f"{len(sel):,}", "@N_NEW@": f"{len(c['new']):,}", "@N_CHANGED@": f"{len(c['changed']):,}",
                 "@N_RENAMED@": f"{len(c['renamed']):,}", "@N_REMOVED@": f"{len(c['removed']):,}",
                 "@TABLE@": table}.items():
        tpl = tpl.replace(k, v)
    return tpl


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    default = R.parents[2] / "bundles" if ".claude" in R.parts else R / "bundles"
    ap.add_argument("--since", type=Path, required=True, help="the earlier bundle zip already delivered")
    ap.add_argument("--out", type=Path, default=default)
    ap.add_argument("--dry-run", action="store_true")
    a = ap.parse_args()
    build(a.since, a.out, a.dry_run)
