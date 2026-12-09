"""AE985 same-region test (register O14, figure C7-C).

AE985 is called in about half the cohort, and its only reference in the MOB-suite database is
CP042268 (167,069 bp, P. aeruginosa, non-mobilizable). Question: where does that sequence sit in
each assembly, on contigs MOB-suite calls AE985, on other plasmid contigs, or on chromosome
contigs? blastn of CP042268 against each assembly at >= 80% identity; the region is present when
>= 60% of the query is covered. Both thresholds are MOB-suite 3.1.9's contig-search defaults
(--min_con_ident 80, --min_con_cov 60), the pair Robertson et al. 2023 (doi:10.1099/mgen.0.001002)
used to filter prophage-matching plasmids. Covered bases are reported per contig label as
continuous shares; there is no majority rule.

Run (any env with blastn 2.15; worktree root):
  PYTHONPATH=. ~/miniconda3/envs/mobsuite/bin/python3 -m pipeline.clones.mob_region --workers N [--ids FILE]
Writes P.MOB_REGION_DIR/parts/<gid>.tsv (atomic; hits only), skips genomes already done, logs DONE <n>.
"""
from __future__ import annotations

import argparse
import os
import subprocess
import sys
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import pandas as pd

from . import paths as P

QUERY = "CP042268"
MIN_IDENT = 80.0
MIN_COV_FRAC = 0.6
HIT_COLS = ["genome_id", "contig", "qstart", "qend", "pident"]


def extract_query(db: Path, acc: str = QUERY, out: Path | None = None) -> Path:
    seq, keep = [], False
    with open(db) as fh:
        for line in fh:
            if line.startswith(">"):
                if keep:
                    break
                keep = line[1:].split()[0] == acc
            elif keep:
                seq.append(line.strip())
    if not seq:
        raise ValueError(f"{acc} not in {db}")
    out = Path(out)
    out.write_text(f">{acc}\n{''.join(seq)}\n")
    return out


def hits_one(gid: str, assembly: Path, query: Path) -> pd.DataFrame:
    r = subprocess.run(["blastn", "-query", str(query), "-subject", str(assembly),
                        "-perc_identity", str(MIN_IDENT), "-outfmt", "6 qseqid sseqid pident qstart qend"],
                       capture_output=True, text=True, check=True)
    rows = [l.split("\t") for l in r.stdout.splitlines() if l.strip()]
    h = pd.DataFrame([[gid, s, int(a), int(b), float(p)] for _, s, p, a, b in rows], columns=HIT_COLS)
    return h[h.pident >= MIN_IDENT].reset_index(drop=True)


def covered_bp(intervals) -> int:
    """Union length of 1-based inclusive intervals; overlapping HSPs are merged, never summed."""
    iv = sorted((min(a, b), max(a, b)) for a, b in intervals)
    total, cur = 0, None
    for a, b in iv:
        if cur is None or a > cur[1] + 1:
            if cur:
                total += cur[1] - cur[0] + 1
            cur = [a, b]
        else:
            cur[1] = max(cur[1], b)
    return total + (cur[1] - cur[0] + 1 if cur else 0)


def _label(mt: str, cl: str) -> str:
    return "chromosome" if mt == "chromosome" else "ae985" if cl == "AE985" else "other_plasmid"


def region_summary(hits: pd.DataFrame, contigs: pd.DataFrame, qlen: int) -> pd.DataFrame:
    """One row per genome in `contigs`. A genome with no hit has cov_frac 0 (absent), not missing.

    bp_on_<label> is the union of query bases covered by hits on contigs of that label. The labels
    can overlap on the query (a repeat hitting two contigs), so the shares are each label's union
    over the sum of the three unions."""
    lab = contigs[["genome_id", "contig", "molecule_type", "cluster_id"]]
    h = hits.merge(lab, on=["genome_id", "contig"], how="left")
    if h.molecule_type.isna().any():
        raise ValueError("region hit on a contig MOB-suite never saw")
    h["label"] = [_label(m, c) for m, c in zip(h.molecule_type, h.cluster_id)]
    called = set(contigs.loc[contigs.cluster_id == "AE985", "genome_id"])
    rows = []
    for g in contigs.genome_id.drop_duplicates():
        hg = h[h.genome_id == g]
        bp = {k: covered_bp(zip(hg.qstart[hg.label == k], hg.qend[hg.label == k]))
              for k in ("ae985", "chromosome", "other_plasmid")}
        tot = sum(bp.values())
        cov = covered_bp(zip(hg.qstart, hg.qend)) / qlen
        rows.append({"genome_id": g, "cov_frac": cov,
                     **{f"bp_on_{k}": v for k, v in bp.items()},
                     **{f"share_{k}": (v / tot if tot else 0.0) for k, v in bp.items()},
                     "called_ae985": g in called, "present": cov >= MIN_COV_FRAC})
    return pd.DataFrame(rows)


def _run(job) -> str:
    gid, assembly, query = job
    parts = P.MOB_REGION_DIR / "parts"
    tmp = parts / f"{gid}.tsv.tmp"
    hits_one(gid, Path(assembly), Path(query)).to_csv(tmp, sep="\t", index=False)
    tmp.rename(parts / f"{gid}.tsv")
    return gid


def combine(parts_dir: Path, ids) -> pd.DataFrame:
    ids = [str(i) for i in ids]
    missing = [g for g in ids if not (Path(parts_dir) / f"{g}.tsv").is_file()]
    if missing:
        raise RuntimeError(f"{len(missing)} genomes have no region output, e.g. {missing[:3]}")
    frames = [pd.read_csv(Path(parts_dir) / f"{g}.tsv", sep="\t", dtype={"genome_id": str, "contig": str})
              for g in ids]
    frames = [f for f in frames if len(f)]
    return pd.concat(frames, ignore_index=True) if frames else pd.DataFrame(columns=HIT_COLS)


def main(argv=None) -> None:
    from . import cohort

    ap = argparse.ArgumentParser()
    ap.add_argument("--workers", type=int, default=2)
    ap.add_argument("--ids", type=Path)
    a = ap.parse_args(argv)
    os.environ["PATH"] = str(Path(sys.executable).parent) + os.pathsep + os.environ["PATH"]
    if a.ids:
        ids = [l.split("\t")[0].strip() for l in a.ids.read_text().splitlines() if l.strip()]
        ids = [i for i in ids if i != "genome_id"]
    else:
        ids = pd.read_csv(P.OUT / "cohort.csv", dtype={"genome_id": str}).genome_id.tolist()
    parts = P.MOB_REGION_DIR / "parts"
    parts.mkdir(parents=True, exist_ok=True)
    query = P.MOB_REGION_DIR / f"{QUERY}.fasta"
    if not query.is_file():
        extract_query(P.MOB_DB / "ncbi_plasmid_full_seqs.fas", QUERY, query)
    idx = cohort.assembly_index()
    todo = [(g, idx[g], query) for g in ids if not (parts / f"{g}.tsv").is_file()]
    print(f"{len(ids)} genomes, {len(todo)} to do, {a.workers} workers", flush=True)
    with ProcessPoolExecutor(a.workers) as ex:
        for i, g in enumerate(ex.map(_run, todo), 1):
            if i % 100 == 0:
                print(f"{i}/{len(todo)} {g}", flush=True)
    print(f"DONE {sum((parts / f'{g}.tsv').is_file() for g in ids)}", flush=True)


if __name__ == "__main__":
    main()
