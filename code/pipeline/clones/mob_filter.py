"""Cohort-wide chromosome filter: mob_recon's -g rule applied post hoc (register O6, O7).

The sensitivity view of the plasmid section. Robertson et al. 2023 (Microb Genom,
doi:10.1099/mgen.0.001002) ran MOB-recon with a closed-chromosome masking database at Mash 0.02;
this applies the same rule to the existing iiita mob_recon output, through MOB-suite 3.1.9's own
code, as docs/research/mobsuite_gtest/posthoc.py did for the 220-genome test:
  1. mash dist of the upper-cased assembly against P.MOB_FILTER_DB; references < 0.02 are close;
  2. MOB-suite utils.blastn of the plasmid-called contigs against the close chromosomes; a hit is
     kept at alignment >= 1000, qlen <= 400000, qcovs >= 60 (3.1.9's --min_con_cov default),
     qcovhsp >= 1, pident >= 80;
  3. a plasmid-called contig with a kept hit is masked (counts as chromosome).
Only plasmid-called contigs can change label, so only they are written.

Run (mobsuite env, worktree root):
  PYTHONPATH=. ~/miniconda3/envs/mobsuite/bin/python3 -m pipeline.clones.mob_filter --workers 2 [--ids FILE]
Writes P.MOB_FILTER_DIR/parts/<gid>.tsv (atomic), skips genomes already done, logs DONE <n>.
"""
from __future__ import annotations

import argparse
import logging
import os
import sys
import tempfile
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import pandas as pd

from . import paths as P

MASH_THRESHOLD = 0.02
MIN_IDENT, MIN_COV, EVALUE, MIN_LENGTH = 80.0, 60.0, 0.00001, 1000
PART_COLS = ["genome_id", "contig", "masked", "best_qcovs", "n_close", "nearest_mash"]
log = logging.getLogger("mob_filter")


def mask_one(gid: str, assembly: Path) -> pd.DataFrame:
    from Bio import SeqIO                                  # mobsuite env only
    from mob_suite.utils import blastn, parseMash
    from mob_suite.wrappers import mash

    from .plasmids import read_contigs

    cr = read_contigs(P.SCREEN_DIR["mobsuite"] / gid, gid)
    tmp = P.MOB_FILTER_DIR / "tmp"
    tmp.mkdir(parents=True, exist_ok=True)
    with tempfile.TemporaryDirectory(dir=tmp) as td:
        td = Path(td)
        seqs = {r.id: str(r.seq).upper() for r in SeqIO.parse(str(assembly), "fasta")}
        if set(cr.contig) != set(seqs):
            raise ValueError(f"{gid}: contig_report and assembly contigs differ")
        fixed = td / "fixed.fasta"
        fixed.write_text("".join(f">{k}\n{v}\n" for k, v in seqs.items()))
        d = {ref: v for q in parseMash(mash().run_mash(str(P.MOB_FILTER_DB) + ".msh", str(fixed))).values()
             for ref, v in q.items()}
        close = [ref for ref, v in d.items() if v < MASH_THRESHOLD]
        pl = cr[cr.molecule_type == "plasmid"][["genome_id", "contig"]].copy()
        pl["masked"] = False
        pl["best_qcovs"] = float("nan")
        if close and len(pl):
            q = td / "pl.fasta"
            q.write_text("".join(f">{a}\n{seqs[a]}\n" for a in pl.contig))
            ids = td / "seqids.txt"
            ids.write_text("".join(f"{c}\n" for c in close))
            out = td / "hits.txt"
            ok = blastn(input_fasta=str(q), blastdb=str(P.MOB_FILTER_DB), min_ident=MIN_IDENT,
                        min_cov=MIN_COV, evalue=EVALUE, min_length=MIN_LENGTH, out_dir=str(td),
                        blast_results_file=str(out), logging=log, seq_filterfile=str(ids), num_threads=1)
            if ok:
                h = pd.read_csv(out, sep="\t", dtype={"qseqid": str, "sseqid": str})
                if len(h):
                    pl["masked"] = pl.contig.isin(set(h.qseqid))
                    pl["best_qcovs"] = pl.contig.map(h.groupby("qseqid").qcovs.max())
        pl["n_close"] = len(close)
        pl["nearest_mash"] = min(d.values()) if d else float("nan")
    return pl[PART_COLS]


def _run(job) -> str:
    gid, assembly = job
    parts = P.MOB_FILTER_DIR / "parts"
    df = mask_one(gid, Path(assembly))
    tmp = parts / f"{gid}.tsv.tmp"
    df.to_csv(tmp, sep="\t", index=False)
    tmp.rename(parts / f"{gid}.tsv")
    return gid


def combine(parts_dir: Path, ids) -> pd.DataFrame:
    ids = [str(i) for i in ids]
    missing = [g for g in ids if not (Path(parts_dir) / f"{g}.tsv").is_file()]
    if missing:
        raise RuntimeError(f"{len(missing)} genomes have no filter output, e.g. {missing[:3]}")
    frames = [pd.read_csv(Path(parts_dir) / f"{g}.tsv", sep="\t", dtype={"genome_id": str, "contig": str})
              for g in ids]
    frames = [f for f in frames if len(f)]
    return pd.concat(frames, ignore_index=True) if frames else pd.DataFrame(columns=PART_COLS)


def masked_set(df: pd.DataFrame) -> set[tuple[str, str]]:
    m = df.masked.astype(str).str.strip().str.lower() == "true"
    return set(zip(df.genome_id[m], df.contig[m]))


def main(argv=None) -> None:
    from . import cohort

    ap = argparse.ArgumentParser()
    ap.add_argument("--workers", type=int, default=2)
    ap.add_argument("--ids", type=Path)
    a = ap.parse_args(argv)
    logging.basicConfig(level=logging.WARNING)
    os.environ["PATH"] = str(Path(sys.executable).parent) + os.pathsep + os.environ["PATH"]   # mash, blastn
    if a.ids:
        ids = [l.split("\t")[0].strip() for l in a.ids.read_text().splitlines() if l.strip()]
        ids = [i for i in ids if i != "genome_id"]
    else:
        ids = pd.read_csv(P.OUT / "cohort.csv", dtype={"genome_id": str}).genome_id.tolist()
    idx = cohort.assembly_index()
    parts = P.MOB_FILTER_DIR / "parts"
    parts.mkdir(parents=True, exist_ok=True)
    todo = [(g, idx[g]) for g in ids if not (parts / f"{g}.tsv").is_file()]
    print(f"{len(ids)} genomes, {len(todo)} to do, {a.workers} workers", flush=True)
    with ProcessPoolExecutor(a.workers) as ex:
        for i, g in enumerate(ex.map(_run, todo), 1):
            if i % 50 == 0:
                print(f"{i}/{len(todo)} {g}", flush=True)
    done = sum((parts / f"{g}.tsv").is_file() for g in ids)
    print(f"DONE {done}", flush=True)


if __name__ == "__main__":
    main()
