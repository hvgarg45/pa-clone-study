"""MOB-suite plasmid layer (spec amendment 15): mob_recon output per genome.

PlasmidFinder's database is built for Enterobacteriaceae and Gram-positives, so for
*P. aeruginosa* MOB-suite is the plasmid layer; PlasmidFinder (mobile.replicons) stays as
the template's method for comparison. The full screen runs on iiita
(docs/research/iiita_clone_qc_mobsuite/); its return lands in P.SCREEN_DIR["mobsuite"].

  <gid>/contig_report.txt     written for every genome; the done-marker
  <gid>/mobtyper_results.txt  one row per reconstructed plasmid; ABSENT when none was found,
                              which means zero plasmids, not a failure
A '-' in a type column means no call, not a type named '-'.
"""
from __future__ import annotations

import re
import subprocess
from pathlib import Path

import pandas as pd

from . import paths as P

COLS = ["genome_id", "plasmid_id", "rep_types", "relaxase_types", "mobility", "cluster_id"]


def _types(value) -> list[str]:
    s = str(value).strip()
    return [] if s in ("", "-", "nan") else [t.strip() for t in s.split(",") if t.strip()]


def read_mob(gdir: Path, gid: str) -> pd.DataFrame:
    f = Path(gdir) / "mobtyper_results.txt"
    if not f.is_file():
        return pd.DataFrame(columns=COLS)
    d = pd.read_csv(f, sep="\t", dtype=str, keep_default_na=False)
    return pd.DataFrame({
        "genome_id": gid,
        "plasmid_id": d["sample_id"].str.rsplit(":", n=1).str[-1],
        "rep_types": d["rep_type(s)"].map(_types),
        "relaxase_types": d["relaxase_type(s)"].map(_types),
        "mobility": d["predicted_mobility"],
        "cluster_id": d["primary_cluster_id"],
    }, columns=COLS)


def load_mob(ids, strict: bool = True, gdir: Path | None = None):
    """MOB-typer rows per genome. With `gdir` (the cohort -g run, one <gid>/ folder per genome) a
    missing mobtyper_results.txt means zero -g plasmids. Every genome must still have a -g contig_report
    (written for every genome); one without it was never run with -g, and that raises."""
    if gdir is not None:
        absent = [str(g) for g in ids if not (Path(gdir) / str(g) / "contig_report.txt").is_file()]
        if absent:
            raise RuntimeError(f"{len(absent)} genomes have no -g contig_report in {gdir}, e.g. {absent[:3]}")
        frames = [read_mob(Path(gdir) / str(g), str(g)) for g in ids]
        frames = [f for f in frames if len(f)]
        return (pd.concat(frames, ignore_index=True) if frames else pd.DataFrame(columns=COLS)), []
    frames, missing = [], []
    for g in ids:
        g = str(g)
        done = P.screen_file("mobsuite", g, P.SCREEN_DIR["mobsuite"])
        if done.is_file() and done.stat().st_size > 0:
            frames.append(read_mob(done.parent, g))
        else:
            missing.append(g)
    if missing and strict:
        raise RuntimeError(f"{len(missing)} genomes have no mobsuite output, e.g. {missing[:3]}")
    frames = [f for f in frames if len(f)]
    df = pd.concat(frames, ignore_index=True) if frames else pd.DataFrame(columns=COLS)
    return df, missing


def per_genome(mob: pd.DataFrame, ids) -> pd.DataFrame:
    ids = [str(i) for i in ids]
    g = mob.groupby("genome_id")
    t = pd.DataFrame({
        "n_plasmids": g.size(),
        "n_conjugative": g.mobility.apply(lambda s: int((s == "conjugative").sum())),
        "n_mobilizable": g.mobility.apply(lambda s: int((s == "mobilizable").sum())),
        "n_rep_types": g.rep_types.apply(lambda s: len({t for x in s for t in x})),
    }) if len(mob) else pd.DataFrame(columns=["n_plasmids", "n_conjugative",
                                              "n_mobilizable", "n_rep_types"])
    t = t.reindex(ids, fill_value=0).fillna(0).astype(int)
    t.insert(1, "has_plasmid", t.n_plasmids > 0)
    return t.rename_axis("genome_id")


def rep_matrix(mob: pd.DataFrame, ids) -> pd.DataFrame:
    ids = [str(i) for i in ids]
    long = mob[["genome_id", "rep_types"]].explode("rep_types").dropna().reset_index(drop=True)
    m = (pd.crosstab(long.genome_id, long.rep_types).clip(upper=1) if len(long)
         else pd.DataFrame(index=pd.Index([], name="genome_id")))
    return (m.reindex(ids, fill_value=0).fillna(0).astype(int)
             .rename_axis("genome_id").rename_axis(None, axis=1))


# --- contig layer (plasmid section) ------------------------------------------------------
# One contig_report row per contig. A reconstructed plasmid is one primary cluster in one
# genome (register O2); its mobility and types are MOB-typer's own call (register O4), and
# the contig rows only supply membership, contig count and length.
CONTIG_COLS = ["genome_id", "contig", "size", "molecule_type", "cluster_id",
               "rep_types", "relaxase_types", "mobility"]


def read_contigs(gdir: Path, gid: str) -> pd.DataFrame:
    d = pd.read_csv(Path(gdir) / "contig_report.txt", sep="\t", dtype=str, keep_default_na=False)
    return pd.DataFrame({
        "genome_id": gid,
        "contig": d["contig_id"].str.split().str[0],
        "size": d["size"].astype(int),
        "molecule_type": d["molecule_type"],
        "cluster_id": d["primary_cluster_id"],
        "rep_types": d["rep_type(s)"].map(_types),
        "relaxase_types": d["relaxase_type(s)"].map(_types),
        "mobility": d["predicted_mobility"],
    }, columns=CONTIG_COLS)


def load_contigs(ids, strict: bool = True):
    frames, missing = [], []
    for g in ids:
        g = str(g)
        done = P.screen_file("mobsuite", g, P.SCREEN_DIR["mobsuite"])
        if done.is_file() and done.stat().st_size > 0:
            frames.append(read_contigs(done.parent, g))
        else:
            missing.append(g)
    if missing and strict:
        raise RuntimeError(f"{len(missing)} genomes have no mobsuite output, e.g. {missing[:3]}")
    df = pd.concat(frames, ignore_index=True) if frames else pd.DataFrame(columns=CONTIG_COLS)
    return df, missing


def apply_mask(contigs: pd.DataFrame, masked) -> pd.DataFrame:
    """Filtered view (register O6): a masked plasmid contig counts as chromosome."""
    c = contigs.copy()
    hit = pd.Series(list(zip(c.genome_id, c.contig)), index=c.index).isin(set(masked))
    hit &= c.molecule_type == "plasmid"
    c["molecule_type_f"] = c.molecule_type.where(~hit, "chromosome")
    c["cluster_id_f"] = c.cluster_id.where(~hit, "-")
    return c


def apply_g(contigs: pd.DataFrame, g: pd.DataFrame) -> pd.DataFrame:
    """Filtered view from the cohort -g run: molecule_type_f / cluster_id_f are the -g contig_report's
    labels for every contig, so contigs -g moves from chromosome to plasmid are included. The raw and -g
    contig sets must be identical (same assembly); any difference raises, naming the genome."""
    for name, d in (("raw", contigs), ("-g", g)):
        dup = d.duplicated(["genome_id", "contig"])
        if dup.any():
            bad = d[dup].iloc[0]
            raise ValueError(f"duplicate (genome, contig) keys in {name}, e.g. {bad.genome_id} {bad.contig}")
    gg = g[["genome_id", "contig", "molecule_type", "cluster_id"]].rename(
        columns={"molecule_type": "molecule_type_f", "cluster_id": "cluster_id_f"})
    j = contigs.merge(gg, on=["genome_id", "contig"], how="outer", indicator=True)
    if not (j._merge == "both").all():
        bad = j[j._merge != "both"].iloc[0]
        raise ValueError(f"contig sets differ between raw and -g, e.g. {bad.genome_id} {bad.contig}")
    return j.drop(columns="_merge")


def plasmid_table(contigs: pd.DataFrame, mob: pd.DataFrame, filtered: bool = False) -> pd.DataFrame:
    mt, cl = ("molecule_type_f", "cluster_id_f") if filtered else ("molecule_type", "cluster_id")
    pc = contigs[contigs[mt] == "plasmid"]
    t = (pc.groupby(["genome_id", cl]).agg(n_contigs=("contig", "size"), bp=("size", "sum"))
           .reset_index().rename(columns={cl: "cluster_id"}))
    m = mob[["genome_id", "cluster_id", "mobility", "rep_types", "relaxase_types"]]
    t = t.merge(m, on=["genome_id", "cluster_id"], how="left", indicator=True)
    lost = t[t._merge == "left_only"]
    if len(lost):
        g, c = lost.iloc[0][["genome_id", "cluster_id"]]
        raise ValueError(f"{len(lost)} plasmid clusters have no MOB-typer row, e.g. {g} {c}")
    return t.drop(columns="_merge")[["genome_id", "cluster_id", "n_contigs", "bp", "mobility",
                                     "rep_types", "relaxase_types"]]


def genome_counts(plasmids: pd.DataFrame, ids) -> pd.Series:
    """Plasmids per genome; a genome with none is 0, never missing."""
    return (plasmids.groupby("genome_id").size()
                    .reindex([str(i) for i in ids], fill_value=0).astype(int))


def amr_location(acq: pd.DataFrame, contigs: pd.DataFrame) -> pd.DataFrame:
    """Each acquired hit with the MOB-suite label of its contig (register O8), raw and filtered.

    The join is by contig accession. A hit on a contig MOB-suite never saw means the two screens
    ran on different assemblies, so it fails rather than being dropped.
    """
    lab = contigs[["genome_id", "contig", "molecule_type", "cluster_id",
                   "molecule_type_f", "cluster_id_f"]]
    loc = acq.merge(lab, on=["genome_id", "contig"], how="left", indicator=True)
    lost = loc[loc._merge == "left_only"]
    if len(lost):
        g, c = lost.iloc[0][["genome_id", "contig"]]
        raise ValueError(f"{len(lost)} acquired hits have no MOB-suite contig, e.g. {g} {c}")
    return loc.drop(columns="_merge")


# --- depth (register O13) -----------------------------------------------------------------
# SPAdes names contigs NODE_<n>_length_<n>_cov_<k-mer coverage>, and ~29% of our NCBI assemblies
# keep that name in the header. k-mer coverage is read coverage x (L - k + 1)/L, so within one
# assembly the ratio of two contigs equals their read-depth ratio. Interpretation is one-way:
# well above 1x fits a multicopy extrachromosomal element; ~1x cannot separate an integrated
# sequence from a low-copy plasmid.
_SPADES = re.compile(r"NODE_\d+_length_\d+_cov_(\d+(?:\.\d+)?)")
NAMED_GROUPS = ("AE985", "AF876")


def spades_cov(header: str) -> float | None:
    m = _SPADES.search(header)
    return float(m.group(1)) if m else None


def contig_depths(assembly: Path, gid: str) -> pd.DataFrame:
    """Parsed SPAdes depth per contig. Header style is per assembly, so a first header without
    NODE_..._cov_ means none to parse; otherwise every header is read (grep, for speed)."""
    cols = ["genome_id", "contig", "cov"]
    with open(assembly) as fh:
        if spades_cov(fh.readline()) is None:
            return pd.DataFrame({"genome_id": pd.Series(dtype=str), "contig": pd.Series(dtype=str),
                                 "cov": pd.Series(dtype=float)})
    heads = subprocess.run(["grep", "^>", str(assembly)], capture_output=True, text=True,
                           check=True).stdout.splitlines()
    rows = [{"genome_id": gid, "contig": h[1:].split()[0], "cov": c}
            for h in heads if (c := spades_cov(h)) is not None]
    return pd.DataFrame(rows, columns=cols)


def relative_depth(contigs: pd.DataFrame, depths: pd.DataFrame) -> pd.DataFrame:
    """Contig depth / the genome's median chromosome-contig depth. Genomes without a parsed
    chromosome depth are dropped, never given 0."""
    d = depths.merge(contigs[["genome_id", "contig", "molecule_type", "cluster_id"]],
                     on=["genome_id", "contig"], how="inner")
    chrom = d[d.molecule_type == "chromosome"].groupby("genome_id")["cov"].median()
    chrom = chrom[chrom > 0]
    d = d[d.genome_id.isin(chrom.index)].copy()
    d["rel_depth"] = d["cov"] / d.genome_id.map(chrom)
    d["group"] = [("chromosome" if m == "chromosome" else c if c in NAMED_GROUPS else "other plasmid")
                  for m, c in zip(d.molecule_type, d.cluster_id)]
    return d[["genome_id", "contig", "group", "rel_depth"]].reset_index(drop=True)
