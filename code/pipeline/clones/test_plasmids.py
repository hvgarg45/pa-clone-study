"""Fixtures: 1078464.3 and 1163396.3 are real local mob_recon outputs (no plasmid; one
non-mobilizable plasmid). 287.1000 is synthetic: two plasmids, one with two replicon types."""
from pathlib import Path

import pandas as pd
import pytest

from pipeline.clones import plasmids as PL

FIX = Path(__file__).parent / "fixtures" / "mobsuite"
IDS = ["1078464.3", "1163396.3", "287.1000"]


@pytest.fixture
def mob(monkeypatch):
    monkeypatch.setitem(PL.P.SCREEN_DIR, "mobsuite", FIX)
    df, missing = PL.load_mob(IDS)
    assert missing == []
    return df


def test_no_plasmid_genome_is_zero_not_missing(mob):
    g = PL.per_genome(mob, IDS)
    assert g.loc["1078464.3"].to_dict() == {"n_plasmids": 0, "has_plasmid": False,
                                            "n_conjugative": 0, "n_mobilizable": 0,
                                            "n_rep_types": 0}


def test_missing_contig_report_is_missing(monkeypatch, tmp_path):
    monkeypatch.setitem(PL.P.SCREEN_DIR, "mobsuite", tmp_path)
    (tmp_path / "287.9").mkdir()
    _, missing = PL.load_mob(["287.9"], strict=False)
    assert missing == ["287.9"]


def test_multiple_rep_types_split(mob):
    row = mob[(mob.genome_id == "287.1000") & (mob.plasmid_id == "AA001")].iloc[0]
    assert row.rep_types == ["IncP-2", "rep_cluster_1115"]
    rm = PL.rep_matrix(mob, IDS)
    assert rm.loc["287.1000", "IncP-2"] == 1 and rm.loc["287.1000", "rep_cluster_1115"] == 1
    assert rm.loc["1163396.3"].sum() == 0          # "-" is no replicon, not a type


def test_mobility_counts(mob):
    g = PL.per_genome(mob, IDS)
    assert (g.n_conjugative + g.n_mobilizable <= g.n_plasmids).all()
    assert g.loc["287.1000"].to_dict() == {"n_plasmids": 2, "has_plasmid": True,
                                           "n_conjugative": 1, "n_mobilizable": 1,
                                           "n_rep_types": 2}
    assert g.loc["1163396.3", "n_plasmids"] == 1 and g.loc["1163396.3", "n_conjugative"] == 0


# --- contig layer (plasmid section, Task 1) ---------------------------------------------
HDR = ("sample_id\tmolecule_type\tprimary_cluster_id\tsecondary_cluster_id\tcontig_id\tsize\tgc\tmd5\t"
       "circularity_status\trep_type(s)\trep_type_accession(s)\trelaxase_type(s)\t"
       "relaxase_type_accession(s)\tmpf_type\tmpf_type_accession(s)\torit_type(s)\torit_accession(s)\t"
       "predicted_mobility\tmash_nearest_neighbor\tmash_neighbor_distance\tmash_neighbor_identification\t"
       "repetitive_dna_id\trepetitive_dna_type\tfiltering_reason")
MOBHDR = "sample_id\tnum_contigs\tsize\trep_type(s)\trelaxase_type(s)\tpredicted_mobility\tprimary_cluster_id"


def _contig_report(d: Path, rows):
    """rows: (molecule_type, cluster, contig_id, size, rep, relaxase)."""
    d.mkdir(parents=True, exist_ok=True)
    lines = [HDR]
    for mt, cl, cid, size, rep, rel in rows:
        f = ["g.fna", mt, cl, "-", cid, str(size), "0.6", "x", "not tested", rep, "-", rel] + ["-"] * 12
        lines.append("\t".join(f))
    (d / "contig_report.txt").write_text("\n".join(lines) + "\n")


def _mobtyper(d: Path, rows):
    """rows: (cluster, rep, relaxase, mobility)."""
    lines = [MOBHDR] + [f"g.fna:{c}\t1\t1\t{r}\t{x}\t{m}\t{c}" for c, r, x, m in rows]
    (d / "mobtyper_results.txt").write_text("\n".join(lines) + "\n")


@pytest.fixture
def two_genomes(tmp_path, monkeypatch):
    monkeypatch.setitem(PL.P.SCREEN_DIR, "mobsuite", tmp_path)
    _contig_report(tmp_path / "g1", [
        ("chromosome", "-", "NZ_C1.1 chromosome piece", 5000, "-", "-"),
        ("plasmid", "AE985", "NZ_X1.1 some text", 3000, "IncP", "-"),
        ("plasmid", "AE985", "NZ_X2.1 more", 2000, "-", "MOBP"),
        ("plasmid", "AF876", "NZ_X3.1", 1500, "-", "-")])
    _mobtyper(tmp_path / "g1", [("AE985", "IncP", "MOBP", "mobilizable"),
                                ("AF876", "-", "-", "non-mobilizable")])
    _contig_report(tmp_path / "g2", [("chromosome", "-", "NZ_C9.1", 9000, "-", "-")])
    return tmp_path


def test_read_contigs_keeps_accession_and_types(two_genomes):
    c = PL.read_contigs(two_genomes / "g1", "g1")
    row = c[c.contig == "NZ_X1.1"].iloc[0]
    assert row.rep_types == ["IncP"] and row.relaxase_types == [] and row["size"] == 3000
    assert c.loc[c.molecule_type == "chromosome", "cluster_id"].tolist() == ["-"]


def test_plasmid_table_one_row_per_cluster(two_genomes):
    contigs, missing = PL.load_contigs(["g1", "g2"])
    mob, _ = PL.load_mob(["g1", "g2"])
    t = PL.plasmid_table(contigs, mob).set_index("cluster_id")
    assert len(t) == 2
    assert t.loc["AE985", "n_contigs"] == 2 and t.loc["AE985", "bp"] == 5000
    assert t.loc["AE985", "mobility"] == "mobilizable"          # MOB-typer's call, register O4
    assert t.loc["AE985", "relaxase_types"] == ["MOBP"]


def test_plasmid_table_raises_on_cluster_without_mobtyper_row(two_genomes):
    contigs, _ = PL.load_contigs(["g1"])
    mob, _ = PL.load_mob(["g1"])
    with pytest.raises(ValueError, match="no MOB-typer row"):
        PL.plasmid_table(contigs, mob[mob.cluster_id != "AF876"])


def test_partly_masked_cluster_survives(two_genomes):
    contigs, _ = PL.load_contigs(["g1"])
    mob, _ = PL.load_mob(["g1"])
    one = PL.plasmid_table(PL.apply_mask(contigs, {("g1", "NZ_X1.1")}), mob, filtered=True)
    ae = one.set_index("cluster_id").loc["AE985"]
    assert ae.n_contigs == 1 and ae.bp == 2000
    both = PL.plasmid_table(PL.apply_mask(contigs, {("g1", "NZ_X1.1"), ("g1", "NZ_X2.1")}), mob,
                            filtered=True)
    assert "AE985" not in set(both.cluster_id) and "AF876" in set(both.cluster_id)


def test_genome_without_plasmids_counts_as_zero(two_genomes):
    contigs, _ = PL.load_contigs(["g1", "g2"])
    mob, _ = PL.load_mob(["g1", "g2"])
    n = PL.genome_counts(PL.plasmid_table(contigs, mob), ["g1", "g2"])
    assert n["g2"] == 0 and n["g1"] == 2


REAL = Path("/home/mayan/bio_work/amr_project/plasmid_results/mobsuite/287.870")


@pytest.mark.skipif(not REAL.is_dir(), reason="BW absent")
def test_plasmid_table_matches_mobtyper(monkeypatch):
    monkeypatch.setitem(PL.P.SCREEN_DIR, "mobsuite", REAL.parent)
    contigs, _ = PL.load_contigs(["287.870"])
    mob, _ = PL.load_mob(["287.870"])
    assert len(PL.plasmid_table(contigs, mob)) == len(mob) == 1


def _acq(rows):
    return pd.DataFrame(rows, columns=["genome_id", "contig", "symbol", "family"])


def test_amr_location_joins_by_contig(two_genomes):
    contigs, _ = PL.load_contigs(["g1"])
    contigs = PL.apply_mask(contigs, {("g1", "NZ_X1.1")})
    loc = PL.amr_location(_acq([("g1", "NZ_X2.1", "blaKPC-2", "blaKPC"),
                                ("g1", "NZ_X1.1", "sul1", "sul"),
                                ("g1", "NZ_C1.1", "aac", "aac")]), contigs).set_index("symbol")
    assert loc.loc["blaKPC-2", "molecule_type"] == "plasmid" and loc.loc["blaKPC-2", "cluster_id"] == "AE985"
    assert loc.loc["sul1", "molecule_type"] == "plasmid" and loc.loc["sul1", "molecule_type_f"] == "chromosome"
    assert loc.loc["aac", "molecule_type"] == "chromosome"


def test_unmatched_amr_contig_raises(two_genomes):
    contigs, _ = PL.load_contigs(["g1"])
    with pytest.raises(ValueError, match="no MOB-suite contig"):
        PL.amr_location(_acq([("g1", "NZ_GONE.1", "sul1", "sul")]), PL.apply_mask(contigs, set()))


def test_spades_cov_parses_ncbi_wrapped_header():
    h = ">WUDK01000001.1 Pseudomonas aeruginosa strain UMB1 NODE_1_length_5000_cov_12.5, whole genome shotgun sequence"
    assert PL.spades_cov(h) == 12.5
    assert PL.spades_cov(">NODE_7_length_900_cov_3") == 3.0
    assert PL.spades_cov(">JTMY01000001.1 Pseudomonas aeruginosa strain AZPAE15048 contig_1") is None


def _depth_frames():
    c = pd.DataFrame({"genome_id": ["g1"] * 5 + ["g2"],
                      "contig": ["a", "b", "c", "p", "q", "z"],
                      "molecule_type": ["chromosome"] * 3 + ["plasmid", "plasmid", "chromosome"],
                      "cluster_id": ["-", "-", "-", "AE985", "AA001", "-"]})
    d = pd.DataFrame({"genome_id": ["g1"] * 5, "contig": ["a", "b", "c", "p", "q"],
                      "cov": [10.0, 20.0, 30.0, 40.0, 5.0]})
    return c, d


def test_relative_depth_divides_by_chromosome_median():
    r = PL.relative_depth(*_depth_frames()).set_index("contig")
    assert r.loc["p", "rel_depth"] == 2.0 and r.loc["p", "group"] == "AE985"
    assert r.loc["q", "group"] == "other plasmid" and r.loc["b", "group"] == "chromosome"


def test_depth_skips_genomes_without_spades_headers():
    r = PL.relative_depth(*_depth_frames())
    assert "g2" not in set(r.genome_id)


def test_contig_depths_reads_headers(tmp_path):
    f = tmp_path / "g.fna"
    f.write_text(">X1.1 strain s NODE_1_length_10_cov_4.5\nACGT\n>X2.1 plain\nACGT\n")
    d = PL.contig_depths(f, "g")
    assert d.to_dict("records") == [{"genome_id": "g", "contig": "X1.1", "cov": 4.5}]


def test_depths_from_mixed_assemblies_stay_numeric(tmp_path):
    a, b = tmp_path / "a.fna", tmp_path / "b.fna"
    a.write_text(">X1.1 NODE_1_length_10_cov_4.5\nA\n")
    b.write_text(">Y1.1 plain\nA\n")
    d = pd.concat([PL.contig_depths(b, "g2"), PL.contig_depths(a, "g1")], ignore_index=True)
    assert d["cov"].dtype.kind == "f"


# --- cohort -g as the filtered view ----------------------------------------------------
def _contigs(rows):
    """rows: (genome_id, contig, molecule_type, cluster_id) -> a CONTIG_COLS frame."""
    return pd.DataFrame([{"genome_id": g, "contig": c, "size": 1000, "molecule_type": mt, "cluster_id": cl,
                          "rep_types": [], "relaxase_types": [], "mobility": "-"} for g, c, mt, cl in rows],
                        columns=PL.CONTIG_COLS)


def _mob(rows):
    """rows: (genome_id, cluster_id) -> a COLS frame."""
    return pd.DataFrame([{"genome_id": g, "plasmid_id": cl, "rep_types": [], "relaxase_types": [],
                          "mobility": "mobilizable", "cluster_id": cl} for g, cl in rows], columns=PL.COLS)


def test_apply_g_takes_every_label_from_g_including_chromosome_to_plasmid():
    raw = _contigs([("g1", "c1", "plasmid", "AE985"), ("g1", "c2", "chromosome", "-"), ("g1", "c3", "plasmid", "AA1")])
    g = _contigs([("g1", "c1", "chromosome", "-"), ("g1", "c2", "plasmid", "AB2"), ("g1", "c3", "plasmid", "AA1")])
    out = PL.apply_g(raw, g).set_index("contig")
    assert out.molecule_type_f.tolist() == ["chromosome", "plasmid", "plasmid"]
    assert out.cluster_id_f.tolist() == ["-", "AB2", "AA1"]
    assert out.molecule_type.tolist() == ["plasmid", "chromosome", "plasmid"]   # raw untouched


def test_apply_g_raises_when_contig_sets_differ():
    raw = _contigs([("g1", "c1", "plasmid", "AA1")])
    g = _contigs([("g1", "cX", "plasmid", "AA1")])
    with pytest.raises(ValueError, match="g1"):
        PL.apply_g(raw, g)


def test_load_mob_from_g_dir_reads_absent_file_as_no_plasmids(tmp_path):
    for g in ("g1", "g2"):                                      # g2 has no mobtyper_results.txt
        _contig_report(tmp_path / g, [("chromosome", "-", "NZ_C1.1", 5000, "-", "-")])
    _mobtyper(tmp_path / "g1", [("AA1", "-", "-", "mobilizable")])
    mob, missing = PL.load_mob(["g1", "g2"], gdir=tmp_path)
    assert mob.genome_id.tolist() == ["g1"] and missing == []


def test_filtered_plasmid_table_raises_on_g_cluster_without_g_mobtyper_row():
    c = PL.apply_g(_contigs([("g1", "c1", "chromosome", "-")]), _contigs([("g1", "c1", "plasmid", "AB2")]))
    with pytest.raises(ValueError, match="no MOB-typer row"):
        PL.plasmid_table(c, _mob([]), filtered=True)


def test_load_mob_from_g_dir_raises_when_genome_has_no_g_output(tmp_path):
    _contig_report(tmp_path / "g1", [("chromosome", "-", "NZ_C1.1", 5000, "-", "-")])
    (tmp_path / "g2").mkdir()                                   # no contig_report: -g never ran here
    with pytest.raises(RuntimeError, match="g2"):
        PL.load_mob(["g1", "g2", "g3"], gdir=tmp_path)          # g3: no folder at all


def test_apply_g_raises_on_duplicate_contig_keys():
    raw = _contigs([("g1", "c1", "plasmid", "AA1"), ("g1", "c1", "plasmid", "AA1")])
    g = _contigs([("g1", "c1", "plasmid", "AA1"), ("g1", "c1", "plasmid", "AA1")])
    with pytest.raises(ValueError, match="duplicate"):
        PL.apply_g(raw, g)
