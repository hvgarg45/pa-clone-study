import pandas as pd
import pytest

from pipeline.clones import cohort as K
from pipeline.clones import genes as G
from pipeline.clones import paths as P

OXA = "OXA-50 family oxacillin-hydrolyzing class D beta-lactamase OXA-{}"


@pytest.mark.parametrize("symbol,name,cls", [
    ("blaPDC-3", "extended-spectrum class C beta-lactamase PDC-3", "BETA-LACTAM"),
    ("blaOXA-395", OXA.format(395), "BETA-LACTAM"),
    ("blaOXA-396", OXA.format(396), "BETA-LACTAM"),
    ("blaOXA-50", "oxacillin-hydrolyzing class D beta-lactamase OXA-50", "BETA-LACTAM"),
    ("mexA", "multidrug efflux RND transporter periplasmic adaptor subunit MexA", "EFFLUX"),
    ("aph(3')-IIb", "aminoglycoside O-phosphotransferase APH(3')-IIb", "AMINOGLYCOSIDE"),
    ("catB7", "type B-4 chloramphenicol O-acetyltransferase CatB7", "PHENICOL"),
    ("fosA", "FosA family fosfomycin resistance glutathione transferase", "FOSFOMYCIN"),
])
def test_intrinsic(symbol, name, cls):
    assert G.is_intrinsic(symbol, name, cls)


@pytest.mark.parametrize("symbol,name,cls", [
    ("blaVIM-2", "subclass B1 metallo-beta-lactamase VIM-2", "BETA-LACTAM"),
    ("blaOXA-10", "oxacillin-hydrolyzing class D beta-lactamase OXA-10", "BETA-LACTAM"),
    ("blaOXA-500", "class D beta-lactamase OXA-500", "BETA-LACTAM"),   # not OXA-50
    ("sul1", "sulfonamide-resistant dihydropteroate synthase Sul1", "SULFONAMIDE"),
])
def test_acquired(symbol, name, cls):
    assert not G.is_intrinsic(symbol, name, cls)


@pytest.mark.parametrize("symbol,name,want", [
    ("blaOXA-14", "OXA-10 family extended-spectrum class D beta-lactamase OXA-14", "blaOXA-10"),
    ("blaOXA-10", "oxacillin-hydrolyzing class D beta-lactamase OXA-10", "blaOXA-10"),
    ("blaVIM-2", "subclass B1 metallo-beta-lactamase VIM-2", "blaVIM"),
    ("blaCTX-M-15", "class A extended-spectrum beta-lactamase CTX-M-15", "blaCTX-M"),
    ("aac(6')-Ib4", "aminoglycoside N-acetyltransferase AAC(6')-Ib4", "aac(6')-Ib4"),
    ("sul1", "sulfonamide-resistant dihydropteroate synthase Sul1", "sul1"),
])
def test_family_of(symbol, name, want):
    assert G.family_of(symbol, name) == want


def _write(path, rows):
    cols = ["Protein id", "Contig id", "Start", "Stop", "Strand", "Element symbol",
            "Element name", "Scope", "Type", "Subtype", "Class", "Subclass", "Method"]
    pd.DataFrame(rows, columns=cols).to_csv(path, sep="\t", index=False)


def test_genome_with_only_intrinsic_hits_has_burden_zero(tmp_path):
    (tmp_path / "DB_VERSION.txt").write_text("2026-08-07.1\n")
    _write(tmp_path / "g1_amrfinder.tsv",
           [["NA", "c", 1, 2, "+", "mexA", "efflux MexA", "core", "AMR", "AMR", "EFFLUX", "EFFLUX", "EXACTX"]])
    _write(tmp_path / "g2_amrfinder.tsv",
           [["NA", "c", 1, 2, "+", "sul1", "Sul1", "core", "AMR", "AMR", "SULFONAMIDE", "SULFONAMIDE", "EXACTX"]])
    _write(tmp_path / "g3_amrfinder.tsv", [])                       # header only: no hits at all
    calls, missing = G.load_calls(["g1", "g2", "g3"], dirs=(tmp_path,))
    fam = G.family_matrix(G.acquired(calls), ["g1", "g2", "g3"])
    assert missing == [] and list(fam.index) == ["g1", "g2", "g3"]
    assert fam.sum(axis=1).to_dict() == {"g1": 0, "g2": 1, "g3": 0}


def test_missing_output_raises_unless_not_strict(tmp_path):
    (tmp_path / "DB_VERSION.txt").write_text("2026-08-07.1\n")
    with pytest.raises(RuntimeError, match="1 genomes have no AMRFinder output"):
        G.load_calls(["nope"], dirs=(tmp_path,))
    _, missing = G.load_calls(["nope"], dirs=(tmp_path,), strict=False)
    assert missing == ["nope"]


def test_mixed_db_versions_are_refused(tmp_path):
    a, b = tmp_path / "a", tmp_path / "b"
    a.mkdir(); b.mkdir()
    (a / "DB_VERSION.txt").write_text("2026-08-07.1\n")
    (b / "DB_VERSION.txt").write_text("2025-01-01.1\n")
    with pytest.raises(RuntimeError, match="DB versions differ"):
        G.load_calls([], dirs=(a, b))


def test_no_acquired_family_is_near_universal_on_the_audited_run():
    coh = K.load_cohort()
    ids = list(coh[coh.has_phenotype].genome_id)
    calls, _ = G.load_calls(ids, dirs=(P.AMRF_AUDITED,))
    fam = G.family_matrix(G.acquired(calls), ids)
    assert fam.mean().max() < 0.6, fam.mean().sort_values().tail()
    assert "blaOXA-395" not in fam.columns and "blaOXA-396" not in fam.columns


REAL_AMRF = G.P.AMRF_COHORT / "1078464.3_amrfinder.tsv"


@pytest.mark.skipif(not REAL_AMRF.is_file(), reason="BW absent")
def test_load_calls_keeps_contig():
    calls, _ = G.load_calls(["1078464.3"], dirs=(G.P.AMRF_COHORT,))
    first = pd.read_csv(REAL_AMRF, sep="\t", dtype=str).iloc[0]
    assert calls.iloc[0].contig == first["Contig id"]
