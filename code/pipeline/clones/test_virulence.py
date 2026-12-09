import pandas as pd
import pytest

from pipeline.clones import virulence as V

HCP = ("(hcpA) Hcp family type VI secretion system effector [HSI-2 (VF0943) - "
       "Effector delivery system (VFC0086)] [Pseudomonas aeruginosa PAO1]")
PCH = ("(pchA) salicylate biosynthesis isochorismate synthase PchA [Pyochelin (VF0095) - "
       "Nutritional/Metabolic factor (VFC0272)] [Pseudomonas aeruginosa PAO1]")


def test_category_parsed_from_the_product_string():
    assert V.category_of(HCP) == "Effector delivery system"
    assert V.category_of(PCH) == "Nutritional/Metabolic factor"
    assert pd.isna(V.category_of("no bracket here"))


@pytest.mark.parametrize("genes,want", [
    ({"exoS", "exoT", "exoY"}, "exoS"), ({"exoU", "exoT"}, "exoU"),
    ({"exoS", "exoU"}, "both"), ({"exoT"}, "neither"), (set(), "neither")])
def test_exo_type(genes, want):
    assert V.exo_type(genes) == want


def _abricate(path, rows):
    cols = ["#FILE", "SEQUENCE", "START", "END", "STRAND", "GENE", "COVERAGE", "COVERAGE_MAP",
            "GAPS", "%COVERAGE", "%IDENTITY", "DATABASE", "ACCESSION", "PRODUCT", "RESISTANCE"]
    pd.DataFrame(rows, columns=cols).to_csv(path, sep="\t", index=False)


def test_counts_distinct_genes_per_category_and_keeps_empty_genomes(tmp_path, monkeypatch):
    monkeypatch.setitem(V.P.SCREEN_DIR, "vfdb", tmp_path)
    row = ["g.fna", "c", 1, 2, "+", "hcpA", "", "", "0/0", "99", "99", "vfdb", "x", HCP, ""]
    _abricate(tmp_path / "g1_vfdb.tsv", [row, row])                  # duplicate hit, one gene
    _abricate(tmp_path / "g2_vfdb.tsv", [])
    vf, missing = V.load_layer("vfdb", ["g1", "g2"])
    c = V.category_counts(vf, ["g1", "g2"])
    assert missing == [] and c.loc["g1", "Effector delivery system"] == 1
    assert c.loc["g2"].sum() == 0


def test_total_counts_distinct_genes_including_uncategorised(tmp_path, monkeypatch):
    # template Fig. 2A: total virulence genes per genome, every VFDB gene, duplicates once
    monkeypatch.setitem(V.P.SCREEN_DIR, "vfdb", tmp_path)
    row = ["g.fna", "c", 1, 2, "+", "hcpA", "", "", "0/0", "99", "99", "vfdb", "x", HCP, ""]
    other = ["g.fna", "c", 5, 9, "+", "xyz", "", "", "0/0", "99", "99", "vfdb", "x", "no category here", ""]
    _abricate(tmp_path / "287.1000_vfdb.tsv", [row, row, other])
    _abricate(tmp_path / "g2_vfdb.tsv", [])
    vf, _ = V.load_layer("vfdb", ["287.1000", "g2"])
    t = V.total_counts(vf, ["287.1000", "g2"])
    assert t.to_dict() == {"287.1000": 2, "g2": 0}
