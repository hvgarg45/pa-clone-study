import pandas as pd
import pytest

from pipeline.clones import mob_filter as MF


def _part(d, gid, masked):
    pd.DataFrame({"genome_id": gid, "contig": ["c1", "c2"], "masked": masked, "best_qcovs": [90.0, None],
                  "n_close": 3, "nearest_mash": 0.01}).to_csv(d / f"{gid}.tsv", sep="\t", index=False)


def test_combine_raises_on_missing_part(tmp_path):
    _part(tmp_path, "287.1", [True, False])
    with pytest.raises(RuntimeError, match="genomes have no filter output"):
        MF.combine(tmp_path, ["287.1", "287.2"])


def test_combine_keeps_string_ids(tmp_path):
    _part(tmp_path, "287.10", [True, False])
    assert MF.combine(tmp_path, ["287.10"]).genome_id.tolist() == ["287.10", "287.10"]


def test_masked_set_reads_bool_strings(tmp_path):
    _part(tmp_path, "287.1", ["True", "False"])
    assert MF.masked_set(MF.combine(tmp_path, ["287.1"])) == {("287.1", "c1")}
