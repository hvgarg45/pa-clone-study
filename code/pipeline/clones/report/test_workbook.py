import pandas as pd
import pytest
from openpyxl import load_workbook

from pipeline.clones import paths as P
from pipeline.clones.report import workbook as W

RES = P.OUT


@pytest.fixture(scope="module")
def wb(tmp_path_factory):
    out = W.build(RES, tmp_path_factory.mktemp("wb") / "s.xlsx")
    return load_workbook(out)


def test_workbook_sheets_and_rows(wb):
    assert wb.sheetnames[0] == "README"
    assert wb.sheetnames[1:] == [s for s, _, _ in W.SHEETS]
    for sheet, csv, _ in W.SHEETS:
        n = len(pd.read_csv(RES / csv))
        assert wb[sheet].max_row - 1 == n, sheet
    readme = "\n".join(str(c.value) for row in wb["README"].iter_rows() for c in row if c.value)
    for sheet, csv, _ in W.SHEETS:
        assert sheet in readme and csv in readme


def test_workbook_numbers_are_numbers(wb):
    ws = wb["cooccurrence_acquired"]
    hdr = [c.value for c in ws[1]]
    col = hdr.index("or_cmh") + 1
    assert isinstance(ws.cell(row=2, column=col).value, (int, float))


def test_workbook_ids_are_text(tmp_path):
    df = pd.DataFrame({"genome_id": ["287.1000", "287.2"], "n": [1, 2]})
    out = W.write_frames({"ids": df}, tmp_path / "x.xlsx", readme=[("ids", "test", "test")])
    ws = load_workbook(out)["ids"]
    assert ws["A2"].value == "287.1000" and ws["A2"].data_type == "s"
