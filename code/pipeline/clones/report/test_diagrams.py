import numpy as np
import pytest
from PIL import Image

from pipeline.clones import paths as P
from pipeline.clones.report import diagrams as D
from pipeline.clones.report import values as V


@pytest.fixture(scope="module")
def vals():
    return V.all_values(P.OUT)


def _or(t):
    (a, b), (c, d) = t
    return (a * d) / (b * c)


def test_d2_toy_is_simpson():
    for t in D.D2_TOY.values():
        assert _or(t) == 1.0
    pooled = np.sum([np.array(t) for t in D.D2_TOY.values()], axis=0)
    assert _or(pooled) > 2


def test_draw_all_outputs(tmp_path, vals):
    out = D.draw_all(tmp_path, vals)
    assert set(out) == {"D1", "D2", "D3"}
    for k, png in out.items():
        im = Image.open(png)
        assert abs(im.info["dpi"][0] - 300) < 1, k
        assert im.size[0] >= 1800, k
        assert png.with_suffix(".pdf").exists(), k


def _texts(fig):
    return " ".join(t.get_text() for ax in fig.axes for t in ax.texts)


def test_d1_uses_values(vals):
    v = dict(vals, cohort_n="1,234")
    assert "1,234" in _texts(D.draw_d1(v))


def test_d2_states_real_example(vals):
    txt = _texts(D.draw_d2(vals))
    assert vals["or_crude_blaVIM_floR2"] in txt and vals["or_cmh_blaVIM_floR2"] in txt
