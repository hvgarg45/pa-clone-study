import re

from pipeline.clones import paths as P

BIB = P.REPO / "reports/clone_study/references.bib"
TEXT = P.REPO / "reports/clone_study/text"
PREPRINT = re.compile(r"10\.1101/\d|arxiv|biorxiv|medrxiv|research square|researchsquare", re.I)


def _entries():
    src = BIB.read_text(encoding="utf-8")
    out = {}
    for m in re.finditer(r"@\w+\{([^,]+),(.*?)\n\}", src, re.S):
        fields = dict((k.lower(), v.strip()) for k, v in re.findall(r"(\w+)\s*=\s*\{(.*?)\},?\s*$", m.group(2), re.M))
        out[m.group(1).strip()] = fields
    return out


def test_bib_exists_and_parses():
    e = _entries()
    assert len(e) >= 10
    assert all("title" in f and "year" in f for f in e.values())


def test_bib_no_preprints():
    for key, f in _entries().items():
        assert not PREPRINT.search(" ".join(f.values())), key


def test_bib_verified():
    for key, f in _entries().items():
        assert "verified" in f and f["verified"], key
        assert "doi" in f or "pmid" in f, key


def test_cited_keys_exist():
    keys = set(_entries())
    cited = set()
    for md in TEXT.glob("*.md"):
        for block in re.findall(r"\[([^\]]*@[^\]]*)\]", md.read_text(encoding="utf-8")):
            cited |= set(re.findall(r"@([A-Za-z0-9_:\-]+)", block))
    assert not (cited - keys), sorted(cited - keys)
