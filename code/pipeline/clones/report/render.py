"""Text transforms for the clone-study report: value tokens, numbered figure and table
blocks, and the audit that keeps hand-typed result numbers out of the prose."""
from __future__ import annotations

import re

PLACEHOLDER = re.compile(r"\[PLACEHOLDER:[^\]]*\]")
TOKEN = re.compile(r"\{\{([A-Za-z0-9_]+)\}\}")
REF = re.compile(r"\{\{ref:([A-Za-z0-9_]+)\}\}")
BLOCK = re.compile(r"^::: \{\.(figure|table)\s+id=([A-Za-z0-9_]+)([^}]*)\}\s*$", re.M)
KIND = {"figure": "Figure", "table": "Table"}


def resolve(text: str, values: dict[str, str]) -> str:
    missing = sorted({k for k in TOKEN.findall(text) if k not in values})
    if missing:
        raise KeyError(f"unknown value keys: {', '.join(missing)}")
    return TOKEN.sub(lambda m: values[m.group(1)], text)


def number_blocks(text: str) -> tuple[str, dict[str, str]]:
    """Label figure/table blocks in document order and resolve {{ref:id}}."""
    labels: dict[str, str] = {}
    count = {"figure": 0, "table": 0}
    for m in BLOCK.finditer(text):
        kind, bid = m.group(1), m.group(2)
        if bid in labels:
            raise ValueError(f"duplicate block id {bid}")
        count[kind] += 1
        labels[bid] = f"{KIND[kind]} {count[kind]}"
    missing = sorted({r for r in REF.findall(text) if r not in labels})
    if missing:
        raise KeyError(f"unknown refs: {', '.join(missing)}")
    return REF.sub(lambda m: labels[m.group(1)], text), labels


def parse_blocks(text: str) -> list[dict]:
    """Each block: kind, id, attrs (key=value), body (text between header and closing :::)."""
    out = []
    for m in BLOCK.finditer(text):
        end = text.index("\n:::", m.end())
        attrs = dict(a.split("=", 1) for a in m.group(3).split() if "=" in a)
        out.append({"kind": m.group(1), "id": m.group(2), "attrs": attrs,
                    "start": m.start(), "end": end + len("\n:::"),
                    "body": text[m.end():end].strip("\n")})
    return out


_STRIP = [
    re.compile(r"\{\{[^}]*\}\}"),             # value tokens and refs
    re.compile(r"`[^`]*`"),                   # code spans
    re.compile(r"\[@[^\]]*\]"),               # citations
    re.compile(r"https?://\S+"),              # URLs
    re.compile(r"\b\d+\.\d+\.\d+\b"),         # software versions (x.y.z)
    re.compile(r"\b\d{4}-\d{2}-\d{2}\b"),       # ISO dates
    re.compile(r"\b(?:19|20)\d{2}[–-]\d{2}(?!\d)"),                  # period labels (2000–09)
    re.compile(r"\b(?:before|after|in|from|to|since|until|et al\.?)\s+(?:19|20)\d{2}\b"),  # years in context
    re.compile(r"^::: .*$", re.M),            # block headers
    re.compile(r"\]\([^)]*\)"),               # link / image targets
]
# A number glued to an identifier (ST235, OXA-50, IncQ2_1) is not a result; a minus sign
# after a space ("δ -0.43") is, so the hyphen only shields a number when it follows a word.
NUMBER = re.compile(r"(?<![A-Za-z0-9_.,'’])(?<![A-Za-z0-9_)]-)(\d[\d,]*(?:\.\d+)?)")


def audit_numbers(text: str, allowed: set[str]) -> list[str]:
    """Numbers with >=2 digits or a decimal point that are neither tokens nor allowed."""
    for pat in _STRIP:
        text = pat.sub(" ", text)
    hits = []
    for m in NUMBER.finditer(text):
        n = m.group(1).rstrip(",.")
        if len(n.replace(",", "").replace(".", "")) < 2 and "." not in n:
            continue
        if n in allowed:
            continue
        hits.append(n)
    return hits


def load_allowed(path) -> set[str]:
    out = set()
    for line in open(path, encoding="utf-8"):
        s = line.split("#", 1)[0].strip()
        if s:
            out.add(s)
    return out
