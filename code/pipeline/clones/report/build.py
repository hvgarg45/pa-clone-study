"""Build the clone-study report.

    python3 -m pipeline.clones.report.build [--skip-word]

Reads `reports/clone_study/text/*.md` in filename order, checks that no result number was
typed by hand, resolves `{{key}}` values from `results/clones/`, numbers figure and table
blocks, generates the tables from their CSVs, draws the diagrams, and writes
`reports/clone_study/out/clone_study_report.docx` and the supplementary workbook. Without
`--skip-word`, Word then updates the contents field and exports a PDF (Task 11).
"""
from __future__ import annotations

import argparse
import re
import subprocess
import sys
from pathlib import Path

from pipeline.clones import paths as P
from pipeline.clones.report import claims, diagrams, docx_build, render, tables, values, workbook

ROOT = P.REPO / "reports/clone_study"
OUT_NAME = "clone_study_report.docx"
PLACEHOLDER = render.PLACEHOLDER
PAGEBREAK = '```{=openxml}\n<w:p><w:r><w:br w:type="page"/></w:r></w:p>\n```'
TOC = ('```{=openxml}\n<w:p><w:r><w:fldChar w:fldCharType="begin" w:dirty="true"/></w:r>'
       '<w:r><w:instrText xml:space="preserve"> TOC \\o "1-3" \\h \\z \\u </w:instrText></w:r>'
       '<w:r><w:fldChar w:fldCharType="separate"/></w:r><w:r><w:t>[Contents: update this field in Word '
       '(select all, F9)]</w:t></w:r><w:r><w:fldChar w:fldCharType="end"/></w:r></w:p>\n```')


class BuildError(Exception):
    pass


def read_text(text_dir: Path) -> list[tuple[str, str]]:
    files = sorted(Path(text_dir).glob("*.md"))
    if not files:
        raise BuildError(f"no .md files in {text_dir}")
    return [(f.name, f.read_text(encoding="utf-8")) for f in files]


def placeholders(parts: list[tuple[str, str]]) -> list[tuple[str, str]]:
    return [(name, m.group(0)) for name, txt in parts for m in PLACEHOLDER.finditer(txt)]


def _src(src: str, out: Path) -> Path:
    if src.startswith("@out/"):
        p = Path(out) / src[len("@out/"):]
    else:
        p = Path(src) if Path(src).is_absolute() else P.REPO / src
    if not src or not p.is_file():
        raise BuildError(f"figure file not found: {src!r} ({p})")
    return p


def assemble(text: str, vals: dict[str, str], res: Path, out: Path,
             table_alias: dict[str, str] | None = None) -> str:
    """Numbered, resolved pandoc Markdown."""
    alias = table_alias or {}
    numbered, labels = render.number_blocks(text)
    numbered = render.resolve(numbered, vals)
    pieces, pos = [], 0
    for b in render.parse_blocks(numbered):
        pieces.append(numbered[pos:b["start"]])
        body = b["body"].strip()
        caption, _, rest = body.partition("\n\n")
        caption = " ".join(caption.split())
        label = labels[b["id"]]
        if b["kind"] == "figure":
            # src=a.png,b.png stacks one panel per image; the caption goes under the last
            srcs = b["attrs"].get("src", "").split(",")
            try:
                paths = [_src(s, out) for s in srcs]
            except BuildError as e:
                raise BuildError(f"figure {b['id']}: {e}") from None
            width = b["attrs"].get("width", "16cm")
            for path in paths[:-1]:
                pieces.append(f'::: {{custom-style="Figure Panel"}}\n'
                              f"![]({path.as_posix()}){{width={width}}}\n:::\n\n")
            pieces.append(f"![**{label}.** {caption}]({paths[-1].as_posix()}){{width={width}}}\n")
        else:
            tid = alias.get(b["id"], b["id"])
            if tid in tables.TABLES:
                tab = tables.to_pipe(tables.TABLES[tid](res))
            elif rest.strip().startswith("|"):
                tab = rest.strip()
            else:
                raise BuildError(f"table {b['id']}: no generator in tables.TABLES and no static table")
            pieces.append(f"{tab}\n\nTable: **{label}.** {caption}\n")
        pos = b["end"]
    pieces.append(numbered[pos:])
    md = "".join(pieces)
    md = md.replace("[[PAGEBREAK]]", PAGEBREAK).replace("[[TOC]]", TOC)
    md = re.sub(r"^::: \{\.titlepage\}", '::: {custom-style="Title Page"}', md, flags=re.M)
    md = re.sub(r"^::: \{\.reporttitle\}", '::: {custom-style="Report Title"}', md, flags=re.M)
    return md


def pandoc(md: str, out_docx: Path, ref: Path, bib: Path | None) -> None:
    cmd = ["pandoc", "-f", "markdown-smart+pipe_tables+fenced_divs+raw_attribute", "-t", "docx",
           "--number-sections", "--reference-doc", str(ref), "-o", str(out_docx)]
    if bib is not None and bib.exists():
        cmd += ["--citeproc", "--bibliography", str(bib)]
    r = subprocess.run(cmd, input=md.encode("utf-8"), capture_output=True)
    if r.returncode != 0:
        raise BuildError(f"pandoc failed: {r.stderr.decode(errors='replace')}")
    warn = r.stderr.decode(errors="replace").strip()
    if warn:
        print(f"pandoc: {warn}")


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--text-dir", type=Path, default=ROOT / "text")
    ap.add_argument("--out", type=Path, default=ROOT / "out")
    ap.add_argument("--results", type=Path, default=P.OUT)
    ap.add_argument("--manual", type=Path, default=ROOT / "values_manual.yaml")
    ap.add_argument("--allowed", type=Path, default=ROOT / "allowed_numbers.txt")
    ap.add_argument("--bib", type=Path, default=ROOT / "references.bib")
    ap.add_argument("--tables", nargs="*", default=[], help="block_id=TABLES_id aliases")
    ap.add_argument("--skip-word", action="store_true", help="do not run Word (field update, PDF)")
    ap.add_argument("--no-diagrams", action="store_true")
    ap.add_argument("--no-workbook", action="store_true")
    ap.add_argument("--no-claims", action="store_true", help="skip the word-form claim checks (tests only)")
    a = ap.parse_args(argv)
    try:
        parts = read_text(a.text_dir)
        allowed = render.load_allowed(a.allowed)
        hits = [(name, n) for name, txt in parts for n in render.audit_numbers(txt, allowed)]
        if hits:
            for name, n in hits:
                print(f"AUDIT {name}: number typed by hand: {n}")
            raise BuildError(f"{len(hits)} hand-typed number(s); use {{{{key}}}} tokens or allowed_numbers.txt")
        vals = values.all_values(a.results, a.manual)
        if not a.no_claims:
            broken = claims.check(vals, a.results)
            for c in broken:
                print(f"CLAIM no longer holds: {c}")
            if broken:
                raise BuildError(f"{len(broken)} word-form claim(s) contradicted by the result files; edit the text")
        a.out.mkdir(parents=True, exist_ok=True)
        if not a.no_diagrams:
            diagrams.draw_all(a.out / "figures", vals)
        alias = dict(x.split("=", 1) for x in a.tables)
        md = assemble("\n\n".join(t for _, t in parts), vals, a.results, a.out, alias)
        (a.out / "clone_study_report.md").write_text(md, encoding="utf-8")
        ref = docx_build.make_reference(a.out / "reference.docx")
        docx = a.out / OUT_NAME
        pandoc(md, docx, ref, a.bib)
        docx_build.style_docx(docx)
        if not a.no_workbook:
            workbook.build(a.results, a.out / "clone_study_supplementary.xlsx")
        if not a.skip_word:
            from pipeline.clones.report import word
            word.update_and_export(docx)
    except (BuildError, KeyError, ValueError, FileNotFoundError, RuntimeError) as e:
        print(f"BUILD FAILED: {e}")
        return 2
    ph = placeholders(parts)
    in_text = {p for _, p in ph}
    ph += [("generated table", p) for p in PLACEHOLDER.findall(md) if p not in in_text]
    print(f"built {docx}")
    print(f"placeholders: {len(ph)}")
    for name, p in ph:
        print(f"  {name}: {p}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
