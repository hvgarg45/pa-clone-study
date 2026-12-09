"""Word styling for the clone-study report: a pandoc reference document carrying the
researcher's format (Times New Roman 12 pt, 1.5 spacing, justified, restrained colour),
and a post-pass for what styles cannot reach (table cells, header shading, placeholders).
"""
from __future__ import annotations

import subprocess
from pathlib import Path

from docx import Document
from docx.enum.section import WD_ORIENT
from docx.enum.text import WD_ALIGN_PARAGRAPH, WD_COLOR_INDEX
from docx.oxml import OxmlElement
from docx.oxml.ns import qn
from docx.shared import Cm, Pt, RGBColor

FONT = "Times New Roman"
ACCENT = RGBColor(0x1F, 0x3A, 0x5F)
HEADER_FILL = "D9E2EC"
BORDER = "9CA3AF"
BODY_PT, TABLE_PT, CAPTION_PT = 12, 10, 11
BODY_STYLES = ("Normal", "Body Text", "First Paragraph", "Compact", "Block Text", "Bibliography",
               "Footnote Text", "Abstract")
HEADINGS = {"Heading 1": 16, "Heading 2": 14, "Heading 3": 12, "Heading 4": 12}


def _font(style_font, size=None, bold=None, color=None, italic=None):
    style_font.name = FONT
    rpr = style_font.element.get_or_add_rPr() if hasattr(style_font, "element") else None
    if size is not None:
        style_font.size = Pt(size)
    if bold is not None:
        style_font.bold = bold
    if italic is not None:
        style_font.italic = italic
    if color is not None:
        style_font.color.rgb = color
    return rpr


def _east_asian(style):
    rpr = style.element.get_or_add_rPr()
    fonts = rpr.find(qn("w:rFonts"))
    if fonts is None:
        fonts = OxmlElement("w:rFonts")
        rpr.append(fonts)
    for a in ("w:ascii", "w:hAnsi", "w:cs", "w:eastAsia"):
        fonts.set(qn(a), FONT)
    for a in ("w:asciiTheme", "w:hAnsiTheme", "w:cstheme", "w:eastAsiaTheme"):
        fonts.attrib.pop(qn(a), None)


def style(doc, name):
    """Style by displayed name. python-docx's doc.styles[...] looks built-ins up by their
    lowercase internal name, which misses pandoc's capitalised "Heading 1"."""
    for st in doc.styles:
        if st.name == name:
            return st
    raise KeyError(name)


def _get_style(doc, name, base="Normal"):
    try:
        return style(doc, name)
    except KeyError:
        from docx.enum.style import WD_STYLE_TYPE
        st = doc.styles.add_style(name, WD_STYLE_TYPE.PARAGRAPH)
        st.base_style = style(doc, base)
        return st


def _field_run(paragraph, instr: str):
    for kind, text in (("begin", None), (None, instr), ("separate", None), (None, "1"), ("end", None)):
        r = OxmlElement("w:r")
        if kind:
            fc = OxmlElement("w:fldChar")
            fc.set(qn("w:fldCharType"), kind)
            r.append(fc)
        elif text == instr:
            it = OxmlElement("w:instrText")
            it.set(qn("xml:space"), "preserve")
            it.text = f" {instr} "
            r.append(it)
        else:
            t = OxmlElement("w:t")
            t.text = text
            r.append(t)
        paragraph._p.append(r)


def _retheme(path: Path) -> None:
    """Point the document theme's Latin typefaces at Times. Word resolves theme-font runs
    (contents entries, page-number fields) through this, so without it they come out
    Cambria or Arial however the styles are set."""
    import re
    import shutil
    import zipfile
    tmp = path.with_suffix(".retheme.docx")
    with zipfile.ZipFile(path) as zin, zipfile.ZipFile(tmp, "w", zipfile.ZIP_DEFLATED) as zout:
        for item in zin.infolist():
            data = zin.read(item.filename)
            if item.filename.startswith("word/theme/"):
                text = data.decode("utf-8")
                text = re.sub(r'(<a:(?:latin|cs) typeface=")[^"]*(")', rf'\1{FONT}\2', text)
                text = re.sub(r'<a:font script="[^"]*" typeface="[^"]*"/>', "", text)
                data = text.encode("utf-8")
            zout.writestr(item, data)
    shutil.move(str(tmp), str(path))


def make_reference(path: Path) -> Path:
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    subprocess.run(["pandoc", "-o", str(path), "--print-default-data-file", "reference.docx"], check=True)
    _retheme(path)
    doc = Document(str(path))
    for name in BODY_STYLES:
        try:
            st = style(doc, name)
        except KeyError:
            continue
        _font(st.font, size=BODY_PT, color=RGBColor(0, 0, 0))
        _east_asian(st)
        pf = st.paragraph_format
        pf.line_spacing = 1.5
        pf.space_before, pf.space_after = Pt(0), Pt(6)
        pf.alignment = WD_ALIGN_PARAGRAPH.JUSTIFY
    for name, size in HEADINGS.items():
        st = style(doc, name)
        _font(st.font, size=size, bold=True, color=ACCENT, italic=False)
        _east_asian(st)
        st.paragraph_format.space_before, st.paragraph_format.space_after = Pt(14 if size > 12 else 10), Pt(6)
        st.paragraph_format.line_spacing = 1.15
        st.paragraph_format.alignment = WD_ALIGN_PARAGRAPH.LEFT
        st.paragraph_format.keep_with_next = True
    style(doc, "Heading 1").paragraph_format.page_break_before = True
    for lvl in (1, 2, 3):
        st = _get_style(doc, f"toc {lvl}")
        st.element.set(qn("w:styleId"), f"TOC{lvl}")
        _font(st.font, size=BODY_PT, color=RGBColor(0, 0, 0))
        _east_asian(st)
        pf = st.paragraph_format
        pf.line_spacing, pf.space_after = 1.15, Pt(2)
        pf.left_indent = Cm(0.6 * (lvl - 1))
        pf.alignment = WD_ALIGN_PARAGRAPH.LEFT
    for name in ("Image Caption", "Table Caption", "Caption"):
        st = _get_style(doc, name)
        _font(st.font, size=CAPTION_PT, color=RGBColor(0, 0, 0), italic=False)
        _east_asian(st)
        pf = st.paragraph_format
        pf.line_spacing = 1.0
        pf.alignment = WD_ALIGN_PARAGRAPH.JUSTIFY
        pf.space_before, pf.space_after = Pt(3), Pt(12 if name == "Image Caption" else 4)
    style(doc, "Table Caption").paragraph_format.keep_with_next = True
    # upper panels of a multi-panel figure: centred, single-spaced, kept with the next panel
    pf = _get_style(doc, "Figure Panel").paragraph_format
    pf.alignment = WD_ALIGN_PARAGRAPH.CENTER
    pf.line_spacing, pf.first_line_indent = 1.0, Cm(0)
    pf.space_before, pf.space_after = Pt(0), Pt(6)
    pf.keep_with_next = True
    for name, size, bold in (("Title", 20, True), ("Subtitle", 14, False)):
        st = style(doc, name)
        _font(st.font, size=size, bold=bold, color=ACCENT, italic=False)
        _east_asian(st)
        st.paragraph_format.alignment = WD_ALIGN_PARAGRAPH.CENTER
    tp = _get_style(doc, "Title Page")
    _font(tp.font, size=13, color=RGBColor(0, 0, 0))
    _east_asian(tp)
    tp.paragraph_format.alignment = WD_ALIGN_PARAGRAPH.CENTER
    tp.paragraph_format.line_spacing = 1.5
    tt = _get_style(doc, "Report Title")
    _font(tt.font, size=22, bold=True, color=ACCENT)
    _east_asian(tt)
    tt.paragraph_format.alignment = WD_ALIGN_PARAGRAPH.CENTER
    tt.paragraph_format.space_before, tt.paragraph_format.space_after = Pt(120), Pt(24)
    tt.paragraph_format.line_spacing = 1.2
    for st in doc.styles:
        rpr = st.element.find(qn("w:rPr"))
        fonts = rpr.find(qn("w:rFonts")) if rpr is not None else None
        if fonts is not None and any(fonts.get(qn(a)) not in (None, FONT)
                                     for a in ("w:ascii", "w:hAnsi", "w:cs", "w:eastAsia")):
            _east_asian(st)
    for name in ("Hyperlink",):
        try:
            style(doc, name).font.color.rgb = ACCENT
        except KeyError:
            pass
    sec = doc.sections[0]
    sec.orientation = WD_ORIENT.PORTRAIT
    sec.page_width, sec.page_height = Cm(21.0), Cm(29.7)
    for side in ("left_margin", "right_margin", "top_margin", "bottom_margin"):
        setattr(sec, side, Cm(2.5))
    fp = sec.footer.paragraphs[0] if sec.footer.paragraphs else sec.footer.add_paragraph()
    fp.alignment = WD_ALIGN_PARAGRAPH.CENTER
    _field_run(fp, "PAGE")
    for r in fp.runs:
        r.font.name, r.font.size = FONT, Pt(10)
    doc.save(str(path))
    return path


def _shade(cell, fill: str):
    tcpr = cell._tc.get_or_add_tcPr()
    shd = OxmlElement("w:shd")
    shd.set(qn("w:val"), "clear")
    shd.set(qn("w:color"), "auto")
    shd.set(qn("w:fill"), fill)
    tcpr.append(shd)


def _borders(table):
    tblpr = table._tbl.tblPr
    b = OxmlElement("w:tblBorders")
    for edge in ("top", "left", "bottom", "right", "insideH", "insideV"):
        e = OxmlElement(f"w:{edge}")
        e.set(qn("w:val"), "single")
        e.set(qn("w:sz"), "4")
        e.set(qn("w:color"), BORDER)
        b.append(e)
    for old in tblpr.findall(qn("w:tblBorders")):
        tblpr.remove(old)
    tblpr.append(b)
    w = tblpr.find(qn("w:tblW"))
    if w is None:
        w = OxmlElement("w:tblW")
        tblpr.append(w)
    w.set(qn("w:type"), "pct")
    w.set(qn("w:w"), "5000")


def style_docx(path: Path) -> None:
    doc = Document(str(path))
    for t in doc.tables:
        _borders(t)
        for i, row in enumerate(t.rows):
            for cell in row.cells:
                if i == 0:
                    _shade(cell, HEADER_FILL)
                for p in cell.paragraphs:
                    p.paragraph_format.alignment = WD_ALIGN_PARAGRAPH.LEFT
                    p.paragraph_format.line_spacing = 1.0
                    p.paragraph_format.space_after = Pt(0)
                    for r in p.runs:
                        r.font.size = Pt(TABLE_PT)
                        if i == 0:
                            r.font.bold = True
    for t in doc.tables:
        nxt = t._tbl.getnext()
        if nxt is not None and nxt.tag == qn("w:p"):
            from docx.text.paragraph import Paragraph
            Paragraph(nxt, t._parent).paragraph_format.space_before = Pt(10)
    for p in doc.paragraphs:
        for r in p.runs:
            if "[PLACEHOLDER" in r.text:
                r.font.highlight_color = WD_COLOR_INDEX.YELLOW
    for p in doc.paragraphs:
        if p.style.name == "Image Caption":
            p.paragraph_format.alignment = WD_ALIGN_PARAGRAPH.JUSTIFY
    doc.save(str(path))
