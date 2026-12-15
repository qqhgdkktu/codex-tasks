"""Create the Russian companion. Requires pandoc and python-docx 1.2.0."""

import subprocess
from datetime import UTC, datetime
from pathlib import Path
from tempfile import TemporaryDirectory
from zipfile import ZIP_DEFLATED, ZipFile

from docx import Document
from docx.enum.style import WD_STYLE_TYPE
from docx.enum.table import WD_CELL_VERTICAL_ALIGNMENT, WD_TABLE_ALIGNMENT
from docx.enum.text import WD_ALIGN_PARAGRAPH as Align
from docx.enum.text import WD_TAB_ALIGNMENT
from docx.oxml import OxmlElement
from docx.oxml.ns import qn
from docx.shared import Mm, Pt, RGBColor
from lxml import etree as ET

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / "reports" / "dicke-blocks.docx"
FONT = "Times New Roman"
NAVY = "1B405B"
AUTHOR = "Mikita Aharodni"


def tag(name, **atts):
    el = OxmlElement("w:" + name)
    for k, v in atts.items():
        el.set(qn("w:" + k), str(v))
    return el


def set_style(doc, name, size, bold=False, color="111111"):
    s = (
        doc.styles[name]
        if name in doc.styles
        else doc.styles.add_style(name, WD_STYLE_TYPE.PARAGRAPH)
    )
    s.font.name = FONT
    s.font.size = Pt(size)
    s.font.bold = bold
    s.font.italic = False
    s.font.color.rgb = RGBColor.from_string(color)
    for f in s.element.xpath("./w:rPr/w:rFonts"):
        for k in list(f.attrib):
            if "theme" in k.lower():
                del f.attrib[k]
        for k in ["ascii", "hAnsi", "eastAsia", "cs"]:
            f.set(qn("w:" + k), FONT)
    for x in s.element.xpath(
        "./w:pPr/w:pBdr|./w:rPr/w:spacing|./w:rPr/w:caps|./w:rPr/w:smallCaps"
    ):
        x.getparent().remove(x)
    f = s.paragraph_format
    f.first_line_indent = Mm(0)
    f.line_spacing = 1.02
    f.space_before = Pt(0)
    f.space_after = Pt(4.5 if size >= 11 else 1)
    f.widow_control = True
    return s


def layout(doc):
    sec = doc.sections[0]
    sec.page_width, sec.page_height = Mm(210), Mm(297)
    sec.left_margin = sec.right_margin = Mm(25)
    sec.top_margin, sec.bottom_margin = Mm(21), Mm(26)
    sec.header_distance, sec.footer_distance = Mm(10), Mm(13)
    sec.different_first_page_header_footer = True
    for name in ("Normal", "First Paragraph", "Body Text"):
        set_style(doc, name, 11)
    for name in ("Footnote Text", "Footnote Block Text", "Header", "Footer"):
        set_style(doc, name, 9.5, False, NAVY if name == "Header" else "20252A")
    for name, size in [("Title", 17), ("Heading 1", 14), ("Heading 2", 12)]:
        s = set_style(doc, name, size, True, NAVY)
        s.paragraph_format.keep_with_next = True
        s.paragraph_format.keep_together = True
    set_style(doc, "Data", 10)
    p = sec.header.paragraphs[0]
    p.style = "Header"
    p.paragraph_format.tab_stops.clear_all()
    p.paragraph_format.tab_stops.add_tab_stop(Mm(160), WD_TAB_ALIGNMENT.RIGHT)
    p.add_run("Длины блоков для состояний Дикке\t" + AUTHOR)
    line = tag("pBdr")
    line.append(tag("bottom", val="single", sz=5, space=3, color="9FB2BE"))
    p._p.get_or_add_pPr().append(line)
    for footer in (sec.footer, sec.first_page_footer):
        p = footer.paragraphs[0]
        p.style = "Footer"
        p.alignment = Align.CENTER
        p._p.append(tag("fldSimple", instr="PAGE"))
    for i, p in enumerate(doc.paragraphs):
        f = p.paragraph_format
        h = p.style.name
        if i == 0:
            p.style = "Title"
            p.alignment = Align.CENTER
            f.space_after = Pt(6)
        elif i < 3:
            p.style = "Normal"
            p.alignment = Align.CENTER
            f.keep_with_next = True
            f.space_after = Pt(3 if i == 1 else 10)
            for run in p.runs:
                run.font.size = Pt(12 if i == 1 else 10)
                run.font.color.rgb = RGBColor.from_string(NAVY)
        elif h.startswith("Heading"):
            p.style = "Heading 1" if h == "Heading 2" else "Heading 2"
            new = i in {11, 23, 35, 51, 64, 75, 82, 100, 111}
            f.page_break_before = new
            f.space_before = Pt(0 if new or i in {24, 83} else 6)
            f.space_after = Pt(6)
        else:
            p.style = "Normal"
            p.alignment = Align.JUSTIFY
            if i < 82 or i >= 111:
                f.line_spacing = 1.12
                f.space_after = Pt(6)
            if i in (10,66,79,102):
                f.space_before = Pt(4)
            if p._p.xpath("./m:oMathPara"):
                p.alignment = Align.CENTER
                f.keep_together = True
                f.space_after = Pt(5)
                f.space_before = Pt(0)
            if i in {10, 22, 34, 50, 63, 74, 81, 99, 110, 120}:
                f.space_after = Pt(0)
    widths = [
        [25, 19, 10, 26, 25, 25, 30],
        [16, 25, 38, 31, 26, 24],
        [35, 30, 13, 43, 39],
        [33, 16, 12, 26, 11, 62],
    ]
    for table, cols in zip(doc.tables, widths, strict=True):
        table.style = None
        table.autofit = False
        table.alignment = WD_TABLE_ALIGNMENT.CENTER
        pr = table._tbl.tblPr
        for b in pr.xpath("./w:tblBorders|./w:tblCellMar"):
            pr.remove(b)
        borders = tag("tblBorders")
        for side in ("top", "left", "bottom", "right", "insideH", "insideV"):
            borders.append(tag(side, val="single", sz=4, color="CDD8DF"))
        pr.append(borders)
        mar = tag("tblCellMar")
        for side in ("top", "left", "bottom", "right"):
            mar.append(tag(side, w=42 if side in ("left", "right") else 48, type="dxa"))
        pr.append(mar)
        for col, width in zip(table.columns, cols, strict=True):
            col.width = Mm(width)
        for j, row in enumerate(table.rows):
            tr = row._tr.get_or_add_trPr()
            tr.append(tag("cantSplit"))
            if not j:
                tr.append(tag("tblHeader"))
            for k, cell in enumerate(row.cells):
                cell.width = Mm(cols[k])
                cell.vertical_alignment = WD_CELL_VERTICAL_ALIGNMENT.CENTER
                tc = cell._tc.get_or_add_tcPr()
                for b in tc.xpath("./w:tcBorders|./w:shd"):
                    tc.remove(b)
                tc.append(
                    tag(
                        "shd",
                        fill="DDE9EF"
                        if j == 0
                        else ("F3F7F9" if j % 2 == 0 else "FFFFFF"),
                    )
                )
                for p in cell.paragraphs:
                    p.style = "Data"
                    p.alignment = Align.RIGHT
                    if k == 0 and cols[0] > 20:
                        p.alignment = Align.LEFT
                    f = p.paragraph_format
                    f.space_after = f.space_before = Pt(0)
                    f.keep_with_next = j < len(table.rows) - 1
                    for r in p.runs:
                        r.font.size = Pt(10)
                        if j == 0:
                            r.bold = True
                            r.font.color.rgb = RGBColor.from_string(NAVY)
    props = doc.core_properties
    props.title = doc.paragraphs[0].text
    props.author = AUTHOR
    props.last_modified_by = AUTHOR
    props.subject = "Когерентная информация и явная достаточная длина блока"
    props.keywords = "Dicke, quantum capacity, depolarizing channel"
    props.created = props.modified = datetime(2026, 12, 15, 12, tzinfo=UTC)
    props.comments = ""


def finish(src):
    # Keep equation glyphs in the Office Math font and set the text language.
    with ZipFile(src) as z, ZipFile(OUT, "w", compression=ZIP_DEFLATED) as out:
        for name in z.namelist():
            data = z.read(name)
            if name in ("word/styles.xml", "word/document.xml", "word/footnotes.xml"):
                root = ET.fromstring(data)
                for el in root.iter(qn("w:lang")):
                    el.set(qn("w:val"), "ru-RU")
                for el in root.iter(qn("m:r")):
                    rp = el.find(qn("w:rPr"))
                    if rp is None:
                        rp = tag("rPr")
                        el.insert(1 if el.find(qn("m:rPr")) is not None else 0, rp)
                    for x in list(rp):
                        if x.tag in (qn("w:sz"), qn("w:rFonts")):
                            rp.remove(x)
                    rp.insert(
                        0, tag("rFonts", ascii="Cambria Math", hAnsi="Cambria Math")
                    )
                    size = (
                        20
                        if any(a.tag == qn("w:tc") for a in el.iterancestors())
                        else 22
                    )
                    rp.append(tag("sz", val=size))
                data = ET.tostring(
                    root, encoding="UTF-8", xml_declaration=True, standalone=True
                )
            out.writestr(name, data)


def main():
    OUT.parent.mkdir(exist_ok=True)
    with TemporaryDirectory() as d:
        path = Path(d) / "base.docx"
        subprocess.run(
            [
                "pandoc",
                "--fail-if-warnings",
                "-f",
                "markdown+tex_math_dollars+footnotes",
                "-t",
                "docx",
                "-o",
                str(path),
                str(ROOT / "paper/dicke-ru.md"),
            ],
            check=True,
        )
        doc = Document(path)
        layout(doc)
        styled = Path(d) / "styled.docx"
        doc.save(styled)
        finish(styled)
    print(OUT.name)


if __name__ == "__main__":
    main()
