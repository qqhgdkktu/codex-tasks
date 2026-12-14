"""Editable Russian companion. Run with Python 3 and python-docx 1.2 in this folder."""

import re
from pathlib import Path
from types import SimpleNamespace

from docx import Document
from docx.enum.text import WD_ALIGN_PARAGRAPH as Align
from docx.enum.text import WD_TAB_ALIGNMENT
from docx.opc.constants import CONTENT_TYPE as CT
from docx.opc.constants import RELATIONSHIP_TYPE as RT
from docx.opc.packuri import PackURI
from docx.opc.part import XmlPart
from docx.oxml import OxmlElement
from docx.oxml.ns import qn
from docx.shared import Mm, Pt, RGBColor
from docx.text.paragraph import Paragraph

out = Path(__file__).with_name("Mixed-RU.docx")
doc = Document()
sec = doc.sections[0]
sec.page_width = Mm(210)
sec.page_height = Mm(297)
sec.left_margin = sec.right_margin = Mm(25)
sec.top_margin = Mm(23)
sec.bottom_margin = Mm(25)
sec.header_distance = Mm(13)
sec.footer_distance = Mm(13)
sec.different_first_page_header_footer = True
ink = "1B405B"
name = "Mikita Aharodni"
doc.core_properties.author = name
doc.core_properties.last_modified_by = name
doc.core_properties.title = "Спуск уровня 8 для S3457"
doc.core_properties.subject = "Рациональные диофантовы семёрки"
doc.core_properties.keywords = "S3457, диофантова семёрка, D(1), спуск"
doc.core_properties.comments = ""
font = "Times New Roman"
for typ in ["Normal", "Title", "Heading 1", "Header", "Footer"]:
    sty = doc.styles[typ]
    sty.font.name = font
    sty.font.size = Pt(11)
    sty.font.color.rgb = RGBColor.from_string("000000")
    rpr = sty.element.get_or_add_rPr()
    f = rpr.rFonts
    for attr in list(f.attrib):
        if "theme" in attr.lower():
            del f.attrib[attr]
    for s in ["ascii", "hAnsi", "cs", "eastAsia"]:
        f.set(qn("w:" + s), font)
    sty.paragraph_format.line_spacing = Pt(13.55)
    sty.paragraph_format.space_before = Pt(0)
    sty.paragraph_format.space_after = Pt(5)
    for bd in sty.element.findall(".//" + qn("w:pBdr")):
        bd.getparent().remove(bd)


def el(tag, **attrs):
    o = OxmlElement("w:" + tag)
    for k, v in attrs.items():
        o.set(qn("w:" + k), str(v))
    return o


def border(p, edges, width=6, color=ink, gap=4):
    b = el("pBdr")
    for edge in edges:
        b.append(el(edge, val="single", sz=width, space=gap, color=color))
    p._p.get_or_add_pPr().append(b)


def run(p, v, bold=False, italic=False, size=11, clr="000000", super=False):
    a = p.add_run(v)
    a.font.name = font
    a.font.size = Pt(size)
    a.bold = bold
    a.italic = italic
    a.font.color.rgb = RGBColor.from_string(clr)
    if super:
        a.font.superscript = True
    return a


def put(p, t, sz=11):
    for tok in re.split(r"(\*\*.*?\*\*|\^\d+)", t):
        if tok:
            run(
                p,
                tok[2:-2] if tok.startswith("**") else tok.lstrip("^"),
                bold=tok.startswith("**"),
                size=sz,
                super=tok.startswith("^"),
            )
    return p


def para(t):
    p = doc.add_paragraph()
    p.alignment = Align.JUSTIFY
    return put(p, t)


def line(t, sz=12, b=False, i=False):
    p = doc.add_paragraph()
    p.paragraph_format.line_spacing = Pt(sz + 3)
    run(p, t, b, i, sz)
    return p


def heading(t, start=False):
    p = doc.add_paragraph(style="Heading 1")
    if start:
        p.paragraph_format.page_break_before = True
    p.paragraph_format.space_before = Pt(0 if start else 8)
    p.paragraph_format.space_after = Pt(6)
    p.paragraph_format.line_spacing = Pt(17)
    run(p, t, True, size=14)
    return p


def table(rows, widths):
    t = doc.add_table(rows=0, cols=len(widths))
    t.autofit = False
    for j, w in enumerate(widths):
        t.columns[j].width = Mm(w)
    for i, vals in enumerate(rows):
        row = t.add_row()
        if not i:
            row._tr.get_or_add_trPr().append(el("tblHeader"))
        for j, s in enumerate(vals):
            c = row.cells[j]
            c.width = Mm(widths[j])
            p = c.paragraphs[0]
            p.alignment = Align.CENTER if j else Align.LEFT
            p.paragraph_format.space_before = Pt(1.7)
            p.paragraph_format.space_after = Pt(1.7)
            put(p, "**" + s + "**" if not i else s, 10.5)
            tp = c._tc.get_or_add_tcPr()
            rules = el("tcBorders")
            if not i:
                rules.append(el("top", val="single", sz=7, color="333333"))
            if not i or i + 1 == len(rows):
                rules.append(el("bottom", val="single", sz=6, color="333333"))
            tp.append(rules)
    return t


head = sec.header.paragraphs[0]
head.style = "Normal"
head.paragraph_format.tab_stops.add_tab_stop(Mm(160), WD_TAB_ALIGNMENT.RIGHT)
run(head, "Спуск уровня 8 для S3457", size=10, clr=ink)
run(head, "\t" + name, size=10)
border(head, ["bottom"], 4, "333333", 3)
for ft in [sec.footer, sec.first_page_footer]:
    p = ft.paragraphs[0]
    p.alignment = Align.CENTER
    p._p.append(el("fldSimple", instr="PAGE"))

notes = el("footnotes")
np = XmlPart(PackURI("/word/footnotes.xml"), CT.WML_FOOTNOTES, notes, doc.part.package)
doc.part.relate_to(np, RT.FOOTNOTES)
for ii, tag in [(-1, "separator"), (0, "continuationSeparator")]:
    nn = el("footnote", id=ii, type=tag)
    pp = el("p")
    rr = el("r")
    rr.append(el(tag))
    pp.append(rr)
    nn.append(pp)
    notes.append(nn)


def note(p, author, title, link, tail):
    no = len(notes) - 1
    r = run(p, "", super=True, size=9)
    r._r.append(el("footnoteReference", id=no))
    n = el("footnote", id=no)
    notes.append(n)
    pp = el("p")
    n.append(pp)
    t = Paragraph(pp, SimpleNamespace(part=np))
    t.paragraph_format.space_after = Pt(1.5)
    t.paragraph_format.line_spacing = Pt(11.5)
    run(t, "", super=True, size=9)._r.append(el("footnoteRef"))
    run(t, " " + author + ", ", size=9.5)
    a = el("hyperlink")
    a.set(qn("r:id"), np.relate_to(link, RT.HYPERLINK, is_external=True))
    a.append(run(t, title, italic=True, size=9.5, clr=ink)._r)
    pp.append(a)
    run(t, tail, size=9.5)


title = doc.add_paragraph(style="Title")
title.paragraph_format.line_spacing = Pt(21)
title.paragraph_format.space_after = Pt(7)
border(title, ["top"], 7, ink, 10)
run(
    title,
    "Спуск уровня 8 на якобиане кривой рода 2\nдля диофантовой шестёрки S3457",
    True,
    size=17,
)
line("Смешанное спаривание Касселса — Тейта и вопрос о ранге")
line(name, b=True)
line("14 декабря 2026 года  •  Записка для научного обсуждения", i=True)
base = "https://github.com/qqhgdkktu/mathematical-proofs/blob/"
old = base + "8fe1a9a64f17b950d11f5c7657236f40f24edec1/tasks/diophantine-septuple/"
new = base + "research/tasks/diophantine-septuple/mixed3457/"
para(
    "**Аннотация.** Для шестёрки S3457 вычислено спаривание, которое могло бы установить ранг один и исключить седьмое число. Спаривание оказалось нулевым. Из расчёта следует, что группа Сельмера уровня 8 имеет 8192 элемента. Вопрос о седьмом числе остаётся открытым."
)
heading("1. Как возникает задача о ранге")
q = para(
    "У рациональной диофантовой шестёрки произведение любых двух различных членов плюс единица есть рациональный квадрат. Чтобы получить семёрку, нужно найти ещё одно ненулевое рациональное число x, отличное от шести данных и удовлетворяющее шести новым условиям. Знаки произвольны, квадрат может равняться нулю."
)
note(
    q,
    "Andrej Dujella",
    "Open problems on Diophantine m-tuples and elliptic curves",
    "https://dujella.github.io/pdf/open2.pdf#page=9",
    ", задача 3.2, с. 9.",
)
q = para(
    "Пусть T — шестёрка S3457. Перемножив шесть выражений вида 1 + tx по всем t из T, получим квадрат. Это необходимое условие задаёт кривую рода 2. Обозначим её якобиан через J. На нём уже известен рациональный класс бесконечного порядка. Если седьмое число существует, появится ещё одно независимое направление в пространстве 83-адических логарифмов."
)
note(
    q,
    name,
    "Torsion and elliptic orbits for the rational Diophantine sextuple S3457",
    old + "torsion3457/orbits.pdf",
    ", 2026, разд. 9–10.",
)
para(
    "Итак, ранг один исключил бы продолжение этой шестёрки. Обратного вывода нет. Даже обнаружение второго независимого класса само по себе не даёт шести квадратов."
)
heading("2. Что удалось вычислить")
q = para(
    "В предыдущей работе две остаточные составляющие группы Сельмера уровня 2 удалось поднять до уровня 4. Обозначим их образы в группе Шафаревича — Тейта через e₁ и e₂. Возьмём любой класс a, для которого 2a = e₂. Теперь можно вычислить спаривание c этого класса с e₁."
)
note(
    q,
    name,
    "A divisibility condition on the Jacobian of a rational Diophantine sextuple",
    old + "rank3457/descent.pdf",
    ", 2026, теорема 3 и формула (13).",
)


def mathline(parts, box=False):
    p = doc.add_paragraph()
    p.alignment = Align.CENTER
    p.paragraph_format.space_before = Pt(7)
    p.paragraph_format.space_after = Pt(12)
    p.paragraph_format.line_spacing = Pt(20)
    if box:
        border(p, ["top", "left", "bottom", "right"], 5, "333333", 4)
    eq = OxmlElement("m:oMath")

    def add(parent, s):
        rr = OxmlElement("m:r")
        txt = OxmlElement("m:t")
        txt.set(qn("xml:space"), "preserve")
        txt.text = s
        rr.append(txt)
        parent.append(rr)

    for it in parts:
        if isinstance(it, str):
            add(eq, it)
            continue
        op, u, v = it
        so = OxmlElement("m:s" + op)
        for tag, text in [("e", u), (op.lower(), v)]:
            k = OxmlElement("m:" + tag)
            add(k, text)
            so.append(k)
        eq.append(so)
    p._p.append(eq)


mathline(
    [
        "c = 0,      ",
        ("Sub", "Sel", "8"),
        "(J) ≅ ",
        ("Sup", "(ℤ/8)", "3"),
        " ⊕ ",
        ("Sup", "(ℤ/2)", "4"),
        ".       (1)",
    ],
    True,
)
para(
    "В формуле (1) три циклические группы порядка восемь и четыре группы порядка два. Их произведение даёт 8192. Это число элементов вспомогательной группы. Оно не подсчитывает рациональные точки и возможные продолжения шестёрки."
)
heading("3. Откуда берётся нулевой ответ", True)
q = para(
    "Расчёт использует две квадратичные модели одного и того же пространства с действием J. В каждой модели нужны четыре функции. Сначала строится переход между моделями. Он позволяет вычислять все восемь функций в одной и той же локальной точке. Независимый выбор исходных точек мог бы изменить отдельные знаки."
)
note(
    q,
    name,
    "An eight-descent on the genus-two Jacobian of S3457",
    new + "mixed.pdf",
    ", 2026, разд. 2–8, формулы (9), (13)–(15).",
)
para(
    "Из значений функций получаются знаки, равные плюс или минус единице. Учитывается вещественное место, отдельно простое число 2, ещё 75 нечётных простых и вклад всех остальных мест. Для последнего вклада достаточно конечного списка благодаря формуле (14) английского текста."
)
table(
    [
        ["Группа мест", "Отрицательные произведения", "Общий знак"],
        ["Вещественное место", "0", "+1"],
        ["Над 2", "1", "−1"],
        ["75 нечётных простых", "32", "+1"],
        ["Остальные места", "154 + 145", "−1"],
    ],
    [62, 66, 32],
)
para(
    "В первых трёх строках знаки сгруппированы по рациональным местам. В последней строке произведения считаются для каждой функции и каждого простого отдельно. Два отрицательных итоговых знака взаимно сокращаются. Глобальный знак равен +1, то есть c = 0."
)
heading("4. Почему задача остаётся открытой")
q = para(
    "Группа Сельмера одновременно отражает рациональные классы и препятствия к их существованию. При ранге один у группы Шафаревича — Тейта было бы 64 элемента, которые обращаются в ноль при умножении на восемь. При ранге два таких элементов было бы восемь, при ранге три — один. Результат (1) сам по себе допускает все три варианта."
)
note(
    q,
    "B. Poonen and M. Stoll",
    "The Cassels–Tate pairing on polarized abelian varieties",
    "https://arxiv.org/abs/math/9911267",
    ", Annals of Mathematics 150 (1999), 1109–1149. Вывод для S3457 приведён в разд. 9 английского текста.",
)
para(
    "У полной кривой рода 49 известно 48 независимых направлений. Для существования седьмого числа необходимо 49. Остаётся проверить, даёт ли J второе направление. Одним из следующих тестов служит спаривание класса b, удовлетворяющего 4b = e₂, с классом e₁. Ненулевое значение установило бы ранг один. Это спаривание ещё не вычислено."
)
heading("5. Границы проверки")
para(
    "Вычисления повторены в SageMath. Знаки над 2 сверены с PARI. Lean проверяет отдельные тождества и численные следствия. Геометрическая часть и весь спуск в Lean не формализованы. Для исследования, подготовки текста и отдельной проверки применялись средства ИИ. Внешнего рецензирования работа не проходила."
)
doc.save(out)
