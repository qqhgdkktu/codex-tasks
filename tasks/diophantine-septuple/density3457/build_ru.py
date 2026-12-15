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

out = Path(__file__).with_name("Density-RU.docx")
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
doc.core_properties.title = "Простые делители знаменателя для семейства Vₙ"
doc.core_properties.subject = "Рациональные диофантовы семёрки"
doc.core_properties.keywords = "S3457, диофантова семёрка, D(1), знаменатели, квадратные классы"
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
run(head, "Простые делители знаменателя для семейства Vₙ", size=10, clr=ink)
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

title = doc.add_paragraph(style="Title")
title.paragraph_format.line_spacing = Pt(21)
title.paragraph_format.space_after = Pt(7)
border(title, ["top"], 7, ink, 10)
run(title, "Простые делители знаменателя в семействе\nрациональных диофантовых шестёрок", True, size=17)
line("Независимость квадратных классов и ограничения для S3457")
line(name, b=True)
line("15 декабря 2026 года  •  Записка для научного обсуждения", i=True)
base = "https://github.com/qqhgdkktu/mathematical-proofs/blob/05309d80cf203eaff10721c943c55404d22aca4f/tasks/diophantine-septuple/"
para("**Аннотация.** Для каждой шестёрки исследуемого семейства найдена точная плотность простых чисел, которые могут делить знаменатель локального продолжения. Доказательство охватывает все допустимые индексы без ограничения высоты. Для рационального продолжения знаменатель должен быть полным квадратом. В случае S3457 каждый его простой делитель не меньше 47 947. Существование продолжения остаётся открытым вопросом.")
heading("1. Условие на знаменатель")
p=para("Пусть T состоит из шести различных ненулевых рациональных чисел и для каждой пары произведение плюс единица есть квадрат. Ищется седьмое число x = N/d вне T, отличное от нуля, для которого 1 + ax есть квадрат при каждом a из T. Дробь несократима, d положительно. Знаки произвольны, квадрат нуля допускается.")
note(p,"Andrej Dujella","Open problems on Diophantine m-tuples and elliptic curves","https://dujella.github.io/pdf/open2.pdf#page=9",", задача 3.2, с. 9.")
p=para("Пусть нечётное простое p не делит ни числителей, ни знаменателей шести чисел. Если p делит d, отношение (1 + ax)/(1 + bx) даёт по модулю p квадрат a/b. Тем самым все шесть чисел должны одновременно быть квадратичными вычетами либо одновременно невычетами. Это необходимое условие использовала Синна Дэвис.")
note(p,"Cinna Davis","Forcing primes for a seventh rational Diophantine entry","https://github.com/1337isnot1337/solved-conjectures/tree/c66ed1ca156a43e4305d33e5a704882df877987e/research/diophantine-septuple-forcing-primes",", 14 декабря 2026 г., §§ 3–4.")
para("Обратно, если все отношения a/b являются квадратами по модулю p, можно взять x = 1/(bp²). Тогда p²(1 + ax) = p² + a/b есть квадрат в поле p-адических чисел. Обозначим через P(T) множество простых, прошедших этот тест.")
mathline(["плотность P(", ("Sub","V","n"), ") = 1/32,     n нечётно,   |n| ≥ 3.       (1)"], True)
para("В формуле (1) фиксирована одна шестёрка. Среди простых чисел до растущей границы доля прошедших тест стремится к 3,125 %. При смене простого локальное решение x можно выбирать заново. Для диофантовой семёрки нужно одно рациональное x, удовлетворяющее всем шести уравнениям. Например, для S3457 простое число 181 проходит этот локальный тест. В разделе 5 показано, почему оно всё же не может делить знаменатель рационального решения.")

heading("2. Почему исключений по индексу нет", True)
p=para("В каждую шестёрку Vₙ входят три постоянных числа −55/36, −27/20, 5/9. Остальные три равны X(nP + jS)/1485 при j = 0, 1, 2. Здесь X обозначает абсциссу точки на кривой")
mathline(["Y² = (X + 2673)(X − 972)(X − 1100).       (2)"])
p=para("Точка P = (0, 53460) имеет бесконечный порядок, а S = (1296, 15876) имеет порядок три. Индекс n = 5 даёт шестёрку S3457. Нули и совпадения исключаются условием |n| ≥ 3 и бесконечным порядком P.")
note(p,"Mikita Aharodni","Local and global obstructions to extending rational Diophantine sextuples",base+"unbounded/extensions.pdf",", § 4, лемма 2 и построение семейства.")
p=para("Два ненулевых рациональных числа принадлежат одному квадратному классу, когда их отношение есть квадрат. Делим элементы шестёрки на 5/9. От постоянных чисел остаются классы −11 и −3. Докажем, что три переменных отношения увеличивают число независимых классов с двух до пяти. Тогда поле, полученное присоединением квадратных корней из отношений, имеет степень 2⁵ = 32. По теореме Чеботарёва плотность вполне разлагающихся простых равна 1/32.")
note(p,"Andrew V. Sutherland","Number Theory I, Lecture 28","https://math.mit.edu/classes/18.785/2018fa/LectureNotes28.pdf",", MIT, 2018, с. 6–8.")
para("**Одиннадцать случаев.** Возможная зависимость выделяет одно, два или три переменных отношения. Их произведение должно стать квадратом после умножения на одно из чисел 1, −3, −11, 33. Циклическая перестановка оставляет 12 случаев. В 11 из них зависимость дала бы точку с ненулевой ординатой на одной из 11 вспомогательных эллиптических кривых. У каждой ранг равен нулю, а все конечные рациональные точки имеют нулевую ординату.")
para("**Последний случай.** Остаётся возможная квадратная абсцисса X(nP + jS). После выбора знака так, чтобы n ≡ 1 по модулю 4, остаётся 3780 пар значений n по модулю 5040 и j по модулю 3. Проверки в 14 конечных полях оставляют одну пару. Она требует n ≡ 1 по модулю 5040 и j = 0, что всё ещё допускает бесконечно много значений n.")
para("Эта пара позволяет согласованно выбрать знаки трёх корней в пяти локальных полях. Полученное уравнение над полем с √22 требует точки с ненулевой абсциссой на кривой")
mathline(["y² = x³ + (10√22 − 55)x² + (100√22 − 475)x.        (3)"])
para("Два спуска по изогениям дают ранг ноль. Проверка кручения оставляет лишь точку на бесконечности и (0, 0). Противоречие завершает доказательство. Формулы переходов и сертификаты спуска приведены в §§ 3–5 английского препринта.")

heading("3. Если зафиксировать простое число", True)
para("Пусть p ≥ 13 и три постоянных числа имеют одинаковый квадратичный характер. Обозначим через r порядок точки 2P по модулю p. Среди нечётных индексов по модулю 2r считаем число Nₚ классов, где каждое конечное ненулевое значение X(nP + jS)/825 является квадратом. Нули и полюса в этом тесте пропускаются.")
mathline(["|", ("Sub","N","p"), " − η − r/8| ≤ 3√p.       (4)"])
para("Если −2 и 13 являются ненулевыми квадратами по модулю p, то η равно числу общих точек у подгрупп, порождённых 2P и S. Иначе η = 0. Оценка следует из границы Вейля для семи сумм квадратичных характеров. При малом r она может быть слабее очевидной оценки от нуля до r.")
table([["Простое p","Порядок r","Прошло Nₚ","Поправка η"],["181","51","15","0"],["859","105","15","3"],["1609","17","3","1"],["100237","25101","3123","0"]],[39,42,39,40])
para("Например, при p = 181 возможны лишь остатки 0, ±5, ±7 по модулю 17. Поэтому 181 исключается из знаменателя для V₄₃ и V₇₁. Индекс 5 этот тест проходит.")
para("**Уточнение для нулей.** Если одно из трёх значений обращается в ноль по модулю p, оно должно обращаться в ноль и по модулю p². Иначе в одном из уравнений возникнет нечётная отрицательная оценка. Этого уточнения вместе с предыдущим тестом достаточно для локальной разрешимости при отрицательной оценке x. Например, при p = 859 проверка оставляет 7737 из 90 195 нечётных классов по модулю 180 390.")
heading("4. Что дополнительно исключено для S3457")
para("Из шести исходных чисел можно составить 64 произведения по подмножествам, включая пустое. Если разрешить любой знак, получится 128 различных квадратных классов. Ни в одном из них седьмого числа быть не может. Если седьмое число всё же существует, оно вместе с исходными шестью числами и −1 даёт восемь независимых квадратных классов.")
para("Доказательство использует 19 троек коэффициентов. Для каждого класса выбрана тройка, на кривой которой искомое число дало бы точку бесконечного порядка. Отдельный расчёт по символам Гильберта и повторный расчёт в PARI дали ранг ноль во всех 128 случаях. За пределами проверенного множества остаётся бесконечно много классов.")
heading("5. Ограничения на рациональное продолжение", True)
p=para("В предыдущей работе доказано, что число, совместимое с тремя постоянными членами, имеет вид X(mP + jS)/1485 при нечётном m. Теперь требуем совместимости со всеми шестью числами. Проверки по модулям 103, 199, 13 и 23 оставляют j = 0 и m ≡ ±1 по модулю 12.")
note(p,"Mikita Aharodni","Local and global obstructions to extending rational Diophantine sextuples",base+"unbounded/extensions.pdf",", §§ 4–5.")
para("**Теорема.** Знаменатель d любого рационального продолжения Vₙ есть полный квадрат. Все простые делители d не меньше 3853. Для S3457 каждый из них не меньше 47 947.")
para("Из сравнения для m следует, что 2, 3 и 5 не делят знаменатель X(mP)/1485. Условия для постоянных членов исключают 7 и 11. Для остальных простых чётность показателя в d следует из уравнения для 5/9. Если p делит d, точка mP при приведении по модулю p переходит в точку на бесконечности. Значит, порядок P делит m и взаимно прост с 12. В частности, на кривой по модулю p должна существовать точка R, для которой 12R = P.")
para("Уже касательная в S даёт простой способ исключить некоторые p. Число 3 должно быть кубом по модулю p. При p = 181 получаем 3⁶⁰ ≡ 132 вместо единицы. Тем самым 181 исключён для рационального продолжения, хотя локально он допустим.")
para("Обозначим через Dₙ множество простых p ≥ 13, которые не делят числители и знаменатели членов Vₙ, проходят тест отношений и допускают решение 12R = P по модулю p. Теорема 5 английского препринта даёт")
mathline(["плотность ", ("Sub","D","n"), " ≤ 161/27648,     плотность ", ("Sub","D","5"), " = 301/55296.     (5)"], True)
para("В случае S3457 это около 0,544 %. Для точек, которые при умножении на 3 дают P, доля подходящих элементов группы Галуа равна 7/27. Для деления на 4 она равна 43/64. После первого теста эти условия независимы, поэтому получаем (1/32) · (7/27) · (43/64).")
para("Среди простых до 47 947 включительно, не делящих числители и знаменатели членов S3457, первый тест проходит 141 число. Деление на 12 оставляет 19. Полное сравнение для m из предыдущей работы оставляет только 47 947. Это число проходит необходимые условия. Рационального решения с таким делителем мы не получили.")
heading("6. Объём проверки")
para("Проверены 4485 шестёрок и 300 простых до 10 000, удовлетворяющих условиям раздела 3. В Lean 4.36.0 проверены 16 вспомогательных утверждений. Геометрия, спуски и аргументы о плотности опираются на письменные доказательства. При подготовке и проверке использовался ИИ. Внешнего научного рецензирования не было.")
doc.save(out)
