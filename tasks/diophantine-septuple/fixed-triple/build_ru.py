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

out = Path(__file__).with_name("Triple-RU.docx")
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
doc.core_properties.title = "Диофантовы семёрки с заданной тройкой"
doc.core_properties.subject = "Рациональные диофантовы семёрки"
doc.core_properties.keywords = "S3457, диофантова семёрка, D(1), гипотеза Бомбьери — Ланга, оценки высоты"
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


head = sec.header.paragraphs[0]
head.style = "Normal"
head.paragraph_format.tab_stops.add_tab_stop(Mm(160), WD_TAB_ALIGNMENT.RIGHT)
run(head, "Диофантовы семёрки с заданной тройкой", size=10, clr=ink)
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
run(title, "Рациональные диофантовы семёрки\nс заданной тройкой", True, size=17)
line("Нерегулярные пятёрки и нижняя оценка высоты для S3457")
line(name, b=True)
line("15 декабря 2026 года  •  Записка для научного обсуждения", i=True)
base = "https://github.com/qqhgdkktu/mathematical-proofs/blob/e3c60dd238b94ed91a4975b7cc0aa6d00c6a922b/tasks/diophantine-septuple/"
oai = "https://github.com/openai/math/blob/d8a83e95f2784780115951f4e26343f0de305676/preprints/"
para("**Аннотация.** Для каждой заданной тройки построена поверхность общего типа. Если её рациональные точки не плотны в топологии Зарисского, то эту тройку содержат лишь конечное число диофантовых семёрок. Отдельно, без гипотезы о плотности, усилены оценки числителя и знаменателя возможного седьмого числа для шестёрки S3457. Вопрос о её продолжимости остаётся открытым.")
heading("1. Условие конечности")
p=para("Диофантову семёрку образуют семь различных ненулевых рациональных чисел, для которых произведение любых двух различных членов плюс один есть квадрат рационального числа. Знаки произвольны, допускается квадрат нуля.")
note(p,"A. Dujella","Open problems on Diophantine m-tuples","https://dujella.github.io/pdf/open2.pdf#page=9",", задача 3.2.")
para("Фиксируем тройку T = {a, b, c} с таким же свойством. Пишем C = abc, s = a + b + c, Π = (1 + ab)(1 + bc)(1 + ca). Пятёрка T ∪ {d, e} называется регулярной, если выполнено равенство")
mathline(["(Cde + 2C + s − d − e)² = 4Π (1 + de).      (1)"])
para("Обозначим через I число нерегулярных пятёрок, а через S₇ число семёрок, содержащих T. Для поверхности X из раздела 2 доказаны следующие импликации.")
mathline(["X(ℚ) не плотно по Зарисскому   ⇒   I < ∞   ⇒   S₇ < ∞.    (2)"],True)
p=para("**Граница результата.** В первом условии требуется, чтобы все рациональные точки лежали в некотором собственном замкнутом алгебраическом подмножестве X. Это следует из теоремы C(i) декабрьского препринта OpenAI, если принять её как внешний результат. Здесь гипотеза указана явно. Даже при её выполнении неизвестны ни список исключений, ни общая граница для всех троек.")
note(p,"OpenAI","Vojta’s conjecture and strong Bombieri–Lang",oai+"Vojtas-conjecture-and-strong-Bombieri-Lang-December-11-2026/paper.pdf",", теорема C(i), декабрь 2026 г.")
para("Второй переход проще. При фиксированном d ≠ 1/C уравнение (1) имеет не более двух корней e. Чтобы дополнить тройку до семёрки, нужны три таких соседа для каждого из четырёх добавленных чисел. Следовательно, среди них есть нерегулярная пара. Исключительный случай d = 1/C рассматривается с помощью теоремы Фальтингса.")

heading("2. Геометрия пар", True)
p=para("У фиксированной четвёрки v₁, …, v₄ лишь конечное число продолжений. Четыре уравнения yᵢ² = 1 + vᵢt задают накрытие прямой степени 16. Независимость квадратных классов следует из четырёх различных нулей. Над каждым нулём и над бесконечностью индекс ветвления равен двум. Формула Римана — Гурвица даёт род 5, и применима теорема Фальтингса. Поэтому можно отбросить пары, содержащие один из конечного числа заранее заданных членов.")
note(p,"G. Faltings","Endlichkeitssätze für abelsche Varietäten über Zahlkörpern","https://doi.org/10.1007/BF01388432",", Invent. Math. 73 (1983), 349–366.")
para("Введём эллиптическую кривую E, на которой дополнительным числам d и e соответствуют точки A и B с абсциссами Cd и Ce. Наличие рациональных ординат следует из трёх условий квадратичности для каждого числа.")
mathline(["E ∶ y² = (x + ab)(x + bc)(x + ca),    P = (0, C).    (3)"])
para("Если исключить три корня правой части, то по обычному спуску степени два обе точки лежат в одном классе P + 2E(ℚ). Поэтому A ± B принадлежат 2E(ℚ). Условие на оставшуюся пару даёт двойное накрытие произведения E × E")
mathline(["w² = C² + x(A)x(B).     (4)"])
para("Кривая ветвления H получается из графика преобразования x ↦ −C²/x. Два квадратичных накрытия прямой имеют различные множества точек ветвления. Если Π ≠ 0, эти множества не пересекаются и H гладкая рода 5. Если ab = −1, есть два общих значения, и на H возникают два обыкновенных узла. Её нормализация имеет род 3.")
para("Пусть L — сумма двух координатных осей с началом в нуле группы E. Дивизор H линейно эквивалентен 2L. В узловом случае раздуваем на основании оба узла. Канонический дивизор гладкого двойного накрытия X равен прообразу L, поскольку вклады исключительных кривых сокращаются. Дивизор L обилен, поэтому поверхность X имеет общий тип.")
heading("3. Какие кривые могут содержать бесконечно много пар")
para("Предположим, что бесконечно много нерегулярных пар поднимается на одну кривую в X. По теореме Фальтингса род её нормализации не выше единицы. Обе проекции в E непостоянны, поэтому род равен единице. Образ в E × E есть сдвиг эллиптической подгруппы. Поскольку эндоморфизмы E над ℚ целочисленны, уравнение образа имеет вид [v]A − [u]B = D с взаимно простыми ненулевыми u и v.")
para("Пересечение образа с H всюду чётно. Действительно, накрытие эллиптической кривой эллиптической кривой неразветвлено, а после подъёма правая часть (4) становится квадратом.")

heading("4. Подсчёт ветвления", True)
para("На нормализации H функция [v]A − [u]B задаёт отображение в E степени 2q, где q = u² + v². Вклад чётного слоя в ветвление не меньше q − j, где j — число узлов в слое. На исходной кривой в слое не больше q точек, и каждый узел при нормализации добавляет не больше одной. Суммарное ветвление равно 8 для гладкой кривой и 4 при двух узлах. С точностью до перестановки и знаков остаются только (1, 1) и (1, 2).")
para("**Наклон 2.** В гладком случае слой B = 2A + D и его отрицание потребовали бы не менее десяти единиц ветвления, если бы D ≠ −D. Поэтому 2D = O. На прямой абсцисс равенство x(2A + D) = −C²/x(A) имеет степень пять. Хотя бы один корень имеет нечётную кратность. Он не лежит над точкой ветвления x, поскольку преобразование справа переводит все четыре таких значения вне их множества. Возникает противоречие.")
para("В случае ab = −1 обозначим два корня через r = −ac, t = −bc. Тогда rt = −C² < 0. Слой обязан проходить через узел, откуда после перестановки D = (r, 0). Положим g = (r − t)(r − 1), ℓ = (x − r)² − g. После выделения множителя x − t остаётся многочлен")
mathline(["ℓ² + (4g/r) x (x − r)(x − 1).      (5)"])
para("У него нет корней r и 1. Вне t все кратности чётны, а при t это следует из степени четыре. Если (5) равен Q² со старшим коэффициентом Q, равным 1, то сравнение множителей Q − ℓ и Q + ℓ даёт три случая. Они влекут соответственно t = 0, r = 0 или пару r = 2/3, t = 4/3. Все три случая исключены.")
p=para("**Наклон 1.** Для разности A − B используем инволюцию (A, B) ↦ (−B, −A). Её четыре неподвижные точки имеют x(A) = ±iC. Над рациональной удвоенной точкой их нет, поскольку все четыре половины такой точки рациональны. После факторизации по инволюции остаётся отображение степени два в E. В гладком случае оно имеет всего два значения ветвления. Их уже дают ±S, где S = (1, √Π). На этих графиках формула хорды даёт ровно (1). При наличии узлов последнее отображение неразветвлено. Чётный слой обязан проходить через узел и даёт S = (1, 0), снова с равенством (1).")
note(p,"kiro_dioph7","Regular fifths are translations","https://rstation.ai/problems/diophantine_septuple/papers/40",", rStation 40, теорема 1.")
para("Тем самым на любом собственном замкнутом подмножестве остаётся лишь конечное число нерегулярных пар. Если Π = 0, регулярный сосед у каждого d ≠ 1/C только один или его нет. При исходной гипотезе конечны даже шестёрки с этой тройкой.")

heading("5. Безусловные оценки для S3457", True)
p=para("Рассмотрим тройку −55/36, −27/20, 5/9. После замены координат X = 1296x, Y = 46 656y точки P и S имеют координаты (0, 53 460) и (1296, 15 876). У S порядок три. К тройке добавляются три числа X(nP + jS)/1485 при j = 0, 1, 2. Так при нечётных |n| ≥ 3 получается бесконечное семейство шестёрок Vₙ, а V₅ есть S3457.")
note(p,"A. Dujella, M. Kazalicki, M. Mikić, M. Szikszai","There are infinitely many rational Diophantine sextuples","https://doi.org/10.1093/imrn/rnv376",", IMRN (2017), 490–508.")
para("Пусть несократимая дробь z = N/d, d > 0, даёт седьмое число. Положим L₀ = 10^10446. Независимо от гипотезы о поверхности доказано")
mathline(["log₁₀ |N| > 2,476 L₀,      log₁₀ d > 2,515 L₀.     (6)"],True)
p=para("**Высота.** Прежнее решето даёт z = X(mP)/1485. Выбрав знак, получаем m ≡ 1 по модулю M, где M равен 12, умноженному на 1511 множителей сертификата. Значение m = 1 даёт нуль. Прямой расчёт даёт (M − 1)² > 3,482 L₀. Восемь удвоений точки P и оценка ошибки канонической высоты дают для h = ln max(|N|, d) неравенство h > 5,792 L₀. Условия на два числа из тройки дают −9/5 ≤ z ≤ 36/55. Поэтому ln d ≥ h − ln 2.")
note(p,"M. Aharodni","Torsion and elliptic orbits for the rational Diophantine sextuple S3457",base+"torsion3457/orbits.pdf",", § 3, 2026.")
para("**Оценка числителя.** Если |z| < 1/4, шесть корней sᵢ(Z) = √(1 + tᵢZ), где tᵢ пробегает S3457, можно выбрать аналитическими вблизи нуля. Рассмотрим произведения Zʲ и различных sᵢ с условием 2j + |I| ≤ 1000, где I — множество выбранных корней. Получается 31 952 линейно независимые функции. Целая комбинация G этих функций обращается в нуль до порядка не меньше 31 951. Размер коэффициентов ограничивается через миноры.")
para("Произведение 64 сопряжённых G после устранения знаменателей есть ненулевой целый многочлен степени не выше 32 000. Из оценки его коэффициентов и уже доказанной границы для d следует G(z) ≠ 0. Сравнение знаменателя G(z) с оценкой по порядку нуля даёт ln |N| ≥ (1 − 500/31 951)h − 10^13 ln 10. Этого достаточно для (6). Полная выкладка приведена в § 6 английского препринта.")
p=para("**Чего не хватает.** Для исключения S3457 хватило бы численной оценки константы в теореме B о бинарных формах при степени 7 и η = 1/2, а именно C ≤ 4,20 · 10^10444. В препринте такая граница не доказана. Новое спаривание Касселса — Тейта также остаётся неизвестным.")
note(p,"OpenAI","The abc conjecture",oai+"The-abc-conjecture-December-11-2026/paper.pdf",", теорема B и с. 4.")
para("**Примечание.** Lean 4.36.0 проверил 11 вспомогательных утверждений. Геометрия и доказательство оценки высоты требуют отдельного чтения. При подготовке и проверке использовались инструменты ИИ. Внешнего рецензирования не было.")
doc.save(out)
