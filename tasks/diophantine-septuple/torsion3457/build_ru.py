"""Editable Russian companion. Run with Python 3 and python-docx 1.2 in this folder."""
from pathlib import Path
from docx import Document
from docx.shared import Mm,Pt,RGBColor
from docx.enum.text import WD_ALIGN_PARAGRAPH as Align,WD_TAB_ALIGNMENT
from docx.oxml import OxmlElement
from docx.oxml.ns import qn
from docx.opc.constants import RELATIONSHIP_TYPE as RT,CONTENT_TYPE as CT
from docx.opc.part import XmlPart
from docx.opc.packuri import PackURI
from docx.text.paragraph import Paragraph
from types import SimpleNamespace
import re
out=Path(__file__).with_name("S3457-RU.docx")
doc=Document()
sec=doc.sections[0]
sec.page_width=Mm(210)
sec.page_height=Mm(297)
sec.left_margin=sec.right_margin=Mm(25)
sec.top_margin=Mm(23)
sec.bottom_margin=Mm(25)
sec.header_distance=Mm(13)
sec.footer_distance=Mm(13)
sec.different_first_page_header_footer=True
ink='1B405B'
name="Mikita Aharodni"
doc.core_properties.author=name
doc.core_properties.last_modified_by=name
doc.core_properties.title="Кручение и препятствия к продолжению S3457"
doc.core_properties.subject="Рациональные диофантовы семёрки"
doc.core_properties.keywords="S3457, диофантова семёрка, D(1), кручение"
doc.core_properties.comments=""
font="Times New Roman"
for typ in ["Normal","Title","Heading 1","Header","Footer"]:
    sty=doc.styles[typ]
    sty.font.name=font
    sty.font.size=Pt(11)
    sty.font.color.rgb=RGBColor.from_string("000000")
    rpr=sty.element.get_or_add_rPr()
    f=rpr.rFonts
    for attr in list(f.attrib):
        if "theme" in attr.lower():del f.attrib[attr]
    for s in ["ascii","hAnsi","cs","eastAsia"]:f.set(qn('w:'+s),font)
    sty.paragraph_format.line_spacing=Pt(13.55)
    sty.paragraph_format.space_before=Pt(0)
    sty.paragraph_format.space_after=Pt(5)
    for bd in sty.element.findall('.//'+qn('w:pBdr')):bd.getparent().remove(bd)
def el(tag,**attrs):
    o=OxmlElement('w:'+tag)
    for k,v in attrs.items():o.set(qn("w:"+k),str(v))
    return o
def border(p,edges,width=6,color=ink,gap=4):
    b=el('pBdr')
    for edge in edges:b.append(el(edge,val="single",sz=width,space=gap,color=color))
    p._p.get_or_add_pPr().append(b)
def run(p,v,bold=False,italic=False,size=11,clr='000000',super=False):
    a=p.add_run(v)
    a.font.name=font;a.font.size=Pt(size);a.bold=bold;a.italic=italic
    a.font.color.rgb=RGBColor.from_string(clr)
    if super:a.font.superscript=True
    return a
def put(p,t,sz=11):
    for tok in re.split(r'(\*\*.*?\*\*|\^\d+)',t):
        if tok:run(p,tok[2:-2] if tok.startswith('**') else tok.lstrip('^'),
                   bold=tok.startswith('**'),size=sz,super=tok.startswith('^'))
    return p
def para(t):
    p=doc.add_paragraph()
    p.alignment=Align.JUSTIFY
    return put(p,t)
def line(t,sz=12,b=False,i=False):
    p=doc.add_paragraph()
    p.paragraph_format.line_spacing=Pt(sz+3)
    run(p,t,b,i,sz)
    return p
def heading(t,start=False):
    p=doc.add_paragraph(style="Heading 1")
    if start:p.paragraph_format.page_break_before=True
    p.paragraph_format.space_before=Pt(0 if start else 8)
    p.paragraph_format.space_after=Pt(6)
    p.paragraph_format.line_spacing=Pt(17)
    run(p,t,True,size=14)
    return p
def formula(t,box=False):
    p=doc.add_paragraph()
    p.alignment=Align.CENTER
    p.paragraph_format.space_before=Pt(7 if box else 2)
    p.paragraph_format.space_after=Pt(11 if box else 7)
    p.paragraph_format.line_spacing=Pt(17)
    put(p,t,12)
    if box:border(p,['top','left','bottom','right'],5,'333333',4)
def table(rows,widths):
    t=doc.add_table(rows=0,cols=len(widths))
    t.autofit=False
    for j,w in enumerate(widths):t.columns[j].width=Mm(w)
    for i,vals in enumerate(rows):
        row=t.add_row()
        if not i:row._tr.get_or_add_trPr().append(el("tblHeader"))
        for j,s in enumerate(vals):
            c=row.cells[j];c.width=Mm(widths[j]);p=c.paragraphs[0]
            p.alignment=Align.CENTER if j else Align.LEFT
            p.paragraph_format.space_before=Pt(1.7)
            p.paragraph_format.space_after=Pt(1.7)
            put(p,"**"+s+"**" if not i else s,10.5)
            tp=c._tc.get_or_add_tcPr()
            rules=el("tcBorders")
            if not i:rules.append(el('top',val="single",sz=7,color='333333'))
            if not i or i+1==len(rows):rules.append(el("bottom",val="single",sz=6,color='333333'))
            tp.append(rules)
    return t

head=sec.header.paragraphs[0]
head.style="Normal"; head.paragraph_format.tab_stops.add_tab_stop(Mm(160),WD_TAB_ALIGNMENT.RIGHT)
run(head,"Рациональные диофантовы семёрки",size=10,clr=ink)
run(head,"\t"+name,size=10)
border(head,['bottom'],4,'333333',3)
for ft in [sec.footer,sec.first_page_footer]:
    p=ft.paragraphs[0]
    p.alignment=Align.CENTER
    p._p.append(el("fldSimple",instr="PAGE"))

notes=el("footnotes")
np=XmlPart(PackURI("/word/footnotes.xml"),CT.WML_FOOTNOTES,notes,doc.part.package)
doc.part.relate_to(np,RT.FOOTNOTES)
for ii,tag in [(-1,'separator'),(0,'continuationSeparator')]:
    nn=el("footnote",id=ii,type=tag)
    pp=el("p");rr=el("r");rr.append(el(tag));pp.append(rr);nn.append(pp);notes.append(nn)
def note(p,author,title,link,tail):
    no=len(notes)-1
    r=run(p,"",super=True,size=9)
    r._r.append(el("footnoteReference",id=no))
    n=el("footnote",id=no);notes.append(n)
    pp=el('p');n.append(pp)
    t=Paragraph(pp,SimpleNamespace(part=np))
    t.paragraph_format.space_after=Pt(1.5)
    t.paragraph_format.line_spacing=Pt(11.5)
    run(t,'',super=True,size=9)._r.append(el('footnoteRef'))
    run(t,' '+author+', ',size=9.5)
    a=el('hyperlink')
    a.set(qn('r:id'),np.relate_to(link,RT.HYPERLINK,is_external=True))
    a.append(run(t,title,italic=True,size=9.5,clr=ink)._r);pp.append(a)
    run(t,tail,size=9.5)

title=doc.add_paragraph(style="Title")
title.paragraph_format.line_spacing=Pt(21)
title.paragraph_format.space_after=Pt(7)
border(title,['top'],7,ink,10)
run(title,"Точки конечного порядка и продолжение\nдиофантовой шестёрки S3457",True,size=17)
line("Ограничения на седьмое число и возможности метода Дюжеллы")
line(name,b=True)
line("14 декабря 2026 года  •  Записка для научного обсуждения",i=True)
para("**Аннотация.** Для фиксированной шестёрки S3457 исследуется возможность добавить седьмое число. Получены новые ограничения на числитель и полный список исключений для чисел, проходящих хотя бы две из шести проверок на квадрат. Вопрос о существовании самого продолжения остаётся открытым.")
heading("1. Условие задачи")
q=para("Требуются семь попарно различных ненулевых рациональных чисел. Для любой пары их произведение плюс единица должно быть квадратом рационального числа. Знаки произвольные, нулевой квадрат допустим.")
note(q,"Andrej Dujella","Open problems on Diophantine m-tuples","https://dujella.github.io/pdf/open2.pdf#page=9",", задача 3.2, с. 9.")
para("У шести чисел S3457 уже выполнены 15 условий. Пусть седьмое число x = N/d записано несократимой дробью с положительным знаменателем d. Нужно, чтобы все шесть чисел 1 + tx при t из исходной шестёрки стали рациональными квадратами. Тогда выполняется следующее необходимое условие.")
formula("Число цифр в |N| > 10^10446,     НОК(1, 2, …, 130 468) делит N.      (1)",True)
para("Иными словами, числитель должен делиться на каждое целое число от 1 до 130 468. Конечная нижняя граница оставляет возможность существования ещё большей дроби.")
heading("2. Какая точка нужна для противоречия")
para("Для возможного продолжения S3457 добавим ноль к 21 попарному произведению. Получим 22 различные метки. Каждая тройка меток u, v, w задаёт эллиптическую кривую")
formula("Y² = (X + u)(X + v)(X + w).                                         (2)")
para("На каждой кривой есть три точки порядка два с Y = 0. Для задачи важна другая точка, с X = 1. Её порядок конечен, если некоторое число сложений этой точки с самой собой даёт нейтральную точку группы.")
para("У одной из 1 540 троек отмеченная точка имеет порядок три. Если продолжение существует, у остальных 1 539 таких точек порядок бесконечен. Доказательство неизбежности ещё одной отмеченной точки конечного порядка решило бы этот частный случай. Получить такое доказательство пока не удалось.")

heading("3. Пять исключений без ограничения на размер дроби",True)
q=para("В конструкции Андрея Дюжеллы точка порядка три замыкает цикл из трёх попарно совместимых чисел. В S3457 основой служат a = −55/36, b = −27/20, c = 5/9. Три остальных числа обозначим d₀, d₁, d₂. Именно они образуют такой цикл.")
note(q,"Andrej Dujella","Number Theory","https://dujella.github.io/numbertheorybook.html"," (Zagreb, 2021), § 16.7, с. 579–580.")
q=para("Приём из ТРИЗ подсказывает рассмотреть оба цикла вместе и выяснить, сколько исходных условий требуется для появления кручения. Проверка даёт полный список ненулевых рациональных x вне S3457, которые проходят хотя бы два условия и дают дополнительную отмеченную точку конечного порядка.")
note(q,"Г. С. Альтшуллер","АРИЗ-85-В","https://www.altshuller.ru/triz/ariz85v-6.asp",", шаг 6.4. Переформулировка задачи.")
table([["Кандидат x","Успешные проверки","Дополнительные тройки"],["−5184/3125","a, c","1"],["−459/500","a, c","1"],["−32/45","a, b, c","2"],["28/45","a, b","1"],["13/20","a, b, c","1"]],[43,55,62])
q=para("**Следствие.** Ни одна из пяти дробей не проходит проверку с d₀, d₁ или d₂. Две дроби, совместимые с a, b и c, образуют цикл вместе с нулём. Даже одна успешная внешняя проверка в сочетании с любой другой уже исключает дополнительное кручение отмеченной точки.")
q.paragraph_format.space_before=Pt(8)
para("Если седьмое число существует, оба его соседа в цикле Дюжеллы несовместимы со всеми тремя внешними числами. Это следует из таблицы по модулю 12 в § 2 английской работы. Перенести связь с одной вершины на её соседей нельзя.")
heading("4. Почему проверки по простым не решают вопрос")
para("Выберем любые три из шести условий и любой конечный набор простых чисел. Существует бесконечно много рациональных x, для которых выбранные три условия выполнены над рациональными числами. Все шесть выполняются над вещественными числами и в каждом из выбранных полей p-адических чисел. Дополнительной отмеченной точки конечного порядка нет.")
para("У этих примеров над рациональными числами выполняются ровно 18 из 21 условия. Остальные три корня порождают расширение степени восемь. Примеры опровергают попытку вывести дополнительное кручение из ослабленных условий. Для исходной задачи требуется рациональность всех шести корней.")
para("Для 1 518 из 1 539 кривых доказано, что кроме нейтральной точки конечный порядок имеют лишь три рациональные точки с Y = 0. Ещё в 21 случае допускается иная точка порядка три с X ≠ 1. Даже если исключить и эти точки, противоречия ещё не получится.")

heading("5. Один класс остатков",True)
para("По модулю 83 шесть уравнений допускают значения x, равные 0, 8, 19, 39 и 70. Каждое поднимается до решения над полем 83-адических чисел. Для глобальной рациональной точки остаётся только класс нуля. Более того, можно выбрать знаки корней так, чтобы одновременно выполнялись сравнения")
formula("x ≡ 0,      yₜ ≡ 1  (mod 571 787),      571 787 = 83³.                    (3)")
para("Здесь yₜ² = 1 + tx. Известная точка с x = 0 и всеми yₜ = 1 попадает в этот класс. Сам ноль запрещён условием задачи. Для доказательства невозможности продолжения достаточно показать, что другой рациональной точки в этом классе нет.")
para("Достаточно было бы доказать такую единственность даже для одной из трёх систем, в которую входят проверки a, b, c и одна из проверок d₀, d₁, d₂. Трудность видна по рангу якобиана, то есть группы классов делителей кривой.")
heading("6. Где может находиться недостающее ограничение")
q=para("Линейный метод Шаботи ищет соотношение, которому подчиняются логарифмы всех рациональных классов. Если эти векторы заполняют всё пространство, таким способом нельзя получить дополнительное уравнение.")
note(q,"Michael Stoll","Rational points on curves","https://mathe2.uni-bayreuth.de/stoll/papers/Hay-on-Wye-2015.pdf#page=13",", § 3.")
table([["Число условий","Род кривой","Ранг не меньше","Размерность при 83"],["4","5","12","5"],["5","17","46","17"],["6","49","123","48 или 49"]],[39,32,41,48])
q=para("Для четырёх и пяти условий пространство действительно заполнено. Для всех шести подтверждены 48 независимых направлений из 49. Оставшееся направление связано с одной кривой рода 2, заданной произведением шести сомножителей.")
q.paragraph_format.space_before=Pt(8)
formula("Y² = (1 + ax)(1 + bx)(1 + cx)(1 + d₀x)(1 + d₁x)(1 + d₂x).       (4)")
q=para("**Достаточное условие.** Если 83-адические логарифмы рациональных классов якобиана кривой (4) лежат на одной прямой, S3457 нельзя дополнить. Это следовало бы из ранга один. Пока для этого якобиана известно, что его ранг заключён между 1 и 3. У полного якобиана из таблицы другой ранг.")
note(q,"Mikita Aharodni","A divisibility condition on the Jacobian of a rational Diophantine sextuple","https://github.com/qqhgdkktu/codex-tasks/tree/ca919c6c2d67300aceaaf2d32e0d038e000684c7/tasks/diophantine-septuple/rank3457",", исследовательская записка, 13 декабря 2026 года.")
para("**Проверка.** Доказательства и данные приведены в разделах 1–11 английского препринта. Расчёты выполнены повторно разными программами. Lean проверил пять тождеств и две конечные проверки. Исследование и независимый пересчёт выполнены с участием ИИ. Внешней научной рецензии не было.")
doc.save(out)
