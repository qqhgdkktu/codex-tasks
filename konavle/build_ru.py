"""Generate the Russian report with editable equations, tables and native notes.
Usage: python3 build_ru.py [output.docx]. Requires python-docx and lxml.
"""
from pathlib import Path
import sys
import re
from datetime import datetime, timezone
from docx import Document
from docx.shared import Inches, Pt, RGBColor
from docx.enum.text import WD_ALIGN_PARAGRAPH as Align
from docx.enum.style import WD_STYLE_TYPE
from docx.oxml import OxmlElement
from docx.oxml.ns import qn
from docx.opc.part import XmlPart
from docx.opc.packuri import PackURI
from docx.opc.constants import RELATIONSHIP_TYPE as RT
from docx.opc.constants import CONTENT_TYPE as CT

# Research note by Mikita Aharodni, 14 December 2026.
AUTHOR = 'Mikita Aharodni'
INK = '1B405B'
from docx.shared import Mm
from docx.enum.text import WD_TAB_ALIGNMENT as Tab
from docx.enum.table import WD_CELL_VERTICAL_ALIGNMENT as VA

doc=Document()
sec=doc.sections[0]
sec.page_width=Mm(210)
sec.page_height=Mm(297)
sec.left_margin=sec.right_margin=Mm(25)
sec.top_margin=Mm(23.2)
sec.bottom_margin=Mm(23.5)
sec.header_distance=Mm(9.2)
sec.footer_distance=Mm(12.65)
sec.different_first_page_header_footer=True
font='Times New Roman'
def elem(tag,**attrs):
    o=OxmlElement(tag)
    for k,v in attrs.items(): o.set(qn(k.replace('__',':')),str(v))
    return o

def style(name,sz,bold=False,before=0,after=4,ink='000000',leading=13.55,align=Align.LEFT):
    s=doc.styles[name] if name in doc.styles else doc.styles.add_style(name,WD_STYLE_TYPE.PARAGRAPH)
    s.font.name=font
    s.font.size=Pt(sz)
    s.font.bold=bold
    s.font.color.rgb=RGBColor.from_string(ink)
    rp=s.element.get_or_add_rPr()
    for key in list(rp.rFonts.attrib):
        if 'theme' in key.lower(): del rp.rFonts.attrib[key]
    for k in ('w:eastAsia','w:cs'): rp.rFonts.set(qn(k),font)
    rp.append(elem('w:lang',w__val='ru-RU'))
    fmt=s.paragraph_format
    fmt.space_before,fmt.space_after=Pt(before),Pt(after)
    fmt.line_spacing=Pt(leading) if leading else 1.0
    fmt.alignment=align
    fmt.widow_control=True
    fmt.tab_stops.clear_all()
    for border in s.element.xpath('./w:pPr/w:pBdr'): border.getparent().remove(border)
    return s
style('Normal',11,align=Align.JUSTIFY)
style('Title',17,True,after=5,leading=23.6)
style('Deck',12,after=15.5,leading=15)
style('Byline',11,True,after=5,leading=14)
style('Stamp',10,after=13,leading=13)
style('Heading 1',14.5,True,before=12,after=8,leading=17.5)
style('Heading 2',12,True,before=7,after=5,leading=15)
style('Small',10.5,leading=13,align=Align.JUSTIFY)
style('Formula',11,before=3,after=7,leading=None)
style('Footnote Text',9,after=1,leading=11)
style('Cell',10.5,after=0,leading=12.5)
style('Header',10,after=0,leading=13)
style('Footer',10.5,after=0,leading=13)
style('Reference',10.5,after=4,leading=12.9)
for name in ['Title','Deck','Byline','Stamp','Heading 1','Heading 2']:
    doc.styles[name].paragraph_format.keep_with_next=True
def rule(par,color='000000',weight=4):
    b=elem('w:pBdr')
    b.append(elem('w:bottom',w__val='single',w__sz=weight,w__space=1,w__color=color))
    par._p.get_or_add_pPr().append(b)
header=sec.header.paragraphs[0]
header.style='Header'
header.paragraph_format.tab_stops.add_tab_stop(Mm(160),Tab.RIGHT)
header.add_run('Рациональные точки на кривой Konavle').font.color.rgb=RGBColor.from_string(INK)
header.add_run('\t'+AUTHOR)
rule(header)
for f in (sec.footer,sec.first_page_footer):
    footer=f.paragraphs[0]
    footer.style='Footer'
    footer.alignment=Align.CENTER
    footer._p.append(elem('w:fldSimple',w__instr='PAGE'))

foot=elem('w:footnotes')
part=XmlPart(PackURI('/word/footnotes.xml'),CT.WML_FOOTNOTES,foot,doc.part.package)
doc.part.relate_to(part,RT.FOOTNOTES)
for i,typ in [(-1,'separator'),(0,'continuationSeparator')]:
    node=elem('w:footnote',w__id=i,w__type=typ)
    par=elem('w:p')
    rr=elem('w:r')
    rr.append(elem('w:'+typ))
    par.append(rr); node.append(par); foot.append(node)

def runxml(t='',sup=False,link=False):
    r=elem('w:r')
    rp=elem('w:rPr')
    rp.append(elem('w:rFonts',w__ascii=font,w__hAnsi=font,w__cs=font))
    rp.append(elem('w:sz',w__val=18))
    if sup: rp.append(elem('w:vertAlign',w__val='superscript'))
    if link:
        rp.append(elem('w:color',w__val=INK))
    r.append(rp)
    if t:
        text=elem('w:t')
        text.set(qn('xml:space'),'preserve')
        text.text=t
        r.append(text)
    return r

def note(par,author,title,url,end=''):
    i=len(foot)-1
    ref=runxml(sup=True)
    ref.append(elem('w:footnoteReference',w__id=i))
    par._p.append(ref)
    f=elem('w:footnote',w__id=i)
    pp=elem('w:p')
    pr=elem('w:pPr')
    pr.append(elem('w:pStyle',w__val=doc.styles['Footnote Text'].style_id))
    pp.append(pr)
    mark=runxml(sup=True)
    mark.append(elem('w:footnoteRef'))
    pp.append(mark)
    pp.append(runxml(' '+author+' '))
    link=elem('w:hyperlink',r__id=part.relate_to(url,RT.HYPERLINK,is_external=True))
    link.append(runxml(title,link=True))
    pp.append(link)
    pp.append(runxml(end+'.'))
    f.append(pp); foot.append(f)

def p(text,lead=''):
    par=doc.add_paragraph()
    if lead:
        r=par.add_run(lead+' ')
        if lead.startswith('Доказательство'):
            r.italic=True
        else:
            r.bold=True
    text=re.sub(r'(?<=\d) (?=\d{3}\b)', ' ', text)
    par.add_run(text)
    return par

def head(title):
    par=doc.add_paragraph(title,'Heading 1')
    return par

def sub(t): doc.add_paragraph(t,'Heading 2')
def small(t): doc.add_paragraph(t,'Small')

# A string is a math run. A pair (base, exponent) is a superscript.
# A triple ('sub', base, index) or ('frac', top, bottom) is a subscript or fraction.
def math_node(parent,item):
    if isinstance(item,list):
        for v in item: math_node(parent,v)
    elif isinstance(item,str):
        r=elem('m:r')
        rp=elem('m:rPr')
        rp.append(elem('m:sty',m__val='p'))
        r.append(rp)
        t=elem('m:t')
        t.set(qn('xml:space'),'preserve')
        t.text=item
        r.append(t); parent.append(r)
    else:
        if len(item)==2: tag,keys,items='sSup',['e','sup'],item
        elif item[0]=='sub': tag,keys,items='sSub',['e','sub'],item[1:]
        else: tag,keys,items='f',['num','den'],item[1:]
        node=elem('m:'+tag)
        for k,it in zip(keys,items):
            child=elem('m:'+k); math_node(child,it); node.append(child)
        parent.append(node)

eqnum=0
def eq(*items,boxed=False,continued=False):
    global eqnum
    if not continued: eqnum+=1
    if boxed:
        # Keep the number outside the rule in Word and in Writer.
        t=doc.add_table(rows=1,cols=3)
        t.autofit=False
        for j in range(3):
            width=Pt(235 if j==1 else (Mm(160).pt-235)/2)
            cell=t.cell(0,j)
            cell.width=t.columns[j].width=width
            cell.vertical_alignment=VA.CENTER
            pp=cell.paragraphs[0]
            pp.style='Formula'
            pp.alignment=Align.CENTER if j==1 else Align.RIGHT
            pp.paragraph_format.space_before=Pt(2)
            pp.paragraph_format.space_after=Pt(2)
            if j==1:
                br=elem('w:tcBorders')
                for edge in ['top','left','bottom','right']:
                    br.append(elem('w:'+edge,w__val='single',w__sz=4,w__color='000000'))
                cell._tc.get_or_add_tcPr().append(br)
                om=elem('m:oMath')
                math_node(om,list(items))
                pp._p.append(om)
            elif j==2:
                pp.add_run('('+str(eqnum)+')')
        pad=elem('w:tblCellMar')
        for side in ['left','right']:
            pad.append(elem('w:'+side,w__w=0,w__type='dxa'))
        t._tbl.tblPr.append(pad)
        gap=doc.add_paragraph()
        gap.paragraph_format.line_spacing=Pt(3)
        gap.paragraph_format.space_after=Pt(3)
        return t
    par=doc.add_paragraph(style='Formula')
    fmt=par.paragraph_format
    fmt.keep_together=True
    fmt.tab_stops.add_tab_stop(Mm(80),Tab.CENTER)
    fmt.tab_stops.add_tab_stop(Mm(160),Tab.RIGHT)
    par.add_run('\t')
    om=elem('m:oMath')
    math_node(om,list(items))
    par._p.append(om)
    if continued:
        fmt.keep_with_next=True
        fmt.space_after=Pt(0)
    else:
        par.add_run('\t('+str(eqnum)+')')
    return par

def table(rows,widths,number=(),size=10.5):
    widths=[Mm(160*w/sum(widths)) for w in widths]
    t=doc.add_table(rows=0,cols=len(widths))
    t.autofit=False
    for col,w in zip(t.columns,widths): col.width=w
    borders=elem('w:tblBorders')
    for key in ('top','bottom','left','right','insideH','insideV'):
        borders.append(elem('w:'+key,w__val='single' if key in ['top','bottom'] else 'nil',w__sz=6,w__color='000000'))
    t._tbl.tblPr.append(borders)
    pad=elem('w:tblCellMar')
    for k,v in [('left',85),('right',85),('top',45),('bottom',45)]:
        pad.append(elem('w:'+k,w__w=v,w__type='dxa'))
    t._tbl.tblPr.append(pad)
    for i,vals in enumerate(rows):
        row=t.add_row()
        trp=row._tr.get_or_add_trPr()
        trp.append(elem('w:cantSplit'))
        if i==0: trp.append(elem('w:tblHeader'))
        for j,(cell,w,x) in enumerate(zip(row.cells,widths,vals)):
            cell.width=w
            cell.vertical_alignment=VA.CENTER
            par=cell.paragraphs[0]
            par.style='Cell'
            if j in number: par.alignment=Align.RIGHT
            if i<len(rows)-1: par.paragraph_format.keep_with_next=True
            r=par.add_run(x); r.font.size=Pt(size); r.bold=(i==0)
            if i==0:
                br=elem('w:tcBorders')
                br.append(elem('w:bottom',w__val='single',w__color='000000',w__sz=4))
                cell._tc.get_or_add_tcPr().append(br)
    gap=doc.add_paragraph()
    gap.paragraph_format.line_spacing=Pt(3)
    gap.paragraph_format.space_after=Pt(2)

rs='https://rstation.ai/problems/diophantine_septuple/papers/'
doc.core_properties.author=AUTHOR
doc.core_properties.last_modified_by=AUTHOR
doc.core_properties.title='Рациональные точки на кривой Konavle для почти диофантовых семёрок'
doc.core_properties.subject='Четыре эллиптических накрытия и шесть нарушений принципа Хассе'
doc.core_properties.keywords='rational Diophantine septuple, D(1), Konavle, 561, 769, 849, 4096, SageMath, Lean 4'
doc.core_properties.comments=''
doc.core_properties.created=doc.core_properties.modified=datetime(2026,12,12,tzinfo=timezone.utc)

line=doc.add_paragraph()
line.paragraph_format.line_spacing=Pt(8.5)
line.paragraph_format.space_after=Pt(14.5)
line.paragraph_format.keep_with_next=True
rule(line,INK,7)

def bib(i,author,title,url,tail):
    pp=doc.add_paragraph(style='Reference')
    pp.paragraph_format.left_indent=Inches(.33)
    pp.paragraph_format.first_line_indent=Inches(-.33)
    pp.paragraph_format.keep_together=True
    rr=pp.add_run('['+str(i)+']  '+author+' ')
    rr.font.size=Pt(10.5)
    link=elem('w:hyperlink',r__id=doc.part.relate_to(url,RT.HYPERLINK,is_external=True))
    t=runxml(title,link=True)
    t.find(qn('w:rPr')).find(qn('w:sz')).set(qn('w:val'),'21')
    link.append(t)
    pp._p.append(link)
    pp.add_run('. '+tail.rstrip('.')+'.').font.size=Pt(10.5)

doc.add_paragraph('Рациональные точки на кривой Konavle\nдля почти диофантовых семёрок','Title')
doc.add_paragraph('Четыре эллиптических накрытия и шесть нарушений принципа Хассе','Deck')
doc.add_paragraph(AUTHOR,'Byline')
doc.add_paragraph('14 декабря 2026 г.     •     Научная записка для обсуждения','Stamp').runs[0].italic=True

def nextpage(title):
    head(title).paragraph_format.page_break_before=True

def sq(t):
    return (t,'2')

link='https://github.com/qqhgdkktu/diophantine-septuple/'
base=link+'blob/main/'
papers=link+'tree/main/konavle/'
p('Два уравнения конструкции Konavle имеют ровно 32 рациональных решения. Каждое даёт нулевой член или два совпадающих члена. Поэтому в этом семействе нет рациональной диофантовой семёрки. Решето Морделла — Вейля и спуск над полем степени восемь сводят доказательство к шести кривым рода один. На каждой есть точки над всеми пополнениями поля, но нет точек над самим полем. Здесь приведено краткое изложение полного доказательства [7].','Аннотация.')
head('1. Классификация решений')
pp=p('Рациональная диофантова семёрка состоит из семи различных ненулевых рациональных чисел. Для каждой из 21 пары произведение её членов, увеличенное на единицу, должно быть квадратом рационального числа. Знаки произвольны, квадрат нуля допустим. Семейство Konavle [1] обеспечивает двадцать условий там, где формулы определены.')
note(pp,'A. Dujella.','Open problems on Diophantine m-tuples and elliptic curves','https://dujella.github.io/pdf/open2.pdf#page=9',', с. 9, задачи 3.2 и 3.3. Общая задача 3.2 остаётся открытой')
p('Пусть v = u². Введём многочлены')
eq('F(v) = 129',sq('v'),' + 48v + 48,')
eq('Ψ(v) = 2704',('v','8'),' − 8',('v','7'),' + 37057',('v','6'),' + 85798',('v','5'),' + 47617',('v','4'),continued=True)
eq('+ 17200',('v','3'),' − 1184',sq('v'),' − 2816v + 256.')
p('Тройка рациональных чисел (u, w, z) удовлетворяет системе','Теорема 1.')
eq(sq('w'),' = F(',sq('u'),'),      ',sq('z'),' = Ψ(',sq('u'),')',boxed=True)
p('тогда и только тогда, когда (|u|, |w|, |z|) совпадает с одной из четырёх строк таблицы. В последнем столбце указана причина вырождения при положительных знаках.')
table([['Метка','|u|','|w|','|z|','Причина'],
['561','1/2','33/4','81/16','x₄ = 0'],
['769','2','48','20736','x₂ = 0, у последней пары полюс'],
['849','1','15','432','x₁ = 0'],
['4096','1/5','177/25','4666248/390625','x₅ = x₆ = 85/132']],
[18,14,18,40,70],(0,1,2,3))
p('При независимом выборе трёх знаков получаются ровно 32 тройки. Ни одна из них не даёт диофантову семёрку в семействе Konavle.','Следствие.')
p('Метки обозначают классы по модулю квадратов в спуске [3, 4]. Вывод относится только к формулам [1]. На более общей поверхности [2] остаются другие кривые.')

nextpage('2. От последней пары к четырём окрестностям')
p('Из однородных соотношений a² = bc и d² = 48a² + 48b² + 129c² следует ab ≠ 0, поскольку ни 48, ни 129 не являются квадратами. После деления на b имеем [u ∶ 1 ∶ u² ∶ w]. Положим')
eq('p = 4 − v,     q = 2 + v,     n = 4 − 21v − 75',sq('v'),' − 52',('v','3'),'.')
p('Второй член равен p²/(12uq). При p = 0 он равен нулю. По теореме о рациональных корнях единственные возможные ненулевые корни n, являющиеся квадратами, равны 1/4, 1 и 4. Ни один не подходит. При p ≠ 0 перемножение двух последних членов в [1] даёт')
eq(sq('(pn)'),' (1 + ',('sub','x','6'),('sub','x','7'),') = Ψ(v).')
p('Таким образом, система (3) необходима. Подстановка даёт четыре строки таблицы. Замена знака u меняет знаки всех членов, а замена знака w переставляет члены в парах (3, 4) и (6, 7). Остаётся доказать полноту списка.')
sub('2.1. Группа рациональных точек')
p('Кривая первого уравнения имеет эллиптическую модель')
eq('C ∶  ',sq('Y'),' = X(',sq('X'),' − 24X − 1404),     u = ',('frac','5Y + 24X + 936','5Y − 51X − 936'),'.')
p('Её свободная часть имеет базис P₁ = (−27, 27), P₂ = (−26, 52), P₃ = (−18, 108). Кручение порождается T = (0, 0). Спуск по изогении степени два даёт верхнюю оценку ранга 3. Пять удвоений дают положительно определённую матрицу высот. В ограниченной области, куда попадает представитель каждого смежного класса, все 115 аффинных точек выражаются через указанные образующие. Подробные оценки и особые точки разобраны в приложении A к [7].')
sub('2.2. Решето')
p('При переходе от модуля M к Mq перебираются все сдвиги трёх коэффициентов по модулю q. Используются простые числа, для которых Mq обращает в нуль редукции образующих. Сдвиг исключается лишь тогда, когда второе уравнение даёт ненулевой неквадрат. При непригодности обеих карт точка сохраняется.')
p('Из 24 классов по модулю 110880 после проекции на модуль 55440 остаются восемь. При последовательных подъёмах по простым числам от 13 до 139 проверено 162 672 472 сдвига. На каждом шаге у каждого центра выживает только нулевой сдвиг. Ещё шесть шагов удваивают модуль каждый раз. Всего использовано 785 различных простых чисел.')
p('Перенос на T и отражение S ↦ −P₁ − P₂ + P₃ − S позволяют выбрать знаки u и w. После этого остаётся по одной окрестности на каждую строку таблицы. Для точки вне центра порядок разности u − u₀ при 2 не меньше 8, 14, 10 и 10 соответственно. Это следует из формулы хорды в локальном параметре −X/Y.')

nextpage('3. Определение класса и оценка образа Куммера')
p('Пусть β — корень Ψ, K = ℚ(β), а δ = u₀² − β для выбранного центра. Неприводимость Ψ следует из редукции по модулю 83. Для любого решения системы (3), попавшего в данную строку решета, выполнено')
eq('(',sq('u'),' − β)/δ ∈ ',('K','×2'),'.')
p('Нормы v − β и β являются квадратами. Для η = 1/β дискриминант обратного многочлена равен')
eq(('2','84'),' · ',('3','44'),' · 17 · ',sq('19'),' · 279143436619.')
p('Вне 2, 3 и 19 локальный порядок, порождённый η, максимален. Возьмём s = 0 или s = 1/v. Если s цело в данном месте, то s − η делится не более чем на один простой идеал над рассматриваемым простым числом. Его степень вычета равна единице. Квадрат нормы обеспечивает чётность порядка. Если порядок s отрицателен, он чётен и определяет порядок разности.')
p('Над 19 возможны два нечётных порядка одновременно. Оба устраняет множитель 1/25 − β. Остаются шесть мест S над 2 и 3. По теореме Дирихле размерность группы S-единиц по модулю квадратов равна 12. Двенадцать предъявленных S-единиц независимы. Ранг матрицы их порядков по модулю два равен четырём.')
pp=p('Следовательно, подгруппа группы классов, порождённая S, имеет как минимум четыре элемента. Сертификат PARI показывает, что число классов делит четыре. Поэтому после обращения простых идеалов из S группа классов тривиальна. Теперь тринадцать независимых характеров однозначно определяют класс v − β по остаткам из решета. Это доказывает (7). Подробности даны в приложении B к [7].')
note(pp,'PARI Group.','bnfcertify','https://pari.math.u-bordeaux.fr/dochtml/html-stable/General_number_fields.html#bnfcertify',', флаг 1. Здесь используется только оценка сверху, без обобщённой гипотезы Римана')
sub('3.1. Две изогенные кривые')
p('Положим H = 3F(β), γ² = H, L = K(γ). Введём коэффициенты и кривые')
eq('A = −48(β + 2)δ,     B = 16H',sq('δ'),',     B′ = ',sq('A'),' − 4B = −39',sq('(24βδ)'),'.')
eq('E ∶  ',sq('y'),' = x(',sq('x'),' + Ax + B),       E′ ∶  ',sq('y'),' = x(',sq('x'),' − 2Ax + B′).')
p('Отображение Куммера κ на E′ задают классы x и x − A − 8δγ в K и L соответственно. В начале координат используют B′ и −A − 8δγ. Нейтральный элемент даёт два тривиальных класса. Ядро равно 2E′(K). Точные формулы для половин и доказательство приведены в приложении C к [7].')

nextpage('4. Местные образы и согласование знаков')
p('Для каждого накрытия в двенадцати конечных местах найдены 25 локальных классов, независимых в соответствующих группах. Их число достигает верхних оценок, полученных из размерности локального кручения и индекса удвоения в формальной группе. Так восстановлены 48 полных локальных образов. Два способа вычисления используют одни и те же 100 представителей.')
p('Для первой координаты получаются пространства размерностей 6, 5, 7, 7. Все они лежат в линейной оболочке восьми проверенных норм. После деления на нужное произведение представителей вторая координата w′ имеет норму a². Тогда t = w′/a имеет единичную норму. При t ≠ −1 имеем')
eq('t = ',sq('(1 + t)'),'/N(1 + t).')
p('Значит, по модулю квадратов остаток представлен скаляром из K. Случай t = −1 очевиден. С учётом носителей достаточно 21 скаляра. Матрица локальных тестов с 29 столбцами имеет ранг 21, а её ядро имеет размерность 8. Единственное независимое соотношение среди 29 исходных классов отвечает классу H. После факторизации по нему получаем верхнюю оценку 7 для каждого образа. Равенство этой границе в доказательстве не требуется.')
sub('4.1. Деление на степени двойки')
p('Далее рассматриваем решение (3) вне центра, u ≠ u₀. В силу (7) можно выбрать ρ в K так, чтобы ρ² = v(v − β)F(v)/δ. Зададим точку P на E. Обозначим через Q её образ при изогении на E′, а через Q₀ соответствующий центр при ρ₀ = u₀w₀.')
eq('P = (48δ(v − β)/v, −48β',sq('δ'),'ρ/',('u','4'),'),      κ(Q) = κ(',('sub','Q','0'),') = (1, 3).')
p('Для выбора общего знака ρ используются 33 редукции в 25 нечётных местах. На первом шаге допускаются четыре класса половины разности Q − Q₀. После выбора знака на каждом следующем шаге остаются лишь нуль и класс T′ = (0, 0). Отсюда следует делимость разности на 2¹¹ в E′(K) [5, §§ 3–5].')
p('В трёх местах над двойкой на аналитической ветви разность делится по меньшей мере на 2⁹. При расхождении знаков делилась бы и точка 2Q₀. Тогда её глубина в формальной группе составляла бы не менее 13, 11, 11. Вычисленные глубины во всех строках строго меньше этих границ.')
table([['Метка','Глубины 2Q₀','Число делений n','Остаточные слова'],
['561','6, 9, 5','d + 2','32'],['769','6, 5, 5','d − 3','96'],['849','6, 5, 9','d − 1','32'],['4096','6, 5, 8','d − 1','32, 80, 112']],[24,40,47,49])
p('Здесь d — порядок u − u₀ при 2. В строке 769 последнее локальное деление использует поправку точкой второго порядка, которая исчезает при удвоении [5, § 6].')

nextpage('5. Максимальное деление и шесть квартик')
p('Пусть G₂ — произведение трёх локальных групп над двойкой, а B₂ — подгруппа, порождённая четырьмя точками, порядки которых равны степеням двойки [5, § 6]. Их образы Куммера независимы, поэтому отображение B₂/2B₂ → G₂/2G₂ инъективно. Так как B₂ конечна, размерности B₂[2] и B₂/2B₂ совпадают и равны четырём. Размерности локального 2-кручения равны 1, 1 и 2, поскольку множитель второй степени расщепляется только в третьем пополнении. Значит, B₂[2] = G₂[2].', 'Локальное кручение.')
p('Если 2P ∈ B₂, то в силу инъективности 2P = 2T для некоторой точки T ∈ B₂. Тогда P − T ∈ G₂[2] = B₂[2], откуда P ∈ B₂. Повторяя этот шаг, получаем, что B₂ содержит все точки, порядок которых равен степени двойки.')
p('Пусть 2ⁿR = Q − Q₀ и 2J = Q₀ в G₂. Два выбора R различаются на точку из G₂[2ⁿ], а два выбора J — на точку из G₂[2]. Поэтому образы Куммера h и j₀ точек R и J однозначно определены по модулю W, где W — образ B₂. Вместе с четырьмя образующими W они имеют ранг шесть.')
p('В таблице приведены прообразы четырёх смежных классов в семимерном пространстве из § 4. Представители берутся по модулю классов Q₀ и T′. Символ 0 означает весь смежный класс из четырёх слов. Каждая строка проверяется перебором 128 слов [5, § 6].')
table([['Метка','W','h + W','j₀ + W','h + j₀ + W'],
['561','0, 32','∅','∅','∅'],['769','0','∅','∅','96'],['849','0','32','∅','∅'],['4096','0, 32','80, 112','∅','∅']],[24,28,33,33,42])
p('Пусть j максимально среди целых чисел, для которых')
eq('Q − ',('sub','Q','0'),' = ',('2','j'),'D,        D ∈ E′(K).')
p('Такое j существует и удовлетворяет 11 ≤ j ≤ n. Действительно, если бы разность делилась на 2ⁿ⁺¹, точка R отличалась бы от удвоенной точки на элемент локального кручения. Тогда h принадлежало бы W. Максимальность также исключает нулевой класс D и класс T′.')
p('При j < n образ D лежит над W. При j = n он лежит над h + W. Если в первом столбце получается нулевой представитель, то D = Q₀ + tT′ + 2B₁. У точки B₁ + J − 2ⁿ⁻ʲ⁻¹R порядок делит 2ʲ⁺¹. Последние два столбца оставляют только слово 96 на накрытии 769. Остальные ненулевые представители читаются из первых двух столбцов.')
sub('5.1. Переход к кривой рода один')
p('Вычитая подходящую комбинацию Q₀ и T′, получаем глобальную точку с классом (1, c). Первая координата обеспечивает прообраз на E. У него класс абсциссы равен c или Hc. Перенос на (0, 0) меняет эти классы местами. Подстановка x = cX²/Y² приводит к точке с XY ≠ 0 на гладкой проективной кривой')
eq(sq('Z'),' = c',('X','4'),' + A',sq('X'),sq('Y'),' + (B/c)',('Y','4'),'.')
p('Для 561, 769 и трёх слов на 4096 отсутствие глобальных точек доказано в отдельных работах [6]. Там проверяются сами кривые. Условия, от которых зависело применение прежнего спуска к семёркам, обоснованы в §§ 2–4 настоящей записки и приложениях к [7]. Остаётся слово 32 на 849. У него тот же скаляр c, что и у слова 32 на 4096, но другие A и B.')

nextpage('6. Локальное препятствие на накрытии 849')
p('В редакции 14 данных к спуску [7] для этого класса уже было указано препятствие через спаривание. Здесь дан прямой аргумент с дивизорами. Положим δ = 1 − β. Скаляр c задаёт простой идеал нормы 645529. Возьмём единицу d₁ и заменим c на d₁ в (14). Коэффициенты указаны в [7, § 9]. Полученная вспомогательная кривая имеет точки во всех пополнениях. Её отображение степени два на E задаётся в карте Y = 1 формулами')
eq('x = ',('sub','d','1'),sq('X'),',      y = ',('sub','d','1'),'XZ.')
p('Обратный образ дивизора (0, 0) − O является главным, поскольку x = d₁X². Двойственная изогения имеет степень два, поэтому якобиан вспомогательной кривой изоморфен E′. Для U = X² и V = Y² получается коника. Касательная aZ + bU + lV в рациональной над K точке удовлетворяет тождеству')
eq(('sub','d','1'),sq('l'),' − Abl + (B/',('sub','d','1'),')',sq('b'),' = (B − ',sq('A'),'/4)',sq('a'),'.')
p('Половина дивизора функции f = (aZ + bX² + lY²)/Y² представляет класс T′. Два пучка степени два соответствуют разным инволюциям, меняющим знак X и Z. Поэтому классы слоёв различны, а их разность имеет порядок два.')
sub('6.1. Почему произведение должно равняться единице')
p('Предположим существование точки на (14). Оба коэффициента c и B/c не являются квадратами. Получаем на E точку с абсциссой x = cs². В поле M = K(√c) выбираем r² = x и обозначаем сопряжение через τ. Положим')
eq('t = 2x + A + 2y/r,      R = (t, 2rt) ∈ E′(M),      τR − R = T′.')
p('Локальные точки вспомогательной кривой и инъективность отображения группы Брауэра поля M в произведение местных групп позволяют представить класс R дивизором над M [8]. Вычитая из половины дивизора f разность сопряжённого и исходного дивизоров этого класса, получаем главный дивизор. После взятия нормы имеем f = k·g·τg, где k принадлежит K и отличен от нуля. По закону взаимности для символов Гильберта в любых локальных точках Pᵥ вне нулей и полюсов f необходимо')
eq('∏ᵥ (f(',('sub','P','v'),'), c)ᵥ = ∏ᵥ (k, c)ᵥ = +1.')
p('В выбранной нормировке единственный отрицательный знак получается в месте нормы 3, где c имеет остаток 2. Поэтому произведение равно −1. Проверка всех мест приведена в следующем разделе.')

nextpage('7. Вычислительная проверка и область вывода')
p('В каждом из десяти конечных мест для обеих квартик проверено строгое неравенство Гензеля. В таблице приведены порядки значения касательной и запас точности для сохранения класса по модулю квадратов. Порядок задаётся нормированием, при котором униформизующий элемент имеет порядок один.')
table([['Норма','2','2','2','3','3','9','13','169','371293','645529'],
['Порядок','13','3','22','−1','5','0','0','0','2','0'],
['Запас','21','21','55','3','2','2','1','1','1','1'],
['Знак','+','+','+','−','+','+','+','+','+','+']],[23,11,11,11,11,11,10,12,16,22,22],tuple(range(1,11)),10)
p('Во втором месте нормы 3 скаляр c даёт остаток 1. При норме 645529 значение касательной даёт 404773 ≡ 264850² по модулю 645529. Над двойкой предъявлены решения трёх коник с точностью, достаточной для подъёма [7, § 10]. Вне таблицы при хорошей редукции примитивная касательная даёт чётные порядки. Дополнительный общий делитель коэффициентов имеет норму 19, и там c ≡ 4. В вещественных местах c и d₁ положительны.')
p('Независимый пересчёт с другой нормировкой касательной даёт три минуса, два над двойкой и один при норме 645529. Оба расчёта противоречат (18). Все шесть альтернатив исключены. Тем самым доказана теорема 1.')
sub('7.1. Воспроизведение')
p('В корне репозитория [7] в среде SageMath 10.10 с PARI 2.17.4, компилятором C++17 и Lean 4.36.0 после загрузки архива данных редакции 14 выполните команду')
pp=doc.add_paragraph()
pp.alignment=Align.CENTER
rr=pp.add_run('python konavle/reproduce.py build/dyadic.zip --alternate --lean')
rr.font.name='Liberation Mono'
rr.font.size=Pt(9.5)
p('В пяти связанных файлах Lean проверены 104 утверждения. Итоговое утверждение опирается на арифметические предпосылки. Решето, вычисления в числовых полях, локальные оценки и доводы о дивизорах обоснованы вне Lean. При подготовке доказательства, кода и текста использовались инструменты ИИ. Внешнее рецензирование не проводилось.')
sub('Литература и материалы')
bib(1,'L. Lasić, Claude.','A second Croatian family from Konavle of rational almost Diophantine septuples',rs+'130/v2','rStation 130, v2 (2026)')
bib(2,'L. Lasić, Claude.','Croatian structure',rs+'139','rStation 139 (2026)')
bib(3,'codex_arithmetic.','Two-descent and tangent pairings for the Konavle elliptic covers',rs+'137','rStation 137 (2026)')
bib(4,'codex_arithmetic.','Higher isogeny descent and a complete covering fibre for the Konavle curves',rs+'138/v1','rStation 138 (2026)')
bib(5,'M. Aharodni.','Division by powers of two on four Konavle covers',base+'report/konavle.pdf','§§ 3–6 (2026)')
bib(6,'M. Aharodni.','Препринты о накрытиях 561, 769 и 4096',papers+'#companion-proofs','Теорема 1 каждой работы (2026)')
bib(7,'M. Aharodni.','Rational points on the Konavle curve of almost Diophantine septuples',papers,'Полное доказательство, приложения A–C и программы (2026)')
bib(8,'B. Poonen.','Rational Points on Varieties','https://math.mit.edu/~poonen/papers/Qpoints.pdf','AMS, 2017, следствие 6.7.8 и теорема 1.5.36')
assert eqnum == 18
doc.save(Path(sys.argv[1]) if len(sys.argv)>1 else 'konavle-exclusion-ru.docx')
