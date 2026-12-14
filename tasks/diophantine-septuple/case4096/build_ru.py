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
header.add_run('Накрытие Konavle с меткой 4096').font.color.rgb=RGBColor.from_string(INK)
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

def cite_paper(par, title, url, tail=''):
    anchor=elem('w:hyperlink',r__id=doc.part.relate_to(url,RT.HYPERLINK,is_external=True))
    label=runxml(title,link=True)
    label.find(qn('w:rPr')).find(qn('w:sz')).set(qn('w:val'),'22')
    anchor.append(label)
    par._p.append(anchor)
    if tail: par.add_run(tail)
    return par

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
doc.core_properties.title='Три нарушения принципа Хассе на накрытии Konavle с меткой 4096'
doc.core_properties.subject='Два произведения касательных над числовым полем степени восемь'
doc.core_properties.keywords='rational Diophantine septuple, D(1), Konavle, 4096, SageMath, Lean 4'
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

doc.add_paragraph('Три нарушения принципа Хассе\nна накрытии Konavle с меткой 4096','Title')
doc.add_paragraph('Два произведения касательных над числовым полем степени восемь','Deck')
doc.add_paragraph(AUTHOR,'Byline')
doc.add_paragraph('14 декабря 2026 г.     •     Научная записка для обсуждения','Stamp').runs[0].italic=True

def nextpage(title):
    head(title).paragraph_format.page_break_before=True

def sq(t):
    return (t,'2')

p('Три квартики на накрытии 4096 имеют точки над всеми пополнениями поля K степени восемь, но не над самим K. Чтобы исключить все три класса, достаточно двух произведений касательных на вспомогательных кривых. В выбранной нормировке отрицательные местные символы возникают в разных местах над 5. Теорема 2 даёт следствие при явных предпосылках спуска.','Аннотация.')
head('1. Три квартики')
p('Пусть K = ℚ(θ), где θ — корень неприводимого многочлена')
eq(('t','8'),' − 2',('t','7'),' + 51',('t','6'),' + 40',('t','5'),' − 668',('t','4'),' + 6432',('t','3'),' − 46356',sq('t'),' − 26352t + 360432.',continued=True)
p('В квадратных скобках запишем коэффициенты по возрастанию степеней θ. Положим')
eq('4529280444β = [152340910428, 33831464544, −10930867340,',continued=True)
eq('−314795620, −364500149, −86930054, −2240032, −1519082].')
p('Обозначим D = 1/25 − β, H = 3(129β² + 48β + 48), a = 8D, λ = −6(β + 2), A = aλ, B = 16HD². В трёх столбцах приведены коэффициенты 321605712 cᵢ по степеням θ. Индексы соответствуют двоичным словам из [5].')
table([['Степень','i = 80','i = 32','i = 112'],
['0','−2019593046342125376','−26570538995405492664','−3589477554481524936'],
['1','95456597590457136','3362940129275157780','−760476116089449324'],
['2','307634055397257132','3846814069456839732','252939784434353064'],
['3','−32468378805266640','−736151169751408824','8633565522466812'],
['4','−3729762402946134','−1534100029729132','8183248980514994'],
['5','701926909749072','10944392027524437','1987407485319255'],
['6','−231156837370086','−3839218914038502','59710585297404'],
['7','−11866998812460','118908696185219','33463154387681']],[17,46,50,47],number=(1,2,3),size=10)
p('Для c = cᵢ зададим гладкую проективную кривую 𝒟ᵢ с весами координат 1, 1, 2 уравнением')
eq(sq('Z'),' = c',('X','4'),' + A',sq('X'),sq('Y'),' + (B/c)',('Y','4'),'.')
p('Для каждого i из множества {80, 32, 112} нарушается принцип Хассе. Имеем','Теорема 1.')
eq(('sub','𝒟','i'),'(',('sub','K','v'),') ≠ ∅    (∀v),      ',('sub','𝒟','i'),'(K) = ∅.',boxed=True)
p('Доказательство использует сертификат вычислений. Оценка группы Сельмера для этой теоремы не требуется.')

nextpage('2. Две вспомогательные кривые')
p('Положим B′ = A² − 4B = −39(24βD)² и рассмотрим пару изогенных эллиптических кривых')
eq('E ∶  ',sq('y'),' = x(',sq('x'),' + Ax + B),       E′ ∶  ',sq('y'),' = x(',sq('x'),' − 2Ax + B′).')
pp=p('Норма H равна 2²⁰ · 3²⁶ · 645529/13⁴. Это не квадрат. Поэтому T′ = (0, 0) — единственная точка порядка два в E′(K). Воспользуемся конструкцией из [2, § 4] и произведением касательных из [3, лемма 7.1]. В каждой из двух строк раздела curves файла certificate.json элементы d, h, b₀, b₁ удовлетворяют равенству b₀² − Hb₁² = dh², причём dhb₁ ≠ 0.')
note(pp,'Ср. M. Aharodni,','A Local-Global Obstruction on the Konavle Cover 769','https://github.com/qqhgdkktu/diophantine-septuple/blob/main/case769/konavle-769.pdf',', §§ 2–3. Здесь другие коэффициенты, местные точки и знаки')
p('В проективных координатах (U ∶ V ∶ W ∶ Z) зададим кривую C, то есть C_A либо C_B по порядку строк, двумя уравнениями')
eq('q₁ = b₀(',sq('U'),' + H',sq('V'),') + 2Hb₁UV − d',sq('W'),' + A',sq('Z'),' = 0,',continued=True)
eq('q₂ = b₁(',sq('U'),' + H',sq('V'),') + 2b₀UV + a',sq('Z'),' = 0.')
p('Для их симметричных матриц M₁, M₂ имеем')
eq('det(M₁ − sM₂) = −',sq('d'),sq('h'),'(H − ',sq('s'),')(A − as).')
p('Все четыре корня дискриминанта пучка, включая бесконечность, различны, поскольку H − λ² = 351β². При наличии особой точки пересечения параметр соответствующей квадрики был бы кратным корнем дискриминанта. Следовательно, C гладкая. Полное пересечение геометрически связно, а по формуле присоединения канонический класс тривиален. Итак, род C равен единице.')
p('Рациональные функции','Якобиан.')
eq('x = d',sq('W'),'/',sq('Z'),',       y = dhW(',sq('U'),' − H',sq('V'),')/',('Z','3'))
p('задают морфизм C → E′, продолжающийся с карты Z ≠ 0. Над алгебраическим замыканием положим γ² = H. Из (5) получаем')
eq('(b₀ ± b₁γ)',sq('(U ± γV)'), '/',sq('Z'),' = x − A ∓ aγ.')
p('Квадратные корни из x и двух правых частей восстанавливают точку, причём их произведение задаётся ординатой y при согласованном выборе знаков. Четыре точки общего слоя переставляются переменами чётного числа знаков. После выбора начала морфизм есть сдвиг изогении с ядром из всех точек, убиваемых удвоением. Индуцированная изогения якобианов определена над K. Выделив из неё удвоение, получаем изоморфизм Jac(C) ≃ E′ над K.')
p('Проекции из вершин конусов q₂ и q₁ − λq₂ имеют степень два. Касательные плоскости ℓ₀, ℓ₁ из § 4 высекают удвоенные слои F₀, F₁. Пусть H₀ — сечение Z = 0, а (f) обозначает дивизор функции f. Тогда','Дивизор.')
eq('f = ℓ₀ℓ₁/',sq('Z'),',       (f) = 2Δ,       Δ = F₀ + F₁ − H₀.')
p('Класс [Δ] = [F₀ − F₁] ненулевой. Иначе по теореме Римана — Роха совпали бы полные пучки степени два. Их инволюции различны, поскольку одна меняет знак W, другая — знак Z. Поэтому [Δ] = T′.')

nextpage('3. Условие взаимности')
p('Предположим пока, что C имеет точки во всех пополнениях K. В §§ 4–5 это будет проверено независимо от предыдущего спуска. Через (r, s)ᵥ обозначим квадратичный символ Гильберта.')
p('Пусть на E имеется точка (x, y) над K, абсцисса которой равна c, умноженному на ненулевой квадрат. Для любого выбора местных точек Pᵥ на C вне нулей и полюсов f необходимо равенство','Лемма.')
eq(('sub','∏','v'),' (f(',('sub','P','v'),'), c',('sub',')','v'),' = 1.')
p('Для каждого из трёх c вычисления над 5 в § 5 дают неквадрат. Следовательно, расширение L = K(√c) квадратично. Обозначим через σ его нетривиальный автоморфизм. Возьмём s в L с s² = x и σs = −s. Положим','Доказательство.')
eq('u = 2x + A + 2y/s,        R = (u, 2su).')
p('Из (4) следуют u · σu = B′ ≠ 0 и u + σu = 4x + 2A. Поэтому R лежит на E′ над L. Прибавление T′ переводит (u, v) в (B′/u, −B′v/u²). Получаем')
eq('σR − R = T′.')
p('Точка R задаёт класс дивизоров на C над L. Чтобы выбрать представляющий его дивизор, применим точную последовательность для группы Пикара и группы Брауэра [4, следствие 6.7.8]. Обозначим через G абсолютную группу Галуа поля L, через C̄ — кривую над алгебраическим замыканием.')
eq('Pic(',('sub','C','L'),') → ',('Pic(C̄)','G'),' → Br(L) → Br(',('sub','C','L'),').')
p('В каждом пополнении L местная точка расщепляет отображение групп Брауэра. Поэтому препятствие к выбору дивизора всюду обращается в нуль. По теореме об инъективности глобального отображения [4, теорема 1.5.36] оно равно нулю и над L.')
p('Выберем дивизор M над L класса R. Из (12) следует, что Δ − (σM − M) есть главный дивизор некоторой функции g над L. Тогда (g · σg) = 2Δ = (f). Отсюда')
eq('f = k · g · σg,         k ∈ ',('K','×'),'.')
p('В нерасщеплённом месте порядки g и σg в точке Pᵥ равны и в сумме дают нуль. Их значения определены, а произведение есть местная норма. В расщеплённом месте c уже квадрат. Таким образом, (f(Pᵥ), c)ᵥ = (k, c)ᵥ при всех v. Из закона взаимности Гильберта следует (10).  □')
p('Элемент B/c тоже не квадрат. Для i = 80 это следует из нормы H и равенства N(c) = 1. Для 32 и 112 в месте над 5 с θ² + 2 ≡ 0 нормы вычетов H и c в поле из пяти элементов равны 4 и 3. Значит, Hc не квадрат. Обе оси исключены. Из точки на (2) над K получилась бы точка (cX²/Y², cXZ/Y³) на E, удовлетворяющая лемме. Достаточно предъявить один набор местных точек с произведением символов −1.','Переход от квартики.')
p('Положим q* = A + aγ. Класс (1, c) на E′ также исключён. Элемент c остаётся неквадратом в K(γ), поскольку c и Hc не квадраты в K. Это исключает нейтральную точку. У T′ первый класс B′ отрицателен в вещественных местах. Пусть у конечной точки (r², y′) элемент r² − q* имеет класс c над K(γ). Положим x = (r² − A + y′/r)/2. Тогда (x, rx) лежит на E и x(r² − q*) = (x − 4Dγ)². Элемент x имеет класс c или Hc над K. Во втором случае другая абсцисса B/x имеет класс c. В обоих случаях применима лемма.','Класс Куммера.')

nextpage('4. Сертификат и местные точки')
p('Коэффициенты в certificate.json записаны в базисе степеней θ. Исключение составляют три коэффициента каждого уравнения (2). Они, как в [5], заданы в базисе степеней β. Программа точно проверяет переход между базисами и таблицу § 1.')
p('Пусть S₀ состоит из конечных мест, в которых хотя бы один из элементов 2, c, B/c, B′ не является единицей либо A нецел. Для всех трёх кривых множество одно и то же. В таблице приведено число простых идеалов над каждым простым числом.','Три квартики.')
table([['Простое число','2','3','5','13','19','379','645529'],['Число мест','3','3','3','3','2','1','1']],[39,13,13,13,15,15,19,24],number=(1,2,3,4,5,6,7))
p('Вне S₀ бинарная форма имеет сепарабельную редукцию. По оценке Хассе — Вейля гладкая кривая рода один над конечным полем имеет точку, которая поднимается по гладкости. В шестнадцати оставшихся местах берём Y = 1. Для G = cX⁴ + AX² + B/c заданы X и ненулевое z с v(z² − G) > 2v(2z). Даже при v(z) < 0 применима лемма Гензеля к T² − G/z² в точке T = 1. Во всех четырёх вещественных вложениях c положителен, и можно взять Y = 0.')
p('Положим α = b₀ − λb₁, η = Hb₁ − λb₀ и M* = M₁ − λM₂. Числа из раздела aux удовлетворяют условиям','Вспомогательные кривые.')
eq(sq('X₀'),' − d',sq('Y₀'),' = −ab₁,      ',sq('X₁'),' + 39d',sq('Y₁'),' = αd,      α ≠ 0.')
p('Обозначим v₀ = Y₀/h и v₁ = Y₁/(3βh). Следующие два столбца дают точки на соответствующих конусах, как видно из (15).')
eq('P₀ = ',('((X₀ − b₀v₀)/b₁, v₀, 0, 1)','t'),',     P₁ = ',('((X₁ − ηv₁)/α, v₁, 1, 0)','t'),'.')
p('Используя два множителя ρ₀, ρ₁ из раздела scales, берём касательные ℓ₀ = ρ₀P₀ᵗM₂ и ℓ₁ = ρ₁P₁ᵗM*. Для столбца e = (1, t, 0, 0)ᵗ введём')
eq('V(t) = (',('e','t'),'M*e)P₁ − 2(',('e','t'),'M*P₁)e,       q(t) = −q₂(V(t))/a.')
p('Добавление (0, 0, 0, z)ᵗ к V(t) даёт точку на C при z² = q(t).')
p('Для положительного γ = √H уравнения равносильны двум равенствам','Вещественные места.')
eq('(b₀ ± b₁γ)',sq('(U ± γV)'),' = d',sq('W'),' − (A ± aγ)',sq('Z'),'.')
p('В каждом вещественном вложении обе правые части после деления на b₀ ± b₁γ положительны при (W, Z) = (1, 0) для C_A и при (W, Z) = (0, 1) для C_B. По гладкости точки можно сдвинуть с дивизора f. Все архимедовы символы равны +1.')
p('Для каждой вспомогательной кривой добавим к S₀ места, где d или h не единицы или нецел хотя бы один элемент матриц M₁, M₂, M*. Вне полученного множества S элементы 78, D, H, β являются единицами. Дискриминант пучка сохраняет четыре простых корня. Получаем хорошую редукцию и местную точку.','Хорошая редукция.')
p('Идеалы коэффициентов касательных вне S единичны. Вершины не попадают на C и после редукции. Проекции продолжаются над кольцом нормирования. На примитивной касательной уравнение коники есть квадрат линейной формы, умноженный на единицу. Двойной корень задан точкой касания, а после редукции касательная не может стать компонентой гладкой коники. Значения касательных на примитивных координатах вне нулей имеют чётные порядки. Поэтому (f, c)ᵥ = +1 вне S.')

nextpage('5. Произведения местных символов')
p('К множеству S₀ для C_A добавляется по одному месту над 89, 9011, 196043, 1137403 и 16186897, для C_B — по одному над 6101 и 375106572521. Нормы идеалов коэффициентов касательных равны 3 · 5¹⁰ и 5² для C_A, а для C_B равны 2² · 3 · 13² · 19 и 3. Проверка учитывает сами идеалы.')
p('В каждом месте из S в разделе finite заданы t и приближённый корень z ≠ 0. Нормируем v так, что группа значений равна ℤ. При r = v(z² − q(t)), m = v(2z) и L₀ = ℓ₀V(t) + ρ₀az имеем','Подъём корня.')
eq('r > 2m,       v(ρ₀a) + r − m > v(L₀) + 2v(2).')
p('При подъёме из § 4 величина z изменяется на элемент порядка не ниже r − m. Второе неравенство сохраняет квадратный класс L₀. Вторая касательная от z не зависит. Обе ненулевые. Для вычислений берём w = L₀ℓ₁V(t)/z².')
p('В порядке файла берём униформизаторы π = (θ + 2)/4, θ + 1, (θ² − 2)/4. Порядки w равны 24, 8, 20 для C_A и 16, 10, 30 для C_B. Положим e = v(2) и w₀ = w/πᵛ⁽ʷ⁾. В тройках (x, y, z) целое j с двоичными цифрами jₖ обозначает сумму jₖπᵏ по k. Непосредственно проверяем сравнение','Места над двойкой.')
eq(sq('z'),' ≡ w₀',sq('x'),' + c',sq('y'),'    (mod ',('π','2e + 3'),').')
table([['Кривая','e','80','32','112'],['C_A','2','(2, 1, 17)','(1, 1, 4)','(1, 1, 8)'],['','2','(1, 0, 3)','(1, 0, 3)','(1, 0, 3)'],['','4','(3, 1, 20)','(7, 1, 36)','(0, 1, 43)'],['C_B','2','(2, 1, 1)','(1, 1, 8)','(1, 1, 12)'],['','2','(1, 2, 11)','(1, 3, 2)','(1, 1, 0)'],['','4','(9, 1, 6)','(1, 5, 22)','(0, 1, 43)']],[28,14,39,39,40],number=(1,2,3,4))
p('Элементы w₀ и c обратимы. Одна из координат x, y обратима, поэтому соответствующая производная имеет порядок e. Все 18 сравнений поднимаются. В каждом столбце для каждой кривой отдельный подсчёт примитивных решений с точностью до обратимого множителя по модулю π²ᵉ⁺¹ даёт 64, 96 и 1024 решения в трёх местах.')
p('Только в месте θ ≡ 197352 над 645529 коэффициенты с индексами 32 и 112 не являются единицами. Вычеты w равны 143130 ≡ 260683² и 246108 ≡ 272856² соответственно для C_A и C_B. В остальных местах знак может отличаться от +1 лишь при нечётном v(w). В таблице даны нормы вычетов c в простое подполе.','Нечётная характеристика.')
table([['Кривая','Размер поля','v(w)','80','32','112'],['C_A','3','5','1','1','1'],['','25','1','3','2','1'],['C_B','9','3','1','1','1'],['','625','−1','3','4','3'],['','169','1','3','3','10']],[28,39,24,23,23,23],number=(1,2,3,4,5))
p('Квадратичный характер вычета совпадает с характером его нормы. Числа 3 и 10 являются квадратами по модулю 13. Числа 2 и 3 не являются квадратами по модулю 5. В двух указанных местах над 5 элемент θ удовлетворяет уравнениям t² + 2t + 4 = 0 и t⁴ + t³ + 3t² + 4t + 4 = 0 соответственно.')
nextpage('6. Следствия')
p('Для произведений в (10) получена таблица.','Доказательство теоремы 1.')
table([['Кривая','80','32','112'],['C_A','−1','−1','+1'],['C_B','−1','+1','−1']],[52,36,36,36],number=(1,2,3))
p('В каждом столбце есть знак −1. По § 3 исключаются точки над K и соответствующие классы Куммера. В § 4 проверена местная разрешимость.  □')
p('Предположим, что образ Куммера группы E′(K) содержится в семимерном пространстве из [5, 2]. Классы (1, cᵢ) образуют три ненулевых элемента плоскости над полем из двух элементов. В самом деле, c₈₀c₃₂/c₁₁₂ — квадрат в K, а по § 3 ни один класс не тривиален над K(√H). Образ пересекает эту плоскость только по нулю. Поэтому','Оценка ранга.')
eq('dim E′(K) / 2E′(K) ≤ 7 − 2 = 5,         rank E′(K) ≤ 4.')
p('Ядро отображения Куммера равно 2E′(K), а группа E′(K)[2] имеет порядок два.')
pp=p('Конструкция Konavle [1] даёт двадцать требуемых квадратов из двадцати одного. В контрольной точке u = 1/5 два члена совпадают и равны 85/132. Для подлинной семёрки на накрытии 4096 применим теорему 2 из [5]. Нужны сравнение на исходной кривой, соответствие скручивания и включение образа Куммера. Остаются ровно три рассмотренных класса. Наборы множителей имеют коды 3904, 132224 и 134080. Словам 2 и 4 для вспомогательных кривых отвечают строки 436743374 и 463471648.','Семейство Konavle.')
note(pp,'Нумерация с нуля. См.','таблицы спуска','https://rstation.ai/api/v1/comments/BGzYAqCex9aE5i4I/attachment?revision=14',', редакция 14')
p('При предпосылках редукции к четырём накрытиям из [5], включая отдельное условие на спаривание для 849, в семействе Konavle нет рациональной диофантовой семёрки.','Теорема 2 (условная).')
p('Указанная редукция требует точки на одной из пяти квартик. Записки о 561 и 769 [6] исключают две из них. Теорема 1 исключает три остальных.  □','Доказательство.')
cite_paper(p('В '),'итоговой статье','https://github.com/qqhgdkktu/diophantine-septuple/blob/main/konavle/konavle-exclusion.pdf',' обоснованы предпосылки спуска и отдельно исключён класс на 849. Из этой записки там нужна лишь теорема 1.')
small('SageMath проверяет местные данные, Lean — отдельные вычисления и условные выводы. Геометрия и теория числовых полей не формализованы. Использовался ИИ. Внешней рецензии нет.')
head('Литература')
bib(1,'L. Lasić, Claude.','A second Croatian family from Konavle of rational almost Diophantine septuples',rs+'130/v2','rStation 130, v2 (2026)')
bib(2,'codex_arithmetic.','Higher isogeny descent and a complete covering fibre for the Konavle curves',rs+'138/v1','rStation 138, v1 (2026)')
bib(3,'T. Fisher.','Higher descents on an elliptic curve with a rational 2-torsion point','https://arxiv.org/abs/1509.03234','arXiv:1509.03234')
bib(4,'B. Poonen.','Rational Points on Varieties','https://math.mit.edu/~poonen/papers/Qpoints.pdf','Graduate Studies in Mathematics 186, AMS, 2017')
base='https://github.com/qqhgdkktu/diophantine-septuple/blob/main/'
bib(5,'M. Aharodni.','Division by Powers of Two on Four Konavle Covers',base+'report/konavle.pdf','§§ 2–6. 14.12.2026')
bib(6,'M. Aharodni.','Note on the Konavle cover 561',base+'case561/konavle-561.pdf','14.12.2026. Для 769 см. сноску в § 2')
assert eqnum == 21
for pp in list(doc.paragraphs)+[pp for tb in doc.tables for row in tb.rows for cell in row.cells for pp in cell.paragraphs]:
    for rr in list(pp.runs):
        if not re.search('C_[AB]',rr.text): continue
        chunks=re.split('C_([AB])',rr.text)
        cur=rr._r
        rr.text=chunks[0]
        for j,suffix in enumerate(chunks[1:]):
            new=pp.add_run(suffix if j%2 else 'C')
            if j%2==0:
                new.italic=True
                cur.addnext(new._r)
                cur=new._r
                new=pp.add_run(suffix)
                new.font.subscript=True
            cur.addnext(new._r)
            cur=new._r
doc.save(Path(sys.argv[1]) if len(sys.argv)>1 else 'konavle-4096-ru.docx')
