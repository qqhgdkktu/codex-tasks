"""Generate the Russian research note. Usage: python paper/report.py OUTDIR [--parity | --unrestricted]."""
from pathlib import Path
from datetime import datetime, timezone
import re, subprocess, sys, tempfile, os
from docx import Document
from docx.oxml import OxmlElement as O, parse_xml
from docx.oxml.ns import qn, nsdecls
from docx.opc.constants import RELATIONSHIP_TYPE as RT, CONTENT_TYPE as CT
from docx.opc.part import XmlPart
from docx.opc.packuri import PackURI
from docx.shared import Inches, Pt, RGBColor, Mm
from docx.enum.text import WD_ALIGN_PARAGRAPH as Align, WD_TAB_ALIGNMENT as Tabs
from docx.enum.style import WD_STYLE_TYPE
from reportlab.pdfgen.canvas import Canvas
from reportlab.pdfbase import pdfmetrics
from reportlab.pdfbase.ttfonts import TTFont
from reportlab.lib.colors import HexColor

unrestricted='--unrestricted' in sys.argv[2:]
parity=unrestricted or '--parity' in sys.argv[2:]
out=Path(sys.argv[1]);out.mkdir(exist_ok=True,parents=True)
root=Path(__file__).resolve().parents[1]
repo='https://github.com/qqhgdkktu/depolarizing-threshold'
font='Times New Roman'
author='Mikita Aharodni'
navy='1B405B'
def fontpath():
    if os.getenv('TNR'):
        return os.environ['TNR']
    return '/System/Library/Fonts/Supplemental/Times New Roman.ttf'

pdfmetrics.registerFont(TTFont('TNR',fontpath()))
doc=Document()
sec=doc.sections[0]
sec.page_width=Mm(210);sec.page_height=Mm(297)
sec.different_first_page_header_footer=True
sec.left_margin=sec.right_margin=Mm(25)
sec.top_margin=Mm(21);sec.bottom_margin=Mm(26)
sec.header_distance=Mm(10);sec.footer_distance=Mm(13)
for st,size,bold in [('Normal',11,False),('Title',17,True),('Heading 1',14,True),('Heading 2',12,True),('Caption',10.5,False),('Footnote Text',10,False),('Header',10,False),('Footer',10,False)]:
    s=doc.styles[st] if st in doc.styles else doc.styles.add_style(st,WD_STYLE_TYPE.PARAGRAPH)
    s.font.name=font;s.font.size=Pt(size);s.font.bold=bold;s.font.italic=False
    s.font.color.rgb=RGBColor.from_string('000000')
    f=s.paragraph_format;f.space_after=Pt(5 if st not in ('Footnote Text','Footer','Header') else 1)
    f.line_spacing=Pt(13.55) if st=='Normal' else 1.08
    if st=='Normal': f.alignment=Align.JUSTIFY
    if st in ['Header','Footer','Heading 1','Heading 2','Title','Footnote Text','Caption']:f.alignment=Align.LEFT
    f.space_before=Pt(8 if st=='Heading 2' else 15 if st=='Heading 1' else 0)
    if st.startswith('Heading') or st=='Title': f.keep_with_next=True
    for b in s.element.xpath('./w:pPr/w:pBdr'): b.getparent().remove(b)
    for r in s.element.xpath('./w:rPr/w:rFonts'):
        for a in list(r.attrib):
            if 'theme' in a.lower(): del r.attrib[a]
        for k in ('ascii','hAnsi','cs','eastAsia'):r.set(qn('w:'+k),font)
    for a in ('spacing','kern'):
        for el in s.element.xpath('./w:rPr/w:'+a):el.getparent().remove(el)
# Remove template-specific preview/usage statistics. Word regenerates them.
package=doc.part.package
for key, rel in list(package.rels.items()):
    if rel.reltype.endswith(('/thumbnail','/extended-properties')):
        del package.rels[key]
pr=doc.core_properties
pr.created=pr.modified=datetime.now(timezone.utc)
pr.author=author;pr.last_modified_by=author;pr.comments='';pr.title='Квантовая пропускная способность кубитного деполяризующего канала'
pr.subject='Кубитный канал без вспомогательной связи. Задача C11'
pr.keywords='qubit depolarizing channel, quantum capacity, C11, coherent information, Lean 4'
if parity:
    pr.title='Три использования деполяризующего канала. Точный порог при фиксированной чётности'
    pr.subject='Квадратичный критерий и нижняя граница порога неассистированной пропускной способности'
    pr.keywords='qubit depolarizing channel, quantum capacity, C11, parity, Lean 4'
if unrestricted:
    pr.title='Точный порог квадратичного критерия для трёх использований деполяризующего канала'
    pr.subject='Произвольные входные состояния и строгая оценка верности передачи запутанности'
    pr.keywords='qubit depolarizing channel, quantum capacity, C11, entanglement fidelity, Lean 4'
def make(tag,**attrs):
    o=O(tag)
    for k,v in attrs.items():o.set(qn('w:'+k),str(v))
    return o
def run(text,size=10,color=None,super=False):
    r=O('w:r');rp=O('w:rPr');r.append(rp)
    rp.append(make('w:rFonts',ascii=font,hAnsi=font))
    rp.append(make('w:sz',val=size*2))
    if color:rp.append(make('w:color',val=color))
    if super:rp.append(make('w:vertAlign',val='superscript'))
    if text:
        t=O('w:t');t.set(qn('xml:space'),'preserve');t.text=text;r.append(t)
    return r
def link(p,part,text,url,size=10):
    h=O('w:hyperlink');h.set(qn('r:id'),part.relate_to(url,RT.HYPERLINK,is_external=True))
    h.append(run(text,size,'165777'));p.append(h)
def tab(p):
    p.add_run()._r.append(make('w:ptab',alignment='right',relativeTo='margin',leader='none'))
def border(p,side,color,width,space):
    br=O('w:pBdr')
    br.append(make('w:'+side,val='single',sz=width,space=space,color=color))
    p._p.get_or_add_pPr().append(br)
head=sec.header.paragraphs[0]
head.paragraph_format.tab_stops.clear_all()
head.paragraph_format.tab_stops.add_tab_stop(Mm(160),Tabs.RIGHT)
head.add_run('Три использования деполяризующего канала' if parity else 'Пропускная способность деполяризующего канала').font.color.rgb=RGBColor.from_string(navy)
doc.styles['Header'].paragraph_format.tab_stops.clear_all()
head.add_run().add_tab();head.add_run(author)
border(head,'bottom','222222',4,1)
for f in [sec.footer,sec.first_page_footer]:
    foot=f.paragraphs[0]
    foot.alignment=Align.CENTER
    foot._p.append(make('w:fldSimple',instr='PAGE'))
footnotes=parse_xml('<w:footnotes '+nsdecls('w','r')+'/>')
fnpart=XmlPart(PackURI('/word/footnotes.xml'),CT.WML_FOOTNOTES,footnotes,doc.part.package)
doc.part.relate_to(fnpart,RT.FOOTNOTES)
for i,typ in [(-1,'separator'),(0,'continuationSeparator')]:
    a=make('w:footnote',id=i,type=typ);footnotes.append(a)
    k=O('w:p');a.append(k);r=O('w:r');k.append(r);r.append(O('w:'+typ))
def cite(p,title,url,where):
    num=len(footnotes)-1
    b=run('',10,super=True);b.append(make('w:footnoteReference',id=num));p._p.append(b)
    n=make('w:footnote',id=num);footnotes.append(n)
    q=O('w:p');n.append(q);props=O('w:pPr');q.append(props)
    props.append(make('w:pStyle',val=doc.styles['Footnote Text'].style_id))
    r=run('',10,super=True);r.append(O('w:footnoteRef'));q.append(r);q.append(run(' '))
    link(q,fnpart,title,url);q.append(run(where))
def par(text,ref=None,style='Normal'):
    text=text.replace('q = ','q = ').replace('M = ','M = ').replace('Q > ','Q > ').replace(' × 10',' × 10')

    if '\n**Доказательство.' in text:
        intro,proof=text.split('\n',1)
        par(intro).paragraph_format.keep_with_next=True
        return par(proof,ref,style)
    p=doc.add_paragraph(style=style)
    if style=='Normal':p.alignment=Align.JUSTIFY
    for part in re.split(r'(\*\*.*?\*\*)',text):
        if part.startswith('**'):p.add_run(part[2:-2]).bold=True
        elif part and parity:
            for fragment in re.split(r'([qs][ₐᵦₚ])',part):
                if not fragment: continue
                if re.fullmatch(r'[qs][ₐᵦₚ]',fragment):
                    p.add_run(fragment[0])
                    p.add_run({'ₐ':'A','ᵦ':'B','ₚ':'p'}[fragment[1]]).font.subscript=True
                else:
                    p.add_run(fragment)
        elif part:p.add_run(part)
    if ref: cite(p,*ref)
    return p
def page(title):
    p=par(title,style='Heading 1')
    p.paragraph_format.keep_with_next=True
def sub(title):par(title,style='Heading 2')
def mrun(s):
    r=O('m:r');mp=O('m:rPr');r.append(mp)
    st=O('m:sty');st.set(qn('m:val'),'p');mp.append(st)
    t=O('m:t');t.set(qn('xml:space'),'preserve');t.text=s;r.append(t);return r
equations=0
def eq(s,boxed=False):
    global equations
    equations+=1
    p=doc.add_paragraph();p.alignment=Align.LEFT;p.paragraph_format.space_before=Pt(1)
    p.paragraph_format.space_after=Pt(6);p.paragraph_format.line_spacing=1.1
    p.paragraph_format.tab_stops.add_tab_stop(Mm(80),Tabs.CENTER)
    p.paragraph_format.tab_stops.add_tab_stop(Mm(160),Tabs.RIGHT)
    p.add_run().add_tab()
    m=O('m:oMath');p._p.append(m)
    if boxed:
        p._p.getparent().remove(p._p)
        t=doc.add_table(rows=1,cols=3);t.autofit=False
        for i,w in enumerate((17,126,17) if parity else (60,40,60)):
            t.columns[i].width=Mm(w);t.cell(0,i).width=Mm(w)
        center=t.cell(0,1)
        br=O('w:tcBorders')
        for side in ['top','right','bottom','left']:
            br.append(make('w:'+side,val='single',sz=5,color='000000'))
        center._tc.get_or_add_tcPr().append(br)
        p=center.paragraphs[0];p.alignment=Align.CENTER
        num=t.cell(0,2).paragraphs[0];num.alignment=Align.RIGHT;num.add_run('('+str(equations)+')')
        for q in (p,num):
            q.paragraph_format.line_spacing=1.1
            q.paragraph_format.space_before=Pt(3)
            q.paragraph_format.space_after=Pt(3)
        p._p.append(m)
    offset=0
    for match in re.finditer(r'([A-Za-z0-9α-ωΑ-ΩℓΔσ𝒜∑)\]])([_^])\{([^}]+)\}',s):
        if match.start()>offset:m.append(mrun(s[offset:match.start()]))
        sym,mode,label=match.groups();typ='sub' if mode=='_' else 'sup'
        q=O('m:s'+typ.capitalize());e=O('m:e');e.append(mrun(sym));q.append(e)
        x=O('m:'+typ);x.append(mrun(label));q.append(x);m.append(q)
        offset=match.end()
    if offset<len(s):m.append(mrun(s[offset:]))
    if parity and any(mark in ''.join(n.text or '' for n in m.iter(qn('m:t'))) for mark in ('_{','^{','{','}')):
        raise ValueError(f'Unprocessed math in {s}')
    if not boxed:p.add_run('\t('+str(equations)+')')
def table(rows,widths):
    widths=[w*160/25.4/sum(widths) for w in widths]
    t=doc.add_table(rows=0,cols=len(widths));t.autofit=False
    for col,w in zip(t.columns,widths):col.width=Inches(w)
    br=O('w:tblBorders')
    for el in ('top','bottom','insideH'):
        br.append(make('w:'+el,val='single',sz=5,color='CFD8DE'))
    t._tbl.tblPr.append(br)
    for i,vals in enumerate(rows):
        row=t.add_row();pr=row._tr.get_or_add_trPr();pr.append(O('w:cantSplit'))
        if i==0:pr.append(O('w:tblHeader'))
        for j,(cell,w,txt) in enumerate(zip(row.cells,widths,vals)):
            cell.width=Inches(w)
            p=cell.paragraphs[0];p.paragraph_format.space_before=Pt(4);p.paragraph_format.space_after=Pt(4)
            p.paragraph_format.line_spacing=1.03;p.alignment=Align.LEFT
            if j==1 or (parity and len(widths)==4 and j==3):p.alignment=Align.RIGHT
            r=p.add_run(txt);r.font.size=Pt(11);r.bold=i==0
            if i==0:cell._tc.get_or_add_tcPr().append(make('w:shd',fill='E8EFF2'))
def figure(low):
    with tempfile.TemporaryDirectory() as d:
        path=Path(d)/'scale'
        c=Canvas(str(path)+'.pdf',pagesize=(466,117),invariant=True)
        a,b=.18,.26
        x=lambda q:15+436*(q-a)/(b-a)
        def label(y,q,s,color,sz=11):
            c.setFillColor(HexColor(color));c.setFont('TNR',sz);c.drawCentredString(x(q),y,s)
        for l,h,col in [(a,low,'#17715D'),(low,.25,'#CCD7DC'),(.25,b,'#833C33')]:
            c.setFillColor(HexColor(col));c.rect(x(l),51,x(h)-x(l),9,fill=1,stroke=0)
        for j in range(9):
            q=.18+.01*j;c.setStrokeColor(HexColor('#5A717F'))
            c.line(x(q),46,x(q),49)
            label(33,q,f'{q:.2f}'.replace('.',','),'#394F5D',10)
        for q,col,text in [(low,'#105F4E','Положительная скорость'),(.25,'#833C33','Нулевая скорость')]:
            c.setStrokeColor(HexColor(col));c.line(x(q),50,x(q),78)
            label(81,q,('%g'%q).replace('.',','),col,13)
            label(100,q,text,col,11)
        label(66,(low+.25)/2,'Порог пока неизвестен','#334B57',11)
        label(8,.22,'Суммарная вероятность ошибки Паули, q','#253C48',11)
        c.showPage();c.save()
        subprocess.run(['pdftoppm','-png','-r','300','-singlefile',str(path)+'.pdf',str(path)],check=True)
        p=doc.add_paragraph();p.paragraph_format.line_spacing=1.0;p.paragraph_format.space_after=Pt(0)
        p.paragraph_format.keep_with_next=True
        img=p.add_run().add_picture(str(path)+'.png',width=Mm(159.5))
        img._inline.docPr.set('descr','Шкала значений q от 0,18 до 0,26. Серым обозначена область неопределённости.')
yu=('Yi Yu, «Positive quantum capacity…»','https://zenodo.org/records/25074864',', версия 2, § 3, табл. 1 и приложение A.')
ah=('R. G. Ahmed et al., «A depolarizing choir sings in Gaussian harmony»','https://arxiv.org/pdf/2609.39747v3#page=4',', версия 3, теорема 6, с. 4–5.')
henry=('K. Henry, «Improved Lower Bounds…»','https://zenodo.org/records/24990550',', теорема 3.1, таблица 2 и замечание на с. 6.')
lsd=('I. Devetak, «The private classical capacity and quantum capacity of a quantum channel»','https://arxiv.org/abs/quant-ph/0304127',', раздел о теореме кодирования.')
def source(filename,title,where=''):
    return title,repo+'/blob/main/'+filename,where or '.'
textfile='unrestricted_ru.py' if unrestricted else ('parity_ru.py' if parity else 'text_ru.py')
exec((Path(__file__).parent/textfile).read_text())
name='three-use-threshold' if unrestricted else ('three-use-parity' if parity else 'depolarizing-threshold')
doc.save(out/(name+'.docx'))
