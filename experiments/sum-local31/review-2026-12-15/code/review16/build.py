"""Typeset mathematical content with XeLaTeX and assemble the PDF with ReportLab.
Needs PT Sans / PT Serif, DejaVu Sans, Python reportlab + pypdf and TeX Live."""
from pathlib import Path
from reportlab.pdfgen.canvas import Canvas
from reportlab.pdfbase import pdfmetrics as fm
from reportlab.pdfbase.ttfonts import TTFont
from reportlab.lib.colors import HexColor
from pypdf import PdfReader, PdfWriter
import os, subprocess, json, math

base=Path(__file__).resolve().parent
work=base/'tmp/pdfs'
work.mkdir(parents=True,exist_ok=True)
out=base/'output/pdf'
out.mkdir(parents=True,exist_ok=True)
fn='linear-theory-review.pdf'
ttfs=Path(os.environ.get('DEJAVU','/usr/share/fonts/truetype/dejavu'))
for tag,name in [('r','DejaVuSans'),('b','DejaVuSans-Bold')]:
    fm.registerFont(TTFont(tag, str(ttfs/(name+'.ttf'))))
navy='#0E263D'
teal='#036E62'
muted='#425F74'
line='#B9CFD1'
dim='#E8EFF2'
def label(c,x,y,text,size=10,bold=False,color=navy,align='left',width=None):
    tag='b' if bold else 'r'
    assert all(ord(ch) in fm.getFont(tag).face.charWidths for ch in text),text
    w=fm.stringWidth(text,tag,size)
    if width is not None:
        assert w<=width,(text,w,width)
    c.setFillColor(HexColor(color))
    c.setFont(tag,size)
    if align=='right':
        x-=w
    c.drawString(x,y,text)
data=json.loads((base/'tests.json').read_text())
window=data['actual_windows']
draw=Canvas(str(work/'window-plot.pdf'),pagesize=(482,85),invariant=1)
label(draw,0,70,'Шанс хотя бы одного совпадения ключа и прохождения фильтра',10.4,True)
label(draw,481,70,'537 проб',9,False,muted,'right')
for i,(method,val,kind,color) in enumerate([
    ('Все смещения',window['any_offset_upper'],'≤','#356597'),
    ('Свежие позиции',window['at_least_one_with_fresh_subsets'],'≈',teal)]):
    y=45-i*23
    label(draw,0,y,method,9.7,False,navy)
    draw.setFillColor(HexColor(dim));draw.rect(108,y-1,280,10,fill=1,stroke=0)
    draw.setFillColor(HexColor(color));draw.rect(108,y-1,280*val/.6,10,fill=1,stroke=0)
    label(draw,481,y,kind+' '+f'{100*val:.3f}'.replace('.',',')+' %',10.7,True,color,'right')
for val in [0,20,40,60]:
    label(draw,114+280*val/60,3,str(val)+' %',7.5,False,muted,'right')
draw.showPage();draw.save()
with open(work/'compile.txt','w') as f:
    subprocess.run(['xelatex','-no-shell-escape','-interaction=nonstopmode','-halt-on-error',
                    str(base/'math.tex')],cwd=work,check=True,stdout=f,stderr=subprocess.STDOUT)
src=PdfReader(work/'math.pdf')
headings=[
    ('Выводы','Что доказано про время и память'),
    ('Проверка разделов 01–05','От одного прохода до первой находки'),
    ('Дополнение к доказательству','Почти равномерный выбор базиса'),
    ('Проверка на матрице длины 1200','Те же сравнения с меньшей таблицей'),
    ('Граница применимости','Как выбор позиций меняет охват'),
    ('Продолжение исследования','Как часто перестраивать базис'),
    ('Продолжение исследования','Четыре списка и показатель времени')]
print('Body pages',len(src.pages))
for i,p in enumerate(src.pages):
    v=p.extract_text().replace('\n',' ')
    print(i+1,len(v),v[:48],v[-47:])
assert len(src.pages)==len(headings)
w,h=[float(x) for x in [src.pages[0].mediabox.width,src.pages[0].mediabox.height]]
l=20*72/25.4
r=w-l
hdr=Canvas(str(work/'outline.pdf'),pagesize=(w,h),invariant=1)
for i,(part,title) in enumerate(headings,1):
    hdr.setStrokeColor(HexColor(line));hdr.setLineWidth(.65)
    hdr.line(l,h-50,r,h-50);hdr.line(l,47,r,47)
    label(hdr,l,h-40,'ЛИНЕЙНЫЕ КОДЫ    /    ПРОВЕРКА ДОКАЗАТЕЛЬСТВ',8.4,True,teal,width=271)
    label(hdr,r,h-40,part,8.4,False,muted,'right',194)
    label(hdr,l,h-82,title,20.4,True,width=r-l)
    label(hdr,l,29,'Независимая проверка    /    16 декабря 2026',8.1,False,muted)
    label(hdr,r,29,str(i)+'   /   '+str(len(headings)),8.8,True,teal,'right')
    hdr.showPage()
hdr.save()
overlay=PdfReader(work/'outline.pdf')
pdf=PdfWriter()
pdf.add_metadata({'/Title':'Линейные коды. Проверка оценок времени и памяти','/Author':'Проверка математических черновиков'})
for i,p in enumerate(src.pages):
    p.merge_page(overlay.pages[i])
    pdf.add_page(p)
    pdf.add_outline_item(headings[i][1],i)
pdf.write(out/fn)
res=PdfReader(out/fn)
assert len(res.pages)==len(headings) and len(res.outline)==len(headings)
assert len(res.pages[0].get('/Annots',[]))>=1
for i,p in enumerate(res.pages):
    text=p.extract_text()
    assert headings[i][1] in text and '\ufffd' not in text
print(out/fn)
