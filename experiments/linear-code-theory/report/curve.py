"""Rebuild the vector illustration with ReportLab. Run from the report folder."""
from pathlib import Path
import sys, os
from reportlab.pdfgen.canvas import Canvas
from reportlab.lib.colors import HexColor
from reportlab.pdfbase import pdfmetrics
from reportlab.pdfbase.ttfonts import TTFont
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'checks'))
from parameters import f,inv_h,optimum,a


def fontfile(bold):
    custom=os.environ.get('FIG_FONT_BOLD' if bold else 'FIG_FONT_REGULAR')
    if custom:
        return Path(custom)
    choices=[
        Path('/System/Library/Fonts/Supplemental')/('Arial Bold.ttf' if bold else 'Arial.ttf'),
        Path('/usr/share/fonts/truetype/dejavu')/('DejaVuSans-Bold.ttf' if bold else 'DejaVuSans.ttf'),
    ]
    return next(p for p in choices if p.is_file())


def make():
    for tag,bold in [('Regular',False),('Bold',True)]:
        pdfmetrics.registerFont(TTFont(tag,str(fontfile(bold))))
    c=Canvas(str(Path(__file__).with_name('curve.pdf')),pagesize=(480,170),invariant=1)
    c.setTitle('Зависимость показателя времени от памяти для четырех списков')
    ink='#193047'
    muted='#405d72'
    green='#006c62'
    grid='#d5e1e5'
    gold='#a64814'
    x=lambda u:46+412*u/.02
    y=lambda v:32+106*(v-.115)/.005
    def label(u,v,t,fmt='Regular',sz=9,color=ink,align='left'):
        c.setFont(fmt,sz)
        c.setFillColor(HexColor(color))
        {'left':c.drawString,'center':c.drawCentredString,'right':c.drawRightString}[align](u,v,t)
    def line(x0,y0,x1,y1,col=grid,w=.6):
        c.setStrokeColor(HexColor(col))
        c.setLineWidth(w)
        c.line(x0,y0,x1,y1)
    label(0,156,'Показатель времени',fmt='Bold',sz=10)
    label(480,156,'Скорость кода 1/2   •   Поиск минимального слова',color=muted,align='right')
    p0=optimum()
    mu0=a(p0)*.5
    for i in range(6):
        v=.115+i*.001
        line(46,y(v),458,y(v))
        label(39,y(v)-3,f'{v:.3f}'.replace('.',','),align='right',color=muted)
    for u in [0,.005,.01,.015,.02]:
        line(x(u),29,x(u),32,muted)
        label(x(u),17,'0' if u==0 else f'{u:.3f}'.replace('.',','),align='center',color=muted)
    label(252,2,'Показатель памяти  μ    •    двоичный логарифм числа битов памяти, делённый на n',sz=9,color=muted,align='center')
    mu_end=f(p0,a(p0))
    c.setDash(3,2)
    line(x(mu0),32,x(mu0),y(.119),gold,.85)
    c.setDash()
    path=c.beginPath()
    for i in range(301):
        mu=.02*i/300
        p=.5*inv_h(8*mu) if mu<mu0 else p0
        (path.moveTo if i==0 else path.lineTo)(x(mu),y(f(p,a(p))))
    c.setStrokeColor(HexColor(green))
    c.setLineWidth(2.2)
    c.drawPath(path)
    for u,v in [(0,f(0,0)),(mu0,mu_end)]:
        c.setFillColor(HexColor(green))
        c.circle(x(u),y(v),2.9,stroke=0,fill=1)
    label(59,131,'0,119865',fmt='Bold',color=green)
    label(x(mu0)-6,y(.119)-4,'Насыщение при 0,016586',fmt='Bold',color=gold,align='right')
    label(453,y(mu_end)+7,'0,115468',fmt='Bold',color=green,align='right')
    c.showPage()
    c.save()


if __name__=='__main__':
    make()

