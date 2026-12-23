"""Create the empirical first-hit plot from hits.csv with ReportLab."""
import math,csv,os,sys
from pathlib import Path
from reportlab.pdfgen.canvas import Canvas
from reportlab.lib.colors import HexColor as H
from reportlab.pdfbase import pdfmetrics
from reportlab.pdfbase.ttfonts import TTFont
data=list(csv.DictReader(open('hits.csv')))
assert len(data)==120 and all(x['hit']=='1' for x in data)
for name,font in [('regular','DejaVuSans'),('bold','DejaVuSans-Bold')]:
    pdfmetrics.registerFont(TTFont(name,str(Path(sys.argv[1])/(font+'.ttf'))))
w,h=477,186
x0,y0,x1,y1=36,32,461,157
teal='#00775c';blue='#254976';dim='#496277';dark='#13314a'
pdf=Canvas('curve.pdf',pagesize=(w,h),invariant=True)
pdf.setTitle('Доля запусков, достигших порога')
def X(x):return x0+(x1-x0)*x/5
def Y(y):return y0+(y1-y0)*y
def line(x,y,xp,yp,c='#D6E2E9',lw=.56):
    pdf.setStrokeColor(H(c));pdf.setLineWidth(lw);pdf.line(x,y,xp,yp)
def label(x,y,t,col=dim,sz=8.6,al='l',f='regular'):
    pdf.setFillColor(H(col));pdf.setFont(f,sz)
    {'l':pdf.drawString,'c':pdf.drawCentredString,'r':pdf.drawRightString}[al](x,y,t)
for i in [0,.25,.5,.75,1]:
    line(x0,Y(i),x1,Y(i));label(x0-5,Y(i)-3,str(int(i*100))+'%',al='r')
for i in [0,.5,1,2,3,4,5]:
    line(X(i),y0,X(i),y1);label(X(i),y0-12,str(i).replace('.',','),al='c')
label((x0+x1)/2,4,'Накопленное ожидаемое число попаданий',dark,9,'c')
line(x0,175,x0+17,175,teal,1.9);label(x0+22,172,'Наблюдения на 120 стартах',teal,9,'l','bold')
pdf.setDash(4,2);line(275,175,294,175,blue,1.4);pdf.setDash();label(299,172,'Пуассоновский прогноз',blue,9,'l','bold')
def path(points,c,lw):
    obj=pdf.beginPath();obj.moveTo(*points[0])
    for xy in points[1:]:obj.lineTo(*xy)
    pdf.setStrokeColor(H(c));pdf.setLineWidth(lw);pdf.drawPath(obj)
pdf.setDash(4,2);path([(X(i/150),Y(-math.expm1(-i/150)))for i in range(751)],blue,1.25);pdf.setDash()
p=[(x0,y0)]
for j,u in enumerate(sorted(float(a['exposure'])for a in data)):
    p.append((X(u),Y(j/120)));p.append((X(u),Y((j+1)/120)))
p.append((x1,y1));path(p,teal,1.5)
line(X(1),y0,X(1),Y(79/120),'#a6bbc9',1.)
pdf.setFillColor(H(teal));pdf.circle(X(1),Y(79/120),2.7,stroke=0,fill=1)
line(X(1)+2,Y(79/120)-3,X(1.38),Y(.45),teal,.7)
label(X(1.41),Y(.45)-3,'79 из 120',teal,10,'l','bold')
pdf.showPage();pdf.save()
