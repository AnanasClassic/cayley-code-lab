from pathlib import Path as P
import pymupdf as pdf,zipfile
d=next(P('../../outputs').glob('01a*'))/'marked'
fs=list(d.glob('*.pdf'))
for f in fs:
 doc=pdf.open(f);text=doc[0].get_text();assert 'методы нашей группы' in text and text.count('†')>=2,f
 assert (d/(f.stem+'.png')).exists()
print(len(fs))
doc=pdf.open()
for stem in ['mentor-sum','speed-curves','speed-exact','speed-target','speed-common','pareto-1804','scale-by-rate']:
 doc.insert_pdf(pdf.open(d/(stem+'.pdf')))
dst=d.parent/'mentor-results.pdf'
doc.save(dst,garbage=4,deflate=True)
assert len(pdf.open(dst))==7
with zipfile.ZipFile(d.parent/'figures-marked.zip','w',compression=8)as z:
 for f in list(d.iterdir())+[dst]:z.write(f,f.name)
with zipfile.ZipFile(d.parent/'figures-marked.zip')as z:assert not z.testzip(); print(len(z.namelist()))
