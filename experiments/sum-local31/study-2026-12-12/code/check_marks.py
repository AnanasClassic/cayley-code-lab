from pathlib import Path as P
import fitz,zipfile
d=next(P('../../outputs').glob('01a*'))/'marked'
files=sorted(d.glob('*.pdf'))
for f in files:
 doc=fitz.open(f);pg=doc[0];print(f.stem,pg.get_text().count('†'),pg.get_text().splitlines()[-2:])
 if f.stem in ('mentor-sum','scale-by-rate','pareto-1804'):
  pg.get_pixmap(matrix=fitz.Matrix(.79,.79)).save('../tmp/m-'+f.stem+'.png')
