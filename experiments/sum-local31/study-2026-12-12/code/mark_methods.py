import matplotlib as mpl
mpl.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.text import Text
from matplotlib.figure import Figure
from matplotlib.transforms import Bbox
from pathlib import Path
import os,re,runpy,sys,shutil
here=Path.cwd()
src=next(Path('../../outputs').resolve().glob('01a*'))
dest=src/'marked'
dest.mkdir(exist_ok=True)
orig=Figure.savefig
rx=re.compile(r'\b(local31|support11|support|prior22|SD|SUM|MLP|Наш метод)\b')
def save(self,f,*args,**opts):
 if not getattr(self,'marked',False):
  self.canvas.draw()
  for ax in self.axes:
   labels=[v.get_text() for v in ax.get_yticklabels()]
   if any(rx.search(s) for s in labels):ax.set_yticks(ax.get_yticks(),[rx.sub(lambda m:m[0]+r"$^{\dagger}$",s)for s in labels])
  for t in self.findobj(Text):
   s=t.get_text()
   if not rx.search(s) or "dagger" in s:continue
   v=rx.sub(lambda m:('local31' if m[0]=='Наш метод' else m[0])+r'$^{\dagger}$',s)
   t.set_text(v)
   if s.startswith('SUM находит'):t.set_fontsize(18)
  w,h=self.get_size_inches()
  self.add_artist(plt.Line2D([.034,.967],[.003,.003],transform=self.transFigure,color='#c3d0d6',lw=.7))
  self.text(.034,-.228/h,'†  — методы нашей группы',weight='bold',color='#145c61',size=11)
  self.marked=True
 w,h=self.get_size_inches()
 opts['bbox_inches']=Bbox.from_bounds(0,-.34,w,h+.34)
 orig(self,dest/Path(f).name,*args,**opts)
Figure.savefig=save
for s in ['mentorpic','curves18','scale-by-rate','frontier','plot14','plot0526','nowfig','finalweb','trend14','live1519']:
 os.chdir(here)
 if (src/(s+'.py')).exists():os.chdir(src)
 print('BUILD',s,flush=True)
 runpy.run_path(str(Path(s+'.py').resolve()))
 plt.close('all')
