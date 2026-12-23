from earlynow import *
import matplotlib as mpl
mpl.use('Agg')
import matplotlib.pyplot as p
import numpy as np
from matplotlib.colors import LinearSegmentedColormap
mpl.rcParams.update({'font.size':11,'text.color':'#19354d','pdf.fonttype':42})
fig,axs=p.subplots(1,2,figsize=(13.4,7.4))
fig.subplots_adjust(left=.14,right=.975,top=.76,bottom=.17,wspace=.36)
fig.text(.04,.918,'WEB171   /   К 120 секундам у local31 остаются два промаха',fontsize=20,weight='bold')
fig.text(.04,.866,'14 декабря, 06:36 мск     •     169 из 171 матрицы     •     один полный старт каждого метода',fontsize=12)
names=['local31','QDistEvol','QDistRndMW','BP-OSD','Sisyphus','m4riRW 0','m4riRW 5','m4riRW A0','m4riRW Auto','prior22','SD','SUM','MLP']
ts=[.01,.1,1,10,120]
x=[[sum(hit(i,a,m)<=t for i,s,a in E)for t in ts] for m in M]
y=[]
with (out/'web171-0636.csv').open('w')as f:
 w=csv.writer(f);w.writerow(['id','seed','method','exact','reference','weight_1','weight_10','weight_120'])
 for i,s,a in G:
  for m in a:w.writerow([i,s,m,H[i]['exact'],H[i]['reference'],*[best(a,m,t)for t in [1,10,120]]])
for m in M:
 d=[best(a,'local')-best(a,m)for i,s,a in G]
 y.append([sum(v<0 for v in d),d.count(0),sum(v>0 for v in d),round(st.mean(d),3)])
for j,(ax,vals,title,cols)in enumerate(zip(axs,[x,y],['Нашли минимум  /  из 151','local31 против каждого метода  /  169'],[['10 мс','100 мс','1 с','10 с','120 с'],['Победы','Ничьи','Пораж.','Δ, бит']])):
 ax.set_title(title,loc='left',pad=14,fontsize=13,weight='bold')
 ax.set_xticks(range(len(cols)),cols);ax.xaxis.tick_top();ax.set_yticks(range(len(names)),names);ax.tick_params(length=0,pad=6)
 ax.set_xlim(-.5,len(cols)-.5);ax.set_ylim(len(names)-.5,-.5)
 for sp in ax.spines.values():sp.set_visible(False)
 for r,row in enumerate(vals):
  for c,val in enumerate(row):
   col=('#c7eee4' if val==151 else '#def1fb' if val>=145 else '#eff3f7')if not j else ('#c7eee4' if (c==0 and val or c==3 and val<0) else '#ffe1cf' if (c==2 and val or c==3 and val>0)else '#eff3f7')
   ax.add_patch(p.Rectangle((c-.5,r-.5),1,1,fc=col,ec='white',lw=2))
   a='—'if j and r==0 else f'{val:+.3f}'.replace('.',',') if j and c==3 else str(val)
   ax.text(c,r,a,ha='center',va='center',weight='bold' if r==0 or c==len(cols)-1 else 'normal')
fig.text(.04,.093,'Слева только матрицы с доказанным минимумом. Справа сравниваем лучший вес к 120 с на всех 169 матрицах.')
fig.text(.04,.048,'Δ = средний вес local31 минус средний вес соперника. Отрицательная разность в пользу local31. Остальные старты ещё идут.')
for ext in ['png','pdf']:fig.savefig(out/('web171-0636.'+ext),dpi=150)
for i,s,a in E:
 if hit(i,a,'local')>120:print(i,[(m,len(a[m]),best(a,m),a[m][-1][0]) for m in ['local','part','SD','rwAuto']])
