from pathlib import Path
import csv,pickle,statistics as st,collections as c
import matplotlib as mpl
mpl.use('Agg')
import matplotlib.pyplot as p
import numpy as np
out=next(Path('../../outputs').glob('01a*'))/'marked'
rows=pickle.load(open('../tmp/entries.pkl','rb'))
g=c.defaultdict(list)
meta={r['id']:r for r in __import__('json').load(open('common48.json'))}
for l,f,k,i,j,m,t,v,w in rows:
 g[l,f,k,m].append(v)
 if l=='COMMON48':g[l,meta[i]['block'],k,m].append(v)
 if l=='WEB171'and k=='exact':g[l,'all',k,m].append(v)
def calc(a):
 b=[t if t!=None else 120 for t in a]
 return [len(a),sum(x!=None for x in a),st.median(b),st.mean(b),sum(t<=.01 for t in b),sum(t<=1 for t in b)]
with (out/'times.csv').open('w')as h:
 w=csv.writer(h);w.writerow(['panel','family','target_type','method','runs','hits','median_capped_s','mean_capped_s','hits_10ms','hits_1s'])
 for key,a in sorted(g.items()):w.writerow([*key,*calc(a)])
ms=['SUM','local','MLP','SD','part','support','QDistEvol','QDistRndMW','rwAuto','Sisyphus','BP-OSD']
for key in [('WEB171',i,'exact')for i in ['all','CodeTables','LDPC','Legacy','Hernando']]+[('SCALE360','regular ¾','exact')]:
 print(key[1],[(m,z[1],round(z[2]*1000,2),round(z[3]*1000,2)) for m in ms if (a:=g.get((*key,m)))for z in [calc(a)]])
ink='#142e45';gray='#435e72';green='#086b62'
mpl.rcParams.update({'font.size':11,'text.color':ink,'pdf.fonttype':42,'axes.spines.top':False,'axes.spines.right':False,'axes.edgecolor':'#c9d5dd','xtick.color':gray,'ytick.color':gray})
names=['SUM†','local31†','MLP†','SD†','prior22†','support11†','QDistEvol','QDistRndMW','m4riRW Auto','Sisyphus','BP-OSD']
def save(fig,n):
 fig.text(.04,.027,'†  — методы нашей группы',color=green,weight='bold')
 for ext in ['png','pdf']:fig.savefig(out/(n+'.'+ext),dpi=155)
def table(ks,labels,title,sub,n,note):
 fig,ax=p.subplots(figsize=(15,8))
 fig.subplots_adjust(left=.04,right=.97,top=.797,bottom=.168)
 fig.text(.04,.926,title,size=21,weight='bold');fig.text(.04,.867,sub,color=gray,size=12)
 ax.axis('off');ax.set_xlim(-1.24,len(ks)-.5);ax.set_ylim(11.55,-.8)
 for r,name in enumerate(names,1):
  ax.text(-1.23,r,name,ha='left',va='center',weight='bold'if r==1 else 'normal',color=green if '†'in name else ink)
 for j,(key,label)in enumerate(zip(ks,labels)):
  ax.text(j,-.31,label,ha='center',va='center',weight='bold',fontsize=12)
  nr=len(g[(*key,'SUM')]);ax.text(j,.16,str(nr)+' зап.',ha='center',color=gray,fontsize=10)
  for r,m in enumerate(ms,1):
   a=g.get((*key,m))
   ax.add_patch(p.Rectangle((j-.495,r-.47),.99,.94,color='#d9f3ea'if r==1 else '#eff4f8' if r%2==0 else '#f9fbfc'))
   if not a:ax.text(j,r,'—',ha='center',va='center');continue
   N,K,t,*_=calc(a)
   v='>120 с' if K*2<N else (f'{t*1000:.2f} мс' if t<1 else f'{t:.2f} с').replace('.',',')
   ax.text(j,r-.075,v,ha='center',weight='bold',fontsize=11)
   ax.text(j,r+.315,f'{K} / {N}',ha='center',color=gray if K==N else '#a83919',fontsize=9.5)
 fig.text(.04,.108,'Медиана времени (промах = 120 с) и число попаданий. «>120 с» означает, что больше половины запусков не достигли цели. Прочерк — нет замера.',fontsize=10)
 fig.text(.04,.07,note,fontsize=10)
 save(fig,n)
exact=[('WEB171',f,'exact')for f in ['all','CodeTables','LDPC','Hernando','Legacy']]+[('SCALE360','regular ¾','exact')]
table(exact,['WEB171 вместе','CodeTables','LDPC','Hernando','Legacy','SCALE · рег. ¾'],'Время до доказанного минимума по группам','WEB171  /  153 матрицы × 3 старта. Отдельно — 60 регулярных матриц SCALE360 с k/n = ¾, один старт. Меньше время и больше попаданий — лучше.','speed-exact','Время включает запуск C++-процесса. Python-методы прогреты. На малых временах различия зависят от накладных расходов.')
other=[('WEB171','LDPC','upper'),('WEB171','Legacy','observed')]+[('SCALE360',f,'observed')for f in ['dense ¼','dense ½','dense ¾','regular ¼','regular ½']]
table(other,['LDPC¹','Legacy','Плотные ¼','Плотные ½','Плотные ¾','Регулярные ¼','Регулярные ½'],'Время до ориентира при неизвестном минимуме','WEB171  /  3 старта на матрицу. SCALE360  /  первый старт, столбцы разделены по k/n. Промахи включены в знаменатель.','speed-target','¹ LDPC — опубликованная верхняя граница. Legacy и SCALE360 — лучший вес в данной серии на каждой матрице. Замер зависит от состава участников.')
from matplotlib.lines import Line2D
fig,axs=p.subplots(2,2,figsize=(14,8))
fig.subplots_adjust(left=.067,right=.97,top=.766,bottom=.16,wspace=.14,hspace=.36)
fig.text(.038,.924,'Какая доля запусков уже достигла точного минимума?',size=21,weight='bold')
cols=['#008273','#5750bd','#bf4822','#236cc1','#a57912','#923a77']
sel=[0,3,6,8,9,1]
fig.legend([Line2D([],[],color=c,lw=3)for c in cols],[names[j]for j in sel],loc='upper center',bbox_to_anchor=(.5,.893),ncol=6,frameon=False)
for ax,key in zip(axs.flat,exact[1:5]):
 for j,color in zip(sel,cols):
  a=g[(*key,ms[j])];t=sorted(v for v in a if v!=None);N=len(a)
  ax.step([.0001,*t,120],100*np.r_[0,np.arange(1,len(t)+1),len(t)]/N,where='post',color=color,lw=2 if j else 2.6,zorder=5 if j==0 else 3)
 ax.set_title(f'{key[1]}   ·   {N//3} матриц × 3 старта',loc='left',weight='bold')
 ax.set_xscale('log');ax.set_xlim(.0001,120);ax.set_xticks([.0001,.001,.01,.1,1,10,120],['0,1 мс','1 мс','10 мс','100 мс','1 с','10 с','120 с']);ax.set_yticks([0,25,50,75,100],['0%','25%','50%','75%','100%']);ax.set_ylim(-3,105);ax.minorticks_off();ax.grid(alpha=.22)
fig.text(.04,.077,'Выше при одном бюджете — лучше. Только 153 матрицы WEB171 с доказанным минимумом. На шкале миллисекунд существенны накладные расходы.',fontsize=10)
save(fig,'speed-curves')
table([('COMMON48',f,'observed')for f in ['general32','local16']],['32 общих семейства','16 структурированных семейств'],'COMMON48   /   Время до лучшего наблюдаемого веса','Промежуточный срез на 18:38 мск. Первые 80 матриц с полным первым стартом. Число матриц в семействах пока различается.','speed-common','Ориентир для каждой матрицы — лучший вес среди 33 методов за 120 с. Точный минимум не установлен. В CSV есть детализация по всем 48 семействам.')
