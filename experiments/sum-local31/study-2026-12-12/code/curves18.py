from qpanel import *
from collections import Counter
import csv,numpy as np
out=P('../../outputs/01a26aa1-a19a-7463-afc2-89b6839760a7')
def load(l):
 d=P('../tmp/curves/results',l)
 _,p,h=getplan(l);sha=digest((d/'plan.json').read_bytes());assert sha==digest(P('results',l,'plan.json').read_bytes())
 D={};n=0;groups=Counter()
 for f in sorted(d.glob('*.gz')):
  x=json.load(gzip.open(f));i,s,o=p['groups'][int(f.name.split('.')[0])]
  assert (i,s,sha)==(x['name'],x['seed'],x['plan_sha'])
  rows=x['rows'];assert [v['method']for v in rows]==o[:len(rows)]
  n+=len(rows)
  if len(rows)<len(o):continue
  groups[s]+=1
  if s!=p['seeds'][0]:continue
  b=P(p['input'],i+'.txt').read_bytes()
  for r in rows:verify(h[i],b,r['events'],r['wall'])
  D[i]={r['method']:[(t,w)for t,w,_ in r['events'] if t<=120]for r in rows}
 print(l,n,groups,len(D));return D,h
C,_=load('common48');D,H=load('scale360')
def w(a,m,t=120):return min((v for u,v in a[m]if u<=t),default=None)
for a in [D,C]:
 for m in ['part','support','rwAuto','QDistEvol','Sisyphus','MLP']:
  z=[w(x,'local')-w(x,m)for x in a.values()if w(x,m)and w(x,'local')]
  print(m,sum(v<0 for v in z),z.count(0),sum(v>0 for v in z),round(np.mean(z),3))
print([(m,sum(not w(a,m,.1)for a in D.values()),sum(not w(a,m)for a in D.values()))for m in next(iter(D.values()))])
import matplotlib as mpl
mpl.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
ink='#152e47';grey='#516780'
mpl.rcParams.update({'font.size':11,'axes.spines.top':False,'axes.spines.right':False,'axes.edgecolor':'#bac9d4','text.color':ink,'axes.labelcolor':ink,'xtick.color':grey,'ytick.color':grey,'pdf.fonttype':42})
ms=['local','rwAuto','Sisyphus','MLP','QDistEvol','SUM']
names=['local31','m4riRW Auto','Sisyphus','MLP','QDistEvol','SUM']
colors=['#00836f','#4160ca','#ad408f','#b28b17','#e45822','#364556']
allm=sorted(next(iter(D.values())))
target={i:min(w(a,m) or 9999 for m in allm)for i,a in D.items()}
def hit(i,m):return next((t for t,v in D[i][m]if v==target[i]),None)
ns=[96,144,216,324,488,732]
families=['dense','regular']
def save(fig,base):
 for e in ['png','pdf']:fig.savefig(out/(base+'.'+e),dpi=155)
with (out/'scale360-1804.csv').open('w')as f:
 wr=csv.writer(f);wr.writerow(['id','family','n','k','seed','method','target','time_to_target_s','weight_0.1','weight_1','weight_10','weight_120'])
 for i,h in H.items():
  for m in allm:wr.writerow([i,h['family'],h['n'],h['k'],36122101,m,target[i],hit(i,m),*[w(D[i],m,t)for t in [.1,1,10,120]]])
fig,ax=plt.subplots(2,2,figsize=(14,9),sharex=True)
fig.subplots_adjust(left=.075,right=.97,top=.795,bottom=.155,hspace=.23,wspace=.17)
fig.text(.045,.944,'SCALE360   /   Время и качество поиска',size=22,weight='bold')
fig.text(.045,.9,'Первый старт на всех 360 матрицах. Цель для каждой H — лучший вес среди 12 методов за 120 с.',size=12)
ts=np.geomspace(.1,120,360);ts[0]=.1;ts[-1]=120
for j,fam in enumerate(families):
 ids=[i for i in D if H[i]['family']==fam]
 u,v=ax[:,j];u.set_title(['Плотные  ·  180 матриц','Регулярные разреженные  ·  180 матриц'][j],weight='bold',loc='left')
 gaps={}
 for m in allm:
  if m=='BP-OSD':continue
  a=np.zeros(len(ts))
  for i in ids:
   t,y=map(np.array,zip(*D[i][m]));a+=y[np.searchsorted(t,ts,side='right')-1]-target[i]
  gaps[m]=a/len(ids)
 for m,c in zip(ms,colors):
  u.plot(ts,gaps[m],color=c,lw=2.3 if m=='local' else 1.65)
  t=sorted(hit(i,m)or 999 for i in ids)
  v.step(ts,np.searchsorted(t,ts,side='right')/1.8,where='post',color=c,lw=2.2 if m=='local' else 1.6)
  print(fam,m,round(gaps[m][-1],3),sum(a<=120 for a in t))
 front=np.min(list(gaps.values()),axis=0);idx=np.r_[True,np.diff(front)<0]
 u.scatter(ts[idx],front[idx],s=8,color=ink,zorder=9)
 for x in [u,v]:
  x.set_xscale('log');x.set_xlim(.1,120);x.grid(alpha=.21);x.minorticks_off();x.set_xticks([.1,.3,1,3,10,30,120],['0,1','0,3','1','3','10','30','120'])
 u.set_ylim(bottom=-.08);v.set_xlabel('Бюджет на матрицу, с');u.set_ylabel('Средний избыток веса, бит');v.set_ylabel('Достигли цели, %')
fig.legend([Line2D([],[],color=c,lw=3) for c in colors]+[Line2D([],[],marker='.',ls='',color=ink)],names+['Фронт Парето'],ncol=7,loc='upper center',bbox_to_anchor=(.51,.884),frameon=False)
fig.text(.045,.069,'Точки сверху — недоминируемые пары «бюджет, средний избыток веса» среди 11 методов на сетке бюджетов. Ниже — лучше.',fontsize=10)
fig.text(.045,.038,'BP-OSD исключён из фронта из-за пропусков. Внизу показана доля попаданий у шести методов. Вертикальные шкалы у семейств разные.',fontsize=10)
save(fig,'pareto-1804')
fig,axs=plt.subplots(2,3,figsize=(15,9),sharex=True,sharey=True)
fig.subplots_adjust(left=.092,right=.98,top=.81,bottom=.165,hspace=.18,wspace=.08)
fig.text(.044,.937,'Длина кода и время до первого попадания в цель',size=21,weight='bold')
fig.text(.044,.887,'Каждая точка — одна матрица. Цель — лучший вес среди 12 методов за 120 с. Один старт на метод.',fontsize=12)
cs=['#1768c4','#01836e','#da5823']
for row,fam in enumerate(families):
 for j,m in enumerate(ms[:3]):
  ax=axs[row,j];ax.axhspan(170,400,color='#ffece4')
  if not row:ax.set_title(names[j],weight='bold',size=14)
  for b,n in enumerate(ns):
   ids=[i for i,h in H.items()if h['n']==n and h['family']==fam]
   for i in ids:
    q=4*H[i]['k']//n;t=hit(i,m)
    ax.scatter(b+(q-2)*.23+(int(i[-2:])-4.5)*.019,t or 250,marker='o'if t else 'x',s=15 if t else 11,alpha=.77,c=cs[q-1],linewidths=.85)
   if not j:print(fam,n,[sum(hit(i,v)!=None for i in ids)for v in ms[:3]])
  ax.set_yscale('log');ax.set_ylim(.00008,400);ax.set_yticks([.0001,.001,.01,.1,1,10,120,250],['0,1 мс','1 мс','10 мс','100 мс','1 с','10 с','120 с','промах']);ax.minorticks_off();ax.grid(axis='y',alpha=.2);ax.set_xticks(range(6),ns)
  if row:ax.set_xlabel('Длина n')
  if not j:ax.set_ylabel(['Плотные','Регулярные'][row],weight='bold')
fig.legend([Line2D([],[],ls='',marker='o',color=c)for c in cs],['k/n = ¼','k/n = ½','k/n = ¾'],loc='upper right',bbox_to_anchor=(.98,.969),frameon=False,ncol=3)
fig.text(.044,.068,'Крестики — цель не достигнута к 120 с. Время по логарифмической шкале. В каждой группе длины — три скорости кода по 10 матриц.',fontsize=11)
fig.text(.044,.032,'Точки немного разнесены по горизонтали для читаемости. Высота матрицы равна n − k. Целевое значение может быть выше истинного минимума.',fontsize=10)
save(fig,'size-1804')
