from pathlib import Path
import csv
import matplotlib as mpl
mpl.use('Agg')
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.lines import Line2D
from matplotlib.ticker import NullLocator
p=Path(__file__).resolve().parent
r=list(csv.DictReader((p/'scale360-1804.csv').open()))
ink='#122f4a';gray='#415b72'
mpl.rcParams.update({'font.size':11,'text.color':ink,'axes.labelcolor':ink,'xtick.color':gray,'ytick.color':gray,'axes.spines.top':False,'axes.spines.right':False,'axes.edgecolor':'#b4c4d1','pdf.fonttype':42})
fig,axs=plt.subplots(2,3,figsize=(16,10.4))
fig.subplots_adjust(left=.091,right=.978,top=.765,bottom=.15,hspace=.43,wspace=.07)
fig.text(.035,.939,'Время до целевого веса',size=24,weight='bold')
colors=['#007d70','#355fd2','#d24c15']
methods=['local','rwAuto','Sisyphus']
ns=[96,144,216,324,488,732]
fig.legend([Line2D([],[],color=c,ls='',marker='o',ms=9)for c in colors],['local31','m4riRW Auto','Sisyphus'],ncol=3,loc='upper right',bbox_to_anchor=(.975,.976),frameon=False,fontsize=14,handletextpad=.24,columnspacing=1.4)
fig.text(.036,.886,'↓  Чем ниже точка, тем быстрее метод.   ×  Крестик — промах за 120 с.   Больше попаданий из 60 — лучше.',size=15,weight='bold')
fig.text(.036,.846,'Сравнивайте цвета при одной длине n. Для каждой длины все три метода получили одни и те же 10 матриц.',size=13,color=gray)
counts=[]
for row,f in enumerate(['dense','regular']):
 for col,q in enumerate([1,2,3]):
  ax=axs[row,col]
  ax.set_xlim(-.5,5.5);ax.set_xticks(range(6),ns)
  ax.set_yscale('log');ax.set_ylim(.00085,490)
  ax.set_yticks([.001,.01,.1,1,10,120,310],['1 мс','10 мс','100 мс','1 с','10 с','120 с','промах'])
  ax.yaxis.set_minor_locator(NullLocator())
  ax.tick_params(length=0,pad=6,labelleft=col==0)
  ax.axhspan(200,490,color='#fff0e8')
  for z in range(1,6,2):ax.axvspan(z-.5,z+.5,ymax=.93,color='#f4f7fa',zorder=-1)
  ax.grid(axis='y',color='#d9e2ea',lw=.7);ax.set_axisbelow(True)
  ax.set_title('k/n = '+['¼','½','¾'][col],fontsize=17,weight='bold',pad=32)
  if not col:ax.set_ylabel(['Плотные','Регулярные'][row],weight='bold',fontsize=14,labelpad=11)
  if row:ax.set_xlabel('Длина кода n',labelpad=8)
  mat=[]
  for j,m in enumerate(methods):
   t=[]
   for b,n in enumerate(ns):
    d={x['id']:float(x['time_to_target_s']or 'inf')for x in r if x['method']==m and x['family']==f and int(x['n'])==n and int(x['k'])*4==q*n}
    assert len(d)==10
    for k,i in enumerate(sorted(d)):
     v=d[i];t.append(v);ok=v<=120
     if ok:assert v>.00085
     ax.scatter(b+(j-1)*.275+(k-4.5)*.024,v if ok else 310,color=colors[j],marker='o' if ok else 'x',s=21 if ok else 17,alpha=.84,linewidths=.4 if ok else 1.05,zorder=4)
   mat.append(t)
   hits=sum(v<=120 for v in t)
   ax.text(.5+(j-1)*.26,1.033,f'{hits} / 60',weight='bold',ha='center',transform=ax.transAxes,color=colors[j],fontsize=12)
  print(f,q,[sum(v[j]==min(v)and v[j]<=120 for v in zip(*mat))for j in range(3)])
fig.text(.036,.063,'SCALE360  •  360 матриц, один старт на метод. Цель — лучший вес, найденный любым из 12 методов за 120 с на этой матрице.',fontsize=11.5)
fig.text(.036,.029,'Шкала времени логарифмическая. В каждой группе слева направо идут local31, m4riRW Auto и Sisyphus. Цветные числа показывают попадания в каждой панели.',fontsize=10.5,color=gray)
for ext in ['png','pdf']:fig.savefig(p/('scale-by-rate.'+ext),dpi=165)
