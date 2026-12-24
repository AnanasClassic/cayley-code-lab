from full14 import *
import matplotlib as mpl
mpl.use('Agg')
import matplotlib.pyplot as p
import numpy as np
mpl.rcParams.update({'font.size':11,'text.color':'#16344e','pdf.fonttype':42})
fig,axs=p.subplots(1,2,figsize=(13,5.6))
fig.subplots_adjust(left=.078,right=.966,top=.706,bottom=.22,wspace=.23)
fig.text(.047,.908,'Средний выигрыш local31 по весу, бит',size=20,weight='bold')
for ax,data,title in zip(axs,[D,R],['WEB171  ·  171 матрица × 3 старта','SCALE360  ·  143 матрицы × 1 старт']):
 ax.set_title(title,loc='left',size=13,weight='bold',pad=10)
 for m,n,c in zip(['QDistEvol','Sisyphus','rwAuto','part'],['QDistEvol','Sisyphus','m4riRW Auto','prior22'],['#c95625','#5664be','#007965','#4b525c']):
  delta=defaultdict(float)
  for arr in data.values():
   for a in arr:
    for k,sgn in [(m,1),('local',-1)]:
     prev=best(a,k,1);assert prev
     delta[1]+=sgn*prev/len(arr)
     for t,w,_ in a[k]:
      if 1<t<=120:delta[t]+=sgn*(w-prev)/len(arr);prev=w
  delta[120]+=0
  x=sorted(delta);y=np.cumsum([delta[t]for t in x])/len(data)
  assert abs(y[-1]+compare(m,data)[3])<.001
  ax.step(x,y,where='post',label=n,color=c,lw=2,ls='--'if m=='part'else '-')
 ax.set_xscale('log');ax.set_xlim(1,120);ax.set_xticks([1,3,10,30,60,120],['1 с','3 с','10 с','30 с','60 с','120 с']);ax.grid(alpha=.2);ax.minorticks_off()
 for b in ['right','top']:ax.spines[b].set_visible(False)
fig.legend(*axs[0].get_legend_handles_labels(),loc='upper left',bbox_to_anchor=(.038,.883),ncol=4,frameon=False)
fig.text(.048,.085,'Выше нуля — лучше local31. Шкалы по вертикали разные. На SCALE360 пока нет полных блоков для k = 549.',fontsize=11)
for ext in ['png','pdf']:fig.savefig(out/('trend-1308.'+ext),dpi=145)
