import matplotlib as mpl
mpl.use('Agg')
import matplotlib.pyplot as p
import numpy as np,csv
from matplotlib.lines import Line2D
from matplotlib.ticker import FuncFormatter
a=list(csv.DictReader(open('pilot140.csv')))
ms=['local','QDistEvol','QDistRndMW']
colors=['#007c71','#cf502c','#4356bd']
ink='#172b44'
mpl.rcParams.update({'font.size':11,'text.color':ink,'axes.labelcolor':ink,'xtick.color':ink,'ytick.color':ink,'axes.spines.top':False,'axes.spines.right':False,'axes.edgecolor':'#bdc9d6','pdf.fonttype':42})
fig,ax=p.subplots(2,3,figsize=(15,8.6))
fig.subplots_adjust(left=.063,right=.974,top=.79,bottom=.17,hspace=.59,wspace=.23)
def label(y,s,size=12,b='normal'):fig.text(.043,y,s,weight=b,fontsize=size)
label(.94,'Как быстро алгоритмы достигают целевого веса',22,'bold')
label(.896,'140 матриц   /   3 запуска на матрицу   /   лимит 250 мс   /   Mac',12)
fig.legend([Line2D([],[],lw=3,color=c) for c in colors],['Наш метод','QDistEvol','QDistRndMW'],loc='upper right',bbox_to_anchor=(.98,.93),ncol=3,frameon=False)
for j,(g,b,title) in enumerate([('CodeTables','True','CodeTables  ·  121 точный минимум'),('LDPC','True','LDPC  ·  9 точных минимумов'),('LDPC','False','LDPC  ·  10 верхних границ')]):
 u,v=ax[:,j]
 u.set_title(title,loc='left',weight='bold',fontsize=12,pad=13)
 t=np.array([sorted(float(r['hit_ms']or 'inf')for r in a if (r['group'],r['exact'],r['method'])==(g,b,m)) for m in ms])
 n=t.shape[1]
 for k,c in enumerate(colors):
  x=t[k][t[k]<=250]
  u.step([.1,*x,250],100*np.r_[0,np.arange(1,len(x)+1),len(x)]/n,where='post',color=c,lw=2,alpha=.9,ls=['-','--',':'][k])
 best=0;pts=[]
 for x in np.unique(t[np.isfinite(t)]):
  hits=(t<=x).sum(axis=1)
  if max(hits)>best:
   best=max(hits);pts.append((x,100*best/n,np.argmax(hits)))
 v.step([.1]+[q[0]for q in pts],[0]+[q[1]for q in pts],where='post',c='#adbac8',lw=1,zorder=1)
 for k,c in enumerate(colors):
  z=[q for q in pts if q[2]==k]
  v.scatter([q[0]for q in z],[q[1]for q in z],c=c,s=22,edgecolors='none',zorder=3)
 print(title,[(ms[k],round(x,2),round(y,1)) for i,(x,y,k)in enumerate(pts)if i==0 or k!=pts[i-1][2] or i==len(pts)-1][-6:])
 for h in [u,v]:
  h.set_xscale('log');h.set_xlim(.095,280);h.set_xticks([.1,1,5,20,100,250],['0,1','1','5','20','100','250']);h.minorticks_off()
  h.set_ylim(-3,105);h.set_yticks([0,25,50,75,100]);h.grid(axis='y',color='#e3eaf0');h.set_axisbelow(True)
  if j==0:h.set_ylabel('Доля попаданий, %')
 v.set_xlabel('Время, мс  ·  лог. шкала')
label(.452,'Фронт Парето   /   цвет точки показывает, какой метод первым достиг этой доли попаданий',13,'bold')
label(.064,'Каждая точка — один метод и один бюджет на всю группу. Промахи остаются в знаменателе. Цель для 10 LDPC может быть выше минимума.',10)
label(.032,'Пилот для проверки методики. Время нашего метода включает запуск процесса, QDist работает в прогретом Python. Первые замеры пересекались с отладкой.',10)
for f in ['pdf','png']:fig.savefig('frontier.'+f,dpi=145)
