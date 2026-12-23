from full14 import *
import matplotlib as mpl
mpl.use('Agg')
import matplotlib.pyplot as p
import numpy as np
ms=['QDistEvol','QDistRndMW','BP-OSD','Sisyphus','rw0','rw5','rwAuto','part','SUM','MLP']
names=['QDistEvol','QDistRndMW','BP-OSD','Sisyphus','m4riRW 0','m4riRW 5','m4riRW Auto','prior22','SUM','MLP']
mpl.rcParams.update({'font.size':11,'text.color':'#16344e','pdf.fonttype':42})
fig,axs=p.subplots(1,2,figsize=(14,7))
fig.subplots_adjust(left=.13,right=.977,top=.75,bottom=.2,wspace=.35)
fig.text(.035,.92,'local31  /  сравнение по весу через 120 секунд',size=21,weight='bold')
fig.text(.035,.857,'Победа означает меньший вес у local31.  Δ — средний вес local31 минус средний вес соперника.  Отрицательная Δ в пользу local31.',size=11)
for ax,data,title in zip(axs,[D,R],['WEB171   •   171 матрица, по 3 старта','SCALE360   •   143 матрицы, по 1 старту']):
 ax.set_title(title,loc='left',pad=13,fontsize=13,weight='bold')
 ax.set_xticks(range(4),['Победы','Ничьи','Поражения','Δ, бит']);ax.xaxis.tick_top();ax.set_yticks(range(len(ms)),names);ax.tick_params(length=0,pad=6)
 ax.set_xlim(-.5,3.5);ax.set_ylim(len(ms)-.5,-.5)
 for sp in ax.spines.values():sp.set_visible(False)
 for r,m in enumerate(ms):
  vals=compare(m,data)
  for c,v in enumerate(vals):
   col='#eaf0f5'
   if (c==0 and v)or(c==3 and v<0):col='#c2eee4'
   if (c==2 and v)or(c==3 and v>0):col='#ffdfcc'
   ax.add_patch(p.Rectangle((c-.5,r-.5),1,1,fc=col,ec='white',lw=2))
   ax.text(c,r,(f'{v:+.3f}'.replace('.',',') if c==3 else str(v)),ha='center',va='center',weight='bold' if c==3 else 'normal')
fig.text(.035,.12,'WEB171 завершён. На SCALE360 учтены только полные блоки на 13:08 мск. Для BP-OSD есть 139 пар, в четырёх запусках нет ответа.')
fig.text(.035,.065,'В SCALE360 пока не представлены матрицы с k = 549. Состав выборок разный, сравнивать размеры эффектов напрямую рано.',fontsize=10)
for ext in ['png','pdf']:fig.savefig(out/('web-scale-1308.'+ext),dpi=145)
with (out/'web-scale-1308.csv').open('w')as f:
 w=csv.writer(f);w.writerow(['panel','id','method','seed','weight_120','first_exact_s'])
 for panel,data in [('WEB171',D),('SCALE360',R)]:
  for i,arr in data.items():
   for j,a in enumerate(arr):
    for m in a:
     t=hit(i,a,m)if panel=='WEB171' and H[i]['exact'] else float('inf')
     w.writerow([panel,i,m,pl['seeds'][j]if panel=='WEB171'else 36122101,best(a,m),t if t<=120 else ''])
print(Counter(i.split('-')[3] for i in R))
