from latest14 import *
import matplotlib as mpl
mpl.use('Agg')
import matplotlib.pyplot as p
from matplotlib.colors import LinearSegmentedColormap
import numpy as np
assert len(G)==len({i for i,s,a in G})==85 and len(E)==73
ink='#142c44';grey='#486079';teal='#008573';orange='#d05d25'
mpl.rcParams.update({'font.size':11,'text.color':ink,'axes.labelcolor':ink,'xtick.color':grey,'ytick.color':ink,'axes.spines.top':False,'axes.spines.right':False,'axes.edgecolor':'#bdc9d6','pdf.fonttype':42})
names=dict(local='local31',part='prior22',rwAuto='m4riRW Auto',rwA0='m4riRW A0',rw0='m4riRW 0',rw5='m4riRW 5')
def name(m):return names.get(m,m)
ts=[.01,.1,1,10,30,120]
def wdl(m,t):
 d=[best(a,'local',t)-best(a,m,t)for i,s,a in G if best(a,'local',t) and best(a,m,t)]
 return [sum(x<0 for x in d),d.count(0),sum(x>0 for x in d),85-len(d),st.mean(d)if d else None]
def figbase(title,sub):
 fig=p.figure(figsize=(14,7.1),facecolor='white')
 fig.text(.04,.924,title,size=21,weight='bold')
 fig.text(.04,.872,sub,size=12,color=grey)
 return fig
def save(fig,n):
 for ext in ['png','pdf']:fig.savefig(out/f'{n}.{ext}',dpi=150)
def heat(ax,rows,cols,vals,limit):
 ax.imshow(vals,cmap=LinearSegmentedColormap.from_list('v',['#f2f5f9','#ccebe7',teal]),vmin=0,vmax=limit,aspect='auto')
 ax.set_xticks(range(len(cols)),cols);ax.xaxis.tick_top();ax.set_yticks(range(len(rows)),rows);ax.tick_params(length=0,pad=7)
 for r,ar in enumerate(vals):
  for c,v in enumerate(ar):ax.text(c,r,str(v),ha='center',va='center',color='white'if v>limit*.78 else ink,weight='bold')
 for b in ax.spines.values():b.set_visible(False)
 for i in range(len(rows)-1):ax.axhline(i+.5,c='white',lw=2)
 for i in range(len(cols)-1):ax.axvline(i+.5,c='white',lw=2)
fig=figbase('Когда алгоритмы находят доказанный минимум','WEB171   /   73 матрицы с известным минимумом   /   один старт на метод   /   14 декабря, 05:26 мск')
ax=fig.add_axes([.075,.24,.435,.50]);b=fig.add_axes([.665,.19,.31,.57])
fig.text(.047,.8,'Число решённых матриц',weight='bold',size=14);fig.text(.572,.8,'Сколько решено к каждому сроку',weight='bold',size=14)
sel=['local','rwAuto','Sisyphus','QDistEvol','QDistRndMW','BP-OSD']
for m,c,ls in zip(sel,[teal,'#3f56b1','#9b56a0',orange,'#ba8c24','#718096'],['-','-','--','-','--',':']):
 x=sorted(hit(i,a,m) for i,s,a in E if hit(i,a,m)<=120)
 ax.step([.0001,*x,120],[0,*range(1,len(x)+1),len(x)],where='post',lw=2.8 if m=='local'else 1.8,c=c,label=name(m),ls=ls,zorder=5 if m=='local'else 3)
ax.set_xscale('log');ax.set_xlim(.0001,140);ax.set_ylim(-.5,75.8);ax.set_yticks([0,15,30,45,60,73]);ax.set_xticks([.0001,.001,.01,.1,1,10,120],['0,1 мс','1 мс','10 мс','100 мс','1 с','10 с','120 с']);ax.minorticks_off();ax.grid(alpha=.19);ax.legend(ncol=2,loc='lower right',framealpha=.95,fontsize=10)
order=sel+['rw0','rw5','rwA0','part','SD','SUM','MLP']
heat(b,list(map(name,order)),['10 мс','100 мс','1 с','10 с','120 с'],[[sum(hit(i,a,m)<=t for i,s,a in E)for t in [.01,.1,1,10,120]]for m in order],73)
fig.text(.04,.105,'57 CodeTables, 5 LDPC, 7 Legacy и 4 Hernando. Все найденные слова проверены по исходной матрице.',color=grey)
fig.text(.04,.06,'На миллисекундных интервалах влияет запуск процесса. Python-методы прогреты. До трёх стартов и полного состава выводы предварительные.',color=grey,fontsize=10)
save(fig,'web171-0526-time')
fig=figbase('Как меняется результат local31 с ростом бюджета','85 матриц   /   один старт   /   сравнение лучшего найденного веса в один и тот же момент')
ax=fig.add_axes([.15,.19,.345,.54]);b=fig.add_axes([.595,.19,.375,.54])
fig.text(.04,.788,'Победы / поражения local31',weight='bold',size=14);fig.text(.56,.788,'Средний выигрыш local31, бит',weight='bold',size=14)
ms=['QDistEvol','QDistRndMW','Sisyphus','rwAuto','rw5','rwA0','rw0','part','SD','SUM','MLP']
assert all(wdl(m,t)[3]==0for m in ms for t in [1,10,30,120])
heat(ax,list(map(name,ms)),['1 с','10 с','30 с','120 с'],[[wdl(m,t)[0]for t in (1,10,30,120)]for m in ms],13)
for idx,txt in enumerate(ax.texts):
 w,_,l,*_=wdl(ms[idx//4],[1,10,30,120][idx%4]);txt.set_text(f"{w} / {l}")
for m,c,ls in zip(['QDistEvol','QDistRndMW','Sisyphus','rwAuto'],[orange,'#b28c19','#9b56a0','#3f56b1'],['-','--',':','-']):
 xx=sorted({1,120}|{t for i,s,a in G for mm in [m,'local']for t,w,_ in a[mm]if 1<t<120})
 b.step(xx,[-wdl(m,t)[4]for t in xx],where='post',label=name(m),color=c,lw=2.4,ls=ls)
b.set_xscale('log');b.set_xlim(1,124);b.set_ylim(-.05,.83);b.set_xticks([1,3,10,30,120],['1 с','3 с','10 с','30 с','120 с']);b.minorticks_off();b.grid(alpha=.2);b.legend(fontsize=10,frameon=False,loc='upper right')
fig.text(.04,.10,'Остальные исходы — ничьи. Для BP-OSD на 1 с отсутствовали два ответа. К 120 с у local31 против BP-OSD 15 побед и 70 ничьих.',fontsize=10,color=grey)
fig.text(.04,.052,'Справа показана разность «вес конкурента − вес local31» по всем 85 матрицам. На 12 из них минимум неизвестен.',fontsize=10,color=grey)
save(fig,'web171-0526-gap')
with (out/'web171-0526.csv').open('w')as f:
 w=csv.writer(f);w.writerow(['id','group','seed','exact','target','method','time_to_exact_sec','word_by_120',*[f'weight_{t}s'for t in ts]])
 for i,s,a in G:
  for m in a:
   z=hit(i,a,m)if H[i]['exact']else float('inf')
   w.writerow([i,H[i]['group'],s,H[i]['exact'],H[i]['reference'],name(m),z if z<=120 else '',int(bool(best(a,m))),*[best(a,m,t)for t in ts]])
print([wdl(m,120)for m in ms])
