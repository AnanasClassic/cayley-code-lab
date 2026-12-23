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
exact=[('WEB171',f,'exact')for f in ['all','CodeTables','LDPC','Hernando','Legacy']]+[('SCALE360','regular ¾','exact')]
other=[('WEB171','LDPC','upper'),('WEB171','Legacy','observed')]+[('SCALE360',f,'observed')for f in ['dense ¼','dense ½','dense ¾','regular ¼','regular ½']]
common=[('COMMON48',f,'observed')for f in ['general32','local16']]
def med(a):return st.median([v if v!=None else np.inf for v in a])
for key in exact+other+common:print(key[1],sorted((round(med(a)*1000,4),m,len(a))for (*q,m),a in g.items()if tuple(q)==key)[:2])
import pymupdf as fitz,gzip,json,zipfile
from matplotlib.lines import Line2D
from matplotlib.ticker import NullLocator
out=out.parent/'mentor-v2';out.mkdir(exist_ok=True)
ms=['SUM','local','MLP','SD','part','support','QDistEvol','QDistRndMW','rwAuto','Sisyphus','BP-OSD']
names=dict(zip(ms,['SUM†','local31†','MLP†','SD†','prior22†','support11†','QDistEvol','QDistRndMW','m4riRW Auto','Sisyphus','BP-OSD']))
pal=dict(zip(ms,['#1559bd','#008071','#887120','#b32663','#565656','#333333','#464b55','#855625','#7847b8','#cd5109','#222222']))
mpl.rcParams.update({'font.size':11,'pdf.fonttype':42,'axes.spines.top':False,'axes.spines.right':False,'axes.edgecolor':'#aaa','axes.axisbelow':True})
pages=[]
def page(title,sub):
 global fig
 fig=p.figure(figsize=(16,10))
 fig.text(.04,.95,title,fontsize=23,weight='bold',va='top')
 fig.text(.04,.888,sub,fontsize=13,va='top',color='#333')
 fig.text(.04,.026,'†  Методы нашей группы      /      Собственные замеры, 14 декабря 2026, 18:38 мск',fontsize=10,color='#444')
 fig.text(.96,.026,'%02d'%(len(pages)+1),ha='right',weight='bold')
def finish(name,*notes):
 for j,n in enumerate(notes[::-1]):fig.text(.04,.064+j*.031,n,fontsize=11)
 fig.canvas.draw()
 for t in fig.texts:
  assert t.get_window_extent().x1<=fig.bbox.x1+1,t.get_text()
 for ext in ['pdf','png']:fig.savefig(out/(name+'.'+ext),dpi=155)
 pages.append(name);p.close(fig)
def fmt(t):
 if not np.isfinite(t):return 'н/д'
 return (f'{t*1000:.2f} мс' if t<1 else f'{t:.2f} с').replace('.',',')
def table(keys,heads,title,sub,name,note):
 page(title,sub)
 ax=fig.add_axes([.04,.165,.92,.68]);ax.axis('off')
 b=np.linspace(.167,1,len(keys)+1)
 ax.set(xlim=(0,1),ylim=(11.55,-1.5))
 ax.text(.008,-.84,'Метод',va='center',weight='bold',size=13)
 for j,m in enumerate(ms):
  if j%2:ax.axhspan(j-.5,j+.5,color='#efefef',lw=0)
  ax.text(.008,j,names[m],weight='normal',va='center',size=13)
 ax.axhline(-.5,lw=1,color='black');ax.axhline(10.5,lw=1,color='black')
 for key,h,x,y in zip(keys,heads,b,b[1:]):
  mid=(x+y)/2
  ax.text(mid,-.98,h,ha='center',va='center',weight='bold',size=11.7)
  winner=min(med(a)for (*q,m),a in g.items()if tuple(q)==key)
  assert any(med(g[*key,m])==winner for m in ms if (*key,m) in g)
  for j,m in enumerate(ms):
   a=g.get((*key,m))
   if not a:ax.text(mid,j,'—',ha='center',va='center');continue
   val=med(a);win=np.isfinite(val) and val==winner
   if win:ax.add_patch(p.Rectangle((x+.002,j-.48),y-x-.004,.96,color='#191919',lw=0))
   ax.text(mid,j-.16,fmt(val),ha='center',va='center',weight='bold'if win else 'normal',size=12.8,color='white'if win else 'black')
   ax.text(mid,j+.22,f'{sum(v!=None for v in a)} / {len(a)}',ha='center',va='center',size=10,color='white'if win else '#484848')
 ax.text(0,11.26,'Чёрный фон — самая низкая медиана в столбце. Под временем указано число попаданий за 120 с из всех запусков. Больше попаданий — лучше.',size=11.2,weight='bold')
 finish(name,note,'«н/д» — цель достигнута максимум в половине запусков. Прочерк — замера нет. Медиана учитывает промахи как время свыше 120 с.','Время включает запуск процесса C++. Методы на Python прогреты. На масштабе миллисекунд эти издержки могут влиять на порядок мест.')
table(exact,['WEB171\n153 из 171','CodeTables\n121 матрица','LDPC\n9 матриц','Hernando\n10 матриц','Legacy\n13 матриц','SCALE360\nрегулярные ¾'],'Время до первого слова доказанного минимального веса','WEB171  ·  153 матрицы с известным минимумом × 3 старта. Последний столбец отдельно показывает 60 матриц SCALE360 × 1 старт.','speed-exact','WEB171 — архив Cayley Code Lab. Первый столбец объединяет следующие четыре. В SCALE360 взяты регулярные матрицы с долей информационных битов k/n = ¾.')
table(other,['WEB171\nLDPC','WEB171\nLegacy']+['Плотные\n'+q for q in '¼½¾']+['Регулярные\n'+q for q in '¼½'],'Время до целевого веса при неизвестном минимуме','WEB171  ·  10 матриц LDPC и 8 Legacy × 3 старта. Далее SCALE360  ·  по 60 матриц × 1 старт. Дробь обозначает скорость кода k/n.','speed-target','Успех — найдено слово не тяжелее цели. Для LDPC цель взята из публикации, для остальных — лучший вес на каждой матрице во всей серии за 120 с.')
table(common,['Общие семейства\n55 матриц','Структурированные семейства\n25 матриц'],'COMMON48   /   Время до лучшего найденного веса','Промежуточный срез по 80 из 192 матриц. Один старт на метод. Цель для каждой матрицы — лучший вес среди 33 методов за 120 с.','speed-common','Синтетические матрицы из двух блоков по 32 и 16 семейств. Число матриц на семейство различается. Минимальность целевого веса не доказана.')
with open(out/'times.csv','w')as h:
 w=csv.writer(h);w.writerow(['panel','group','target','method','hits','runs','median_seconds','best_in_group'])
 for key,a in sorted(g.items()):
  t=med(a);ok=np.isfinite(t)
  w.writerow([*key[:3],names.get(key[3],key[3]),sum(v!=None for v in a),len(a),t if ok else '',int(ok and t==min(med(b)for q,b in g.items() if q[:3]==key[:3]))])
def legend(sel,point=False):
 fig.legend([Line2D([],[],color=pal[m],lw=2.8,ls='none' if point else '-',marker='o'if point else None,ms=8)for m in sel],[names[m]for m in sel],loc='upper center',bbox_to_anchor=(.5,.857),ncol=len(sel),frameon=False,fontsize=12)
def panels():
 axs=fig.subplots(2,2);fig.subplots_adjust(left=.078,right=.967,top=.756,bottom=.168,wspace=.18,hspace=.45)
 return axs
page('WEB171   /   Доля запусков, достигших доказанного минимума','Чем выше линия при одном и том же времени, тем чаще метод уже нашёл минимальное слово. Левее при одной доле — быстрее.')
sel=['SUM','local','SD','QDistRndMW','rwAuto','Sisyphus','QDistEvol']
legend(sel)
for ax,key in zip(panels().flat,exact[1:5]):
 for m in sel:
  a=g[*key,m];t=sorted(v for v in a if v!=None);N=len(a)
  ax.step([.0001,*t,120],100*np.r_[0,np.arange(1,len(t)+1),len(t)]/N,where='post',color=pal[m],lw=1.9)
 ax.set_title(f'{key[1]}   ·   {N//3} × 3 запуска',loc='left',weight='bold')
 ax.set_xscale('log');ax.set_xlim(.0001,120);ax.set_xticks([.0001,.001,.01,.1,1,10,120],['0,1 мс','1 мс','10 мс','100 мс','1 с','10 с','120 с']);ax.set_yticks([0,25,50,75,100],['0%','25%','50%','75%','100%']);ax.set_ylim(-3,105);ax.minorticks_off();ax.grid(alpha=.22)
finish('speed-curves','Архив Cayley Code Lab  ·  153 матрицы с известным минимумом × 3 старта на метод. В знаменателе остаются все запуски, включая промахи.','По горизонтали — время с начала запуска в логарифмическом масштабе. На малых временах заметны издержки запуска процесса.')
page('SCALE360   /   Время до цели при разной длине кода','Ниже точка — быстрее. Крестик — промах за 120 с. Цветные числа показывают попадания из 60 запусков. Больше попаданий — лучше.')
methods=['local','rwAuto','Sisyphus'];colors=[pal[m] for m in methods];legend(methods,True)
ns=[96,144,216,324,488,732]
axs=fig.subplots(2,3);fig.subplots_adjust(left=.092,right=.97,top=.73,bottom=.19,hspace=.46,wspace=.08)
r=[dict(id=i,method=m,family=i.split('-')[1],n=i.split('-')[2],k=i.split('-')[3],time_to_target_s=v)for l,f,k,i,j,m,t,v,w in rows if l=='SCALE360']
s=(out.parent/'scale-by-rate.py').read_text()
exec(s[s.index('for row,f in enumerate'):s.index('fig.text(.036,.063')])
finish('scale-by-rate','Каждая точка — один запуск на одной матрице. На каждой длине n сравниваются одни и те же 10 матриц. Цель — лучший вес из 12 методов за 120 с.','k/n — скорость кода. В плотных матрицах примерно половина элементов равна 1, в регулярных — ровно три единицы в каждом столбце. Шкала времени логарифмическая.')
D={}
for file in Path('../tmp/mentor1838/results/scale360').glob('*.json.gz'):
 x=json.load(gzip.open(file))
 if x['seed']==36122101:D[x['name']]={r['method']:[(t,w) for t,w,_ in r['events']if t<=120]for r in x['rows']}
assert len(D)==360,len(D)
ids=sorted(D);ts=np.geomspace(.1,120,400)
target=np.array([min(w for a in D[i].values()for t,w in a)for i in ids])
W={}
for m in D[ids[0]]:
 A=[]
 for i in ids:
  a=sorted(D[i][m]);t,y=map(np.array,zip(*[(-1,np.nan),*a]));A.append(np.fmin.accumulate(y)[np.searchsorted(t,ts,side='right')-1])
 W[m]=np.array(A)
 if m!='BP-OSD':assert np.isfinite(W[m]).all()
for l,f,k,i,j,m,t,v,w in rows:
 if l=='SCALE360':
  assert target[ids.index(i)]==t
  if w!=None:assert W[m][ids.index(i),-1]==w
def timeaxis(ax):
 ax.set_xscale('log');ax.set_xlim(.1,120);ax.set_xticks([.1,.3,1,3,10,30,120],['0,1 с','0,3 с','1 с','3 с','10 с','30 с','120 с']);ax.grid(alpha=.22);ax.minorticks_off()
page('SCALE360   /   Как часто SUM† находит слово меньшего веса','Один старт на каждой из 360 матриц. Победа означает, что вес у SUM† меньше. Ничья означает одинаковый вес, даже если время различается.')
a,b=fig.subplots(1,2,gridspec_kw={'width_ratios':[1.15,1]});fig.subplots_adjust(left=.04,right=.96,top=.75,bottom=.204,wspace=.19)
a.set_title('Сравнение через 120 с',loc='left',pad=20,weight='bold');a.axis('off');a.set_xlim(0,6.4);a.set_ylim(8.6,-.55)
for j,m in enumerate([None,'QDistEvol','QDistRndMW','rwAuto','Sisyphus','MLP','local','part','BP-OSD']):
 if m:
  z=W[m][:,-1]-W['SUM'][:,-1]
  vals=[names[m]+('*' if m=='BP-OSD' else ''),sum(z>0),sum(z==0),sum(z<0),f'{np.nanmean(z):+.3f}'.replace('.',',')]
  if j%2:a.axhspan(j-.5,j+.5,color='#eeeeee',lw=0)
  print(vals)
 else:vals=['Соперник','Победы','Ничьи','Пораж.','Δ, бит']
 for x,u in zip([.05,2.44,3.53,4.63,5.85],vals):a.text(x,j,u,ha='left' if x<1 else 'center',va='center',weight='bold' if not j else 'normal',size=12)
b.set_title('Средняя разница в весе, бит',loc='left',pad=20,weight='bold');timeaxis(b);b.axhline(0,color='black',lw=.9)
for m in ['QDistEvol','rwAuto','Sisyphus','local']:b.plot(ts,(W[m]-W['SUM']).mean(0),label=names[m],color=pal[m],lw=2.3)
b.legend(frameon=False,ncol=2);b.set_xlabel('Время на матрицу',labelpad=10)
finish('mentor-sum','Δ = вес соперника минус вес SUM†, в среднем по матрицам. Выше нуля — преимущество SUM†, ниже — соперника. Цвет линии обозначает соперника.','SCALE360  ·  180 плотных и 180 регулярных матриц. * Для BP-OSD учтены только пары, где оба метода вернули слово за 120 с.')
page('SCALE360   /   Качество решения при разных бюджетах времени','Верхний ряд показывает среднее отставание от цели в битах. Меньше — лучше. Нижний ряд показывает долю попаданий в цель. Больше — лучше.')
sel=['SUM','local','QDistEvol','rwAuto','Sisyphus'];legend(sel);axs=panels()
for col,f in enumerate(['dense','regular']):
 mask=np.array([f in i for i in ids]);label=['Плотные','Регулярные'][col]
 gaps={m:W[m][mask]-target[mask,None] for m in W if m!='BP-OSD'}
 for row in range(2):
  ax=axs[row,col];timeaxis(ax)
  ax.set_title(label+'   ·   '+['лишние биты ↓','попадания, % ↑'][row],weight='bold',loc='left')
  for m in sel:ax.plot(ts,100*(gaps[m]==0).mean(0)if row else gaps[m].mean(0),color=pal[m],lw=2)
  if row:ax.set_ylim(-2,103)
  else:ax.plot(ts,np.min([s.mean(0)for s in gaps.values()],0),'k--',lw=1.5)
finish('pareto','Пунктир сверху — наименьшее среднее отставание среди 11 методов с ответами на всех матрицах с 0,1 с. Лидер может меняться со временем.','По 180 матриц на панель, один старт. Цель — лучший вес из 12 методов за 120 с на каждой матрице. Время по горизонтали дано в логарифмическом масштабе.')
page('Откуда взяты матрицы и как читать результаты','Вес слова — число единиц в нём. Для каждой матрицы ищем ненулевое слово наименьшего веса. Все времена измерены в наших запусках.')
for y,heading,items in [
(.798,'WEB171   /   171 матрица из архива Cayley Code Lab, версия 7bcecd7',[
'CodeTables — 121 код из таблиц линейных кодов. LDPC — 19 кодов с разреженными проверками. Обе группы взяты из работы',
'Webster, Jacob и Higgott (arXiv 2603.22532v2, таблицы 5 и 7). У 9 из 19 LDPC известен минимум, у 10 дана верхняя граница.',
'Hernando — 10 примеров из CALGO 994. Legacy — 21 дополнительная матрица архива, для 13 известен минимум.',
'Эти матрицы уже использовались при разработке. Они позволяют воспроизвести сравнение на знакомых задачах.']),
(.566,'SCALE360   /   360 сгенерированных матриц для сравнения по размеру',[
'Длина n принимает значения 96, 144, 216, 324, 488 и 732. Для каждой длины заданы три скорости k/n и два типа матриц.',
'Для каждого сочетания сгенерировано 10 матриц. В плотных около половины элементов равны единице, в регулярных',
'в каждом столбце три единицы, а во всех строках одинаковое число единиц. Для 60 регулярных матриц при k/n = ¾',
'минимум проверен отдельно. На графиках SCALE360 для сопоставимости везде используется лучший найденный вес.']),
(.334,'COMMON48   /   48 семейств сгенерированных матриц',[
'План включает 192 матрицы. В срез вошли первые 80 с полным запуском всех 33 методов. В общем блоке 32 семейства,',
'в специализированном — 16 семейств с локальными ограничениями. Число 48 обозначает количество семейств.',
'При разном числе матриц в семействах на итог сильнее влияют те, для которых уже готово больше результатов.'])]:
 fig.text(.04,y,heading,size=15,weight='bold')
 for j,u in enumerate(items):fig.text(.04,y-.045-.034*j,u,size=12)
finish('sources','Время до цели отсчитывается до первого подходящего слова. Доказательство того, что слова меньшего веса нет, в это время не входит.','Если цель выбрана по результатам самих методов, добавление нового метода может изменить цель и порядок мест.')
doc=fitz.open()
for n in pages:
 with fitz.open(out/(n+'.pdf')) as d:doc.insert_pdf(d)
doc.save(out/'report.pdf',deflate=True,garbage=4)
with fitz.open(out/'report.pdf') as d:
 for j,pag in enumerate(d):pag.get_pixmap(matrix=fitz.Matrix(.52,.52)).save('../tmp/ck%d.png'%j)
with zipfile.ZipFile(out.parent/'mentor-v2.zip','w',zipfile.ZIP_DEFLATED)as z:
 for fn in out.iterdir():z.write(fn,fn.name)
