"""Deterministic print and screen charts. Run from the deliverable's root."""
from shared import *
import os
os.environ.setdefault('MPLCONFIGDIR', str(ROOT/'.work/mpl')); os.environ.setdefault('SOURCE_DATE_EPOCH','1797897600')
import matplotlib
matplotlib.use('Agg')
import numpy as np
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.patches import Rectangle,Patch
from matplotlib.colors import LinearSegmentedColormap
import matplotlib.ticker as mt
F=ROOT/'figures';F.mkdir(exist_ok=True)
ink='#172F47'; dark='#0F3E58'; blue='#286396'; teal='#007868';orange='#BB4B24'; gold='#DB8D24'; plum='#735087';gray='#62758A';fog='#E4EBF0';light='#A6B8C6';bg='#F3F7F9';black='#102535'
plt.rcParams.update({'font.size':12,'font.family':'DejaVu Sans','axes.labelcolor':ink,'text.color':ink,'axes.edgecolor':light,'axes.spines.right':False,'axes.spines.top':False,'xtick.color':ink,'ytick.color':ink,'axes.labelsize':12,'xtick.labelsize':11.5,'ytick.labelsize':11.5,'axes.titleweight':'bold','axes.labelpad':6,'axes.titlepad':8,'legend.fontsize':11.5,'lines.solid_capstyle':'round','legend.frameon':False,'pdf.fonttype':42,'axes.axisbelow':True,'grid.color':fog,'grid.linewidth':.8,'xtick.major.size':3,'ytick.major.size':3,'savefig.dpi':200,'figure.dpi':120,'figure.facecolor':'white'})
def N(n):return f'{int(n):,}'.replace(',', '\u202f')
def p(v):return f'{v:.1f}'.replace('.',',')
ledger=[]
def base(num,title,sub,foot,h=5.5):
 num={1: 1, 2: 2, 9: 3, 6: 4, 3: 5, 12: 6, 4: 7, 5: 8, 7: 9, 8: 10, 13: 11, 10: 12, 11: 13}[num]  # consecutive number in print; stable file names correspond to the task
 f=plt.figure(figsize=(10.8,h)); f.text(.016,.966,f'{num:02d}',size=16.5,color=teal,weight='bold',va='top');f.text(.075,.966,title,fontsize=16.5,weight='bold',va='top');f.text(.016,.966-.36/h,sub,size=11.6,va='top',color=gray)
 f.add_artist(Line2D([.016,.983],[.42/h]*2,transform=f.transFigure,lw=1,color=fog));f.text(.016,.14/h,foot,fontsize=11.35,color=dark)
 ledger.append({'figure':num,'title':title,'sample':sub,'caption':foot})
 return f
def done(f,stem,source):
 f.canvas.draw(); r=f.canvas.get_renderer(); problems=[]
 for x in list(f.texts)+[txt for ax in f.axes for txt in [ax.title,ax.xaxis.label,ax.yaxis.label,*ax.texts]]:
  if not x.get_text() or not x.get_visible():continue
  e=x.get_window_extent(r)
  if e.width>1 and e.height>1 and (e.xmin<0 or e.ymin<0 or e.xmax>f.bbox.width or e.ymax>f.bbox.height): problems.append((x.get_text(),e.bounds))
 assert not problems, problems
 ledger[-1].update(file=stem,source=source)
 f.savefig(F/(stem+'.png'),dpi=200);f.savefig(F/(stem+'.pdf'),metadata={'Creator':'ШАД | Аудит расстояний','Title':ledger[-1]['title']});plt.close(f)
def dots(c,lab,style='o',ms=9):return Line2D([],[],marker=style,color=c,ms=ms,lw=0,label=lab)
def legend(f,arts,y=.807,n=None):f.legend(handles=arts,bbox_to_anchor=(.50,y),loc='center',ncol=n or len(arts),columnspacing=1.6,handlelength=1,handletextpad=.53,borderaxespad=0)
def pair_data(tab):return np.array(sorted(set((int(r['n']),int(r['k']))for r in tab))).T
frame=read(D/'evidence_status.csv');cat=read(D/'catalog_final.csv'); strict=read(D/'strict_database.csv'); old=read(D/'duplichan_parameters.csv');old=[r for r in old if r['source']=='D102']; q=read(A/'strata.csv');panels=[r for r in q if r['unit']=='panel'];fs=[r for r in q if r['unit']=='family'];cv=read(A/'coverage.csv');cvp=read(A/'coverage_by_panel.csv');bins=read(A/'bins.csv');color={'A2':teal,'B1':orange,'C1':blue}
assert len(frame)==671 and len(panels)==7 and len(fs)==52
# Matched left-hand scales. Right panels explicitly magnify the origin.
for first in [True,False]:
 if first:
  f=base(1,'Длины и размерности декабрьской выборки','671 строка • 275 разных пар (n, k) • по одной точке на пару • 7 панелей','Строгое равенство есть только при n ≤ 768. При больших n остаются интервалы.',5.8)
  legend(f,[dots(blue,'C1: интервал (213)'),dots(orange,'B1: сообщение (28)','s'),dots(teal,'A2: доказано (34)','D')],.815)
 else:
  f=base(2,'Длины и размерности опубликованных кодов','Duplichan, 20.12: 15 019 032 записи, 15 107 пар • каталог: 150 записей • без произведений','Общая шкала слева сохраняет длинные коды ШАД; справа видны границы прямого покрытия.',5.8)
  legend(f,[dots(blue,'Duplichan (15 107 пар)'),dots(orange,f'Каталог ({N(pair_data(cat).shape[1])} пар)','+'),dots(teal,'ШАД (275 пар)','x')],.815)
 for i in [0,1]:
  ax=f.add_axes([.09+.484*i,.221,.40,.48]); ax.set_title('Вся область' if not i else 'Увеличение у начала координат',size=12.4)
  xmax,ymax=(4200,2860) if not i else ((1050,570) if first else (490,290))
  if first:
   for j,g in enumerate(['C1','B1','A2']):
    z=pair_data([r for r in frame if r['grade']==g]);assert z.shape[1]==[213,28,34][j]; ax.scatter(*z,color=color[g],s=[19,28,29][j],alpha=.87,marker=['o','s','D'][j],edgecolors='white',linewidths=.40)
  else:
   ax.scatter(*pair_data(strict),color=blue,s=1.7 if i else 1,alpha=.55,linewidths=0,rasterized=True)
   ax.scatter(*pair_data(cat),color=orange,s=24 if i else 15,alpha=.89,marker='+',linewidths=1.0)
   ax.scatter(*pair_data(frame),color=teal,s=24,marker='x',linewidths=1.25,alpha=.89)
  if i==0:ax.add_patch(Rectangle((0,0),1050 if first else 490,570 if first else 290,fill=False,edgecolor=ink,ls=(0,(4,3)),lw=1))
  ax.grid();ax.set(xlim=(0,xmax),ylim=(0,ymax),xlabel='Длина n, бит',ylabel='Размерность k, бит');ax.xaxis.set_major_locator(mt.MaxNLocator(6,integer=True));ax.yaxis.set_major_locator(mt.MaxNLocator(5,integer=True))
 done(f,'01_benchmark_nk' if first else '02_published_nk','data/evidence_status.csv; data/strict_database.csv; data/catalog_final.csv')
# distinct pairs
f=base(3,'Какие пары (n, k) доступны для нового кода','275 пар • C: 140 из 150 записей с заявкой на точное d • S: проверенная часть базы 20.12','Синим — без требования доказать d. Зелёным — точное d нового, а не исходного кода.',5.9)
a=f.add_axes([.385,.216,.574,.623]);cases=['C_tensor','D102_tensor','CD102_tensor','CD102_tensor_direct','CD20_tensor_direct','S_tensor','S_four','controls'];labs=['Тензор • C','Тензор • Duplichan, v2.102','Тензор • C и база v2.102','Прямо или тензор • C и база v2.102','Прямо или тензор • C и база 20.12','Тензор • S','Тензор, сумма или Плоткин • S','Подкоды BCH • контроль'];values=[int(next(r for r in cv if r['scenario']==j)['exact_nk']) for j in cases];assert values==[1,4,22,55,149,98,205,275]
y=np.arange(len(cases));a.barh(y,values,color=[blue]*5+[teal]*3,height=.57);a.set_yticks(y,labs);a.set_ylim(7.55,-.58);a.grid(axis='x');a.set_xlim(0,301);a.set_xticks([0,55,110,165,220,275]);a.set_xlabel('Число разных пар из 275');a.axhline(4.5,color=light,ls='--',lw=1);a.tick_params(axis='y',length=0,pad=8)
for i,j in enumerate(values):a.text(j+4,i,str(j),va='center',weight='bold',size=11.5)
done(f,'03_coverage','analysis/coverage.csv')
# two related histograms using fixed bin edges
for metric in ['R','delta']:
 rate=metric=='R';groups=['frame' if rate else 'frame_AB','frame_A2','D20','S']; cs=[blue,orange,gray,teal]
 if rate:f=base(4,'Скорость кода: одни интервалы, разные частоты','Доля внутри каждой серии • шаг 0,1 • учтена вся выборка ШАД, A2 — её часть','У всех серий есть коды средней скорости. Это не обеспечивает совпадение частот или длин.',5.55)
 else:f=base(5,'Относительное расстояние: смещение строгого слоя','A2 и S доказаны • B1 и остальная база — заявления • без значений d исключено 447 строк ШАД','В S доля δ < 0,1 равна 98,8%. Данные 56 доказанных строк не описывают всю выборку.',5.55)
 labs=['ШАД (671)' if rate else 'A2+B1 (224)','A2 (56)','20.12 (15 019 032)','S (1 743 274)'];a=f.add_axes([.093,.228,.88,.502]);legend(f,[Patch(color=c,label=l)for c,l in zip(cs,labs)],.802)
 for j,t in enumerate(groups):
  rows=[r for r in bins if r['source']==t and r['metric']==metric];assert len(rows)==10;v=[100*float(r['share']) for r in rows];assert abs(sum(v)-100)<1e-7
  a.bar(.05+np.arange(10)*.1+(j-1.5)*.0205,v,width=.019,color=cs[j]); x=np.argmax(v);dx=0 if rate else [-.009,.016,0,0][j]
  a.text(.05+x*.1+(j-1.5)*.0205+dx,max(v)+(1.5 if rate else 3),p(max(v)),ha='right' if ((rate and j==0) or (not rate and j==2)) else 'center',fontsize=9.8 if not rate and j==0 else 10.6,color=cs[j],weight='bold')
 a.set_xticks(np.arange(11)/10,[str(j/10).replace('.',',') for j in range(11)]);a.set(xlim=(0,1),ylim=(0,46 if rate else 112),xlabel='Скорость R = k/n' if rate else 'Относительное расстояние δ = d/n',ylabel='Доля записей, %');a.grid(axis='y');a.set_yticks(np.arange(0,46 if rate else 112,10 if rate else 25))
 done(f,'04_rates' if rate else '05_relative_distance','analysis/bins.csv')
# status decomposition by unit
f=base(6,'Доказательность зависит от единицы учёта','671 строка, 611 входов и 479 известных групп • одинаковый вес каждой единицы в своей строке','Повторы особенно часты у B1: 168 строк относятся к 60 родителям. A2: 56 разных родителей.',5.35);a=f.add_axes([.287,.238,.679,.484]);legend(f,[Patch(color=c,label=l)for c,l in [(teal,'A2 • подтверждено'),(orange,'B1 • сообщено'),(blue,'C1 • интервал')]],.797)
levels=['rows','unique_id','subspaces','parents','nk'];l=['Строки','Идентификаторы','Пространства','Родители','Пары (n, k)'];d={z['name']:z for z in q if z['unit']=='total'};left=np.zeros(5);y=np.arange(5);ns=np.array([int(d['all'][key])for key in levels]);a.set_yticks(y,[f'{j}  ·  {n}'for j,n in zip(l,ns)])
for src,c in [('A',teal),('B',orange),('C',blue)]:
 vals=np.array([int(d[src][key])for key in levels]);w=100*vals/ns;a.barh(y,w,left=left,height=.69,color=c)
 for i,score in enumerate(vals):a.text(left[i]+w[i]/2,i,str(score),color='white',size=11.35,weight='bold',ha='center',va='center')
 left+=w
assert np.allclose(left,100);a.set(xlim=(0,100),ylim=(4.55,-.55),xlabel='Доля единиц, %  ·  внутри полос — количество');a.tick_params(axis='y',length=0,pad=8);a.spines['left'].set_visible(False);done(f,'06_evidence','analysis/strata.csv')
# Coverage normalized inside panel-pairs, not rows
f=base(7,'Покрытие неодинаково по панелям','285 сочетаний «панель × пара» • в ячейке — число пар, цвет — доля от знаменателя строки','Правые столбцы — метка старого объекта. Предыдущие три — доступность кода с такими n, k.',5.95)
a=f.add_axes([.236,.195,.738,.567]);cols=['CD20_tensor_direct','S_tensor','S_four','orig_has_AB','orig_has_A'];u=np.array([[int(next(z for z in cvp if z['panel']==r['name'] and z['scenario']==c)['pairs_covered'])for c in cols]for r in panels]);ns=np.array([int(t['nk'])for t in panels]);frac=u/ns[:,None];assert sum(ns)==285
cm1=LinearSegmentedColormap.from_list('blue',[bg,blue]);cm2=LinearSegmentedColormap.from_list('green',[bg,teal]);
for i,j in np.ndindex(u.shape):
 v=frac[i,j];a.add_patch(Rectangle((j-.494,i-.47),.988,.94,fc=(cm1 if j<3 else cm2)(v)));a.text(j,i,f'{u[i,j]} / {ns[i]}',ha='center',va='center',color='white' if v>.63 else ink,weight='bold',size=11.85)
a.set(xticks=range(5),yticks=range(7),xlim=(-.5,4.5),ylim=(6.5,-.5));a.set_yticklabels([r['name']for r in panels]);a.set_xticklabels(['C + 20.12¹','S: тензор','S: 3 схемы','A2 или B1','только A2'],fontsize=11.3);a.xaxis.tick_top();a.tick_params(axis='both',length=0,pad=7);a.spines[:].set_visible(False);a.axvline(2.5,color='white',lw=6);f.text(.239,.123,'¹ Параметры или тензор: 140 меток каталога и полная база от 20.12.',size=11.2,color=gray);done(f,'07_panels','analysis/coverage_by_panel.csv; analysis/strata.csv')
# families
f=base(8,'На какие семейства приходятся строгие метки','671 строка • исходные 52 ярлыка • показаны 7 крупнейших, остальные 45 сгруппированы','Из 56 строгих строк 39 относятся к cyclic. У 42 из 52 исходных ярлыков нет ни одной A2.',5.8)
fs.sort(key=lambda t:(-int(t['rows']),t['name']));assert all(int(x['rows'])==4 for x in fs[7:]);g=[[r]for r in fs[:7]]+[fs[7:]];labs=[e[0]['name']for e in g[:-1]]+['Остальные 45'];a=f.add_axes([.213,.22,.756,.519]);legend(f,[Patch(color=c,label=l)for c,l in [(teal,'A2'),(orange,'B1'),(blue,'C1')]],.81);y=np.arange(8);left=np.zeros(8)
for key,c in [('A_rows',teal),('B_rows',orange),('C_rows',blue)]:
 vals=np.array([sum(int(r[key])for r in v)for v in g]);a.barh(y,vals,left=left,color=c,height=.68)
 for i,v in enumerate(vals):
  if v>12 and i in (0,7):a.text(left[i]+v/2,i,str(v),color='white',ha='center',va='center',size=11.7,weight='bold')
 left+=vals
for i,v in enumerate(left):a.text(v+3,i,str(int(v)),va='center',size=11.8,weight='bold')
a.set(ylim=(7.55,-.55),xlim=(0,223),yticks=y,yticklabels=labs,xlabel='Число строк ШАД  ·  итог справа от полосы');a.grid(axis='x');a.tick_params(axis='y',length=0,pad=8);done(f,'08_families','analysis/strata.csv')
# catalogue size
f=base(9,'Число записей и разнообразие параметров','Четыре источника и строгий срез S • ось X логарифмическая • источники пересекаются','У базы 20.12 около тысячи строк на пару в среднем. Это не тысяча независимых испытаний.',5.25);a=f.add_axes([.231,.245,.746,.48]);dset=[('Duplichan, 20.12',strict,'total'),('S из базы 20.12',[r for r in strict if int(r['verified'])],'verified'),('Duplichan, v2.102',old,'rows'),('Выборка ШАД',frame,''),('Каталог C',cat,'')];legend(f,[dots(teal,'Разные (n, k)','D'),dots(blue,'Записи','o')],.796);a.set_xscale('log')
for i,(l,rows,key)in enumerate(dset):
 a1=pair_data(rows).shape[1];b1=sum(int(r[key])for r in rows)if key else len(rows);a.plot([a1,b1],[i,i],color=light,lw=2.8);a.plot([b1],[i],'o',c=blue,ms=8);a.plot([a1],[i],'D',c=teal,ms=7);a.text(a1*.75,i,N(a1),ha='right',va='center',size=11.4,color=teal,weight='bold');a.text(b1*1.35,i,N(b1),ha='left',va='center',size=11.4,color=blue,weight='bold')
a.set(xlim=(16,2.1e8),ylim=(4.48,-.52),yticks=range(5),yticklabels=[z[0]for z in dset],xlabel='Количество, логарифмическая шкала');a.set_xticks([10**x for x in [2,3,4,5,6,7,8]],['100','1 тыс.','10 тыс.','100 тыс.','1 млн','10 млн','100 млн']);a.xaxis.set_minor_locator(mt.NullLocator());a.grid(axis='x');a.tick_params(axis='y',length=0,pad=7);done(f,'09_counts','data/strict_database.csv; data/duplichan_parameters.csv; data/evidence_status.csv; data/catalog_final.csv')
# label attrition. absolute count disjoint rows; same coordinate counts for ties printed
f=base(10,'Фильтрация исключает все 99 различий средних','Linear против SUM • средний конечный вес в каждой из 671 строк • одинаковый бюджет внутри строки','Строгий срез не различает методы по этой метрике. Равенство средних не доказывает оптимум.',5.30);a=f.add_axes([.26,.24,.715,.464]);w=read(A/'weighting.csv');levels=['all','C','AB','A'];sub=[next(s for s in w if s['scope']==j and s['unit']=='row' and s['first']=='Linear' and s['second']=='SUM') for j in levels];l=['Все 671','Только C1 • 447','A2 или B1 • 224','Только A2 • 56'];y=np.arange(4);left=np.zeros(4);pal=[teal,gray,orange];legend(f,[Patch(color=c,label=s)for c,s in zip(pal,['Меньше у Linear','Поровну','Меньше у SUM'])],.791)
for k,c in zip(['first_smaller','equal','second_smaller'],pal):
 v=np.array([int(r[k])for r in sub]);a.barh(y,v,height=.64,left=left,color=c)
 for i,j in enumerate(v):
  if j>0:
   if j>=40:a.text(left[i]+j/2,i,str(j),ha='center',va='center',weight='bold',color='white')
   else:a.text(-9,i,str(j),ha='right',va='center',weight='bold',color=c)
 left+=v
assert list(left)==[671,447,224,56];a.set(ylim=(3.47,-.47),xlim=(-55,685),yticks=y,yticklabels=l,xlabel='Число строк  ·  последние две строки вложены');a.set_xticks(range(0,680,100));a.grid(axis='x');a.spines['left'].set_visible(False);a.tick_params(axis='y',length=0);done(f,'10_filter','analysis/weighting.csv')
# identification bounds
f=base(11,'Знак разности точных попаданий не установлен','Linear минус SUM • 2 241 парная отсечка, последняя строка — по одной на запуск (2 121)','Отрезок — внешние границы по известным ограничениям. Это не доверительный интервал.',5.4);a=f.add_axes([.335,.232,.632,.581]);w=read(A/'impact_differences.csv');sub=[next(r for r in w if r['scope']==scope and r['sources']==k and r['method_1']=='Linear' and r['method_2']=='SUM') for scope,k in [('all_cutoffs','three'),('all_cutoffs','archive'),('all_cutoffs','finite'),('all_cutoffs','all'),('longest','all')]];lab=['Слова трёх серий','+ другие журналы','+ общие границы¹','Оба уточнения','Последняя отсечка²'];
for i,r in enumerate(sub):
 x1=int(r['low']);x2=int(r['high']);c=blue if i<3 else teal;a.plot([x1,x2],[i]*2,lw=3.0,marker='o',color=c);a.text(x1-1,i,'−'+str(-x1),va='center',ha='right',weight='bold',color=c);a.text(x2+1,i,'+'+str(x2),va='center',ha='left',weight='bold',color=c)
a.set(yticks=range(5),yticklabels=lab,ylim=(4.52,-.5),xlim=(-30,14),xlabel='Разность чисел попаданий в истинный минимум');a.axvline(0,color=ink,ls='--');a.tick_params(axis='y',length=0,pad=8);a.grid(axis='x');a.spines['left'].set_visible(False);f.text(.017,.099,'¹ Без других журналов.    ² С обоими уточнениями; не отдельные повторные запуски.',size=10.7,color=gray);done(f,'11_identification','analysis/impact_differences.csv')
# finite exclusion
f=base(12,'Совпадение параметров не восстановило ни один код','Оба множителя из S • 1 743 274 доступные записи • проверка на 671 строке независимо повторена','Остаток после каждого необходимого условия. Вывод ограничен произведениями из S.',5.7);a=f.add_axes([.371,.22,.602,.623]);z=json.loads((V/'tensor_final.json').read_text());remaining=[671,z['rows']];
for v in ('distance interval','parity','Gram rank or parity','projection','hull square'):remaining.append(remaining[-1]-z['first_reason'][v]);
assert remaining==[671,349,301,247,10,9,0];labs=['Полная рамка ШАД','Совпадают n и k','Возможно такое d','Совместима чётность','Совпадает ранг Грама','Тест транзитивности¹','Квадрат пересечения'];a.barh(np.arange(7),remaining,color=[gray,blue,blue,blue,orange,orange,teal],height=.62);a.set(yticks=range(7),yticklabels=labs,xlim=(0,738),ylim=(6.6,-.6),xlabel='Число строк с неотвергнутым кандидатом');a.tick_params(axis='y',length=0,pad=8);a.grid(axis='x');f.text(.017,.096,'¹ Необходимое условие при нулевом пересечении с двойственным кодом.',size=10.7,color=gray)
for i,t in enumerate(remaining):a.text(t+8,i,str(t),ha='left',va='center',weight='bold',color=ink if t else teal)
done(f,'12_exclusion','analysis/tensor_final.csv; verification/tensor_final.json')
# change on paired old frame
f=base(13,'У контрольных кодов иные относительные расстояния','56 исходных строк A2 • 34 пары (n, k) • на каждую пару подставлен один проверенный подкод BCH','Для 40 строк контрольное d меньше, для 16 больше. На диагонали нет ни одной точки.',5.7);a=f.add_axes([.106,.227,.593,.59]);ctr=collections.Counter((int(s['exact'])/int(s['n']),int(s['control_d'])/int(s['n'])) for s in frame if s['grade']=='A2');assert sum(ctr.values())==56 and all(x!=y for x,y in ctr);a.plot([0,.20],[0,.20],ls='--',color=gray,lw=1.35)
for (x,y),cnt in sorted(ctr.items(),key=lambda z:-z[1]):a.scatter(x*100,y*100,s=55*cnt,c=teal if y>x else orange,edgecolors='white',linewidths=.85,alpha=.85)
a.lines[0].set_data([0,20],[0,20]);a.set(xlim=(0,20),ylim=(0,20),xlabel='Старое d/n, %',ylabel='Контрольное d/n, %',xticks=range(0,21,4),yticks=range(0,21,4));a.grid();f.text(.742,.728,'По строкам',weight='bold',size=13.7);f.text(.742,.635,'16  •  выше',weight='bold',color=teal);f.text(.742,.57,'40  •  ниже',weight='bold',color=orange);f.text(.742,.392,'Площадь точки —\nчисло совпавших\nнаблюдений.',size=11.6,linespacing=1.4);f.text(.742,.26,'Пунктир: равенство.',size=11.5,color=gray);done(f,'13_paired_delta','data/evidence_status.csv; analysis/control_shifts.csv')
put(F/'index.csv',sorted(ledger,key=lambda row:row['figure']));print('figure pairs',len(ledger))
