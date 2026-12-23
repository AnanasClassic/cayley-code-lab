import tarfile,shutil
from qpanel import verify
stats={(r['group'],r['method']):r for r in csv.DictReader(open(out.parent/'web193321.csv'))}
shutil.copy(out.parent/'web193321.csv',out/'web193321.csv')
ref={r['id']:r for r in json.load(open('ghcheck/benchmarks.json'))}
meta14={r['id']:r for r in json.load(open('web171.json'))}
hits=c.defaultdict(dict)
with tarfile.open('rc14/web193321.tgz') as tf:
 for f in tf:
  a=json.load(tf.extractfile(f));i=a['id'];m=a['m'];e=a['events']
  verify(meta14[i],Path('ghcheck/H',i+'.txt').read_bytes(),e,a['wall'])
  assert a['sec']==1 and all(t<=1 for t,w,_ in e) and m not in hits[i,a['seed']]
  hits[i,a['seed']][m]=next((t for t,w,_ in e if ref[i]['exact'] and w==ref[i]['reference']),np.inf)
assert len(hits)==513 and all(len(a)==8 for a in hits.values())
for (group,m),z in stats.items():
 aa=[v for (i,j),v in hits.items()if ref[i]['exact'] and group in ('All',ref[i]['group'])]
 tt=[a[m]for a in aa]
 assert round(st.median(tt)*1000,4)==float(z['median_ms'])
 assert [len(tt),sum(t<=.01 for t in tt),sum(t<=1 for t in tt),sum(a['SUM']<a[m]for a in aa),sum(a['SUM']==a[m] for a in aa),sum(a['SUM']>a[m]for a in aa)]==[int(z[h])for h in list(z)[2:3]+list(z)[4:]]
def val(z):return f'{float(z):.4f}'.replace('.',',') if z!='inf' else 'н/д'
def grid(labels,body,best,area):
 ax=fig.add_axes(area);ax.axis('off');ax.set(xlim=(0,1),ylim=(len(body)-.43,-1.7))
 edges=np.r_[0,np.linspace(.21,1,len(labels))]
 for j,row in enumerate([labels]+body,-1):
  if j>=0 and j%2:ax.axhspan(j-.5,j+.5,color='#f0f0f0',lw=0)
  for k,s in enumerate(row):
   assert k+1<len(edges),(row,edges)
   x,y=edges[k:k+2];win=(j,k)in best
   if win:ax.add_patch(p.Rectangle((x+.001,j-.48),y-x-.002,.96,color='#171717',lw=0))
   ax.text((x+y)/2 if k else .008,j-.08 if j<0 else j,s,va='center',ha='center'if k else 'left',color='white'if win else 'black',size=12.5 if j<0 else 13,weight='bold'if win or j<0 else 'normal')
 for y in [-.5,len(body)-.5]:ax.axhline(y,color='black',lw=1)
warm=['SUM','SD','local','QDistEvol','QDistRndMW']
page('WEB171   /   Время поиска минимального кодового слова','153 матрицы с доказанным минимумом × 3 старта. Каждый метод работал в прогретом процессе. Лимит на один запуск — 1 с.')
fig.text(.04,.785,'SUM† достиг минимума раньше QDistEvol в 458 из 459 пар',weight='bold',size=19)
fig.text(.04,.734,'В оставшейся паре оба метода исчерпали секунду на H-102. Отношение медиан времени QDistEvol и SUM† равно 6,7.',size=13)
body=[]
for m in warm:
 z=stats['All',m];body.append([names[m],val(z['median_ms']),z['hits_10ms'],z['hits_1s'],*[z[key] if m!='SUM'else '—'for key in list(z)[6:]]])
grid(['Метод','Медиана\nмс ↓','За 10 мс\nиз 459 ↑','За 1 с\nиз 459 ↑','SUM†\nбыстрее','Ничья','SUM†\nмедленнее'],body,{(0,1),(0,2),(0,3),(1,3)},[.04,.325,.92,.36])
fig.text(.04,.257,'Как читать сравнение',size=14,weight='bold')
fig.text(.04,.212,'Сравнивается время до первого слова известного минимального веса на одной матрице с одинаковым номером старта.',size=12)
fig.text(.04,.175,'Если цели достиг только один метод, он победил. Два промаха считаются ничьей. Чёрным отмечены лучшие медиана и число попаданий.',size=12)
finish('web-warm','В эксперимент вошли 171 матрица и 8 вариантов запуска. Для 18 матриц без доказанного минимума время до оптимума не оценивалось.','WEB171 использовался при разработке. Эти результаты характеризуют реализации на знакомом наборе. Три старта одной матрицы связаны между собой.')
page('WEB171   /   Как запуск процесса влияет на время','При повторном использовании процесса медиана SUM† снизилась с 1,9709 до 0,1541 мс. За секунду в обоих режимах успешны 458 из 459 запусков.')
body=[]
for m in warm[:3]:
 a,b=[stats['All',u]for u in (m+'.cold',m)]
 body.append([names[m],val(a['median_ms']),val(b['median_ms']),f"{float(a['median_ms'])/float(b['median_ms']):.1f}×".replace('.',','),a['hits_1s']+' / '+b['hits_1s']])
grid(['Реализация C++','Новый процесс\nмедиана, мс ↓','Прогретый\nмедиана, мс ↓','Отношение\nмедиан','Успехи за 1 с\nновый / прогретый'],body,{(0,1),(0,2)},[.04,.549,.92,.253])
fig.text(.04,.49,'Медиана по группам в прогретом процессе, мс  ↓',size=15,weight='bold')
groups=['CodeTables','LDPC','Hernando','Legacy']
body=[[names[m]]+[val(stats[f,m]['median_ms'])for f in groups] for m in warm]
best={(min(range(len(warm)),key=lambda j:float(stats[f,warm[j]]['median_ms'])),k)for k,f in enumerate(groups,1)}
grid(['Метод','CodeTables\n363 запуска','LDPC\n27 запусков','Hernando\n30 запусков','Legacy\n39 запусков'],body,best,[.04,.16,.92,.30])
finish('web-groups','Чёрный фон — минимальная медиана в столбце. «н/д» — к 1 с цель достигнута максимум в половине запусков. Промахи учитываются как время свыше 1 с.','В обоих режимах учитываются чтение матрицы и поиск. Новый процесс включает его создание. Для двух методов QDist измерен только прогретый режим.','Влияние запуска подтверждается внутри каждой реализации C++. Разница между методами также зависит от языка, компиляции и способа измерения.')
page('Как устроены SUM† и SD†','Оба метода ищут ненулевое слово малого веса без нейросети. Они различаются тем, какие комбинации проверяют в основной фазе.')
for y,title,lines in [
(.79,'Общая часть поиска',[
'После выбора базиса каждое кодовое слово можно представить как сумму его базисных слов по модулю 2.',
'Сначала оба метода проверяют отдельные базисные слова и суммы двух слов. Далее они меняют базис и ищут',
'перспективные суммы четырёх слов, объединяя две пары. Совпадающие единицы при сложении сокращаются.']),
(.60,'SUM†   /   Один кандидат на ключ',[
'Для пары из первой половины базиса метод сохраняет в таблице короткую двоичную подпись. Новая запись',
'с тем же ключом заменяет предыдущую. Для пары из второй половины проверяется один кандидат. Порог 15',
'относится к числу различий на 48 выбранных позициях. Полный вес слова вычисляется отдельно.']),
(.41,'SD†   /   До восьми кандидатов на общий префикс',[
'Три бита ключа задают восемь соседних ячеек. По общему префиксу метод рассматривает сразу всю восьмёрку.',
'Порог различий на 48 позициях равен 14. Более широкий поиск требует дополнительных сравнений. На WEB171',
'медианы SD† и SUM† близки. Поскольку начальная фаза общая, этот опыт не изолирует эффект проверки восьмёрки.']),
(.22,'Условия измерения',[
'Серия WEB171 на 1 с выполнена на mipt-prep, узел node006-30, четыре параллельных задания. Порядок методов',
'перемешан внутри каждой пары матрицы и старта. Проверены все 4 104 траектории, включая вес слов и условие Hx = 0.'])]:
 fig.text(.04,y,title,weight='bold',size=15)
 for j,t in enumerate(lines):fig.text(.04,y-.041-.034*j,t,size=12.4)
finish('methods','Далее приведена отдельная серия на 120 с с другого сервера. В ней C++ запускался заново, Python был прогрет. Напрямую сопоставлять времена двух серий нельзя.')
