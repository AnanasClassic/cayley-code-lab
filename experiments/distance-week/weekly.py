"""Generate reproducible tables and long CSV from the unpacked snapshot."""
import json,csv,statistics as st,collections
from pathlib import Path
from html import escape
root=Path(__file__).resolve().parent
a=json.loads((root/'benchmarks.json').read_text())
idx={r['id']:r for r in a}
groups=[('CodeTables',True),('LDPC',True),('LDPC',False),('Hernando',True),('Legacy',True),('Legacy',False)]
names=['CodeTables','LDPC · минимум','LDPC · граница','CALGO','Доп. · минимум','Доп. · без ориентира']
sets=[[r for r in a if r['group']==g and bool(r['exact'])==exact] for g,exact in groups]
assert list(map(len,sets))==[121,9,10,10,13,8]
methods=['m4riRW','QDistRndMW','QDistEvol','BP-OSD','BP-100','GEStim','CCStim','UEStim','Gurobi','MIP-SCIP','CLISAT','m4riCC','Magma','GUAVA','GUAVA-MW','BZ5','BZ-vector']
labels={'BP-OSD':'BP-OSD · 10 000','BP-100':'BP-OSD · 100','GUAVA':'GUAVA · MinimumDistance','GUAVA-MW':'GUAVA · minimum-weight','BZ5':'BZ · скалярный','BZ-vector':'BZ · SSE'}
def hit(r,m):
 w=r['local'][m].get('weight')
 return w is not None and w<=r['reference']
def score(batch,m):
 b=[r for r in batch if m in r['local']]
 if not b:return '—'
 if b[0]['reference'] is None:
  n=sum(r['local'][m].get('weight')==min(x['weight'] for x in r['local'].values() if x.get('weight')) for r in b)
 else:n=sum(hit(r,m) for r in b)
 return f'{n}/{len(b)}'
table=[['Метод',*names,'Лимит¹']]
for m in methods:
 b=[r['local'][m] for r in a if m in r['local']]
 table.append([labels.get(m,m),*[score(s,m) for s in sets],str(sum(x['status']=='timeout' for x in b)) if any('limit' in x for x in b) else '—'])
with (root/'runs.csv').open('w',newline='',encoding='utf-8-sig') as f:
 w=csv.writer(f,lineterminator='\n');w.writerow('group id n k reference exact method paper_weight paper_seconds paper_completed local_weight local_seconds status limit seed trials at_returned_weight'.split())
 for r in a:
  for m in sorted(set(r['paper'])|set(r['local'])):
   p=r['paper'].get(m,{});x=r['local'].get(m,{})
   w.writerow([r[k] for k in ['group','id','n','k','reference','exact']]+[m,p.get('weight'),p.get('seconds'),p.get('completed'),x.get('weight'),x.get('seconds'),x.get('status'),x.get('limit'),347 if x and m in methods[:8] else None,10000 if m=='m4riRW' else x.get('trials'),x.get('at_returned_weight')])
def fmt(n):return f'{n:g}'.replace('.',',')
def pilot(file):
 rows=list(map(json.loads,(root/file).read_text().splitlines()))
 out=[['Код','Минимум','Вес без пар²','Вес с парами²','Попадания без пар','С парами']]
 wins=ties=loss=0
 for name in dict.fromkeys(x['id'] for x in rows):
  ref=idx[name]['reference']
  b=[{x['seed']:x['weight'] for x in rows if x['id']==name and x['pairs']==p} for p in (0,5)]
  assert len(b[0])==10 and b[0].keys()==b[1].keys()
  for seed,x in b[0].items():
   y=b[1][seed];wins+=y<x;ties+=y==x;loss+=y>x
  out.append(['mat023' if name=='BZ_23' else name,str(ref),*[fmt(st.median(x.values())) for x in b],*[str(sum(v==ref for v in x.values()))+'/10' for x in b]])
 assert len(out)==7
 times=[fmt(round(st.median(x['seconds'] for x in rows if x['pairs']==p),3)) for p in (0,5)]
 hits=[sum(x['weight']==idx[x['id']]['reference'] for x in rows if x['pairs']==p) for p in (0,5)]
 return out,f'Минимум найден в {hits[0]} из 60 запусков без пар и в {hits[1]} из 60 с парами. В 60 парных сравнениях поиск с парами дал меньший вес в {wins} случаях, такой же в {ties}, больший в {loss}. Медианное время запуска без пар и с парами составило {times[0]} и {times[1]} с соответственно.'
fixed,fs=pilot('pairs.jsonl');timed,ts=pilot('timed.jsonl')
def html(t):
 def row(r,k):return '<tr>'+''.join('<'+k+'>'+escape(x)+'</'+k+'>' for x in r)+'</tr>'
 return '<div class="scroll"><table><thead>'+row(t[0],'th')+'</thead><tbody>'+''.join(row(r,'td') for r in t[1:])+'</tbody></table></div>'
def md(t):return '\n'.join('| '+' | '.join(r)+' |' for r in [t[0],['---']*len(t[0]),*t[1:]])
intro='15 серий охватывают все 171 матрицу. В отдельной серии BP-OSD по 10 000 испытаний готовы '+str(sum('BP-OSD' in r['local'] for r in a))+' матриц. Magma приведена только по статье.'
legend='Дробь показывает число попаданий среди обработанных матриц. Для 153 кодов цель — известный минимум, для десяти LDPC — опубликованная граница. На восьми кодах без ориентира считаем совпадения с лучшим весом среди этих запусков, включая ничьи. ¹ Число остановок по времени за все наборы. Бюджеты различаются.'
protocol='Взяли все шесть кодов с известным минимумом, где исходный m4riRW промахнулся. На каждом сравнили обычный поиск (pairs=0) и поиск с парами столбцов (pairs=5). Это штатная возможность dist_m4ri. Число 5 задаёт количество случайных строк для группировки столбцов. В каждой паре одинаковый seed, порядок запуска чередуется. Один поток, Apple M4. Выборка подобрана по ошибкам, поэтому вывод относится к этим шести кодам. Эти запуски не заменяют основные результаты.'
blocks=[('Все наборы и методы',intro,table,legend),('Проверка идеи за одну секунду',protocol,timed,ts),('Проверка при 10 000 шагах','Для контроля повторили сравнение с фиксированным числом шагов. ² В обоих опытах указан медианный вес за десять запусков. Для секундного лимита использованы seed 2001–2010, для фиксированного числа шагов 1001–1010.',fixed,fs)]
(root/'tables.md').write_text('\n\n'.join('## '+h+'\n\n'+p+'\n\n'+md(t)+'\n\n'+q for h,p,t,q in blocks)+'\n')
(root/'tables.html').write_text(''.join('<h3>'+h+'</h3><p>'+p+'</p>'+html(t)+'<p class="note">'+q+'</p>' for h,p,t,q in blocks))
