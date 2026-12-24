from ghaudit import mat,witness,sha
import json,csv,statistics as st
from pathlib import Path as P
out=P('../../outputs/01a26aa1-a19a-7463-afc2-89b6839760a7')
H=[r for r in json.load(open('ghcheck/benchmarks.json')) if r['group'] in ('CodeTables','LDPC')]
methods=['local','QDistEvol','QDistRndMW']
Q=methods[1:]
lines=['# Классические коды · проверка методики','', '[Webster и др., таблицы 5 и 7](https://arxiv.org/html/2603.22532v2#S5.SS2) · [Архив](https://github.com/AnanasClassic/cayley-code-lab/tree/7bcecd7c1addb49c9a28c043696b2ef2645ccbd0/experiments/distance-week)','', '## Проверка сохранённых повторов','', 'Доля внутренних испытаний, достигших целевого веса. По 10 000 испытаний на матрицу, seed 347 в повторе. Это зависимые наблюдения. Перепроверены хеши матриц, носители найденных слов, совпадение с архивом и число попаданий.','', '| Набор | Метод | Статья | Повтор | Матриц с попаданием в повторе |','|---|---|---:|---:|---:|']
for g in ('CodeTables','LDPC'):
 for m in Q:
  a=[r for r in H if r['group']==g]
  counts=[]
  for r in a:
   raw=P('ghcheck/H',r['id']+'.txt').read_bytes()
   x=json.load(open('results/ghext/'+m+'-'+r['id']+'.json'))
   assert x['H']==sha(raw)==r['H_sha256'] and x['counts']['trials']==10000 and x['seed']==347
   t,w,s=x['events'][-1];witness(r,mat(raw,r['n'],r['n']-r['k']),s,w)
   assert w==r['reference']==r['local'][m]['weight']==r['paper'][m]['weight'] and sorted(s)==sorted(r['local'][m]['support'])
   assert x['counts']['hits_first_epoch']==r['local'][m]['at_returned_weight']
   counts.append(x['counts']['hits_first_epoch'])
  lines.append(f"| {g} | {m} | {sum(r['paper'][m]['at_returned_weight']for r in a)/len(a)/100:.2f}% | {sum(counts)/len(a)/100:.2f}% | {len(a)}/{len(a)} |")
print(*lines[-4:],sep='\n')
lines+=['','## Новый пилот на Mac','', '140 знакомых матриц, три запуска на метод с seed 271101–271103. Порядок методов перемешан внутри пары матрица–seed. Четыре параллельных процесса. Время до первого подтверждённого слова веса ≤ цели, включая чтение H. Цель доступна только при оценке. У local учитывается старт процесса, QDist работает в прогретом Python. Часть первых запусков пересеклась с отладочной серией. Сравнивать скорость реализаций по этому пилоту рано.','', 'Для 121 CodeTables и 9 LDPC цель точная, для 10 LDPC это верхняя граница. Каждый столбец времени показывает число успешных запусков. Последний столбец — среднее время до цели с заменой промаха на 250 мс. Меньше лучше.','', '| Группа | Метод | Запусков | 10 мс | 50 мс | 250 мс | Среднее, мс |','|---|---|---:|---:|---:|---:|---:|']
rows=[]
for r in H:
 raw=P('ghcheck/H',r['id']+'.txt').read_bytes();h=mat(raw,r['n'],r['n']-r['k'])
 for seed in range(271101,271104):
  for m in methods:
   x=json.load(open(f"results/pilot140final/{r['id']}-{seed}-{m}.json"))
   assert (x['H'],x['id'],x['seed'],x['m'])==(sha(raw),r['id'],seed,m)
   for t,w,s in x['events']:witness(r,h,s,w)
   e=[(t,w)for t,w,s in x['events']if t<=.25]
   hit=next((1000*t for t,w in e if w<=r['reference']),None)
   rows.append(dict(group=r['group'],id=r['id'],exact=r['exact'],target=r['reference'],seed=seed,method=m,hit_ms=hit,best250=e[-1][1]if e else None,wall=x['elapsed']))
for g in ('CodeTables','LDPC','LDPC exact','LDPC bound'):
 for m in methods:
  a=[x['hit_ms'] or 1e9 for x in rows if x['method']==m and g in (x['group'],x['group']+(' exact'if x['exact']else ' bound'))]
  lines.append(f'| {g} | {m} | {len(a)} | '+ ' | '.join(str(sum(t<=c for t in a))for c in (10,50,250))+f' | {st.mean(min(t,250)for t in a):.2f} |')
print(*lines[-12:],sep='\n')
lines+=['','## Следующий эксперимент','','Отдельно повторить фиксированные 10 000 испытаний из статьи. Для сравнения по времени использовать одинаковый режим запуска, закрепление за ядрами, несколько независимых повторов и контрольные точки до 120 секунд. Считать пропуски, интервалы с повторной выборкой матриц и результаты по семействам. Проверку обобщения проводить на новых матрицах после фиксации настроек.']
with (out/'pilot140.csv').open('w')as f:
 w=csv.DictWriter(f,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)
(out/'pilot140.md').write_text('\n'.join(lines)+'\n')
assert len(rows)==1260 and all(r['best250'] for r in rows)
lines+=['','## Сравнение по весу к 250 мс','','Единица сравнения — матрица. Сравниваются суммы трёх весов, что эквивалентно сравнению средних. Победа означает меньший средний вес у local. Δ — средний вес local минус средний вес соперника.','', '| Набор | Соперник | Победы | Ничьи | Поражения | Δ, бит |','|---|---|---:|---:|---:|---:|']
for g in ('CodeTables','LDPC'):
 for m in Q:
  delta=[sum(x['best250']*((x['method']=='local')-(x['method']==m))for x in rows if x['id']==r['id'])for r in H if r['group']==g]
  lines.append(f"| {g} | {m} | {sum(v<0 for v in delta)} | {delta.count(0)} | {sum(v>0 for v in delta)} | {st.mean(delta)/3:+.3f} |")
print(*lines[-4:],sep='\n')
(out/'pilot140.md').write_text('\n'.join(lines)+'\n')
