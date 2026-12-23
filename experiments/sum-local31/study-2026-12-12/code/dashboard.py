"""Build a dependency-free, offline view from verified instance-level tables."""
import pathlib,csv,json,sys,math,statistics,collections
from pathlib import Path
from pano_plan import *
NAMES={PRIMARY:'Единый поиск', 'degree':'Выбор по степеням',L:'Списки с 64-битной сигнатурой',SD:'Таблица из 8 пар',MLP:'MLP на текущей матрице',SUM:'Порог по сумме весов',
       'rwAuto':'dist-m4ri RW Auto','QDistEvol':'QDistEvol','QDistRndMW':'QDistRndMW','race':'Пробный запуск 5 методов','choice':'Смещение для разреженных','dilute':'Импульс для разреженных',
       u(s=5,a=1,l=0):'Без смещения базисов',u(s=5,a=1,struct=0):'Без восстановления и разбиения',u(s=2,a=1):'Другой список в разреженной ветви'}
FAMILIES=dict(zip(GROUPS,['Плотные случайные','Бернулли','С вложенным словом','Чётные','Самодуальные','Двойные циркулянты','Плотные QC','Перестановочные подъёмы','Нерегулярные','Укороченные BCH','Рида–Маллера с выкалыванием','Перемешанные прямые суммы','Повторённые координаты','Разреженные со смешанными строками','Обмены рёбер','Разреженные QC']))
def pack(label):
    plan=json.loads(Path('results',label,'plan.json').read_bytes())
    cap=plan['seconds'];ms=plan['groups'][0][2]
    def read(s):return list(csv.DictReader(open(f'tables/{label}-{s}.csv')))
    rows={(x['group'],x['other']):x for x in read('contrast')if float(x['cap'])==cap}
    cases=[x for x in read('matrix')if float(x['time'])==cap]
    groups=list(FAMILIES)+['all','without-mix-sum','dense-like','sparse-visible']
    sortedms=sorted(ms,key=lambda m:float(rows['all',m]['mean_pp']))
    info={m:{g:[float(rows[g,m][k])for k in 'mean_weight mean_pp delta_pp lo hi wins ties losses H'.split()]for g in groups} for m in sortedms}
    data=[[x['name'],x['family'],int(x['n']),int(x['k']),*[round(float(x[m]),6) for m in sortedms]]for x in cases]
    for i,m in enumerate(sortedms):
        for g in FAMILIES:
            x=[z for z in data if z[1]==g]
            assert len(x)==info[m][g][-1]
            assert abs(statistics.mean(z[4+i]for z in x)-info[m][g][0])<1e-5
    return dict(cap=cap,methods=sortedms,stats=info,data=data,trials=len(plan['groups'])*len(ms),count=len(cases),
                length=[min(z[2]for z in data),max(z[2]for z in data)])
def build():
    root=Path('../../outputs');panels=[pack('pano')]
    if Path('tables/panolong-contrast.csv').is_file():panels.append(pack('panolong'))
    payload=json.dumps(dict(panels=panels,fam=FAMILIES,names=NAMES,main=PRIMARY),ensure_ascii=False,separators=(',',':')).replace('</','<\\/')
    page=Path('../paper/bench.html').read_text().replace('__BENCHMARK__',payload)
    fn=root/'comparison.html';fn.write_text(page)
    print(fn,fn.stat().st_size)
if __name__=='__main__':build()
