"""Build the standalone time dashboard directly from audited run prefixes."""
import csv,json,hashlib,datetime,collections,math
from pathlib import Path
from statistics import mean
from horizonstats import plan,TRIM
base=Path('tables');dest=Path('../../outputs/horizons.html')
labels={
 'part':'Новый общий метод','prior':'Прошлая версия','regular':'Полное восстановление регулярной формы',
 'whole':'Условие полного ранга','degree':'Выбор по плотности','rwAuto':'Внешний случайный поиск',
 'guide':'Частичное восстановление','omit':'Требование полного ранга','hidden':'С направлением по коротким проверкам','neutral':'Без направления',
 'star':'Поправка 0,7','off':'Та же схема без поправки','zero':'Отдельно настроенная схема без поправки','full':'Поправка 1,0',
 'paid':'Дополнительная строка','native':'Совпадающие параметры таблицы','direct':'Настроенная прямая таблица','low':'Без второго края',
 'late':'Квота на конечный бюджет','greedy':'Сортировка целых блоков','same':'Порядок отдельных позиций',
 'individual':'По одному биту внутри типа','ordinary':'Свободные одиночные обмены','bit':'По кратности отдельных битов',
 'limit':'Квота для точного минимума','match-limit':'Квота для минимума с той же таблицей','joins':'Предыдущий метод для групп'}
descr={
 'matlong':('10 минут','Новые матрицы из 48 семейств',288,
   'Отдельные матрицы настройки. У каждого из пяти классов было 12 конфигураций на 144 матрицах с двумя стартами. На этой проверке 96 матриц состоят из внутренних кодов 16 семейств, ещё 192 представляют 32 общие конструкции. Выбор базиса и параметры обновления могут различаться. Если локальные подпространства не распознаны, четыре варианта переходят к прежнему общему правилу.'),
 'divlong':('32 семейства','Перенос между разными конструкциями',192,
   'Шесть матриц из каждого семейства отобраны до оценки. Для одной H используются три стартовых числа. Вариант с полным рангом имеет ту же команду, что независимо настроенный вариант с полным рангом. Показан один раз. Время внешнего метода учитывается с момента вызова программы.'),
 'halfhour':('30 минут','Общий поиск на 32 семействах',192,
   'Длинное повторение всей выборки из 32 семейств. Сравнение с предыдущей версией включает несколько изменений алгоритма и реализации. Оба новых способа выбора ветви получили одинаковое число конфигураций на отдельной настройке.'),
 'pointclock':('Один час','Выбор базиса при большом бюджете',48,
   'По одному экземпляру каждого из 16 профилей при трёх скоростях внешнего кода. Выбран наибольший номинальный размер. Один исполняемый файл, те же параметры таблицы и обменов. Меняется только порядок выбора позиций при обновлении.'),
 'pointlong':('Целые блоки','Выбор базиса в кодах с локальными ограничениями',192,
   'Шестнадцать профилей из симплексных блоков разной размерности и кратности. Для каждого сочетания размера, профиля и скорости выбран один экземпляр из двух. Все планы выводятся из H. Параметр конечной квоты равен 23 битам и выбран на настройке.'),
 'veillong':('Скрытые проверки','Короткие проверки в перемешанной матрице',300,
   'Десять семейств частично скрытых проверок. Первая пара меняет требование полного ранга для подсказок. Вторая пара изолирует использование подсказок в поиске, работа с выделенными группами отключена. Каждое найденное слово проверено по полной H.'),
 'starclean':('Разреженные','Учёт пересечений коротких проверок',300,
   'Учитываем пересечения проверок при выборе одиночного обмена в базисе. Сравниваем с той же схемой без поправки, заново настроенной нулевой поправкой и коэффициентом один. Повторный запуск с предварительной проверкой привязки. Все времена задания 189704 исключены.'),
 'tablelong':('Плотные','Дополнительная строка при поиске по двум спискам',300,
   'Десять семейств плотных и структурированных матриц. Сравнение с прямой таблицей отражает разницу между полными реализациями. Метод без второго края имеет ту же последовательность базисов и адресов до общей длины траектории. Меняются проверки кандидатов.')}
families={'dense':'Плотные','bernoulli':'Бернулли','planted':'Вложенное слово','even':'Чётные','self-dual':'Самодуальные','circulant':'Двойные циркулянты',
'qc-dense':'Плотные квазициклические','permutations':'Перестановочные подъёмы','irregular':'Нерегулярные','BCH-short':'Укороченные БЧХ','RM-punctured':'Пунктированные Рида–Маллера',
'direct-sum':'Прямые суммы','repeated':'Повторы координат','mixed-rows':'Перемешанные проверки','swaps':'Перестройки рёбер',
'qc-sparse':'Разреженные квазициклические','long-dense':'Удлинённые плотные','small-rate':'Низкая скорость','large-rate':'Высокая скорость',
'field-image':'Двоичные образы GF(16)','accumulate':'Накопитель','high-degree':'Высокие степени','sparse-dense':'Плотные и скрытые проверки','coupled':'Пространственная связь','triples':'Тройки','varied':'Неравные группы',
'nested':'Вложенные группы','grid':'Сетки','product':'Произведения','concatenated':'Конкатенации','tail-biting':'Замкнутые свёрточные','graphic':'Графовые',
'QC':'Квазициклические','layered':'Слоистые','cols':'Столбцы','rows':'Строки','short':'Короткие','mild':'Слабая перестройка','strong':'Сильная перестройка',
'both':'Два направления','tails':'Хвосты','switched':'Переключения'}
def get(name,end):
    with (base/(name+'-'+end+'.csv')).open()as f:return list(csv.DictReader(f))
def records(label):
    full=(base/(label+'-primary.csv')).is_file()
    name=label if full else label+'-partial'
    if not (base/(name+'-curve.csv')).is_file():return
    title,headline,total,note=descr[label]
    design,pairs,anchor=plan(label)
    rename={};narrow=[]
    if label=='matlong':
        from matcases import STANDARD
        narrow=list(STANDARD)
        rename={'local':'Лёгкие локальные направления','part':'Общий метод на 32 семействах','prior':'Общий метод с новой настройкой',
                'support':'Минимум объединения носителей','whole':'Приоритет целых блоков','physical':'Порядок отдельных позиций'}
        if design['part']==design['prior']:
            note+=' Обе версии общего правила дали одинаковую команду. Она показана один раз.'
            pairs=[p for p in pairs if p[1]!='prior']
    M={x['id']:x for x in json.load(open(label+'.json'))}
    methods=[m for m in design if m!='samewhole']
    rr=get(name,'runs');cc=get(name,'curve')
    tests=get(name,'primary') if full else []
    # Keep one display entry for equivalent commands.
    pairs=[p for p in pairs if p[1]!='samewhole']
    default={'divlong':'regular','halfhour':'regular','pointlong':'same','pointclock':'same','tablelong':'direct','starclean':'zero'}
    pairs.sort(key=lambda t:0 if t[1]==default.get(label)else 1)
    times=sorted({float(z['seconds'])for z in cc});tags=['t'+(str(int(t)) if t.is_integer()else str(t))for t in times]
    seeds=sorted({int(z['seed'])for z in rr});assert len(seeds)==3
    keys=sorted({r['name']for r in rr})
    assert len(keys)<=total and ((len(keys)==total)==full)
    index={(r['name'],r['tag'],int(r['seed'])):r for r in rr}
    assert len(index)==len(rr)==len(keys)*3*len(design)
    entries=[]
    for h in keys:
        item=M[h];d=[h,item['family'],item['n'],item['k'],item['params'].get('rate',0)]
        for m in methods:
            trials=[]
            for s in seeds:
                q=[int(index[h,m,s][t])for t in tags]
                assert q==sorted(q,reverse=True) and 0<q[-1]<=item['n'] and q[0]<=item['n']+1
                trials.append(q)
            d.append(trials)
        entries.append(d)
    metrics=[]
    for m,b in pairs:
        v=sorted([r for r in cc if (r['first'],r['other'])==(m,b)],key=lambda r:float(r['seconds']))
        assert len(v)==len(times)
        A=5+methods.index(m);B=5+methods.index(b)
        for j,r in enumerate(v):
            c=[sum(x[j]for x in h[A])-sum(x[j]for x in h[B])for h in entries]
            assert float(r['seconds'])==times[j]and int(r['H'])==len(keys)
            delta=mean(100*x/(3*h[2])for x,h in zip(c,entries))
            assert abs(float(r['delta_pp'])-delta)<1e-8 and sum(x<0 for x in c)==int(r['wins'])and sum(x==0 for x in c)==int(r['ties'])
        # Intervals are deliberately suppressed for interim analyses.
        ci=[[float(r[k])for k in ('lo','hi','sim_lo','sim_hi','change_lo','change_hi')]for r in v] if full else []
        ps={r['contrast']:float(r['p_holm'])for r in tests if (r['first'],r['other'])==(m,b)}
        metrics.append(dict(a=m,b=b,left=A,right=B,ci=ci,p=ps))
    stage='полная'if full else 'промежуточная'
    return dict(id=label,label=title,headline=headline,note=note,N=total,complete=full,stage=stage,rename=rename,narrow=narrow,
                anchor=anchor,times=times,seeds=seeds,pairs=metrics,rows=entries,job=sorted(set(r['job']for r in rr)))
def build():
    tags=['halfhour','pointclock','matlong','divlong','pointlong','starclean','veillong','tablelong']
    L=[q for q in map(records,tags)if q]
    print([(d['id'],len(d['rows']),len(d['pairs']),d['stage'])for d in L])
    assert L
    payload=json.dumps(dict(series=L,labels=labels,families=families,trim=sorted(TRIM)),separators=(',',':'),ensure_ascii=False)
    assert '</script'not in payload
    template=Path('../paper/hours.html').read_text()
    assert template.count('%%PAYLOAD%%')==1
    body=template.replace('%%PAYLOAD%%',payload)
    dest.write_text(body)
    print(dest,len(body),hashlib.sha256(dest.read_bytes()).hexdigest())
if __name__=="__main__":build()
