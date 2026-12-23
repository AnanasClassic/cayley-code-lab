from pubtool import Kit,root
k=Kit('twopass')
k.tex('twopass','pass-model pass-orders pass-states pass-lists pass-cost pass-data pass-finite')
k.add('flatdistance.py twopass.py passcheck.py passbench.py partialbounds.py clockcases.py passlaw.py passvol.py parityjoin.py clockcheck.py itemcover.py itemrun.py itemstats.py itemcheck.py inputs/pass-340.mtx')
for s in ('PASS_BENCH','CLOCK_CASES','ITEM_BOUND'):k.add('docs/'+s+'.md docs/'+s+'.sha256')
for a in ('pass-bench','pass-law','pass-volume','clock-cases','item-bound','item-stats'):
    k.add('tables/'+a+'.csv logs/'+a+'.log')
k.add('logs/passcheck.log logs/clockcheck.log logs/itemcheck.log tables/clock-reference.csv tables/pass-times.csv tables/item-times.csv')
k.put("verify.py",'''from pathlib import Path
import tempfile,hashlib,subprocess,sys,json,os,csv
if not __debug__:raise SystemExit("Run without -O.")
for file in [Path('SHA256SUMS'),*Path('docs').glob('*.sha256')]:
    for line in file.read_text().splitlines():
        u,name=line.split("  ",1)
        assert hashlib.sha256(Path(name).read_bytes()).hexdigest()==u,name
def run(*a):return subprocess.check_output([sys.executable,*a],text=True)
import flatdistance
n,H=flatdistance.read_checks('inputs/pass-340.mtx')
for app in ('twopass','parityjoin','itemcover'):
    r=json.loads(run(app+'.py','inputs/pass-340.mtx','--rank','8'))
    assert r['lower']==r['weight']==6 and r['exact'] and r['k']==240 and r['groups']==80
    S={x-1 for x in r['support']}
    assert len(S)==6 and 0<=min(S)<=max(S)<n and all(len(set(e)&S)%2==0 for e in H)
    print(app,'example certified',r['weight'],r['support'],flush=True)
with tempfile.TemporaryDirectory()as d:
    tab=Path(d)/'data.csv'
    def check(src,name,csvname=None,t=False):
        args=[tab]if csvname else []
        if t:args.append(Path(d)/'time.csv')
        txt=run(src+'.py',*args)
        assert txt==Path('logs/'+name+'.log').read_text(),(src,txt[-400:])
        if csvname:assert tab.read_bytes()==Path('tables/'+csvname+'.csv').read_bytes(),src
        print(name,'passed',flush=True)
    check('passlaw','pass-law','pass-law')
    check('passvol','pass-volume','pass-volume')
    check('itemcheck','itemcheck')
    check('itemstats','item-stats','item-stats')
    if '--full' in sys.argv:
        check('passcheck','passcheck')
        check('passbench','pass-bench','pass-bench',True)
        check('clockcases','clock-cases','clock-cases')
        check('clockcheck','clockcheck','clock-reference')
        check('itemrun','item-bound','item-bound',True)
print('All requested checks passed.')
''')
k.put('README.md',"""# Два прохода по базису, восстановление локальных кодов и точная проверка минимального расстояния

Рукопись на английском в twopass.pdf. Программы используют стандартную библиотеку Python. Проверено на Python 3.12. Для запуска из распакованного каталога twopass выполните

    python3 verify.py
    python3 verify.py --full

Первый вариант проверяет контрольные суммы, воспроизводит вычисления констант, тестирует списки на малых системах, решает пример тремя способами и сверяет статистику последней серии. Второй дополнительно строит все основные матрицы заново и сравнивает вычисленные файлы с приложенными. Эта проверка занимает несколько минут. Времена зависят от машины и не сверяются. Файлы с данными при проверке сохраняются.

## Пример

    python3 twopass.py inputs/pass-340.mtx --rank 8 --detail
    python3 parityjoin.py inputs/pass-340.mtx
    python3 itemcover.py inputs/pass-340.mtx --join ordered
    python3 itemcover.py inputs/pass-340.mtx --join auto

Каждый решатель получает только H. Длина примера 340, размерность ядра 240, минимум 6. У слова из первой программы носитель 102 117 137 155 279 291. У двух других программ есть и другое минимальное слово с носителем 75 77 91 99 154 291. Индексы начинаются с единицы. Входом может быть матрица в плотном формате 0/1 по строкам или Matrix Market coordinate pattern general либо coordinate integer general с нумерацией от единицы. Элементы и дубли складываются по модулю два.

Поле lower обозначает доказанную нижнюю границу, weight показывает вес предъявленного слова, support содержит его носитель. При совпадении границ exact равно true. При нулевой размерности ядра программа сообщает об отсутствии ненулевого слова через k=0, lower=null и weight=null. Если лимитов недостаточно, результатом служит интервал. В худшем случае время и память экспоненциальны.

* twopass.py реализует распознавание коротких фундаментальных зависимостей и динамическое программирование. Параметр --rank задаёт порог числа опорных столбцов в зависимости. Параметр --maxrank ограничивает перебор внутри группы. Параметры --steps и --max-states задают предел переходов между непустыми состояниями и объём памяти в числе записей. Счётчик операций не включает все расходы обработки.
* parityjoin.py использует два радиуса веса, меньшую таблицу и потоковое чтение. В itemcover.py реализованы оптимальные замкнутые упорядоченные библиотеки с произвольными целыми локальными весами и вариант с автоматическим выбором разбиения. Параметр --maximum указывает максимальный проверяемый вес, --limit ограничивает число прочитанных записей. В обеих программах можно указать --strategy random, reverse, first, guided или empty. Проверки используются лишь при нулевой сумме соответствующих столбцов генератора. Найденный носитель проверяется по H.
* В этих программах нулевой лимит числа записей или переходов снимает соответствующее ограничение. Для непрерывного контроля памяти оставляйте конечные лимиты.

## Содержание исследования

* В разделах 1 и 2 доказано, что локальные группы можно восстановить по двум базисам при разделённости общих зависимостей. Первый порядок произволен, второй ставит раньше позиции из компонент меньшего ранга. В модели скрытой случайной перестановки вычислены порог для независимых порядков и точное оптимальное число заранее выбранных порядков в указанном диапазоне параметров.
* В разделах 3 и 4 посчитана цена неполного восстановления в двух разных схемах доказательства. Например, для групп из пяти бит с четырьмя степенями свободы и 0,6 дополнительной проверки на группу предельная скорость равна 0,68. В модели явных списков показатель log₂ V/n равен 0,0600 для адаптивной пары, 0,065575 для лучшей фиксированной пары и 0,068642 для независимой. Три заранее согласованных прохода также достигают 0,0600. Ограничения на два прохода и вид покрытия существенны.
* В разделе 5 дана точная конечная формула для замкнутых упорядоченных библиотек. Она допускает различные цены сторон, неодинаковые группы и несколько локальных весов. В разделе 6 отдельно проверены восстановление структуры, число сертификатов и достижение минимального веса. Наличие побочного улучшения при распознавании само по себе не доказывает выигрыша на задаче поиска слова.

## Воспроизведение

В docs находятся локально зафиксированные протоколы и контрольные суммы файлов. Скрипты passbench.py, clockcases.py и itemrun.py генерируют разные наборы входов. В tables/pass-bench.csv находятся 96 матриц с произвольными связными группами, по 3 метода. В tables/clock-cases.csv записаны 648 входов для оценки восстановления. Для 144 из них есть точный ответ от двух списков в tables/clock-reference.csv. Для всех 216 новых входов в tables/item-bound.csv приведены границы и носители по 9 вариантам. Дополнительные измерения времени представлены в pass-times.csv и item-times.csv. Они не использовались для заявлений о преимуществе при равном времени. Запись таблицы хранит данные о конкретной паре входа и метода. Одна таблица не соответствует одной матрице.

Расчёты предельных показателей в passlaw.py и passvol.py дают интервалы с направленным округлением. Для логарифма берётся ряд для удвоенного арктангенса гиперболического с оценкой остатка, все операции выполняются над целыми и рациональными числами. Исходный текст рукописи находится в tex. Для компиляции нужны XeLaTeX, Libertinus, Source Sans 3 и стандартные пакеты из style.tex.
""")
k.save()
