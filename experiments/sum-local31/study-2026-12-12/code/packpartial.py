from pubtool import Kit,root
k=Kit('partial')
k.tex('partial','part-model part-curve part-high part-example part-algo part-tests')
k.add('flatdistance.py flatcheck.py puncturecheck.py flatcert.py ordercert.py hubcert.py capcert.py splitcert.cpp splitwalsh.cpp splitaudit.py splitcross.py partialbounds.py inputs/p8b80s1.* logs/splitcross.log')
for a in ('split-cert','fromh-cert','puncture-cert','partial-bounds','hub-cert','cap-cert'):
    k.add('tables/'+a+'.csv logs/'+a+'.log')
k.put("verify.py",'''from pathlib import Path
import tempfile,hashlib,subprocess,sys,json,os,csv
if not __debug__:raise SystemExit("Run without -O.")
for line in Path("SHA256SUMS").read_text().splitlines():
    u,name=line.split("  ",1)
    assert hashlib.sha256(Path(name).read_bytes()).hexdigest()==u,name
def run(*a,inp=None):return subprocess.check_output([sys.executable,*a],input=inp,text=True)
res=json.loads(run("flatdistance.py","inputs/p8b80s1.mtx"))
assert res['support']==list(map(int,Path('inputs/p8b80s1.support').read_text().split()))
assert res['lower']==res['weight']==108 and res['exact']
print("Issued example: 108, certified.")
with tempfile.TemporaryDirectory()as d:
    tab=Path(d)/'data.csv'
    def check(src,name,*args):
        t=run(src+'.py',*args,tab)
        assert t==Path('logs/'+name+'.log').read_text(),src
        assert tab.read_text()==Path('tables/'+name+'.csv').read_text(),src
        print(name,'passed',flush=True)
    for s,a in [('capcert','cap-cert'),('hubcert','hub-cert'),('partialbounds','partial-bounds')]:
        check(s,a)
    if '--quick' in sys.argv:
        print(run('flatcheck.py','--small'),end='')
        print("Quick checks passed. Use python3 verify.py for the full rerun.")
        sys.exit(0)
    exes=[]
    for src in ('splitcert','splitwalsh'):
        exe=Path(d)/src
        subprocess.run([os.environ.get('CXX','c++'),'-O3','-std=c++17','-o',exe,src+'.cpp'],check=True)
        exes.append(exe)
    check('splitaudit','split-cert','--exe',exes[0],'--csv')
    pre=Path(d)/'example'
    run('splitaudit.py','--case','p8b80s1','--export',pre,'--exe',exes[0])
    for s in ('.mtx','.support'):
        assert pre.with_suffix(s).read_bytes()==Path('inputs/p8b80s1'+s).read_bytes()
    cross=run('splitcross.py',*exes)
    assert cross==Path('logs/splitcross.log').read_text()
    print(cross,end='',flush=True)
    check('flatcheck','fromh-cert')
    check('puncturecheck','puncture-cert')
print("All checks passed.")
''')
k.put('README.md',"""# Частичный выбор информационных позиций и точный поиск по H

Текст на английском в partial.pdf. Для поиска и расчёта математических границ хватает Python 3.10 или новее со стандартной библиотекой. Для полной перепроверки 5 583 830 936 сообщений нужны также clang++ или g++ с поддержкой C++17. Все команды выполняются из распакованного каталога partial.

    python3 flatdistance.py inputs/p8b80s1.mtx
    python3 verify.py --quick
    python3 verify.py

Первый запуск получает только матрицу H. У неё 9 760 строк, 10 320 столбцов, размерность ядра 560. Программа восстанавливает 80 групп ранга 7. Она выдаёт носитель единственного слова веса 108 и равную ему нижнюю границу. Подсчёт по группам требует 10 160 локальных вариантов, отдельно просматриваются систематические строки. Нужный вес уже встретился среди этих строк. Перебор всех направлений в каждой группе нужен для подтверждения минимума. Нулевой вектор исключается. Номера координат в support начинаются с единицы.

## Что удалось показать

* В §2 для случайного двоичного подкода прямого произведения одинаковых внутренних кодов найдена наилучшая асимптотическая граница веса при выборе полных базисов блоков. Время измеряется числом начальных планов. Разрешены субэкспоненциально многие малые изменения каждого плана. При неограниченном числе планов сохраняется ограничение на число блоков, в которых может быть ненулевым найденное слово.
* В §3 построены внутренние коды, где один просмотр систематических строк при частичном выборе в каждом блоке превосходит все базисы из полных блоков. Скорость итогового двоичного кода может стремиться к любому числу от нуля до единицы. В пределе отношение наилучших весов может приблизиться к обратной скорости. Сначала растёт число блоков, затем размер внутреннего кода.
* В §4 показано, что препятствие может сохраняться даже при линейном числе разрешённых изменений начального базиса. В §5 рассмотрен другой режим, в котором локальная размерность растёт как логарифм числа блоков. Для конкретного семейства доказан полиномиальный точный поиск с высокой вероятностью. В этом режиме скорость стремится к нулю.
* В §6 сравнивается стоимость получения свидетельства оптимальности. Для длины 51 300 после восстановления структуры в двух проверенных случаях достаточно проверить по 51 100 локальных направлений. Указанный в статье класс сертификатов с явным перечислением по информационным позициям потребует не менее 4 893 564 409 455 разных слов. Эта оценка относится к числу перечисленных слов и конкретному классу доказательств. Временное ускорение с таким коэффициентом из неё не следует.
* Таблица 5 в §7 содержит 16 конечных примеров. Для всех них проверены существование информационного множества из полных блоков, единственность минимума, точные границы для сумм строк и инвариантность при перестановках и преобразованиях строк. Отдельно проверены 18 матриц после удаления части локальных столбцов, в том числе две длиной больше 110 тысяч.

## Использование на другой матрице

Файл может содержать строки 0/1 с пробелами или без них либо разреженную матрицу Matrix Market в формате coordinate integer general или coordinate pattern general. В последнем случае нумерация с единицы. Целые элементы и повторы складываются по модулю два.

    python3 flatdistance.py matrix.txt --layers 3 --limit 8000000
    python3 flatdistance.py matrix.mtx --minimum 3 --maximum 12 --percent 80

Поля weight и lower задают верхнюю и нижнюю границы. Совпадение соответствует exact=true. При нулевой размерности ненулевого слова нет, weight и lower равны null. По умолчанию поиск проверяет до двух ненулевых групп. Параметр layers разрешает дополнительные слои. Параметр limit ограничивает объём перебора начиная со второго слоя, с проверкой на границах внутренних циклов. Значение 0 снимает ограничение. На произвольной матрице за разумное время результат может остаться интервалом.

Сначала программа выбирает группы с большим числом различных ненулевых столбцов в локальном подпространстве. Параметр anchors ограничивает число проверяемых опорных столбцов. Ранги лежат между minimum и maximum. Плотность в процентах задаёт percent. Остаточные степени свободы до max-free перебираются полностью. При большем остатке в систему добавляются группы из одиночных позиций. Ранг и нижние границы сверяются по самой матрице, поэтому настройки влияют на эффективность. Для произвольной матрицы алгоритм может требовать экспоненциальное время. Счётчик examined отражает проверенные ненулевые локальные назначения, compatible учитывает обработанные продолжения, включая продолжения нулевого назначения. Прочие операции и систематические строки в эти числа не входят.

## Состав и проверка

* splitaudit.py генерирует проверочные уравнения, проверяет ранг и целые информационные блоки. В tables/split-cert.csv поле unmeasured даёт один список свободных блоков с нумерацией от единицы, witness содержит носитель минимума. Для вывода матрицы и носителя используйте python3 splitaudit.py --case p8b80s1 --export newexample. Имена выходных файлов должны быть свободны.
* splitcert.cpp и splitwalsh.cpp считают веса двумя способами. splitcross.py проверяет совпадение. Исходная матрица одна и та же.
* flatcheck.py и puncturecheck.py проверяют решатель на входе из уравнений. Скрипт partialbounds.py пересчитывает нижние границы числа явных кандидатов.
* capcert.py и hubcert.py используют рациональную интервальную арифметику из flatcert.py и ordercert.py. Измерения времени не входят в проверки на точное равенство.
* Для пересборки статьи из каталога tex выполните xelatex partial.tex дважды с установленными Libertinus и Source Sans 3.
""")
k.save();(root/'partial.pdf').write_bytes(k.data['partial.pdf'])

