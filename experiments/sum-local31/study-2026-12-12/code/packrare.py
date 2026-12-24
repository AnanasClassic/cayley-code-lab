from pubtool import Kit,root,paper
k=Kit('rare')
k.tex('rare','hit-laws capped affine-rank hit-opt rare-data')
k.add('recordlaw.py blendmean.py tablelaw.cpp tablelaw.py logs/tablelaw-200k.log logs/tablelaw-200k-stats.log logs/recordlaw.log')
k.put("verify.py",'''from pathlib import Path
import math,hashlib,subprocess,sys,tempfile,os
if not __debug__:raise SystemExit("run without -O")
for line in Path("SHA256SUMS").read_text().splitlines():
    u,name=line.split("  ",1)
    assert hashlib.sha256(Path(name).read_bytes()).hexdigest()==u,name
def compare(got,path,floatpos):
    rows=got.decode().strip().splitlines()
    ref=Path(path).read_text().strip().splitlines()
    assert len(rows)==len(ref)
    for x,y in zip(rows,ref):
        a,b=x.split(),y.split()
        assert len(a)==len(b)
        for i,(u,v)in enumerate(zip(a,b)):
            if u!=v:assert i in floatpos and math.isclose(float(u),float(v),abs_tol=1.5e-6,rel_tol=1.e-10),(u,v,x)
def run(*a):return subprocess.check_output([sys.executable,*a])
compare(run("tablelaw.py","logs/tablelaw-200k.log"),"logs/tablelaw-200k-stats.log",range(3,14))
print("Independent exact probability calculations agree with the reported tables.")
assert run("recordlaw.py")==Path("logs/recordlaw.log").read_bytes()
print("Rechecked the affine-rank identity, capacities, priority rule and fourth moments.")
if "--full" in sys.argv:
    with tempfile.TemporaryDirectory()as d:
        exe=Path(d)/"tablelaw"
        subprocess.run([os.environ.get("CXX","c++"),"-std=c++17","-O3","-march=native","tablelaw.cpp","-o",str(exe)],check=True)
        s=subprocess.check_output([str(exe),"200000"])
        compare(s,"logs/tablelaw-200k.log",range(8,11))
        print("Regenerated all 1400000 tables. All integer counts and histograms agree.")
print("PASS")
''')
k.put('README.md',"""# Вероятность первого успеха в случайном линейном коде

В rare.pdf даны доказательства и расчёт для одной таблицы на случайном систематическом генераторе. У каждой записи может быть своё множество допустимых остаточных векторов. Отдельно разобраны режимы редких и частых попаданий, потери от ограничения памяти и условия, при которых приоритет меньшего известного веса асимптотически оптимален. Размер списка и количество обращений фиксированы. Теорема не устанавливает оптимальность по времени или на повторных обменах в одной заданной матрице.

В распакованном каталоге rare запустите

    python3 verify.py
    python3 verify.py --full

Нужны только стандартная библиотека Python 3.10+ и, для полного пересчёта, Clang или GCC с поддержкой C++17. Можно задать переменную CXX. Сеть не требуется. Основная проверка сверяет хеши, все малые конфигурации и точные формулы для средних. Полный запуск заново моделирует 1 400 000 независимых таблиц с зафиксированными начальными значениями генератора. Целочисленные счётчики и гистограммы должны совпасть в точности. Числа с плавающей точкой проверяются с допуском на округление.

В logs/tablelaw-200k.log каждая строка задаёт размер набора меток на одной стороне, число адресных битов, порог веса, число генераторов, общее количество занятых слотов и одиночных записей в них, сумму числа успешных пар и сумму его квадратов, сумму условных средних, сумму их квадратов, сумму условных пуассоновских прогнозов и гистограмму числа успешных пар. Последняя ячейка объединяет значения от 12. Параметры адресов и кодов приведены в статье. В logs/tablelaw-200k-stats.log приведены средние, вероятности, интервалы и полное вариационное расстояние для сгруппированной гистограммы. Первые 20 тысяч реализаций входят в итоговые 200 тысяч для каждого режима.

В logs/recordlaw.log указано число проверенных конфигураций. В каталоге tex находятся исходные файлы статьи. Для сборки запустите xelatex rare.tex дважды с установленными Libertinus, Source Sans 3 и Latin Modern. Статья представляет собой рабочий вариант для обсуждения. Приоритет научных утверждений и рецензирование остаются открытыми.
""")
k.save();(root/'rare.pdf').write_bytes((paper/'rare.pdf').read_bytes())
