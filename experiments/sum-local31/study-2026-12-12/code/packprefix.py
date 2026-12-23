from pubtool import Kit,root,paper
k=Kit('prefix')
k.tex('prefix','prefix-formula prefix-path prefix-examples')
k.add('flatprefix.py prefixbounds.py prefixextreme.py sumlaw.py prefixcheck.py extremecheck.py sumcheck.py prefixdemo.py logs/prefixcheck.log logs/extremecheck.log logs/sumcheck.log logs/prefixdemo.log tables/prefixdemo.csv')
k.put("verify.py",'''from pathlib import Path
import math,hashlib,subprocess,sys,tempfile,csv
if not __debug__:raise SystemExit("run without -O")
for line in Path("SHA256SUMS").read_text().splitlines():
    u,name=line.split("  ",1)
    assert hashlib.sha256(Path(name).read_bytes()).hexdigest()==u,name
def compare(got,path):
    a=got.splitlines()
    b=path.read_text().splitlines()
    assert len(a)==len(b)
    for x,y in zip(a,b):
        if x==y:continue
        X,Y=x.split(),y.split()
        assert len(X)==len(Y)
        for t,r in zip(X,Y):
            if t==r:continue
            assert ("." in r or "e-" in r) and math.isclose(float(t),float(r),rel_tol=1.5e-8,abs_tol=1.e-25),(t,r)
def main(tmp):
    def run(name,*args):
        return subprocess.check_output([sys.executable,str(Path(name+".py").resolve()),*args],cwd=tmp,text=True)
    compare(run("prefixdemo"),Path("logs/prefixdemo.log"))
    a=list(csv.DictReader(open(tmp/"tables/prefixdemo.csv")))
    b=list(csv.DictReader(open("tables/prefixdemo.csv")))
    assert len(a)==len(b)==49
    for x,y in zip(a,b):
        assert math.isclose(float(x.pop("hit")),float(y.pop("hit")),rel_tol=1.e-13)
        assert x==y
    print("49 examples including both tails agree, exact rational values checked.")
    for name in ("prefixcheck","extremecheck","sumcheck"):
        if "--full" in sys.argv or name=="sumcheck":
            compare(run(name),Path("logs/"+name+".log"))
            print(name,"full enumeration passed")
        else:
            run(name,"--short")
            print(name,"short enumeration passed")
with tempfile.TemporaryDirectory()as d:main(Path(d))
print("PASS")
''')
k.put('README.md',"""# Сколько единиц останется после выбора независимых координат

Статья prefix.pdf описывает точное распределение для случайного порядка столбцов, стохастические границы для целой траектории и примеры из задачи вычисления минимального расстояния. Иллюстрации для локальных блоков показывают, в каких случаях замена независимых координат произвольной выборкой даёт ошибку на несколько порядков. Вероятность прохождения одного ограничения сама по себе не даёт вероятности успеха всего поиска.

В распакованном каталоге prefix выполните

    python3 verify.py
    python3 verify.py --full

Нужны Python 3.10+ без флага -O и стандартная библиотека. Для повторения экспериментов сеть не нужна. Полная проверка заново проходит все подпространства длины до шести и все порядки столбцов. В logs сохранены контрольные суммы количества случаев по длинам, а в tables/prefixdemo.csv даны числитель q и знаменатель d каждой приведённой вероятности.

## Пример

    from flatprefix import dual,probability
    from prefixextreme import safe_count
    from fractions import Fraction
    J=[1,2,3,4]
    K=dual(J)
    print(probability(K,0b0011,2,1))
    print(safe_count(192,24,4,Fraction(1,10)))

J задаёт столбцы двоичной матрицы как целые числа. В первом примере четыре столбца равны (1,0,0), (0,1,0), (1,1,0), (0,0,1). После выбора двух независимых столбцов требуется оставить не более одной из первых двух позиций. Во втором примере можно закрепить 20 координат по правилу случайного порядка при ранге 192. Для каждого заранее заданного слова с не более чем 24 единицами в рассматриваемой области вероятность закрепить больше четырёх из них не превосходит 10 процентов. Случайный порядок нужен ровно такой, какой описан в статье.

## Файлы

* flatprefix.py вычисляет точную формулу через пространство зависимостей размерности не более семи. Функция histogram возвращает числа перестановок, а probability возвращает дробь.
* sumlaw.py объединяет независимые компоненты без ограничения на суммарную размерность пространства зависимостей. Параметр selected меняет подсчёт оставшихся единиц на подсчёт выбранных.
* prefixextreme.py даёт нижнюю и верхнюю границы числа выбранных единиц. Передавайте в interval исходные столбцы J. Режим restricted=True учитывает распределение ранга отдельных частей и использует экспоненциальный перебор внутри каждой из них.
* prefixbounds.py принимает столбцы K и вычисляет границы через носители подпространств.
* prefixcheck.py, sumcheck.py и extremecheck.py сопоставляют расчёты с независимым полным перебором. Для длин пять и шесть в prefixcheck.py проверены все коэффициенты многочленного и отдельная выборка цветовых масок. В extremecheck.py проверены все маски для всех длин.
* prefixdemo.py создаёт численные примеры. Для сборки статьи в tex запустите xelatex prefix.tex два раза с установленными Libertinus, Source Sans 3 и Latin Modern.

Это рабочий текст для обсуждения. Приоритет результатов не установлен.
""")
k.save();(root/'prefix.pdf').write_bytes((paper/'prefix.pdf').read_bytes())
