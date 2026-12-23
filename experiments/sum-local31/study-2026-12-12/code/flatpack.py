from pubtool import Kit,root,paper
k=Kit('filters')
k.tex('filters','flat-chain flat-two flat-joint')
k.add('flatcheck.cpp flatverify.py tables/flat-profiles.txt logs/flatcheck.log logs/flatverify.log')
k.put("verify.py",'''from pathlib import Path
import flatverify,hashlib,subprocess,sys,tempfile,os
if not __debug__:raise SystemExit("run without -O")
for line in Path("SHA256SUMS").read_text().splitlines():
    u,name=line.split("  ",1)
    assert hashlib.sha256(Path(name).read_bytes()).hexdigest()==u,name
if "--full" in sys.argv:
    with tempfile.TemporaryDirectory()as d:
        exe=Path(d)/"flatcheck";f=Path(d)/"profiles.txt"
        subprocess.run([os.environ.get("CXX","c++"),"-std=c++17","-O3","flatcheck.cpp","-o",str(exe)],check=True)
        s=subprocess.check_output([str(exe),str(f)])
        assert f.read_bytes()==Path("tables/flat-profiles.txt").read_bytes()
        assert s==Path("logs/flatcheck.log").read_bytes()
        print("regenerated full histogram, all profiles and flags identical")
flatverify.check("tables/flat-profiles.txt","logs/flatcheck.log")
print("PASS")
''')
k.put('README.md',"""# Две области отбора в двоичном кубе

В файле filters.pdf приведены формулировки и доказательства. Это отдельная теоретическая часть исследования минимального расстояния. Для наблюдения каждой следующей линейной формы ограничено число сохраняемых строк ответов. Рассмотрен также случай двух аффинных подпространств с произвольным пересечением. Под весом понимается вес Хэмминга, в первой теореме можно задавать свои цены координат.

Из каталога filters выполните

    python3 verify.py
    python3 verify.py --full

Первый запуск сверяет контрольные суммы и целочисленные формулы с готовыми таблицами для размерностей от 1 до 6. Полный запуск заново собирает переборщик, повторяет весь перебор и сравнивает вычисленные файлы побайтно. Используются Python 3 со стандартной библиотекой и для полного запуска компилятор C++17 из GCC или Clang. Компилятор можно задать переменной CXX. Проверка не требует сети и не обращается к исходным кодам сторонних решателей.

В tables/flat-profiles.txt каждая строка задаёт размерность куба, коразмерность обеих областей, признак непересечения и количества различных векторов объединения на слоях от нуля до размерности куба. Одинаковые профили представлены один раз. В logs/flatcheck.log сохранены числа пар, включая совпадающие пары, и проверки всех флагов в размерности четыре. В logs/flatverify.log приведены результаты независимого подсчёта максимумов и числовые примеры. Малый перебор для двух областей проведён при одинаковой коразмерности. Продолжение на разные коразмерности обосновано в тексте.

В каталоге tex находятся исходные файлы статьи. Для сборки запустите xelatex filters.tex дважды с установленными Libertinus и Source Sans 3. Сравнение качества поиска по времени выходит за рамки этой записки. Формулы для вероятности относятся к распределению из постановки, их нельзя автоматически переносить на повторные шаги в одном коде.
""")
k.save();(root/'filters.pdf').write_bytes(k.data['filters.pdf'])
