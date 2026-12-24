from pubtool import Kit,root
from pathlib import Path
k=Kit('shared')
k.tex('shared','shared-model shared-entropy shared-lower shared-upper shared-uniform shared-matching shared-study')
k.add('packmeet.cpp packmeet.py twoweight.py itemcover.py parityjoin.py twopass.py flatdistance.py prepare.py packholdplan.py packholdrun.py packhold.sh bindrun.py packcheck.py passcheck.py logs/packcheck.log docs/PACKHOLD.md packhold.json independent.cpp directcert.py directcert.sh packhold.json tables/packhold-bounds.csv tables/tier-ref.csv packholdplan.py flatdistance.py prepare.py bindrun.py')
k.add('docs/PACKHOLD.sha256 packholdstats.py inputs/pass-340.mtx manypass.py clockcases.py tiermeet.cpp tiermeet.py tiercheck.py caplayer.py tierref.py')
k.add('tables/packhold-*.csv tables/verified-ref.csv results/packhold/*.json.gz results/packhold/plan.json')
k.add('logs/packhold-verify.txt logs/verified-ref.log logs/tier-ref2.log logs/tiercheck2.log')
k.add('packref.py itemrun.py tables/pack-ref.csv tables/item-bound.csv logs/pack-ref-2.log')
k.defs('divstats','import collections\nimport numpy as np','ci sign')
k.put("verify.py",Path("sharedvalidation.py").read_bytes())
k.put('README.md',"""# Полные классы при поиске минимального расстояния

Рукопись shared.pdf содержит постановку и доказательства, а также таблицы конечного эксперимента в разделе 7. В tex хранятся исходные тексты для XeLaTeX с Libertinus, Source Sans 3. Теоретический размер библиотеки и число завершённых проверок при фиксированном объёме таблицы измеряют разные свойства.

## Проверка

Нужны Python 3.12, NumPy и компилятор C++17 с поддержкой 128-битной целочисленной арифметики GCC или Clang. Сеть и кластер не нужны. Команды запускаются из каталога shared без флага -O у Python.

    python3 verify.py
    python3 verify.py --full

Первая команда сверяет все контрольные суммы, запускает проверки малых задач и пример, восстанавливает 288 входов и 864 представления, сверяет каждое предъявленное слово и заново считает результаты по сырым записям. Она также проверяет входы независимого перечислителя, включая контроль групп в строчном пространстве H. Вторая команда дополнительно повторяет решение оставшихся 27 задач и независимый перебор через вес d−1 для всех матриц. В этом режиме перечисляется свыше трёх миллиардов шаблонов. Нужен запас памяти порядка 1 ГБ. Ключ --replay отдельно воспроизводит все 8640 поисков со сравнением результатов и объёмов. Время при повторе зависит от машины и не используется вместо исходного.

## Работа с отдельной матрицей

    c++ -std=c++17 -O3 packmeet.cpp -o packmeet
    python3 packmeet.py inputs/pass-340.mtx --strategy basis-rank --policy shared --colors 2 1 --validate --limit 25000000 --nodes 500

Можно подставить файл из нулей и единиц с одной строкой на проверку. Порядок позиций слева направо, индексация от единицы. В результате JSON weight соответствует явному слову на позициях support, lower задаёт доказанную нижнюю границу, exact означает равенство границ. При нулевой размерности ненулевого слова нет. Лимиты на память, вес и число записей могут оставить непустой интервал. Дополнительный параметр --seconds ограничивает время ядра. При измерении для статьи полностью учтены подготовка и планирование. Скрипты .sh описывают оригинальное исполнение на Slurm. Переносимый запуск и проверка выполняются через Python.

## Данные

Серия PACKHOLD зафиксирована в docs. Исходные задания и порядок запусков лежат в results/packhold/plan.json, журналы каждого блока в сжатых JSON. Файл packholdplan.py восстанавливает проверочные матрицы по данным packhold.json. Набор tables/packhold-runs.csv содержит верхнюю и нижнюю границы и время для каждого испытания. Число перечислений не совпадает с числом записей в таблице. Числа в полях time и work включают штрафы за незавершение. Фактическое время находится в wall. Протокол сдвигает оценку в пользу завершённых доказательств.

В tables/verified-ref.csv записаны точные ответы для всех 288 задач после отдельной проверки. Все 27 дополнительных поисков из tables/tier-ref.csv исключены из таблиц эффективности. Файлы tables/item-bound.csv и tables/pack-ref.csv относятся к отдельному набору разработки из 216 матриц. Они не входят в независимое сравнение. Для воспроизведения этого набора служит packref.py. Все исходные тексты поиска и проверки используют стандартные библиотеки. NumPy нужен для обработки эксперимента.
""")
k.save()
