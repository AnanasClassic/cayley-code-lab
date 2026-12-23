# Cayley Lab · Минимальное расстояние двоичных кодов

[Отчёт для ментора · основной пример fresh00](docs/files/mentor.pdf) · [Матрицы, найденное слово и проверка](docs/files/mentor.zip)

[Результаты по матрицам, графики и описание алгоритмов](https://ananasclassic.github.io/cayley-code-lab/results.html) · [Скачать срез](docs/files/results.zip)

[Суммы из 2–6 столбцов, оценка расстояния и CayleyPy · код и протокол](experiments/projection-and-cayley/README.md)

[Итоговый отчёт о проекциях и обучении Беллмана](https://ananasclassic.github.io/cayley-code-lab/study.html) · [PDF](docs/files/study.pdf) · [Данные и проверка](docs/files/study.zip)

[Пересечение индексов и длительное обучение Беллмана · код и протокол](experiments/index-and-bellman/README.md)

[Ночная серия и проверка на новых матрицах](https://ananasclassic.github.io/cayley-code-lab/overnight.html) · [Слова, матрицы и проверка](docs/files/night.zip)

[Результаты недели, 7–10 декабря](experiments/distance-week/README.md) · [Сводка на GitHub Pages](https://ananasclassic.github.io/cayley-code-lab/#week) · [CSV](docs/files/runs.csv) · [Матрицы и воспроизведение](docs/files/benchmarks.zip)

На 140 кодах Webster три метода достигли всех ориентиров. Различия виднее на трудных кодах. На шести матрицах, где исходный m4riRW пропустил минимум, включение поиска по парам увеличило число попаданий с 8 до 18 за 60 запусков с лимитом в одну секунду. Перенос этого результата на другие матрицы ещё предстоит проверить.

## Предыдущая работа по QR200

[Минимальное расстояние · результаты на 171 коде](https://ananasclassic.github.io/cayley-code-lab/) · [Препринт и интерактивный поиск](https://ananasclassic.github.io/cayley-code-lab/preprint.html) · [Препринт на русском](https://ananasclassic.github.io/cayley-code-lab/files/preprint.pdf) · [Слайды для встречи](https://ananasclassic.github.io/cayley-code-lab/files/weekly.pdf) · [Редактируемая презентация](https://ananasclassic.github.io/cayley-code-lab/files/weekly.pptx)

Исследуем, может ли обученный предиктор в лучевом поиске CayleyPy чаще находить ненулевые слова малого веса при заданном вычислительном бюджете. Основной экземпляр — расширенный квадратично-вычетный код QR200 с проверочной матрицей 100 × 200 и минимальным расстоянием 32.

## Общий бенчмарк по матрицам

[Сравнение на 31 матрице](experiments/common-benchmark/README.md) · [каталог матриц и эталонов](experiments/common-benchmark/catalog.csv) · [единый CLI, исходники, матрицы и журналы](artifacts/Linear-codes-common-benchmark.zip). Шесть фиксированных методов, выбор на 16 матрицах и отдельная проверка на семи новых CALGO и восьми новых плотных кодах 100 × 200.

## Декабрьские исследования

- [SUM и local31, 12–16 декабря](experiments/sum-local31/README.md) — два собственных метода поиска слова минимального веса: отчёты, черновики заметок, код.
- [Нижние границы сложности, 16–18 декабря](experiments/linear-code-theory/README.md) — исследовательская записка с доказательствами и проверки.
- [SUM Linear против Sisyphus, 16 декабря](experiments/sum-linear-vs-sisyphus/README.md) — скорость, память, сравнение на равном времени.
- [Коды с доказанными расстояниями, 22–23 декабря](experiments/proven-distances/README.md) — конструкции, каталог, проверка меток.

## Результаты

| Условие | Наблюдение |
|---|---|
| 200 запросов декодирования на двух матрицах 48 × 96, ширина луча 16 384 | 43 точных ответа при ранжировании по весу синдрома, 100 у обученного ранжирования и 112 у регрессии расстояния. Суммарное время 14,8, 195,8 и 192,5 с. |
| QR200, общий бюджет 30 мкс с подготовленного базиса, 4096 стартов, Apple M4 | Пары — 4056 успехов, пары с поиском Штерна — 4055, специализированный нейролуч после пар — 3917. |
| Штатный CayleyPy, 4 новых базиса QR200 × 16 якорей, ширина 32 и глубина 31 | При одинаковом достраивании сеть нашла слово веса 32 в 58/64 случаях, вес синдрома — в 58/64, случайный порядок — в 59/64. При прямом восстановлении слова медиана составила 17,1 мс. |

На новых базисах сеть упустила все 58 доступных завершений, когда продолжала обычное отсечение. Следующий тест — учить ранжирование первых ветвей по появлению проверяемого завершения на втором слое и считать дополнительно найденные слова при одинаковом времени и правиле завершения.

## Материалы

- [Статьи, методы и происхождение матриц](LITERATURE.md). Семь CALGO, три расширенных QR, LDPC MacKay, отдельная серия обычных QR и синтетические матрицы.
- [Архивы экспериментов, отчёты и таблицы](artifacts/README.md). В полных комплектах находятся исходники, генераторы или матрицы, параметры, журналы и процедуры проверки.
- [Исходники последнего опыта](experiments/completion) и [опыта с Pilgrim](experiments/pilgrim).
- [Интерактивная лаборатория на Pages с четырьмя сохранёнными сериями](https://ananasclassic.github.io/cayley-code-lab/lab.html), [локальная лаборатория для обучения и новых запусков](legacy/lab/README.md), [данные и веса ранних серий](legacy/README.md), [релиз с контрольными суммами](https://github.com/AnanasClassic/cayley-code-lab/releases/tag/v1.0).
- [Исходник препринта](manuscript/preprint.tex), [исходник презентации с заметками докладчика](slides/weekly.cjs), [исходники GitHub Pages](docs).

## Воспроизведение QR200

Скачайте [полный комплект](artifacts/QR200-CayleyPy-completion.zip) и распакуйте в пустой каталог. В каталоге с reproduce.sh установите зависимости Python 3.12 из requirements.txt. Для сборки требуется компилятор C++20.

```sh
python3.12 -m venv .venv
. .venv/bin/activate
python -m pip install -r requirements.txt
PYTHON=python sh reproduce.sh
PYTHONPATH=upstream python solve.py --seed 73141 --anchor 194
```

Первая команда reproduce.sh проверяет комплект и пересчитывает таблицы по сохранённым данным. Для нового обучения и замеров запустите в отдельной копии комплекта `PYTHON=python sh reproduce.sh --fresh`. Полная процедура и границы хронометража описаны в [протоколе](artifacts/QR200-CayleyPy-completion.md). Аппаратные времена относятся к исходной машине Apple M4.

Чтобы собрать препринт, выполните два прохода XeLaTeX из каталога manuscript (шрифты Times New Roman, Arial и Menlo). Для презентации требуются Node.js и pptxgenjs 4.x. Скрипт slides/weekly.cjs сохраняет PPTX в docs/files. PDF презентации экспортирован из PPTX в LibreOffice.

## Эксперимент с трёхстрочными проекциями и RL

[Алгоритм, группа синдромов, проверки на QR200 и две RL-политики](experiments/three-row-projections/README.md) · [код и источники измерений](experiments/three-row-projections) · [автономный архив](artifacts/QR200-three-row-projections.zip).
