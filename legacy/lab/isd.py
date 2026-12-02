"""Random information-set search using single rows and pairs over GF(2)."""

from itertools import chain, combinations
from random import Random
from time import perf_counter


def systematic_kernel(columns, rows, order):
    """Build a kernel basis, choosing pivot columns in the supplied order."""
    pivots = [None] * rows
    generators = []
    for index in order:
        syndrome = columns[index]
        word = 1 << index
        while syndrome:
            pivot = syndrome.bit_length() - 1
            known = pivots[pivot]
            if known is None:
                pivots[pivot] = (syndrome, word)
                break
            pivot_syndrome, pivot_word = known
            syndrome ^= pivot_syndrome
            word ^= pivot_word
        else:
            # A dependent column contributes one free coordinate and earlier pivots.
            generators.append(word)
    return generators


def search(columns, rows, trials, seed, on_result, *, cancelled=None):
    """Report the best verified word for each original free coordinate."""
    length = len(columns)
    if not 1 <= rows < length <= 96 or list(columns[:rows]) != [1 << i for i in range(rows)]:
        raise ValueError("Для ISD нужна проверочная матрица в форме H = [I | A].")
    if any(not 0 <= column < 1 << rows for column in columns):
        raise ValueError("Столбец матрицы выходит за пределы ранга.")
    if trials < 1:
        raise ValueError("Задайте хотя бы одну случайную попытку ISD.")

    rng = Random(seed)
    order = list(range(length))
    free = length - rows
    best_weights = [length + 1] * free
    best_words = [0] * free
    best_times = [0.0] * free
    worst = length + 1
    started = perf_counter()

    for _ in range(trials):
        if cancelled is not None and cancelled():
            raise InterruptedError("Эксперимент остановлен.")
        rng.shuffle(order)
        generators = systematic_kernel(columns, rows, order)
        pairs = (left ^ right for left, right in combinations(generators, 2))
        for word in chain(generators, pairs):
            weight = word.bit_count()
            if weight >= worst:
                continue
            elapsed = perf_counter() - started
            anchors = word >> rows
            improved = False
            while anchors:
                bit = anchors & -anchors
                anchor = bit.bit_length() - 1
                anchors ^= bit
                if weight < best_weights[anchor]:
                    best_weights[anchor] = weight
                    best_words[anchor] = word
                    best_times[anchor] = elapsed
                    improved = True
            if improved:
                worst = max(best_weights)

    hex_width = (length + 3) // 4
    for anchor, word in enumerate(best_words, start=rows):
        if cancelled is not None and cancelled():
            raise InterruptedError("Эксперимент остановлен.")
        syndrome = 0
        support = word
        while support:
            bit = support & -support
            syndrome ^= columns[bit.bit_length() - 1]
            support ^= bit
        index = anchor - rows
        if syndrome or not word & (1 << anchor) or word.bit_count() != best_weights[index]:
            raise RuntimeError("ISD вернуло некорректный вектор ядра.")
        on_result({"bit": anchor + 1, "weight": best_weights[index],
                   "witness": f"{word:0{hex_width}x}", "seconds": best_times[index]})
