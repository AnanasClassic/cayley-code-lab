"""Classical binary QDistEvol from arXiv:2603.22532v2, Algorithm 6.

The population contains column permutations. Fitness uses individual rows of
the corresponding kernel basis, with (minimum weight, mean weight) ordering.
The best parents produce the next generation through transpositions only.
"""

from math import isfinite
from random import Random
from time import perf_counter

from isd import systematic_kernel


ARTICLE = "https://arxiv.org/html/2603.22532v2#S4.SS2.SSS4"
REFERENCE_COMMIT = "a4afe9c09bbf5790da9ecc05b65c5b62343979ad"
REFERENCE_CODE = (
    "https://github.com/m-webster/codeDistancePYPI/blob/"
    + REFERENCE_COMMIT
    + "/codedistance/distance.py"
)


def _pivot_partition(order, basis):
    # In systematic_kernel each dependent column is the last coordinate of its
    # row in the supplied order. The other coordinates belong to pivot columns.
    free = {next(i for i in reversed(order) if word >> i & 1) for word in basis}
    return [i for i in order if i not in free], [i for i in order if i in free]


def _mutate(order, pivot_labels, free_labels, rng, p_mut, s_mut, swap_pivot):
    child = order.copy()
    positions = {label: position for position, label in enumerate(child)}
    transpositions = round(p_mut * (1 + s_mut * rng.random()))
    left_choices = pivot_labels if swap_pivot else order
    right_choices = free_labels if swap_pivot else order
    for _ in range(transpositions):
        left, right = rng.choice(left_choices), rng.choice(right_choices)
        a, b = positions[left], positions[right]
        child[a], child[b] = child[b], child[a]
        positions[left], positions[right] = b, a
    return child


def search(columns, rows, trials, seed, on_result, *, population=100, parents=10,
           p_mut=None, s_mut=0.2, swap_pivot=True, cancelled=None, on_progress=None):
    """Emit the best verified word per original free coordinate and metadata.

    ``trials`` is the exact budget of evaluated column permutations. A final
    partial generation uses the remaining budget. The initial systematic words
    ensure every coordinate has a valid incumbent and require no extra RREF.

    Mutation follows the paper's uniform perturbation and s_mut=0.2, unlike the
    pinned reference implementation's normal perturbation/default s_mut=1.0.
    For short codes round(p_mut * (1 + s_mut * v)) can be zero, as in the paper.
    """
    length = len(columns)
    if type(rows) is not int or not 1 <= rows < length <= 96:
        raise ValueError("Для QDistEvol нужны от 1 до n−1 проверок и длина до 96.")
    columns = list(map(int, columns))
    if columns[:rows] != [1 << i for i in range(rows)] or any(
        not 0 <= column < 1 << rows for column in columns
    ):
        raise ValueError("Для QDistEvol ожидается проверочная матрица H = [I | A].")
    if type(trials) is not int or trials < 1:
        raise ValueError("Бюджет QDistEvol должен быть положительным целым.")
    if type(population) is not int or population < 1:
        raise ValueError("Размер популяции должен быть положительным целым.")
    if type(parents) is not int or not 1 <= parents <= population:
        raise ValueError("Число родителей должно лежать между 1 и размером популяции.")
    p_mut = length / 50 if p_mut is None else p_mut
    if not isfinite(p_mut) or p_mut < 0 or not isfinite(s_mut) or s_mut < 0:
        raise ValueError("Параметры мутации должны быть конечными и неотрицательными.")

    rng = Random(seed)
    started = perf_counter()
    best_words = [columns[j] | (1 << j) for j in range(rows, length)]
    best_weights = [word.bit_count() for word in best_words]
    best_times = [0.0] * len(best_words)
    best_global = min(best_weights)
    history = [{"rref_count": 0, "generation": 0, "weight": best_global, "seconds": 0.0}]
    count = 0
    generation = 0
    orders = [rng.sample(range(length), length) for _ in range(min(population, trials))]

    while count < trials:
        ranked = []
        generation += 1
        for order in orders:
            if cancelled is not None and cancelled():
                raise InterruptedError("Эксперимент остановлен.")
            basis = systematic_kernel(columns, rows, order)
            weights = [word.bit_count() for word in basis]
            count += 1
            elapsed = perf_counter() - started
            for word, weight in zip(basis, weights):
                support = word >> rows
                while support:
                    bit = support & -support
                    anchor = bit.bit_length() - 1
                    support ^= bit
                    if weight < best_weights[anchor]:
                        best_weights[anchor] = weight
                        best_words[anchor] = word
                        best_times[anchor] = elapsed
            minimum = min(weights)
            if minimum < best_global:
                best_global = minimum
                history.append({"rref_count": count, "generation": generation,
                                "weight": minimum, "seconds": elapsed})
            ranked.append(((minimum, sum(weights) / len(weights)), order, basis))

        if on_progress is not None:
            on_progress({"rref_count": count, "rref_budget": trials, "generation": generation,
                         "best_weight": best_global, "seconds": perf_counter() - started})
        remaining = min(population, trials - count)
        if not remaining:
            break
        ranked.sort(key=lambda entry: entry[0])
        selected = ranked[:min(parents, len(ranked), remaining)]
        orders = []
        for index, (_, order, basis) in enumerate(selected):
            pivot_labels, free_labels = _pivot_partition(order, basis)
            offspring = remaining // len(selected) + (index < remaining % len(selected))
            orders.extend(_mutate(order, pivot_labels, free_labels, rng, p_mut, s_mut, swap_pivot)
                          for _ in range(offspring))

    digits = (length + 3) // 4
    for offset, word in enumerate(best_words):
        if cancelled is not None and cancelled():
            raise InterruptedError("Эксперимент остановлен.")
        syndrome = 0
        support = word
        while support:
            bit = support & -support
            syndrome ^= columns[bit.bit_length() - 1]
            support ^= bit
        anchor = rows + offset
        if syndrome or not word >> anchor & 1 or word.bit_count() != best_weights[offset]:
            raise RuntimeError("QDistEvol вернуло некорректный вектор ядра.")
        on_result({"bit": anchor + 1, "weight": best_weights[offset],
                   "witness": f"{word:0{digits}x}", "seconds": best_times[offset]})

    return {
        "method": "evolution", "algorithm": "QDistEvol", "seed": seed,
        "rref_count": count, "rref_budget": trials, "generations": generation,
        "population": population, "parents": parents, "p_mut": p_mut, "s_mut": s_mut,
        "swap_pivot": swap_pivot, "mutation_distribution": "uniform_0_1",
        "fitness": "minimum_then_mean_kernel_row_weight", "seed_words": length - rows,
        "best_weight": min(best_weights), "seconds": perf_counter() - started,
        "history": history, "article": ARTICLE, "reference_code": REFERENCE_CODE,
        "reference_commit": REFERENCE_COMMIT,
    }
