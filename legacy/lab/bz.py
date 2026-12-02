"""Bounded Brouwer–Zimmermann enumeration over GF(2)."""

from itertools import islice
from math import comb
from random import Random


def _systematic(generator, coordinates):
    """Find a full information set and reduce the corresponding columns to I."""
    basis = list(generator)
    selected = []
    for coordinate in coordinates:
        bit = 1 << coordinate
        rank = len(selected)
        pivot = next((i for i in range(rank, len(basis)) if basis[i] & bit), None)
        if pivot is None:
            continue
        basis[rank], basis[pivot] = basis[pivot], basis[rank]
        for i, word in enumerate(basis):
            if i != rank and word & bit:
                basis[i] ^= basis[rank]
        selected.append(coordinate)
        if len(selected) == len(basis):
            return selected, basis
    return None


def _disjoint_bases(generator, coordinates):
    blocks = []
    while len(coordinates) >= len(generator):
        block = _systematic(generator, coordinates)
        if block is None:
            break
        blocks.append(block)
        selected = set(block[0])
        coordinates = [coordinate for coordinate in coordinates if coordinate not in selected]
    return blocks


def _choose_bases(generator, rows, n):
    # One greedy order can waste coordinates needed for a second full set.
    first = list(range(rows, n)) + list(range(rows))
    blocks = _disjoint_bases(generator, first)
    maximum = n // len(generator)
    order = list(range(n))
    rng = Random(0)
    for _ in range(12):
        if len(blocks) == maximum:
            break
        trial = _disjoint_bases(generator, order)
        if len(trial) > len(blocks):
            blocks = trial
        rng.shuffle(order)
    return blocks


def _words(basis, left, first=0, word=0):
    if left == 0:
        yield word
        return
    for i in range(first, len(basis) - left + 1):
        yield from _words(basis, left - 1, i + 1, word ^ basis[i])


def solve(columns, rows, *, budget=1_000_000, cancelled=None):
    """Certify the global distance and each free-bit minimum when the bounds meet.

    The input is a packed parity-check matrix H = [I | A]. After completing
    layers up to t_i for each disjoint information set, every unseen word has
    at least t_i + 1 ones in that set. Partial layers only improve witnesses.
    """
    n = len(columns)
    if type(rows) is not int or not 0 <= rows < n:
        raise ValueError("Ожидается хотя бы один свободный бит")
    if columns[:rows] != [1 << i for i in range(rows)] or any(
        not 0 <= column < 1 << rows for column in columns
    ):
        raise ValueError("Ожидается проверочная матрица H = [I | A]")
    if type(budget) is not int or budget < 0:
        raise ValueError("Бюджет перебора должен быть неотрицательным целым")

    k = n - rows
    generator = [columns[i] | (1 << i) for i in range(rows, n)]
    blocks = _choose_bases(generator, rows, n)
    completed = [0] * len(blocks)
    unseen = len(blocks)
    checked = 0
    upper = [n + 1] * k
    witnesses = [None] * k

    for depth in range(1, k + 1):
        layer_size = comb(k, depth)
        for i, (_, basis) in enumerate(blocks):
            if cancelled is not None and cancelled():
                raise InterruptedError("Эксперимент остановлен.")
            quota = min(layer_size, budget - checked)
            for word in islice(_words(basis, depth), quota):
                if checked % 1024 == 0 and cancelled is not None and cancelled():
                    raise InterruptedError("Эксперимент остановлен.")
                checked += 1
                weight = word.bit_count()
                support = word >> rows
                while support:
                    bit = support & -support
                    j = bit.bit_length() - 1
                    if weight < upper[j]:
                        upper[j] = weight
                        witnesses[j] = word
                    support ^= bit
            if quota == layer_size:
                completed[i] = depth
                unseen = n + 1 if depth == k else sum(t + 1 for t in completed)
            if checked == budget or all(w <= unseen and w <= n for w in upper):
                break
        if checked == budget or all(w <= unseen and w <= n for w in upper):
            break

    best = min(upper)
    weights = [w if w <= min(unseen, n) else None for w in upper]
    digits = (n + 3) // 4
    return {
        "method": "bz",
        "cutoff": min(n, unseen - 1),
        "lower_bound": min(best, unseen),
        "global_minimum": best if best <= min(unseen, n) else None,
        "weights": weights,
        "upper_bounds": [w if w <= n else None for w in upper],
        "witnesses": [f"{w:0{digits}x}" if w is not None else None for w in witnesses],
        "combinations_checked": checked,
        "combination_budget": budget,
        "information_sets": [[i + 1 for i in chosen] for chosen, _ in blocks],
        "completed_layers": completed,
    }
