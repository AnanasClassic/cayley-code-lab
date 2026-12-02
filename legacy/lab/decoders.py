"""Information-set upper bounds for unrestricted binary syndrome decoding."""

from dataclasses import dataclass
from random import Random
from time import perf_counter

import numpy as np


BOUND_BATCH = 8192


def _check_cancelled(cancelled):
    if cancelled is not None and cancelled():
        raise InterruptedError("Эксперимент остановлен.")


def _columns(columns, rows):
    values = [int(column) for column in columns]
    if not 1 <= rows <= 64 or not rows <= len(values) <= 96:
        raise ValueError("Недопустимый размер проверочной матрицы.")
    if values[:rows] != [1 << i for i in range(rows)] or any(
        not 0 <= column < 1 << rows for column in values
    ):
        raise ValueError("Ожидается проверочная матрица H = [I | A].")
    return values


def syndrome_weights(values):
    if hasattr(np, "bitwise_count"):
        return np.bitwise_count(values)
    bytes_ = np.ascontiguousarray(values).view(np.uint8).reshape(values.shape + (8,))
    return np.unpackbits(bytes_, axis=-1).sum(axis=-1).astype(np.uint8)


def _xor_map(values, images):
    """Apply a binary linear map using 256-entry byte tables."""
    values = np.asarray(values, dtype=np.uint64)
    if values.size == 1:
        remaining, mapped = int(values.flat[0]), 0
        while remaining:
            bit = remaining & -remaining
            mapped ^= int(images[bit.bit_length() - 1])
            remaining ^= bit
        return np.full(values.shape, mapped, dtype=np.uint64)
    output = np.zeros(values.shape, dtype=np.uint64)
    for first in range(0, len(images), 8):
        table = np.zeros(256, dtype=np.uint64)
        chunk = images[first:first + 8]
        for byte in range(1, 256):
            bit = byte & -byte
            position = bit.bit_length() - 1
            table[byte] = table[byte ^ bit]
            if position < len(chunk):
                table[byte] ^= np.uint64(chunk[position])
        indices = ((values >> np.uint64(first)) & np.uint64(255)).astype(np.uint8)
        output ^= table[indices]
    return output


@dataclass(frozen=True)
class InformationSet:
    pivots: tuple
    inverse: tuple
    free: tuple
    free_images: np.ndarray


def prepare_information_sets(columns, rows, trials, seed, *, cancelled=None):
    """Prepare shared independent column sets and inverse syndrome maps."""
    columns = _columns(columns, rows)
    if type(trials) is not int or not 0 <= trials <= 1000:
        raise ValueError("Число информационных множеств должно быть от 0 до 1000.")
    rng = Random(seed)
    order = list(range(len(columns)))
    prepared = []
    for _ in range(trials):
        _check_cancelled(cancelled)
        rng.shuffle(order)
        elimination = [None] * rows
        selected = []
        for index in order:
            syndrome = columns[index]
            coefficient = 1 << len(selected)
            while syndrome:
                bit = syndrome.bit_length() - 1
                known = elimination[bit]
                if known is None:
                    elimination[bit] = (syndrome, coefficient)
                    selected.append(index)
                    break
                syndrome ^= known[0]
                coefficient ^= known[1]
            if len(selected) == rows:
                break

        inverse = []
        for bit in range(rows):
            syndrome, coefficient = 1 << bit, 0
            while syndrome:
                pivot = syndrome.bit_length() - 1
                vector, image = elimination[pivot]
                syndrome ^= vector
                coefficient ^= image
            inverse.append(coefficient)
        selected_set = set(selected)
        free = tuple(index for index in range(len(columns)) if index not in selected_set)
        free_images = _xor_map(np.array([columns[i] for i in free], dtype=np.uint64), inverse)
        prepared.append(InformationSet(tuple(selected), tuple(inverse), free, free_images))
    return prepared


def _candidate(syndromes, information_set, order):
    coefficients = _xor_map(syndromes, information_set.inverse)
    weights = syndrome_weights(coefficients)
    free_choice = np.full(len(syndromes), -1, dtype=np.int16)
    if order and len(information_set.free):
        alternatives = coefficients[:, None] ^ information_set.free_images
        scores = syndrome_weights(alternatives) + np.uint8(1)
        choices = scores.argmin(axis=1)
        row = np.arange(len(syndromes))
        improved = scores[row, choices] < weights
        coefficients[improved] = alternatives[row[improved], choices[improved]]
        weights[improved] = scores[row[improved], choices[improved]]
        free_choice[improved] = choices[improved]
    return weights, coefficients, free_choice


def upper_bound_labels(columns, rows, syndromes, walk_lengths, *, trials=0, seed=0,
                       order=1, cancelled=None, initial_source="walk"):
    """Take the minimum of witnessed walk, systematic, and information-set costs."""
    columns = _columns(columns, rows)
    if order not in (0, 1):
        raise ValueError("Поддерживаются Prange (p=0) и Lee–Brickell (p≤1).")
    if initial_source not in {"walk", "syndrome_weight"}:
        raise ValueError("Неизвестный источник начальной верхней границы.")
    states = np.asarray(syndromes, dtype=np.uint64)
    original = np.asarray(walk_lengths, dtype=np.uint8)
    if states.ndim != 1 or original.shape != states.shape or (rows < 64 and np.any(states >= 1 << rows)):
        raise ValueError("Некорректные синдромы или длины прогулок.")
    started = perf_counter()
    labels = original.copy()
    sources = np.zeros(len(states), dtype=np.uint8)
    systematic = syndrome_weights(states)
    improved = systematic < labels
    labels[improved] = systematic[improved]
    sources[improved] = 1
    cheap_seconds = perf_counter() - started
    for info in prepare_information_sets(columns, rows, trials, seed, cancelled=cancelled):
        for first in range(0, len(states), BOUND_BATCH):
            _check_cancelled(cancelled)
            current = states[first:first + BOUND_BATCH]
            weights, _, _ = _candidate(current, info, order)
            target = labels[first:first + len(current)]
            better = weights < target
            target[better] = weights[better]
            sources[first:first + len(current)][better] = 2
    reductions = original.astype(np.int16) - labels
    return labels, {
        "seconds": perf_counter() - started,
        "popcount_seconds": cheap_seconds,
        "trials": trials,
        "order": order,
        "population": "input_syndromes",
        "winner_counts": {"walk": int((sources == 0).sum()) if initial_source == "walk" else 0,
                          "syndrome_weight": int((sources == 1).sum()) + (
                              int((sources == 0).sum()) if initial_source == "syndrome_weight" else 0),
                          "information_set": int((sources == 2).sum())},
        "improved_examples": int((reductions > 0).sum()),
        "mean_reduction": float(reductions.mean()) if len(reductions) else 0.0,
        "max_reduction": int(reductions.max()) if len(reductions) else 0,
        "initial_bound_source": initial_source,
        "mean_initial_bound": float(original.mean()) if len(original) else 0.0,
        "mean_walk_label": float(original.mean()) if len(original) and initial_source == "walk" else None,
        "mean_target": float(labels.mean()) if len(labels) else 0.0,
    }


def verify_correction(columns, rows, syndrome, word):
    """Check the complete original equation and return weight and hex witness."""
    if type(word) is not int or word < 0 or word.bit_length() > len(columns):
        raise RuntimeError("Некорректная маска исправления.")
    actual, remaining = 0, word
    while remaining:
        bit = remaining & -remaining
        actual ^= int(columns[bit.bit_length() - 1])
        remaining ^= bit
    if actual != int(syndrome):
        raise RuntimeError("Исправление не соответствует исходному синдрому.")
    return word.bit_count(), f"{word:0{(len(columns) + 3) // 4}x}"


def solve_syndrome(columns, rows, syndrome, *, trials=32, seed=0, order=1,
                   information_sets=None, cancelled=None):
    """Return the lightest found correction, including the systematic incumbent."""
    columns = _columns(columns, rows)
    if type(syndrome) is not int or not 0 <= syndrome < 1 << rows or order not in (0, 1):
        raise ValueError("Некорректный синдром или порядок декодера.")
    started = perf_counter()
    best = syndrome
    best_weight = syndrome.bit_count()
    source = "syndrome_weight"
    if information_sets is None:
        information_sets = prepare_information_sets(columns, rows, trials, seed, cancelled=cancelled)
    for info in information_sets:
        _check_cancelled(cancelled)
        weights, coefficients, free_choice = _candidate(np.array([syndrome], dtype=np.uint64), info, order)
        if int(weights[0]) < best_weight:
            coefficient = int(coefficients[0])
            word = sum((coefficient >> i & 1) << original for i, original in enumerate(info.pivots))
            if free_choice[0] >= 0:
                word ^= 1 << info.free[int(free_choice[0])]
            best_weight, _ = verify_correction(columns, rows, syndrome, word)
            best = word
            source = "prange" if order == 0 else "lee_brickell"
    weight, witness = verify_correction(columns, rows, syndrome, best)
    return {"weight": weight, "witness": witness, "source": source,
            "seconds": perf_counter() - started}
