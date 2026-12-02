"""Generate binary Plotkin codes with a provable minimum distance."""

from random import Random


BLOCK_DIMENSION = 20


def _lightest_word(generators):
    best = generators[0]
    word = 0
    for step in range(1, 1 << len(generators)):
        changed = (step & -step).bit_length() - 1
        word ^= generators[changed]
        if word.bit_count() < best.bit_count():
            best = word
        if best.bit_count() == 1:
            break
    return best


def _permute(word, order):
    return sum(((word >> source) & 1) << target for target, source in enumerate(order))


def _constituent(length, dimension, rng):
    blocks = (dimension + BLOCK_DIMENSION - 1) // BLOCK_DIMENSION
    parity = length - dimension
    basis = []
    best = None
    offset = 0
    for i in range(blocks):
        dim = (dimension + i) // blocks
        redundancy = (parity + i) // blocks
        generators = [(1 << j) | (rng.getrandbits(redundancy) << dim) for j in range(dim)]
        candidate = _lightest_word(generators) << offset
        if best is None or candidate.bit_count() < best.bit_count():
            best = candidate
        basis.extend(word << offset for word in generators)
        offset += dim + redundancy

    # The distance of the direct sum is the smallest constituent block distance.
    order = list(range(length))
    rng.shuffle(order)
    metadata = {"length": length, "dimension": dimension, "distance": best.bit_count(),
                "blocks": blocks}
    return [_permute(word, order) for word in basis], _permute(best, order), metadata


def _systematic_check(generators, columns):
    reduced = generators.copy()
    pivots = []
    for i in range(columns):
        bit = 1 << i
        rank = len(pivots)
        pivot = next((j for j in range(rank, len(reduced)) if reduced[j] & bit), None)
        if pivot is None:
            continue
        reduced[rank], reduced[pivot] = reduced[pivot], reduced[rank]
        for j, word in enumerate(reduced):
            if j != rank and word & bit:
                reduced[j] ^= reduced[rank]
        pivots.append(i)
        if len(pivots) == len(reduced):
            break
    if len(pivots) != len(reduced):
        raise RuntimeError("Порождающие строки конструкции Плоткина зависимы.")

    parity = sorted(set(range(columns)) - set(pivots))
    packed = [1 << i for i in range(len(parity))]
    packed.extend(_permute(word, parity) for word in reduced)
    return packed, parity + pivots


def generate(rows, columns, seed):
    """Return packed H=[I|A] columns and the exact distance of a Plotkin code."""
    if columns % 2 or not 0 < rows <= columns - 2:
        raise ValueError("Для конструкции Плоткина нужно чётное число столбцов и минимум два свободных бита.")

    length = columns // 2
    dimension = columns - rows
    rng = Random(seed)
    u_basis, u_word, u_meta = _constituent(length, (dimension + 1) // 2, rng)
    v_basis, v_word, v_meta = _constituent(length, dimension // 2, rng)
    basis = [word | (word << length) for word in u_basis] + [word << length for word in v_basis]
    packed, order = _systematic_check(basis, columns)

    # For v=0 the weight doubles. For v!=0 the two halves have total weight at
    # least wt(v). Minimum words (u,u) and (0,v) attain the two bounds.
    if 2 * u_meta["distance"] <= v_meta["distance"]:
        witness = u_word | (u_word << length)
    else:
        witness = v_word << length
    witness = _permute(witness, order)
    distance = min(2 * u_meta["distance"], v_meta["distance"])
    syndrome = 0
    for i, column in enumerate(packed):
        if (witness >> i) & 1:
            syndrome ^= column
    if syndrome or witness.bit_count() != distance:
        raise RuntimeError("Свидетель расстояния Плоткина не прошёл проверку.")

    return packed, {"construction": "Plotkin (u, u⊕v)", "known_distance": distance,
                    "witness_hex": f"{witness:0{(columns + 3) // 4}x}",
                    "constituents": {"u": u_meta, "v": v_meta}}
