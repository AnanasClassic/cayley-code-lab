"""Малые проверки к обзору. Python 3.10+, только стандартная библиотека."""
from itertools import combinations, product
from math import comb, log2
from operator import xor
from functools import reduce


def h(x):
    return -x * log2(x) - (1-x)*log2(1-x) if 0 < x < 1 else 0.0


def inverse_h(a):
    lo, hi = 0., 0.5
    for _ in range(64):
        m = (lo+hi)/2
        if h(m) < a:
            lo = m
        else:
            hi = m
    return (lo + hi)/2


def syn(H, x):
    # Столбцы H представлены целыми числами.
    return reduce(xor, (z for j, z in enumerate(H) if x >> j & 1), 0)


def brute(H):
    return min(x.bit_count() for x in range(1, 1 << len(H)) if syn(H, x) == 0)


def lists(H):
    n = len(H)
    if n % 2:
        H = H + (1 << max(H).bit_length(),)
    m = len(H)//2

    def records(window, weight):
        ans = []
        for pos in combinations(window, weight):
            x = sum(1 << j for j in pos)
            ans.append((syn(H, x), x))
        return sorted(ans)

    for t in range(1, n + 1):
        for start in range(2*m):
            order = [(start+i) % (2*m) for i in range(2*m)]
            left = records(order[:m], t//2)
            right = records(order[m:], (t+1)//2)
            i = j = 0
            while i < len(left) and j < len(right):
                a, x = left[i]
                b, y = right[j]
                if a == b:
                    return x | y
                if a < b:
                    i += 1
                else:
                    j += 1
    raise ValueError("Нулевой код")


def span(columns):
    # Явное построение пространства только для малой проверки.
    S = {0}
    for z in columns:
        S |= {a ^ z for a in S}
    return S


def trellis(H):
    paths = {(0, False): (0, 0)}
    w = 0
    for i, z in enumerate(H):
        suffix = span(H[i+1:])
        prefix = span(H[:i+1])
        common = prefix & suffix
        b = len(common).bit_length()-1
        assert (1 << b) * len(span(H)) == len(prefix) * len(suffix)
        w = max(w, b)
        layer = {}
        for (sy, used), (cost, x) in paths.items():
            for bit in (0, 1):
                new = sy ^ (z if bit else 0)
                if new not in suffix:
                    continue
                key = new, used or bool(bit)
                rec = cost+bit, x | (bit << i)
                if key not in layer or rec < layer[key]:
                    layer[key] = rec
        assert {a for a, flag in layer} == common
        paths = layer
    return paths[0, True][1], w


def check():
    for R in (0.50, 0.90, 0.99):
        d = inverse_h(1-R)
        assert abs(h(d)-(1-R)) < 1e-13
        print(f"R={R:.2f}  delta={d:.12f}  h(delta)/2={h(d)/2:.12f}")
    print(f"h(0.005)/2={h(0.005)/2:.12f}")
    print(f"E0={0.5*(1-h(2*inverse_h(0.5))):.12f}")
    print(f"log2 binom(2040,225)={log2(comb(2040,225)):.8f}")
    print(f"binom(2040,2)={comb(2040,2)}")
    for k in (2, 3):
        total = 0
        hist = {}
        for cols in product(range(8), repeat=k):
            H = (1, 2, 4) + cols
            n = len(H)
            d = brute(H)
            x = lists(H)
            y, w = trellis(H)
            for a in (x, y):
                assert 0 < a < 1 << n and syn(H, a) == 0 and a.bit_count() == d
            if d > 1:
                assert k <= ((n-1)//(d-1))*w
            hist[d] = hist.get(d, 0) + 1
            total += 1
        print(f"[{n},{k}]  matrices={total}  d:counts={sorted(hist.items())}  OK")


if __name__ == "__main__":
    check()
