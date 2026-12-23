"""Сертификат для формул (17), (18), (24), (28) arXiv:1611.07164.
Вся проверка границ использует рациональную арифметику.
"""
from fractions import Fraction as Q
from math import comb


def log_unit(x, n=20):
    # ln x = 2*atanh((x-1)/(x+1)). Хвост ограничен геометрическим рядом.
    assert 1 <= x <= 2
    z = (x - 1) / (x + 1)
    low = 2 * sum(z ** j / j for j in range(1, 2*n, 2))
    tail = 2 * z ** (2*n+1) / ((2*n+1)*(1-z*z))
    return low, low + tail


L2, U2 = log_unit(Q(2))


def lg(x):
    assert x > 0
    e = 0
    while x < 1:
        x *= 2
        e -= 1
    while x >= 2:
        x /= 2
        e += 1
    lo, hi = log_unit(x)
    return e + lo/U2, e + hi/L2


def endpoint(t):
    terms = [(i, comb(16, i)*t**i) for i in range(0, 17, 2)]
    f = sum(v for i, v in terms)
    p = sum(i*v for i, v in terms)/(16*f)
    assert 0 < p < Q(1,2)
    lp, up = lg(p)
    lq, uq = lg(1-p)
    hl, hu = -p*up-(1-p)*uq, -p*lp-(1-p)*lq
    lf, uf = lg(f)
    lt, ut = lg(t)
    sl = Q(3,16)*lf - 3*p*ut - 2*hu
    su = Q(3,16)*uf - 3*p*lt - 2*hl
    return p, hl/2, hu/2, sl, su


def check():
    a = Q("0.0073662264410")
    b = Q("0.0073662264412")
    # Производная логарифма t(N/D)^2 по ln(t) положительна на (0,0.01].
    assert 0 < a < b < Q("0.01")
    assert 15*Q("0.01")*Q("1.01")**14 < 1
    pa, fa, _, _, sa = endpoint(a)
    pb, _, fb, sb, _ = endpoint(b)
    assert sa < 0 < sb
    assert Q("0.0008099810945") < pa < pb < Q("0.0008099810947")
    assert Q("0.0047432228640") < fa < fb < Q("0.0047432228645") < Q(".005")
    print("LDPC (3,16)  R_design=13/16")
    print("S(a)<0<S(b)  0.0073662264410 < t* < 0.0073662264412")
    print("0.0008099810945 < delta* < 0.0008099810947")
    print("0.0047432228640 < h(delta*)/2 < 0.0047432228645")
    print("All bounds checked with fractions. Does not assert concentration of d/n.")


if __name__ == "__main__":
    check()
