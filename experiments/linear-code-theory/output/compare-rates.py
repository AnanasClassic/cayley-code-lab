"""Сравнение показателей. Python 3.10+, без зависимостей и генерации матриц."""
from math import log2


def h(x):
    return -x*log2(x) - (1-x)*log2(1-x) if x not in (0, 1) else 0.


def root(f, right):
    left = 0.
    for _ in range(64):
        mid = (left+right)/2
        if f(mid) < 0:
            left = mid
        else:
            right = mid
    return (left+right)/2


def delta(a):
    return root(lambda d: h(d)-a, .5)


def hp(x):
    return log2((1-x)/x)


def row(R):
    a = 1-R
    d = delta(a)
    def s(p):
        return R*h(p/R)/2
    def F(p):
        return (a-s(p))*(1-h((d-p)/(a-s(p))))
    def derivative(p):
        q = (d-p)/(a-s(p))
        return hp(q)-.5*hp(p/R)*(1+log2(1-q))
    opt = root(derivative, min(d, R/2))
    assert abs(derivative(opt)) < 1e-9
    assert abs(s(R*d)-R*a/2) < 1e-12
    assert F(opt) <= F(R*d)+1e-12 and F(R*d) < a*R*(1-R/2) < a/2
    assert F(opt) < F(0) < R*a
    assert s(opt)/2 <= a/4+1e-12
    return F(0), a/2, F(opt), s(opt)/2, F(R*d), R*a/4


if __name__ == '__main__':
    c = delta(.5)
    cut = 1-root(lambda a: delta(a)/a-c, 1.)
    assert abs(row(cut)[0]-row(cut)[1]) < 1e-13
    print(f'R* = {cut:.12f}')
    print('R E0 MB E4_opt mu_opt E4_trial mu_trial')
    for R in [.005,.01,.05,.1,.25,.5,.9,.95,cut,.96,.99]:
        print(' '.join(f'{v:.10f}' for v in (R,*row(R))))
    for i in range(1,1000):
        e, mb, *_ = row(i/1000)
        assert (e < mb) == (i/1000 < cut)
