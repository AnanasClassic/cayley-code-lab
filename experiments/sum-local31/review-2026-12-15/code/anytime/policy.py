"""Finite budgets for a record process, with actions lasting one block.

States in column i represent a current record of weight i+1. A row of S holds
P(best offer in this block > j), j = 1,...,w_max-1. Retain the incumbent.
Requires NumPy. These functions do not run a linear code search.
"""
from functools import lru_cache
import math
import numpy as np

def _validate(survival):
    s = np.asarray(survival, dtype=float)
    if s.ndim != 2 or not len(s) or not np.isfinite(s).all():
        raise ValueError('Provide a 2D array, one row per action')
    if (s < 0).any() or (s > 1).any() or (np.diff(s, axis=1)>1.e-12).any():
        raise ValueError('Survival must be non-increasing in [0,1]')
    return s

def _step(s, future):
    # For any f, E f(min(w,Y)) = f(1) + sum_{j<w} P(Y>j) [f(j+1)-f(j)].
    scores = np.empty((len(s),len(future)))
    scores[:,0] = future[0]
    scores[:,1:] = future[0] + np.cumsum(s * np.diff(future),axis=1)
    return scores

def deadlines(survival, blocks):
    """Return V[h,w-1] and first action A[h,w-1] for every time left h."""
    s = _validate(survival)
    if blocks < 0: raise ValueError('Negative time')
    v = np.empty((blocks+1, s.shape[1]+1))
    a = np.full(v.shape,-1,dtype=int)
    v[0] = np.arange(1,v.shape[1]+1)
    for h in range(1,blocks+1):
        scores = _step(s,v[h-1])
        a[h] = scores.argmin(axis=0)
        v[h] = scores.min(axis=0)
    return v,a

def random_stop(survival, weights):
    """Minimize a weighted mean over possible independent stop times 1,...,H.
    Rows in A refer to elapsed blocks. V[0] is the optimal expected cost.
    """
    s = _validate(survival)
    p = np.asarray(weights,dtype=float)
    if p.ndim!=1 or not np.isfinite(p).all() or (p<0).any() or not p.sum()>0:
        raise ValueError('Invalid stopping weights')
    p = p / p.sum()
    w = np.arange(1,s.shape[1]+2)
    v = np.zeros((len(p)+1,len(w)))
    a = np.empty((len(p),len(w)),dtype=int)
    for i in reversed(range(len(p))):
        scores = _step(s, p[i]*w + v[i+1])
        a[i] = scores.argmin(axis=0)
        v[i] = scores.min(axis=0)
    return v,a

@lru_cache(maxsize=256)
def _mass(n):
    denom = 1 << n
    c = 1
    pmf = np.empty(n+1)
    for j in range(n+1):
        pmf[j] = c / denom
        c = c*(n-j)//(j+1)
    return pmf

def dense_survival(r, w, p, b, tau, comparisons, cost_s, delta_s=1.0):
    """Poisson approximation for random dense H, from the baseline's M and C."""
    if (p not in (1,2) or not 1<=b<=r-48 or not 0<=tau<=48 or w<1
        or comparisons<0 or cost_s<=0 or delta_s<=0):
        raise ValueError('Invalid dense search parameters')
    # The truncated signature mass is NOT renormalized: rejected pairs count as no hit.
    mass = np.convolve(_mass(48)[:tau+1],_mass(r-b-48))
    # q(j) = P(signature passes AND 2p + J + U <= j), j=1,...,w-1.
    cum = np.cumsum(mass)
    q = np.zeros(w-1)
    if w > 2*p:
        q[2*p-1:] = cum[np.minimum(np.arange(w-2*p),len(cum)-1)]
    return np.exp(-delta_s * comparisons * q / cost_s)

def example():
    # A always offers 90. B independently offers 81, 90, or 100 with equal probability.
    j = np.arange(1,100)
    s = np.array([j<90, ((j<81)*1.0 + (j<90) + (j<100))/3])
    v,a = deadlines(s,2)
    assert a[1,-1]==0 and a[2,-1]==1 and a[1,89]==1
    assert np.allclose(v[:,-1],[100,90,86])
    assert np.allclose(_step(s,v[0])[:,-1],[90,90+1/3])
    assert np.allclose(_step(s,v[1])[:,-1],[87,86])
    assert np.allclose(random_stop(s,[0,1])[0][0],v[2])
    ru,policy = random_stop(s,[1,1])
    assert np.isclose(ru[0,-1], (90+1/3+86)/2)
    print('one block: A, value 90. Two blocks: B, value 86.')
    print('equal stop probabilities: B, mean',ru[0,-1])

if __name__ == '__main__':
    example()
