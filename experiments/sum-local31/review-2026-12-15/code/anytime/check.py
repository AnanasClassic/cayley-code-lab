"""Cross-check finite-horizon formula, including logged dense settings. No SSH or solver calls."""
import csv, io, json, math, sys
from collections import defaultdict
from zipfile import ZipFile
from policy import deadlines, random_stop, dense_survival, example
import numpy as np

def small():
    rng = np.random.default_rng(1089)
    for _ in range(10):
        offers = rng.dirichlet(np.ones(9),size=3)
        s = 1 - np.cumsum(offers,axis=1)[:,:-1]
        v,a = deadlines(s,6)
        weights = rng.random(6)
        weights /= weights.sum()
        u,b = random_stop(s,weights)
        # Directly enumerate y for every action and state.
        f = np.arange(1,10,dtype=float)
        z = np.zeros(9)
        for t in range(6):
            def update(target):
                return np.array([min(sum(q*target[min(i,j)] for j,q in enumerate(row))
                                     for row in offers) for i in range(9)])
            f = update(f)
            z = update(z + weights[5-t]*np.arange(1,10))
            np.testing.assert_allclose(f,v[t+1],atol=1.e-12)
            np.testing.assert_allclose(z,u[5-t],atol=1.e-12)
    print('Direct enumeration: passed')

def logged(z):
    runs = defaultdict(dict)
    for v in csv.DictReader(io.StringIO(z.read('main-model.csv').decode())):
        if v['epoch']=='0':
            runs[v['id'],v['seed']][v['method']] = v
    assert len(runs)==256
    count = 0
    err=0
    for (name,seed), options in runs.items():
        _,n,k,_ = name.split('-')
        r=int(n)-int(k)
        assert options['model']['weight']==options['pilot']['weight']
        w=int(float(options['model']['weight']))
        for method,d in options.items():
            p,b,tau = (int(float(d[x])) for x in ('p','b','tau'))
            m,cost = (float(d[x]) for x in ('comparisons_per_sweep','cost_s'))
            # A single sweep at the logged time must recover the archived hit probability.
            prob = 1 - dense_survival(r,w,p,b,tau,m,cost,cost)[-1]
            original = -math.expm1(-math.exp(float(d['log_mu'])))
            err = max(err,abs(prob-original))
            assert abs(prob-original)<1e-9
            count += 1
        # The threshold calculation is validated for each chosen action separately.
        # Full policies cannot be evaluated from the incomplete, selected action log.
    print('Initial logged probabilities:',count,'maximum absolute error',float(err))

if __name__=='__main__':
    example()
    small()
    with ZipFile(sys.argv[1]) as z: logged(z)
