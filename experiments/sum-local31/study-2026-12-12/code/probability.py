"""Exact finite-list forecasts for an independent systematic basis."""
from itertools import product,combinations
from math import comb,log2
from functools import lru_cache
import random,json,csv
from pathlib import Path
C=comb
@lru_cache(None)
def slots(L,M):
    """Integer counts of independent left signatures with and without a given XOR."""
    assert M>=2 and M&(M-1)==0
    v=[1];p=1
    for _ in range(L):
        p*=max(0,M-_)
        t=[0]*(min(M//2,_+1)+1)
        for j,h in enumerate(v):
            t[j]+=j*h
            if 2*j<M:t[j+1]+=(M-2*j)*h
        v=t
    tot=M**L
    return M*tot-p-(M-1)*sum(v),tot
def expected(L,M):
    x,y=slots(L,M)
    return x/y
@lru_cache(None)
def ball(m,r):
    return sum(C(m,j)for j in range(min(r,m)+1))
def volume(r,c,t,tau,W):
    assert r>=c+t and 0<=tau<=t
    return sum(comb(t,j)*ball(r-c-t,W-4-j) for j in range(tau+1))
def forecast(L,R,r,width,lg,tau,W,t=48):
    return C(R,2)*expected(L,1<<width)*volume(r,width-lg,t,tau,W)/2**r
def exact_tests():
    count=0;states=0
    for M,Lmax in [(2,8),(4,7),(8,6),(16,4)]:
        for L in range(1,Lmax+1):
            a=0
            for v in product(range(M),repeat=L):
                a+=len({v[i]^v[j]for i in range(L)for j in range(i)})
            assert (a,M**L)==slots(L,M)
            count+=1;states+=M**L
    print(count,'exact occupancy identities',states,'left samples')
    tested=0;components=0
    # Conditional on the left list, use every possible right XOR once.
    # This is exact marginalization for each of the R choose 2 right pairs.
    for r,L,w,lg,t in [(3,3,1,1,2),(4,3,2,1,2),(5,3,2,0,2),(4,4,2,2,3)]:
        M=1<<w;G=1<<lg;tot=1<<r
        # exact condition for the low tag layout with hard components lg..w-1.
        soft=G-1|(((1<<(t-lg))-1)<<w)
        hard=(M-1)^(G-1)
        kernel=[[0]*(r+1) for _ in range(t+1)]
        for trial in product(range(tot),repeat=L):
            cache={}
            for i in range(L):
                for j in range(i):cache[(trial[i]^trial[j])&(M-1)]=trial[i]^trial[j]
            for z in range(tot):
                for x in cache.values():
                    d=x^z
                    if not d&hard:kernel[(d&soft).bit_count()][d.bit_count()]+=1
            components+=1
        for tau in range(t+1):
            for W in range(4,r+5):
                seen=sum(sum(row[:W-3])for row in kernel[:tau+1])
                a,b=slots(L,M)
                assert seen*b==a*volume(r,w-lg,t,tau,W)*tot**L
                tested+=1
    print(tested,'exact hit identities',components,'complete left lists')
    # A randomized importance check using larger windows, no word labels.
    for L in (64,96,125,155):
        m=2**round(log2(C(L,2)))
        q=expected(L,m);naive=m*(1-(1-1/m)**C(L,2))
        print('L',L,'M',m,'actual',round(q,4),'iid-pairs',round(naive,4))
    return dict(occupancy_cases=count,left_samples=states,hit_cases=tested,full_lists=components)
def measured(label):
    import stats
    p,d=stats.data(label)
    table=[]
    for h in sorted({r['name']for r in d}):
        m=stats.META[h];k=m['k'];r=m['n']-k;L=k//2
        w=round(log2(C(L,2)));thresholds=json.load(open('tables/thresholds.json'))
        goal=thresholds[f"{m['n']}-{k}"]['target']
        def stat(mode,lg,tau):
            a=[v for v in d if v['name']==h and v['method']==mode]
            if not a:return {}
            nb=sum(v['counts']['bases'] for v in a)
            obs=sum(v['counts']['checks']-k-C(k,2)for v in a)/nb
            pred=forecast(L,k-L,r,w,lg,tau,m['n'])
            hz=nb/sum(v['wall']for v in a)
            return dict(observed=obs,expected=pred,ratio=obs/pred,bases_per_s=hz,mu_per_basis=forecast(L,k-L,r,w,lg,tau,goal),mu_per_s=hz*forecast(L,k-L,r,w,lg,tau,goal))
        row=dict(name=h,n=m['n'],k=k,width=w,goal=goal)
        for mode,lg,tau,key in [('sd-0-14-4-50-0',3,14,'sd'),('sa-0-14-4-50-0',0,14,'sa'),('sum-0-15-4',0,15,'sum')]:
            row.update({key+'_'+a:b for a,b in stat(mode,lg,tau).items()})
        table.append(row)
    with Path(f'tables/{label}-theory.csv').open('w',newline='')as f:
        wr=csv.DictWriter(f,fieldnames=table[0]);wr.writeheader();wr.writerows(table)
    import statistics as s
    for z in ['sd','sa','sum']:
        print(label,z,'median complete/forecast',s.median(r[z+'_ratio'] for r in table),'median mu/s gain vs sum',s.median(r[z+'_mu_per_s']/r['sum_mu_per_s']for r in table if r['sum_mu_per_s']))
if __name__=="__main__":
    import sys
    if len(sys.argv)==1:Path('tables/exact-probability.json').write_text(json.dumps(exact_tests())+'\n')
    for stage in sys.argv[1:]:measured(stage)
