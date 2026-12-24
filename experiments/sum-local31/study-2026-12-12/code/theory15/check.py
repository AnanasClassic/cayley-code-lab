"""Recompute the numeric illustrations from archived CSV files. No solver or new trials."""
from collections import defaultdict
from statistics import mean, median
from math import comb, log2
from pathlib import Path
import csv

root = Path(__file__).resolve().parent
if not (root / "audit15").exists():
    root = root.parents[2] / "outputs" / "01a26aa1-a19a-7463-afc2-89b6839760a7"

def data(name):
    with (root / name).open(encoding="utf-8") as f:
        return list(csv.DictReader(f))

K, r, d, b = 366, 366, 80, 14
def q(t):
    return comb(K, t)*comb(r, d-t)/comb(K+r, d)
for t in (1, 2, 4):
    print("q", t, q(t), "ratio", q(t)/q(1))
print("key", comb(r-d+4, b)/comb(r,b))
print("pass at 80", sum(comb(d-4,i)*comb(r-b-d+4,48-i) for i in range(16))/comb(r-b,48))
counts = defaultdict(lambda:[0,0,0])
ratios = []
for v in data("audit15/controls.csv"):
    if v["set"]!="scale":
        continue
    _, kind, n, k, _ = v["id"].split("-")
    assert int(k)==int(v["k"])
    R = min(64, int(n)-int(k))
    c=counts[R,kind]
    c[0]+=int(v["sum_post_init_checks"])
    c[1]+=int(v["all_post_init_checks"])
    c[2]+=1
    ratios.append(float(v["ratio_rounds"]))
assert len(ratios)==720
widths = [min(int(n)-int(k),max(6,round(log2(comb(int(k)//2,2))))) for v in data("audit15/controls.csv") if v["set"]=="scale" for _,_,n,k,_ in [v["id"].split("-")]]
print("key width before upper cap",min(widths),max(widths))
assert min(widths)==6 and max(widths)==15
for (R,kind),(hits,total,N) in sorted(counts.items()):
    L = min(48,max(0,R-16))
    print("r",R,"L",L,kind,N,hits,total,100*hits/total,"theory",100*sum(comb(L,i) for i in range(16))/2**L)
print("median pass ratio",median(ratios))
obs = defaultdict(dict)
for v in data("audit15/runs.csv"):
    if v["set"]=="scale":
        obs[v["id"],v["seed"]][v["method"]]=int(v["weight"])
assert len(obs)==720
for a,z in [('sum','evo'),('sum','rnd'),('sum','pairs'),('sum','walk'),('sum','all'),('sum32','all32'),('all','evo')]:
    by_id = defaultdict(list)
    for (ident,seed), v in obs.items():
        by_id[ident].append(v[z]-v[a])
    assert len(by_id)==360 and all(len(t)==2 for t in by_id.values())
    values = list(map(mean,by_id.values()))
    print(a,z,mean(values),sum(i>0 for i in values),values.count(0),sum(i<0 for i in values))
    if (a,z)==('sum','all'):
        try:
            import numpy as np
        except ImportError:
            print("Install numpy to reproduce the bootstrap interval")
        else:
            vals = [mean(by_id[t]) for t in sorted(by_id)]
            print("95% bootstrap",np.percentile(np.random.default_rng(123).choice(vals,(5000,360)).mean(axis=1),[2.5,97.5]))
for name, times, cols in (("20",(.2,20),('sum','all','evo')),("old",(20,3600),('SUM','local','QDistEvol'))):
    for t in times:
        group = [v for v in data("time15/"+name+"-matrices.csv") if float(v["time"])==t]
        assert len(group)==len(set(x["id"] for x in group))==12
        print(name,t,cols,[mean([int(row[c]) for row in group]) for c in cols])
def h(x):
    return -x*log2(x)-(1-x)*log2(1-x)
for R in (.25,.5,.75):
    lo, hi = 0., .5
    for _ in range(60):
        x = (lo+hi)/2
        if h(x)<1-R:
            lo=x
        else:
            hi=x
    print(R,"delta", x, "E",h(x)-(1-R)*h(x/(1-R)), "degree",3+2*log2(1-x/(1-R)))
