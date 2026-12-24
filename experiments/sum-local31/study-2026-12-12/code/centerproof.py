"""Exact finite-population identities with irregular degrees (integer/rational arithmetic)."""
from fractions import Fraction as Q
from itertools import combinations
from math import comb
from random import Random
from collections import Counter
import json
from pathlib import Path
C=comb
def eval_components(n,H,S,r,a):
    # Phi = sum of edge weights inside the selected positions. d = degree in
    # the loopless weighted co-occurrence graph, total W = sum of edge weights.
    W=sum(C(len(row),2)for row in H)
    ds=sum((len(row)-1)*len(S&row)for row in H)
    vol=sum(len(row&S)for row in H)
    phi=sum(C(len(row&S),2)for row in H);w=len(S)
    residual=phi-Q((w-1)*ds,n-2)+Q(W*w*(w-1),(n-1)*(n-2))
    multiplier=Q(a*(a-1),w*(w-1))-2*Q(a*(r-a),w*(n-w))+Q((r-a)*(r-a-1),(n-w)*(n-w-1))
    first=Q(a,w)-Q(r-a,n-w)
    centered=multiplier*residual
    linear=first*(ds-Q(2*W*w,n))
    volume=first*(vol-Q(w*sum(map(len,H)),n))
    raw=centered+Q(r-1,n-2)*linear
    return raw,linear,volume,centered
def verify():
    rng=Random(8927603);nt=0;events=Counter()
    for n in range(5,13):
        for _ in range(5):
            H=[set(rng.sample(range(n),rng.randint(1,n-1)))for _ in range(n)]
            w=rng.randint(2,n-2)
            S=set(rng.sample(range(n),w))
            for r in range(1,n):
                groups={};all_=Counter()
                for B in combinations(range(n),r):
                    Y=set(B);a=len(S&Y)
                    m=groups.setdefault(a,Counter())
                    d=dict(q=1,phi=sum(C(len(R&Y),2)for R in H),degrees=sum((len(R)-1)*len(R&Y)for R in H),volume=sum(len(R&Y)for R in H))
                    m.update(d);all_.update(d)
                for a,m in groups.items():
                    raw,linear,vol,centered=eval_components(n,H,S,r,a)
                    for key,rhs in [('phi',raw),('degrees',linear),('volume',vol)]:
                        assert Q(m[key],m['q'])-Q(all_[key],all_['q'])==rhs
                    assert raw-Q(r-1,n-2)*linear==centered
                    nt+=1
                    events['different_sign']+=(raw*centered<0)
    print(nt,'irregular first variation checks',events)
    Path('tables/centerproof.json').write_text(json.dumps(dict(events=nt,opposite=events['different_sign']))+'\n')
if __name__=="__main__":verify()
