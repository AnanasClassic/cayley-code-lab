"""Two exact failures of a subset-to-basis transfer. Coordinates of S are 1-based."""
from fractions import Fraction as Q
from itertools import combinations
from pathlib import Path
import json
from recognize import rref
from potential import variation
from math import comb
from centerproof import eval_components
def base12():
    H=[2962,3425,486,3724,1117,571];s=3204
    n=12;r=6;w=4;a=3
    assert len(set(H))==len(rref(H))==r and all(y.bit_count()==6 for y in H)
    assert all(sum(1 for y in H if y>>j&1)==3 for j in range(n))
    xs=[z for z in range(1,1<<n) if all((e&z).bit_count()%2==0 for e in H)]
    assert s in xs and s.bit_count()==min(x.bit_count()for x in xs)==w
    columns=[sum(((row>>i)&1)<<j for j,row in enumerate(H))for i in range(n)]
    def score(y):return sum(comb((row&y).bit_count(),2)for row in H)
    rows=[]
    for b in combinations(range(n),r):
        x=sum(1<<j for j in b)
        independent=len(rref([columns[j]for j in b]))==r
        rows.append((independent,(x&s).bit_count(),score(x)))
    both=[]
    for strict in (False,True):
        v=[(t,u)for ok,t,u in rows if ok or not strict];z=[u for t,u in v if t==a]
        total=sum(u for t,u in v);shift=Q(sum(z),len(z))-Q(total,len(v))
        both.append(dict(bases_only=strict,all=len(v),all_energy=total,level=len(z),level_energy=sum(z),derivative=str(shift)))
    assert both[0]['derivative']==str(variation(n,3,6,r,w,a,score(s)))=='25/308'
    assert both[1]['derivative']=='-2/13'
    return dict(n=n,r=r,d=w,a=a,A=sum(z.bit_count()==w for z in xs),rows=[f"{v:012b}"[::-1]for v in H],support=[i+1 for i in range(n)if s>>i&1],phi=score(s),data=both)
def augmented(m):
    base=json.load(open("tables/base-counterexample.json"))
    n=25+(1<<m);r=13+1+m+comb(m,2)
    # Evaluation of all multilinear monomials of degree <= 2 on the Boolean cube.
    H=[{i for i,y in enumerate(row)if y=='1'}for row in base['rows']]
    for degree in (0,1,2):
        for ind in combinations(range(m),degree):
            mask=sum(1<<j for j in ind)
            H.append({x+25 for x in range(1<<m)if mask&x==mask})
    S={i-1 for i in base['support']}
    assert all(len(S&h)%2==0 for h in H)
    assert len(rref([sum(1<<j for j in row)for row in H]))==r
    v=eval_components(n,H,S,r,2)[-1]
    assert v>0 and 2*n>r*6 and Q(base['conditional'])<0
    return dict(m=m,n=n,r=r,d=6,a=2,relaxed_centered=str(v),true_centered=base['conditional'])
if __name__=="__main__":
    out=dict(regular=base12(),irregular=[augmented(m) for m in (9,10,11,12)])
    Path('tables/reversal.json').write_text(json.dumps(out,indent=2)+'\n')
    print(out['regular']['data'],out['irregular'][0])
