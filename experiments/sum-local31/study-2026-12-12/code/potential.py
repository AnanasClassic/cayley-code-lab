"""Check the first variation identity on all subsets, without conditioning on a basis."""
from itertools import combinations
from math import comb
from fractions import Fraction as F
import json,csv,random
from pathlib import Path
C=comb
def variation(n,J,L,r,w,a,s):
    # Phi(S)=s. The regular weighted degree is D.
    D=J*(L-1)
    u=F(a*(a-1),w*(w-1));v=F(a*(r-a),w*(n-w));t=F((r-a)*(r-a-1),(n-w)*(n-w-1))
    excess=F(s)-F(D*w*(w-1),2*(n-1))
    return (u-2*v+t)*excess
def graph(rows):return [set(i for i,v in enumerate(a)if v=='1') for a in rows]
def phi(h,x):return sum(C(len(a&x),2)for a in h)
def sanity():
    rng=random.Random(3259)
    total=0
    for J,L,z in [(2,3,3),(3,2,5),(3,4,3),(4,3,4)]:
        n=L*z;h=[]
        for j in range(J):
            v=list(range(n));rng.shuffle(v)
            h.extend(set(v[i:i+L])for i in range(0,n,L))
        for r in range(2,n-1):
            values=[(set(a),phi(h,set(a)))for a in combinations(range(n),r)]
            ex=F(sum(p for _,p in values),len(values))
            assert ex==F(J*(L-1)*r*(r-1),2*(n-1))
            for w in range(2,n-1):
                for _ in range(2):
                    S=set(rng.sample(range(n),w));s=phi(h,S)
                    groups={}
                    for y,p in values:groups.setdefault(len(S&y),[]).append(p)
                    for a,t in groups.items():
                        assert F(sum(t),len(t))-ex==variation(n,J,L,r,w,a,s)
                        total+=1
    print(total,'identities verified')
    return total
def table():
    h=graph(Path('qc/K48.txt').read_text().splitlines());n=584;J,L,r=4,8,289
    data=[]
    for i,rec in enumerate(csv.DictReader(open("tables/K48-words.csv"))):
        x={int(v)-1 for v in rec['block1'].split()};w=len(x);s=phi(h,x)
        assert all(len(a&x)%2==0 for a in h) and s>=J*w//2
        for p in (1,2,4,6,9):
            b=float(variation(n,J,L,r,w,w-p,J*w//2))
            v=float(variation(n,J,L,r,w,w-p,s))
            data.append(dict(orbit=i,weight=w,p=p,phi=s,guarantee=b,variation=v))
    with open('tables/variation.csv','w',newline='')as f:
        wr=csv.DictWriter(f,fieldnames=data[0]);wr.writeheader();wr.writerows(data)
    print([a for a in data if a['p']==4][0])
if __name__=="__main__":sanity();table()
