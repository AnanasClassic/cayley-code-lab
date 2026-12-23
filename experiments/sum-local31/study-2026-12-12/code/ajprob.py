"""Conditional survival for one fixed weight-24 word. No basis choice uses it."""
from pathlib import Path
from fixedprob import evaluate,terms,survival,residual
import math,random,collections,csv
def start(H,n,rng):
    a=H.copy();F=[];P=[]
    order=list(range(n));rng.shuffle(order)
    for j in order:
        i=len(P)
        p=next((v for v in range(i,len(a))if (a[v]>>j)&1),None)
        if p==None:F.append(j);continue
        P.append(j);a[i],a[p]=a[p],a[i]
        for z in range(len(a)):
            if z!=i and a[z]>>j&1:a[z]^=a[i]
    return F,P,[sum(((a[i]>>v)&1)<<i for i in range(len(P)))for v in F]
def bases(H,n,rng):
    F,P,A=start(H,n,rng)
    for trial in range(1024):
        for it in range(4):
            while True:
                i=rng.randrange(len(F));j=rng.randrange(len(P))
                if (A[i]>>j)&1:break
            t=A[i]^(1<<j)
            for u in range(len(A)):
                if u!=i and (A[u]>>j)&1:A[u]^=t
            F[i],P[j]=P[j],F[i]
        yield trial,F,P,A
def run():
    raw=Path('inputs/AJ_95.txt').read_bytes().splitlines();n=len(raw[0])
    H=[int(s[::-1],2)for s in raw];assert n==475
    support=[15,17,22,23,44,45,116,122,127,131,132,134,207,216,218,220,230,241,287,299,353,366,369,370]
    x=sum(1<<(i-1)for i in support);assert all((x&u).bit_count()%2==0 for u in H)
    settings=[(9,8,8),(8,16,4),(7,32,2),(6,64,1)]
    rows=[]
    for seed in range(95016341,95016345):
        hist=collections.Counter()
        neg={s:[1.,1.,1.]for s in settings}
        for z,F,P,A in bases(H,n,random.Random(seed)):
            S=sum(((x>>v)&1)<<i for i,v in enumerate(F))
            R=sum(((x>>v)&1)<<i for i,v in enumerate(P))
            assert len(F)==192 and residual(A,S)==R
            t=S.bit_count()
            hist[t]+=1
            if t<2 or t>4:continue
            for key in settings:
                h,K,p=key
                offsets=sorted(range(1<<h),key=int.bit_count)[:p]
                a,b,c=evaluate(A,len(P),95,95,S,h,64,18,offsets,K)
                assert a<=c and b<=float(c)+1.e-10
                for j,q in enumerate([a,b,c]):neg[key][j]*=1-float(q)
                rows.append(dict(seed=seed,step=z,h=h,K=K,P=p,information=t,lex=float(a),random=float(b),upper=float(c)))
        print(seed,'eligible',*(hist[t]for t in range(1,5)),flush=True)
        for key in settings:print(*key,*['%.9g'%(1-x)for x in neg[key]],flush=True)
    with open('tables/ajprob.csv','w')as f:
        w=csv.DictWriter(f,fieldnames=rows[0]);w.writeheader();w.writerows(rows)
if __name__=='__main__':run()
