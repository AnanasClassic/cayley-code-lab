"""Independent checks for min-cost ordered product lists and complete distance search."""
import random,itertools,math,sys,csv
from collections import Counter
import itemcover as ic
import passcheck as pc
from flatdistance import ones
from pathlib import Path

def checkitems():
    rng=random.Random(2361200)
    cases=paths=0
    for _ in range(2200):
        m=rng.randint(1,7);D=rng.randint(1,10)
        v=[]
        for i in range(m):
            V=Counter(rng.randint(1,6)for _ in range(rng.randint(1,3)))
            v.append(V)
        l=rng.choice([1,1,2,9]);r=rng.choice([1,1,3,7])
        V,tl,tr=ic.design(v,D,l,r)
        L=set();R=set();words=[]
        seq=[[(j,c,u)for c,w in b.items()for u in range(w)] for j,b in enumerate(v)]
        def gen(i,p,s):
            words.append(p)
            for x in range(i,m):
                for v0 in seq[x]:
                    if v0[1]+s<=D:gen(x+1,p+(v0,),s+v0[1])
        gen(0,(),0);L.add(());R.add(())
        for x in words:
            if x:
                i,c,u=x[-1];cost=sum(v1[1] for v1 in x)
                if cost-c<=tl[i][c]:L.add(x)
                i,c,u=x[0]
                if cost-c<=tr[i][c]:R.add(x)
        assert [len(L),len(R)]==V
        assert all(t[:-1] in L for t in L)and all(t[1:] in R for t in R)
        assert all(any(t[:i] in L and t[i:] in R for i in range(len(t)+1))for t in words)
        assert len(words)==sum(ic.counts(v,D)[-1])
        # independent lower bound. Build the min weighted vertex cover at each
        # marked item by exhaustively trying the number of left weight classes.
        lb=l+r
        for i,a in enumerate(seq):
            left=Counter(sum(j[1]for j in t)for t in words if not t or t[-1][0]<i)
            right=Counter(sum(j[1]for j in t)for t in words if not t or t[0][0]>i)
            for _,c,u in a:
                if c>D:continue
                choices=[x for x in left if x<=D-c]
                best=l*len(words)+r*len(words)
                for I in itertools.product((0,1),repeat=len(choices)):
                    keep=set(x for x,q in zip(choices,I) if q)
                    others={y for y in right if any(y+x+c<=D and x not in keep for x in choices)}
                    best=min(best,l*sum(left[x]for x in keep)+r*sum(right[y]for y in others))
                lb+=best
        assert lb==l*V[0]+r*V[1]
        cases+=1;paths+=len(words)
    print('weighted',cases,'verified targets',paths,flush=True)
def checkrecords():
    rng=random.Random(444141)
    cases=count=0
    for _ in range(420):
        n=rng.randrange(1,14);D=rng.randrange(1,n+1)
        p=list(range(n));rng.shuffle(p)
        groups=[]
        while len(p)>1:
            w=rng.randint(2,min(len(p),5))
            groups.append(p[:w]);p=p[w:]
            if rng.randrange(3)==0:break
        blocks=ic.arrange(groups,n,rng.choice(['interleave','physical','first','last']))
        C=[rng.getrandbits(9)for _ in range(n)]
        V,L,R=ic.design(ic.types(blocks,D),D)
        A=list(ic.records(blocks,L,C,D));B=list(ic.records(blocks[::-1],R[::-1],C,D))
        assert [len(A),len(B)]==V
        for v in A,B:
            assert len(v)==len(set(x[1]for x in v))
            for w,x,z in v:
                assert w==x.bit_count() and z==ic.f.total_xor(C[i]for i in ones(x))
        S={x^y for w,x,z in A for h,y,t in B if w+h<=D and not x&y}
        T={x for x in range(1<<n) if x.bit_count()<=D and all(sum(x>>i&1 for i in q)%2==0 for q in groups)}
        assert S==T
        cases+=1;count+=len(S)
    print('library enumeration',cases,'verified targets',count,flush=True)
def checktiny():
    rng=random.Random(522848188)
    cases=tests=exact=0
    for n in range(1,15):
        for run in range(30):
            H=[list(ones(rng.randrange(1<<n)))for i in range(rng.randint(0,n+2))]
            k,d=pc.brute(n,H);cases+=1
            for join in ('ordered','half','auto'):
                for lim in (0,rng.randrange(1,14)):
                    r=ic.solve(n,H,rank=rng.randrange(1,8),strategy=rng.choice(('guided','first','random','empty','reverse')),
                     maximum=n,limit=lim,join=join,order=rng.choice(('interleave','first','last','physical')))
                    assert r['k']==k and (lim or r['exact'])
                    if k:
                        assert r['lower']<=d<=r['weight']
                        S=set(i-1 for i in r['support'])
                        assert S and len(S)==r['weight']and all(sum(i in S for i in v)%2==0 for v in H)
                    tests+=1;exact+=r['exact']
    print('tiny brute force',cases,'solves',tests,'proved',exact,flush=True)
if __name__=='__main__':checkitems();checkrecords();checktiny()
