"""Exact weight layers via disjoint local parity checks.

Enumerate nonzero witnesses from a supplied parity-check matrix.
A finite word budget stops only with a valid interval.
"""
import flatdistance as f
from twopass import recover
import itertools,math,time,json,argparse
from pathlib import Path
def radii(D):
    a=D//2
    if D%2==0 and a%2:a-=1
    return a,D-a

def local_checks(G,P=8,strategy='guided',seed=8917):
    n=len(G)
    if strategy=='empty':return []
    if strategy=='reverse':
        from twopass import sweep
        C=[]
        for order in (range(n),reversed(range(n))):
            C.extend(sweep(G,order,P)[1])
    else:
        C,_=recover(G,P,only_first=strategy=='first',second_seed=seed if strategy=='random'else None)
    taken=set();groups=[]
    for b in sorted((sorted(set(q))for q in C),key=lambda q:(len(q),q)):
        if not b or taken.intersection(b)or f.total_xor(G[i]for i in b):continue
        groups.append(b);taken.update(b)
    return groups
class Layers:
    def __init__(self,n,H,groups):
        self.n=n;self.cols=[0]*n
        for i,row in enumerate(H):
            for j in row:self.cols[j]|=1<<i
        self.blocks=groups
        left=set(range(n))
        for a in groups:
            assert len(a)==len(set(a)) and set(a)<=left
            left.difference_update(a)
        self.tail=sorted(left)
        self.pairs=[]
        for i,a in enumerate(groups):
            for j,h in itertools.combinations(a,2):
                self.pairs.append((i,(1<<j)|(1<<h),self.cols[j]^self.cols[h]))
    def cost(self,w):
        count=[math.comb(len(self.tail),w0)for w0 in range(w+1)]
        for a in self.blocks:
            for j in range(w,1,-1):
                count[j]+=sum(math.comb(len(a),r)*count[j-r]for r in range(2,min(len(a),j)+1,2))
        return count[-1]
    def layer(self,w):
        def build(pattern):
            mask=synd=0
            for i in pattern:
                mask|=1<<i;synd^=self.cols[i]
            return mask,synd
        if w==0:yield 0,0;return
        for positions in itertools.combinations(self.tail,w):yield build(positions)
        if w<2:return
        if w<=4:
            rest=list(map(build,itertools.combinations(self.tail,w-2)))
            for _,m,s in self.pairs:
                for u,v in rest:yield m|u,s^v
            if w==4:
                for j,(b,m,s)in enumerate(self.pairs):
                    for i in range(j):
                        h,u,v=self.pairs[i]
                        if b!=h:yield m|u,s^v
                for a in self.blocks:
                    for m in itertools.combinations(a,4):yield build(m)
            return
        def rec(first,r):
            if not r:yield 0,0;return
            for j in range(first,len(self.blocks)):
                for t in range(2,min(len(self.blocks[j]),r)+1,2):
                    for p in itertools.combinations(self.blocks[j],t):
                        x,y=build(p)
                        for a,b in rec(j+1,r-t):yield a|x,b^y
        for h in range(2,w+1,2):
            for a,b in rec(0,h):
                for v in itertools.combinations(self.tail,w-h):
                    x,y=build(v)
                    yield a|x,b^y

def scan(L,limit,maximum,bound):
    small={};count=0;last=-1;logged=[];lower=1
    for target in range(1,min(maximum,bound-1)+1):
        a,b=radii(target);t=count
        for w in range(last+1,a+1):
            for z,s in L.layer(w):
                if limit and count>=limit:return 0,lower,count,logged,len(small)
                count+=1
                if s in small:
                    d=z^small[s]
                    assert lower<=d.bit_count()<=target
                    return d,d.bit_count(),count,logged,len(small)
                small[s]=z
        last=a
        for w in range(a+1,b+1):
            for z,s in L.layer(w):
                if limit and count>=limit:return 0,lower,count,logged,len(small)
                count+=1
                if s in small:
                    d=z^small[s]
                    assert lower<=d.bit_count()<=target
                    return d,d.bit_count(),count,logged,len(small)
        logged.append([target,a,b,count-t])
        lower=target+1
    return 0,lower,count,logged,len(small)
def solve(n,H,*,rank=8,limit=4000000,maximum=12,strategy='guided',seed=8917):
    if maximum<0 or limit<0 or rank<1:raise ValueError('Negative or zero parameter')
    a=time.monotonic();G,k,_=f.generator(n,H)
    if not k:return dict(n=n,k=0,exact=True,weight=None,support=[],lower=None)
    groups=local_checks(G,rank,strategy,seed)
    L=Layers(n,H,groups)
    rows=[0]*k
    for j,c in enumerate(G):
        for i in f.ones(c):rows[i]|=1<<j
    best=min(rows,key=int.bit_count);bound=best.bit_count()
    b=time.monotonic()
    x,lower,steps,log,peak=scan(L,limit,maximum,bound)
    if not x:x=best
    S=set(f.ones(x))
    if not 0<lower<=len(S)or any(sum(i in S for i in h)%2 for h in H):raise ArithmeticError('Invalid bound or word')
    return dict(n=n,k=k,groups=len(groups),additional=len(L.tail),row_bound=bound,exact=lower==len(S),
                weight=len(S),lower=lower,listed=steps,stored=peak,exclusions=log,support=sorted(i+1 for i in S),
                setup=round(b-a,6),seconds=round(time.monotonic()-a,6))
if __name__=='__main__':
    a=argparse.ArgumentParser(description=__doc__);a.add_argument('matrix',type=Path)
    for name,v in [('rank',8),('maximum',12),('limit',4000000),('seed',8917)]:a.add_argument('--'+name,type=int,default=v)
    a.add_argument('--strategy',choices=['guided','first','random','reverse','empty'],default='guided')
    opt=vars(a.parse_args());file=opt.pop('matrix')
    print(json.dumps(solve(*f.read_checks(file),**opt)))

