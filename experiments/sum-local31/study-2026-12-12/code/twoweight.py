"""Minimum-volume shared libraries for additive profiles of disjoint parity groups.

All solvers can use an interrupted search: every incumbent below is a feasible cover.
When exact is true the library is optimal among extensions of the starting set.
"""
from functools import lru_cache
import math,itertools,sys
def dist(blocks,D):
    """Coefficients of the product of even-weight polynomials in units of pairs."""
    y=[1]+[0]*(D//2)
    for N in blocks:
        x=y.copy()
        for d in range(1,min(N,D)//2+1):
            c=math.comb(N,2*d)
            for i in range(d,len(y)):x[i]+=c*y[i-d]
        y=x
    while y[-1]==0:y.pop()
    return tuple(y)

def packages(groups,loose,D):
    return tuple(dist(g,D)for g in groups)+tuple(tuple(math.comb(n,u)for u in range(min(n,D)+1))for n in loose)
def positions(caps,units,D):
    def generate(start,rest,p):
        if start==len(caps):
            yield p;return
        for i in range(min(caps[start],rest//units[start])+1):
            yield from generate(start+1,rest-i*units[start],p+(i,))
    return tuple(generate(0,D,()))
def mass(x,units):return sum(i*j for i,j in zip(x,units))
def plus(a,b):return tuple(i+j for i,j in zip(a,b))
def minus(a,b):return tuple(i-j for i,j in zip(a,b))
@lru_cache(maxsize=256)
def structure(caps,units,D):
    items=tuple(sorted(positions(caps,units,D),key=lambda x:(mass(x,units),x)))
    ids={x:i for i,x in enumerate(items)}
    splits=[];matches=[[]for _ in items]
    for k,target in enumerate(items):
        w=[]
        for a in itertools.product(*(range(v+1)for v in target)):
            i=ids[a];j=ids[minus(target,a)]
            if i>j:continue
            u=(1<<i)|(1<<j)
            w.append((i,j,u))
            matches[i].append((1<<j,1<<k))
            if i!=j:matches[j].append((1<<i,1<<k))
        splits.append(w)
    return items,ids,splits,matches
def bits(b):
    while b:
        y=b&-b;yield y.bit_length()-1;b^=y
class Catalog:
    def __init__(self,groups,loose,D):
        self.units=(2,)*len(groups)+(1,)*len(loose)
        self.ways=packages(groups,loose,D)
        fam=tuple(len(a)-1 for a in self.ways)
        self.items,self.ids,self.splits,self.matches=structure(fam,self.units,D)
        self.D=D
        self.cost=[math.prod(a[j]for a,j in zip(self.ways,x))for x in self.items]
        self.level=[mass(x,self.units)for x in self.items]
        self.all=(1<<len(self.items))-1
    def inserted(self,S,M,more):
        for i in bits(more&~S):
            S|=1<<i
            for j,u in self.matches[i]:
                if S&j:M|=u
        return S,M
    def total(self,S):return sum(self.cost[i]for i in bits(S))
    def needed(self,S):
        S,M=self.inserted(0,0,S)
        if M==self.all:return self.D+1
        return self.level[next(bits(self.all^M))]
    def keys(self,S):return [self.items[i]for i in bits(S)]
    def code(self,items):return sum(1<<self.ids[x] for x in set(items))
    def extension(self,S,limit=50000):
        """Feasible greedy completion and exact branch-and-bound search over shared profiles."""
        assert limit>=0 and 0<=S<=self.all
        origin=S;orig_cost=self.total(S)
        S,M=self.inserted(0,0,S)
        nodes=0
        cost=self.cost
        def choose(A,U,slack):
            if U==self.all:return []
            sel=[];best=(-1,0);res=slack
            for n in bits(U^self.all):
                opt=[]
                for i,j,q in self.splits[n]:
                    h=q&~A
                    if h==q and i!=j:w=cost[i]+cost[j]
                    else:w=cost[h.bit_length()-1]
                    if w<slack:opt.append((w,h))
                if not opt:return None
                value=min(opt)[0],-len(opt)
                if value>best:best=value;sel=opt
            return sorted(sel)
        B=sum(cost)+1
        a=S;b=M;t=0
        while b!=self.all:
            w,h=choose(a,b,B)[0]
            a,b=self.inserted(a,b,h);t+=w
        assert t==self.total(a)-orig_cost
        winner=a;best=t
        cache=set();cut=False
        def visit(A,U,t):
            nonlocal cut,nodes,winner,best
            if t>=best:return
            if U==self.all:winner=A;best=t;return
            if A in cache:return
            if limit and nodes>=limit:cut=True;return
            nodes+=1;cache.add(A)
            opts=choose(A,U,best-t)
            if not opts:return
            for w,h in opts:
                if cut or w+t>=best:break
                W,E=self.inserted(A,U,h)
                visit(W,E,t+w)
        visit(S,M,0)
        assert self.needed(winner)==self.D+1 and self.total(winner)==orig_cost+best and origin&~winner==0
        return dict(cost=best,exact=not cut,nodes=nodes,mask=winner,profile=self.keys(winner))
def division(sizes,count):
    assert count>0
    a=[[]for i in range(count)];s=[0]*count
    for v in sorted(sizes,reverse=True):
        j=min(range(count),key=lambda i:s[i])
        a[j].append(v);s[j]+=math.comb(v,2)
    return tuple(tuple(b)for b in a)
def ranges(n,count):
    return tuple(n//count+int(i<n%count)for i in range(count))
def schedule(groups,loose,maximum=12,cap=0,nodes=50000):
    old=[];total=0
    for D in range(1,maximum+1):
        m=Catalog(groups,loose,D);S=m.code(old)
        ans=m.extension(S,nodes)
        if ans['mask']==S:continue
        new=m.keys(S^ans['mask'])
        old=ans['profile']
        total+=ans['cost']
        yield D,new,total,ans
        if cap and total>=cap:break
if __name__=='__main__':
    import time
    for N,T in [(5,0),(5,12),(5,36),(9,36),(7,12)]:
        for i,j in ((1,1),(2,1),(2,2),(3,1)):
            a=division([N]*60,i);b=ranges(T,j)
            t=time.perf_counter()
            q=list(schedule(a,b,10,cap=5000000,nodes=400))
            print(N,T,i,j,'ms',round(1000*(time.perf_counter()-t),2),'nodes',sum(z[3]['nodes']for z in q),[(d,w)for d,v,w,o in q if d>=6],flush=True)
