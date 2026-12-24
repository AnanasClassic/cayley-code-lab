"""Covers of a single weight by complete, verified local classes.

The storage budget counts masks. The search objective is the exact number
of lookups *in the absence of an answer*. A positive certificate can terminate
earlier. Greedy completion is always retained when the tree is truncated.
"""
import math,itertools
import twoweight as tw
from parityjoin import radii
def price(v,w,cap,equal):
    """If the first list is stored, the second is read once per batch."""
    k=(v+cap-1)//cap
    if equal:
        assert v==w
        return k*v-cap*k*(k-1)//2
    return v+k*w
def orient(v,w,cap,equal):
    a=price(v,w,cap,equal)
    if equal:return a,False
    b=price(w,v,cap,False)
    return (a,False) if (a,v)<=(b,w) else (b,True)
def cost(X,D,cap):
    return sum(orient(X[i],X[D-i],cap,i+i==D)[0]for i in range(D//2+1))
class Layer(tw.Catalog):
    def __init__(self,a,b,D,radial=False,simple=False):
        self.D=D
        self.units=(2,)*len(a)+(1,)*len(b)
        self.ways=tw.packages(a,b,D)
        fam=tuple(len(a)-1 for a in self.ways)
        self.items=tuple(sorted(tw.positions(fam,self.units,D),key=lambda x:(tw.mass(x,self.units),x)))
        self.ids={x:i for i,x in enumerate(self.items)}
        self.cost=[math.prod(a[j]for a,j in zip(self.ways,x))for x in self.items]
        self.level=[tw.mass(x,self.units)for x in self.items]
        self.all=sum(1<<j for j,t in enumerate(self.level)if t==D)
        # Exact layers have their own incidence lists. No shared or cached
        # incidence structure is modified by any call or available policy.
        self.splits=[[]for _ in self.items]
        self.matches=[[]for _ in self.items]
        if simple:return
        x,y=radii(D)
        for k in tw.bits(self.all):
            target=self.items[k]
            for p in itertools.product(*(range(v+1) for v in target)):
                i=self.ids[p]
                if radial and self.level[i]not in (x,y):continue
                j=self.ids[tw.minus(target,p)]
                if i>j:continue
                self.splits[k].append((i,j,(1<<i)|(1<<j)))
                self.matches[i].append((1<<j,1<<k))
                if i!=j:self.matches[j].append((1<<i,1<<k))
            if not self.splits[k]:raise ArithmeticError('No split')
    def sizes(self,S):
        a=[0]*(self.D+1)
        for h in tw.bits(S):a[self.level[h]]+=self.cost[h]
        return a
    def optimize(self,cap,limit=500):
        """B&B pricing all repeated passes, with a volume initializer."""
        D=self.D
        ans=self.extension(0,limit)
        bound=cost(self.sizes(ans['mask']),D,cap)
        winner=ans['mask'];used=0;cut=False;cache=set()
        if ans['exact'] and bound==ans['cost']:
            return dict(mask=winner,queries=bound,exact=True,nodes=ans['nodes'])
        # The incremental price of resolving any currently uncovered
        # profile is a lower bound. Each level interacts only with its
        # complement. orient() is nondecreasing in both arguments.
        def visit(S,M,X,t):
            nonlocal winner,bound,used,cut
            if t>=bound:return
            if M==self.all:bound=t;winner=S;return
            if S in cache:return
            if limit and used>=limit:cut=True;return
            cache.add(S);used+=1
            base=[orient(X[h],X[D-h],cap,h+h==D)[0]for h in range(D+1)]
            best=(-1,0);chosen=[]
            for e in tw.bits(self.all^M):
                options=[]
                for i,j,U in self.splits[e]:
                    x=self.level[i];y=D-x
                    v=0 if S&(1<<i)else self.cost[i]
                    w=0 if i==j or S&(1<<j)else self.cost[j]
                    if t+v+w>=bound:continue
                    a,b=(X[x]+v,X[y]+w)if x!=y else (X[x]+v+w,)*2
                    q=t+orient(a,b,cap,x==y)[0]-base[x]
                    if q<bound:options.append((q,i,j,U))
                if not options:return
                key=min(options)[0],-len(options)
                if key>best:best=key;chosen=options
            for q,i,j,U in sorted(chosen):
                if q>=bound or cut:break
                T,V=self.inserted(S,M,U)
                Y=X.copy()
                for h in tw.bits(U&~S):Y[self.level[h]]+=self.cost[h]
                visit(T,V,Y,q)
        visit(0,0,[0]*(D+1),0)
        assert self.needed(winner)==D+1 and cost(self.sizes(winner),D,cap)==bound
        return dict(mask=winner,queries=bound,exact=not cut,nodes=ans['nodes']+used)
