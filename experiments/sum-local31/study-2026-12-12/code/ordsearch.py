"""Column order reference methods for orders.pdf, Python 3.10+.

Input is the binary check matrix. Each round tests all the rows in a
systematic generator. The same solve() and scan are used in each mode.
Reported positions are one-based. These methods give upper bounds.
"""
from pathlib import Path
from collections import Counter,defaultdict
from itertools import combinations
from functools import lru_cache,reduce
from math import comb
from operator import xor
from random import Random
import argparse,json,time

def bits(x):
    while x:
        a=x&-x;yield a.bit_length()-1;x^=a
def dot(x,y):return (x&y).bit_count()%2
def add(basis,x):
    while x:
        j=x.bit_length()-1
        if j not in basis:
            basis[j]=x;return True
        x^=basis[j]
    return False
def span_basis(a):
    rows={}
    for x in a:add(rows,x)
    return rows
def null(a,n):
    b=span_basis(a);order=sorted(b.items())
    for i in range(n):
        if i not in b:
            x=1<<i
            for j,u in order:
                if dot(x,u):x|=1<<j
            yield x
def columns(rows,n):
    return [sum(((v>>j)&1)<<i for i,v in enumerate(rows))for j in range(n)]
def read(path):
    rows=[''.join(line.split())for line in Path(path).read_text().splitlines()if line.strip()]
    if not rows or len(set(map(len,rows)))>1 or set(''.join(rows))-set('01'):
        raise ValueError('Expected rectangular nonempty rows of 0 and 1.')
    return [int(s[::-1],2)for s in rows],len(rows[0])

def groups(cols,max_circuit=3):
    """Components under dependencies up to the requested size.

    A pair collision of distinct nonzero forms is automatically a circuit
    of size four. For larger orders, iteratively merge only true circuits.
    """
    if max_circuit<2:raise ValueError("use a circuit cap >= 2")
    counts=Counter(c for c in cols if c)
    keys=list(counts)
    links={x:x for x in keys}
    def root(x):
        while links[x]!=x:
            links[x]=links[links[x]];x=links[x]
        return x
    def merge(x,y):
        a,b=root(x),root(y)
        if a!=b:links[b]=a
    if max_circuit>=3:
        pairs={}
        for x,y in combinations(keys,2):
            z=x^y
            if z in links:merge(x,y);merge(x,z)
            if max_circuit>=4:
                if z in pairs:
                    a,b=pairs[z]
                    merge(x,y);merge(x,a);merge(x,b)
                else:pairs[z]=(x,y)
        del pairs
    for s in range(5,min(len(keys),max_circuit)+1):
        for v in combinations(keys,s-1):
            z=reduce(xor,v)
            if z not in links or z in v:continue
            if len(span_basis(v))!=s-1:continue
            for a in v:merge(a,z)
    byroot=defaultdict(list)
    for c in keys:byroot[root(c)].append((c,counts[c]))
    return list(byroot.values())

def component(g):
    """Create local coordinates by the ordered independent physical forms."""
    b={};rep=[];at={0:0}
    for c,_ in g:
        if add(b,c):
            n=len(at)
            at.update({x^c:q+n for x,q in at.items()})
            rep.append(c)
    return tuple(sorted((at[x],k)for x,k in g)),tuple(rep)

def inside(rep,u):return reduce(xor,(rep[t]for t in bits(u)),0)
@lru_cache(None)
def flats(kind,all_forms=False):
    """Independent form sets, one per span, and amount forced to zero."""
    p=max(x for x,_ in kind).bit_length()
    candidates=range(1,1<<p) if all_forms else [x for x,_ in kind]
    D={frozenset({0}):()}
    for c in candidates:
        upper={}
        for A,B in D.items():
            if c in A:continue
            Z=A|frozenset(v^c for v in A)
            if Z not in D:upper.setdefault(Z,B+(c,))
        D.update(upper)
    ans=[[]for _ in range(p+1)]
    for space,basis in D.items():
        w=sum(k for x,k in kind if x in space)
        ans[len(basis)].append((w,basis))
    return ans
@lru_cache(None)
def optimal(kind):
    """At each measurement rank, maximize the number of constant positions."""
    out=[]
    for v in flats(kind):
        w=max(i for i,_ in v)
        out.append((w,tuple(b for i,b in v if i==w)))
    return out

class Allocation:
    """Finite dynamic program. Integer cost = number of forced zeros."""
    def __init__(self,blocks,k):
        self.items=blocks;self.k=k
        self.front=[[0]]
        for kind,rep in self.items:
            old=self.front[-1];m=len(old)-1
            q=[v[0]for v in optimal(kind)]
            new=[-1]*(min(k,m+len(rep))+1)
            for x,w in enumerate(q):
                for i in range(min(m,k-x)+1):
                    if old[i]+w>new[i+x]:new[i+x]=old[i]+w
            self.front.append(new)
        self.value=self.front[-1][k]
    def plan(self,rng):
        # Trace back at optimal cost. Shuffle actions across equal types.
        offer=defaultdict(list);k=self.k
        for j in range(len(self.items),0,-1):
            kind,_=self.items[j-1];opts=optimal(kind)
            s=self.front[j][k];old=self.front[j-1]
            d=rng.choice([l for l,(v,_)in enumerate(opts) if 0<=k-l<len(old)and old[k-l]+v==s])
            offer[kind].append((rng.choice(opts[d][1]),0));k-=d
        assert k==0
        return convert(self.items,offer,rng)

def convert(blocks,pool,rng):
    for entries in pool.values():rng.shuffle(entries)
    proposed=[]
    for kind,rep in blocks:
        forms,val=pool[kind].pop()
        proposed.extend((inside(rep,v),val>>j&1)for j,v in enumerate(forms))
    rng.shuffle(proposed)
    return proposed

def choose(rng,items):
    """Sample from nonnegative integer multiplicities without floating point."""
    value=rng.randrange(sum(w for _,w in items))
    for k,w in items:
        if value<w:return k
        value-=w
    raise AssertionError
def actions(kind,linear):
    if linear=="zero":
        return [[(basis,0)for _,basis in x]for x in flats(kind)]
    out=[]
    for j,candidates in enumerate(flats(kind,linear)):
        out.append([(B,a)for _,B in candidates for a in range(1<<j)])
    return out
class LocalCounts:
    """Coefficients of a product of negative binomial generating functions."""
    def __init__(self,blocks,acts,k):
        self.acts=acts;self.blocks=blocks
        self.tables=[[comb(t+len(a)-1,t)for t in range(blocks+1)]for a in acts]
        # A rank-zero action is unique, so all unused blocks are accounted for.
        assert len(acts[0])==1
        self.memo={}
        d=len(acts)-1
        self.options={c:self.count(d,blocks,c)for c in range(min(k,d*blocks)+1)}
    def count(self,d,n,c):
        if c<0 or c>n*d:return 0
        if d==0:return 1
        if d==1:return self.tables[1][c]
        key=d,n,c
        if key not in self.memo:
            self.memo[key]=sum(self.tables[d][t]*self.count(d-1,n-t,c-d*t)
                   for t in range(max(0,c-(d-1)*n),min(n,c//d)+1))
        return self.memo[key]
    def draw(self,c,rng):
        n=self.blocks;out=[]
        for d in range(len(self.acts)-1,0,-1):
            t=choose(rng,[(t,self.tables[d][t]*self.count(d-1,n-t,c-d*t))
                     for t in range(max(0,c-(d-1)*n),min(n,c//d)+1)])
            n-=t;c-=d*t
            # Uniform weak composition by choosing star positions.
            positions=sorted(rng.sample(range(len(self.acts[d])+t-1),t))
            out.extend(self.acts[d][a-j]for j,a in enumerate(positions))
        assert c==0
        return out+self.acts[0]*n

class Universal:
    """Uniform feasible histograms of affine actions, then random placement."""
    def __init__(self,blocks,k,linear):
        self.blocks=blocks;self.k=k
        self.dp=[{0:1}];self.lists=[]
        for kind,L in Counter(t for t,_ in blocks).items():
            acts=actions(kind,linear)
            loc=LocalCounts(L,acts,k)
            old=self.dp[-1];dp=defaultdict(int)
            for cost,m in loc.options.items():
                for r,z in old.items():
                    if r+cost<=k:dp[r+cost]+=z*m
            self.dp.append(dict(dp));self.lists.append((kind,loc))
        self.schedules=self.dp[-1][k]
    def plan(self,rng):
        res={};remaining=self.k
        for i in range(len(self.lists)-1,-1,-1):
            kind,loc=self.lists[i];old=self.dp[i]
            cost=choose(rng,[(v,m*old[remaining-v])for v,m in loc.options.items() if remaining-v in old])
            res[kind]=loc.draw(cost,rng);remaining-=cost
        assert remaining==0
        return convert(self.blocks,res,rng)

def solve(forms,cols,g,rng):
    """Repair rank. Yield the predicted word when uniquely determined and
    all singletons. Represent a system using forms on the generator rows."""
    k=len(g);assert len(forms)==k
    selected=[];base={}
    for q in forms:
        if add(base,q[0]):selected.append(q)
    missing=k-len(selected)
    if missing:
        for c in rng.sample(cols,len(cols)):
            if add(base,c):selected.append((c,0))
            if len(selected)==k:break
    assert len(selected)==k
    fields=[a for a,_ in selected]
    # Reduce matrix of measured forms to identity together with row
    # operations on formal output bits. Row j expresses message bit j.
    rhs=[1<<i for i in range(k)]
    for j in range(k):
        q=next(l for l in range(j,k)if fields[l]>>j&1)
        fields[q],fields[j]=fields[j],fields[q]
        rhs[q],rhs[j]=rhs[j],rhs[q]
        for l in range(k):
            if l!=j and fields[l]>>j&1:
                fields[l]^=fields[j];rhs[l]^=rhs[j]
    words=[0]*k
    for mask,row in zip(rhs,g):
        for i in bits(mask):words[i]^=row
    pred=reduce(xor,[w for w,(_,v)in zip(words,selected)if v],0) if not missing else 0
    return words,pred,missing

def run(h,n,rounds=1,mode='order',max_circuit=3,max_p=5,seed=1):
    if not h or n<1 or min(h)<0 or any(v>>n for v in h):raise ValueError('invalid rows')
    if not 1<=max_p<=8 or rounds<1:raise ValueError('invalid limits')
    if mode not in ('support','order','whole','shuffle','distinct'):raise ValueError(mode)
    rng=Random(seed);g=list(null(h,n));k=len(g)
    if not k:return dict(n=n,k=0,status='trivial_kernel',weight=None,support=[])
    C=columns(g,n);blocks=[];split=0
    for group in groups(C,max_circuit):
        if len(span_basis(v for v,_ in group))>max_p:
            split+=1;blocks.extend(component([item])for item in group)
        else:blocks.append(component(group))
    dp=Allocation(blocks,k)
    scheduler=None
    if mode=='order' and rounds>1:scheduler=Universal(blocks,k,"zero")
    best=n+1;answer=0;events=[];defects=Counter();checks=0
    for i in range(rounds):
        if mode=='shuffle':plan=[(c,0)for c in rng.sample(C,k)]
        elif mode=='whole':
            plan=[]
            for kind,rep in rng.sample(blocks,len(blocks)):
                plan.extend((v,0)for v in rep)
            plan=plan[:k]
        elif mode=='distinct':
            plan=[(c,0)for c in rng.sample(list(dict.fromkeys(c for c in C if c)),k)]
        elif i==0 or scheduler is None:plan=dp.plan(rng)
        else:plan=scheduler.plan(rng)
        words,pred,missing=solve(plan,list(dict.fromkeys(c for c in C if c)) if mode=='distinct' else C,g,rng)
        defects[missing]+=1
        if pred:raise AssertionError("all requested bits must be zero")
        checks+=len(words)
        for w in words:
            if w and w.bit_count()<best:
                best=w.bit_count();answer=w;events.append([i+1,best])
        if best==1:break
    assert answer and answer>>n==0 and all(not dot(row,answer)for row in h)
    return dict(n=n,k=k,status='valid_upper_bound',weight=best,support=[j+1 for j in bits(answer)],
        improvements=events,checks=checks,recovered_blocks=len(blocks),split_oversized=split,
        residual_support=n-C.count(0)-dp.value,defects=sorted(defects.items()),
        plans=None if scheduler is None else scheduler.schedules)
def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('matrix',type=Path)
    parser.add_argument('--mode',choices=('support','order','whole','shuffle','distinct'),default='order' )
    parser.add_argument('--rounds',type=int,default=1)
    parser.add_argument('--circuits',type=int,default=3)
    parser.add_argument('--max-p',type=int,default=5)
    parser.add_argument('--seed',type=int,default=1)
    a=parser.parse_args()
    start=time.monotonic()
    ans=run(*read(a.matrix),a.rounds,a.mode,a.circuits,a.max_p,a.seed)
    ans['elapsed_seconds']=time.monotonic()-start
    print(json.dumps(ans,indent=2))
if __name__=="__main__":main()
