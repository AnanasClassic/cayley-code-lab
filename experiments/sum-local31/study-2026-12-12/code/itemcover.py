"""Minimum closed ordered libraries for a product of local weighted alphabets.

Run with a binary parity-check matrix, in dense text or Matrix Market form.
Only verified disjoint local equations are used for planning. Every proposed
word is checked against the original matrix. Standard library only.
"""
import math,json,sys,itertools,time,argparse
from pathlib import Path
import flatdistance as f
from parityjoin import local_checks,radii,Layers

def counts(items,D):
    # items list distributions on strictly positive integer costs, excluding zero.
    a=[1]+[0]*D;out=[a]
    for v in items:
        b=a.copy()
        for c,r in v.items():
            for j in range(c,D+1):b[j]+=a[j-c]*r
        a=b;out.append(b)
    return out

def cumulative(a):
    s=[0]
    for x in a:s.append(s[-1]+x)
    return s

def design(items,D,left_price=1,right_price=1):
    """Choose thresholds, taking the largest minimizing left threshold."""
    if D<0 or min(left_price,right_price)<=0:raise ValueError('bad prices or weight bound')
    p=counts(items,D);q=counts(items[::-1],D)
    left=[];right=[];V=[1,1]
    for i,opts in enumerate(items):
        a,b=cumulative(p[i]),cumulative(q[len(items)-1-i])
        L={};R={}
        for c,r in opts.items():
            if c>D or r==0:continue
            u=D-c+1
            j=min(range(u+1),key=lambda j:(a[j]*left_price+b[u-j]*right_price,-j))
            L[c]=j-1;R[c]=u-j-1
            V[0]+=r*a[j];V[1]+=r*b[u-j]
        left.append(L);right.append(R)
    return V,left,right

def types(blocks,D):
    return [({1:1} if len(b)==1 else {i:math.comb(len(b),i) for i in range(2,min(len(b),D)+1,2)})
            for b in blocks]
def columns(n,H):
    a=[0]*n
    for i,e in enumerate(H):
        for j in e:a[j]^=1<<i
    return a
def options(b,c,C):
    for x in itertools.combinations(b,c):
        yield sum(1<<j for j in x),f.total_xor(C[j]for j in x)

def records(blocks,reach,C,D):
    """Enumerate a closed family, extending a prefix only when allowed."""
    by_cost={}
    for i,opts in enumerate(reach):
        for c,t in opts.items():
            if t<0:continue
            v=by_cost.setdefault(c,[])
            if v:assert v[-1][1]>=t
            v.append((i,t,blocks[i]))
    from bisect import bisect_left
    def visit(start,u,w,s):
        yield u,w,s
        for c,v in by_cost.items():
            if u+c>D:continue
            i=bisect_left(v,(start,))
            while i<len(v)and v[i][1]>=u:
                j,_,b=v[i]
                for a,d in options(b,c,C):
                    yield from visit(j+1,u+c,w|a,s^d)
                i+=1
    return visit(0,0,0,0)

def match(blocks,C,D,plan,limit=None):
    """Store the smaller side and stream the other, keeping cheapest witnesses."""
    V,left,right=plan
    seq=[(blocks,left),(blocks[::-1],right[::-1])]
    if V[0]>V[1]:seq.reverse()
    tab={};num=0
    for store,params in zip([True,False],seq):
        for cost,x,z in records(*params,C,D):
            if limit is not None and num>=limit:return False,0,num,len(tab)
            num+=1
            accepted=tab.get(z)
            if accepted is not None:
                a,y=accepted
                if x!=y and cost+a<=D:
                    w=x^y
                    assert 0<w.bit_count()<=D
                    return True,w,num,len(tab)
            if store and (accepted is None or accepted[0]>cost):tab[z]=(cost,x)
    assert num==sum(V)
    return True,0,num,len(tab)

def arrange(groups,n,order='interleave'):
    groups=sorted((sorted(q)for q in groups),key=lambda q:q[0])
    S=set(range(n))
    for e in groups:
        if len(e)<2 or not S.issuperset(e)or len(set(e))!=len(e):raise ValueError('groups')
        S.difference_update(e)
    loose=[[j]for j in sorted(S)]
    if not groups or not loose or order=='last':return groups+loose
    if order=='first':return loose+groups
    if order=='physical':return sorted(groups+loose,key=lambda q:q[0])
    if order!='interleave':raise ValueError(order)
    out=[];v=0;z=len(loose);m=len(groups)
    for i,e in enumerate(groups):
        k=((2*i+1)*z+m)//(2*m)
        out.extend(loose[v:k]);out.append(e);v=k
    return out+loose[v:]

def systematic(G,k):
    rows=[0]*k
    for j,c in enumerate(G):
        for i in f.ones(c):rows[i]|=1<<j
    return min(rows,key=int.bit_count)

def solve(n,H,*,rank=8,limit=4000000,maximum=16,strategy='guided',seed=8917,order='interleave',join='ordered'):
    if maximum<0 or limit<0 or rank<1:raise ValueError('Invalid parameter')
    a=time.monotonic();G,k,_=f.generator(n,H)
    if not k:return dict(n=n,k=k,weight=None,support=[],lower=None,exact=True)
    groups=local_checks(G,rank,strategy,seed)
    assert all(f.total_xor(G[i]for i in g)==0 for g in groups)
    b=arrange(groups,n,order)
    best=systematic(G,k);w0=best.bit_count()
    C=columns(n,H)
    if join not in ('ordered','half','auto'):raise ValueError(join)
    layer=Layers(n,H,groups)if join!='ordered'else None
    t=time.monotonic()
    stop=min(maximum,w0-1)
    items=types(b,stop)
    ways=counts(items,stop)[-1]
    lower=1;num=0;peak=0;log=[]
    for D in range(1,stop+1):
        if not ways[D]:
            lower=D+1;continue
        plan=design(items,D)if join!='half'else None
        a1,a2=radii(D)
        half=sum(ways[:a2+1])
        cap=limit-num if limit else None
        use=join
        if use=='auto':use='half'if half<=sum(plan[0])else 'ordered'
        if use=='ordered':
            done,x,used,mem=match(b,C,D,plan,cap);full=sum(plan[0])
        else:
            full=half;tab={};done=True;used=0;x=0
            for w in range(a2+1):
                for z,s in layer.layer(w):
                    if cap is not None and used>=cap:
                        done=False;break
                    used+=1
                    if s in tab:
                        x=tab[s]^z
                        assert x and x.bit_count()<=D
                        break
                    if w<=a1:tab[s]=z
                if x or not done:break
            mem=len(tab)
            if done and not x:assert used==full
        num+=used;peak=max(peak,mem)
        log.append([D,use,full,used,mem,int(done)])
        if not done:break
        if x:
            assert x.bit_count()==D
            best=x;lower=D;break
        lower=D+1
    if not 1<=lower<=best.bit_count() or f.total_xor(C[i]for i in f.ones(best)):
        raise ArithmeticError('Invalid bound or word')
    return dict(n=n,k=k,groups=len(groups),additional=len(b)-len(groups),row_bound=w0,exact=lower==best.bit_count(),
                weight=best.bit_count(),lower=lower,listed=num,stored=peak,layers=log,
                support=[i+1 for i in f.ones(best)],setup=round(t-a,6),seconds=round(time.monotonic()-a,6))

if __name__=='__main__':
    a=argparse.ArgumentParser(description=__doc__)
    a.add_argument('matrix',type=Path)
    for name,v in [('rank',8),('maximum',16),('limit',4000000),('seed',8917)]:a.add_argument('--'+name,type=int,default=v)
    a.add_argument('--strategy',choices=['guided','first','random','reverse','empty'],default='guided')
    a.add_argument('--order',choices=['interleave','physical','first','last'],default='interleave')
    a.add_argument('--join',choices=['ordered','half','auto'],default='ordered')
    opt=vars(a.parse_args());file=opt.pop('matrix')
    print(json.dumps(solve(*f.read_checks(file),**opt)))
