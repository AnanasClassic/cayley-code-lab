"""Verify the minimum weight of a binary linear code with shared lists of local patterns.

Compile packmeet.cpp with c++ -O3 -std=c++17 -o packmeet packmeet.cpp.
The solver accepts only the parity-check matrix as instance information.
"""
import argparse,json,math,sys,itertools,subprocess,os,time
from pathlib import Path
import flatdistance as f
import itemcover as ic
import twoweight as tw
from parityjoin import local_checks
def parity_blocks(G,P,policy,seed):
    """Same disjoint circuit extraction procedure for every sweep order."""
    if not policy.startswith('basis-'):return local_checks(G,P,policy,seed)
    import random,twopass
    order=list(range(len(G)))
    piv,edges,_=twopass.sweep(G,order,P)
    all_edges={tuple(sorted(x))for x in edges}
    rule=policy[6:];extra=[]
    if rule=='rank':
        u=twopass.Union(len(G))
        for e in edges:
            for h in e[1:]:u.join(e[0],h)
        priority=[0]*len(G)
        for j in piv:priority[u.find(j)]+=1
        extra=[sorted(order,key=lambda j:priority[u.find(j)] if u.size[u.find(j)]>1 else 0)]
    elif rule=='reverse':extra=[order[::-1]]
    elif rule=='random':extra=[random.Random(seed).sample(order,len(G))]
    elif rule=='cyclic':
        for j in range(1,6):
            l=j*len(G)//6;extra.append(order[l:]+order[:l])
    else:raise KeyError(rule)
    for O in extra:
        e2=twopass.sweep(G,O,P)[1]
        all_edges.update(tuple(sorted(x))for x in e2)
    used=set();groups=[]
    for e in sorted(all_edges,key=lambda x:(len(x),x)):
        if not used.intersection(e):groups.append(e);used.update(e)
    return groups
def split(n,groups,buckets):
    left,right=buckets
    if not (1<=left<=4 and 1<=right<=3):raise ValueError('bad split')
    v=[[]for _ in range(left+right)]
    loads=[0]*left
    unseen=set(range(n))
    for g in sorted((sorted(g)for g in groups),key=lambda q:(-len(q),q[0])):
        assert len(set(g))==len(g) and 2<=len(g)<=14 and unseen.issuperset(g)
        unseen.difference_update(g)
        j=min(range(left),key=loads.__getitem__)
        v[j].append(g);loads[j]+=math.comb(len(g),2)
    for i,x in enumerate(sorted(unseen)):v[left+i%right].append([x])
    return v,tuple(tuple(map(len,a))for a in v[:left]),tuple(len(a)for a in v[left:])
def compressed(n,H,G,groups):
    C=ic.columns(n,H)
    for g in groups:
        if f.total_xor(G[i]for i in g):raise ArithmeticError('Unverified constraint')
        d=C[g[0]]
        for j in g:C[j]^=d
    u=f.Span();readings=[u.add(c)[1]for c in C]
    assert all(f.total_xor(u.basis[i]for i in f.ones(z))==c for c,z in zip(C,readings))
    return len(u.basis),readings
def layout(a,b,D,policy,cap,nodes):
    p=tw.Catalog(a,b,D)
    stages=[];seen=covered=0;total=0
    if policy=='radius':
        stream=([x]for x in p.items)
    elif policy=='shared':
        stream=(u for d,u,o,r in tw.schedule(a,b,D,cap,nodes))
    else:raise KeyError(policy)
    for batch in stream:
        for x in sorted(batch,key=lambda v:(tw.mass(v,p.units),p.cost[p.ids[v]],v)):
            i=p.ids[x]
            if seen&(1<<i):raise RuntimeError('Duplicate record class')
            seen,covered=p.inserted(seen,covered,1<<i)
            first=D+1 if covered==p.all else p.level[next(tw.bits(p.all^covered))]
            stages.append((first,p.cost[i],x))
            total+=p.cost[i]
            if first==D+1 or (cap and total>=cap):return stages
    assert covered==p.all
    return stages
def checklayout(a,b,D,plan):
    # Independent verification by addition of the prefix profile set.
    # Bounds are verified against the physical capacity of each color.
    u=(2,)*len(a)+(1,)*len(b)
    caps=tuple(sum(t//2 for t in s)for s in a)+b
    W=set(tw.positions(caps,u,D))
    history=[];counts=tw.packages(a,b,D)
    for low,price,p in plan:
        assert p not in history
        assert price==math.prod(s[j]for s,j in zip(counts,p))
        history.append(p)
        for q in history:W.discard(tw.plus(p,q))
        assert low==min((tw.mass(x,u)for x in W),default=D+1)
def risk(plan,counts,r):
    # Second-moment survival upper bound under fresh independent global checks.
    from fractions import Fraction
    p=1;seen=0;z=(1<<r)-1;total=Fraction(0)
    for after,v,w in plan:
        total+=v*(Fraction(z,z+seen)if seen else 1)
        while p<after:
            seen+=counts[p];p+=1
    return total
def select(n,groups,r,D,cap,nodes):
    bits=n-sum(len(e)for e in groups)
    counts=ic.counts(ic.types([*groups,*[[0]for _ in range(bits)]],D),D)[-1]
    best=None
    candidates={};options=[('radius',(1,1)),('shared',(1,1))]
    if len(groups)>=2:options.append(('shared',(2,1)))
    if bits>=2:options.append(('shared',(2 if len(groups)>=2 else 1,2)))
    for i,(alg,colors)in enumerate(options):
        v,a,b=split(n,groups,colors)
        plan=layout(a,b,D,alg,cap,nodes)
        # If a class cannot be completed within the budget, price only its usable part.
        if cap:
            remaining=cap;limited=[]
            for l,w,p in plan:
                limited.append((l,min(w,remaining),p))
                remaining-=w
                if remaining<=0:break
        score=risk(limited if cap else plan,counts,r)
        label=alg+''.join(map(str,colors));candidates[label]=float(score)
        if best is None or score<best[0]:best=score,label,v,a,b,plan
    return (*best[1:],candidates)
def stream(n,r,C,v,a,D,rowbound,limit,power,sec,plan):
    if r>1024:raise ValueError('Residual rank limit is 1024.')
    if len(plan)>50000:raise ValueError('Too many classes. Reduce --maximum or the number of colors.')
    out=[f'{n} {r} {len(v)} {D} {rowbound} {limit} {power} {sec} {len(plan)}']
    for z in C:out.append(' '.join(str((z>>j)&((1<<64)-1))for j in range(0,r,64)))
    for i,T in enumerate(v):
        out.append(f'{2 if i<len(a)else 1} {len(T)}')
        for q in T:out.append(' '.join(map(str,[len(q),*q])))
    for low,cost,p in plan:out.append(' '.join(map(str,[low,min(1<<60,cost),*p])))
    return '\n'.join(out)+'\n'
def verify(result,n,H,plan,initial,limit):
    stats=[];support=initial;start=initial.bit_count();w0=start;changes=[]
    for ln in result.splitlines():
        p=ln.split()
        if p[0]=='W':
            num,t,w=int(p[1]),float(p[2]),int(p[3])
            S=[int(q)-1 for q in p[4:]]
            if not (w0>w==len(S)==len(set(S))>0 and min(S)>=0 and max(S)<n):raise ArithmeticError('Bad witness')
            s=set(S)
            if any(sum(j in s for j in row)%2 for row in H):raise ArithmeticError('Parity check failed')
            changes.append((num,t,w,[i+1 for i in S]))
            w0=w;support=sum(1<<i for i in S)
        elif p[0]=='S':stats.append(p[1:])
        else:raise ArithmeticError('Unexpected output')
    if len(stats)!=1:raise ArithmeticError('Missing statistics')
    a=stats[0]
    count,full,low,weight,stored,pow0,clash,queries,rehashes=map(int,a[:-2])
    s=sum(c for i,c,x in plan[:full])
    if not (full<=len(plan)and s<=count and (full==len(plan)or count<=s+plan[full][1])):raise ArithmeticError('Counter')
    if limit and count>limit:raise ArithmeticError('Limit')
    if weight!=w0 or low!=min(w0,plan[full-1][0]if full else 1):raise ArithmeticError('Bounds')
    if any((v & support).bit_count()%2 for v in (sum(1<<i for i in row)for row in H)):raise ArithmeticError('Incumbent')
    return dict(n=n,weight=weight,lower=low,exact=weight==low,row_bound=start,listed=count,stored=stored,
                power=pow0,collisions=clash,probes=queries,rehashes=rehashes,completed=full,stop=a[-1],
                kernel_time=float(a[-2]),support=[q+1 for q in f.ones(support)],events=changes)
def solve(n,H,*,rank=8,limit=4000000,maximum=12,strategy='guided',seed=8917,policy='shared',colors=(2,1),
          nodes=5000,power=23,seconds=0,exe='./packmeet',detail=False,validate=False):
    if not (1<=maximum<=24 and 0<=limit<2**32 and 1<=rank<=13 and 8<=power<=25 and seconds>=0):raise ValueError('bad parameter')
    if sum(colors)>4 and maximum>14:raise ValueError('Too many classes')
    t0=time.monotonic();G,k,_=f.generator(n,H)
    if not k:return dict(n=n,k=0,exact=True,weight=None,support=[],lower=None)
    groups=[q for q in parity_blocks(G,rank,strategy,seed) if 2<=len(q)<=rank+1]
    r,C=compressed(n,H,G,groups)
    assert r==n-k-len(groups)
    initial=ic.systematic(G,k)
    D=max(1,min(maximum,initial.bit_count()-1))
    t1=time.monotonic()
    if policy=='select':chosen,v,a,b,plan,risk_values=select(n,groups,r,D,limit,nodes)
    else:
        v,a,b=split(n,groups,colors)
        plan=layout(a,b,D,policy,limit,nodes)
        chosen=policy+''.join(map(str,colors));risk_values={}
    t2=time.monotonic()
    if validate:checklayout(a,b,D,plan)
    data=stream(n,r,C,v,a,D,initial.bit_count(),limit,power,seconds,plan)
    t3=time.monotonic()
    proc=subprocess.run([str(Path(exe).resolve())],input=data,text=True,capture_output=True,check=False)
    t4=time.monotonic()
    if proc.returncode:raise RuntimeError((str(exe),proc.stderr[-500:],proc.stdout[-500:]))
    out=verify(proc.stdout,n,H,plan,initial,limit)
    out.update(k=k,groups=len(groups),additional=sum(b),residual=r,chosen=chosen,risk=risk_values,
        preprocessing=t1-t0,plan_time=t2-t1,setup=t3-t0,wall=t4-t0,seconds=time.monotonic()-t0)
    if detail:out.update(sets=[[i+1 for i in s]for s in groups],plan=plan)
    return out
if __name__=='__main__':
    a=argparse.ArgumentParser(description=__doc__)
    a.add_argument('matrix',type=Path)
    for name,v in [('rank',8),('maximum',12),('limit',4000000),('power',23),('seed',8917),('nodes',5000)]:
        a.add_argument('--'+name,type=int,default=v)
    a.add_argument('--colors',type=int,nargs=2,default=(2,1))
    a.add_argument('--strategy',choices=['guided','first','random','reverse','empty','basis-rank','basis-reverse','basis-random','basis-cyclic'],default='guided')
    a.add_argument('--policy',choices=['shared','radius','select'],default='shared')
    a.add_argument('--exe',default='./packmeet')
    a.add_argument('--seconds',type=float,default=0,help='Optional additional limit on kernel time')
    for s in ('validate','detail'):a.add_argument('--'+s,action='store_true')
    opt=vars(a.parse_args());file=opt.pop('matrix')
    print(json.dumps(solve(*f.read_checks(file),**opt)))
