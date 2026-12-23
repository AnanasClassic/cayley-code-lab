"""Minimum distance by one complete layer at a time, with a bound on table size.

The summands use disjoint verified parity supports and free positions.
No patterns are discarded at the table limit. Instead another pass handles
the next range of the smaller library. All times include schedule construction.
"""
from pathlib import Path
import math,itertools,subprocess,sys,time,json,argparse
from collections import defaultdict
import packmeet as q
import flatdistance as f
import itemcover as ic
import twoweight as tw
from parityjoin import radii
from caplayer import Layer,price,orient
def choice(a,b,D,rule,nodes,power):
    p=Layer(a,b,D,rule=='half',rule in ('radius','best-radius'))
    cap=(1<<power)*7//10-1
    if rule in ('radius','best-radius'):
        w=radii(D)
        if rule=='best-radius':
            # The entire pair mass can be split when the two integer
            # capacities accommodate the largest feasible number of pairs.
            mx=min(D//2,sum(k//2 for g in a for k in g))
            choices=[]
            counts=[0]*(D+1)
            for h,c in zip(p.level,p.cost):counts[h]+=c
            for x in range(D//2+1):
                y=D-x
                if x//2+y//2<mx or not min(counts[x],counts[y]):continue
                volume=orient(counts[x],counts[y],cap,x==y)[0]
                choices.append((volume,-x))
            if choices:
                v,x=min(choices);w=(-x,D+x)
        S=sum(1<<i for i in range(len(p.items))if p.level[i]in w)
        opt=False;explore=0
    else:
        ans=p.optimize(cap,nodes)if rule=='memory'else p.extension(0,nodes)
        S=ans['mask'];opt=ans['exact'];explore=ans['nodes']
    by=defaultdict(list)
    for i in tw.bits(S):by[p.level[i]].append(i)
    chunks=[];verified=set()
    for x in range(D//2+1):
        y=D-x
        if not by[x]or not by[y]:continue
        s=sum(p.cost[i]for i in by[x]);t=sum(p.cost[i]for i in by[y])
        rev=orient(s,t,cap,x==y)[1]if rule in ('memory','best-radius')else s>t
        if rev:x,y,s,t=y,x,t,s
        order=by[x] if x==y else by[x]+by[y]
        for i in by[x]:
            for j in by[y]:verified.add(tw.plus(p.items[i],p.items[j]))
        seq=[(1,p.cost[j],p.items[j])for j in order]
        chunks.append((price(s,t,cap,x==y),x,y,s,t,seq))
    # Every mass-D target must appear. Capacities clip the grid near its boundaries.
    if not all(p.items[j] in verified for j in tw.bits(p.all)):raise ArithmeticError('Missing profile')
    if rule=='memory':assert sum(u[0]for u in chunks)==ans['queries']
    # Score the expected yield of an early collision per unit work.
    chunks.sort(key=lambda c:(-(c[3]*c[4]/(c[0]*(2 if c[1]==c[2]else 1))),c[0],c[1]))
    return chunks,opt,explore
def basic(n,H):
    a=ic.columns(n,H)
    repeated=None;keys={}
    for i,x in enumerate(a):
        if not x:return 1,1<<i
        if x in keys:repeated=(1<<i)|(1<<keys[x])
        else:keys[x]=i
    return (2,repeated)if repeated else (3,None)
def invoke(exe,n,r,C,v,a,D,plan,power,budget=0):
    # The program never treats a partial scan as a certificate.
    data=q.stream(n,r,C,v,a,D,D+1,0,power,max(0.,budget),plan)
    proc=subprocess.run([str(Path(exe).resolve())],input=data,text=True,capture_output=True,check=False)
    if proc.returncode:raise RuntimeError((str(exe),proc.stderr[-500:],proc.stdout[-500:]))
    support=None;stats=None
    for line in proc.stdout.splitlines():
        p=line.split()
        if p[0]=='W':
            assert support is None
            support=[int(x)-1 for x in p[4:]]
            assert 0< len(support)==len(set(support))==int(p[3])<=D
            assert min(support)>=0 and max(support)<n
        elif p[0]=='P':
            stats=dict(zip(('queries','emitted','passes','peak','collisions','probes','rehash','total','storage'),map(int,p[1:-2])))
            stats.update(time=float(p[-2]),result=p[-1])
    assert stats and ((support is not None)==(stats['result']=='hit'))
    assert stats['result']in ('hit','excluded','time')
    return support,stats

def solve(n,H,*,rank=8,maximum=16,strategy='basis-rank',seed=8917,policy='shared',colors=(2,1),nodes=500,
          power=23,seconds=0,exe='./tiermeet',detail=False,provided=None,prior=None):
    if not(1<=maximum<=24 and 1<=rank<=13 and 8<=power<=25 and seconds>=0):raise ValueError('bad parameter')
    if sum(colors)>4:raise ValueError('too many colors')
    if policy not in ('radius','best-radius','shared','half','choose','memory'):raise ValueError('mode')
    start=time.monotonic();G,k,_=f.generator(n,H)
    if not k:return dict(n=n,k=0,exact=True,weight=None,support=[],lower=None)
    lower,witness=basic(n,H);initial=ic.systematic(G,k)
    if not witness:witness=initial
    best=witness.bit_count();assert best>=lower
    if prior is not None:
        previous,W=prior
        lowmask=sum(1<<i for i in W)
        assert len(set(W))==len(W) and 0<=min(W)<=max(W)<n
        assert all(not sum(i in row for i in W)%2 for row in H)
        lower=max(lower,previous)
        if len(W)<best:witness=lowmask;best=len(W)
        assert lower<=best
    # Provided groups and earlier bounds occur only in independent reference audits.
    if provided is not None:groups=provided
    else:groups=[z for z in q.parity_blocks(G,rank,strategy,seed)if 2<=len(z)<=rank+1]
    r,C=q.compressed(n,H,G,groups)
    assert r==n-k-len(groups)
    even=f.total_xor(G)==0
    t=time.monotonic()
    stop='layer';journal=[];peak=queries=emitted=0;planning=kernel=passes=0
    if policy=='choose':options=[('shared',(1,1)),('shared',(2,1)),('shared',(2,2)),('radius',(1,1))]
    else:options=[(policy,colors)]
    parts={c:q.split(n,groups,c)for c in set(col for name,col in options)}
    while lower<best and lower<=maximum:
        D=lower
        if even and D%2:
            journal.append(dict(D=D,result='parity'));lower+=1;continue
        pre=time.monotonic()
        top=None
        for rule,col in options:
            v,a,b=parts[col]
            z=choice(a,b,D,rule,nodes,power)
            cost=sum(x[0]for x in z[0])
            if top is None or cost<top[0]:top=cost,rule,col,z
        cost,rule,col,(chunks,opt,ex)=top
        plan=time.monotonic()-pre;planning+=plan
        v,a,b=parts[col];batches=[]
        for w,x,y,q1,q2,seq in chunks:
            budget=seconds-(time.monotonic()-start)
            if seconds and budget<=0:stop='time';break
            S,u=invoke(exe,n,r,C,v,a,D,seq,power,budget if seconds else 0)
            assert u['total']==q1+(q2 if x!=y else 0) and u['storage']==q1
            if u['result']=='excluded':assert u['queries']==w,(D,u,w)
            queries+=u['queries'];peak=max(peak,u['peak']);emitted+=u['emitted'];kernel+=u['time'];passes+=u['passes']
            u.update(left=x,right=y,planned=w)
            if detail:u['classes']=seq
            batches.append(u)
            if S is not None:
                if not all(not sum(i in row for i in S)%2 for row in H) or len(S)!=D:raise ArithmeticError('False hit or previous bound')
                witness=sum(1<<i for i in S);best=D
                break
            if u['result']=='time':stop='time';break
        journal.append(dict(D=D,result=('hit' if best==D else 'time'if stop=='time'else'excluded'),planned=cost,
             rule=rule,colors=col,opt=opt,nodes=ex,planning=plan,batches=batches))
        if lower==best or stop=='time':break
        lower+=1
    if best==lower:stop='exact'
    S=[i+1 for i in f.ones(witness)]
    assert lower<=best==len(S) and all(not sum(i-1 in v for i in S)%2 for v in H)
    out=dict(n=n,k=k,residual=r,groups=len(groups),additional=n-sum(len(v)for v in groups),lower=lower,weight=best,exact=lower==best,
          row_bound=initial.bit_count(),queries=queries,emitted=emitted,peak=peak,passes=passes,stop=stop,
          seconds=time.monotonic()-start,setup=t-start,kernel_time=kernel,plan_time=planning,support=S,stages=journal)
    if detail:out['sets']=[[i+1 for i in s]for s in groups]
    return out

if __name__=='__main__':
    a=argparse.ArgumentParser(description=__doc__);a.add_argument('matrix',type=Path)
    for name,v in [('rank',8),('maximum',16),('power',23),('seed',8917),('nodes',500)]:
        a.add_argument('--'+name,type=int,default=v)
    a.add_argument('--colors',type=int,nargs=2,default=(2,1))
    a.add_argument('--strategy',choices=['guided','first','random','reverse','empty','basis-rank','basis-reverse','basis-random','basis-cyclic'],default='basis-rank')
    a.add_argument('--policy',choices=['shared','radius','best-radius','choose','half','memory'],default='shared')
    a.add_argument('--exe',default='./tiermeet');a.add_argument('--seconds',type=float,default=0,help='Optional elapsed time budget')
    a.add_argument('--detail',action='store_true')
    opt=vars(a.parse_args());file=opt.pop('matrix')
    print(json.dumps(solve(*f.read_checks(file),**opt)))
