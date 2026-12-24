"""Exact weight layers with an ordered split inside verified local groups."""
from pathlib import Path
import math,time,sys,json,argparse,subprocess
import flatdistance as f,packmeet as q,itemcover as ic
from tiermeet import basic
import manypass
SHAPES=['bits','pairs','whole','hybrid','balance']
MODES=[k+m for k in ('','sorted-','peel-','yield-')for m in SHAPES]
def label(n,H,G,groups,order='interleave'):
    r,C=q.compressed(n,H,G,groups)
    assert r==n-len(groups)-max(g.bit_length()for g in G)
    items=ic.arrange(groups,n,order)
    # At most one parity equation can be open at a record boundary.
    # Label it with its index. All completed local groups contribute zero.
    for j,g in enumerate(groups,1):
        for i in g:C[i]^=j<<r
    width=r+len(groups).bit_length()
    if width>1024:raise ValueError('residual plus one partial group needs more than 1024 bits')
    return width,C,items
def binary(n,r,C,items,D,method,power,exe,budget):
    s=[f'{n} {r} {len(items)} {D} {MODES.index(method)} {power} {budget}']
    s.extend(' '.join(str((v>>j)&((1<<64)-1))for j in range(0,r,64))for v in C)
    s.extend(' '.join(map(str,[len(t),*t]))for t in items)
    p=subprocess.run([str(Path(exe).resolve())],input='\n'.join(s)+'\n',text=True,capture_output=True)
    if p.returncode:raise ValueError((n,r,D,method,p.stderr[-500:],p.stdout[-500:]))
    u=None;support=[]
    for row in p.stdout.splitlines():
        a=row.split()
        if a[0]=='P':
            assert len(a)==16
            u=dict(zip(('queries','volume','passes','peak','collisions','probes','rehash','planned','targets'),map(int,a[1:10])))
            u.update(planning=float(a[10]),time=float(a[11]),result=a[12],layout=list(map(int,a[13:])))
        elif a[0]=='W':
            support=list(map(int,a[2:]))
            assert 0<len(support)==len(set(support))==int(a[1])<=D
            assert 0<min(support)and max(support)<=n
        else:raise ValueError(row)
    assert u and u['result']in ('hit','excluded','time')
    assert (u['result']=='hit')==bool(support)
    assert u['queries']<=u['planned'] and u['peak']<=(1<<power)*7//10
    assert u['result']!='excluded'or u['queries']==u['planned']
    return [i-1 for i in support],u
def solve(n,H,*,rank=8,rounds=8,maximum=24,method='peel-hybrid',order='interleave',seed=8917,
          power=23,seconds=0,exe='./chainmeet',detail=False,provided=None):
    if not(1<=maximum<=32 and 1<=rank<=13 and 8<=power<=25 and seconds>=0):raise ValueError('option')
    if not rounds or method not in MODES:raise ValueError('method')
    start=time.monotonic();G,k,_=f.generator(n,H)
    if not k:return dict(n=n,k=0,exact=True,weight=None,support=[],lower=None)
    lower,witness=basic(n,H);initial=ic.systematic(G,k)
    if not witness:witness=initial
    best=witness.bit_count();assert best>=lower
    if provided is not None:groups=provided
    else:groups,_=manypass.discover(G,P=rank,rounds=rounds,seed=seed)
    r,C,items=label(n,H,G,groups,order)
    even=f.total_xor(G)==0
    setup=time.monotonic()-start;journal=[];stop='layer';peak=queries=passes=0;planning=kernel=0.
    while lower<best and lower<=maximum:
        D=lower
        if even and D%2:
            journal.append(dict(D=D,result='parity'));lower+=1;continue
        bud=seconds-(time.monotonic()-start)
        if seconds and bud<=0:stop='time';break
        S,u=binary(n,r,C,items,D,method,power,exe,bud if seconds else 0)
        queries+=u['queries'];peak=max(peak,u['peak']);passes+=u['passes']
        planning+=u['planning'];kernel+=u['time']-u['planning']
        journal.append(dict(D=D,**u))
        if u['result']=='time':stop='time';break
        if S:
            if len(S)!=D or any(sum(i in row for i in S)%2 for row in H):
                raise ArithmeticError('False hit or wrong previous bound')
            witness=sum(1<<i for i in S);best=D;break
        lower+=1
    if lower==best:stop='exact'
    S=[i+1 for i in f.ones(witness)]
    assert lower<=best==len(S) and all(not sum(i-1 in v for i in S)%2 for v in H)
    out=dict(n=n,k=k,residual=n-k-len(groups),width=r,groups=len(groups),additional=n-sum(len(v)for v in groups),
          lower=lower,weight=best,exact=lower==best,row_bound=initial.bit_count(),queries=queries,emitted=queries,peak=peak,
          passes=passes,stop=stop,seconds=time.monotonic()-start,setup=setup,kernel_time=kernel,plan_time=planning,support=S,stages=journal)
    if detail:out['sets']=[[i+1 for i in s]for s in groups]
    return out
if __name__=='__main__':
    a=argparse.ArgumentParser(description=__doc__);a.add_argument('matrix',type=Path)
    for name,v in [('rank',8),('rounds',8),('maximum',24),('power',23),('seed',8917)]:
        a.add_argument('--'+name,type=int,default=v)
    a.add_argument('--method',choices=MODES,default='peel-hybrid')
    a.add_argument('--order',choices=['first','last','interleave','physical'],default='interleave')
    a.add_argument('--exe',default='./chainmeet');a.add_argument('--seconds',type=float,default=0,help='Optional elapsed time budget')
    a.add_argument('--detail',action='store_true')
    opt=vars(a.parse_args());file=opt.pop('matrix')
    print(json.dumps(solve(*f.read_checks(file),**opt)))
