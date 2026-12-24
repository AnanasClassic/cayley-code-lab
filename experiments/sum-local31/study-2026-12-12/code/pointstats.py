from divstats import load,weight,write
from neightune import check_counter
from pointrun import unpack
from prepare import digest
from statistics import mean
from math import comb
from functools import lru_cache
from pathlib import Path
import coveraudit,collections,json,itertools
@lru_cache(None)
def law(name):
    n,H,G,T=coveraudit.gen(Path("inputs",name+".txt").read_bytes());k=len(G)
    ct=collections.Counter(T);assert 0 not in ct
    labels=sorted(ct);unseen=set(labels);parts=[]
    while unseen:
        u=unseen.pop()
        block={u}|{x for x in unseen if x^u in ct}
        unseen.difference_update(block)
        assert all((x^y)in block or x==y for x in block for y in block)
        d=len(block).bit_length()
        assert len(block)+1==1<<d and len({ct[x]for x in block})==1
        parts.append((d,ct[u]))
    C=sorted((p,c,a)for (p,c),a in collections.Counter(parts).items())
    return C
def work(T,E,ctr,k,nt,L,g,period,s):
    Q=ctr['checks'];T0=k*(k+1)//2
    Nz=comb(k-L,2)
    b0,fast,full=map(int,next(t[2:5]for t in T if t[0:2]==['F','goals']))
    chunk=64*comb(k-k//2,2)
    assert fast==100000000 and full==25000+T0 and b0==4*((fast+chunk-1)//chunk)
    assert nt>=b0 and ctr['quick']>=fast and Q>=full
    history=[];updates=[q for q in T if q[0]=='U'];assert len(updates)==len(E)
    tracker=iter(q for q in T if q[:2]==['F','nav'])
    for event,(time0,y,ids)in zip(updates,E):
        _,time,wt,grade,base,cc,*_=event;bb=int(base);cc=int(cc);grade=int(grade)
        assert float(time)==time0 and int(wt)==y and cc<=Q and bb<=nt
        cost=bb
        if cc<=T0:assert bb==0;progress=0
        elif grade==1:
            assert s>=8 and bb%period==0 and bb<nt
            progress=bb*Nz*(1<<g);cost+=1
        else:
            assert grade>=2 and bb>0
            raw=next(tracker);B,C,i,j,progress=map(int,raw[2:])
            assert (B,C)==(bb,cc) and L<=j<i<k
            assert progress==(1<<g)*((bb-1)*Nz+comb(i-L,2)+j-L+1)
        assert not history or (history[-1][1]<cc and history[-1][2]<=progress)
        history.append((cost,cc,progress,y,ids))
    assert next(tracker,None)is None
    return dict(bases=min(w for i,j,z,w,_ in history if i<=b0),checks=min(w for i,j,z,w,_ in history if j<=full),
             probes=min(w for i,j,z,w,_ in history if z<=fast)),(nt,history)
def proof(p,H,v,post=False):
    m0,j0,e=unpack(v['method']);J=int(j0)
    ctr=v['counts'];T=ctr['record'];Q=ctr['checks']
    assert ctr['chosen']==m0
    def F(x):return next(z[2:]for z in T if z[:2]==['F',x])
    name=v['name'];C=law(name)
    k=H[name]['k'];n=H[name]['n'];params=H[name]['params']
    assert [list(t)for t in C]==sorted(params['kinds'])
    M=params['size'];nt=ctr['bases'];T0=k*(k+1)//2
    assert M==sum(d*a for d,c,a in C)
    record=dict(name=name,n=n,k=k,family=H[name]['family'],seed=v['seed'],method=v['method'],
        size=M,rate=params['rate'],speed=ctr['quick']/v['wall'],calls=Q/v['wall'],bases_s=nt/v['wall'],elapsed=v['wall'],
        wall=weight(v,p['seconds']),early=weight(v,p['seconds']/4),s1=weight(v,1),s01=weight(v,.10))
    pad,tw,th,fo=map(int,F('grade'))
    if m0[0]=='c':
        assert post and pad==3 and tw+th+fo+T0==Q
        return record,None
    s,b,pa,rule,g,c,t,fifo,keep,rho,split,steps=map(int,m0[2:].split('-'))
    check_counter(H,{**v,'method':'a-'+'-'.join(m0.split('-')[4:])})
    a0,x,d,e,h,live,width,nfix,changes,proposed,extra,over=map(int,F("label"))
    assert not h and (s,b)==(a0,x) and not nfix and over<=extra
    if s:
        assert d==sum(((1<<t)-1)*a for t,c,a in C) and e==sum(((1<<t)-1)*a for t,c,a in C if c>1)
        assert d-k==live and width==(M-k if s>=20 else d-k)
    else:assert live==width==n-k
    l,scale,dist,alls,missed,overlap,singles,count,period=F("laws")
    alls,missed,overlap,singles,count,period=map(int,(alls,missed,overlap,singles,count,period))
    assert period==J and (alls==((nt+J-1)//J if s>=8 else 0))
    assert singles==k*alls and 0<=count<=singles and 0<=missed<=alls
    assert k*(alls-missed)<=overlap<=singles-missed
    assert pa==pad==3 and tw+th+fo+singles+T0==Q
    if s>=20:
        part=F('geo')
        dims,active,total,trivial,bad,mixed,whole,marks,tries,accept=map(int,part[:10])
        assert dims==M and active==M-k and total==sum(a for t,c,a in C)
        assert trivial==sum(a for t,c,a in C if t>1) and not bad and 0<=mixed+whole<=total*alls
        assert whole<=singles and marks<=singles and accept<=tries<=proposed
        assert changes<=ctr['swaps'] and changes<=proposed*max(t for t,c,a in C)
        items=[z for z in T if z[:2]==['F','inner']]
        assert [tuple(map(int,z[2:5]))for z in items]==C and sum(int(z[5])for z in items)==k
        assert sum(int(z[5])%int(z[2])!=0 for z in items)<=1
        if s%10 in (2,3,4,5,6,7):assert mixed<=alls+2*(singles-overlap)
        record.update(mixed=mixed/alls,whole=whole/alls,whole_accept=accept/tries if tries else None,
            group_ones=marks/alls,whole_moves=accept,initial_groups=total,rate_exact=float(part[10]),rate_budget=float(part[11]))
    record.update(scheme=s,parameter=b,period=J,restarts=alls,valid=(alls-missed)/alls if alls else None,
        selected=count/alls if alls else None,deficit=(singles-overlap)/alls if alls else None)
    if not post:return record
    other,prefix=work(T,v['events'],ctr,k,nt,min(k*split//100,256),g,J,s)
    record.update(other)
    return record,prefix
