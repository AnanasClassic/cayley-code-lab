"""Independent allocation and trajectory audit."""
from divstats import load,weight,write
from neightune import check_counter
from allocrun import unpack
from prepare import digest
from statistics import mean
from math import comb
from functools import lru_cache
from pathlib import Path
from costrate import quotas
import coveraudit,collections,json
@lru_cache(None)
def law(name):
    n,H,G,T=coveraudit.gen(Path("inputs",name+".txt").read_bytes());k=len(G)
    ct=collections.Counter(T);assert 0 not in ct
    C=sorted(collections.Counter(ct.values()).items())
    A=[v/len(ct) for c,v in C]
    z=quotas([c for c,v in C],A,k/len(ct))
    b=[v*len(ct) for v in z['b']];N=[v for c,v in C]
    q=[t-int(z)for z,t in zip(b,N)]
    order=sorted([j for j in range(len(b))if q[j]],key=lambda j:int(b[j])-b[j])
    assert 0<=sum(q)-k<=len(order)
    for i in order[:sum(q)-k]:q[i]-=1
    assert sum(q)==k
    return dict(C),z,b,q
def proof(p,H,v,post=False):
    m0,j0,e=unpack(v['method']);J=int(j0)
    s,b,pa,rule,g,c,t,fifo,keep,rho,split,steps=map(int,m0[2:].split('-'))
    ctr=v['counts'];T=ctr['record'];u='a-'+'-'.join(m0.split('-')[4:])
    assert ctr['chosen']==m0
    check_counter(H,{**v,'method':u})
    def F(x):return next(z[2:]for z in T if z[:2]==['F',x])
    a,x,d,e,h,live,width,nfix,changes,proposed,extra,over=map(int,F("label"))
    name=v['name'];C,z,leave,want=law(name)
    k=H[name]['k'];n=H[name]['n'];params=H[name]['params']
    assert (s,b)==(a,x) and C=={int(y):l for y,l in params['hist'].items()}
    assert d==sum(C.values())==params['size'] and d-k==live and C[1]==d-e and not h
    assert width==live and live>=80 and changes<=proposed and changes<=ctr['swaps'] and over<=extra
    if s==2:assert nfix<=min(k-12,(min(k,e)*b+50)//100)
    else:assert not nfix
    l,scale,dist,alls,missed,overlap,singles,count,period=F("laws")
    alls,missed,overlap,singles,count,period=map(int,(alls,missed,overlap,singles,count,period))
    nt=ctr['bases'];Q=ctr['checks'];T0=k*(k+1)//2
    assert period==J and (alls==((nt+J-1)//J if s>=8 else 0))
    assert singles==k*alls and 0<=count<=singles and 0<=missed<=alls
    assert k*(alls-missed)<=overlap<=singles-missed
    if s>=8:
        assert abs(float(l)-z['lam'])<1e-8 and abs(float(dist)-z['delta']*d)<1e-6
        items=[r[2:]for r in T if r[:2]==['F','quota']]
        yy=[int(r[2])for r in items]
        assert [(int(q[0]),int(q[1]))for q in items]==list(C.items())
        assert sum(yy)==k
        if s!=12:
            assert abs(float(scale)-z['z'])<1.e-7
            assert max(abs(float(q[4])-r)for q,r in zip(items,leave))<1.e-7
            if yy!=want:
                assert sum(abs(v-w)for v,w in zip(yy,want))==2
                assert max(abs(C[int(a[0])]-int(a[2])-t)for a,t in zip(items,leave))<1.00000001
                ii=[i for i in range(len(yy))if yy[i]!=want[i]]
                assert abs((leave[ii[0]]-leave[ii[1]])-round(leave[ii[0]]-leave[ii[1]]))<1.e-8
    pad,tw,th,fo=map(int,F('grade'))
    assert pa==pad==3 and tw+th+fo+singles+T0==Q
    Y=(nt+63)//64
    r=dict(name=name,n=n,k=k,family=H[name]['family'],seed=v['seed'],method=v['method'],scheme=s,parameter=b,
        size=d,rate=params['rate'],heavy=e,period=J,nfix=nfix,duplicates=extra/Y,held=over/Y,
        speed=ctr['quick']/v['wall'],calls=Q/v['wall'],bases_s=nt/v['wall'],elapsed=v['wall'],
        wall=weight(v,p['seconds']),early=weight(v,p['seconds']/4),restarts=alls,valid=(alls-missed)/alls if alls else None,
        selected=count/alls if alls else None,deficit=(singles-overlap)/alls if alls else None)
    if not post:return r
    L=min(k*split//100,256);Nz=comb(k-L,2)
    b0,fast,full=map(int,F('goals')[:3])
    chunk=64*comb(k-k//2,2)
    assert fast==100000000 and full==25000+T0 and b0==4*((fast+chunk-1)//chunk)
    assert nt>=b0 and ctr['quick']>=fast and Q>=full
    history=[];updates=[q for q in T if q[0]=='U'];assert len(updates)==len(v['events'])
    tracker=iter(q for q in T if q[:2]==['F','nav'])
    for event,(time0,y,ids)in zip(updates,v['events']):
        _,time,wt,grade,base,cc,*_=event;bb=int(base);cc=int(cc);grade=int(grade)
        assert float(time)==time0 and int(wt)==y and cc<=Q and bb<=nt
        cost=bb
        if cc<=T0:assert bb==0;progress=0
        elif grade==1:
            assert s>=8 and bb%J==0 and bb<nt
            progress=bb*Nz*(1<<g);cost+=1
        else:
            assert grade>=2 and bb>0
            raw=next(tracker);B,C,i,j,progress=map(int,raw[2:])
            assert (B,C)==(bb,cc) and L<=j<i<k
            assert progress==(1<<g)*((bb-1)*Nz+comb(i-L,2)+j-L+1)
        assert not history or (history[-1][1]<cc and history[-1][2]<=progress)
        history.append((cost,cc,progress,y,ids))
    assert next(tracker,None)is None
    r.update(bases=min(w for i,j,z,w,_ in history if i<=b0),checks=min(w for i,j,z,w,_ in history if j<=full),
             probes=min(w for i,j,z,w,_ in history if z<=fast),s1=weight(v,1))
    return r,(nt,history)
