from costplan import methods,label,design
from panostats import load,ci,write,weight
from neightune import address
import json,numpy as np
from statistics import mean
from math import comb,log2
from pathlib import Path
def data(H,r,p):
    m=r['method'];x=[int(v)for v in m[2:].split('-')];q,d,cap,front,pad,rule,g,c,t,fifo,keep,a,s,z=x
    h=r['name'];K=H[h]['k'];n=H[h]['n'];ctr=r['counts'];T=ctr['record'];steps=p['seconds']
    def fetch(what):return next(z[2:]for z in T if z[:2]==['F',what])
    cell=fetch('plan')
    v,d0,b,i,passes,found,ind,local,rank,closure,fixed,mobile,live,cycles,prep,swaps=map(int,cell[:-1]);start=float(cell[-1])
    assert (q,d,cap,front)==(v,d0,b,i) and passes in (4,20)
    assert 0<=ind<=min(found,n-K)and 0<=rank<=local<=n and fixed==min(rank,K-12)
    assert mobile==K-fixed and 0<=fixed<=closure and live==n-closure-mobile
    assert swaps+prep==ctr['swaps'] and cycles==(ctr['bases']+2047)//2048
    if fixed==rank:assert closure>=local
    lf,ls,M,lc,lcount,lprice=map(int,fetch('left'));rf,rs,Q,rc,rcount,rprice=map(int,fetch('right'))
    assert lf==mobile*s//100 and lf+rf==mobile and ls+rs==fixed
    if not q:assert ls==(fixed*s+50)//100
    for A,F,tr,cost,nrec,val in ((lf,ls,M,lc,lcount,lprice),(rf,rs,Q,rc,rcount,rprice)):
        assert tr==comb(A+(F*cap+50)//100+1,2) and nrec==cycles*tr
        assert nrec<=val and 0<=cost<=nrec and cost+3*(nrec-cost)<=val
    path,trace,valid,tau,B,L,u=map(int,fetch('m'))
    P,G2,G3,G4=map(int,fetch('grade'))
    assert P==pad==3 and G2+G3+G4==ctr['checks']-K*(K+1)//2
    assert tau==t and B==2**min(16,max(6,round(log2(M*a/100)))) and L==M and u==64
    bits,probes,*addr=map(int,fetch('addr'))
    assert B==(1<<(bits+c))and probes==1<<(g-c)and addr==address(bits,probes,rule)
    assert ctr['inserts']==M*ctr['bases'] and ctr['queries']==Q*ctr['bases'] and ctr['quick']==ctr['queries']*(1<<g)
    assert ctr['chosen']=='c'+m[1:]
    events=[z for z in T if z[0]=='U'];assert len(events)==len(r['events'])
    nav=iter(z for z in T if z[:2]==['F','nav'])
    history=[]
    for z,(u,y,ids)in zip(events,r['events']):
        _,time,wt,d1,bs,cc,*_=z;bb=int(bs);cc=int(cc)
        assert float(time)==u and int(wt)==y and cc<=ctr['checks'] and bb<=ctr['bases']
        if bb:
            i,j,i0,j0,progress,px,py=map(int,next(nav)[2:])
            assert (i,j)==(bb,cc) and 0<=i0<Q and 1<=j0<=M and 2<=int(d1)<=4 and (not q or px+py<=y)
            assert progress==(1<<g)*((bb-1)*Q+i0+1)
        else:
            assert cc<=K*(K+1)//2;progress=0
        assert not history or history[-1][1]<cc and history[-1][2]<=progress
        history.append((bb,cc,progress,y,ids))
    stray=list(nav)
    if stray:
        assert steps<1 and r['wall']>=steps
        assert all(int(x[2])==ctr['bases'] and int(x[3])<=ctr['checks'] for x in stray)
    z=dict(name=h,family=H[h]['family'],n=n,k=K,seed=r['seed'],method=m,job=r['job'],cpu=r['cpu'],wall=weight(r,steps),
           early=weight(r,min(.25,steps/2)),bases_s=ctr['bases']/r['wall'],calls=ctr['checks']/r['wall'],
           speed=ctr['quick']/r['wall'],M=M,Q=Q,g2=G2,g3=G3,g4=G4,B=B,
           grouped=q,scheme=d,front=front,fraction=cap,left_free=lf,right_free=rf,left_fixed=ls,right_fixed=rs,
           left_low=lc/lcount,right_low=rc/rcount,left_mean=lprice/lcount,right_mean=rprice/rcount,
           passes=passes,found=found,independent=ind,local=local,rank=rank,closure=closure,fixed=fixed,mobile=mobile,live=live,
           prep=prep,swaps=swaps,start=start,cycles=cycles,elapsed=r['wall'],stray=len(stray))
    if steps>=1:
        u,q,w,t=fetch('goals');u=int(u);q=int(q);w=int(w)
        chunk=64*comb(K-K//2,2)
        assert q==100000000 and w==25000+K*(K+1)//2 and u==4*((q+chunk-1)//chunk)and float(t)==steps
        assert ctr['bases']>=u and ctr['checks']>=w and ctr['quick']>=q
        z.update(bases=min(y for i,j,x,y,_ in history if i<=u),probes=min(y for i,j,x,y,_ in history if x<=q),
                 checks=min(y for i,j,x,y,_ in history if j<=w),s1=weight(r,1.),s01=weight(r,.1))
    return z,(ctr['bases'],history)
def dev():
    l='costdev';p,H,M,S,rows=load(l);D=design();assert set(D.values())==set(M)and len(rows)==14976
    rec=[data(H,x,p)[0]for x in rows];write(l+'-runs',rec)
    out=[];win={};by={(v['name'],v['seed'],v['method']):v for v in rec}
    for tag,m in D.items():
        r=[by[x,s,m]for x in H for s in S];z=r[0]
        u=dict(tag=tag,kernel=tag[0],method=m,primary=mean(100*x['wall']/x['n']for x in r),
                early=mean(100*x['early']/x['n']for x in r),wt=mean(x['wall']for x in r))
        u.update({k:mean(x[k]for x in r)for k in ('grouped','scheme','fraction','front','M','Q','left_low','right_low','left_mean','right_mean','start','bases_s','calls','speed')})
        out.append(u)
    out.sort(key=lambda t:(t['primary'],t['early'],t['tag']))
    for group in ('all','B','V','D','G'):
        r=[x for x in out if group=='all'or x['kernel']==group]
        a=win[group]={}
        for d in (0,1,4):
            for g in (0,1):
                best=next(x for x in r if x['grouped']==g and x['scheme']==d and x['front']and 0<x['fraction']<100)
                a[f'{d}-{g}']=best['method']
                print(group,d,g,best['tag'],round(best['wt'],3),round(best['primary'],5),round(best['speed']/1e6))
        if group!='all':continue
        for key in dict.fromkeys(t[2:]for t in D):
            f=[v for v in r if v['tag'][2:]==key]
            print('avg',key,*[round(mean(z[j]for z in f),5)for j in ('primary','wt','left_mean','right_mean','start')])
    write(l+'-rank',out);Path('tables/costdev-winners.json').write_text(json.dumps(win,indent=2)+'\n')
if __name__=='__main__':dev()
